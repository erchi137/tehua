using CUDA
using TOML

if !isdefined(@__MODULE__,:L5GPU)
    include(joinpath(@__DIR__,"..","src","l5_gpu","L5GPU.jl"))
end
const OUTPUT = get(ENV,"L5_V100_OUTPUT",joinpath(@__DIR__,"..","runs","l5-alpha2b-v100-validation"))

const REFERENCE = get(ENV,"L5_V100_REFERENCE",OUTPUT)
if !isdefined(@__MODULE__,:verify_v100_calibration)
    include(joinpath(@__DIR__,"validate_l5_alpha2b_v100.jl"))
end

function v100_hardware()
    haskey(ENV,"LSB_JOBID") && haskey(ENV,"L5_V100_EXEC_HOST") ||
        error("Run discovery through the L5 LSF entry point")
    node = ENV["L5_V100_EXEC_HOST"]
    node != "b04u17l" && get(ENV,"LSB_QUEUE","") == "ssc-gpu" ||
        error("Discovery requires the allocated ssc-gpu compute host")
    CUDA.functional(true) || error("CUDA is unavailable")
    devices = collect(CUDA.devices())
    length(devices) in (1,2) || error("Expected one or two allocated V100s")
    all(d -> occursin("V100",CUDA.name(d)) && CUDA.capability(d) == v"7.0",devices) ||
        error("Discovery requires Tesla V100s")
    return (;node,lsf_job_id=parse(Int,ENV["LSB_JOBID"]),gpus_used=length(devices),
        gpu_model=CUDA.name(first(devices)),gpu_uuids=string.(CUDA.uuid.(devices)),
        gpu_memory_bytes=CUDA.total_memory(),cuda_runtime=string(CUDA.runtime_version()))
end

include(joinpath(@__DIR__,"..","src","l5_gpu","bridge_v100.jl"))

v100_case(kind) = kind == "c" ? L5GPU.benchmark_c_case_v100() : L5GPU.benchmark_d_case_v100()
check_receipt(ok,why) = ok || throw(ArgumentError("V100 benchmark receipt: $why"))

function c_receipt_merit(row,margin)
    for key in ("coarse","fine","half")
        run = row[key]
        control,initial = run["controlled"],run["baseline"]
        gain = control["sustained_heat_J"]/initial["sustained_heat_J"]
        terminal = control["core_heat_J"]/initial["core_heat_J"]
        beta = control["core_beta"]/initial["core_beta"]
        perturbation = control["perturbation_to_background"]
        check_receipt(run["passed"] && (gain,terminal,beta,perturbation) ==
            (run["sustained_gain"],run["terminal_heat_gain"],run["beta_gain"],run["induced_to_vacuum_ratio"]) &&
            L5GPU.c_thermal_gate(gain,terminal,beta,perturbation),"C thermal or beta holdout on $key")
    end
    for key in ("boris","coarse_boris")
        orbit = row[key]
        retention = orbit["finite_beta"]["fine"]["retention_fraction"]
        check_receipt(orbit["convergence"] && (key != "boris" || orbit["passed"] && retention >= 0.50),
            "C orbit retention on $key")
        for field in ("vacuum","finite_beta")
            fine,coarse = (orbit[field][level] for level in ("fine","coarse"))
            check_receipt(fine["unresolved_count"] == coarse["unresolved_count"] == 0 &&
                max(fine["maximum_relative_energy_drift"],coarse["maximum_relative_energy_drift"]) < 1e-10 &&
                coarse["maximum_gyro_step"] < 0.2 &&
                abs(fine["retention_fraction"]-coarse["retention_fraction"]) <= 0.05,"C orbit convergence")
        end
    end
    c,f,h = (row[k]["controlled"] for k in ("coarse","fine","half"))
    diff(a,b) = maximum(L5GPU.CPU3D.relative_difference(a[k],b[k]) for k in ("core_heat_J","core_beta"))
    refinement,eta = diff(c,f),diff(c,h)
    check_receipt(min(row["core_field_T"],row["refined_core_field_T"]) >= 3.0 &&
        row["shape"]["planar_m"] < 1e-12 && row["shape"]["optimized_m"] >= 1e-3 &&
        refinement == row["refinement_difference"] < 0.25 && eta == row["half_difference"] < 0.15 &&
        row["baseline_screen"]["alpha"]["finite_beta"]["fine"]["retention_fraction"] >= 0.50 &&
        checked_balance_v100(row["half_balance"]) && checked_balance_v100(row["baseline_screen"]["balance"]) &&
        all(checked_balance_v100,values(row["baseline_balances"])),"C geometry, resistivity or balance")
    return [f["sustained_heat_J"],f["core_beta"],row["boris"]["finite_beta"]["fine"]["retention_fraction"],margin,refinement]
end

function d_receipt_merit(row,margin,case,reference,wires)
    c,f = row["coarse"],row["fine"]
    for (key,r,limits) in (("coarse",c,(1.5,0.10)),("refined",f,(3.0,0.40)))
        ref = reference[key]
        suppression = ref["growth"]/max(r["controlled_growth"],eps(Float64))
        recovery = (r["core_retention"]-ref["core_retention"])/(1-ref["core_retention"])
        check_receipt(isapprox(suppression,r["suppression"];rtol=1e-12) &&
            isapprox(recovery,r["recovered_core_deficit"];rtol=1e-12) &&
            r["suppression"] >= limits[1] && r["recovered_core_deficit"] >= limits[2],"D suppression/recovery on $key")
    end
    check_receipt(row["optimized"] && row["clearance"]["passed"] &&
        Tuple(row["training_cells"]) == case.cells && Tuple(row["refined_cells"]) == 2 .* case.cells &&
        all(x -> x >= 0,values(row["coarse_margins"])) && all(x -> x >= 0,values(row["fine_margins"])),"D mesh or wall")
    L5GPU.CPU3D.WallFeedback3D(reshape(Float64.(row["gains"]),Tuple(row["gain_shape"])),row["electric_limit_V_m"])
    energy = L5GPU.CPU3D.L5Alpha.geom_magnetic(wires;gradients=false).energy
    d1 = reference["refined"]["trace"]
    heat_gain = f["core_retention"]*first(d1)["core_heat_J"]-last(d1)["core_heat_J"]
    diff = L5GPU.CPU3D.relative_difference
    return [f["core_retention"],f["suppression"],heat_gain/max(energy,eps(Float64)),
        min(margin,values(row["fine_margins"])...),max(diff(c["core_retention"],f["core_retention"]),diff(c["suppression"],f["suppression"]))]
end

function check_d_contrasts(contrast,selected,case,d1)
    normal,baseline = contrast["normal"],contrast["normal_baseline"]
    measured(r,eta,hall) = r["eta_multiplier"] == eta && r["hall"] == hall &&
        Tuple(r["cells"]) == 2 .* case.cells && checked_balance_v100(r["balance"]) &&
        r["density"] == case.density && r["steps"] == 2case.steps && isapprox(r["physical_window_s"],case.duration) &&
        isfinite(r["ohmic_J"]) && r["ohmic_J"] > 0 &&
        all(k -> isfinite(r[k]),("mode_growth","core_retention","hall_work_J"))
    check_receipt(contrast["passed"] && selected["fine_physics"] == normal && measured(normal,1.0,1.0) && measured(baseline,1.0,1.0) &&
        baseline["balance"] == d1["balance"] && baseline["mode_growth"] == d1["growth"] &&
        baseline["core_retention"] == d1["core_retention"],"D normal controls")
    for (label,key,eta,hall) in (("half","eta_difference",0.5,1.0),("hall_off","hall_difference",1.0,0.0))
        control,base = contrast[label],contrast[label*"_baseline"]
        effect = contrast[label*"_effect"]
        check_receipt(measured(control,eta,hall) && measured(base,eta,hall) && base["core_retention"] < 1 &&
            base["mode_growth"]/max(control["mode_growth"],eps(Float64)) == effect["suppression"] > 1 &&
            (control["core_retention"]-base["core_retention"])/max(1-base["core_retention"],eps(Float64)) ==
                effect["recovered_core_deficit"] > 0 &&
            all(k -> normal[k]-control[k] == contrast[key][k],
                ("mode_growth","core_retention","ohmic_J","hall_work_J")),"D $label controls")
    end
end

function verify_v100_benchmark(report,kind,hardware)
    check_receipt(kind in ("c","d") && report["benchmark"] == kind && report["schema"] == "l5_v100_benchmark_v1",
        "benchmark mismatch")
    check_receipt(report["phase"] == 3 && report["gpus_used"] == 1 && report["lsf_job_id"] == hardware.lsf_job_id && report["lsf_job_id"] isa Integer &&
        report["lsf_job_id"] > 0 && report["node"] == hardware.node && occursin("V100",report["gpu_model"]) &&
        !isempty(report["device_uuid"]) && report["gpu_uuids"] == hardware.gpu_uuids && report["device_uuid"] in hardware.gpu_uuids &&
        isfinite(report["elapsed_seconds"]) && report["elapsed_seconds"] > 0,"hardware provenance")
    case = v100_case(kind)
    check_receipt(report["physical_case"] == L5GPU.MHD.portable_mhd(oracle_v100_case(case)) &&
        report["initial_density_kg_m3"] == case.density && report["physical_window_s"] == case.duration,"physical case")
    selected = representative_v100(report)
    d1 = if kind == "d"
        source = report["d1"]
        for (key,refinement,retention_limit) in (("coarse",1,0.85),("refined",2,0.55))
            r = source[key]
            trace = r["trace"]
            check_receipt(r["passed"] && Tuple(r["cells"]) == refinement .* case.cells &&
                r["steps"] == refinement*case.steps && checked_balance_v100(r["balance"]) &&
                first(trace)["time_s"] == 0.0 && isapprox(last(trace)["time_s"],case.duration) &&
                last(trace)["mode"]["total"]/first(trace)["mode"]["total"] == r["growth"] >= 10 &&
                last(trace)["core_heat_J"]/first(trace)["core_heat_J"] == r["core_retention"] <= retention_limit,
                "D1 physical growth and thermal degradation on $key")
        end
        check_d_contrasts(report["contrasts"],selected,case,source["refined"])
        source
    else
        check_receipt(Tuple(report["training_cells"]) == case.cells && Tuple(report["refined_cells"]) == 2 .* case.cells &&
            report["steps"] == case.steps && report["initial_temperature_K"] == case.temperature,"C mesh/temperature")
        nothing
    end
    rows = report["rows"]
    weights = kind == "c" ? [row["tradeoff"] for row in rows] :
        [(row["heat_weight"],row["energy_weight"]) for row in rows]
    check_receipt(length(unique(weights)) == length(unique(r["seed"] for r in rows)) == length(rows) == 2,
        "optimizer seed coverage")
    ids = findall(r -> r["passed"] === true,rows)
    for i in ids
        row = rows[i]
        alpha,l = L5GPU.CPU3D.L5Alpha,row["layout"]
        digest = alpha.winding_sha256(row["wire_paths"])
        wires = L5GPU.native_windings_v100(alpha.FourierLayout(l["order"],l["segments"],l["coil_count"]),
            Float64.(row["parameters"]),row["wire_paths"],digest)
        check_receipt(checked_engineering_v100(row["engineering"],digest) &&
            all(k -> checked_balance_v100(row[k]),("coarse_balance","fine_balance")) &&
            all(x -> x >= 0,row["geometry_margins"]) && row["initial_parameters"] != row["parameters"] &&
            last(row["optimization_trace"]) < first(row["optimization_trace"]),"row $i engineering, optimization or balance")
        if kind == "c"
            samples = row["adjoint_samples"]
            check_receipt(2 <= row["iterations"] == length(row["physical_trace"]) <= length(samples) <= 3 &&
                all(s -> s["macro_steps"] == case.steps && s["max_nh"] >= 1 &&
                    s["max_nd"] >= 1 && s["microsteps"] >= 3case.steps &&
                    isfinite(s["seconds"]) && s["seconds"] > 0,samples),"C adjoint subdivisions and samples")
            trace = row["optimization_trace"]
            iteration = row["selected_iteration"]
            entry = length(trace)-length(row["physical_trace"])+iteration
            check_receipt(0 <= iteration <= length(row["physical_trace"]) &&
                entry == row["selected_trace_index"] && 1 <= entry <= length(trace) &&
                isapprox(trace[entry],row["selected_objective"];rtol=1e-12,atol=1e-14) &&
                row["selected_objective"] < first(trace),"C selected optimizer endpoint")
        end
        kind == "d" && check_receipt(length(row["gradient_seconds"]) == 2 &&
            length(row["optimization_trace"]) == 3,"D requires two accepted optimizer steps")
        margin = row["engineering"]["audit"]["worst_normalized_engineering_margin"]
        merit = kind == "c" ? c_receipt_merit(row,margin) : d_receipt_merit(row,margin,case,d1,wires)
        check_receipt(length(row["merit"]) == 5 && all(isfinite,merit) &&
            all(isapprox(a,b;rtol=1e-10,atol=1e-15) for (a,b) in zip(merit,row["merit"])),"row $i Pareto objectives")
    end
    ids = unique(i -> kind == "c" ? rows[i]["engineering"]["audit"]["winding_sha256"] : Tuple(rows[i]["merit"]),ids)
    front = ids[L5GPU.MHD.pareto_indices([rows[i]["merit"] for i in ids],[1,1,1,1,-1])]
    check_receipt(front == report["front"] && length(front) >= 2,"non-dominated front")
    return report
end

function store_v100_benchmark(output,row,hardware,kind,device,seconds)
    record = L5GPU.MHD.portable_mhd((;hardware...,row...,phase=3,gpus_used=1,device_uuid=device,
        elapsed_seconds=seconds,benchmark=kind,schema="l5_v100_benchmark_v1",
        physical_case=oracle_v100_case(v100_case(kind))))
    path = joinpath(output,"phase3-$kind.toml")
    L5GPU.MHD.write_mhd_receipt(path,record)
    if record["passed"]
        return verify_v100_benchmark(TOML.parsefile(path),kind,hardware)
    end
    return record
end

function run_v100_benchmark(f,output,hardware,kind)
    started = time_ns()
    report = f()
    CUDA.synchronize()
    return store_v100_benchmark(output,report,hardware,kind,string(CUDA.uuid(CUDA.device())),(time_ns()-started)*1e-9)
end

function main(args)
    length(args) == 1 && only(args) in ("d1","c","d") ||
        throw(ArgumentError("Usage: run_l5_alpha2b_v100.jl {d1|c|d}"))
    kind = only(args)
    verify_v100_calibration(REFERENCE)
    hardware = v100_hardware()
    if kind == "d1"
        report = L5GPU.benchmark_d1_v100()
        L5GPU.MHD.write_mhd_receipt(joinpath(OUTPUT,"phase3-d1.toml"),(;hardware...,report...,phase=3,gpus_used=1))
        return report.passed
    end
    benchmark = kind == "c" ? L5GPU.benchmark_c_v100 : L5GPU.benchmark_d_v100
    return run_v100_benchmark(benchmark,OUTPUT,hardware,kind)["passed"]
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS) ? 0 : 1)
end
