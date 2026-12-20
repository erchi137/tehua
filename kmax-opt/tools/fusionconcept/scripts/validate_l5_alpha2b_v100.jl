using TOML
using SHA

const V100_REPO = dirname(@__DIR__)
const V100_BASELINE = "b4158e267b0aa602bb031c1318d903a493ab5b09"
const V100_BRANCH = "l5-alpha2b-v100"
const V100_OUTPUT = get(ENV,"L5_V100_OUTPUT",joinpath(V100_REPO,"runs","l5-alpha2b-v100-validation"))
const V100_GRIDS = ((16,16,12),(32,32,24),(64,64,32),(128,128,64))
# Verified against the 4464457 deployment archive and the historical source manifest.
const V100_CALIBRATED_KERNELS = Dict(
    "state_gpu.jl"=>"550f087df6ebf610ed2153e99b19fd16e651eebf29c5e5d8e4c24d722266e287",
    "kernels_forward.jl"=>"f4a45228258772741473b7aaf1cd370fdaa57495c09dc21c19694552897a2505",
    "kernels_adjoint.jl"=>"b3424ec45d87e2558fa6e33e871ce3ddd2c72d3cd9d84cf09ad32495bcb2fdf9")
const V100_CALIBRATION_FILES = Dict(
    "v100_hardware_benchmark.toml"=>"da5b5a0c7e551c77dce7481b963cade0ae704de5951ad5232b33516bce421528",
    "phase2-validation.toml"=>"deb92f931d5d005aa4aa6f433602db3ffc6d78568e71a0cfb69f2ae112f1d584")
const V100_ALLOWED_PATHS = Set((
    "docs/ROOT_CAUSES_AND_BLACKLIST.md",
    "src/l5_gpu/Project.toml","src/l5_gpu/L5GPU.jl","src/l5_gpu/state_gpu.jl",
    "src/l5_gpu/kernels_forward.jl","src/l5_gpu/kernels_adjoint.jl",
    "src/l5_gpu/dual_v100.jl","src/l5_gpu/experiments_v100.jl","src/l5_gpu/bridge_v100.jl",
    "scripts/run_l5_alpha2b_v100.jl","scripts/validate_l5_alpha2b_v100.jl",
    "scripts/lsf_l5_alpha2b_v100.sh","test/l5_alpha2b_v100.jl"))

require_gate(condition,message) = condition || error(message)
git_text(args...) = read(Cmd(["git","-C",V100_REPO,collect(args)...]),String)
git_paths(args...) = String.(split(git_text(args...),Char(0);keepempty=false))

function l5_gpu_hygiene(output=V100_OUTPUT)
    branch = strip(git_text("branch","--show-current"))
    require_gate(branch == V100_BRANCH,"unexpected local branch")
    base = Cmd(["git","-C",V100_REPO,"merge-base","--is-ancestor",V100_BASELINE,"HEAD"])
    require_gate(success(base),"the required CPU baseline is not an ancestor")
    tracked = git_paths("ls-files","-z")
    new_paths = git_paths("ls-files","--others","--exclude-standard","-z")
    changed = union(git_paths("diff","--name-only","--no-renames","-z",V100_BASELINE,"--"),
        git_paths("diff","--cached","--name-only","--no-renames","-z",V100_BASELINE,"--"),new_paths)
    unlisted = sort(setdiff(changed,V100_ALLOWED_PATHS))
    require_gate(isempty(unlisted),"paths outside the GPU allowlist: $(join(unlisted,", "))")
    bad_artifacts = filter(p -> startswith(p,"runs/") || endswith(p,".jls") || endswith(p,".lsf"),tracked)
    require_gate(isempty(bad_artifacts),"generated artifacts are staged or tracked")

    bare_handler = r"(?m)^\s*catch(?:\s*;)?\s*(?:#.*)?$"
    hidden_api = r"\bF\._[\w]+"
    dynamic_code = r"\bMeta\s*\.\s*parse\w*\b|[@]eval\b|\b(?:eval|include_string)\s*\("
    host_path = r"(?i)(?:\b[a-z]:[\\/]|(?<![\w/])/(?:home|work|mnt|users|scratch|tmp|var|opt)/|file:/{3}|(?<!\\)\\\\[a-z0-9_.-]+[\\/])"
    for p in union(tracked,new_paths)
        path = joinpath(V100_REPO,p)
        isfile(path) || continue
        affected = p in V100_ALLOWED_PATHS
        affected || endswith(p,".jl") || continue
        solver = startswith(p,"src/")
        script = startswith(p,"scripts/")
        solver || script || affected || continue
        code = read(path,String)
        require_gate(!affected || !occursin(host_path,code),"absolute machine path in $p")
        endswith(p,".jl") || continue
        require_gate(!(solver || affected) || !occursin(bare_handler,code),"bare exception handler in $p")
        require_gate(!(script || affected) || !occursin(hidden_api,code),"private mainline API in $p")
        require_gate(!occursin(dynamic_code,code),"dynamic source evaluation in $p")
        if startswith(p,"src/l5_gpu/")
            require_gate(!occursin(r"\bFloat32\b|\ballowscalar\s*\(\s*true\b",code),"reduced precision or scalar GPU access in $p")
            require_gate(!occursin(r"CUDA\s*\.\s*[@]atomic\b|\bKernelTape\b",code),
                "GPU sources violate the analytical gather requirement in $p")
        end
    end
    audited_receipts = 0
    directories = isdir(output) ? [output] : String[]
    while !isempty(directories)
        dir = pop!(directories)
        for path in readdir(dir;join=true)
            name = basename(path)
            if isdir(path)
                historical = dir == output && (name == "bootstrap" || occursin(r"^(?:cold|[cd]2?-probe|[cd]-retest)-",name))
                historical || islink(path) || push!(directories,path)
            elseif endswith(name,".jl")
                helper = read(path,String)
                relative = relpath(path,output)
                require_gate(!occursin(dynamic_code,helper) && !occursin(bare_handler,helper) &&
                    !occursin(hidden_api,helper) && !occursin(host_path,helper),
                    "invalid validation helper $relative")
            elseif endswith(name,".toml") || endswith(name,".log")
                require_gate(!occursin(host_path,read(path,String)),"absolute local path in receipt $(relpath(path,output))")
                audited_receipts += 1
            end
        end
    end
    Dict("passed"=>true,"branch"=>String(branch),"baseline"=>V100_BASELINE,
        "changed_paths"=>sort!(collect(changed)),"portable_receipts_audited"=>audited_receipts)
end

function read_v100_receipt(output,filename)
    receipt = TOML.parsefile(joinpath(output,filename))
    require_gate(receipt["passed"] === true && receipt["gpus_used"] == 1,
        "$filename did not pass on exactly one GPU")
    receipt
end

function verify_v100_calibration(reference)
    for (name,digest) in V100_CALIBRATED_KERNELS
        actual = open(sha256,joinpath(V100_REPO,"src","l5_gpu",name))
        require_gate(bytes2hex(actual) == digest,"calibrated kernel changed: $name")
    end
    for (name,digest) in V100_CALIBRATION_FILES
        require_gate(open(io -> bytes2hex(sha256(io)),joinpath(reference,name)) == digest,
            "calibration receipt differs from job 4464457: $name")
    end
    signed = TOML.parsefile(joinpath(reference,"v100_hardware_benchmark.toml"))
    hardware = signed["payload"]
    canonical = sprint(io -> TOML.print(io,hardware;sorted=true))
    require_gate(bytes2hex(sha256(canonical)) == signed["sha256"],"hardware payload digest mismatch")
    p2 = read_v100_receipt(reference,"phase2-validation.toml")
    job = hardware["lsf_job_id"]
    forward = hardware["forward"]
    require_gate(job == 4464457 && hardware["gpus_used"] == 1 && occursin("V100",hardware["gpu_model"]) &&
        p2["phase"] == 2 && p2["gpu_execution_measured"] && p2["memory"] == hardware["revolve"] &&
        length(forward) == length(p2["memory"]) == length(V100_GRIDS) &&
        all(r -> r["passed"] && r["lsf_job_id"] == job && r["node"] == hardware["node"],
            vcat(forward,p2["memory"])) &&
        all(Tuple(r["cells"]) == grid && r["relative_final_state_error"] < 1e-12 for (r,grid) in zip(forward,V100_GRIDS)) &&
        all(Tuple(r["cells"]) == grid && 0 < r["peak_process_vram_bytes"] < 8e9 for (r,grid) in zip(p2["memory"],V100_GRIDS)),
        "original V100 calibration is incomplete")
    return (;passed=true,source_lsf_job_id=job,source_node=hardware["node"],
        core_sha256=V100_CALIBRATED_KERNELS,receipt_sha256=V100_CALIBRATION_FILES,
        hardware_payload_sha256=signed["sha256"])
end

function verify_phase1_receipts(output=V100_OUTPUT)
    forward = read_v100_receipt(output,"phase1-forward.toml")
    require_gate(forward["normalized_linf_limit"] == forward["significant_pointwise_limit"] == 1e-12 &&
        forward["reference_fraction_cutoff"] == 1e-2,"unexpected forward tolerance")
    cases = Dict(row["case"]=>row for row in forward["cases"])
    require_gate(Set(keys(cases)) == Set(("nonplanar_coil","periodic_feedback")),
        "both full physical trajectories must be verified")
    for (label,row) in cases
        fields = row["fields"]
        require_gate(row["passed"] === true && length(fields) == 9 &&
            all(f -> f["linf"] < 1e-12 && f["significant_pointwise_max"] < 1e-12,fields),
            "forward precision failed for $label")
        require_gate(length(row["balance_errors"]) == 4 && maximum(row["balance_errors"]) < 1e-12 &&
            row["div_background"] < 1e-14 && row["div_perturbation"] < 1e-13 &&
            iszero(row["numerical_floor_injection_J"]), "conservation or divergence failed for $label")
        worst = fields[argmax(map(f -> f["raw_pointwise_max"],fields))]
        require_gate(row["raw_pointwise_max"] == worst["raw_pointwise_max"] &&
            row["raw_worst_index"] == worst["raw_worst_index"] &&
            row["raw_worst_field"] == worst["field"], "missing worst raw point for $label")
    end
    worst = forward["cases"][argmax(map(row -> row["raw_pointwise_max"],forward["cases"]))]
    require_gate(forward["raw_pointwise_max"] == worst["raw_pointwise_max"] &&
        forward["raw_worst_index"] == worst["raw_worst_index"] &&
        forward["raw_worst_case"] == worst["case"] &&
        forward["raw_worst_field"] == worst["raw_worst_field"],"global raw point audit differs")

    invariants = read_v100_receipt(output,"phase1-invariants.toml")
    node = forward["node"]
    require_gate(!isempty(node) && invariants["node"] == node, "physical receipts disagree on the execution node")
    require_gate(invariants["zero_force_equilibrium_drift"] < 1e-14, "equilibrium drift exceeds the limit")
    whistler = invariants["whistler"]
    require_gate(length(whistler) == 2 && whistler[2]["error"] < 0.02 &&
        whistler[2]["error"] < whistler[1]["error"]/3 &&
        all(r -> 0.98 < r["amplitude"] < 1.02 && r["divergence"] < 1e-13,whistler),
        "Whistler dispersion needs two converging grids")
    biermann = invariants["biermann"]
    require_gate(length(biermann) == 2 && biermann[2]["error"] < 0.005 &&
        biermann[2]["error"] < biermann[1]["error"]/3 && all(r -> r["balance"] < 1e-10,biermann),
        "Biermann battery needs two converging grids")

    calibration = [read_v100_receipt(output,"phase1-calibration-$i.toml") for i in eachindex(V100_GRIDS)]
    for (grid,row) in zip(V100_GRIDS,calibration)
        require_gate(row["node"] == node && Tuple(row["cells"]) == grid && occursin("V100",row["gpu"]) &&
            get(row,"timing_contract","") == "warmed_same_path_cpu_replicas_cfl_v2" &&
            row["cpu_affinity_logical_cores"] >= row["cpu_threads"] && row["cpu_parallel_process_seconds"] > 0 &&
            isapprox(row["cpu_parallel_total_ms"],
                row["cpu_parallel_ms_per_step"]*row["steps"]*row["cpu_threads"]; rtol=1e-14) &&
            row["cpu_threads"] > 1 && row["relative_final_state_error"] < 1e-12 &&
            row["significant_pointwise_max"] < 1e-12 && length(row["raw_worst_index"]) == 3 &&
            row["steps"] >= 3 && 0 < row["peak_gpu_process_bytes"] <= 16*1024^3 &&
            all(k -> isfinite(row[k]) && row[k] > 0,
                ("gpu_median_ms","cpu_single_thread_median_ms","cpu_parallel_ms_per_step",
                 "speedup_vs_one_cpu_core","speedup_vs_parallel_cpu_throughput")),
            "incomplete hardware calibration for $grid")
    end
    suite = read_v100_receipt(output,"phase1-validation.toml")
    require_gate(suite["node"] == node && suite["gpu_execution_measured"] === true &&
        suite["calibrations"] == calibration,"hardware measurements do not match the suite index")
    suite
end

function verify_adjoint_comparison(row,limit)
    fields = row["fields"]
    require_gate(!isempty(fields) && row["passed"] === true && row["limit"] == limit &&
        row["reference_fraction_cutoff"] == 1e-2 &&
        all(f -> 0 <= f["linf"] < limit && 0 <= f["significant_pointwise_max"] < limit,fields) &&
        row["linf"] == maximum(f -> f["linf"],fields) &&
        row["significant_pointwise_max"] == maximum(f -> f["significant_pointwise_max"],fields),
        "adjoint comparison exceeds the peak-normalized or significant-point threshold")
    worst = fields[argmax(map(f -> f["raw_pointwise_max"],fields))]
    require_gate(row["raw_pointwise_max"] == worst["raw_pointwise_max"] &&
        row["raw_worst_field"] == worst["field"] && row["raw_worst_index"] == worst["raw_worst_index"] &&
        row["raw_worst_cpu"] == worst["raw_worst_cpu"] && row["raw_worst_gpu"] == worst["raw_worst_gpu"],
        "adjoint comparison is missing its unfiltered worst point")
    return true
end

function verify_phase2_receipts(output=V100_OUTPUT)
    verify_phase1_receipts(output)
    transport = read_v100_receipt(output,"phase2-transport-transpose.toml")
    require_gate(Set(Tuple(row["cells"]) for row in transport["cases"]) == Set(((7,5,12),(6,5,12))) &&
        all(row -> verify_adjoint_comparison(row,1e-11),transport["cases"]),
        "isolated transport-face transpose gate is incomplete")
    transposes = read_v100_receipt(output,"phase2-spatial-transposes.toml")
    spatial_metrics = ("faraday","divergence","background","current","primitive_energy","primitive_fraction",
        "thermal_energy","thermal_fraction","poynting","uct")
    require_gate(Set(row["case"] for row in transposes["cases"]) == Set(("finite_annulus","periodic_axis")) &&
        all(row -> all(k -> verify_adjoint_comparison(row[k],1e-11),spatial_metrics),transposes["cases"]),
        "spatial component transposes exceed the CPU agreement gate")
    rhs = read_v100_receipt(output,"phase2-rhs-transposes.toml")
    require_gate(all(verify_adjoint_comparison(rhs[case][part],1e-11)
        for case in ("annulus","axis_feedback"),part in ("ideal","nonideal")),
        "spatial right-hand-side transposes exceed the CPU agreement gate")
    trajectory = read_v100_receipt(output,"phase2-trajectory-adjoint.toml")
    require_gate(Set(row["rmin"] for row in trajectory["cases"]) == Set((0.0,0.35)),
        "two independent trajectory geometries are required")
    for row in trajectory["cases"]
        verify_adjoint_comparison(row["vs_cpu"],1e-11)
        verify_adjoint_comparison(row["vs_full_tape"],1e-12)
        require_gate(Set(keys(row["vs_finite_difference"])) == Set(("coil","wall")) &&
            all(e -> 0 <= e < 1e-6,values(row["vs_finite_difference"])),
            "trajectory comparison failed for centered finite differences")
        require_gate(0 < row["peak_slots"] <= ndigits(row["steps"];base=2) < row["full_tape_slots"] &&
            row["full_tape_slots"] == row["steps"] && row["recomputed_steps"] > 0,
            "trajectory replay did not use logarithmic checkpoints")
        for parameter in ("coil","wall")
            gradient = row[parameter*"_gradient"]
            reference = row["cpu_"*parameter*"_gradient"]
            differences = row["central_"*parameter*"_gradient"]
            require_gate(!isempty(gradient) && length(gradient) == length(reference) == length(differences) &&
                all(isfinite,gradient) && all(isfinite,reference) && all(isfinite,differences),
                "the stored $parameter checks omit one or more parameter gradients")
            relative = (a,b) -> abs(a-b)/max(abs(a),abs(b),eps(Float64))
            require_gate(maximum(map(relative,gradient,differences)) < 1e-6,
                "a stored $parameter gradient exceeds its comparison threshold")
        end
    end
    memory = [read_v100_receipt(output,"phase2-revolve-memory-$i.toml") for i in eachindex(V100_GRIDS)]
    for (grid,row) in zip(V100_GRIDS,memory)
        require_gate(Tuple(row["cells"]) == grid && row["steps"] > 1 && row["recomputed_steps"] > 0 &&
            row["peak_slots"] <= ndigits(row["steps"];base=2) && 0 < row["peak_process_vram_bytes"] < 8e9 &&
            row["same_schedule_cpu_payload_projection_bytes"] > 0 &&
            row["baseline_512_step_peak_projection_bytes"] > 0 && row["elapsed_seconds"] > 0,
            "missing or invalid measured V100 Revolve receipt for $grid")
    end
    return Dict("phase"=>2,"gpus_used"=>1,"passed"=>true,"gpu_execution_measured"=>true,
        "transport_transpose"=>transport,"spatial_transposes"=>transposes,"rhs_transposes"=>rhs,
        "trajectory"=>trajectory,"memory"=>memory)
end


function assert_portable_output(output)
    portable = r"(?i)(?<![a-z0-9])(?:[a-z]:[\\/]|/(?:home|work|mnt|users|scratch|tmp|var|opt|usr|etc)/)"
    for path in readdir(output;join=true)
        isfile(path) && endswith(path,".toml") || continue
        require_gate(!occursin(portable,read(path,String)),"absolute path found in $(basename(path))")
    end
    return true
end

function cold_v100_validation()
    output = V100_OUTPUT
    require_gate(isempty(readdir(output)),"Cold acceptance requires an empty receipt directory")
    start = parse(Float64,ENV["L5_V100_COLD_EPOCH"])
    hardware = v100_hardware()
    devices = collect(CUDA.devices())
    CUDA.device!(first(devices))
    for name in keys(V100_CALIBRATION_FILES)
        cp(joinpath(REFERENCE,name),joinpath(output,name))
    end
    reuse = verify_v100_calibration(output)
    L5GPU.MHD.write_mhd_receipt(joinpath(output,"calibration_reuse.toml"),reuse)
    smoke_seconds = @elapsed smoke = only(phase1_ct_probe(L5GPU;smoke=true))
    println("calibration_reused_job=$(reuse.source_lsf_job_id) gpu_smoke_seconds=$smoke_seconds")
    flush(stdout)
    pair_start = time_ns()
    c,d = L5GPU.run_v100_pair(
        () -> run_v100_benchmark(L5GPU.benchmark_c_v100,output,hardware,"c"),
        () -> run_v100_benchmark(L5GPU.benchmark_d_v100,output,hardware,"d"),devices)
    pair_wall_seconds = (time_ns()-pair_start)*1e-9
    CUDA.device!(first(devices))
    oracle_replayed = false
    if c["passed"] && d["passed"]
        truth = joinpath(output,"mhd3d_v100_oracle_truth.toml")
        write_hashed_receipt(truth,oracle_trial_inputs(c,d))
        replay = replay_oracle_truth(truth)
        L5GPU.MHD.write_mhd_receipt(joinpath(output,"mhd3d_v100_oracle_replay.toml"),replay)
        oracle_replayed = replay.passed
    end
    portable = assert_portable_output(output)
    elapsed = time()-start
    gates = (;phase1=reuse.passed,phase2=reuse.passed,gpu_smoke=smoke["exact_cpu_faraday_match"],
        benchmark_c=c["passed"],benchmark_d=d["passed"],
        mainline_and_oracle=oracle_replayed,portability=portable)
    passed = all(values(gates))
    validation = (;hardware...,gpu_execution_measured=true,passed,elapsed_seconds=elapsed,gates,smoke,smoke_seconds,
        calibration_lsf_job_id=reuse.source_lsf_job_id,
        pair_wall_seconds,full_physics_verified_net_gain=false)
    L5GPU.MHD.write_mhd_receipt(joinpath(output,"validation.toml"),validation)
    return passed
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--hygiene"]
        TOML.print(stdout,l5_gpu_hygiene();sorted=true)
    elseif ARGS == ["--check-calibration"]
        reuse = verify_v100_calibration(get(ENV,"L5_V100_REFERENCE",V100_OUTPUT))
        TOML.print(stdout,Dict(string(k)=>v for (k,v) in pairs(reuse));sorted=true)
    elseif ARGS == ["--phase1-receipts"]
        TOML.print(stdout,verify_phase1_receipts();sorted=true)
    elseif ARGS == ["--phase2-receipts"]
        TOML.print(stdout,verify_phase2_receipts();sorted=true)
    elseif ARGS == ["--write-phase2-receipt"]
        receipt = verify_phase2_receipts()
        open(joinpath(V100_OUTPUT,"phase2-validation.toml"),"w") do io
            TOML.print(io,receipt;sorted=true)
        end
        println("phase2_receipts_passed=true")
    elseif ARGS == ["--cold"]
        include(joinpath(V100_REPO,"test","l5_alpha2b_v100.jl"))
        include(joinpath(@__DIR__,"run_l5_alpha2b_v100.jl"))
        exit(cold_v100_validation() ? 0 : 1)
    else
        error("Usage: validate_l5_alpha2b_v100.jl --hygiene | --check-calibration | --phase1-receipts | --phase2-receipts | --write-phase2-receipt | --cold")
    end
end
