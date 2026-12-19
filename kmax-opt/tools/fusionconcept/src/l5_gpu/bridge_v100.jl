const V100_ORACLE_SCHEMA = "fusionconcept_l5_mhd3d_v100_oracle_v1"
const V100_C_METRICS = ("core_heat_J","sustained_heat_J","core_beta","core_mass_kg","perturbation_to_background")
const V100_D_METRICS = ("controlled_growth","core_retention","core_mass_retention","suppression","recovered_core_deficit")

function write_hashed_receipt(path,payload)
    m = L5GPU.MHD
    content = m.portable_mhd(payload)
    mktemp(dirname(path)) do temporary,io
        close(io)
        m.write_mhd_receipt(temporary,(;payload=content,sha256=m.payload_sha256(content)))
        mv(temporary,path;force=true)
    end
    return path
end

function read_hashed_receipt(path)
    record = TOML.parsefile(path)
    L5GPU.MHD.payload_sha256(record["payload"]) == record["sha256"] ||
        throw(ArgumentError("Portable receipt payload has a different SHA-256"))
    return record["payload"]
end

function representative_v100(report)
    report["passed"] === true && report["full_physics_verified_net_gain"] === false ||
        throw(ArgumentError("V100 oracle requires a passed finite-window benchmark"))
    i = report["representative"]
    i in report["front"] && length(unique(report["front"])) >= 2 ||
        throw(ArgumentError("V100 representative is missing from the qualified Pareto front"))
    row = report["rows"][i]
    row["passed"] === true || throw(ArgumentError("V100 representative failed its holdouts"))
    return row
end

function oracle_v100_case(case)
    coefficients(obj) = Dict{String,Any}(string(k)=>getproperty(obj,k) for k in fieldnames(typeof(obj)))
    common = (;case.cells,case.radius,case.rmin,case.half_length,case.core_radius,case.core_half_length,
        case.density,case.steps,physical_window_s=case.duration,case.periodic_z,
        wall=coefficients(case.wall),transport=coefficients(case.transport))
    case.kind == :C && return (;common...,case.temperature)
    return (;common...,case.seed_amplitude,case.peak_field,case.pinch_radius)
end

function oracle_v100_band(coarse,fine,fields)
    metrics(row) = Dict(k=>row[k] for k in fields)
    return (;coarse=metrics(coarse),refined=metrics(fine),
        discretization_error_band=Dict(k=>abs(fine[k]-coarse[k]) for k in fields))
end

function checked_balance_v100(raw)
    b = L5GPU.MHD.portable_mhd(raw)
    components = ("mass","axial_momentum","angular_momentum","total_energy")
    errors = [b[k]["relative_defect"] for k in components]
    return b["passed"] === true && b["full_physics_verified_net_gain"] === false &&
        b["numerical_floor_injection_J"] == 0.0 &&
        all(k -> b[k]["status"] == "within_tolerance" && b[k]["tolerance"] == 1e-6,components) &&
        all(e -> 0 <= e < 1e-6,errors) && maximum(errors) == b["max_relative_error"] &&
        b["axial_momentum"]["signed_contributions"]["coil_axial_impulse"] == b["coil_impulse_Ns"][3] &&
        b["angular_momentum"]["signed_contributions"]["coil_angular_impulse"] == b["coil_angular_impulse_Nms"]
end

function checked_engineering_v100(raw,checksum)
    e = L5GPU.MHD.portable_mhd(raw)
    a = e["audit"]
    native = a["engineering"]
    screens = native["screens"]
    required = ("radial_build","winding_pack_intersection",L5GPU.CPU3D.L5Alpha.L5_MAGNET_LIMITS...)
    return e["passed"] === true && e["qualified"] === true && isempty(a["engineering_violations"]) &&
        a["winding_sha256"] == checksum && a["field"]["status"] == "met" && a["field"]["native_roundtrip_exact"] === true &&
        native["native_paths_m_exact"] === true && native["magnet"]["status"] == "computed" &&
        all(k -> haskey(screens,k),required) && all(s -> s["status"] == "met",values(screens)) &&
        a["worst_normalized_engineering_margin"] isa Real && a["worst_normalized_engineering_margin"] >= 0
end

function oracle_trial_inputs(c,d)
    m = L5GPU.MHD
    c_study,d_study = m.portable_mhd(c),m.portable_mhd(d)
    cr,dr = representative_v100(c_study),representative_v100(d_study)
    function inputs(case,row)
        digest = L5GPU.CPU3D.L5Alpha.winding_sha256(row["wire_paths"])
        checked_engineering_v100(row["engineering"],digest) &&
            all(k -> checked_balance_v100(row[k]),("coarse_balance","fine_balance")) ||
            throw(ArgumentError("V100 representative failed mainline conservation or magnet engineering"))
        return (;model=oracle_v100_case(case),layout=row["layout"],parameters=row["parameters"],wire_paths=row["wire_paths"],
            winding_sha256=digest)
    end
    c_inputs = inputs(L5GPU.benchmark_c_case_v100(),cr)
    d_inputs = inputs(L5GPU.benchmark_d_case_v100(),dr)
    coarse_orbit,orbit = cr["coarse_boris"],cr["boris"]
    orbit["passed"] === true && coarse_orbit["convergence"] === true &&
        coarse_orbit["seed"] == orbit["seed"] && coarse_orbit["particles"] == orbit["particles"] || throw(ArgumentError("V100 representative failed matched alpha-orbit holdouts"))
    retentions(row) = Dict(k=>row[k]["fine"]["retention_fraction"] for k in ("vacuum","finite_beta"))
    boris = (;seed=orbit["seed"],particles=orbit["particles"],
        expected=oracle_v100_band(retentions(coarse_orbit),retentions(orbit),("vacuum","finite_beta")))
    # The measured D1 reference on each grid fixes the denominator in the D2
    # suppression and core-deficit metrics without rerunning the uncontrolled job.
    source = d_study["d1"]
    d1 = Dict(k=>(;mode_growth=source[k]["growth"],core_retention=source[k]["core_retention"])
        for k in ("coarse","refined"))
    d1_provenance = Dict(k=>source[k] for k in ("lsf_job_id","payload_sha256") if haskey(source,k))
    return (;schema=V100_ORACLE_SCHEMA,julia_version=string(VERSION),
        c=(;c_inputs...,boris,expected=oracle_v100_band(cr["coarse"]["controlled"],cr["fine"]["controlled"],V100_C_METRICS)),
        d=(;d_inputs...,d1,d1_provenance,gains=dr["gains"],gain_shape=dr["gain_shape"],electric_limit_V_m=dr["electric_limit_V_m"],
            expected=oracle_v100_band(dr["coarse"],dr["fine"],V100_D_METRICS)),
        full_physics_verified_net_gain=false,physics_gaps=L5GPU.CPU3D.REDUCED_PHYSICS_GAPS)
end

function replay_v100_metrics(expected,key,observed,fields)
    coarse,fine,band = expected["coarse"],expected["refined"],expected["discretization_error_band"]
    all(k -> band[k] == abs(fine[k]-coarse[k]),fields) ||
        throw(ArgumentError("V100 oracle refinement error band differs from measured values"))
    return maximum(fields) do field
        actual,value = getproperty(observed,Symbol(field)),expected[key][field]
        abs(actual-value)/max(abs(actual),abs(value),eps(Float64))
    end
end

function replay_oracle_truth(path)
    p = read_hashed_receipt(path)
    p["schema"] == V100_ORACLE_SCHEMA && p["julia_version"] == string(VERSION) &&
        p["full_physics_verified_net_gain"] === false || throw(ArgumentError("V100 oracle contract mismatch"))
    cpu = L5GPU.CPU3D
    alpha = cpu.L5Alpha
    layout(raw) = alpha.FourierLayout(raw["order"],raw["segments"],raw["coil_count"])
    c,d = p["c"],p["d"]
    c_case,d_case = L5GPU.benchmark_c_case_v100(),L5GPU.benchmark_d_case_v100()
    for (case,row) in ((c_case,c),(d_case,d))
        L5GPU.MHD.portable_mhd(oracle_v100_case(case)) == row["model"] ||
            throw(ArgumentError("V100 oracle mesh, physical window or model coefficients changed"))
    end
    c_layout = layout(c["layout"])
    c_parameters = Float64.(c["parameters"])
    c_paths,d_paths = get(c,"wire_paths",nothing),get(d,"wire_paths",nothing)
    c_wires = L5GPU.native_windings_v100(c_layout,c_parameters,c_paths,c["winding_sha256"])
    d_wires = L5GPU.native_windings_v100(layout(d["layout"]),Float64.(d["parameters"]),d_paths,d["winding_sha256"])
    gains = reshape(Float64.(d["gains"]),Tuple(d["gain_shape"]))
    drive = cpu.WallFeedback3D(gains,d["electric_limit_V_m"])
    engineering = (;c=cpu.engineering_3d(c_case,c_wires),d=cpu.engineering_3d(d_case,d_wires))
    engineering_passed = checked_engineering_v100(engineering.c,c["winding_sha256"]) &&
        checked_engineering_v100(engineering.d,d["winding_sha256"])
    rows = map(((1,"coarse"),(2,"refined"))) do (refinement,key)
        witness = (;paths=c_paths,digest=c["winding_sha256"])
        a = L5GPU.benchmark_c_trajectory_v100(c_case,c_layout,c_parameters;refinement,winding_witness=witness)
        b = L5GPU.benchmark_d_trajectory_v100(d_case;refinement,wires=d_wires,drive)
        d1 = d["d1"][key]
        comparison = cpu.d_comparison((;mode_growth=d1["mode_growth"],core_retention=d1["core_retention"]),b)
        error_c = replay_v100_metrics(c["expected"],key,a.metrics,V100_C_METRICS)
        error_d = replay_v100_metrics(d["expected"],key,comparison,V100_D_METRICS)
        c_balance,d_balance = cpu.audit_3d_trajectory(a),cpu.audit_3d_trajectory(b)
        ref = c["boris"]
        fresh = L5GPU.c_boris_v100(c_case,a;seed=ref["seed"],particles=ref["particles"])
        retention = (;vacuum=fresh.vacuum["fine"]["retention_fraction"],finite_beta=fresh.finite_beta["fine"]["retention_fraction"])
        orbit_error = replay_v100_metrics(ref["expected"],key,retention,("vacuum","finite_beta"))
        boris = (;retention...,passed=fresh.convergence && (refinement == 1 || fresh.passed) && iszero(orbit_error))
        passed = max(error_c,error_d) < 1e-12 && all(checked_balance_v100,(c_balance,d_balance)) &&
            boris.passed
        return (;refinement,c_cells=a.model.grid.cells,d_cells=b.model.grid.cells,error_c,error_d,
            c_balance,d_balance,boris,passed)
    end
    return (;passed=engineering_passed && all(x -> x.passed,rows),
        sha256=L5GPU.MHD.payload_sha256(p),gpus_used=1,rows,engineering,engineering_passed,
        full_physics_verified_net_gain=false)
end
