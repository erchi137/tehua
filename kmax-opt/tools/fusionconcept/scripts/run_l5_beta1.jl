if !isdefined(@__MODULE__,:L5Hybrid)
    include(joinpath(@__DIR__,"..","src","l5_hybrid","L5Hybrid.jl"))
end

const BETA_H = L5Hybrid

function write_beta_study(output,name,f)
    before = time_ns()
    result = try
        f()
    catch err
        err isa InterruptException && rethrow()
        reason = BETA_H.Orbits.bridge_reason(err)
        report = (;passed=false,status="execution_error",exception=string(typeof(err)),reason,
            elapsed_seconds=(time_ns()-before)*1e-9)
        BETA_H.MHD.write_mhd_receipt(joinpath(output,name*".toml"),report)
        println(name," passed=false execution_error")
        flush(stdout)
        return report
    end
    elapsed = (time_ns()-before)*1e-9
    report = if name == "f1"
        (;result.passed,result.gates,result.radius_ratio,result.relative_differences,
            result.sampling_shift,result.grid_shift,result.support)
    elseif name in ("benchmark_e","benchmark_f")
        (;result.passed,result.front,result.rows,status=get(result,:status,"completed"))
    else
        result
    end
    BETA_H.MHD.write_mhd_receipt(joinpath(output,name*".toml"),(;report...,elapsed_seconds=elapsed))
    println(name," passed=",result.passed," elapsed_seconds=",round(elapsed;digits=3))
    flush(stdout)
    result
end

function run_beta1_studies(output)
    case_e,case_f = BETA_H.benchmark_e_case(),BETA_H.benchmark_f_case()
    e = write_beta_study(output,"benchmark_e",() -> BETA_H.run_study(case_e))
    GC.gc(false)
    f1 = write_beta_study(output,"f1",() -> BETA_H.f1_positive_control(case_f))
    f = if f1.passed
        write_beta_study(output,"benchmark_f",() -> BETA_H.run_study(case_f;f1))
    else
        blocked = (;passed=false,front=Int[],rows=(),status="f1_gate_failed")
        write_beta_study(output,"benchmark_f",() -> blocked)
    end
    bridge_ok = if e.passed && f.passed
        write_beta_study(output,"bridge",() -> BETA_H.run_hybrid_bridge(output,case_e,e,case_f,f)).passed
    else
        BETA_H.MHD.write_mhd_receipt(joinpath(output,"bridge.toml"),
            (;passed=false,status="awaiting_qualified_e_and_f",full_physics_verified_net_gain=false))
        false
    end
    (;e=e.passed,f=f.passed,bridge=bridge_ok)
end

if abspath(PROGRAM_FILE) == @__FILE__
    include("validate_l5_beta1.jl")
    result = validate_l5_beta1()
    print(BETA_H.MHD.canonical_toml(result))
    exit(result.passed ? 0 : 1)
end
