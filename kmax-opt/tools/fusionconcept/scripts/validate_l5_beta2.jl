using LinearAlgebra

include("run_l5_beta2.jl")
include(joinpath(@__DIR__, "..", "test", "l5_beta2.jl"))

function beta2_core_receipt(output)
    BLAS.set_num_threads(1)
    mkpath(output)
    began = time_ns()
    core = run_beta2_core_tests()
    case = RunBeta2.benchmark_g_start()
    branches = RunBeta2.gk_branch_scan(RunBeta2.benchmark_g_tube(case,case.parameters,9),
        RunBeta2.benchmark_g_scales(case),(0.4,0.65))
    metrics = (; landau=core.landau, core.tangents, core.frozen_field_error,
        electron_and_electromagnetic_spectra=branches,
        neoclassical=(;core.neo.coefficient, core.neo.refinement, core.neo.tangent_error,
            core.neo.inverse_collision_error, core.neo.parallel,
            ambipolar_residual=core.neo.baseline.ambipolar_residual),
        itg=core.itg, free_energy=(; independent_balance=core.gyrokinetic.trajectory.balance.relative_defect,
            core.gyrokinetic.trajectory.numerical_floor_injection_J, core.gyrokinetic.bracket_norm,
            core.gyrokinetic.transfer, core.gyrokinetic.rhs_error, core.gyrokinetic.flux_error), elapsed_seconds=(time_ns() - began) * 1e-9)
    RunBeta2.GK_RECEIPTS.write_mhd_receipt(joinpath(output, "core_checks.toml"), metrics)
    metrics
end

function validate_l5_beta2(output)
    began = time_ns()
    beta2_core_receipt(output)
    result = run_l5_beta2(output)
    validation = (; result.passed, core_tests_passed=true, benchmark_g_passed=result.benchmark.passed,
        oracle_replay_passed=result.replay.passed,
        elapsed_seconds=(time_ns() - began) * 1e-9, full_physics_verified_net_gain=false)
    RunBeta2.GK_RECEIPTS.write_mhd_receipt(joinpath(output, "validation.toml"), validation)
    validation
end

if abspath(PROGRAM_FILE) == @__FILE__
    output = joinpath(@__DIR__, "..", "runs", "l5-beta2-validation")
    result = validate_l5_beta2(output)
    println("L5 beta2 passed=", result.passed, " elapsed_seconds=", round(result.elapsed_seconds; digits=3))
    exit(result.passed ? 0 : 1)
end
