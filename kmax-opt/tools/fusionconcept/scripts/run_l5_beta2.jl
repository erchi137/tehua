using LinearAlgebra

isdefined(@__MODULE__, :L5Gyrokinetic) ||
    include(joinpath(@__DIR__, "..", "src", "l5_gyrokinetic", "L5Gyrokinetic.jl"))
const RunBeta2 = L5Gyrokinetic

function run_l5_beta2(output; duration=100.0, amplitude=1.0, iterations=3)
    BLAS.set_num_threads(1)
    mkpath(output)
    started = time_ns()
    benchmark = RunBeta2.benchmark_g(; duration, amplitude, iterations)
    elapsed_seconds = (time_ns() - started) * 1e-9
    numerical_results = joinpath(output, "benchmark_g.toml")
    RunBeta2.GK_RECEIPTS.write_mhd_receipt(numerical_results, (;benchmark..., elapsed_seconds))
    println("Benchmark G passed=", benchmark.passed, " elapsed_seconds=", round(elapsed_seconds; digits=3))
    flush(stdout)
    replay = if benchmark.passed
        oracle = joinpath(output, "gyrokinetic_transport_oracle_truth.toml")
        RunBeta2.export_gk_oracle(oracle, benchmark)
        RunBeta2.replay_gk_oracle(oracle)
    else
        (;passed=false, status="Benchmark G did not qualify an oracle")
    end
    RunBeta2.GK_RECEIPTS.write_mhd_receipt(joinpath(output, "oracle_replay.toml"), replay)
    (;passed=benchmark.passed && replay.passed, benchmark, replay, elapsed_seconds)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 2 && ARGS[1] == "--replay"
        BLAS.set_num_threads(1)
        result = RunBeta2.replay_gk_oracle(ARGS[2])
        println("Benchmark G oracle replay passed=", result.passed)
    elseif isempty(ARGS)
        output = joinpath(@__DIR__, "..", "runs", "l5-beta2-validation")
        result = run_l5_beta2(output)
    else
        throw(ArgumentError("expected no arguments or --replay <oracle>"))
    end
    exit(result.passed ? 0 : 1)
end
