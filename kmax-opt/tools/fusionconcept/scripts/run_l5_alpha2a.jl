include(joinpath(@__DIR__,"..","src","l5_mhd","L5MHD.jl"))

const L5_ALPHA2A_ROOT = dirname(@__DIR__)

function run_l5_alpha2a(args)
    length(args) <= 1 || throw(ArgumentError("usage: run_l5_alpha2a.jl [A|B]"))
    cases = L5MHD.benchmark_cases()
    if !isempty(args)
        args[1] in ("A","B") || throw(ArgumentError("benchmark must be A or B"))
        cases = filter(case -> string(case.kind) == args[1],cases)
    end
    deadline = time_ns()+UInt64(16*60*1_000_000_000)
    results = [L5MHD.run_benchmark(case;iterations=16,outer_passes=1,deadline_ns=deadline) for case in cases]
    print(L5MHD.canonical_toml((results=results,)))
    all(result -> result.passed,results) ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(run_l5_alpha2a(ARGS))
end
