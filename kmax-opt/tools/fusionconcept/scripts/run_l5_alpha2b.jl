include(joinpath(@__DIR__,"..","src","l5_3d","L5MHD3D.jl"))

function run_d1_resolution(case,refinement)
    started = time_ns()
    try
        run = L5MHD3D.d_trajectory(case;refinement)
        (;L5MHD3D.d1_result(run)...,elapsed_seconds=(time_ns()-started)*1e-9)
    catch err
        err isa DomainError || rethrow()
        (; cells=refinement .* case.cells,steps=case.steps*refinement,passed=false,
            status="positivity_failure",context=err.val,reason=err.msg,elapsed_seconds=(time_ns()-started)*1e-9)
    end
end

function run_d1(case)
    rows = Vector{NamedTuple}(undef,2)
    Threads.@threads for refinement in eachindex(rows)
        rows[refinement] = run_d1_resolution(case,refinement)
    end
    (; benchmark="D1",passed=all(row -> row.passed,rows),rows)
end

function run_alpha2b_args(args)
    length(args) in (1,4) || throw(ArgumentError("usage: run_l5_alpha2b.jl C|D|D1 [Nr Nz Nφ]"))
    cmd = uppercase(args[1])
    cmd in ("C","D","D1") || throw(ArgumentError("expected C, D or D1"))
    new_case = cmd == "C" ? L5MHD3D.benchmark_c_case : L5MHD3D.benchmark_d_case
    case = if length(args) == 1
        new_case()
    else
        cells = Tuple(parse.(Int,args[2:4]))
        minimum(cells[1:2]) >= 4 && cells[3] >= 12 || throw(ArgumentError("benchmark requires a resolved 3D grid"))
        new_case(;cells)
    end
    cmd == "D1" && return run_d1(case)
    if cmd == "C"
        r = L5MHD3D.run_benchmark_c(case)
        return (;benchmark=cmd,cells=case.cells,r.passed,r.front,rows=L5MHD3D.c_summary.(r.rows))
    end
    r = L5MHD3D.run_benchmark_d(case)
    (;benchmark=cmd,cells=case.cells,r.passed,r.d1,r.front,rows=L5MHD3D.d_summary.(r.rows))
end

if abspath(PROGRAM_FILE) == @__FILE__
    report = run_alpha2b_args(ARGS)
    print(L5MHD3D.L5MHD.canonical_toml(report))
    exit(report.passed ? 0 : 1)
end
