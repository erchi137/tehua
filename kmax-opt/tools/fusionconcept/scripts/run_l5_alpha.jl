if !isdefined(@__MODULE__, :L5Alpha)
    include(joinpath(@__DIR__, "..", "src", "l5", "L5Alpha.jl"))
end

using TOML

const L5_ROOT = normpath(joinpath(@__DIR__, ".."))
const L5_OUTPUT = joinpath("runs", "l5-alpha-validation")

function l5_output_dir(relative_path)
    isabspath(relative_path) && throw(ArgumentError("use a relative path inside runs/"))
    full = normpath(joinpath(L5_ROOT, relative_path))
    relative = relpath(full, L5_ROOT)
    parts = splitpath(relative)
    length(parts) > 1 && first(parts) == "runs" ||
        throw(ArgumentError("the output directory must be inside runs/"))
    # Validate existing ancestors before creating anything, including junctions.
    parent = full
    while !ispath(parent)
        parent = dirname(parent)
    end
    actual = splitpath(relpath(realpath(parent), realpath(L5_ROOT)))
    !isempty(actual) && (actual == ["."] || first(actual) == "runs") ||
        throw(ArgumentError("the output directory resolves outside runs/"))
    mkpath(full)
end

function write_l5_receipt(path, data)
    mktemp(dirname(path)) do temp_path, io
        TOML.print(io, data; sorted=true)
        close(io)
        mv(temp_path, path; force=true)
    end
    path
end

function l5_run_arguments(args; allow_quick)
    output = L5_OUTPUT
    quick = false
    i = 1
    while i <= length(args)
        if args[i] == "--output" && i < length(args)
            i += 1
            output = args[i]
        elseif args[i] == "--quick" && allow_quick
            quick = true
        else
            throw(ArgumentError("unexpected L5 argument $(args[i])"))
        end
        i += 1
    end
    (; output=l5_output_dir(output), quick)
end

function l5_run(args)
    options = l5_run_arguments(args; allow_quick=true)
    started = time_ns()
    report = L5Alpha.run_experiments(options.output; quick=options.quick)
    report["elapsed_seconds"] = (time_ns() - started) / 1e9
    report["julia_version"] = string(VERSION)
    path = write_l5_receipt(joinpath(options.output, "experiments.toml"), report)
    println("L5 experiments: ", relpath(path, L5_ROOT), "  passed=", report["passed"])
    (report["passed"] || options.quick) ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(l5_run(ARGS))
end
