const L5_VALIDATION_STARTED_NS = time_ns()
const L5_SOURCE_BASELINE = "5023dc53ceee75acb1e6ff0fa6d77a814f03ac61"
include(joinpath(@__DIR__, "run_l5_alpha.jl"))
include(joinpath(@__DIR__, "..", "test", "l5_alpha.jl"))

function l5_git(args...)
    read(Cmd(Cmd(["git", args...]); dir=L5_ROOT), String)
end

function l5_hygiene()
    local_files = filter(path -> endswith(path, ".jl"),
        filter(!isempty, split(l5_git("ls-files", "--cached", "--others", "--exclude-standard",
            "--", "src", "scripts", "test/l5_alpha.jl"), '\n')))
    bare_catch = String[]
    internal_script_calls = String[]
    parsing_or_eval = String[]
    for path in local_files
        source = read(joinpath(L5_ROOT, path), String)
        startswith(path, "src/") &&
            occursin(r"(?m)^\h*catch\h*(?:#[^\r\n]*)?\r?$", source) && push!(bare_catch, path)
        startswith(path, "scripts/") && occursin(r"\bF\._\w+", source) &&
            push!(internal_script_calls, path)
        occursin(r"\bMeta\s*\.\s*parse\b|@[e]val\b|\beval\s*\(", source) && push!(parsing_or_eval, path)
    end
    tracked_artifacts = filter(!isempty, split(l5_git("ls-files", "--", "runs/", "*.jls"), '\n'))
    changed_core = filter(!isempty, split(l5_git("diff", "--name-only", L5_SOURCE_BASELINE, "--", "src", ":(exclude)src/l5/**",
        "Project.toml", "test/stage3.jl", "test/stage92.jl"), '\n'))
    paths = filter(!isempty, split(l5_git("diff", "--name-only", L5_SOURCE_BASELINE) *
        l5_git("ls-files", "--others", "--exclude-standard"), '\n'))
    scope_exceptions = filter(paths) do path
        !startswith(path, "src/l5/") && !(path in ("scripts/run_l5_alpha.jl",
            "scripts/validate_l5_alpha.jl", "test/l5_alpha.jl"))
    end
    branch = strip(l5_git("branch", "--show-current"))
    (; branch, baseline=L5_SOURCE_BASELINE, bare_catch, internal_script_calls,
        parsing_or_eval, tracked_artifacts, changed_core, scope_exceptions, passed=branch == "l5-alpha" &&
        all(isempty, (bare_catch, internal_script_calls, parsing_or_eval, tracked_artifacts, changed_core,
            scope_exceptions)))
end

function contains_machine_path(value)
    value isa AbstractDict && return any(contains_machine_path, keys(value)) ||
        any(contains_machine_path, values(value))
    value isa AbstractVector && return any(contains_machine_path, value)
    value isa AbstractString && return occursin(r"(?i)(?:\b[A-Z]:[\\/]|^/|^\\\\)", value)
    false
end

function log_has_machine_path(log)
    occursin(r"(?im)\b[A-Z]:[\\/]|(?:^|[\s\"'])\\\\[^\s]+|(?:^|[\s\"'])/(?:[^/\s:]+/)+[^\s:]+", log)
end

function portable_regression_log(path, raw_path, scratch)
    log = read(raw_path, String)
    # Most-specific root first. Stack traces may use the alternate separator.
    roots = [(scratch, "regression-scratch"), (L5_ROOT, "workspace"),
        (dirname(Sys.BINDIR), "julia-runtime"), (tempdir(), "system-temp")]
    sort!(roots; by=entry -> -length(first(entry)))
    for (root, label) in roots
        prefix = rstrip(root, ('/', '\\'))
        isempty(prefix) && continue
        for spelling in unique([prefix, replace(prefix, '\\' => '/'), replace(prefix, '/' => '\\')])
            log = replace(log, spelling => label)
        end
    end
    mktemp(dirname(path)) do temporary, io
        write(io, log)
        close(io)
        mv(temporary, path; force=true)
    end
end

function nonportable_outputs(directory, files=filter(file -> isfile(joinpath(directory, file)), readdir(directory)))
    failed = String[]
    for file in files
        basename(file) == file || throw(ArgumentError("expected an exported file name"))
        path = joinpath(directory, file)
        nonportable = endswith(file, ".toml") ? contains_machine_path(TOML.parsefile(path)) :
            endswith(file, ".log") && log_has_machine_path(read(path, String))
        nonportable && push!(failed, file)
    end
    sort!(failed)
end

function l5_closed_core_evidence(experiments)
    reference = L5Alpha.default_bridge_reference()["geometry"]["radial_build"]
    hardware = filter(!=("sol_m"), L5Alpha.L5_BUILD_LAYERS)
    rows = Dict{String,Any}[]
    for representative in experiments["mainline_representatives"]
        representative["kind"] == "closed" || continue
        audit = representative["audit"]
        core = get(audit, "closed_core", Dict())
        row = Dict{String,Any}("id" => representative["id"], "passed" => false,
            "measurement_status" => get(core, "status", "missing"),
            "conservation_status" => get(audit["concept"], "conservation_status", "unknown"))
        push!(rows, row)
        get(core, "status", "missing") == "met" || continue
        trial = findfirst(t -> t["status"] == "met" && t["radius_m"] == core["core_radius_m"], core["trials"])
        trial === nothing && continue
        evidence = core["trials"][trial]
        contours = evidence["poincare_contours"]
        engineering = audit["engineering"]
        layers = engineering["radial_build_layers_m"]
        minor = audit["region"]["minor_radius_m"]
        radius = core["core_radius_m"]
        wall = minor + reference["sol_m"]
        outer = wall + sum(reference[k] for k in hardware)
        clearance = get(engineering["screens"]["radial_build"], "clearance_m", nothing)
        checks = Dict(
            "same_winding" => core["winding_sha256"] == audit["winding_sha256"],
            "core_radius_bound" => 0.50minor <= radius <= minor && radius == engineering["plasma_shell_radius_m"],
            "physical_wall_fixed" => core["first_wall_radius_m"] == wall && isapprox(radius + layers["sol_m"], wall; atol=1e-12, rtol=0),
            "fixed_hardware" => all(k -> layers[k] == reference[k], hardware) &&
                isapprox(engineering["physical_outer_radius_m"], outer; atol=1e-12, rtol=0),
            "continuous_ten_turn_witness" => core["toroidal_turns"] == 10 &&
                evidence["native_boundary_ray_count"] == 16 && evidence["native_ray_clearance_m"] > 0,
            "resolved_sampled_poincare_envelope" => contours["sampled_inscribed_radius_m"] >= radius &&
                contours["minimum_sampled_wall_clearance_m"] > 0 &&
                all(>(0), contours["radial_order_margin_m"]),
            "manufacturing_reserve" => clearance isa Real && clearance >= 0.010,
            "qualified_and_audited" => representative["rediscovered"] && representative["fully_audited"] &&
                row["conservation_status"] == "met")
        merge!(row, Dict("passed" => all(values(checks)), "checks" => checks, "core_radius_m" => radius,
            "first_wall_radius_m" => wall, "physical_outer_radius_m" => outer,
            "sampled_inscribed_radius_m" => contours["sampled_inscribed_radius_m"],
            "minimum_certified_boundary_clearance_m" => evidence["native_ray_clearance_m"]))
    end
    Dict("passed" => any(row -> row["passed"], rows), "representatives" => rows)
end

function validation_main(args)
    options = l5_run_arguments(args; allow_quick=false)
    output = options.output
    command = Cmd(`$(Base.julia_cmd()) --startup-file=no --project=. test/runtests.jl`; dir=L5_ROOT)
    regression_log = joinpath(output, "validation-mainline-regression.log")
    core = nothing
    experiments = nothing
    regression_passed = mktempdir(output) do scratch
        test_command = addenv(command, "FUSIONCONCEPT_TEST_SUITES" => "stage3,stage92",
            "TMPDIR" => scratch, "TEMP" => scratch, "TMP" => scratch)
        raw_log = joinpath(scratch, "regression.raw.log")
        try
            open(raw_log, "w") do log
                regression = run(pipeline(ignorestatus(test_command); stdout=log, stderr=log); wait=false)
                try
                    core = validate_core()
                    write_l5_receipt(joinpath(output, "core.toml"), core)
                    experiments = L5Alpha.run_experiments(output)
                    write_l5_receipt(joinpath(output, "experiments.toml"), experiments)
                finally
                    wait(regression)
                end
                success(regression)
            end
        finally
            portable_regression_log(regression_log, raw_log, scratch)
        end
    end
    hygiene = l5_hygiene()
    exports = ["core.toml", "experiments.toml", basename(regression_log)]
    append!(exports, [trial["artifact"] for trial in experiments["trials"]])
    for representative in experiments["mainline_representatives"]
        push!(exports, representative["seed_file"], representative["alpha_truth_file"])
    end
    machine_paths = nonportable_outputs(output, exports)
    closed_core = l5_closed_core_evidence(experiments)
    elapsed = (time_ns() - L5_VALIDATION_STARTED_NS) / 1e9
    report = Dict("passed" => experiments["passed"] && closed_core["passed"] && regression_passed && hygiene.passed &&
        isempty(machine_paths) && elapsed <= 900 && VERSION == v"1.10.5", "elapsed_seconds" => elapsed,
        "budget_seconds" => 900, "julia_version" => string(VERSION), "julia_threads" => Threads.nthreads(),
        "core_passed" => true, "experiments_passed" => experiments["passed"],
        "experiment_gates" => experiments["gates"], "closed_core" => closed_core,
        "mainline_regression" => Dict("suites" => ["stage3", "stage92"], "passed" => regression_passed,
            "log" => basename(regression_log)),
        "hygiene" => Dict(string(key) => value for (key, value) in pairs(hygiene)),
        "exports_with_machine_paths" => machine_paths,
        "receipts" => ["core.toml", "experiments.toml"])
    path = write_l5_receipt(joinpath(output, "validation.toml"), report)
    println("L5 validation: ", relpath(path, L5_ROOT), "  passed=", report["passed"],
        "  elapsed_seconds=", round(elapsed; digits=2))
    report["passed"] ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(validation_main(ARGS))
end
