const L5_ALPHA2A_VALIDATION_STARTED = time_ns()
const L5_ALPHA2A_BASELINE = "2e0c023c390b8cb92196014568a88b92dab5c6c8"
include(joinpath(@__DIR__,"run_l5_alpha2a.jl"))
include(joinpath(@__DIR__,"..","test","l5_alpha2a.jl"))

function alpha2a_git(args...)
    Cmd(Cmd(["git",args...]);dir=L5_ALPHA2A_ROOT)
end

function git_lines(args...)
    filter(!isempty,split(read(alpha2a_git(args...),String),'\n'))
end

function l5_mhd_hygiene(output)
    branch = strip(read(alpha2a_git("branch","--show-current"),String))
    baseline_is_ancestor = success(alpha2a_git("merge-base","--is-ancestor",L5_ALPHA2A_BASELINE,"HEAD"))
    modified = union(git_lines("diff","--name-only",L5_ALPHA2A_BASELINE),
        git_lines("ls-files","--others","--exclude-standard"))
    allowed = ("scripts/run_l5_alpha2a.jl","scripts/validate_l5_alpha2a.jl","test/l5_alpha2a.jl")
    outside_scope = filter(path -> !(startswith(path,"src/l5_mhd/") || path in allowed),modified)
    tracked_artifacts = git_lines("ls-files","--","runs/","*.jls")
    bare_catch,internal_calls,dynamic_parse = String[],String[],String[]
    files = git_lines("ls-files","--cached","--others","--exclude-standard",
        "--","src","scripts","test/l5_alpha2a.jl")
    for path in files
        endswith(path,".jl") || continue
        source = joinpath(L5_ALPHA2A_ROOT,path)
        isfile(source) || continue
        body = read(source,String)
        startswith(path,"src/") &&
            occursin(r"(?m)^\h*catch\h*(?:#[^\r\n]*)?\r?$",body) && push!(bare_catch,path)
        startswith(path,"scripts/") && occursin(r"\bF\._\w+",body) && push!(internal_calls,path)
        occursin(r"\bMeta\s*\.\s*parse\b|@[e]val\b|\beval\s*\(",body) && push!(dynamic_parse,path)
    end
    nonportable = String[]
    forbidden_directories = String[]
    for (directory,dirs,files) in walkdir(output)
        for name in dirs
            if any(prefix -> startswith(name,prefix),("continuation-","retry-","patch-"))
                push!(forbidden_directories,relpath(joinpath(directory,name),output))
            end
        end
        for name in files
            any(suffix -> endswith(name,suffix),(".toml",".log")) || continue
            path = joinpath(directory,name)
            L5MHD.has_machine_path(read(path,String)) && push!(nonportable,relpath(path,output))
        end
    end
    passed = branch == "l5-alpha2a" && baseline_is_ancestor && all(isempty,
        (outside_scope,tracked_artifacts,bare_catch,internal_calls,dynamic_parse,
         nonportable,forbidden_directories))
    (;passed,branch,baseline=L5_ALPHA2A_BASELINE,baseline_is_ancestor,outside_scope,
        tracked_artifacts,bare_catch,internal_calls,dynamic_parse,nonportable,forbidden_directories)
end

function regression_log(raw,scratch)
    contents = read(raw,String)
    safe_roots = [(scratch,"regression-scratch"),(L5_ALPHA2A_ROOT,"workspace"),
        (dirname(Sys.BINDIR),"julia-runtime"),(tempdir(),"system-temp")]
    sort!(safe_roots;by=entry -> -length(first(entry)))
    for (root,replacement) in safe_roots
        prefix = rstrip(root,('/','\\'))
        for spelling in unique([prefix,replace(prefix,'\\'=>'/'),replace(prefix,'/'=>'\\')])
            isempty(spelling) || (contents = replace(contents,spelling=>replacement))
        end
    end
    L5MHD.has_machine_path(contents) && throw(ArgumentError("nonportable regression log"))
    contents
end

function launch_mhd_regression(scratch)
    scripts = (("l5-alpha","test/l5_alpha.jl",""),("stage3","test/runtests.jl","stage3"),
               ("stage92","test/runtests.jl","stage92"))
    map(scripts) do (label,script,selection)
        command = Cmd(`$(Base.julia_cmd()) --startup-file=no --project=. $script`;dir=L5_ALPHA2A_ROOT)
        command = addenv(command,"TMPDIR"=>scratch,"TMP"=>scratch,"TEMP"=>scratch)
        isempty(selection) || (command = addenv(command,"FUSIONCONCEPT_TEST_SUITES"=>selection))
        raw = joinpath(scratch,label*".raw")
        process = open(raw,"w") do io
            run(pipeline(ignorestatus(command);stdout=io,stderr=io);wait=false)
        end
        (;label,raw,process)
    end
end

function finish_mhd_regression(output,scratch,jobs)
    results = Dict{String,Bool}()
    for job in jobs
        elapsed = (time_ns()-L5_ALPHA2A_VALIDATION_STARTED)*1e-9
        remaining = max(0.0,1190-elapsed)
        if process_running(job.process) &&
            timedwait(() -> !process_running(job.process),remaining;pollint=0.1) == :timed_out
            kill(job.process)
        end
        wait(job.process)
        results[job.label] = success(job.process)
        write(joinpath(output,job.label*".log"),regression_log(job.raw,scratch))
    end
    results
end

function launch_mhd_benchmarks(scratch,cases)
    map(cases) do case
        label = "benchmark-"*string(case.kind)
        raw = joinpath(scratch,label*".raw")
        diagnostics = joinpath(scratch,label*".err")
        script = "scripts/run_l5_alpha2a.jl"
        kind = string(case.kind)
        command = Cmd(`$(Base.julia_cmd()) --startup-file=no --threads=4 --project=. $script $kind`;dir=L5_ALPHA2A_ROOT)
        command = addenv(command,"TMPDIR"=>scratch,"TMP"=>scratch,"TEMP"=>scratch)
        process = open(raw,"w") do output
            open(diagnostics,"w") do errors
                run(pipeline(ignorestatus(command);stdout=output,stderr=errors);wait=false)
            end
        end
        (;label,kind,raw,diagnostics,process)
    end
end

function finish_mhd_benchmarks(output,scratch,jobs)
    map(jobs) do job
        elapsed = (time_ns()-L5_ALPHA2A_VALIDATION_STARTED)*1e-9
        remaining = max(0.0,1060-elapsed)
        timed_out = process_running(job.process) &&
            timedwait(() -> !process_running(job.process),remaining;pollint=0.1) == :timed_out
        timed_out && kill(job.process)
        wait(job.process)
        if !timed_out && filesize(job.raw) > 0
            result = only(L5MHD.TOML.parsefile(job.raw)["results"])
        else
            result = Dict("kind"=>job.kind,"passed"=>false,"complete"=>false,
                "reason"=>timed_out ? "benchmark_time_budget" : "benchmark_worker_failed")
        end
        if filesize(job.diagnostics) > 0
            write(joinpath(output,job.label*".log"),regression_log(job.diagnostics,scratch))
        end
        L5MHD.write_mhd_receipt(joinpath(output,job.label*".toml"),result)
        println("Benchmark ",job.kind," passed=",result["passed"])
        result
    end
end

function validate_l5_alpha2a(args)
    isempty(args) || throw(ArgumentError("validation always starts from its standard empty output directory"))
    VERSION == v"1.10.5" || throw(ArgumentError("L5-α2a validation requires Julia 1.10.5"))
    output = joinpath(L5_ALPHA2A_ROOT,"runs","l5-alpha2a-validation")
    isdir(output) && !isempty(readdir(output)) &&
        throw(ArgumentError("L5-α2a validation output is nonempty"))
    mkpath(output)
    early_hygiene = l5_mhd_hygiene(output)
    early_hygiene.passed || throw(ArgumentError("L5-α2a source hygiene failed"))
    phase1 = validate_mhd_phase1()
    L5MHD.write_mhd_receipt(joinpath(output,"phase1.toml"),phase1)
    phase2 = validate_mhd_phase2()
    L5MHD.write_mhd_receipt(joinpath(output,"phase2.toml"),phase2)

    cases = L5MHD.benchmark_cases()
    results,regressions = mktempdir(output) do scratch
        regression_jobs = launch_mhd_regression(scratch)
        benchmark_jobs = launch_mhd_benchmarks(scratch,cases)
        try
            records = finish_mhd_benchmarks(output,scratch,benchmark_jobs)
            checks = finish_mhd_regression(output,scratch,regression_jobs)
            records,checks
        finally
            for job in (benchmark_jobs...,regression_jobs...)
                process_running(job.process) && kill(job.process)
                wait(job.process)
            end
        end
    end
    benchmark_passes = [result["passed"] for result in results]
    oracle = false
    if all(benchmark_passes)
        path = joinpath(output,"mhd_oracle_truth.toml")
        L5MHD.export_oracle(path,cases,results)
        oracle = L5MHD.replay_oracle(path,cases)
    end
    hygiene = l5_mhd_hygiene(output)
    elapsed = (time_ns()-L5_ALPHA2A_VALIDATION_STARTED)*1e-9
    gates = (phase1=true,phase2=true,benchmark_A=benchmark_passes[1],benchmark_B=benchmark_passes[2],
        independent_bridge_and_oracle=oracle,regression_and_hygiene=all(values(regressions)) && hygiene.passed)
    passed = all(gates) && elapsed <= 1200
    report = (;passed,gates,regressions,hygiene,elapsed_seconds=elapsed,budget_seconds=1200,
        julia_version=string(VERSION),full_physics_verified_net_gain=false)
    L5MHD.write_mhd_receipt(joinpath(output,"validation.toml"),report)
    println("L5-α2a validation passed=",passed," elapsed_seconds=",round(elapsed;digits=2))
    passed ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(validate_l5_alpha2a(ARGS))
end
