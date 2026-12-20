const ALPHA2B_VALIDATION_STARTED = time_ns()
const ALPHA2B_ROOT = normpath(joinpath(@__DIR__,".."))
const ALPHA2B_BASELINE = "6191cdacfa1e3649d3fe01a2eb511700c3c7196a"
const ALPHA2B_ALLOWED = ("scripts/run_l5_alpha2b.jl","scripts/validate_l5_alpha2b.jl","test/l5_alpha2b.jl")
const ALPHA2B_TIME_LIMIT = 1500.0

include("run_l5_alpha2b.jl")
include(joinpath(ALPHA2B_ROOT,"test","l5_alpha2b.jl"))

alpha2b_git(args...) = Cmd(Cmd(["git",args...]);dir=ALPHA2B_ROOT)

function alpha2b_gitpaths(args...)
    split(read(alpha2b_git(args...),String),'\0';keepempty=false)
end

function alpha2b_hygiene_sources()
    paths = unique(alpha2b_gitpaths("ls-files","-z","--cached","--others","--exclude-standard",
        "--","src","scripts","test/l5_alpha2b.jl"))
    bare_catch,internal_calls,dynamic_code = String[],String[],String[]
    for path in paths
        endswith(path,".jl") || continue
        full = joinpath(ALPHA2B_ROOT,path)
        isfile(full) || continue
        source = read(full,String)
        startswith(path,"src/") &&
            occursin(r"(?m)^\h*catch\h*(?:#[^\r\n]*)?\r?$",source) && push!(bare_catch,path)
        startswith(path,"scripts/") && occursin(r"\bF\._\w+",source) && push!(internal_calls,path)
        occursin(r"\bMeta\s*\.\s*parse\b|@[e]val\b|\b[e]val\s*\(",source) && push!(dynamic_code,path)
    end
    (;bare_catch,internal_calls,dynamic_code)
end

function l5_3d_hygiene(output)
    branch = strip(read(alpha2b_git("branch","--show-current"),String))
    baseline_is_ancestor = success(alpha2b_git("merge-base","--is-ancestor",ALPHA2B_BASELINE,"HEAD"))
    changed = union(alpha2b_gitpaths("diff","--name-only","-z",ALPHA2B_BASELINE),
        alpha2b_gitpaths("ls-files","-z","--others","--exclude-standard"))
    allowed = filter(changed) do path
        present_on_baseline = success(pipeline(alpha2b_git("cat-file","-e",ALPHA2B_BASELINE*":"*path);stderr=devnull))
        !present_on_baseline && (path in ALPHA2B_ALLOWED || startswith(path,"src/l5_3d/"))
    end
    outside_scope = sort!(setdiff(changed,allowed))
    tracked_artifacts = alpha2b_gitpaths("ls-files","-z","--","runs/","*.jls")
    checks = alpha2b_hygiene_sources()
    continuation_dirs,nonportable = String[],String[]
    runs = joinpath(ALPHA2B_ROOT,"runs")
    if isdir(runs)
        for (directory,dirs,_) in walkdir(runs)
            append!(continuation_dirs,[relpath(joinpath(directory,d),runs) for d in dirs if startswith(d,"continuation-")])
        end
    end
    if isdir(output)
        for (directory,_,files) in walkdir(output), file in files
            any(ext -> endswith(file,ext),(".toml",".log")) || continue
            path = joinpath(directory,file)
            A2B_MHD.has_machine_path(read(path,String)) && push!(nonportable,relpath(path,output))
        end
    end
    issues = (;outside_scope,tracked_artifacts,checks...,continuation_dirs,nonportable)
    (;passed=branch=="l5-alpha2b" && baseline_is_ancestor && all(isempty,values(issues)),
        branch,baseline=ALPHA2B_BASELINE,baseline_is_ancestor,issues...)
end

alpha2b_seconds() = (time_ns()-ALPHA2B_VALIDATION_STARTED)*1e-9

function alpha2b_stage(f,message)
    before = time_ns()
    result = f()
    seconds = (time_ns()-before)*1e-9
    println(message," elapsed_seconds=",round(seconds;digits=3))
    flush(stdout)
    (;result,seconds)
end

function launch_alpha2b_regression(scratch)
    specifications = (("stage3","test/runtests.jl","stage3"),("stage92","test/runtests.jl","stage92"),
        ("l5_alpha","test/l5_alpha.jl",""),("l5_alpha2a","test/l5_alpha2a.jl",""))
    map(specifications) do (name,entry,selected)
        command = Cmd(`$(Base.julia_cmd()) --startup-file=no --project=. --threads=1 $entry`;dir=ALPHA2B_ROOT)
        command = addenv(command,"TMPDIR"=>scratch,"TMP"=>scratch,"TEMP"=>scratch)
        isempty(selected) || (command = addenv(command,"FUSIONCONCEPT_TEST_SUITES"=>selected))
        raw = joinpath(scratch,name*".txt")
        process = open(raw,"w") do io
            run(pipeline(ignorestatus(command);stdout=io,stderr=io);wait=false)
        end
        (;name,raw,process)
    end
end

function alpha2b_portable_log(raw,scratch)
    body = read(raw,String)
    replacements = [(scratch,"regression-scratch"),(ALPHA2B_ROOT,"workspace"),
        (dirname(Sys.BINDIR),"julia-runtime"),(tempdir(),"system-temp")]
    sort!(replacements;by=x -> -length(first(x)))
    for (original,replacement) in replacements
        p = rstrip(original,('/','\\'))
        for spelling in unique([p,replace(p,'\\'=>'/'),replace(p,'/'=>'\\')])
            isempty(spelling) || (body = replace(body,spelling=>replacement))
        end
    end
    if A2B_MHD.has_machine_path(body)
        return join((A2B_MHD.has_machine_path(line) ? "(machine-specific log line omitted)" : line
            for line in split(body,'\n')),'\n')
    end
    body
end

function finish_alpha2b_regression(output,scratch,jobs)
    report = Dict{String,Any}()
    for job in jobs
        budget = max(0.0,ALPHA2B_TIME_LIMIT-alpha2b_seconds())
        timed_out = process_running(job.process) &&
            (budget == 0 || timedwait(() -> !process_running(job.process),budget;pollint=0.1) == :timed_out)
        timed_out && kill(job.process)
        wait(job.process)
        report[job.name] = (;passed=!timed_out && success(job.process),timed_out,entry_log=job.name*".log")
        write(joinpath(output,job.name*".log"),alpha2b_portable_log(job.raw,scratch))
    end
    (;passed=all(row -> row.passed,values(report)),suites=report)
end

function write_alpha2b_phase(output,name,timed)
    A2B_MHD.write_mhd_receipt(joinpath(output,name*".toml"),(;timed.result...,elapsed_seconds=timed.seconds))
end

function run_l5_alpha2b_validation(args=ARGS)
    isempty(args) || throw(ArgumentError("validation requires cold-start defaults"))
    VERSION == v"1.10.5" || throw(ArgumentError("L5-α2b validation uses Julia 1.10.5"))
    Threads.nthreads() > 1 || throw(ArgumentError("validation requires --threads=auto"))
    output = joinpath(ALPHA2B_ROOT,"runs","l5-alpha2b-validation")
    isdir(output) && !isempty(readdir(output)) &&
        throw(ArgumentError("validation output must be empty for a cold start"))
    mkpath(output)
    initial_hygiene = l5_3d_hygiene(output)
    initial_hygiene.passed || throw(ArgumentError("validation source hygiene failed"))
    p1 = alpha2b_stage(validate_l5_alpha2b_phase1,"Phase 1")
    write_alpha2b_phase(output,"phase1",p1)
    p2 = alpha2b_stage(validate_l5_alpha2b_phase2,"Phase 2")
    write_alpha2b_phase(output,"phase2",p2)
    A2B_MHD.write_mhd_receipt(joinpath(output,"v100_scaling_projection.toml"),p2.result.memory)

    case_c,case_d = A2B.benchmark_c_case(),A2B.benchmark_d_case()
    core = mktempdir(output;prefix="regression-") do scratch
        regressions = launch_alpha2b_regression(scratch)
        try
            future_c = Threads.@spawn alpha2b_stage(() -> A2B.run_benchmark_c(case_c),"Benchmark C")
            future_d = Threads.@spawn alpha2b_stage(() -> A2B.run_benchmark_d(case_d),"Benchmark D")
            c,d = fetch(future_c),fetch(future_d)
            c_result,d_result = c.result,d.result
            c_receipt = (;c_result.passed,c_result.front,rows=A2B.c_summary.(c_result.rows))
            d_receipt = (;d_result.passed,d_result.front,d_result.d1,rows=A2B.d_summary.(d_result.rows))
            write_alpha2b_phase(output,"benchmark_c",(;result=c_receipt,seconds=c.seconds))
            write_alpha2b_phase(output,"benchmark_d",(;result=d_receipt,seconds=d.seconds))
            bridge = if c_result.passed && d_result.passed
                reviewed = alpha2b_stage(() -> A2B.run_3d_bridge(output,case_c,c_result,case_d,d_result),"Bridge")
                write_alpha2b_phase(output,"bridge",reviewed)
                reviewed.result
            else
                (;passed=false,status="awaiting_qualified_C_and_D")
            end
            results = finish_alpha2b_regression(output,scratch,regressions)
            A2B_MHD.write_mhd_receipt(joinpath(output,"regressions.toml"),results)
            (;benchmark_c=c_result.passed,benchmark_d=d_result.passed,bridge=bridge.passed,regressions=results.passed)
        finally
            for job in regressions
                process_running(job.process) && kill(job.process)
            end
        end
    end
    hygiene = l5_3d_hygiene(output)
    A2B_MHD.write_mhd_receipt(joinpath(output,"hygiene.toml"),hygiene)
    elapsed = alpha2b_seconds()
    gates = (;phase1=p1.result.passed,phase2=p2.result.passed,core.benchmark_c,core.benchmark_d,
        core.bridge,regression_and_hygiene=core.regressions && hygiene.passed)
    report = (;passed=all(values(gates)) && elapsed<=ALPHA2B_TIME_LIMIT,elapsed_seconds=elapsed,
        time_limit_seconds=ALPHA2B_TIME_LIMIT,within_time_budget=elapsed<=ALPHA2B_TIME_LIMIT,passed_gate_count=count(values(gates)),
        gates,full_physics_verified_net_gain=false,branch=hygiene.branch,baseline=hygiene.baseline)
    A2B_MHD.write_mhd_receipt(joinpath(output,"validation.toml"),report)
    report
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = run_l5_alpha2b_validation()
    print(A2B_MHD.canonical_toml(result))
    exit(result.passed ? 0 : 1)
end
