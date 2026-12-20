const BETA1_STARTED_NS = time_ns()
const BETA1_ROOT = normpath(joinpath(@__DIR__,".."))
const BETA1_BASE = "b4158e267b0aa602bb031c1318d903a493ab5b09"
const BETA1_VALIDATION_DIR = joinpath(BETA1_ROOT,"runs","l5-beta1-validation")
const BETA1_TIME_LIMIT_S = 1500.0

include(joinpath(BETA1_ROOT,"test","l5_beta1.jl"))
isdefined(@__MODULE__,:BETA_H) || include("run_l5_beta1.jl")

beta1_git(args...) = Cmd(Cmd(["git",args...]);dir=BETA1_ROOT)
beta1_paths(args...) = split(read(beta1_git(args...),String),'\0';keepempty=false)
beta1_elapsed() = (time_ns()-BETA1_STARTED_NS)*1e-9

function l5_hybrid_hygiene(output=BETA1_VALIDATION_DIR)
    branch = strip(read(beta1_git("branch","--show-current"),String))
    ancestor = success(beta1_git("merge-base","--is-ancestor",BETA1_BASE,"HEAD"))
    changed = union(beta1_paths("diff","--name-only","-z",BETA1_BASE),
        beta1_paths("ls-files","-z","--others","--exclude-standard"))
    exact = ("scripts/run_l5_beta1.jl","scripts/validate_l5_beta1.jl","test/l5_beta1.jl")
    whitelist_violations = filter(changed) do path
        !(startswith(path,"src/l5_hybrid/") || path in exact) ||
            success(pipeline(beta1_git("cat-file","-e",BETA1_BASE*":"*path);stderr=devnull))
    end
    tracked_artifacts = beta1_paths("ls-files","-z","--","runs/","*.jls")
    bare_catch,internal_calls,dynamic_source = String[],String[],String[]

    for path in unique(beta1_paths("ls-files","-z","--cached","--others","--exclude-standard",
            "--","src","scripts","test/l5_beta1.jl"))
        endswith(path,".jl") && isfile(joinpath(BETA1_ROOT,path)) || continue
        source = read(joinpath(BETA1_ROOT,path),String)
        startswith(path,"src/") &&
            occursin(r"(?m)^\h*catch\h*(?:#[^\r\n]*)?\r?$",source) && push!(bare_catch,path)
        startswith(path,"scripts/") && occursin(r"\bF\._\w+",source) && push!(internal_calls,path)
        occursin(r"\bMeta\s*\.\s*parse\b|@[e]val\b|\b[e]val\s*\(",source) && push!(dynamic_source,path)
    end
    continuation,nonportable = String[],String[]
    runs = joinpath(BETA1_ROOT,"runs")
    if isdir(runs)
        for (path,dirs,_) in walkdir(runs), d in dirs
            startswith(d,"continuation-") && push!(continuation,relpath(joinpath(path,d),runs))
        end
    end
    if isdir(output)
        for (path,_,files) in walkdir(output), file in files
            endswith(file,".toml") || endswith(file,".log") || continue
            HM.has_machine_path(read(joinpath(path,file),String)) &&
                push!(nonportable,relpath(joinpath(path,file),output))
        end
    end
    issues = (;whitelist_violations,tracked_artifacts,bare_catch,internal_calls,dynamic_source,
        continuation,nonportable)
    (;passed=branch=="l5-beta1" && ancestor && all(isempty,values(issues)),
        branch,baseline=BETA1_BASE,ancestor,issues...)
end

function beta1_portable_log(raw,scratch)
    body = read(raw,String)
    for (from,to) in ((scratch,"regression-scratch"),(BETA1_ROOT,"workspace"),(dirname(Sys.BINDIR),"julia-runtime"))
        for spelling in unique([from,replace(from,'\\'=>'/')])
            body = replace(body,spelling=>to*"/")
        end
    end
    join((HM.has_machine_path(line) ? "[host-specific stack frame]" : line for line in split(body,'\n')),'\n')
end

function run_beta1_regression(output,scratch,suite)
    log = suite*".log"
    beta1_elapsed() < BETA1_TIME_LIMIT_S || return (;name=suite,passed=false,timed_out=true,log="")
    selected = startswith(suite,"stage")
    entry = selected ? "test/runtests.jl" : "test/"*suite*".jl"
    threads = suite == "l5_alpha2b" ? 2 : 1
    cmd = Cmd(`$(Base.julia_cmd()) --startup-file=no --project=. --threads=$threads --heap-size-hint=1500M $entry`;dir=BETA1_ROOT)
    cmd = addenv(cmd,"TMPDIR"=>scratch,"TEMP"=>scratch,"TMP"=>scratch)
    selected && (cmd = addenv(cmd,"FUSIONCONCEPT_TEST_SUITES"=>suite))
    raw = joinpath(scratch,suite*".txt")
    process = open(raw,"w") do io
        run(pipeline(ignorestatus(cmd);stdout=io,stderr=io);wait=false)
    end
    timed_out = false
    try
        remaining = max(0.0,BETA1_TIME_LIMIT_S-beta1_elapsed())
        timed_out = process_running(process) &&
            (iszero(remaining) || timedwait(() -> !process_running(process),remaining;pollint=0.2) == :timed_out)
    finally
        process_running(process) && kill(process)
        wait(process)
    end
    write(joinpath(output,log),beta1_portable_log(raw,scratch))
    (;name=suite,passed=!timed_out && success(process),timed_out,log)
end

function run_beta1_regressions(output,scratch)
    # Start Stage 9.2 early because it contains child solves. The two
    # workers release their subprocess before claiming another suite.
    suites = ("stage92","stage3","l5_alpha","l5_alpha2a","l5_alpha2b")
    results = Vector{NamedTuple}(undef,length(suites))
    next = Threads.Atomic{Int}(1)
    @sync for _ in 1:2
        Threads.@spawn while true
            index = Threads.atomic_add!(next,1)
            index <= length(suites) || break
            results[index] = run_beta1_regression(output,scratch,suites[index])
        end
    end
    (;passed=all(r -> r.passed,results),parallel_workers=2,suites=results)
end

function beta1_timed(f,output,name)
    started = time_ns()
    result = f()
    elapsed_seconds = (time_ns()-started)*1e-9
    HM.write_mhd_receipt(joinpath(output,name*".toml"),(;result...,elapsed_seconds))
    println(name," passed=",result.passed," elapsed_seconds=",round(elapsed_seconds;digits=3))
    flush(stdout)
    result
end

function beta1_validation_summary(output,parts,hygiene)
    elapsed_seconds = beta1_elapsed()
    passed_gate_count = count(values(parts))
    report = (;passed=passed_gate_count==6 && elapsed_seconds<=BETA1_TIME_LIMIT_S,passed_gate_count,
        elapsed_seconds,time_limit_seconds=BETA1_TIME_LIMIT_S,threads=Threads.nthreads(),
        full_physics_verified_net_gain=false,hygiene.branch,hygiene.baseline,gates=parts)
    HM.write_mhd_receipt(joinpath(output,"validation.toml"),report)
    report
end

function validate_l5_beta1(args=ARGS)
    isempty(args) || throw(ArgumentError("validation uses cold-start defaults"))
    VERSION == v"1.10.5" || throw(ArgumentError("validation requires Julia 1.10.5"))
    Threads.nthreads() > 1 || throw(ArgumentError("validation requires --threads=auto"))
    output = BETA1_VALIDATION_DIR
    isdir(output) && !isempty(readdir(output)) && throw(ArgumentError("validation directory must start empty"))
    mkpath(output)
    hygiene = l5_hybrid_hygiene(output)
    hygiene.passed || throw(ArgumentError("source hygiene failed"))
    p1 = beta1_timed(validate_beta1_phase1,output,"phase1")
    p2 = beta1_timed(validate_beta1_phase2,output,"phase2")
    mktempdir(output;prefix="regressions-") do scratch
        legacy = Threads.@spawn beta1_timed(() -> run_beta1_regressions(output,scratch),output,"regressions")
        studies = run_beta1_studies(output)
        regression = fetch(legacy)
        hygiene = l5_hybrid_hygiene(output)
        HM.write_mhd_receipt(joinpath(output,"hygiene.toml"),hygiene)
        gates = (;phase1=p1.passed,phase2=p2.passed,benchmark_e=studies.e,benchmark_f=studies.f,
            bridge=studies.bridge,regression_and_hygiene=regression.passed && hygiene.passed)
        beta1_validation_summary(output,gates,hygiene)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    report = validate_l5_beta1()
    print(HM.canonical_toml(report))
    exit(report.passed ? 0 : 1)
end
