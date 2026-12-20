isdefined(@__MODULE__,:campaign_task) || include("search_helpers.jl")
isdefined(@__MODULE__,:prepare_stage10_library) || include("../prepare_stage10_library.jl")

function smoke_seeds(id)
    roots=stage105_seed_profile("heterogeneous")
    families=Dict{String,Vector{Any}}()
    for cfg in roots
        push!(get!(Vector{Any},families,stage105_family(cfg)),cfg)
    end
    plans=(("inductive","open_mirror","current_free","reversed_open"),
        ("inductive","reversed_open","closed_open_hybrid","pulsed"),
        ("inductive","current_free","open_mirror","closed_open_hybrid"),
        ("inductive","open_mirror","reversed_open","pulsed"))
    [first(families[family]) for family in plans[mod1(id,length(plans))]]
end

function smoke_receipts(checkpoint)
    prior=stage7_checkpoint(checkpoint)
    Dict(r["id"]=>r["assessment_binding"] for r in prior.records)
end

function smoke_lane(output,library,id,resume)
    started=time()
    campaign_threads!()
    tw=Threads.nthreads()
    checkpoint=joinpath(output,"checkpoint")
    first_report=joinpath(output,"start.toml")
    mount=load_model_library!(library)
    old=resume ? TOML.parsefile(first_report)["first_bindings"] : Dict()
    if resume
        length(old)==4 && smoke_receipts(checkpoint)==old ||
            throw(ArgumentError("resume changed the original proposal, mission, or library fingerprints"))
    end
    summary=with_shell_geometry_cache() do
        run_stage6_discovery(checkpoint;resume,task=campaign_task(),seeds=smoke_seeds(id),budget=6,
            generations=2,seed=20261201+1000id,search_schedule="stage105",model_library=library,
            segment_limit=resume ? 2 : 4,seed_workers=tw,candidate_workers=tw,
            proposal_width=resume ? nothing : worker_proposal_width(tw),
            candidate_timeout=180,wall_clock_limit=420)
    end
    prior=stage7_checkpoint(checkpoint)
    expected=resume ? 6 : 4
    expected==length(prior.records) && prior.fingerprint==mount.fingerprint &&
        prior.mission["require_engineering_bounds"]===true ||
        throw(ArgumentError("incomplete smoke receipt or changed mission"))
    bindings=Dict(r["id"]=>r["assessment_binding"] for r in prior.records)
    all(get(bindings,id,nothing)==binding for (id,binding) in old) ||
        throw(ArgumentError("resume changed the original three-way bindings"))
    exports=stage75_export_frontiers(checkpoint,mkpath(joinpath(output,resume ? "hifi-resume" : "hifi-start")))
    all(r->r["complete_inputs"]===true,exports) || throw(ArgumentError("incomplete frontier inputs"))
    defects=[s["relative_conservation_defect"] for row in prior.records
        for s in get(row,"support",[]) if s["status"]=="computed"]
    computed=count(row->any(s->s["status"]=="computed",get(row,"support",[])),prior.records)
    !isempty(defects) && all(r->finite_concept_value(r) && 0<=r<1e-6,defects) ||
        throw(ArgumentError("smoke found no conservation evidence or exceeded the gate"))
    active=sort!(unique([id for row in prior.records for id in get(row,"active_model_cards",[])
        if any(s->s["status"]=="computed",get(row,"support",[]))]))
    report=Dict("status"=>"passed","worker"=>id,"candidates"=>expected,"delta_candidates"=>resume ? 2 : 4,
        "wall_seconds"=>time()-started,"model_library_fingerprint"=>mount.fingerprint,
        "julia_threads"=>Threads.nthreads(),"openblas_threads"=>BLAS.get_num_threads(),
        "process_peak_rss_bytes"=>Sys.maxrss(),"proposal_width"=>get(prior.mission,"proposal_width",1),
        "max_relative_conservation_defect"=>maximum(defects),"activated_cards"=>active,
        "hard_rejects"=>length(summary["hard_reject"]),"computed_candidates"=>computed,
        "frontier_exports"=>length(exports),
        "first_bindings"=>bindings,"resume_three_fingerprints_verified"=>resume)
    atomic_toml(resume ? joinpath(output,"resume.toml") : first_report,report)
    report
end

function smoke_command(output,library,id,resume,threads=1)
    project=STAGE105_REPO
    script=@__FILE__
    setenv(`$(Base.julia_cmd()) -O1 --threads=$threads --project=$project --startup-file=no $script --lane $output $library $id $(Int(resume))`,
        merge(copy(ENV),Dict("JULIA_NUM_THREADS"=>string(threads),"WORKER_THREADS"=>string(threads),
            "OPENBLAS_NUM_THREADS"=>"1")))
end

function smoke_worker_rss_bytes(proc)
    try
        pid=getpid(proc)
        open("/proc/$pid/status") do io
            for line in eachline(io)
                m=match(r"^VmRSS:\s+(\d+)\s+kB$",line)
                m===nothing || return 1024*parse(Int,only(m.captures))
            end
            0
        end
    catch err
        # A lane can exit between sampling the process handle and reading /proc.
        if (err isa Base.IOError && err.code==Base.UV_ESRCH) ||
                (err isa SystemError && err.errnum in (Base.Libc.ENOENT,Base.Libc.ESRCH))
            return 0
        end
        rethrow()
    end
end

function smoke_memory_ok(threads,peak,free_bytes,rss_bytes)
    threads==1 ? 0<peak<42_000_000_000 :
        free_bytes>=10_000_000_000 && (rss_bytes==0 || rss_bytes<44_000_000_000)
end

function smoke_check(output,library;workers=8,parallel=workers,threads::Int=1,wall_limit=660.0)
    1<=parallel<=workers<=8 && 0<wall_limit<=660 || throw(ArgumentError("invalid smoke bounds"))
    1<=threads<=4 || throw(ArgumentError("THREADS must be from 1 to 4"))
    started=time()
    released=stage105_release_sources()
    init=stage105_verify_release_cache(library,released.index)
    init!==nothing && init["status"]=="passed" ||
        throw(ArgumentError("prepare a source-bound nine-card library first"))
    mkdir(output)
    tasks=Tuple{Base.Process,IO}[]
    peak=0
    min_free=Sys.free_memory()
    peak_rss=0
    peak_lanes=0
    function launch(id,resume)
        dir=mkpath(joinpath(output,@sprintf("worker-%02d",id)))
        log=open(joinpath(dir,resume ? "resume.log" : "start.log"),"w")
        proc=run(pipeline(smoke_command(dir,library,id,resume,threads);stdout=log,stderr=log);wait=false)
        push!(tasks,(proc,log))
        proc
    end
    function run_lanes()
        # The odd lanes include the longer traced vacuum geometry fixtures.
        pending=[(id,false) for id in [1:2:workers; 2:2:workers]]
        active=Tuple{Int,Bool,Base.Process}[]
        passed=true
        while !isempty(pending) || !isempty(active)
            time()-started<wall_limit || return false
            while !isempty(pending) && length(active)<parallel
                id,resume=popfirst!(pending)
                push!(active,(id,resume,launch(id,resume)))
            end
            peak_lanes=max(peak_lanes,length(active))
            free=Sys.free_memory()
            peak=max(peak,Sys.total_memory()-free)
            if threads>1
                min_free=min(min_free,free)
                if Sys.islinux()
                    peak_rss=max(peak_rss,sum(smoke_worker_rss_bytes(proc) for (_,_,proc) in active;init=0))
                end
            end
            filter!(active) do (id,resume,proc)
                process_running(proc) && return true
                ok=success(proc)
                passed &= ok
                # Resume the first lane once its four receipts are durable.
                ok && id==1 && !resume && pushfirst!(pending,(1,true))
                false
            end
            isempty(active) && isempty(pending) || sleep(1)
        end
        passed
    end
    try
        passed=run_lanes()
        reports=[TOML.parsefile(path) for dir in readdir(output;join=true)
            for path in (joinpath(dir,"start.toml"),joinpath(dir,"resume.toml")) if isfile(path)]
        resumed=any(r->r["resume_three_fingerprints_verified"]===true,reports)
        memory_ok=smoke_memory_ok(threads,peak,min_free,peak_rss)
        report=Dict("status"=>passed && resumed && memory_ok ? "passed" : "failed",
            "worker_count"=>workers,"parallel_limit"=>parallel,"peak_parallel_lanes"=>peak_lanes,
            "wall_seconds"=>time()-started,"host_peak_used_bytes"=>peak,
            "host_memory_measurement"=>"Sys.total_memory() minus Sys.free_memory()",
            "resume_three_fingerprints_verified"=>resumed,"memory_below_limit"=>memory_ok,
            "stage5_verified_release"=>stage105_stage5_ready(init["stage5"]),
            "candidates"=>sum(r->r["delta_candidates"],reports;init=0),
            "model_library_fingerprint"=>init["model_library_fingerprint"],"workers"=>reports)
        if threads>1
            report["host_min_free_bytes"]=min_free
            report["worker_rss_peak_bytes"]=peak_rss
        end
        atomic_toml(joinpath(output,"smoke_summary.toml"),report)
        report
    finally
        for (proc,log) in tasks
            process_running(proc) && kill(proc)
            wait(proc)
            close(log)
        end
    end
end

function smoke_options(args)
    2<=length(args)<=5 || error("usage: smoke_check.jl NEW_OUTPUT LIBRARY [WORKERS [PARALLEL [THREADS]]]")
    workers=length(args)>=3 ? parse(Int,args[3]) : 8
    parallel=length(args)>=4 ? parse(Int,args[4]) : workers
    threads=length(args)==5 ? tryparse(Int,args[5]) : 1
    threads!==nothing && 1<=threads<=4 || throw(ArgumentError("THREADS must be from 1 to 4"))
    (;workers,parallel,threads)
end

function smoke_main(args)
    if length(args)==5 && first(args)=="--lane"
        _,output,library,id,resume=args
        smoke_lane(abspath(output),abspath(library),parse(Int,id),resume=="1")
        return 0
    end
    options=smoke_options(args)
    report=smoke_check(abspath.(args[1:2])...;options...)
    TOML.print(stdout,filter(p->first(p)!="workers",report);sorted=true)
    report["status"]=="passed" ? 0 : 1
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && exit(smoke_main(ARGS))
