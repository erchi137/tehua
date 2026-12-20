include("run_stage7_model_library.jl")
include("export_stage75_hifi.jl")
using FusionConceptStage01: with_shell_geometry_cache
using FusionConceptStage01: card_replaceable

function stage75_fork_checkpoint(base,output)
    prior=stage7_checkpoint(base)
    files=Dict(id*"/"*name=>stage7_digest(discovery_checkpoint_file(base,id,name))
        for id in prior.ids for name in ("proposal.toml","assessment.toml"))
    mission=merge(prior.mission,Dict("base_checkpoint"=>discovery_checkpoint_relpath(base,output),
        "base_checkpoint_files"=>files))
    mkpath(output)
    write_stage6_toml(joinpath(output,"summary.toml"),prior.summary)
    write_stage6_toml(joinpath(output,"mission.toml"),mission)
end

function stage75_admit(checkpoint,library,staged,directory;attempt_budget)
    receipt=joinpath(directory,"admission.toml")
    isfile(receipt) && return TOML.parsefile(receipt)
    requests=model_contract_requests(checkpoint;attempt_budget)
    work=mktempdir(dirname(directory);prefix="admission-pending-",cleanup=false)
    write_stage6_toml(joinpath(work,"requests.toml"),Dict("requests"=>model_request_record.(requests)))
    summary=TOML.parsefile(joinpath(checkpoint,"summary.toml"))
    frontier_ids=union(summary["frontier_A"],summary["frontier_B"])
    queued=Dict(id=>begin
        row=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"assessment.toml"))
        Dict("model_gaps"=>get(row,"model_gaps",[]),"constraint_model_gaps"=>get(row,"constraint_model_gaps",Dict()))
    end for id in frontier_ids)
    write_stage6_toml(joinpath(work,"verification_queue.toml"),Dict(
        "frontier_A"=>summary["frontier_A"],"frontier_B"=>summary["frontier_B"],"candidates"=>queued,
        "gaps"=>model_request_record.(filter(!card_replaceable,requests))))
    published=joinpath(work,"library")
    library===nothing || cp(library,published)
    result=isdir(staged) ? replenish_model_library!(requests,staged,published;attempt_budget) :
        Dict("accepted_count"=>0,"attempts"=>Dict{String,Any}[])
    write_stage6_toml(joinpath(work,"admission.toml"),result)
    mv(work,directory)
    result
end

function run_stage75_campaign(base,staged,output;options...)
    with_shell_geometry_cache() do
        stage75_campaign(base,staged,output;options...)
    end
end

function stage75_campaign(base,staged,output;model_library=nothing,cycles=2,segment_size=12,
        attempt_budget=8,reevaluation_budget=24,wall_clock_limit=Inf,candidate_timeout=Inf,
        max_reevaluation_batches=typemax(Int),reevaluation_workers=1)
    min(cycles,segment_size,attempt_budget,reevaluation_budget,max_reevaluation_batches)>0 ||
        throw(ArgumentError("campaign limits must be positive"))
    min(wall_clock_limit,candidate_timeout)>0 || throw(ArgumentError("campaign time limits must be positive"))
    1<=reevaluation_workers<=Threads.nthreads() || throw(ArgumentError("reevaluation workers exceed available Julia threads"))
    started=time_ns()
    remaining()=wall_clock_limit-(time_ns()-started)/1e9
    previous=stage7_checkpoint(base)
    get(previous.mission,"require_engineering_bounds",false) ||
        throw(ArgumentError("campaign requires the immutable full engineering contract"))
    model_library===nothing && !isempty(previous.models) && throw(ArgumentError("supply the source checkpoint library"))
    model_library===nothing || isempty(model_library_delta(model_library,previous.models)) ||
        throw(ArgumentError("source library differs from the checkpoint; apply a targeted reevaluation first"))
    mkpath(output)
    campaign=joinpath(output,"campaign.toml")
    localpath(path)=discovery_checkpoint_relpath(path,output)
    contract=Dict("source"=>localpath(base),"source_summary_sha256"=>stage7_digest(joinpath(base,"summary.toml")),
        "initial_library"=>model_library===nothing ? "" : localpath(model_library),"staged"=>localpath(staged),
        "cycles"=>cycles,"segment_size"=>segment_size,"attempt_budget"=>attempt_budget,
        "reevaluation_budget"=>reevaluation_budget)
    if isfile(campaign)
        saved=TOML.parsefile(campaign)
        for key in ("source","initial_library","staged")
            reference=get(saved,key,nothing)
            if reference isa AbstractString && !isempty(reference) && reference!=contract[key]
                saved[key]=localpath(discovery_checkpoint_path(output,reference))
            end
        end
        saved==contract || throw(ArgumentError("campaign contract changed"))
    else
        write_stage6_toml(campaign,contract)
    end
    checkpoint=base
    library=model_library
    rounds=Dict{String,Any}[]
    for index in 1:cycles
        remaining()>0 || break
        name="segment-"*lpad(index,3,'0')
        directory=mkpath(joinpath(output,name))
        finished=joinpath(directory,"segment_complete.toml")
        if isfile(finished)
            saved=TOML.parsefile(finished)
            checkpoint=discovery_checkpoint_path(output,saved["checkpoint"])
            library=isempty(saved["model_library"]) ? nothing : discovery_checkpoint_path(output,saved["model_library"])
            stage7_digest(joinpath(checkpoint,"summary.toml"))==saved["checkpoint_summary_sha256"] ||
                throw(ArgumentError("finished campaign checkpoint changed"))
            push!(rounds,saved)
            continue
        end
        search=joinpath(directory,"search")
        mission=stage7_checkpoint(checkpoint).mission
        isfile(joinpath(search,"mission.toml")) || stage75_fork_checkpoint(checkpoint,search)
        target=mission["budget"]+segment_size
        search_done=joinpath(directory,"search_complete.toml")
        if !isfile(search_done)
            summary=run_stage6_discovery(search;resume=true,budget=target,generations=mission["generations"]+1,
                model_library=library,wall_clock_limit=max(remaining(),eps()),candidate_timeout)
            length(summary["candidate_lineage"])==target || break
            write_stage6_toml(search_done,Dict("count"=>target,"summary_sha256"=>stage7_digest(joinpath(search,"summary.toml"))))
        end
        summary=stage7_checkpoint(search).summary
        stage7_digest(joinpath(search,"summary.toml"))==TOML.parsefile(search_done)["summary_sha256"] ||
            throw(ArgumentError("finished search segment changed"))
        remaining()>0 || break
        admission=joinpath(directory,"admission")
        if !isfile(joinpath(admission,"admission.toml")) && library!==nothing
            load_model_library!(library)
        end
        round=stage75_admit(search,library,joinpath(staged,name),admission;attempt_budget)
        checkpoint=search
        result=nothing
        if round["accepted_count"]>0
            remaining()>0 || break
            library=joinpath(admission,"library")
            overlay=joinpath(directory,"reevaluated")
            result=stage7_reevaluate(search,library,overlay;reevaluation_budget,resume=isdir(overlay),
                max_batches=max_reevaluation_batches,wall_clock_limit=max(remaining(),eps()),candidate_timeout,reevaluation_workers)
            result["status"]=="complete" || break
            checkpoint=overlay
            summary=stage7_checkpoint(overlay).summary
        end
        exports=stage75_export_frontiers(checkpoint,joinpath(directory,"hifi"))
        completed=Dict("segment"=>index,"checkpoint"=>localpath(checkpoint),
            "checkpoint_summary_sha256"=>stage7_digest(joinpath(checkpoint,"summary.toml")),
            "model_library"=>library===nothing ? "" : localpath(library),"candidates"=>target,
            "accepted_cards"=>round["accepted_count"],"reevaluated_count"=>result===nothing ? 0 : result["reevaluated_count"],
            "hifi_exports"=>exports,
            "frontier_A"=>summary["frontier_A"],"frontier_B"=>summary["frontier_B"],
            "best_burning_gains"=>summary["best_burning_gains"])
        write_stage6_toml(finished,completed)
        push!(rounds,completed)
    end
    report=Dict("status"=>length(rounds)==cycles ? "complete" : "paused","segments"=>rounds)
    write_stage6_toml(joinpath(output,"summary.toml"),report)
    report
end

function stage75_main(args)
    length(args)>=3 && iseven(length(args)-3) || throw(ArgumentError(
        "usage: run_stage75_campaign.jl CHECKPOINT STAGED OUTPUT [--model-library DIR] [--cycles N] [--segment-size N] "*
        "[--attempt-budget N] [--reevaluation-budget N] [--reevaluation-workers N] [--wall-clock-limit S] [--candidate-timeout S]"))
    options=Dict{String,String}()
    for i in 4:2:length(args)
        key=args[i]
        key in ("--model-library","--cycles","--segment-size","--attempt-budget","--reevaluation-budget","--reevaluation-workers",
            "--wall-clock-limit","--candidate-timeout","--max-reevaluation-batches") && !haskey(options,key) ||
            throw(ArgumentError("unknown or duplicate option $key"))
        options[key]=args[i+1]
    end
    int(key,default)=parse(Int,get(options,key,string(default)))
    report=run_stage75_campaign(args[1:3]...;model_library=get(options,"--model-library",nothing),
        cycles=int("--cycles",2),segment_size=int("--segment-size",12),attempt_budget=int("--attempt-budget",8),
        reevaluation_budget=int("--reevaluation-budget",24),reevaluation_workers=int("--reevaluation-workers",1),
        wall_clock_limit=parse(Float64,get(options,"--wall-clock-limit","Inf")),
        candidate_timeout=parse(Float64,get(options,"--candidate-timeout","Inf")),
        max_reevaluation_batches=int("--max-reevaluation-batches",typemax(Int)))
    println("Campaign ",report["status"]," · ",joinpath(args[3],"summary.toml"))
    report["status"]=="complete" ? 0 : 1
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && exit(stage75_main(ARGS))
