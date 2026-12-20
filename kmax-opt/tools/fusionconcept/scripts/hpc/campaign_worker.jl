isdefined(@__MODULE__,:campaign_task) || include(joinpath(@__DIR__,"search_helpers.jl"))
isdefined(@__MODULE__,:stage75_export_frontiers) || include(joinpath(@__DIR__,"..","export_stage75_hifi.jl"))

using FileWatching.Pidfile: mkpidlock, trymkpidlock
include("l5_collaboration.jl")

library_pointer()=strip(read(joinpath(campaign_root(),"libs","current_lib.txt"),String))
load_summary(dir)=isfile(joinpath(dir,"summary.toml")) ? TOML.parsefile(joinpath(dir,"summary.toml")) : nothing
candidate_count(s)=s===nothing ? 0 : length(s["candidate_lineage"])
pool_dir(wdir,pool)=joinpath(wdir,"pools",@sprintf("pool-%03d",pool),"base")

function record_burning_diagnostics!(diagnostics,row)
    row["bucket"]!="hard_reject" && get(row,"burn_eligible",false) || return
    temperature=stage65_sol_minimum((row,))
    gains=get(row,"gains",Dict())
    q=get(gains,"Q_sci_lower","unknown")
    margin=get(row,"worst_normalized_margin","unknown")
    blockers=Dict(id=>Dict("status"=>c["status"],"margin_lower"=>get(c,"margin_lower","unknown"),
        "nominal_margin"=>get(c,"margin","unknown"))
        for (id,c) in get(row,"constraints",Dict()) if c["status"]!="met")
    report=Dict("id"=>row["id"],"niche_key"=>get(row,"niche_key","unknown"),
        "Q_sci_lower"=>q,"Q_eng_lower"=>get(gains,"Q_eng_lower","unknown"),
        "min_sol_target_temperature_K"=>finite_concept_value(temperature) ? temperature : "unknown",
        "worst_normalized_margin"=>margin,"blocking_constraints"=>blockers,"detachment"=>stage6_sol_evidence(row))
    diagnostics["minimum_temperature_hits"]+=temperature<116_045.0
    best=diagnostics["best_detached_burning"]
    if temperature<get(best,"min_sol_target_temperature_K",Inf)
        diagnostics["best_detached_burning"]=report
    end
    closest=diagnostics["closest_to_frontier_A"]
    margin_rank(x)=finite_concept_value(x) ? x : -Inf
    if isempty(closest) || (length(blockers),-margin_rank(margin))<
            (length(closest["blocking_constraints"]),-margin_rank(closest["worst_normalized_margin"]))
        diagnostics["closest_to_frontier_A"]=report
    end
    if finite_concept_value(q) && q>get(diagnostics["best_burning_Q_sci"],"Q_sci_lower",-Inf)
        diagnostics["best_burning_Q_sci"]=report
    end
end

function campaign_detachment!(progress,summary)
    formal=get(summary,"burning_detachment",nothing)
    progress["burning_detachment"]=something(formal,"unknown")
    progress["detached_burning_count"]=formal===nothing ? "unknown" : formal["met"]
end

function publish_metrics(state,summary)
    file=joinpath(state["directory"],"progress.toml")
    old=isfile(file) ? TOML.parsefile(file) : Dict()
    completed=candidate_count(summary)
    done=get(old,"completed_candidates",0)
    @assert done<=completed
    coverage=get(old,"mechanism_combinations",Dict{String,Any}())
    pulses=get(old,"recovery_pulse_stats",Dict("attempted"=>0,"closed"=>0,"timed_out"=>0,
        "planned_supports"=>0,"computed_supports"=>0))
    maximum_defect=get(old,"max_relative_conservation_defect","unknown")
    diagnostics=Dict{String,Any}(key=>get(old,key,initial) for (key,initial) in (
        "minimum_temperature_hits"=>0,"best_detached_burning"=>Dict{String,Any}(),
        "closest_to_frontier_A"=>Dict{String,Any}(),"best_burning_Q_sci"=>Dict{String,Any}()))
    # Rebuild the legacy minimum once when migrating progress.
    diagnosed=haskey(old,"minimum_temperature_hits") ? done : 0
    mission=TOML.parsefile(joinpath(state["directory"],"mission.toml"))
    for i in min(done,diagnosed)+1:completed
        row=summary["candidate_lineage"][i]
        file_for(name)=discovery_checkpoint_file(state["directory"],row["id"],name)
        input=TOML.parsefile(file_for("proposal.toml"))
        outcome=TOML.parsefile(file_for("assessment.toml"))
        stage65_verified_assessment(outcome,input,mission)
        i>diagnosed && record_burning_diagnostics!(diagnostics,outcome)
        i>done || continue
        obs=candidate_observations(input["concept"],outcome)
        for s in obs.computed
            defect=get(s,"relative_conservation_defect",nothing)
            finite_concept_value(defect) || continue
            maximum_defect=finite_concept_value(maximum_defect) ? max(maximum_defect,defect) : defect
        end
        if obs.pulsed && RECOVERY_CARD in obs.modules
            pulses["attempted"]+=1
            pulses["closed"]+=obs.closed
            pulses["timed_out"]+=obs.timed_out
            pulses["planned_supports"]+=length(get(outcome,"support_plan",[]))
            pulses["computed_supports"]+=length(obs.computed)
        end
        isempty(obs.family) && continue
        entry=get!(coverage,obs.family,Dict{String,Any}("computed_candidates"=>0))
        entry["computed_candidates"]+=1
        for gain in ("Q_sci_lower","Q_eng_lower","E_net_adj","E_net_adj_lower")
            value=get(get(outcome,"gains",Dict()),gain,nothing)
            if finite_concept_value(value) && value>get(entry,gain,-Inf)
                entry[gain]=value
            end
        end
    end
    rows=summary["candidate_lineage"]
    macro_niches=sort!(unique([join(first(split(r["niche_key"],'|'),4),'|')
        for r in rows if get(r,"bucket","hard_reject")!="hard_reject" && haskey(r,"niche_key")]))
    scheduling=Dict("exploration"=>count(r->get(r,"search_budget","")=="exploration",rows),
        "progress"=>count(r->get(r,"search_budget","")=="progress",rows),
        "family_axis_leaders"=>count(r->startswith(get(r,"parent_pool",""),"family_axis_leaders:"),rows),
        "near_feasible"=>count(r->get(r,"parent_pool","")=="near_feasible",rows),
        "coupled"=>count(r->startswith(get(r,"operation",""),"continuous_coupled_"),rows),
        "lineage_pattern"=>count(r->get(r,"operation","")=="continuous_lineage_pattern",rows))
    burning=Set(summary["burning_candidates"])
    energy_values=filter(row->row["id"] in burning &&
        finite_concept_value(get(get(row,"gains",Dict()),"E_net_adj",nothing)),rows)
    best=copy(summary["best_burning_gains"])
    if !isempty(energy_values)
        row=argmax(r->r["gains"]["E_net_adj"],energy_values)
        best["E_net_adj"]=Dict("candidate"=>row["id"],"value"=>row["gains"]["E_net_adj"])
    end
    progress=Dict("timestamp"=>floor(Int,time()),"pool"=>state["pool"],"active_directory"=>state["directory"],
        "active_library"=>state["library"],"completed_candidates"=>completed,
        "hard_rejected"=>length(summary["hard_reject"]),"frontier_A"=>summary["frontier_A"],
        "frontier_B"=>summary["frontier_B"],"model_scope_net_gain_count"=>summary["model_scope_net_gain_count"],
        "full_physics_verified_net_gain"=>any(r->get(r,"full_physics_verified_net_gain",false)===true,rows),
        "best_burning_gains"=>best,
        "min_sol_target_temperature_K"=>summary["min_sol_target_temperature_K"],
        "best_burning_min_sol_target_temperature_K"=>summary["best_burning_min_sol_target_temperature_K"],
        "max_relative_conservation_defect"=>maximum_defect,"macro_niches"=>macro_niches,
        "mechanism_combinations"=>coverage,"recovery_pulse_stats"=>pulses,"adaptive_schedule"=>scheduling)
    progress["progress_family_counts"]=campaign_family_counts(rows)
    merge!(progress,diagnostics)
    campaign_detachment!(progress,summary)
    collaboration=joinpath(state["directory"],"l5_collaboration_metrics.toml")
    isfile(collaboration) && merge!(progress,TOML.parsefile(collaboration))
    if haskey(best,"Q_sci_lower") && get(diagnostics["best_burning_Q_sci"],"id","")==best["Q_sci_lower"]["candidate"]
        best["Q_sci_lower"]=merge(best["Q_sci_lower"],
            Dict("blocking_constraints"=>diagnostics["best_burning_Q_sci"]["blocking_constraints"]))
    end
    atomic_toml(file,progress)
end

# A follower can continue adding candidates while the leader admits its
# evidence. Freeze the checkpoint metadata and immutable receipt inputs used
# by Stage 7, including receipts that were inherited from earlier overlays.
function freeze_l5_stage_checkpoint(directory,output)
    destination=joinpath(output,"admission_checkpoint")
    isdir(destination) && return destination
    prepared=mktempdir(output)
    try
        for name in ("mission.toml","summary.toml")
            cp(joinpath(directory,name),joinpath(prepared,name))
        end
        summary=TOML.parsefile(joinpath(prepared,"summary.toml"))
        for row in summary["candidate_lineage"]
            id=row["id"]
            folder=mkpath(joinpath(prepared,id))
            for name in ("proposal.toml","assessment.toml")
                cp(discovery_checkpoint_file(directory,id,name),joinpath(folder,name))
            end
        end
        Base.Filesystem.rename(prepared,destination)
    finally
        isdir(prepared) && rm(prepared;recursive=true)
    end
    destination
end

function l5_rejected_attachments(root)
    path=joinpath(root,"l5_rejected_attachments.toml")
    isfile(path) ? TOML.parsefile(path)["attachments"] : Dict{String,Any}()
end

# Fixed-mode compilation used to expire with the temporary directory when
# an observation was admitted first. Keep the original bytes, including their
# priority, across admissions. Never refit against the newly published library.
function fixed_l5_drafts!(prepared,records)
    for row in records
        bytes=codeunits(row["toml"])
        FusionConceptStage01.card_content_digest(collect(bytes))==row["sha256"] ||
            throw(ArgumentError("fixed L5 draft digest mismatch"))
        name=row["file"]
        basename(name)==name && endswith(name,".toml") && name==TOML.parse(row["toml"])["id"]*".toml" ||
            throw(ArgumentError("invalid fixed L5 draft name"))
        path=joinpath(prepared,name)
        ispath(path) && throw(ArgumentError("duplicate fixed L5 draft"))
        write(path,bytes)
    end
end

# The fixed verifier compiles in demand order. Directory order instead
# ranks implementation names and can spend the whole support budget first.
function fixed_l5_draft_order!(paths,reports)
    rank=Dict(row["card_id"]=>i for (i,row) in enumerate(reports) if row["status"]=="compiled")
    sort!(paths;by=p->get(rank,first(splitext(basename(p))),typemax(Int)))
end

function stage_l5_drafts(state,output,snapshot,demand;compiled_files=String[],fixed_drafts=nothing,
        compile_report=joinpath(output,"l5_oracle_compile_report.toml"),origin=nothing,
        exclude_ticket::AbstractString="")
    F=FusionConceptStage01
    verified=TOML.parsefile(joinpath(output,"l5_verification_results.toml"))
    files=sort!(unique!(String[id*".toml" for row in verified["records"] for id in get(row,"attachment_ids",String[])]))
    samples=[r["file"] for r in verified["oracle_samples"] if r["status"]=="computed"]
    isempty(files) && isempty(samples) && isempty(compiled_files) && return String[]
    inbox=mkpath(joinpath(campaign_root(),"staged_inbox"))
    drafts=joinpath(inbox,"drafts")
    meta=joinpath(inbox,"meta.toml")
    flag=joinpath(inbox,"ready.flag")
    staged=String[]
    mktempdir(output) do prepared
        if fixed_drafts===nothing
            stage7_compile_l5_samples!(prepared,output,demand,state["library"];sampled_files=samples,allow_rejection=true)
        else
            fixed_l5_drafts!(prepared,fixed_drafts)
        end
        trymkpidlock(joinpath(inbox,".publish.lock");stale_age=30) do
            isfile(flag) && return
            isfile(joinpath(campaign_root(),"workers","worker-01","pending_admission.txt")) && return
            # A follower can finish verification against an older library while the leader publishes.
            libraries=unique([state["library"],library_pointer()])
            attachment_ids=Set(id for lib in libraries for id in keys(F.hifi_attachment_index(lib)))
            card_ids=Set(id for lib in libraries for id in keys(F.library_index(lib)))
            library_digest=l5_model_index_digest(libraries)
            rejected_attachments=l5_rejected_attachments(campaign_root())
            additions=filter(p->!(first(splitext(basename(p))) in attachment_ids),
                [joinpath(output,"attachments",file) for file in files])
            additions=filter(p->get(rejected_attachments,F.card_content_digest(read(p)),"")!=library_digest,additions)
            function attachment_priority(path)
                record=TOML.parsefile(path)
                orbit=get(record["evidence"],"alpha_orbit_confinement",nothing)
                if orbit!==nothing
                    veto=get(orbit,"resolved",false) &&
                        get(orbit,"prompt_loss_lower",0.)>get(orbit,"prompt_loss_limit",1.)
                    return (veto ? 0 : 2,record["candidate_id"],record["category"])
                end
                (1,record["candidate_id"],record["category"])
            end
            sort!(additions;by=attachment_priority)
            # Publish constraint observations together. A neutron or topology
            # response changes the equations, so trial it independently.
            observational(p)=TOML.parsefile(p)["category"] in ("alpha_orbit_confinement","plant_engineering")
            observations=filter(observational,additions)
            additions=isempty(observations) ? first(additions,min(1,length(additions))) : observations
            scope=Dict{String,Any}()
            if isempty(additions)
                reports=isfile(compile_report) ? TOML.parsefile(compile_report)["records"] : []
                contexts=Dict(r["card_id"]=>r for r in reports if r["status"]=="compiled")
                rejected=l5_rejected_cards(campaign_root())
                card_files=[compiled_files;filter(endswith(".toml"),readdir(prepared;join=true))]
                isempty(card_files) && return
                isempty(compiled_files) && fixed_l5_draft_order!(card_files,reports)
                incumbent_priority=Dict{String,Int}()
                for library in libraries, card in values(F.library_bytes(library,F.library_index(library)))
                    get(card,"kind","")=="process_closure" || continue
                    target=card["category"]
                    incumbent_priority[target]=max(get(incumbent_priority,target,0),card["priority"])
                end
                for path in card_files
                    id=first(splitext(basename(path)))
                    id in card_ids && continue
                    card=TOML.parsefile(path)
                    card["priority"]>get(incumbent_priority,card["category"],0) || continue
                    card_sha=F.card_content_digest(read(path))
                    context=get(contexts,id,Dict("target"=>card["category"],"candidate_count"=>0,
                        "sampling_digest"=>"", "domain_digest"=>F.discovery_contract_digest(card["domain"])))
                    scope=Dict{String,Any}(k=>context[k] for k in
                        ("target","candidate_count","sampling_digest","domain_digest"))
                    scope["card_sha256"]=card_sha
                    l5_card_cooling(rejected,scope,library_digest;card_sha) && continue
                    push!(additions,path)
                    break
                end
            end
            isempty(additions) && return
            resize!(additions,min(length(additions),8)) # The admission round's independent validation budget.
            names=basename.(additions)
            ticket="l5-auto-"*first(snapshot,12)*"-"*first(F.discovery_contract_digest(Dict("files"=>names)),8)
            ticket==exclude_ticket && return
            mkpath(drafts)
            if isfile(meta)
                existing=TOML.parsefile(meta)
                get(existing,"ticket","")==ticket && get(existing,"files",String[])==names &&
                    issubset(readdir(drafts),names) || return
            else
                isempty(readdir(drafts)) || return
                metadata=Dict{String,Any}("ticket"=>ticket,"files"=>names)
                !isempty(scope) && haskey(scope,"card_sha256") && (metadata["l5_model_card"]=scope)
                if origin!==nothing
                    metadata["source_checkpoint"]=origin.checkpoint
                    metadata["source_library"]=origin.library
                elseif get(state,"worker",1)!=1
                    metadata["source_checkpoint"]=freeze_l5_stage_checkpoint(state["directory"],output)
                    metadata["source_library"]=state["library"]
                end
                adaptive=isfile(joinpath(output,"adaptive-spec.toml"))
                compiled=filter(endswith(".toml"),readdir(prepared;join=true))
                if adaptive || !isempty(compiled)
                    metadata["l5_backlog"]=Dict{String,Any}("output"=>output,"snapshot"=>snapshot,
                        "checkpoint"=>get(metadata,"source_checkpoint",state["directory"]),
                        "library"=>get(metadata,"source_library",state["library"]))
                    if !adaptive
                        metadata["l5_backlog"]["fixed_drafts"]=[
                            Dict("file"=>basename(p),"toml"=>read(p,String),
                                "sha256"=>F.card_content_digest(read(p))) for p in compiled]
                    end
                end
                atomic_toml(meta,metadata)
            end
            for (src,name) in zip(additions,names)
                atomic_file(io->write(io,read(src)),joinpath(drafts,name))
            end
            atomic_line(flag,"ready")
            append!(staged,names)
        end
    end
    staged
end

function campaign_l5_sampling!(requests,checkpoint,attempt_budget,libraries;automatic=true)
    path=get(ENV,"FUSIONCONCEPT_L5_SOL_SAMPLING","")
    isempty(path) || stage7_add_l5_sol_sampling!(requests,stage7_checkpoint(checkpoint),path,attempt_budget)
    if automatic && get(ENV,"FUSIONCONCEPT_L5_AUTO_SAMPLING","1")=="1"
        stage7_auto_l5_sampling!(requests,checkpoint,libraries;rejected=l5_rejected_cards(campaign_root()))
    end
    requests
end

function publish(state,cache;summary=load_summary(state["directory"]),run_l5::Bool=true,
        search_seconds=nothing,on_wait=nothing,campaign_deadline=nothing)
    dir=state["directory"]
    summary===nothing && return
    started=time_ns()
    demand=with_registry_context(RegistryContext()) do
        load_model_library!(state["library"])
        model_contract_requests(dir;attempt_budget=8,cache,summary)
    end
    backend=get(ENV,"FUSIONCONCEPT_L5_BACKEND","off")
    mode=get(ENV,"FUSIONCONCEPT_L5_MODE","fixed")
    mode in ("fixed","adaptive") || throw(ArgumentError("unknown L5 collaboration mode $mode"))
    if run_l5 && backend!="off"
        try
            with_registry_context(RegistryContext()) do
                load_model_library!(state["library"])
                campaign_l5_sampling!(demand,dir,8,[state["library"],library_pointer()];automatic=mode=="fixed")
            end
        catch err
            err isa STAGE6_CANDIDATE_ERRORS || rethrow()
            atomic_toml(joinpath(dir,"l5_sampling_diagnostic.toml"),Dict("status"=>"incomplete","reason"=>sprint(showerror,err)))
        end
    end
    common=Dict("checkpoint"=>dir,"checkpoint_completed"=>candidate_count(summary),
        "signature_refresh_seconds"=>(time_ns()-started)/1e9,
        "signature_assemblies"=>cache.assembled,"signature_cache_hits"=>cache.hits)
    atomic_toml(joinpath(dir,"requests.toml"),merge(common,Dict("requests"=>model_request_record.(demand))))
    gaps=model_request_record.(filter(!card_replaceable,demand))
    queue=joinpath(dir,"verification_queue.toml")
    atomic_toml(queue,merge(common,Dict("gaps"=>gaps)))
    sampling=filter(r->haskey(r.details,"l5_calibration_cases"),demand)
    if run_l5 && backend!="off" && mode=="adaptive"
        budget_s=parse(Float64,get(ENV,"FUSIONCONCEPT_L5_BUDGET_S","360"))
        isfinite(budget_s) && budget_s>0 || throw(ArgumentError("positive L5 wall budget required"))
        earned=campaign_deadline===nothing || search_seconds===nothing ? nothing :
            get(state,"l5_pending_search_seconds",0.)+search_seconds
        # Reserve time for cancellation, receipt checks and attachment staging.
        reserved=budget_s+45
        if earned===nothing || (reserved/(earned+reserved)<.45 && campaign_deadline-time()>=reserved)
            result=campaign_l5_adaptive(state,summary,demand,backend,budget_s;
                search_seconds=earned===nothing ? search_seconds : earned,on_wait)
            atomic_toml(joinpath(dir,"l5_collaboration_metrics.toml"),result.metrics)
            earned===nothing || (state["l5_pending_search_seconds"]=0.)
        else
            state["l5_pending_search_seconds"]=earned
        end
    elseif run_l5 && backend!="off" && (!isempty(gaps) || !isempty(sampling))
        fidelity=parse(Int,get(ENV,"FUSIONCONCEPT_L5_FIDELITY","1"))
        budget_s=parse(Float64,get(ENV,"FUSIONCONCEPT_L5_BUDGET_S","45"))
        max_candidates=parse(Int,get(ENV,"FUSIONCONCEPT_L5_MAX_CANDIDATES","8"))
        requested=Set(String[id for row in gaps for id in row["affected_candidates"]])
        ranked=campaign_l5_rank(state,summary,campaign_l5_attachments(state);max_candidates,fidelity,candidates=requested)
        atomic_toml(queue,merge(common,Dict("priority_candidates"=>ranked,"gaps"=>Any[])))
        snapshot=FusionConceptStage01.discovery_contract_digest(Dict("frontier_A"=>summary["frontier_A"],
            "frontier_B"=>summary["frontier_B"],"gaps"=>gaps,"sampling"=>model_request_record.(sampling),
            "priority_candidates"=>ranked,"fidelity"=>fidelity,"library"=>state["library"],
            "verification_context"=>campaign_l5_context(state["library"]),"contract_version"=>4,
            "backend"=>backend,"max_candidates"=>max_candidates))
        output=joinpath(dir,"l5_verification",first(snapshot,16))
        requests_path=joinpath(output,"sampling_requests.toml")
        atomic_toml(requests_path,Dict("requests"=>model_request_record.(sampling)))
        with_registry_context(RegistryContext()) do
            load_model_library!(state["library"])
            verify_stage75_queue(dir,queue,output;backend,fidelity,budget_s,max_candidates,requests_path,resume_key=snapshot)
        end
        staged=get(ENV,"FUSIONCONCEPT_L5_AUTO_STAGE","1")=="0" ? String[] : stage_l5_drafts(state,output,snapshot,demand)
        receipt=joinpath(output,"l5_verification_results.toml")
        if isfile(receipt)
            verified=TOML.parsefile(receipt)
            rows=verified["records"]
            coverage=l5_gain_coverage(summary,fidelity==2 ? rows : Any[])
            elapsed=verified["elapsed_s"]
            wall=max(elapsed,time()-mtime(joinpath(dir,"mission.toml")))
            atomic_toml(joinpath(dir,"l5_collaboration_metrics.toml"),Dict(
                "l5_mode"=>"fixed","complete"=>verified["complete"],"l5_tier1_screened"=>count(r->haskey(r,"orbit_screen"),rows),
                "l5_tier1_vetoed"=>count(r->get(r,"orbit_vetoed",false),rows),
                "l5_tier2_reviewed"=>fidelity==2 ? count(r->r["status"]=="computed",rows) : 0,
                "l5_tier2_reference_envelope_used"=>fidelity==2 ? count(r->r["status"]=="computed" && haskey(r,"envelope_sha256"),rows) : 0,
                "l5_tier2_engineering_vetoes"=>fidelity==2 ? count(r->!isempty(get(r,"engineering_vetoes",[])),rows) : 0,
                "l5_gain_coverage"=>coverage,"l5_tier2_best_Q_eng"=>l5_single_task_max(coverage,"formal"),
                "l5_tier3_nominated_count"=>0,"l5_tier3_nominated_ids"=>String[],
                "l5_auto_sol_cards_staged"=>count(f->startswith(f,"l5_edge_burn_sol"),staged),
                "l5_auto_gk_cards_staged"=>count(f->startswith(f,"l5_gyrokinetic_transport"),staged),
                "l5_total_wall_seconds"=>elapsed,"l5_wall_time_fraction"=>elapsed/max(wall,eps())))
        end
    end
    frontiers=Set([summary["frontier_A"];summary["frontier_B"]])
    compact=map(demand) do req
        row=model_request_record(req)
        Dict{String,Any}("kind"=>req.kind,"target"=>req.target,"frequency"=>length(req.candidates),
            "replenishment_route"=>row["replenishment_route"],"replenishment_tier"=>row["replenishment_tier"],
            "touches_frontier"=>any(in(frontiers),req.candidates),
            "active_card_ids"=>sort!(unique([r["id"] for r in values(get(row,"active_cards",Dict()))])))
    end
    atomic_toml(joinpath(dir,"monitor_gaps.toml"),merge(common,Dict("requests"=>compact)))
    publish_metrics(state,summary)
end

function export_pool(wdir,state;archive=false)
    dir=state["directory"]
    isfile(joinpath(dir,"summary.toml")) || return
    output=mkpath(joinpath(dir,"hifi"))
    result=stage75_export_frontiers(dir,output)
    atomic_toml(joinpath(output,"export.toml"),Dict("exports"=>result))
    if archive
        registry=mkpath(joinpath(wdir,"completed_pools"))
        atomic_line(joinpath(registry,@sprintf("pool-%03d.txt",state["pool"])),dir)
    end
end

mutable struct WorkerState
    id::Int
    directory::String
    receipt::String
    data::Dict{String,Any}
    requests::ModelContractRequestCache
end
function update!(w;changes...)
    for (key,value) in changes
        w.data[String(key)]=value
    end
    atomic_toml(w.receipt,w.data)
end
function heartbeat(w,status;summary=load_summary(w.data["directory"]))
    atomic_toml(joinpath(w.directory,"heartbeat.toml"),
        Dict("timestamp"=>floor(Int,time()),"hostname"=>gethostname(),"job_id"=>get(ENV,"LSB_JOBID","local"),
             "worker_id"=>w.id,"profile"=>worker_profile(w.id),"pool"=>w.data["pool"],
             "julia_threads"=>Threads.nthreads(),
             "active_dir"=>w.data["directory"],"active_lib"=>w.data["library"],
             "completed_candidates"=>candidate_count(summary),"status"=>status))
end
function rotate!(w,library)
    export_pool(w.directory,w.data;archive=true)
    pool=w.data["pool"]+1
    update!(w;pool,library,directory=pool_dir(w.directory,pool),failed_sync="")
    empty!(w.requests.entries)
    GC.gc(false)
end
function free_kib()
    Base.Filesystem.diskstat(campaign_root()).available ÷ 1024
end

function reevaluate(w,library,output,seconds;candidate_timeout=worker_candidate_timeout(w.id),
        checkpoint=w.data["directory"],base_library=w.data["library"])
    resume=any(name->isfile(joinpath(output,name)),("reevaluation_plan.toml","reevaluation_planning.toml"))
    if isdir(output) && !resume
        Base.Filesystem.rename(output,output*".interrupted-"*string(time_ns()))
    end
    started=time()
    println("REEVALUATION_START timestamp=",started," worker=",w.id," output=",output," resume=",resume)
    flush(stdout)
    result=with_registry_context(RegistryContext()) do
        load_model_library!(base_library)
        try
            stage7_reevaluate(checkpoint,library,output;
                reevaluation_budget=24,resume,max_batches=1,reevaluation_workers=Threads.nthreads(),
                wall_clock_limit=seconds,candidate_timeout)
        finally
            GC.gc(true)
        end
    end
    println("REEVALUATION_END timestamp=",time()," worker=",w.id," status=",result["status"],
        " elapsed=",round(time()-started;digits=3),"s")
    flush(stdout)
    result
end

function claim_admission(w)
    inbox=mkpath(joinpath(campaign_root(),"staged_inbox"))
    mkpidlock(joinpath(inbox,".publish.lock");stale_age=30) do
        claim_staged_admission(w,inbox)
    end
end

function claim_staged_admission(w,inbox)
    pending=joinpath(w.directory,"pending_admission.txt")
    flag=joinpath(inbox,"ready.flag")
    if !isfile(pending)
        isfile(flag) && load_summary(w.data["directory"])!==nothing || return nothing
        atomic_line(pending,w.data["admission"]+1)
    end
    index=parse(Int,strip(read(pending,String)))
    if index<=w.data["admission"]
        rm(pending)
        return nothing
    end
    @assert index==w.data["admission"]+1
    dir=mkpath(joinpath(campaign_root(),"admissions",@sprintf("admit-%03d",index)))
    staged=joinpath(dir,"staged")
    if !isdir(staged)
        Base.Filesystem.rename(joinpath(inbox,"drafts"),staged)
    end
    mkpath(joinpath(inbox,"drafts"))
    for name in ("meta.toml","ready.flag")
        target=joinpath(dir,name)
        isfile(target) || Base.Filesystem.rename(joinpath(inbox,name),target)
    end
    (;dir,staged,pending,index)
end

function stage_l5_backlog(state,metadata;exclude_ticket::AbstractString="")
    backlog=get(metadata,"l5_backlog",nothing)
    backlog===nothing && return false
    output=backlog["output"]
    relative=relpath(realpath(output),campaign_root())
    !isabspath(relative) && first(splitpath(relative))!=".." ||
        throw(ArgumentError("automatic admission output must be inside the campaign"))
    if haskey(backlog,"fixed_drafts")
        return !isempty(stage_l5_drafts(state,output,backlog["snapshot"],ModelContractRequest[];
            fixed_drafts=backlog["fixed_drafts"],
            origin=(;checkpoint=backlog["checkpoint"],library=backlog["library"]),exclude_ticket))
    end
    sampling=joinpath(output,"sampling")
    requests=joinpath(sampling,"requests.toml")
    compiled=joinpath(sampling,"verified","compiled")
    completed=campaign_l5_phase_receipt(sampling)["complete"]
    demand=completed && isfile(requests) ? [ModelContractRequest(r["kind"],r["target"],r["affected_candidates"],r)
        for r in TOML.parsefile(requests)["requests"]] : ModelContractRequest[]
    files=completed && isdir(compiled) ? filter(endswith(".toml"),readdir(compiled;join=true)) : String[]
    !isempty(stage_l5_drafts(state,output,backlog["snapshot"],demand;compiled_files=files,
        compile_report=joinpath(sampling,"verified","l5_oracle_compile_report.toml"),
        origin=(;checkpoint=backlog["checkpoint"],library=backlog["library"]),exclude_ticket))
end

function inspect_and_admit(w,seconds)
    started=time()
    tx=claim_admission(w)
    tx===nothing && return false
    (;dir,staged,pending,index)=tx
    metadata=TOML.parsefile(joinpath(dir,"meta.toml"))
    ticket=get(metadata,"ticket","")
    source=get(metadata,"source_checkpoint",w.data["directory"])
    source_library=get(metadata,"source_library",w.data["library"])
    if source!=w.data["directory"] && startswith(ticket,"l5-auto-")
        root=campaign_root()
        for path in (source,source_library)
            relative=relpath(realpath(path),root)
            !isabspath(relative) && first(splitpath(relative))!=".." ||
                throw(ArgumentError("automatic admission sources must be inside the campaign"))
        end
    else
        source=w.data["directory"]
        source_library=w.data["library"]
    end
    receipt=joinpath(dir,"admission.toml")
    library=joinpath(dir,"candidate_library")
    if !isfile(receipt)
        if isdir(library)
            Base.Filesystem.rename(library,library*".interrupted-"*string(time_ns()))
        end
        admission=with_registry_context(RegistryContext()) do
            load_model_library!(w.data["library"])
            requests=model_contract_requests(source;attempt_budget=8,cache=w.requests)
            startswith(ticket,"l5-auto-") && campaign_l5_sampling!(requests,source,8,[w.data["library"]];automatic=false)
            atomic_toml(joinpath(dir,"requests.toml"),Dict("requests"=>model_request_record.(requests)))
            cp(w.data["library"],library)
            replenish_model_library!(requests,staged,library;attempt_budget=8)
        end
        atomic_toml(receipt,admission)
    end
    admission=TOML.parsefile(receipt)
    println("ADMISSION_READY timestamp=",time()," worker=",w.id," accepted=",admission["accepted_count"],
        " accepted_attachments=",get(admission,"accepted_attachments",0),
        " receipt=",receipt," elapsed=",round(time()-started;digits=3),"s")
    flush(stdout)
    result=nothing
    accepted_cards=get(admission,"accepted_count",0)
    accepted_attachments=get(admission,"accepted_attachments",0)
    if accepted_cards>0 || accepted_attachments>0
        remaining=seconds-(time()-started)
        remaining>0 || return true
        overlay=joinpath(dir,"reevaluated")
        result=reevaluate(w,library,overlay,remaining;candidate_timeout=300.0)
        result["status"]=="paused" && return true
        requests=with_registry_context(RegistryContext()) do
            load_model_library!(w.data["library"])
            model_contract_requests(source;attempt_budget=8,cache=w.requests)
        end
        stage7_report(joinpath(dir,"report.md"),requests,admission,result)
        accepted=filter(r->r["status"]=="accepted",admission["attempts"])
        # Historical card-only receipts omit the kind. For mixed admissions,
        # the candidate library's published attachment index supplies the type.
        indexed_attachments=accepted_attachments>0 ? FusionConceptStage01.hifi_attachment_index(library) : Dict()
        attachment(r)=haskey(r,"kind") ? r["kind"]=="hifi_attachment_record" : haskey(indexed_attachments,r["id"])
        proposed_attachments=Set{String}(r["id"] for r in accepted if attachment(r))
        proposed_cards=Set{String}(r["id"] for r in accepted if !attachment(r))
        counts_match=length(proposed_cards)==accepted_cards && length(proposed_attachments)==accepted_attachments
        uses_addition(reevaluation)=any(r->get(r,"computed_support_count",0)>0 &&
            (any(in(proposed_cards),get(r,"active_cards",String[])) ||
             any(in(proposed_attachments),get(r,"hifi_attachments",String[]))),get(reevaluation,"candidates",[]))
        accepted_reevaluation(row)=row["status"]=="complete" && get(row,"publication_accepted",false)===true
        proof=result;proof_path=overlay
        if counts_match && accepted_reevaluation(result) && !uses_addition(result) && source!=w.data["directory"]
            remaining=seconds-(time()-started)
            remaining>0 || return true
            proof_path=joinpath(dir,"source_reevaluated")
            proof=reevaluate(w,library,proof_path,remaining;candidate_timeout=300.,checkpoint=source,base_library=source_library)
            proof["status"]=="paused" && return true
        end
        if counts_match && accepted_reevaluation(result) && accepted_reevaluation(proof) && uses_addition(proof)
            final_lib=joinpath(campaign_root(),"libs",@sprintf("lib-%02d",index))
            if !isdir(final_lib)
                tmp=final_lib*".pending-"*string(time_ns())
                cp(library,tmp)
                Base.Filesystem.rename(tmp,final_lib)
            end
            @assert read(joinpath(final_lib,"library.toml"))==read(joinpath(library,"library.toml"))
            # Write before finalizing the worker state. A restart replays this
            # idempotent pointer update until the pending transaction is removed.
            atomic_line(joinpath(campaign_root(),"libs","current_lib.txt"),final_lib)
            old=TOML.parsefile(joinpath(overlay,"baseline_summary.toml"))
            new=TOML.parsefile(joinpath(overlay,"summary.toml"))
            metrics(s)=Dict("frontier_A"=>length(s["frontier_A"]),"frontier_B"=>length(s["frontier_B"]),
                "best_burning_gains"=>s["best_burning_gains"],
                "model_scope_net_gain_count"=>s["model_scope_net_gain_count"])
            before=Set([old["frontier_A"];old["frontier_B"]])
            after=Set([new["frontier_A"];new["frontier_B"]])
            demotions=count(r->r["id"] in before && r["id"] ∉ after &&
                any(in(proposed_attachments),get(r,"hifi_attachments",String[])),result["candidates"])
            constraint_changes=sum((length(r["constraints"]) for r in result["candidates"]);init=0)
            atomic_toml(joinpath(dir,"publication.toml"),Dict(
                "status"=>"published","ticket"=>ticket,"library"=>final_lib,"reevaluation"=>overlay,
                "admitted"=>accepted_cards,"admitted_attachments"=>accepted_attachments,
                "attachments"=>sort!(collect(proposed_attachments)),"reevaluated"=>result["reevaluated_count"],
                "publication_accepted"=>true,"cards"=>sort!(collect(proposed_cards)),
                "frontier_demotions"=>demotions,"constraint_changes_count"=>constraint_changes,
                "conservation_max"=>maximum(filter(v->v isa Real,
                    [result["max_computed_conservation_defect"],proof["max_computed_conservation_defect"]])),
                "usage_reevaluation"=>proof_path,"usage_reevaluated"=>proof["reevaluated_count"],"metrics_before"=>metrics(old),"metrics_after"=>metrics(new)))
            update!(w;admission=index,library=final_lib,directory=overlay)
            rm(pending)
            if stage_l5_backlog(w.data,metadata)
                publish_metrics(w.data,new)
            else
                publish(w.data,w.requests;run_l5=false)
            end
            return true
        end
    end
    reason=result===nothing ? "no_accepted_addition" : "reevaluation_rejected"
    scope=get(metadata,"l5_model_card",nothing)
    automatic=startswith(ticket,"l5-auto-")
    no_addition=reason=="no_accepted_addition"
    if automatic && scope!==nothing && (no_addition || (accepted_cards==1 && accepted_attachments==0))
        file=only(metadata["files"])
        F=FusionConceptStage01
        card_path=joinpath(staged,file)
        F.card_content_digest(read(card_path))==scope["card_sha256"] ||
            throw(ArgumentError("automatic card digest differs from its admission scope"))
        card=TOML.parsefile(card_path)
        card["category"]==scope["target"] && F.discovery_contract_digest(card["domain"])==scope["domain_digest"] ||
            throw(ArgumentError("automatic card target or domain differs from its admission scope"))
        rejected=l5_rejected_cards(campaign_root())
        row=merge(scope,Dict("model_library_digest"=>l5_model_index_digest([w.data["library"]]),
            "admission"=>index,"reason"=>reason))
        no_addition && (row["sampling_digest"]="")
        filter!(r->r["admission"]!=index,rejected)
        push!(rejected,row)
        atomic_toml(joinpath(campaign_root(),"l5_rejected_cards.toml"),Dict("schema"=>1,"cards"=>rejected))
    elseif automatic && accepted_cards==0 && (no_addition || accepted_attachments>0)
        rejected=l5_rejected_attachments(campaign_root())
        digest=l5_model_index_digest([w.data["library"]])
        if no_addition
            for file in metadata["files"]
                path=joinpath(staged,file)
                basename(file)==file && endswith(file,".toml") && isfile(path) || continue
                rejected[FusionConceptStage01.card_content_digest(read(path))]=digest
            end
        else
            for row in admission["attempts"]
                row["status"]=="accepted" || continue
                sha=get(row,"sha256",get(indexed_attachments,row["id"],nothing))
                sha===nothing || (rejected[sha]=digest)
            end
        end
        atomic_toml(joinpath(campaign_root(),"l5_rejected_attachments.toml"),Dict("schema"=>1,"attachments"=>rejected))
    end
    atomic_toml(joinpath(dir,"publication.toml"),Dict("status"=>"rejected","reason"=>reason,
        "ticket"=>ticket,"admitted"=>accepted_cards,"admitted_attachments"=>accepted_attachments,
        "reevaluation"=>result===nothing ? Dict() : filter(kv->first(kv)!="candidates",result)))
    update!(w;admission=index)
    rm(pending)
    stage_l5_backlog(w.data,metadata;exclude_ticket=ticket)
    true
end

function sync_worker_library!(w,library,seconds)
    heartbeat(w,"reevaluation")
    if load_summary(w.data["directory"])===nothing
        update!(w;library,failed_sync="")
        return
    end
    overlay=joinpath(w.directory,"reevals",@sprintf("%s-pool-%03d",basename(library),w.data["pool"]))
    accept_worker_sync!(w,library,overlay,reevaluate(w,library,overlay,seconds))
end

function accept_worker_sync!(w,library,overlay,result)
    if result["status"]=="complete" && get(result,"publication_accepted",false)===true
        update!(w;library,directory=overlay,failed_sync="")
        publish(w.data,w.requests;run_l5=false)
    elseif result["status"]=="rejected"
        pool=w.data["pool"]
        alert=joinpath(campaign_root(),"alerts",@sprintf("worker-%02d-sync-%s-pool-%03d.toml",w.id,basename(library),pool))
        candidates=filter(get(result,"candidates",[])) do row
            row["new_regression_to_unavailable"] || row["new_incomplete_support"] || !row["conservation_accepted"]
        end
        atomic_toml(alert,merge(result,Dict("worker"=>w.id,"pool"=>pool,"source_library"=>w.data["library"],
            "checkpoint"=>w.data["directory"],"target_library"=>library,"reevaluation"=>overlay,
            "candidates"=>candidates)))
        if w.id!=1
            rotate!(w,library)
            println("FOLLOWER_SYNC_ROTATED worker=",w.id," from_pool=",pool," to_pool=",w.data["pool"],
                " library=",basename(library)," alert=",alert)
            flush(stdout)
        else
            update!(w;failed_sync=library)
        end
    end
    result
end

function worker_discovery_segment(dir,library,seconds,id,tw;resume,segment_limit,options...)
    with_registry_context(RegistryContext()) do
        run_stage6_discovery(dir;resume,options...,segment_limit,
            model_library=library,search_schedule="stage105",wall_clock_limit=seconds,
            proposal_registry=joinpath(campaign_root(),"proposal_reservations"),
            seed_workers=tw,candidate_workers=tw,candidate_timeout=worker_candidate_timeout(id))
    end
end

function worker_main(args=ARGS)
    id=parse(Int,only(args))
    1<=id<=8 || throw(ArgumentError("worker index must be from 1 to 8"))
    campaign_threads!()
    tw=Threads.nthreads()
    wdir=joinpath(campaign_root(),"workers",@sprintf("worker-%02d",id))
    state_file=joinpath(wdir,"state.toml")
    data=isfile(state_file) ? TOML.parsefile(state_file) :
        Dict{String,Any}("worker"=>id,"pool"=>1,"admission"=>0,"library"=>library_pointer(),
            "directory"=>pool_dir(wdir,1),"failed_sync"=>"")
    @assert data["worker"]==id
    w=WorkerState(id,wdir,state_file,data,ModelContractRequestCache())
    update!(w)
    deadline=env_int("CAMPAIGN_DEADLINE")
    handoff=env_int("JOB_START")+119*3600
    cap=parse(Int,get(ENV,"POOL_CAP","1200"))
    generations=parse(Int,get(ENV,"POOL_GENS","120"))
    profile=worker_profile(id)
    seeds=with_registry_context(RegistryContext()) do
        campaign_seeds(profile,w.data["library"])
    end
    println("JULIA_WORKER_READY job=",get(ENV,"LSB_JOBID","local")," worker=",id," profile=",profile,
            " host=",gethostname()," threads=",tw)
    flush(stdout)
    heartbeat(w,"starting")
    while true
        now=time()
        disposition=isfile(joinpath(campaign_root(),"PAUSE")) ? "paused" :
            free_kib()<50_000_000_000÷1024 ? "storage" :
            now>=deadline ? "complete" :
            now>=handoff ? "handoff" : ""
        if !isempty(disposition)
            disposition in ("complete","paused") && export_pool(w.directory,w.data)
            heartbeat(w,disposition)
            atomic_line(joinpath(wdir,"exit.txt"),get(ENV,"LSB_JOBID","local")*" "*disposition)
            return
        end

        seconds=min(isodd(id) ? 3000.0 : 3600.0,deadline-now,handoff-now)
        summary=load_summary(w.data["directory"])
        n=candidate_count(summary)
        # Only worker 01 may claim the ready flag. Finish its transaction even
        # if the current pool has just reached a rollover boundary.
        if id==1 && (isfile(joinpath(campaign_root(),"staged_inbox","ready.flag")) ||
                    isfile(joinpath(wdir,"pending_admission.txt")))
            heartbeat(w,"admission")
            inspect_and_admit(w,seconds) && continue
        end
        library=library_pointer()
        pool_cap=summary===nothing ? cap : min(cap,summary["mission"]["budget"])
        if n>=pool_cap || (summary!==nothing && haskey(summary,"unfilled_slot")) ||
                (id!=1 && w.data["library"]!=library && n>=2200)
            rotate!(w,library)
            continue
        end
        if id!=1 && w.data["library"]!=library
            sync_worker_library!(w,library,seconds)
            continue
        end

        heartbeat(w,"running";summary)
        dir=w.data["directory"]
        resume=isfile(joinpath(dir,"mission.toml"))
        # Keep the cohort width and mission contract signed by an existing pool.
        pool_options=resume ? (;) : (;task=campaign_task(),budget=cap,generations,
            seed=env_int("BASE_SEED")+id*1000+w.data["pool"],seeds,proposal_width=worker_proposal_width(tw))
        seg_started=time_ns()
        result=worker_discovery_segment(dir,w.data["library"],seconds,id,tw;resume,pool_options...,
            segment_limit=isodd(id) ? 54 : 36)
        search_seconds=(time_ns()-seg_started)/1e9
        finished=candidate_count(result)
        if finished>0
            publish(w.data,w.requests;summary=result,run_l5=finished>n,search_seconds,campaign_deadline=deadline,
                on_wait=()->heartbeat(w,"l5_collaboration";summary=result))
        end
        GC.gc(fld(finished,300)>fld(n,300))
        heartbeat(w,"running";summary=result)
    end
end
# A finite campaign uses the same reservations, transaction inbox and
# follower synchronization as a rolling campaign. Only the producing
# pool supplies samples. Other pools remain unseen until publication.
function withdraw_worker_cards!(workers,remaining)
    library=library_pointer()
    index=TOML.parsefile(joinpath(library,"library.toml"))
    isempty(index["cards"]) && return
    all(w->w.data["library"]==library,workers) ||
        throw(ArgumentError("synchronize all workers before withdrawal"))
    lib=joinpath(campaign_root(),"libs","withdrawn")
    ispath(lib) && throw(ArgumentError("withdrawal requires a fresh directory"))
    attachments=FusionConceptStage01.hifi_attachment_index(library)
    mkpath(lib)
    if !isempty(attachments)
        cp(joinpath(library,"attachments"),joinpath(lib,"attachments"))
    end
    atomic_toml(joinpath(lib,"library.toml"),Dict("schema"=>1,"cards"=>Dict(),"attachments"=>attachments))
    # The bounded campaign owns all workers. Finish every replacement
    # checkpoint and request list before switching the active library.
    replacements=map(workers) do w
        base=w.data["directory"]
        output=joinpath(w.directory,"revocation")
        old=stage7_checkpoint_header(base)
        old.models==index["cards"] || throw(ArgumentError("stale withdrawal source"))
        fresh=stage7_reassess_revocation(base,lib,output;
            candidate_timeout=worker_candidate_timeout(w.id),wall_clock_limit=remaining())
        any(stage65_timed_out,fresh.records) && throw(ArgumentError("withdrawal timed out"))
        state=merge(w.data,Dict("directory"=>output,"library"=>lib,"failed_sync"=>"",
            "withdrawal_source"=>base,"withdrawal_library"=>library))
        cache=ModelContractRequestCache()
        publish(state,cache;summary=fresh.summary,run_l5=false)
        (;state,cache)
    end
    remaining()
    for (w,next) in zip(workers,replacements)
        w.data=next.state
        w.requests=next.cache
        update!(w)
    end
    atomic_line(joinpath(campaign_root(),"libs","current_lib.txt"),lib)
end

function bounded_shell_search(path)
    campaign_threads!()
    spec=TOML.parsefile(path)
    pools=spec["pools"]
    root=campaign_root()
    limit=spec["wall_seconds"]
    1<=length(pools)<=8 && isfinite(limit) && limit>0 || throw(ArgumentError("invalid pool count or deadline"))
    deadline=time()+limit
    remaining()=begin
        left=deadline-time()
        left>0 || throw(ConceptDeadlineExceeded())
        left
    end
    initial=mkpath(joinpath(root,"libs","initial"))
    atomic_toml(joinpath(initial,"library.toml"),Dict("schema"=>1,"cards"=>Dict()))
    atomic_line(joinpath(root,"libs","current_lib.txt"),initial)
    task=discovery_concept_task(spec["task"])
    workers=WorkerState[]
    for (id,pool) in enumerate(pools)
        dir=joinpath(root,"workers",@sprintf("worker-%02d",id))
        data=Dict{String,Any}("worker"=>id,"pool"=>1,"admission"=>0,"library"=>initial,
            "directory"=>pool_dir(dir,1),"failed_sync"=>"")
        w=WorkerState(id,dir,joinpath(dir,"state.toml"),data,ModelContractRequestCache())
        update!(w)
        push!(workers,w)
        seeds=pool["seeds"]
        summary=worker_discovery_segment(data["directory"],initial,remaining(),id,1;
            resume=false,task,seeds,seed=spec["seed"],budget=pool["budget"],generations=pool["generations"],
            proposal_width=get(pool,"proposal_width",1),failure_feedback=spec["failure_feedback"],
            segment_limit=length(seeds))
        candidate_count(summary)==length(seeds) || error("incomplete root cohort")
        publish(data,w.requests;summary,run_l5=false)
    end
    leader=first(workers)
    if spec["automatic_library"]
        get(ENV,"FUSIONCONCEPT_L5_BACKEND","off")!="off" || error("automatic library requires an L5 backend")
        publish(leader.data,leader.requests;campaign_deadline=deadline)
        while inspect_and_admit(leader,remaining())
            for w in workers[2:end]
                while w.data["library"]!=library_pointer()
                    result=sync_worker_library!(w,library_pointer(),remaining())
                    result["status"]=="rejected" && error("held-out pool rejected synchronization")
                end
            end
        end
    end
    for (w,pool) in zip(workers,pools)
        for n in get(pool,"segments",[pool["budget"]])
            summary=worker_discovery_segment(w.data["directory"],w.data["library"],remaining(),w.id,1;
                resume=true,segment_limit=n)
            publish(w.data,w.requests;summary,run_l5=false)
            haskey(summary,"unfilled_slot") && break
        end
    end
    get(spec,"withdraw",false) && withdraw_worker_cards!(workers,remaining)
    atomic_toml(joinpath(root,"elapsed.toml"),Dict("elapsed_s"=>limit-remaining(),"limit_s"=>limit))
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    if length(ARGS)==2 && first(ARGS)=="--bounded"
        if get(ENV,"FUSIONCONCEPT_L5_BACKEND","off")!="off"
            FusionConceptStage01.ensure_l5_backend!()
            include(joinpath(@__DIR__,"..","validate_stage10a.jl"))
        end
        with_shell_geometry_cache(()->bounded_shell_search(last(ARGS)))
    else
        with_shell_geometry_cache(worker_main)
    end
end
