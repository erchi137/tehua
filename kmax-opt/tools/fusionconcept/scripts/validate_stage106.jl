isdefined(@__MODULE__,:stage105_search_report) || include("validate_stage105.jl")
isdefined(@__MODULE__,:inspect_and_admit) || include("hpc/campaign_worker.jl")
isdefined(@__MODULE__,:prepare_campaign_oracle) || include("hpc/prepare_oracle.jl")

const STAGE106_QUENCH=joinpath(STAGE105_REPO,"models","staged","stage92","adiabatic_stabilizer_linear_quench.toml")
const STAGE106_PLATEAU=3.236008098217153

function stage106_search_report(checkpoint,output)
    pool=stage7_checkpoint(checkpoint)
    configs=[TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))["concept"] for id in pool.ids]
    report=stage105_search_report(checkpoint,output;prior=pool,configs)
    rows=pool.records
    family=stage105_family.(configs)
    complete(r)=r["bucket"]!="hard_reject" && !isempty(get(r,"support",[])) &&
        length(r["support"])==length(r["support_plan"]) && all(s->s["status"]=="computed",r["support"])
    q(r)=stage10c_metric(r,"Q_sci_lower")
    compact=momentum=cooled=sol_attempts=cooled_attempts=0
    progress_trials=0
    changed_limits=String[]
    hot_heating_increases=String[]
    plateau_breaks=String[]
    family_moves=Dict(f=>Dict("compact_high_field"=>0,"continuous_lineage_pattern"=>0,
        "multidimensional"=>0,"local_tuning"=>0,"warm_climb_slots"=>0,"scheduled_local"=>0,
        "sol_opportunities"=>0,"sol_attempts"=>0,"cooled_slots"=>0)
        for f in unique(family))
    overheated=Dict{String,Vector{String}}()
    hybrid_peak=fill(-Inf,length(rows))
    hybrid_generations=[Set{Int}() for _ in rows]
    hybrid_record_ids=[String[] for _ in rows]
    best_burning=-Inf
    for (i,row) in enumerate(rows)
        if family[i]=="inductive" && complete(row) && get(row,"burn_eligible",false) && finite_concept_value(q(row))
            best_burning=max(best_burning,q(row))
        end
        op=get(row,"operation","")
        interval=get(row,"sol_attempt_interval",0)
        cooled+=interval==8 && get(row,"parent_pool","")!="frontier_repair"
        sol_attempts+=op=="continuous_coupled_sol_detachment"
        cooled_attempts+=op=="continuous_coupled_sol_detachment" && interval==8
        parents=get(row,"parent_indices",[])
        length(parents)==1 || continue
        j=only(parents)
        parent=rows[j]
        if stage106_hot_low_q(parent) && get(row,"search_budget","")=="progress" &&
                (op=="continuous_lineage_pattern" || startswith(op,"continuous_coupled_hot_low_q_"))
            any(m->m["coordinate"]=="heating" && m["log_step"]>0,get(row,"coordinate_steps",[])) &&
                push!(hot_heating_increases,row["id"])
        end
        if get(row,"search_budget","")=="progress" && startswith(op,"continuous_")
            progress_trials+=1
            FC.concept_engineering_contract(configs[i])==FC.concept_engineering_contract(configs[j]) ||
                push!(changed_limits,row["id"])
        end
        get(row,"search_budget","")=="progress" && !stage105_cold(parent) && begin
            compact+=op=="continuous_coupled_compact_high_field"
            momentum+=op=="continuous_lineage_pattern"
            counts=family_moves[family[i]]
            counts["compact_high_field"]+=op=="continuous_coupled_compact_high_field"
            counts["continuous_lineage_pattern"]+=op=="continuous_lineage_pattern"
            if get(row,"parent_pool","")!="frontier_repair"
                if haskey(row,"warm_climb_turn")
                    counts["warm_climb_slots"]+=1
                    counts["scheduled_local"]+=mod1(row["warm_climb_turn"],5) in (1,3)
                end
                counts["sol_opportunities"]+=interval>0
                counts["sol_attempts"]+=op=="continuous_coupled_sol_detachment"
                counts["cooled_slots"]+=interval==8
                counts["multidimensional"]+=op=="continuous_lineage_pattern" ||
                    startswith(op,"continuous_coupled_") && op!="continuous_coupled_sol_detachment"
                counts["local_tuning"]+=get(row,"local_burning_step",false)
            end
        end
        complete(row) && complete(parent) && family[j]==family[i] && row["task"]==parent["task"] || continue
        x,y=q(parent),q(row)
        all(finite_concept_value,(x,y)) || continue
        if family[i]=="inductive" && get(row,"burn_eligible",false) && y>max(x,STAGE106_PLATEAU)
            push!(plateau_breaks,row["id"])
        end
        if family[i]=="closed_open_hybrid" && min(x,y)>=0.2
            peak=max(x,hybrid_peak[j])
            union!(hybrid_generations[i],hybrid_generations[j])
            append!(hybrid_record_ids[i],hybrid_record_ids[j])
            if y>peak
                push!(hybrid_generations[i],row["generation"])
                push!(hybrid_record_ids[i],row["id"])
            end
            hybrid_peak[i]=max(peak,y)
        end
        if y>x && stage106_hot_low_q(parent) && (startswith(op,"continuous_coupled_hot_low_q_") || op=="continuous_lineage_pattern")
            push!(get!(Vector{String},overheated,family[i]),row["id"])
        end
    end
    checks=Dict("candidate_budget"=>180<=length(rows)<=200,"nine_cards"=>length(pool.models)==9,
        "strict_family_quota"=>report["checks"]["strict_family_quotas"] && length(report["families"])==6 &&
            all(v->v["progress_fraction"]<=0.35,values(report["families"])),
        "inductive_burning_above_plateau"=>!isempty(plateau_breaks),
        "warm_compact_and_lineage_moves"=>compact>0 && momentum>0,
        "hybrid_multigeneration_above_threshold"=>maximum(length,hybrid_generations)>=2,
        "hot_low_q_progress"=>isempty(hot_heating_increases) && all(f->haskey(overheated,f),("current_free","open_mirror","reversed_open")),
        "progress_engineering_limits_preserved"=>progress_trials>0 && isempty(changed_limits),
        "sol_cooldown_observed"=>cooled>0,
        "frontier_B_and_complete_inputs"=>report["frontier_B"]>=1 && report["checks"]["frontier_inputs"],
        "all_supports_conserved"=>report["checks"]["conservation"],
        "no_full_physics_claim"=>report["checks"]["no_full_physics_claim"])
    merge!(report,Dict("status"=>all(values(checks)) ? "passed" : "failed","stage106_checks"=>checks,
        "best_inductive_burning_Q_sci_lower"=>isfinite(best_burning) ? best_burning : "unavailable",
        "inductive_breakthrough_candidate_ids"=>plateau_breaks,"hot_heating_increases"=>hot_heating_increases,
        "compact_high_field"=>compact,"continuous_lineage_pattern"=>momentum,
        "family_moves"=>family_moves,"continuous_progress_trials"=>progress_trials,"changed_engineering_limits"=>changed_limits,
        "hybrid_record_ids"=>hybrid_record_ids[argmax(i->(length(hybrid_generations[i]),length(hybrid_record_ids[i])),eachindex(rows))],
        "hybrid_post_threshold_generations"=>maximum(length,hybrid_generations),"hot_low_q_improved_candidates"=>overheated,
        "hot_sol_attempts"=>sol_attempts,"cooled_slots"=>cooled,"cooled_attempts"=>cooled_attempts))
    oracle_write(joinpath(output,"stage106_search_report.toml"),report)
    report
end

function stage106_plans(checkpoint,base,output)
    with_registry_context(RegistryContext()) do
        library=load_model_library!(base)
        verified=@timed stage7_checkpoint(checkpoint)
        pool=verified.value
        pool.fingerprint==library.fingerprint || error("checkpoint and baseline library differ")
        task=discovery_concept_task(pool.mission)
        old=FC.model_library_delta(base,Dict())
        delta=[TOML.parsefile(STAGE106_QUENCH)]
        all_cards=[old;delta]
        function scan(cards,existing,snapshots)
            plan=Dict{String,Vector{String}}()
            measured=@timed stage7_plan!(plan,pool,checkpoint,task,cards,existing,()->Inf;use_snapshots=snapshots)
            (;plan,stats=measured.value,seconds=measured.time)
        end
        timed=scan(delta,old,true)
        fast=scan(all_cards,[],true)
        reference=scan(all_cards,[],false)
        quench=only(delta)["id"]
        projected=Dict(id=>filter(==(quench),cards) for (id,cards) in reference.plan if isempty(cards) || quench in cards)
        equivalent=fast.plan==reference.plan && projected==timed.plan
        result=Dict("status"=>equivalent && length(pool.ids)>=180 && timed.seconds<2.0 ? "passed" : "failed",
            "candidates"=>length(pool.ids),"cards_compared"=>length(all_cards),"candidate_card_pairs"=>length(pool.ids)*length(all_cards),
            "checkpoint_verification_seconds"=>verified.time,"snapshot_plan_seconds"=>timed.seconds,
            "snapshot_hits"=>timed.stats.hits,"fallback_count"=>timed.stats.fallback,
            "cached_failure_contexts"=>timed.stats.cached_failures,"full_fallback_assemblies"=>timed.stats.fallback-timed.stats.cached_failures,
            "all_cards_snapshot_seconds"=>fast.seconds,"all_cards_fallback_seconds"=>reference.seconds,
            "affected"=>length(timed.plan),"reused"=>length(pool.ids)-length(timed.plan),"field_for_field_equal"=>equivalent)
        oracle_write(output,result)
        result
    end
end

function stage106_sol_control(checkpoint,library,output)
    pool=stage7_checkpoint(checkpoint;stamp_files=true)
    180<=length(pool.ids)<=200 || error("SOL control requires a complete 180–200 candidate rehearsal")
    ids=pool.ids[1:180]
    rows=copy(pool.records[1:180])
    configs=Dict(id=>TOML.parsefile(pool.paths[id*"/proposal.toml"])["concept"] for id in ids)
    eligible=filter(rows) do r
        supports=get(r,"support",[])
        !stage105_cold(r) && r["bucket"]!="hard_reject" && !isempty(supports) &&
            length(supports)==length(r["support_plan"]) && all(s->s["status"]=="computed",supports) &&
            get(get(get(r,"constraints",Dict()),"divertor_detachment_temperature",Dict()),"status","")=="not_met"
    end
    isempty(eligible) && error("no complete, burning, undetached source for the SOL control")
    parent=argmax(r->stage10c_metric(r,"Q_sci_lower"),eligible)
    parents=[parent["id"]]
    cfg=configs[only(parents)]
    family=stage105_family(cfg)
    op="continuous_coupled_sol_detachment"
    prior=count(r->get(r,"parents",[])==parents && get(r,"operation","")==op,rows)
    source=Dict(id*"/"*name=>pool.stamps[id*"/"*name].sha256 for id in ids for name in ("proposal.toml","assessment.toml"))
    design=Dict("pool_candidates"=>length(pool.ids),"source_prefix"=>length(ids),"source_receipts_sha256"=>discovery_contract_digest(source),
        "mission_sha256"=>stage7_digest(joinpath(checkpoint,"mission.toml")),"library_fingerprint"=>pool.fingerprint,
        "anchor"=>only(parents),"family"=>family,"first_variant"=>prior,"variant_limit"=>12,
        "selection"=>"highest measured burning Q among fully computed undetached parents in the first 180 candidates")
    plan=joinpath(mkpath(output),"control_plan.toml")
    if isfile(plan)
        TOML.parsefile(plan)==design || error("SOL control source or design changed")
    else
        isempty(readdir(output)) || error("SOL control directory has no source plan")
        write_stage6_toml(plan,design)
    end
    task=discovery_concept_task(pool.mission)
    with_registry_context(RegistryContext()) do
        mount=load_model_library!(library)
        length(mount.cards)==9 && mount.fingerprint==pool.fingerprint || error("SOL control library differs from checkpoint")
        with_shell_geometry_cache() do
            seen=Set(stage65_input_digest(input) for input in values(configs))
            trials=Dict{String,Any}[]
            baseline=stage106_sol_progress(rows,configs,family)
            cooled=restored=false
            witnesses=String[]
            physically_attempted(r)=any(s->get(s,"status","") in ("computed","solve_failed"),get(r,"support",[])) &&
                !("candidate_timeout" in get(r,"hard_reasons",[]))
            for variant in prior:prior+design["variant_limit"]-1
                moves=Dict{String,Any}()
                child=stage65_try_edit(op,parents,Dict{String,Any}[]) do
                    stage106_detachment_edit(cfg,parent,variant,moves)
                end
                child===nothing && continue
                digest=stage65_input_digest(child)
                digest in seen && continue
                push!(seen,digest)
                FC.concept_engineering_contract(child)==FC.concept_engineering_contract(cfg) || error("SOL control changed its engineering task")
                id=@sprintf("sol-control-%02d",variant-prior+1)
                child["case"]["id"]=id
                proposal=merge(Dict{String,Any}("id"=>id,"index"=>length(rows)+1,"action"=>"climb","operation"=>op,
                    "generation"=>parent["generation"]+1,"parents"=>parents,"parent_indices"=>[parent["index"]],
                    "parent_pool"=>"controlled_fixed_parent","search_budget"=>"diagnostic"),moves)
                request=Dict("concept"=>child,"proposal"=>proposal)
                dir=mkpath(joinpath(output,id))
                reqpath,receipt=joinpath(dir,"proposal.toml"),joinpath(dir,"assessment.toml")
                if isfile(reqpath)
                    TOML.parsefile(reqpath)==request || error("SOL control proposal changed for $id")
                else
                    write_stage6_toml(reqpath,request)
                end
                before=stage106_sol_progress(rows,configs,family)
                if !isfile(receipt)
                    calculation=stage65_calculation(child,task;time_limit_s=600,request_signatures=true)
                    measured=stage65_record(calculation,proposal,rows)
                    stage65_publish_assessment(receipt,measured,request,pool.mission)
                end
                row=verify_discovery_assessment(TOML.parsefile(receipt),request,pool.mission)
                push!(rows,row)
                configs[id]=child
                streak=String[]
                after=stage106_sol_progress(rows,configs,family;streak_ids=streak)
                if before.interval==3 && after.interval==8 && after.misses>=6
                    last_six=last(streak,6)
                    actual=filter(r->r["id"] in last_six,rows)
                    if length(actual)==6 && all(physically_attempted,actual)
                        cooled=true
                        witnesses=last_six
                    end
                end
                restored |= before.interval==8 && after.interval==3 && after.misses==0
                supports=get(row,"support",[])
                push!(trials,Dict("id"=>id,"variant"=>variant,"input_sha256"=>digest,"receipt_sha256"=>stage7_digest(receipt),
                    "bucket"=>row["bucket"],"hard_reasons"=>get(row,"hard_reasons",String[]),
                    "computed_supports"=>count(s->s["status"]=="computed",supports),"planned_supports"=>length(get(row,"support_plan",[])),
                    "misses_before"=>before.misses,"misses_after"=>after.misses,"interval_before"=>before.interval,
                    "interval_after"=>after.interval,"family_best_temperature_K"=>isfinite(after.best_t) ? after.best_t : "unavailable",
                    "family_best_detachment_margin"=>isfinite(after.best_margin) ? after.best_margin : "unavailable"))
                println("SOL control ",id," ",row["bucket"]," | misses ",after.misses," | interval ",after.interval)
                flush(stdout)
                cooled && restored && break
            end
            result=merge(design,Dict("status"=>cooled ? "passed" : "not_observed","trials"=>trials,
                "baseline_misses"=>baseline.misses,"baseline_interval"=>baseline.interval,"cooldown_observed"=>cooled,
                "stalled_attempt_ids"=>witnesses,"recovery_observed"=>restored,
                "scope"=>"directed physical controls excluded from natural search statistics"))
            oracle_write(joinpath(output,"control_report.toml"),result)
            result
        end
    end
end

function stage106_worker(root,id,library,checkpoint)
    dir=mkpath(joinpath(root,"workers",@sprintf("worker-%02d",id)))
    receipt=joinpath(dir,"state.toml")
    if isfile(receipt)
        return WorkerState(id,dir,receipt,TOML.parsefile(receipt),ModelContractRequestCache())
    end
    pool=pool_dir(dir,1)
    mkpath(dirname(pool))
    cp(checkpoint,pool)
    w=WorkerState(id,dir,receipt,Dict{String,Any}("worker"=>id,"pool"=>1,"admission"=>0,
        "library"=>library,"directory"=>pool,"failed_sync"=>""),ModelContractRequestCache())
    update!(w)
    w
end

function stage106_online(checkpoint,base,offline,output)
    checked=TOML.parsefile(joinpath(offline,"publication.toml"))
    get(checked,"qualification_status",checked["status"])=="passed" && checked["active_new_card"] && checked["publication_accepted"] &&
        checked["card_count_before"]==9 && checked["card_count_after"]==10 || error("quench qualification failed")
    root=mkpath(output)
    withenv("WORK_ROOT"=>root) do
        libs=mkpath(joinpath(root,"libs"))
        lib0=joinpath(libs,"lib-00")
        isdir(lib0) || cp(base,lib0)
        stage7_digest(joinpath(lib0,"library.toml"))==stage7_digest(joinpath(base,"library.toml")) ||
            error("campaign initial library differs from the qualified baseline")
        pointer=joinpath(libs,"current_lib.txt")
        isfile(pointer) || atomic_line(pointer,lib0)
        leader=stage106_worker(root,1,lib0,checkpoint)
        follower=stage106_worker(root,2,lib0,checkpoint)
        publication=joinpath(root,"admissions","admit-001","publication.toml")
        inbox=mkpath(joinpath(root,"staged_inbox"))
        if !isfile(publication) && !isfile(joinpath(leader.directory,"pending_admission.txt")) && !isfile(joinpath(inbox,"ready.flag"))
            drafts=mkpath(joinpath(inbox,"drafts"))
            cp(STAGE106_QUENCH,joinpath(drafts,basename(STAGE106_QUENCH));force=true)
            atomic_toml(joinpath(inbox,"meta.toml"),Dict("ticket"=>"stage106-quench"))
            atomic_line(joinpath(inbox,"ready.flag"),"ready")
        end
        while !isfile(publication) || isfile(joinpath(leader.directory,"pending_admission.txt"))
            acted=inspect_and_admit(leader,3000.0)
            acted || isfile(publication) || error("leader did not claim the staged card")
        end
        published=TOML.parsefile(publication)
        get(published,"publication_accepted",false) || error("leader rejected publication: $(published["status"])")
        lib1=library_pointer()
        while follower.data["library"]!=lib1
            follower.data["failed_sync"]==lib1 && error("follower rejected library synchronization")
            sync_worker_library!(follower,lib1,3600.0)
        end
        workers=Dict{String,Any}()
        new_card=TOML.parsefile(STAGE106_QUENCH)["id"]
        for w in (leader,follower)
            state=TOML.parsefile(w.receipt)
            dir=state["directory"]
            plan=TOML.parsefile(joinpath(dir,"reevaluation_plan.toml"))
            timing=TOML.parsefile(joinpath(dir,"reevaluation_plan_timing.toml"))
            replay=TOML.parsefile(joinpath(dir,"reevaluation.toml"))
            summary=TOML.parsefile(joinpath(dir,"summary.toml"))
            active=any(c->c["computed_support_count"]>0 && new_card in c["active_cards"],replay["candidates"])
            passed=state["library"]==lib1 && replay["status"]=="complete" && replay["publication_accepted"] &&
                active && replay["max_computed_conservation_defect"]<1e-6 && timing["plan_seconds"]<2 &&
                summary["model_library_fingerprint"]==model_library_fingerprint(FC.library_index(lib1))
            workers[basename(w.directory)]=Dict("passed"=>passed,"active_new_card"=>active,
                "snapshot_hits"=>plan["snapshot_hits"],"fallback_count"=>plan["fallback_count"],
                "cached_failure_contexts"=>get(plan,"cached_failure_contexts",0),
                "plan_seconds"=>timing["plan_seconds"],"invocation_to_ready_seconds"=>timing["invocation_to_ready_seconds"],
                "reevaluated"=>replay["reevaluated_count"],
                "reused"=>replay["reused_count"],"publication_accepted"=>replay["publication_accepted"],
                "previous_support_starts_used"=>sum(r->get(r,"previous_support_starts_used",0),replay["candidates"];init=0),
                "new_incomplete_support_count"=>get(replay,"new_incomplete_support_count",0),
                "maximum_conservation_residual"=>replay["max_computed_conservation_defect"])
        end
        passed=all(w->w["passed"],values(workers)) && basename(lib1)=="lib-01" && length(FC.library_index(lib0))==9 &&
            length(FC.library_index(lib1))==10 && FC.library_index(lib1)==FC.library_index(joinpath(offline,"library"))
        result=Dict("status"=>passed ? "passed" : "failed","workers"=>workers,
            "library_before"=>basename(lib0),"library_after"=>basename(lib1),"card"=>new_card,
            "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads())
        oracle_write(joinpath(root,"online_report.toml"),result)
        result
    end
end

function stage106_main(args)
    usage="usage: validate_stage106.jl search|report|plans|cache|publish-quench|online|oracle|sol-control OUTPUT_ROOT [180..200]"
    length(args) in (2,3) || throw(ArgumentError(usage))
    mode,root=args[1],mkpath(abspath(args[2]))
    BLAS.set_num_threads(1)
    library=joinpath(root,"library")
    checkpoint=joinpath(root,"discovery")
    offline=joinpath(root,"quench")
    report=if mode=="search" || mode=="report"
        if mode=="search"
            n=length(args)==3 ? parse(Int,args[3]) : 200
            180<=n<=200 || throw(ArgumentError("Stage 10.6 requires 180 to 200 candidates"))
            prepare_stage10_library(library)["status"]=="passed" || error("invalid nine-card release")
            stage105_search(root,library;candidate_count=n,reporter=stage106_search_report)
        else
            stage106_search_report(checkpoint,root)
        end
    elseif mode=="plans"
        with_shell_geometry_cache() do
            stage106_plans(checkpoint,library,joinpath(root,"plan_comparison.toml"))
        end
    elseif mode=="cache"
        path=joinpath(root,"cache_benchmark.toml")
        r=with_shell_geometry_cache() do
            stage105_cache_benchmark(checkpoint,library,path)
        end
        r["status"]=r["field_for_field_equal"] && r["reassembled"]==0 && r["warm_seconds"]<1 ? "passed" : "failed"
        oracle_write(path,r)
        r
    elseif mode=="publish-quench"
        trial=@timed withenv("OPENBLAS_NUM_THREADS"=>"1") do
            stage105_publish_quench(checkpoint,library,offline)
        end
        r=trial.value
        r["elapsed_seconds"]=trial.time
        r["within_twenty_minutes"]=trial.time<1200
        r["julia_threads"]=Threads.nthreads()
        r["blas_threads"]=BLAS.get_num_threads()
        r["qualification_status"]=r["status"]
        r["status"]=r["qualification_status"]=="passed" && r["within_twenty_minutes"] && Threads.nthreads()==4 ? "passed" : "failed"
        oracle_write(joinpath(offline,"publication.toml"),r)
        r
    elseif mode=="online"
        campaign_threads!()
        with_shell_geometry_cache() do
            stage106_online(checkpoint,library,offline,joinpath(root,"campaign"))
        end
    elseif mode=="oracle"
        prepare_campaign_oracle(checkpoint,library,SOLFluidNeutralOracle.TARGET,joinpath(root,"oracle"))
    elseif mode=="sol-control"
        stage106_sol_control(checkpoint,library,joinpath(root,"sol-control"))
    else
        throw(ArgumentError(usage))
    end
    println("Stage 10.6 ",mode," ",report["status"])
    report["status"] in ("passed","validated") && get(report,"within_twenty_minutes",true) ? 0 : 1
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && exit(stage106_main(ARGS))
