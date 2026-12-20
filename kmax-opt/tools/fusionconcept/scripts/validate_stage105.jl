isdefined(@__MODULE__,:smoke_check) || include("hpc/smoke_check.jl")

const STAGE105_PREFLIGHT=joinpath(STAGE105_REPO,"runs","stage105-preflight")

function stage105_quota_audit(history)
    all(i->stage105_family_capacity(history[1:i-1],history[i]),eachindex(history))
end

function stage105_axis_extrema(rows,selection)
    summary=Dict{String,Any}()
    for axis in STAGE105_COLD_OBJECTIVES
        values=(stage105_metric(rows[i],axis) for i in selection
            if finite_concept_value(stage105_metric(rows[i],axis)))
        value=maximum(values;init=-Inf)
        summary[axis]=isfinite(value) ? value : "unavailable"
    end
    summary
end

function stage105_search_report(checkpoint,output;prior=stage7_checkpoint(checkpoint),
        configs=[TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))["concept"] for id in prior.ids])
    rows=prior.records
    families=stage105_family.(configs)
    slots=[r["progress_family"] for r in rows if get(r,"search_budget","")=="progress"]
    counts=campaign_family_counts(rows)
    family_report=Dict{String,Any}()
    for family in sort!(unique(families))
        indices=findall(==(family),families)
        complete=filter(indices) do i
            row=rows[i]
            supports=get(row,"support",[])
            row["bucket"]!="hard_reject" && !isempty(supports) && length(supports)==length(row["support_plan"]) &&
                all(s->s["status"]=="computed",supports)
        end
        summaries=Dict{String,Any}()
        for (label,selection) in ("seed"=>filter(i->iszero(rows[i]["generation"]),complete),"finish"=>complete)
            summaries[label]=stage105_axis_extrema(rows,selection)
        end
        improving=Dict{String,Any}[]
        for i in complete, j in rows[i]["parent_indices"]
            parent,row=rows[j],rows[i]
            families[j]==family && get(parent,"task",nothing)==row["task"] || continue
            for axis in ("peak_ion_temperature_keV","Q_sci_lower","Q_eng_lower")
                x,y=stage105_metric(parent,axis),stage105_metric(row,axis)
                all(finite_concept_value,(x,y)) || continue
                floor=axis=="peak_ion_temperature_keV" ? 0.02 : 1e-3abs(x)
                if y-x>max(floor,1e-9)
                    push!(improving,Dict("candidate"=>row["id"],"parent"=>parent["id"],
                        "generation"=>row["generation"],"axis"=>axis,"before"=>x,"after"=>y))
                end
            end
        end
        allocated=get(counts,family,0)
        family_report[family]=merge(summaries,Dict("candidate_count"=>length(indices),
            "complete_count"=>length(complete),"progress_slots"=>allocated,
            "progress_fraction"=>isempty(slots) ? 0.0 : allocated/length(slots),
            "improvements"=>improving,"improving_generations"=>sort!(unique([r["generation"] for r in improving]))))
    end
    exports=stage75_export_frontiers(checkpoint,mkpath(joinpath(output,"frontiers")))
    complete_exports=count(r->r["complete_inputs"]===true,exports)
    supports=[s for r in rows for s in get(r,"support",[]) if s["status"]=="computed"]
    conservation=[s["relative_conservation_defect"] for s in supports]
    near=count(r->get(r,"parent_pool","")=="near_feasible",rows)
    climbing=count(pair->first(pair)!="inductive" && length(last(pair)["improving_generations"])>=2,family_report)
    vacuum=get(family_report,"current_free",Dict())
    q0=get(get(vacuum,"seed",Dict()),"Q_sci_lower",nothing)
    q1=get(get(vacuum,"finish",Dict()),"Q_sci_lower",nothing)
    peak_sol=prior.summary["best_burning_min_sol_target_temperature_K"]
    recovery=Dict{String,Any}[]
    for (cfg,row) in zip(configs,rows)
        obs=candidate_observations(cfg,row)
        obs.pulsed && RECOVERY_CARD in obs.modules || continue
        span(s)=get(s["transport"],"relative_radius_span",0.0)
        work(s)=last(get(s["transport"],"radial_pressure_work_range_W",[0.0,0.0]))
        push!(recovery,Dict("id"=>row["id"],"generation"=>row["generation"],"closed_cycle"=>obs.closed,
            "computed_supports"=>length(obs.computed),"timed_out"=>obs.timed_out,
            "force_amplitude_N"=>abs(cfg["radial_dynamics"]["pulse_force_N"]),
            "maximum_radius_span_relative"=>maximum(span,obs.computed;init=0.0),
            "peak_compressive_power_W"=>maximum(work,obs.computed;init=0.0)))
    end
    gates=Dict("candidate_budget"=>160<=length(rows)<=200,
        "strict_family_quotas"=>!isempty(slots) && stage105_quota_audit(slots),
        "observed_family_shares"=>!isempty(slots) && maximum(values(counts))/length(slots)<=0.38,
        "non_inductive_multigen_families"=>climbing>=3,
        "current_free_gain_progress"=>all(finite_concept_value,(q0,q1)) && q0>1e-5 && q1>q0,
        "near_feasible_search"=>near>=10,
        "burning_sol_below_stage10_plateau"=>finite_concept_value(peak_sol) && peak_sol<926434.3191456852,
        "closed_recovery_with_compression"=>any(r->iszero(r["generation"]) && r["closed_cycle"] &&
            r["force_amplitude_N"]>2e4 && r["peak_compressive_power_W"]>0,recovery),
        "frontier_inputs"=>!isempty(exports) && complete_exports==length(exports),
        "conservation"=>!isempty(conservation) && all(r->finite_concept_value(r) && 0<=r<1e-6,conservation),
        "no_full_physics_claim"=>all(r->get(r,"full_physics_verified_net_gain",false)===false,rows))
    report=Dict("status"=>all(values(gates)) ? "passed" : "failed","checks"=>gates,
        "candidates"=>length(rows),"progress_slots"=>length(slots),"families"=>family_report,
        "climbing_non_inductive_families"=>climbing,"near_feasible"=>near,
        "frontier_A"=>length(prior.summary["frontier_A"]),"frontier_B"=>length(prior.summary["frontier_B"]),
        "complete_exports"=>complete_exports,"exports"=>length(exports),"best_burning_sol_min_K"=>peak_sol,
        "recovery_pulses"=>recovery,
        "maximum_conservation_residual"=>isempty(conservation) ? "unavailable" : maximum(conservation),
        "library_fingerprint"=>prior.fingerprint,"full_physics_verified_net_gain"=>false)
    oracle_write(joinpath(output,"search_report.toml"),report)
    report
end

function stage105_search(output,library;candidate_count=180,workers=min(4,Threads.nthreads()),reporter=stage105_search_report)
    160<=candidate_count<=200 || throw(ArgumentError("Stage 10.5 preflight requires 160 to 200 candidates"))
    mkpath(output)
    checkpoint=joinpath(output,"discovery")
    with_registry_context(RegistryContext()) do
        load_model_library!(library)
        length(loaded_model_cards())==9 || throw(ArgumentError("preflight needs the nine-card initial release"))
        with_shell_geometry_cache() do
            run_stage6_discovery(checkpoint;resume=isfile(joinpath(checkpoint,"mission.toml")),task=campaign_task(),
                model_library=library,budget=candidate_count,generations=10,seeds=stage105_seed_profile("heterogeneous"),
                search_schedule="stage105",seed_workers=workers,candidate_workers=workers,proposal_width=workers,
                candidate_timeout=600.0)
        end
    end
    reporter(checkpoint,output)
end

function stage105_cache_benchmark(checkpoint,library,output)
    with_registry_context(RegistryContext()) do
        load_model_library!(library)
        cache=ModelContractRequestCache()
        baseline=@timed model_request_record.(model_contract_requests(checkpoint;cache))
        warm=@timed model_request_record.(model_contract_requests(checkpoint;cache))
        full=@timed model_request_record.(model_contract_requests(checkpoint))
        consistent=isequal(warm.value,baseline.value) && isequal(warm.value,full.value)
        candidates=length(TOML.parsefile(joinpath(checkpoint,"summary.toml"))["candidate_lineage"])
        report=Dict("status"=>consistent && cache.assembled==0 && warm.time<5 ? "passed" : "failed",
            "candidate_count"=>candidates,"request_count"=>length(warm.value),"cold_seconds"=>baseline.time,
            "warm_seconds"=>warm.time,"full_seconds"=>full.time,"cache_hits"=>cache.hits,
            "reassembled"=>cache.assembled,"field_for_field_equal"=>consistent,
            "cache_entries"=>length(cache.entries),"cached_entries_bytes"=>Base.summarysize(cache.entries),
            "raw_receipts_retained"=>any(v->hasproperty(v,:proposal) || hasproperty(v,:assessment),values(cache.entries)))
        oracle_write(output,report)
        report
    end
end

function stage105_publish_quench(checkpoint,base,output)
    mkdir(output)
    staged=mkdir(joinpath(output,"inbox"))
    card=joinpath(STAGE105_REPO,"models","staged","stage92","adiabatic_stabilizer_linear_quench.toml")
    cp(card,joinpath(staged,basename(card)))
    with_registry_context(RegistryContext()) do
        previous=load_model_library!(base)
        length(previous.cards)==9 || throw(ArgumentError("publication requires the nine-card starting point"))
        requests=model_contract_requests(checkpoint;cache=FC.ModelContractRequestCache())
        raw=TOML.parsefile(card)
        request=only(r for r in requests if r.kind=="process_closure" && r.target==raw["category"])
        validation=validate_model_card(card;request)
        library=joinpath(output,"library")
        cp(base,library)
        admission=replenish_model_library!([request],staged,library)
        report=Dict("validation"=>validation,"admission"=>admission,"status"=>"rejected")
        path=joinpath(output,"publication.toml")
        oracle_write(path,report)
        validation["status"]=="validated" && admission["accepted_count"]==1 || return report
        stage5=joinpath(output,"stage5")
        process=oracle_run_stage5(library,stage5;threads=max(2,Threads.nthreads()))
        report["stage5"]=oracle_stage5_receipt(success(process),joinpath(stage5,"summary.toml"))
        oracle_write(path,report)
        report["stage5"]["status"]=="passed" || return report
        result=with_shell_geometry_cache() do
            stage7_reevaluate(checkpoint,library,joinpath(output,"reevaluated");
                reevaluation_workers=min(4,Threads.nthreads()),candidate_timeout=600)
        end
        report["reevaluation"]=result
        report["active_new_card"]=any(r->raw["id"] in r["active_cards"] && r["computed_support_count"]>0,
            get(result,"candidates",[]))
        report["card_count_before"]=9
        report["card_count_after"]=length(FC.library_index(library))
        report["publication_accepted"]=get(result,"publication_accepted",false) && report["active_new_card"] &&
            report["card_count_after"]==10 && get(result,"max_computed_conservation_defect",Inf) isa Real &&
            result["max_computed_conservation_defect"]<1e-6
        report["status"]=report["publication_accepted"] ? "passed" : "rejected"
        if report["publication_accepted"]
            report["published_library_fingerprint"]=model_library_fingerprint(FC.library_index(library))
            atomic_line(joinpath(output,"published_library.txt"),"library")
        end
        oracle_write(path,report)
        report
    end
end

function stage105_main(args)
    mode=isempty(args) ? "search" : args[1]
    if mode=="search"
        output=length(args)>=2 ? abspath(args[2]) : STAGE105_PREFLIGHT
        library=length(args)>=3 ? abspath(args[3]) : joinpath(output,"library")
        prepare_stage10_library(library)["status"]=="passed" || return 1
        candidates=length(args)>=4 ? parse(Int,args[4]) : 180
        report=stage105_search(output,library;candidate_count=candidates)
    elseif mode=="cache" && length(args)==4
        report=stage105_cache_benchmark(abspath.(args[2:4])...)
    elseif mode=="publish-quench" && length(args)==4
        report=stage105_publish_quench(abspath.(args[2:4])...)
    else
        error("usage: validate_stage105.jl [search [OUTPUT [LIBRARY [N]]] | cache CHECKPOINT LIBRARY RECEIPT | publish-quench CHECKPOINT LIBRARY OUTPUT]")
    end
    println("Stage 10.5 ",mode," · ",report["status"])
    report["status"]=="passed" ? 0 : 1
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && exit(stage105_main(ARGS))
