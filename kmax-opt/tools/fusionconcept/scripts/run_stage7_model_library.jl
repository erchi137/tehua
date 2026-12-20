using FusionConceptStage01
using FusionConceptStage01: current_registry_context, discovery_checkpoint_path, discovery_checkpoint_relpath
using FusionConceptStage01: discovery_mission_digest, discovery_checkpoint_source
using FusionConceptStage01: card_replaceable
using SHA: sha256
isdefined(@__MODULE__,:stage75_export_frontiers) || include("export_stage75_hifi.jl")
using TOML

isdefined(@__MODULE__,:stage6_summary) || include("run_stage6_discovery.jl")

stage7_digest(path)=bytes2hex(sha256(read(path)))
stage7_stamp(path)=(sha256=stage7_digest(path),mtime=mtime(path))
stage7_lines(path)=countlines(path)

function stage7_checkpoint_header(directory)
    mission=TOML.parsefile(joinpath(directory,"mission.toml"))
    summary=TOML.parsefile(joinpath(directory,"summary.toml"))
    models=get(mission,"model_library_cards",Dict())
    fingerprint=model_library_fingerprint(models)
    get(mission,"model_library_fingerprint",fingerprint)==fingerprint &&
        get(summary,"model_library_fingerprint",fingerprint)==fingerprint ||
        throw(ArgumentError("checkpoint model-library fingerprint disagrees with its index"))
    entries=summary["candidate_lineage"]
    ids=String[r["id"] for r in entries]
    allunique(ids) && length(ids)<=mission["budget"] || throw(ArgumentError("invalid checkpoint lineage"))
    (;mission,summary,models,fingerprint,ids)
end

function stage7_checkpoint(directory;stamp_files=false)
    header=stage7_checkpoint_header(directory)
    (;mission,ids)=header
    mission_digest=discovery_mission_digest(mission)
    paths=Dict{String,String}()
    stamps=Dict{String,@NamedTuple{sha256::String,mtime::Float64}}()
    manifests=Dict(joinpath(abspath(directory),"mission.toml")=>mission)
    read_mission(path)=get!(() -> TOML.parsefile(path),manifests,path)
    function receipt_file(id,name)
        stamp_files || return TOML.parsefile(discovery_checkpoint_file(directory,id,name))
        key=id*"/"*name
        source=discovery_checkpoint_source(directory,id,name,read_mission)
        info=stat(source.path)
        bytes=read(source.path)
        digest=bytes2hex(sha256(bytes))
        all(==(digest),source.required) && length(bytes)==info.size && mtime(source.path)==info.mtime ||
            throw(ArgumentError("source checkpoint changed during verification: $key"))
        stamps[key]=(;sha256=digest,mtime=info.mtime)
        paths[key]=source.path
        TOML.parse(String(bytes))
    end
    records=map(ids) do id
        proposal=receipt_file(id,"proposal.toml")
        receipt=receipt_file(id,"assessment.toml")
        stage65_verified_assessment(receipt,proposal,mission,mission_digest)
    end
    all(i->records[i]["id"]==ids[i] && records[i]["index"]==i,eachindex(ids)) ||
        throw(ArgumentError("checkpoint candidate index disagrees with its assessments"))
    (;header...,records,paths,stamps)
end

# Only attribute a change to one module when the archived declarations
# actually differ by its removal alone. A lineage label is not evidence.
stage7_ablation_inputs(args...;kwargs...)=stage65_ablation_inputs(args...;kwargs...)

"""Read verified pools in supplied historical order. Keep repeats and failed assessments."""
function stage7_pool_lineage(directories;context=current_registry_context())
    history=Dict{String,Any}()
    rows=Dict{String,Any}[]
    for directory in directories
        pool=stage7_checkpoint(directory;stamp_files=true)
        by_id=Dict(r["id"]=>r for r in pool.records)
        configs=Dict{String,Any}()
        function verified_proposal(id)
            key=id*"/proposal.toml"
            bytes=read(pool.paths[key])
            bytes2hex(sha256(bytes))==pool.stamps[key].sha256 || throw(ArgumentError("pool input changed: $key"))
            TOML.parse(String(bytes))
        end
        configuration(id)=get!(configs,id) do
            verified_proposal(id)["concept"]
        end
        historical_mission=discovery_mission_digest(pool.mission)
        for row in pool.records
            id=row["id"]
            ref=Dict("pool"=>string(directory),"id"=>id,"assessment_sha256"=>pool.stamps[id*"/assessment.toml"].sha256)
            item=merge(ref,Dict{String,Any}("parents"=>get(row,"parents",String[]),"bucket"=>row["bucket"],
                "generation"=>row["generation"],"verified_gain"=>get(row,"full_physics_verified_net_gain",false),
                "evidence"=>get(row,"effective_evidence",Dict()),"edit_level"=>get(row,"edit_level","unknown"),
                "rejected_proposals"=>length(get(row,"proposal_rejections",[]))))
            controls=Dict{String,Any}[]
            function bind_control(full,control,mechanism,reused;expected=nothing)
                haskey(by_id,full) && haskey(by_id,control) || return
                a=by_id[full];b=by_id[control]
                # Recompute after overlays; a stale earlier comparison has no authority.
                confirmed=stage7_ablation_inputs(configuration(full),configuration(control),a,b,mechanism;expected)
                comparison=confirmed ? stage65_ablation_comparison(a,b;mechanism,
                    inputs=(configuration(full),configuration(control)),expected) : "not_comparable"
                push!(controls,Dict("full"=>full,"control"=>control,"module"=>mechanism,"exact_detachment"=>confirmed,
                    "reused"=>reused,"full_vs_control"=>comparison))
            end
            if haskey(row,"ablation_module") && length(row["parents"])==1
                bind_control(only(row["parents"]),id,row["ablation_module"],false)
            end
            for r in get(row,"proposal_rejections",[])
                haskey(r,"control_input") && haskey(r,"ablation_module") || continue
                bind_control(only(r["parents"]),r["duplicate_of"],r["ablation_module"],true;expected=r["control_input"])
            end
            isempty(controls) || (item["controls"]=controls)
            current=get(row,"structure_schema","")=="physical_graph_v3" && haskey(row,"features")
            graph=if current
                row
            else
                old=stage6_history_observation(verified_proposal(id),row,pool.mission,string(directory);
                    mission_digest=historical_mission,include_features=true,context,archived=true)
                item["reassembly"]=old["status"]
                item["graph_basis"]=get(old,"basis","unresolved")
                item["edit_level"]="unknown"
                old
            end
            if haskey(graph,"features")
                key=graph["fingerprint"]
                if haskey(history,key)
                    prior=history[key]
                    prior.features==graph["features"] || throw(ArgumentError("structure fingerprint collision"))
                    item["first_seen"]=prior.ref
                    item["comparison"]=current && prior.current && haskey(row,"task") && haskey(prior.row,"task") ?
                        compare_plasma_concepts(row,prior.row) : "not_comparable"
                else
                    history[key]=(;row,ref,current,features=graph["features"])
                end
                item["fingerprint"]=key
            else
                item["history_gap"]=graph["reason"]
            end
            push!(rows,item)
        end
    end
    rows
end

"""Count actual graph changes once across the supplied verified checkpoints.

All seed graphs (including seeds of later pools) are exclusions. First
occurrence uses the caller's explicit history order, never wall-clock speed.
No result is reclassified by a new alias, model hash or numerical value.
"""
function stage7_structure_summary(rows)
    seeds=Set(r["fingerprint"] for r in rows if haskey(r,"fingerprint") && r["generation"]==0)
    observed=Set{String}()
    edits=Set{String}()
    mechanisms=Set{String}()
    paired=Set{String}()
    supported=Set{String}()
    comparisons=Dict{String,Any}[]
    indexed=Dict((r["pool"],r["id"])=>r for r in rows)
    length(indexed)==length(rows) || throw(ArgumentError("duplicated pool lineage"))
    for r in rows
        haskey(r,"fingerprint") || continue
        k=r["fingerprint"]
        push!(observed,k)
        k in seeds && continue
        if r["generation"]>0 && r["edit_level"] in ("N1","N2","N3")
            push!(edits,k)
            r["edit_level"] in ("N2","N3") && push!(mechanisms,k)
        end
    end
    for r in rows
        for pair in get(r,"controls",[])
            full=get(indexed,(r["pool"],pair["full"]),nothing)
            control=get(indexed,(r["pool"],pair["control"]),nothing)
            (full===nothing || control===nothing) && continue
            k=get(full,"fingerprint",nothing)
            k in mechanisms && haskey(control,"fingerprint") && k!=control["fingerprint"] || continue
            full["edit_level"] in ("N2","N3") || continue
            push!(comparisons,merge(pair,Dict("pool"=>r["pool"],"fingerprint"=>k)))
            get(pair,"exact_detachment",false) && pair["full_vs_control"]=="dominates" || continue
            push!(paired,k)
            full["verified_gain"] && full["bucket"]=="A" && push!(supported,k)
        end
    end
    levels=Dict(k=>count(r->get(r,"generation",0)>0 && get(r,"edit_level","unknown")==k,rows)
        for k in ("N0","N1","N2","N3","unknown"))
    Dict("scope"=>"exact physical graphs in the supplied pool order; no external prior-art assessment",
        "edit_counts"=>levels,"graph_repeats"=>count(r->haskey(r,"first_seen"),rows),
        "unique_graphs_per_1000"=>isempty(rows) ? "unavailable" : 1000length(observed)/length(rows),
        "nonseed_edits_per_1000"=>isempty(rows) ? "unavailable" : 1000length(edits)/length(rows),
        "records"=>length(rows),"graph_gaps"=>count(r->!haskey(r,"fingerprint"),rows),
        "rejected_proposals"=>sum(r->get(r,"rejected_proposals",0),rows;init=0),
        "graphs"=>length(observed),"seed_graphs"=>length(seeds),"nonseed_edits"=>length(edits),
        "mechanism_or_topology_edits"=>length(mechanisms),"ablation_pairs"=>comparisons,
        "paired_improvements"=>sort!(collect(paired)),"verified_net_gain_with_paired_improvement"=>sort!(collect(supported)))
end

# Fix the comparison set before looking at the new results. A gain floor
# can improve even when the intervals overlap; keep these decisions apart.
function stage7_reviewed_advantages(before,after,planned,paths)
    F=FusionConceptStage01
    old=Dict(r["id"]=>r for r in before)
    new=Dict(r["id"]=>r for r in after)
    records=Dict{String,Any}[]
    seen=Set{Tuple{String,String,String}}()
    function bound(reviewed,original)
        evidence=get(reviewed,"effective_evidence",Dict())
        initial=get(original,"effective_evidence",Dict())
        review=get(reviewed,"hifi_review",Dict())
        same=all(k->haskey(initial,k) && get(evidence,k,nothing)==initial[k],("input","task","active_dependencies"))
        same && get(reviewed,"task",nothing)==original["task"] && get(reviewed,"support_plan",nothing)==original["support_plan"] &&
            get(review,"mainline_task_sha256",nothing)==evidence["task"] &&
            get(review,"mainline_l5_roundtrip_passed",false) && get(review,"assessment_mode","")=="mainline_live_solve" &&
            get(review,"l5_operating_regime","") in ("steady","closed_cycle") &&
            haskey(review,"attachment_sha256") &&
            get(evidence["attachments"],get(review,"id",""),nothing)==review["attachment_sha256"] &&
            F.finite_concept_value(get(review,"l5_Q_eng_lower",nothing))
    end
    function consider(left,right,mechanism,expected=nothing)
        left==right && return
        all(id->haskey(old,id) && haskey(new,id),(left,right)) || return
        key=(left,right,mechanism)
        key in seen && return
        a,b=old[left],old[right]
        config(id)=TOML.parsefile(paths[id*"/proposal.toml"])["concept"]
        stage65_ablation_comparison(a,b;mechanism,inputs=(config(left),config(right)),expected)=="dominates" || return
        delta=a["gains"]["Q_eng_lower"]-b["gains"]["Q_eng_lower"]
        delta>0 || return
        push!(seen,key)
        entry=Dict{String,Any}("full"=>left,"control"=>right,"module"=>mechanism,
            "task"=>a["effective_evidence"]["task"],"initial_Q_eng_lower_delta"=>delta)
        push!(records,entry)
        if !all(id->haskey(planned,id),(left,right))
            entry["decision"]="pair_not_reevaluated"
            return
        end
        aa,bb=new[left],new[right]
        if !(bound(aa,a) && bound(bb,b))
            entry["decision"]="missing_or_incomparable_reviews"
            return
        end
        ar,br=aa["hifi_review"],bb["hifi_review"]
        if ar["l5_full_oracle_manifest_sha256"]!=br["l5_full_oracle_manifest_sha256"] ||
                ar["attachment_sha256"]==br["attachment_sha256"]
            entry["decision"]="different_model_or_same_receipt"
            return
        end
        entry["review_sha256"]=[ar["attachment_sha256"],br["attachment_sha256"]]
        entry["L5_Q_eng_lower_delta"]=ar["l5_Q_eng_lower"]-br["l5_Q_eng_lower"]
        entry["after"]=compare_plasma_concepts(aa,bb)
        entry["decision"]=entry["after"]=="dominates" && entry["L5_Q_eng_lower_delta"]>0 &&
            aa["gains"]["Q_eng_lower"]>bb["gains"]["Q_eng_lower"] ? "retained_floor" : "lost_or_inconclusive"
    end
    for r in before
        if haskey(r,"ablation_module") && length(r["parents"])==1
            consider(only(r["parents"]),r["id"],r["ablation_module"])
        end
        for x in get(r,"proposal_rejections",[])
            haskey(x,"control_input") && haskey(x,"ablation_module") || continue
            consider(only(x["parents"]),x["duplicate_of"],x["ablation_module"],x["control_input"])
        end
    end
    n=length(records)
    covered=count(x->haskey(x,"L5_Q_eng_lower_delta"),records)
    retained=count(x->x["decision"]=="retained_floor",records)
    Dict("scope"=>"same-task dominance and higher Q_eng floor after two independent reviews; not separation of uncertainty intervals",
        "baseline_pairs"=>n,"comparable_after"=>covered,"uncovered"=>n-covered,"retained_floor"=>retained,
        "retained_per_baseline"=>n>0 ? retained/n : "unavailable","pairs"=>records)
end

function stage7_constraint_rows(before,after)
    prior,current=get(before,"constraints",Dict()),get(after,"constraints",Dict())
    status(row)=get(row,"status","unavailable")
    margin(row)=get(row,"margin_lower","unknown")
    rows=Dict{String,Any}()
    for id in sort!(collect(union(keys(prior),keys(current))))
        a,b=get(prior,id,Dict()),get(current,id,Dict())
        keys=("model","status","margin_lower","margin","threshold")
        all(k->isequal(get(a,k,nothing),get(b,k,nothing)),keys) && continue
        rows[id]=Dict("status_before"=>status(a),"status_after"=>status(b),
            "margin_before"=>margin(a),"margin_after"=>margin(b),
            "nominal_margin_before"=>get(a,"margin","unknown"),"nominal_margin_after"=>get(b,"margin","unknown"),
            "model_before"=>get(a,"model","unavailable"),"model_after"=>get(b,"model","unavailable"))
    end
    rows
end

function stage7_comparison(before,after,planned)
    gains(row)=Dict(k=>get(get(row,"gains",Dict()),k,"unknown") for k in ("Q_sci_lower","Q_eng_lower","E_net_adj"))
    gap(row)=get(row,"constraint_model_gaps",Dict())
    a,b=gap(before),gap(after)
    support=get(after,"support",[])
    computed=filter(s->s["status"]=="computed",support)
    defects=[get(s,"relative_conservation_defect",nothing) for s in computed]
    conserved=all(r->r isa Real && !(r isa Bool) && isfinite(r) && 0<=r<1e-6,defects)
    residual=isempty(defects) || !all(r->r isa Real && isfinite(r),defects) ? "unavailable" : maximum(defects)
    prior_available=any(s->s["status"]=="computed",get(before,"support",[]))
    available=!isempty(computed)
    complete(row)=let samples=get(row,"support",[]), plan=get(row,"support_plan",nothing)
        !isempty(samples) && (plan===nothing || length(plan)==length(samples)) && all(s->s["status"]=="computed",samples)
    end
    lost_support=complete(before) && !complete(after)
    withdrawn=sort!(setdiff(String.(get(before,"hifi_attachments",String[])),
        String.(get(after,"hifi_attachments",String[]))))
    # A change to the admissible evidence may remove a historical veto
    # from this particular task. Keep the old measurements auditable.
    unconfirmed=Dict(k=>c for (k,c) in get(before,"constraints",Dict())
        if get(c,"status","")=="not_met" && get(c,"hifi_attachment",nothing) in withdrawn)
    unchanged_reject=!prior_available && !available && before["bucket"]==after["bucket"]=="hard_reject"
    Dict{String,Any}("id"=>after["id"],"planned_cards"=>planned,"active_cards"=>get(after,"active_model_cards",String[]),
        "hifi_attachments"=>String.(get(after,"hifi_attachments",String[])),
        "withdrawn_attachments"=>withdrawn,"withdrawn_vetoes"=>unconfirmed,
        "same_task"=>haskey(before,"task") && get(after,"task",nothing)==before["task"],
        "hard_reasons_before"=>get(before,"hard_reasons",String[]),
        "hard_reasons_after"=>get(after,"hard_reasons",String[]),
        "evidence_before"=>get(before,"effective_evidence",Dict()),
        "evidence_after"=>get(after,"effective_evidence",Dict()),
        "failed_constraints_before"=>sort!([k for (k,c) in get(before,"constraints",Dict()) if get(c,"status","")=="not_met"]),
        "met_constraints_after"=>sort!([k for (k,c) in get(after,"constraints",Dict()) if get(c,"status","")=="met"]),
        "failed_constraints_after"=>sort!([k for (k,c) in get(after,"constraints",Dict()) if get(c,"status","")=="not_met"]),
        "complete_support_after"=>complete(after),
        "bucket_before"=>before["bucket"],"bucket_after"=>after["bucket"],"gains_before"=>gains(before),
        "gains_after"=>gains(after),"constraints"=>stage7_constraint_rows(before,after),
        "gaps_before"=>sort!(collect(keys(a))),"gaps_after"=>sort!(collect(keys(b))),
        "gap_details_changed"=>sort!([k for k in intersect(keys(a),keys(b)) if a[k]!=b[k]]),
        "computed_support_count"=>length(computed),
        "previous_support_starts_used"=>count(s->get(s,"used_previous_support_start",false),computed),
        "support_statuses"=>[s["status"] for s in support],
        "preexisting_hard_reject_unchanged"=>unchanged_reject,
        "new_regression_to_unavailable"=>!available && !unchanged_reject,
        "new_incomplete_support"=>lost_support,
        "conservation_accepted"=>conserved,
        "failed_supports"=>filter(s->s["status"]!="computed",support),
        "candidate_failure"=>get(after,"candidate_failure",Dict()),
        "hard_reasons"=>get(after,"hard_reasons",String[]),"relative_conservation_defect"=>residual)
end

stage7_empty_constraint_tally()=Dict("before"=>0,"resolved"=>0,"still_failed"=>0,"unknown"=>0,"unreviewed"=>0)

function stage7_publication_summary(rows)
    computed=filter(r->r["computed_support_count"]>0,rows)
    residuals=[r["relative_conservation_defect"] for r in computed if r["relative_conservation_defect"] isa Real]
    regressions=count(r->r["new_regression_to_unavailable"],rows)
    incomplete=count(r->get(r,"new_incomplete_support",false),rows)
    failures=count(r->!r["conservation_accepted"],rows)
    # Compare only the same physical task. A constraint disappearing or
    # turning unknown is not a measured resolution.
    blockers=Dict{String,Dict{String,Int}}()
    added=Dict{String,Int}()
    for row in rows
        haskey(row,"failed_constraints_before") || continue
        same=get(row,"same_task",false)
        prior=row["failed_constraints_before"]
        failed=get(row,"failed_constraints_after",String[])
        if same
            for key in setdiff(failed,prior)
                added[key]=get(added,key,0)+1
            end
        end
        for key in prior
            counts=get!(blockers,key,stage7_empty_constraint_tally())
            counts["before"]+=1
            measured=same && get(row,"complete_support_after",false) && row["conservation_accepted"]
            result=!measured ? "unreviewed" : key in failed ? "still_failed" :
                key in row["met_constraints_after"] && !haskey(get(row,"withdrawn_vetoes",Dict()),key) ?
                    "resolved" : "unknown"
            counts[result]+=1
        end
    end
    rates=Dict(k=>v["resolved"]/v["before"] for (k,v) in blockers)
    Dict{String,Any}("computed_reevaluated_count"=>length(computed),
        "constraint_resolution"=>blockers,"constraint_resolution_fraction"=>rates,"new_constraint_failures"=>added,
        "withdrawn_attachment_cases"=>count(row->!isempty(get(row,"withdrawn_attachments",[])),rows),
        "withdrawn_veto_cases"=>count(row->!isempty(get(row,"withdrawn_vetoes",Dict())),rows),
        "max_computed_conservation_defect"=>isempty(residuals) ? "unavailable" : maximum(residuals),
        "preexisting_hard_reject_unchanged_count"=>count(r->r["preexisting_hard_reject_unchanged"],rows),
        "new_regression_to_unavailable_count"=>regressions,"new_incomplete_support_count"=>incomplete,
        "conservation_failure_count"=>failures,
        "publication_accepted"=>iszero(regressions) && iszero(incomplete) && iszero(failures))
end

# Contract snapshots describe possible bindings, not the executable that
# produced a numerical receipt. Keep card matches distinct from rebuilds.
stage7_stale_result(row)=haskey(row,"bucket") && get(row,"solver_build",nothing)!=STAGE6_SOLVER_BUILD

function stage7_plan!(planned,previous,base,task,delta,existing,remaining;start=1,use_snapshots=true,
        attachments=[],changed_attachment_ids=Set{String}())
    hits=fallback=cached_failures=0
    for i in start:length(previous.ids)
        id,original=previous.ids[i],previous.records[i]
        snapshot=use_snapshots && haskey(original,"fingerprint") ?
            FusionConceptStage01.usable_contract_snapshot(get(original,"model_contract_snapshot",nothing),previous.fingerprint) : nothing
        if snapshot!==nothing
            semantic=snapshot["semantic"]
            matched=affected_model_cards(delta,semantic;existing,signatures=snapshot["signatures"])
            hits+=1
        else
            remaining()>0 || return (;hits,fallback,cached_failures,reviewed=i-1)
            failure=use_snapshots ? FusionConceptStage01.failed_contract_context(original,previous.fingerprint) : nothing
            semantic,signatures=checkpoint_semantic_input(base,id,task,failure)
            matched=affected_model_cards(delta,semantic;existing,signatures)
            fallback+=1
            cached_failures+=failure!==nothing
        end
        prior=get(original,"hifi_attachments",String[])
        if !isempty(attachments) || !isempty(prior)
            remaining()>0 || return (;hits,fallback,cached_failures,reviewed=i-1)
            proposal=TOML.parsefile(discovery_checkpoint_file(base,id,"proposal.toml"))
            bound=FusionConceptStage01.apply_hifi_attachments(proposal["concept"],attachments;task)
            applied=bound.applied
            previous_evidence=get(original,"effective_evidence",Dict())
            active=Dict(a.id=>a.digest for a in attachments if a.id in applied)
            # Recompute membership even when a library index was unchanged.
            # Alias translation, domain eligibility and an earlier stale veto
            # can each change the effective inputs of just this row.
            if Set(prior)!=Set(applied) || active!=get(previous_evidence,"attachments",Dict()) ||
                    (!isempty(applied) && discovery_contract_digest(bound.config)!=get(previous_evidence,"effective_input",nothing))
                matched=union(matched,prior,applied,collect(keys(get(previous_evidence,"attachments",Dict()))))
            else
                matched=union(matched,filter(in(changed_attachment_ids),union(prior,applied)))
            end
        end
        if stage7_stale_result(original) || !isempty(matched) || (semantic===nothing && haskey(original,"fingerprint"))
            planned[id]=matched
        end
    end
    (;hits,fallback,cached_failures,reviewed=length(previous.ids))
end

function stage7_timed_trial(calculate,remaining,candidate_timeout)
    available=remaining()
    available>0 || return nothing
    result=calculate(min(available,candidate_timeout))
    if available<candidate_timeout && remaining()<=0
        timed_out="candidate_timeout" in get(result.row,"hard_reasons",[]) ||
            any(s->get(s,"status","")=="candidate_timeout",get(result.row,"support",[]))
        # Only the worker segment expired. Leave this candidate pending so a
        # resumed segment can give it the full physical trial budget.
        timed_out && return nothing
    end
    result
end

# Removal is not an additive publication. Reinstall the surviving library
# in a new round with the original physical inputs, then rebuild BOTH
# frontiers. No candidate or support receipt is eligible for reuse.
function stage7_reassess_revocation(base,library,output;candidate_timeout=Inf,wall_clock_limit=Inf)
    ispath(output) && throw(ArgumentError("revocation requires a fresh round"))
    previous=stage7_checkpoint(base;stamp_files=true)
    mounted=TOML.parsefile(joinpath(library,"library.toml"))["cards"]
    removed=setdiff(keys(previous.models),keys(mounted))
    !isempty(removed) && all(get(previous.models,k,nothing)==v for (k,v) in mounted) ||
        throw(ArgumentError("expected a strict removal without additions or edits"))
    attachments=FusionConceptStage01.load_hifi_attachments(library)
    Dict(a.id=>a.digest for a in attachments)==get(previous.mission,"hifi_attachment_index",Dict()) ||
        throw(ArgumentError("attachment changes require separate evaluation"))
    seeds=[TOML.parsefile(previous.paths[id*"/proposal.toml"])["concept"] for id in previous.ids]
    n=length(seeds)
    n>0 || throw(ArgumentError("empty revocation cohort"))
    task=discovery_concept_task(previous.mission)
    # A mounted registry only admits additive updates. Scope the entire
    # replacement round to a new context, including receipt validation.
    fresh=FusionConceptStage01.with_registry_context(FusionConceptStage01.RegistryContext()) do
        run_stage6_discovery(output;task,seeds,model_library=library,budget=n+1,generations=1,
            stop_after=n,seed=previous.mission["seed"],candidate_timeout,wall_clock_limit,
            failure_feedback=get(previous.mission,"failure_feedback",true),
            proposal_width=get(previous.mission,"proposal_width",1),
            search_schedule=previous.mission["search_schedule"])
        stage7_checkpoint(output;stamp_files=true)
    end
    fresh.models==mounted && length(fresh.records)==n &&
        all(stage7_stamp(previous.paths[k])==v for (k,v) in previous.stamps) ||
        throw(ArgumentError("incomplete or stale revocation cohort"))
    for (id,input,row) in zip(fresh.ids,seeds,fresh.records)
        TOML.parsefile(fresh.paths[id*"/proposal.toml"])["concept"]==input &&
            !haskey(row,"reused_support_binding") &&
            isempty(intersect(removed,get(row,"active_model_cards",[]))) ||
            throw(ArgumentError("invalid revocation replay"))
    end
    fresh
end

function stage7_reevaluate(base,library,output;reevaluation_budget=24,resume=false,max_batches=typemax(Int),
        wall_clock_limit=Inf,candidate_timeout=Inf,reevaluation_workers=1)
    reevaluation_budget>0 || throw(ArgumentError("reevaluation budget must be positive"))
    max_batches>0 || throw(ArgumentError("max_batches must be positive"))
    1<=reevaluation_workers<=Threads.nthreads() || throw(ArgumentError("reevaluation workers exceed available Julia threads"))
    min(wall_clock_limit,candidate_timeout)>0 || throw(ArgumentError("reevaluation time limits must be positive"))
    started=time_ns()
    remaining()=wall_clock_limit-(time_ns()-started)/1e9
    plan_path=joinpath(output,"reevaluation_plan.toml")
    partial_path=joinpath(output,"reevaluation_planning.toml")
    report_path=joinpath(output,"reevaluation.toml")
    resume || !ispath(output) || throw(ArgumentError("use a new directory or resume the incremental checkpoint"))
    previous=stage7_checkpoint(base;stamp_files=true)
    task=discovery_concept_task(previous.mission)
    request_signatures=get(previous.mission,"search_schedule","")=="stage105"
    delta=model_library_delta(library,previous.models)
    attachments=FusionConceptStage01.load_hifi_attachments(library)
    attachment_index=Dict{String,String}(a.id=>a.digest for a in attachments)
    previous_attachment_index=get(previous.mission,"hifi_attachment_index",Dict())
    changed_ids=Set(id for id in union(keys(previous_attachment_index),keys(attachment_index))
        if get(previous_attachment_index,id,nothing)!=get(attachment_index,id,nothing))
    stale_ids=[id for (id,row) in zip(previous.ids,previous.records) if stage7_stale_result(row)]
    isempty(delta) && isempty(changed_ids) && isempty(stale_ids) && throw(ArgumentError("checkpoint and library already share the same card content"))
    existing=isempty(previous.models) ? [] :
        filter(c->haskey(previous.models,c["id"]),model_library_delta(library,Dict()))
    paths,stamps=previous.paths,previous.stamps
    inherited=Dict(key=>value.sha256 for (key,value) in stamps)
    new_index=TOML.parsefile(joinpath(library,"library.toml"))["cards"]
    source_checkpoint=discovery_checkpoint_relpath(base,output)
    stamp_contract=Dict("source_checkpoint"=>source_checkpoint,
        "solver_build"=>STAGE6_SOLVER_BUILD,"stale_results"=>stale_ids,
        "source_mission_sha256"=>stage7_digest(joinpath(base,"mission.toml")),
        "source_summary_sha256"=>stage7_digest(joinpath(base,"summary.toml")),
        "source_files"=>Dict(k=>Dict("sha256"=>v.sha256,"mtime"=>v.mtime) for (k,v) in stamps),
        "library_files"=>new_index,"batch_size"=>reevaluation_budget)
    isempty(attachment_index) || (stamp_contract["hifi_attachment_index"]=attachment_index)
    if isfile(plan_path)
        saved=TOML.parsefile(plan_path)
        saved_contract=saved["contract"]
        reference=get(saved_contract,"source_checkpoint",nothing)
        if reference isa AbstractString && reference!=source_checkpoint
            saved_contract["source_checkpoint"]=discovery_checkpoint_relpath(discovery_checkpoint_path(output,reference),output)
        end
        saved_contract==stamp_contract || throw(ArgumentError("reevaluation source, library or batch size changed"))
        planned=saved["planned"]
        isfile(joinpath(output,"mission.toml")) && return TOML.parsefile(report_path)
    else
        plan_started=time_ns()
        partial=if isfile(partial_path)
            prior=TOML.parsefile(partial_path)
            prior["contract"]==stamp_contract || throw(ArgumentError("incomplete planning source or library changed"))
            prior
        else
            isdir(output) && !isempty(readdir(output)) && throw(ArgumentError("missing reevaluation plan"))
            Dict("planned"=>Dict{String,Vector{String}}(),"reviewed"=>0,"snapshot_hits"=>0,"fallback_count"=>0)
        end
        planned=partial["planned"]
        scan=stage7_plan!(planned,previous,base,task,delta,existing,remaining;start=partial["reviewed"]+1,
            attachments,changed_attachment_ids=changed_ids)
        hits=partial["snapshot_hits"]+scan.hits
        fallback=partial["fallback_count"]+scan.fallback
        cached_failures=get(partial,"cached_failure_contexts",0)+scan.cached_failures
        elapsed()=get(partial,"matching_seconds",0.0)+(time_ns()-plan_started)/1e9
        plan=Dict("contract"=>stamp_contract,"planned"=>planned,"reviewed"=>scan.reviewed,
            "snapshot_hits"=>hits,"fallback_count"=>fallback,"cached_failure_contexts"=>cached_failures,
            "full_fallback_assemblies"=>fallback-cached_failures,"matching_seconds"=>elapsed())
        mkpath(output)
        if scan.reviewed<length(previous.ids)
            write_stage6_toml(partial_path,plan)
            return Dict("status"=>"paused","phase"=>"planning","reviewed"=>scan.reviewed,"reevaluated_count"=>0)
        end
        write_stage6_toml(plan_path,plan)
        ready=elapsed()
        println("REEVALUATION_PLAN_READY affected=",length(planned)," reused=",length(previous.ids)-length(planned),
            " snapshot_hits=",hits," fallback=",fallback," elapsed=",round(ready;digits=6),"s")
        flush(stdout)
        write_stage6_toml(joinpath(output,"reevaluation_plan_timing.toml"),
            Dict("plan_seconds"=>ready,"invocation_to_ready_seconds"=>(time_ns()-started)/1e9))
        isfile(partial_path) && rm(partial_path)
    end
    reused=filter(id->!haskey(planned,id),previous.ids)
    println("Targeted reevaluation ",length(planned)," | receipt reuse ",length(reused)," | per batch ",reevaluation_budget)
    mount=load_model_library!(library)
    mission=merge(previous.mission,Dict("base_checkpoint"=>source_checkpoint,
        "base_checkpoint_files"=>inherited,"model_library_fingerprint"=>mount.fingerprint,"model_library_cards"=>mount.cards))
    delete!(mission,"hifi_attachment_index")
    isempty(attachment_index) || (mission["hifi_attachment_index"]=attachment_index)
    records=copy(previous.records)
    comparisons=Dict{String,Any}[]
    completed=0
    affected=[(index,id) for (index,id) in enumerate(previous.ids) if haskey(planned,id)]
    pending=Dict{Int,Task}()
    workers=Base.Semaphore(reevaluation_workers)
    window=clamp(reevaluation_budget,reevaluation_workers,4reevaluation_workers)
    next_trial=1
    context=current_registry_context()
    geometry_cache=active_shell_geometry_cache()
    physical_trial(config,original)=with_shell_geometry_cache(;cache=geometry_cache) do
        stage7_timed_trial(remaining,candidate_timeout) do seconds
            stage6_library_trial(config,task,attachments;time_limit_s=seconds,request_signatures,
                review_source=isempty(delta) ? original : nothing)
        end
    end
    parent_structures=Dict{String,Any}()
    resolve_parent(id)=get!(parent_structures,id) do
        input=TOML.parsefile(paths[id*"/proposal.toml"])
        plasma_structure(plasma_concept(input["concept"],task))
    end
    @sync for (index,id) in affected
        input=TOML.parsefile(paths[id*"/proposal.toml"])
        original=previous.records[index]
        parent=joinpath(output,id)
        receipt=joinpath(parent,"assessment.toml")
        already_done=isfile(receipt)
        if already_done
            updated=stage65_verified_assessment(TOML.parsefile(receipt),input,mission)
            stage7_stale_result(updated) && throw(ArgumentError("partial reevaluation solver changed for $id"))
        else
            if reevaluation_workers==1
                fld(completed,reevaluation_budget)<max_batches && remaining()>0 || break
                calculation=physical_trial(input["concept"],original)
            else
                # Workers can take another trial while an earlier pulse is still running.
                # Bound the unpublished results and reserve only this segment's budget.
                while next_trial<=length(affected) && length(pending)<window &&
                        fld(completed+length(pending),reevaluation_budget)<max_batches && remaining()>0
                    j,other=affected[next_trial]
                    next_trial+=1
                    isfile(joinpath(output,other,"assessment.toml")) && continue
                    let config=j==index ? input["concept"] : TOML.parsefile(paths[other*"/proposal.toml"])["concept"],
                            isolated=copy(context), prior=previous.records[j]
                        pending[j]=Threads.@spawn Base.acquire(workers) do
                            with_registry_context(isolated) do
                                physical_trial(config,prior)
                            end
                        end
                    end
                end
                haskey(pending,index) || break
                calculation=fetch(pop!(pending,index))
            end
            calculation===nothing && break
            # Publish in lineage order even when the physical trials finish out of order.
            updated=stage65_record(calculation,input["proposal"],records[1:index-1];resolve_parent,
                ablation_inputs=()->(TOML.parsefile(paths[only(input["proposal"]["parents"])*"/proposal.toml"])["concept"],input["concept"]))
            updated["assessment_binding"]=discovery_assessment_binding(input,mission)
        end
        if haskey(original,"fingerprint") && haskey(updated,"fingerprint") && isempty(get(updated,"hifi_attachments",[])) && isempty(get(original,"hifi_attachments",[]))
            expected=get(original,"structure_schema",nothing)==get(updated,"structure_schema",nothing) ?
                original["fingerprint"] : resolve_parent(id).fingerprint
            expected==updated["fingerprint"] ||
                throw(ArgumentError("model reevaluation unexpectedly changed design structure for $id"))
        end
        comparison=stage7_comparison(original,updated,planned[id])
        push!(comparisons,comparison)
        records[index]=updated
        if !already_done
            mkpath(parent)
            write_stage6_toml(receipt,updated)
            completed+=1
        end
        delete!(inherited,id*"/assessment.toml")
        println("  ",id," ",comparison["bucket_before"]," → ",comparison["bucket_after"],
            " | ",join(comparison["active_cards"],", ")," | residual ",comparison["relative_conservation_defect"])
        flush(stdout)
    end
    all(stage7_stamp(paths[key])==value for (key,value) in stamps) ||
        throw(ArgumentError("source checkpoint changed during reevaluation"))
    if length(comparisons)<length(planned)
        progress=Dict("status"=>"paused","reevaluated_count"=>length(comparisons),"planned_count"=>length(planned),
            "dispatched_this_segment"=>completed,"reused_count"=>length(reused))
        write_stage6_toml(report_path,progress)
        return progress
    end
    publication=stage7_publication_summary(comparisons)
    if !publication["publication_accepted"]
        report=merge(publication,Dict("status"=>"rejected","reevaluated_count"=>length(planned),
            "reused_count"=>length(reused),"candidates"=>comparisons))
        write_stage6_toml(report_path,report)
        return report
    end
    # The affected-slot check permits reusing the calculation. Publish a new
    # bound receipt so a resume never reads an assessment under a foreign index.
    for id in reused
        index=findfirst(==(id),previous.ids)
        proposal=TOML.parsefile(paths[id*"/proposal.toml"])
        row=merge(records[index],Dict("assessment_binding"=>discovery_assessment_binding(proposal,mission)))
        # The verified additive plan proved that none of the new cards can
        # bind here. Carry the original slot signatures across this exact delta.
        snapshot=FusionConceptStage01.usable_contract_snapshot(get(row,"model_contract_snapshot",nothing),previous.fingerprint)
        if haskey(row,"fingerprint") && snapshot!==nothing
            row["model_contract_snapshot"]=merge(snapshot,Dict("model_library_fingerprint"=>mount.fingerprint,
                "inherited_from_library_fingerprint"=>previous.fingerprint))
        end
        parent=joinpath(output,id)
        mkpath(parent)
        write_stage6_toml(joinpath(parent,"assessment.toml"),row)
        records[index]=row
        delete!(inherited,id*"/assessment.toml")
    end
    summary_mission(m)=filter(p->first(p) ∉ ("seeds","base_checkpoint_files"),m)
    prior=stage6_summary(previous.records,summary_mission(previous.mission))
    latest=stage6_summary(records,summary_mission(mission))
    baseline_path=joinpath(output,"baseline_summary.toml")
    summary_path=joinpath(output,"summary.toml")
    write_stage6_toml(baseline_path,prior)
    write_stage6_toml(summary_path,latest)
    membership(id,summary)=id in summary["frontier_A"] ? "A" : id in summary["frontier_B"] ? "B" : "unarchived"
    for row in comparisons
        row["frontier_before"]=membership(row["id"],prior)
        row["frontier_after"]=membership(row["id"],latest)
    end
    raw_lines=stage7_lines(joinpath(base,"summary.toml"))
    report=Dict{String,Any}("status"=>"complete","reevaluated_count"=>length(planned),"reused_count"=>length(reused),
        "batches"=>cld(length(planned),reevaluation_budget),
        "reused_candidates"=>reused,"source_receipts_unchanged"=>true,"reevaluation_budget"=>reevaluation_budget,
        "model_library_fingerprint_before"=>previous.fingerprint,"model_library_fingerprint_after"=>mount.fingerprint,
        "frontier_A_before"=>prior["frontier_A"],"frontier_A_after"=>latest["frontier_A"],
        "frontier_B_before"=>prior["frontier_B"],"frontier_B_after"=>latest["frontier_B"],
        "source_summary_lines"=>raw_lines,"compact_baseline_summary_lines"=>stage7_lines(baseline_path),
        "compact_updated_summary_lines"=>stage7_lines(summary_path),"candidates"=>comparisons)
    merge!(report,publication)
    report["independent_advantages"]=stage7_reviewed_advantages(previous.records,records,planned,paths)
    frozen=deepcopy(publication["constraint_resolution"])
    for row in previous.records
        haskey(planned,row["id"]) && continue
        for (key,c) in get(row,"constraints",Dict())
            get(c,"status","")=="not_met" || continue
            tally=get!(frozen,key,stage7_empty_constraint_tally())
            tally["before"]+=1
            tally["unreviewed"]+=1
        end
    end
    report["frozen_constraint_resolution"]=frozen
    report["frozen_constraint_resolution_fraction"]=Dict(k=>v["resolved"]/v["before"] for (k,v) in frozen)
    write_stage6_toml(report_path,report)
    # The manifest is the completion marker for ordinary discovery resume.
    write_stage6_toml(joinpath(output,"mission.toml"),mission)
    report
end

function stage7_report(path,requests,round,result)
    open(path,"w") do io
        println(io,"# Stage 7 model-library acceptance\n")
        println(io,"| Contract kind | Target | Demand count | Typed signatures |")
        println(io,"| --- | --- | ---: | ---: |")
        for r in requests
            println(io,"| ",r.kind," | ",r.target," | ",length(r.candidates)," | ",length(r.details["signatures"])," |")
        end
        println(io,"\n## Admission\n")
        for row in round["attempts"]
            println(io,"- ",row["draft"]," · ",row["status"]," · ",
                get(row,"reason",string(length(get(row,"holdouts",[])))*" holdouts passed · "*
                    get(row,"verification_tier","unspecified")))
        end
        result===nothing && return
        println(io,"\n## Incremental checkpoint\n")
        println(io,"Reevaluated **",result["reevaluated_count"],"**, reused **",result["reused_count"],
            "**. Source proposal and assessment hashes and timestamps are unchanged.")
        println(io,"\nComputed ",result["computed_reevaluated_count"],"; unchanged preexisting hard rejects ",
            result["preexisting_hard_reject_unchanged_count"],"; maximum residual ",result["max_computed_conservation_defect"],".")
        if result["status"]=="rejected"
            println(io,"\nPublication rejected. Newly unavailable ",result["new_regression_to_unavailable_count"],
                ", previously complete support lost ",get(result,"new_incomplete_support_count",0),
                ", conservation failures ",result["conservation_failure_count"],".")
            return
        end
        for bucket in ("A","B")
            println(io,"\n- Frontier ",bucket," ",length(result["frontier_"*bucket*"_before"])," → ",
                length(result["frontier_"*bucket*"_after"]))
        end
        println(io,"\nSummary lines ",result["source_summary_lines"]," → ",result["compact_baseline_summary_lines"],
            " for the same receipts. The updated summary has ",result["compact_updated_summary_lines"]," lines.")
        println(io,"\n| Candidate | Bucket | Frontier | Q_sci lower | Q_eng lower | Gaps | Max conservation defect |")
        println(io,"| --- | --- | --- | --- | --- | --- | ---: |")
        for r in result["candidates"]
            change(k)=string(r[k*"_before"]," → ",r[k*"_after"])
            gains(k)=string(r["gains_before"][k]," → ",r["gains_after"][k])
            println(io,"| ",join([r["id"],change("bucket"),change("frontier"),gains("Q_sci_lower"),gains("Q_eng_lower"),
                string(length(r["gaps_before"])," → ",length(r["gaps_after"])),string(r["relative_conservation_defect"])]," | ")," |")
        end
        println(io,"\n| Candidate | Constraint | Status | Conservative margin |")
        println(io,"| --- | --- | --- | ---: |")
        for r in result["candidates"], (id,c) in sort!(collect(r["constraints"]);by=first)
            println(io,"| ",r["id"]," | ",id," | ",c["status_before"]," → ",c["status_after"]," | ",
                c["margin_before"]," → ",c["margin_after"]," |")
        end
    end
end

function stage7_run_l5_backend(base,output,backend;fidelity,budget_s,max_candidates)
    destination=joinpath(output,"l5_verification")
    verified=verify_stage75_queue(base,joinpath(output,"verification_queue.toml"),destination;backend,fidelity,budget_s,max_candidates)
    verified===nothing ? nothing : destination
end

function l5_rejected_cards(root)
    path=joinpath(root,"l5_rejected_cards.toml")
    isfile(path) ? TOML.parsefile(path)["cards"] : Dict{String,Any}[]
end

function l5_sampling_scope(request)
    keys=("l5_calibration_cases","l5_holdout_cases")
    Dict("target"=>request["target"],"candidate_count"=>length(request["affected_candidates"]),
        "sampling_digest"=>discovery_contract_digest(Dict(k=>get(request,k,[]) for k in keys)))
end

l5_model_index_digest(libraries)=discovery_contract_digest(FusionConceptStage01.library_index(last(libraries)))

function l5_card_cooling(rejected,scope,library_digest;card_sha=nothing)
    any(rejected) do row
        sampling=get(scope,"sampling_digest","")
        same_sampling=!isempty(sampling) && get(row,"sampling_digest","")==sampling &&
            row["candidate_count"]>=scope["candidate_count"]
        same_card=card_sha!==nothing && !isempty(card_sha) && get(row,"card_sha256","")==card_sha
        row["target"]==scope["target"] && row["model_library_digest"]==library_digest &&
            (same_sampling || same_card)
    end
end

function stage7_compile_l5_samples!(inbox,verification,requests,library;sampled_files=nothing,allow_rejection=false)
    folder=joinpath(verification,"oracle_samples")
    isdir(folder) || return
    datasets=sampled_files===nothing ? filter(path->endswith(path,".toml"),readdir(folder;join=true)) :
        [joinpath(folder,file) for file in sampled_files]
    isempty(datasets) && return
    isdefined(@__MODULE__,:compile_oracle_draft) || Base.include(@__MODULE__,joinpath(@__DIR__,"compile_oracle_card.jl"))
    request_index=Dict(discovery_contract_digest(model_request_record(r))=>model_request_record(r) for r in requests)
    reports=Dict{String,Any}[]
    for path in datasets
        truth=TOML.parsefile(path)
        digest=truth["certificate"]["request_sha256"]
        request=get(request_index,digest,nothing)
        request===nothing && throw(ArgumentError("L5 Oracle data does not identify a Stage 7 request"))
        try
            draft,report=Base.invokelatest(compile_oracle_draft,request,truth,library)
            write_stage6_toml(joinpath(inbox,draft["id"]*".toml"),draft)
            push!(reports,merge(report,l5_sampling_scope(request),Dict("status"=>"compiled",
                "domain_digest"=>discovery_contract_digest(draft["domain"]))))
        catch err
            allow_rejection && err isa STAGE6_CANDIDATE_ERRORS || rethrow()
            push!(reports,Dict("target"=>request["target"],"status"=>"rejected","reason"=>sprint(showerror,err)))
        end
    end
    write_stage6_toml(joinpath(verification,"l5_oracle_compile_report.toml"),Dict("records"=>reports))
end

function stage7_add_l5_sol_sampling!(requests,checkpoint,path,attempt_budget)
    profile=TOML.parsefile(path)
    kind,target="process_closure","shell_sol_radiated_fraction"
    get(profile,"oracle_id",nothing)=="l5_edge_burn_sol" && get(profile,"target",nothing)==target ||
        throw(ArgumentError("the L5 sampling profile must identify the registered SOL closure"))
    candidates=sort!(unique!(String.(profile["affected_candidates"])))
    isempty(candidates) && throw(ArgumentError("the L5 sampling profile needs at least one candidate"))
    issubset(candidates,checkpoint.ids) ||
        throw(ArgumentError("L5 sampling candidates must come from the verified checkpoint"))
    index=findfirst(r->(r.kind,r.target)==(kind,target),requests)
    current=index===nothing ? nothing : requests[index]
    details=current===nothing ? Dict{String,Any}("signatures"=>profile["signatures"],
        "replenishment_route"=>"card_replaceable","replenishment_tier"=>"oracle_backed") : copy(current.details)
    isempty(details["signatures"]) && throw(ArgumentError("the L5 SOL closure needs a typed signature"))
    for key in ("oracle_id","sampling_profile","l5_calibration_cases","l5_holdout_cases")
        details[key]=profile[key]
    end
    details["attempt_budget"]=min(get(details,"attempt_budget",attempt_budget),attempt_budget)
    affected=current===nothing ? candidates : sort!(union(current.candidates,candidates))
    request=ModelContractRequest(kind,target,affected,details)
    if index===nothing
        push!(requests,request)
    else
        requests[index]=request
    end
    request
end

function stage7_l5_coverage(card,witnesses)
    fixed=get(card,"fixed_components",Dict())
    all(witnesses) do sample
        x=sample["inputs"]
        all(card["inputs"]) do (name,port)
            v=get(x,name,nothing)
            v===nothing && return false
            shape=port["shape"]
            ((shape=="scalar" && v isa Real) || (shape!="scalar" && v isa AbstractVector)) || return false
            haskey(fixed,name) && return fixed[name]==v
            lower,upper=card["domain"][name]
            all(n->finite_concept_value(n) && lower<=n<=upper,v isa Real ? (v,) : v)
        end
    end
end

# Keep the original four held-out profiles per witness. Add four
# off-grid profiles across both diagonals of the input block, independent
# of all computed responses. These are part of the signed sampling request.
function stage7_gk_interior_holdouts(calibration)
    length(calibration)%8==0 || throw(ArgumentError("expected complete Stage 7 profile blocks"))
    fresh=Dict{String,Any}[]
    for k in 1:8:length(calibration), (i,t) in enumerate((.125,.375,.625,.875))
        a,b=isodd(i) ? (k,k+7) : (k+1,k+6)
        row=deepcopy(calibration[a])
        x=row["inputs"]
        for name in ("collisionality","shear","te","ti")
            x[name]=(1-t).*x[name].+t.*calibration[b]["inputs"][name]
        end
        row["l5_gk_controls"]["si_ports"]=deepcopy(x)
        push!(fresh,row)
    end
    fresh
end

function stage7_l5_sampling_rows(witnesses,checkpoint,sol;check_deadline=()->nothing)
    F=FusionConceptStage01
    calibration=Dict{String,Any}[]; holdout=Dict{String,Any}[]
    seen=Set{String}()
    for w in witnesses
        check_deadline()
        anchor=w["inputs"]
        proposal=TOML.parsefile(discovery_checkpoint_file(checkpoint,w["candidate"],"proposal.toml"))
        cfg=proposal["concept"]; g=cfg["geometry"]
        function sample(coordinates)
            p,n,f=coordinates
            x=deepcopy(anchor)
            if sol
                x["power"]*=p
                x["ne"]=x["ne"].*n
                density=x["ne"] isa Real ? x["ne"] : last(x["ne"])
                haskey(x,"sol_upstream_electron_density") && (x["sol_upstream_electron_density"]=density)
                x["fz"]*=f
                area=x["upstream"];volume=area*x["length"];m=x["mass"];cells=8
                expansion=x["parallel_area"]/area
                expansion>0 && density>0 && x["power"]>0 && x["fz"]>0 || return nothing
                puff=x["neutral"]*sqrt(2F.BENCHMARK_EV/m)*x["parallel_area"]
                # Same SI inlet relation checked independently by the L5 sampler.
                particles=((.45+.55/cells)*density*area*sqrt(x["power"]*(.6/5+.4/3)*2/m))^(2/3)
                drive=x["power"]/(1e3F.BENCHMARK_EV*1e20volume)
                controls=Dict("si_ports"=>x,"ion_flux_density_s"=>particles/(1e20volume),
                    "electron_power_keV_density_s"=>.6drive,"ion_power_keV_density_s"=>.4drive,
                    "neutral_puff_density_s"=>puff/(1e20volume),"flux_expansion"=>expansion,
                    "volume_m3"=>volume,"area_m2"=>area,"connection_length_m"=>x["length"],"cells"=>cells)
                return Dict("inputs"=>x,"l5_sol_controls"=>controls)
            end
            x["shear"]=x["shear"].*p
            x["collisionality"]=x["collisionality"].*n
            for key in ("te","ti")
                x[key]=x[key].*f
            end
            scale=get(g,"major_radius_m",get(get(cfg,"radial_shear",Dict()),"curvature_radius_m",g["radius_m"]))
            controls=Dict("si_ports"=>x,"reference_radius_m"=>scale,
                "mirror_ratio"=>g["metric"]=="cylindrical" ? get(g,"mirror_ratio",1.) : 1.,
                "reference_density_m3"=>cfg["plasma"]["axis_density_m3"])
            Dict("inputs"=>x,"l5_gk_controls"=>controls)
        end
        train=sol ? [(p,n,f) for p in (.85,1.,1.15) for n in (.90,1.10) for f in (.90,1.10)] :
            [(p,n,f) for p in (.90,.97,1.04,1.12) for (n,f) in ((.85,.94),(1.15,1.06))]
        validate=[(.92,.95,1.03),(.98,1.05,.97),(1.03,.95,.97),(1.08,1.05,1.03)]
        block=sample.(train)
        validation=sample.(validate)
        sol || append!(validation,stage7_gk_interior_holdouts(block))
        for (rows,cases) in ((calibration,block),(holdout,validation)), row in cases
            row===nothing && continue
            key=discovery_contract_digest(row["inputs"])
            key in seen && continue
            push!(seen,key);push!(rows,row)
        end
    end
    (;calibration,holdout)
end

"""Freeze active, uncovered L5 solver demand on actual checkpoint ports."""
function stage7_auto_l5_sampling!(requests,checkpoint,active_library;
        targets=("shell_sol_radiated_fraction","shell_shear_suppressed_diffusivity"),candidate_limit=3,
        rejected=[],deadline=Inf)
    check_deadline()=time()<deadline || throw(ConceptDeadlineExceeded())
    1<=candidate_limit<=3 || throw(ArgumentError("L5 sampling supports one to three physical witnesses"))
    eligible=findall(r->r.target in targets && get(r.details,"replenishment_tier","")=="oracle_backed" &&
        !haskey(r.details,"l5_calibration_cases"),requests)
    isempty(eligible) && return requests
    check_deadline()
    isdefined(@__MODULE__,:stage10_freeze) || Base.include(@__MODULE__,joinpath(@__DIR__,"validate_stage10a.jl"))
    previous=stage7_checkpoint_header(checkpoint)
    entries=previous.summary["candidate_lineage"]
    indices=Dict(id=>i for (i,id) in enumerate(previous.ids))
    mission_digest=discovery_mission_digest(previous.mission)
    same_library=model_library_fingerprint()==previous.fingerprint
    witnesses=Dict{String,NamedTuple}()
    function witness_for(id)
        check_deadline()
        get!(witnesses,id) do
            index=indices[id]
            proposal=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))
            receipt=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"assessment.toml"))
            stage65_verified_assessment(receipt,proposal,previous.mission,mission_digest)
            receipt["id"]==id && receipt["index"]==index ||
                throw(ArgumentError("checkpoint candidate index disagrees with sampling witness $id"))
            (;proposal,receipt,same_library)
        end
    end
    libraries=active_library isa AbstractString ? [active_library] : active_library
    cards=[c for lib in unique(libraries) if isfile(joinpath(lib,"library.toml")) for c in model_library_delta(lib,Dict())]
    selected_front=Set([previous.summary["frontier_A"];previous.summary["frontier_B"]])
    task=discovery_concept_task(previous.mission)
    for i in eligible
        check_deadline()
        r=requests[i]
        sol=r.target=="shell_sol_radiated_fraction"
        oracle=sol ? "l5_edge_burn_sol" : "l5_gyrokinetic_transport"
        demanded=Set(r.candidates)
        ranked=filter(row->row["id"] in demanded && row["bucket"]!="hard_reject",entries)
        score(row)=begin
            gain=get(get(row,"gains",Dict()),"Q_sci_lower",nothing)
            (row["id"] in selected_front ? 0 : get(row,"burn_eligible",false) ? 1 : 2,
                finite_concept_value(gain) ? -gain : Inf,row["id"])
        end
        sort!(ranked;by=score)
        isempty(ranked) && continue
        scoped=ModelContractRequest(r.kind,r.target,[w["id"] for w in ranked],r.details)
        function compatible(anchor,x,_)
            anchor===nothing && return true
            sol && return all(k->anchor[k]==x[k],("T","L")) &&
                all(k->.85<=x[k]/anchor[k]<=1.18,("power","upstream","length"))
            all(k->.85<=minimum(x[k]./anchor[k]) && maximum(x[k]./anchor[k])<=1.18,("te","ti"))
        end
        frozen=Base.invokelatest(stage10_freeze,scoped,checkpoint,task;dynamic_sol=false,
            candidate_limit,l5_sampling=true,accept_witness=compatible,witness_for,check_deadline)
        samples=filter(frozen["sampling_cases"]) do s
            x=s["inputs"]
            sol ? x["power"]>0 && x["fz"]>0 :
                haskey(x,"collisionality") && all(>(0),x["collisionality"] isa Real ? (x["collisionality"],) : x["collisionality"])
        end
        isempty(samples) && continue
        # Cover both startup and the computed operating supports. Reuse the
        # same cohort for sampling and for the published-card coverage test.
        samples=reduce(vcat,map(unique(getindex.(samples,"candidate"))) do id
            choices=filter(s->s["candidate"]==id,samples)
            sol ? first(choices,min(4,length(choices))) : choices
        end)
        priority=maximum((c["priority"] for c in cards if c["category"]==r.target);init=0)
        covering=filter(c->c["category"]==r.target && c["priority"]==priority &&
            get(c,"verification_tier","")=="oracle_calibrated" && get(get(c,"oracle",Dict()),"id","")==oracle,cards)
        any(c->stage7_l5_coverage(c,samples),covering) && continue
        (;calibration,holdout)=stage7_l5_sampling_rows(samples,checkpoint,sol;check_deadline)
        length(calibration)>=4 && length(holdout)>=4 || continue
        details=merge(r.details,Dict("oracle_id"=>oracle,"sampling_profile"=>"l5_checkpoint_si_v1",
            "l5_calibration_cases"=>calibration,"l5_holdout_cases"=>holdout,
            "l5_sampling_witnesses"=>unique(getindex.(samples,"candidate")),
            "l5_replayed_witnesses"=>unique([s["candidate"] for s in samples if get(s,"replayed_start",false)])))
        sampled=ModelContractRequest(r.kind,r.target,r.candidates,details)
        if !isempty(rejected) && l5_card_cooling(rejected,l5_sampling_scope(model_request_record(sampled)),
                l5_model_index_digest(libraries))
            continue
        end
        requests[i]=sampled
    end
    requests
end

function run_stage7_model_library(base,staged,output;attempt_budget=8,reevaluation_budget=24,base_library=nothing,
        reevaluation_workers=1,l5_backend="off",l5_sol_sampling=nothing,
        l5_fidelity=1,l5_budget_s=45,l5_max_candidates=8)
    checkpoint=stage7_checkpoint(base)
    if base_library===nothing
        isempty(checkpoint.models) || throw(ArgumentError("supply --base-library for an existing checkpoint library"))
    else
        isempty(model_library_delta(base_library,checkpoint.models)) ||
            throw(ArgumentError("--base-library must match the checkpoint exactly"))
        load_model_library!(base_library)
    end
    requests=model_contract_requests(base;attempt_budget)
    sampling=l5_sol_sampling===nothing ? nothing :
        stage7_add_l5_sol_sampling!(requests,checkpoint,l5_sol_sampling,attempt_budget)
    if l5_backend!="off" && get(ENV,"FUSIONCONCEPT_L5_AUTO_SAMPLING","1")=="1"
        stage7_auto_l5_sampling!(requests,base,base_library===nothing ? String[] : [base_library])
    end
    gaps=filter(!card_replaceable,requests)
    sampling===nothing || push!(gaps,sampling)
    mkdir(output)
    write_stage6_toml(joinpath(output,"requests.toml"),Dict("requests"=>model_request_record.(requests)))
    write_stage6_toml(joinpath(output,"verification_queue.toml"),Dict("gaps"=>model_request_record.(gaps)))
    l5_output=stage7_run_l5_backend(base,output,l5_backend;
        fidelity=l5_fidelity,budget_s=l5_budget_s,max_candidates=l5_max_candidates)
    library=joinpath(output,"library")
    if base_library!==nothing
        mkdir(library)
        files=["library.toml";[id*".toml" for id in keys(checkpoint.models)]]
        for file in files
            cp(joinpath(base_library,file),joinpath(library,file))
        end
        isdir(joinpath(base_library,"attachments")) && cp(joinpath(base_library,"attachments"),joinpath(library,"attachments"))
    end
    drafts=if l5_output===nothing
        staged
    else
        combined=joinpath(output,"staged")
        mkdir(combined)
        for folder in (staged,joinpath(l5_output,"attachments")), file in readdir(folder;join=true)
            isfile(file) && endswith(file,".toml") && cp(file,joinpath(combined,basename(file)))
        end
        stage7_compile_l5_samples!(combined,l5_output,requests,library)
        combined
    end
    round=replenish_model_library!(requests,drafts,library;attempt_budget)
    write_stage6_toml(joinpath(output,"admission.toml"),round)
    result=round["accepted_count"]==0 && round["accepted_attachments"]==0 ? nothing :
        stage7_reevaluate(base,library,joinpath(output,"reevaluated");reevaluation_budget,reevaluation_workers)
    stage7_report(joinpath(output,"report.md"),requests,round,result)
    (;requests,round,result)
end

function stage7_main(args)
    if length(args)>=3 && first(args)=="lineage"
        destination=args[2]
        ispath(destination) && throw(ArgumentError("lineage output exists"))
        inputs=args[3:end]
        context=current_registry_context()
        if "--base-library" in inputs
            length(inputs)>=3 && inputs[end-1]=="--base-library" ||
                throw(ArgumentError("lineage requires at least one checkpoint before --base-library DIR"))
            context=FusionConceptStage01.RegistryContext()
            load_model_library!(context,inputs[end])
            inputs=inputs[1:end-2]
        end
        paths=realpath.(inputs)
        allunique(paths) || throw(ArgumentError("repeated checkpoint path"))
        history=stage7_pool_lineage(paths;context)
        write_stage6_toml(destination,Dict("checkpoints"=>paths,"history"=>history,
            "cross_pool"=>stage7_structure_summary(history)))
        return 0
    end
    length(args)>=4 || throw(ArgumentError(
        "usage: run_stage7_model_library.jl (lineage OUTPUT CHECKPOINT... [--base-library DIR] | run CHECKPOINT STAGED OUTPUT | reevaluate CHECKPOINT LIBRARY OUTPUT) "*
        "[--attempt-budget N] [--reevaluation-budget N] [--reevaluation-workers N] [--base-library DIR] "*
        "[--l5-backend off|auto|local|hpc] [--l5-fidelity 1|2|3] [--l5-budget-s N] [--l5-max-candidates N] [--l5-sol-sampling FILE] [--resume-reeval] [--max-batches N]"))
    command,checkpoint,input,output=args[1:4]
    resume_reeval="--resume-reeval" in args[5:end]
    tail=filter(!=("--resume-reeval"),args[5:end])
    args=[args[1:4];reduce(vcat,[startswith(arg,"--l5-") && occursin('=',arg) ? split(arg,'=';limit=2) : [arg] for arg in tail];init=String[])]
    options=Dict{String,String}()
    iseven(length(args)-4) || throw(ArgumentError("options require values"))
    for i in 5:2:length(args)
        key=args[i]
        key in ("--attempt-budget","--reevaluation-budget","--reevaluation-workers","--base-library","--max-batches","--l5-backend","--l5-fidelity","--l5-budget-s","--l5-max-candidates","--l5-sol-sampling") && !haskey(options,key) ||
            throw(ArgumentError("unknown or duplicate option $key"))
        options[key]=args[i+1]
    end
    reevaluation_budget=parse(Int,get(options,"--reevaluation-budget","24"))
    reevaluation_workers=parse(Int,get(options,"--reevaluation-workers","1"))
    if command=="run"
        result=run_stage7_model_library(checkpoint,input,output;
            attempt_budget=parse(Int,get(options,"--attempt-budget","8")),reevaluation_budget,reevaluation_workers,
            base_library=get(options,"--base-library",nothing),l5_backend=get(options,"--l5-backend","off"),
            l5_sol_sampling=get(options,"--l5-sol-sampling",nothing),
            l5_fidelity=parse(Int,get(options,"--l5-fidelity","1")),
            l5_budget_s=parse(Float64,get(options,"--l5-budget-s","45")),
            l5_max_candidates=parse(Int,get(options,"--l5-max-candidates","8")))
        println("Report ",joinpath(output,"report.md"))
        return result.result!==nothing && result.result["status"]=="complete" ? 0 : 1
    elseif command=="reevaluate"
        result=stage7_reevaluate(checkpoint,input,output;reevaluation_budget,reevaluation_workers,resume=resume_reeval,
            max_batches=parse(Int,get(options,"--max-batches",string(typemax(Int)))))
        println("Report ",joinpath(output,"reevaluation.toml"))
        return result["status"]=="complete" ? 0 : 1
    end
    throw(ArgumentError("unknown Stage 7 command $command"))
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && exit(stage7_main(ARGS))
