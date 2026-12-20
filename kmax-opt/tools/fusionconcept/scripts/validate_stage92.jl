using FusionConceptStage01: concept_candidate_engineering_screens, finite_concept_value, unresolved_engineering_inputs
include("run_stage7_model_library.jl")
include("validate_stage9.jl")

function stage92_complete_support(row)
    support=get(row,"support",[])
    !isempty(support) && length(support)==length(get(row,"support_plan",[])) &&
        all(s->s["status"]=="computed",support)
end

function stage92_sol_repairs(records)
    pairs=Dict{String,Any}[]
    for row in values(records)
        row["operation"]=="improve_sol_detachment" || continue
        parent=records[only(row["parents"])]
        nominal=map((parent,row)) do r
            support=get(r,"support",[])
            isempty(support) && return Dict()
            first(support)["status"]=="computed" ? get(first(support),"sol",Dict()) : Dict()
        end
        before,after=nominal
        all(s->all(k->finite_concept_value(get(s,k,nothing)),("target_temperature_K","radiated_fraction")),nominal) || continue
        push!(pairs,Dict("parent"=>parent["id"],"child"=>row["id"],
            "temperature_before_K"=>before["target_temperature_K"],"temperature_after_K"=>after["target_temperature_K"],
            "radiated_fraction_before"=>before["radiated_fraction"],"radiated_fraction_after"=>after["radiated_fraction"]))
    end
    sort!(pairs;by=r->r["child"])
end

function validate_stage92_preflight(directory,output)
    ispath(output) && throw(ArgumentError("choose a new Stage 9.2 preflight audit output"))
    read_report(path...)=TOML.parsefile(joinpath(directory,path...))
    initial_dir=joinpath(directory,"initial")
    resumed_dir=joinpath(directory,"resumed")
    initial=stage7_checkpoint(initial_dir)
    resumed=stage7_checkpoint(resumed_dir)
    timing=read_report("termination.toml")
    admission=read_report("admission","admission.toml")
    replay=read_report("resumed","reevaluation.toml")
    requests=read_report("admission","requests.toml")["requests"]
    queue=read_report("admission","verification_queue.toml")["gaps"]
    route(row)=row["replenishment_route"]
    external=filter(r->route(r)=="hifi_external_only",requests)
    library=joinpath(@__DIR__,"..","models","library")
    official,original_requests=with_registry_context(RegistryContext()) do
        load_model_library!(library)
        model_library_fingerprint(loaded_model_cards()),
            model_request_record.(model_contract_requests(initial_dir;attempt_budget=admission["attempt_budget"]))
    end
    derived=with_registry_context(RegistryContext()) do
        load_model_library!(joinpath(directory,"admission","library"))
        model_library_fingerprint(loaded_model_cards())
    end
    records=Dict(row["id"]=>row for row in resumed.records)
    designs=Dict(id=>TOML.parsefile(discovery_checkpoint_file(resumed_dir,id,"proposal.toml"))["concept"] for id in resumed.ids)
    physical_design(d)=merge(d,Dict("case"=>filter(p->first(p)!="id",d["case"])))
    distinct=Set(discovery_contract_digest(physical_design(d)) for d in values(designs))
    supports=[s for row in resumed.records for s in get(row,"support",[]) if s["status"]=="computed"]
    balance=maximum((s["relative_conservation_defect"] for s in supports);init=0.0)
    viable=filter(row->row["bucket"]!="hard_reject",resumed.records)
    missing_screens=String[]
    for row in viable
        id=row["id"]
        if !stage92_complete_support(row)
            push!(missing_screens,"$id/incomplete_supports")
            continue
        end
        checks=get(row,"support_constraints",[])
        for screen in concept_candidate_engineering_screens(designs[id])
            length(checks)==length(row["support"]) &&
                all(s->finite_concept_value(get(get(s,screen,Dict()),"worst_value",nothing)),checks) ||
                push!(missing_screens,"$id/$screen")
        end
    end
    computed=Set(row["id"] for row in viable if stage92_complete_support(row))
    pulse_ids=Dict("frozen_flux"=>String[],"coaxial_circuit"=>String[])
    for id in sort!(collect(computed))
        spec=get(designs[id],"radial_dynamics",nothing)
        spec===nothing && continue
        all(s->stage9_complete_pulse(s) && stage91_strong_pulse(s,spec),records[id]["support"]) || continue
        circuit=haskey(spec,"coaxial_circuit")
        (circuit || get(spec,"frozen_axial_flux",false)) && push!(pulse_ids[circuit ? "coaxial_circuit" : "frozen_flux"],id)
    end
    current_free(d)=d["geometry"]["metric"]=="toroidal" && iszero(get(d["geometry"],"plasma_current_A",0))
    vacuum=filter(id->current_free(designs[id]),resumed.ids)
    vacuum_computed=filter(in(computed),vacuum)
    vacuum_deferred=filter(vacuum) do id
        row=records[id]
        row["bucket"]=="hard_reject" && get(get(row,"candidate_failure",Dict()),"phase","")=="assembly" &&
            any(gap->first(gap)=="vacuum_open_field_connection",unresolved_engineering_inputs(designs[id]))
    end
    vacuum_rejections=Dict(id=>get(records[id],"candidate_failure",Dict("hard_reasons"=>records[id]["hard_reasons"]))
        for id in vacuum if records[id]["bucket"]=="hard_reject")
    advanced=filter(id->id in computed && haskey(designs[id],"fuel_mixture"),resumed.ids)
    dd=filter(resumed.ids) do id
        id in computed && length(records[id]["support"])==7 &&
            "dd_neutron" in get(get(designs[id],"fuel_mixture",Dict()),"channels",[]) &&
            get(get(designs[id]["geometry"],"neutron_transport",Dict()),"reaction_channel","")=="dd_neutron"
    end
    summary=stage6_summary(resumed.records,resumed.mission)
    summary_keys=("frontier_A","frontier_B","niche_elites","niche_originals","structural_edit_fraction",
        "unique_original_archived_structures","explicit_hybrids")
    niches=summary["niche_elites"]
    function constraint_family(row)
        topology=get(row,"topology",String[])
        family=isempty(topology) ? "unassembled" : join(topology,"/")
        if startswith(family,"toroidal/")
            family*=current_free(designs[row["id"]]) ? "/current_free" : "/inductive"
        end
        family
    end
    families=Set(constraint_family(records[id]) for ids in values(niches) for id in ids)
    outcomes=Dict{String,Any}()
    for row in resumed.records
        family=constraint_family(row)
        stats=get!(outcomes,family,Dict{String,Any}("total"=>0,"passed"=>0))
        stats["total"]+=1
        isempty(row["hard_reasons"]) || continue
        stats["passed"]+=1
        gain=get(get(row,"gains",Dict()),"Q_sci_lower",nothing)
        finite_concept_value(gain) && (stats["best_Q_sci_lower"]=max(get(stats,"best_Q_sci_lower",-Inf),gain))
    end
    pairs=stage92_sol_repairs(records)
    cooled=filter(r->r["temperature_after_K"]<r["temperature_before_K"] &&
        r["radiated_fraction_after"]>r["radiated_fraction_before"],pairs)
    frontiers=sort!(union(summary["frontier_A"],summary["frontier_B"]))
    exported=sort!([first(splitext(name)) for name in readdir(joinpath(directory,"hifi")) if endswith(name,".toml")])
    complete_exports=!isempty(frontiers) && frontiers==exported && all(frontiers) do id
        row=read_report("hifi",id*".toml")
        row["candidate_id"]==id && row["complete_inputs"]===true && row["full_physics_verified_net_gain"]===false
    end
    checks=Dict(
        "strict_task_and_official_library"=>initial.mission["require_engineering_bounds"]===resumed.mission["require_engineering_bounds"]===true &&
            initial.fingerprint==official,
        "completed_distinct_candidates"=>60<=length(resumed.ids)<=80 && length(resumed.ids)==length(distinct)==resumed.mission["budget"],
        "summary_matches_assessments"=>all(key->summary[key]==resumed.summary[key],summary_keys),
        "wall_clock_and_no_crashes"=>0<timing["wall_s"]<=1500 && timing["initial_exit"] in (0,1) && timing["resume_exit"]==0,
        "structure_and_niches"=>summary["structural_edit_fraction"]>=0.35 && length(families)>=4 &&
            summary["unique_original_archived_structures"]>=4 && length(summary["niche_originals"])>=3,
        "hybrids_passed_hard_gates"=>summary["explicit_hybrids"]["passed_hard_gates"]>=2,
        "paired_sol_cooling_and_radiation"=>!isempty(cooled),
        "cross_principle_preflight_coverage"=>all(!isempty,values(pulse_ids)) && !isempty(advanced) &&
            !isempty(dd) && any(id->!haskey(designs[id]["sol_two_zone"],"vacuum_open_connection"),vacuum_computed),
        "card_request_routes"=>requests==original_requests && queue==external && !isempty(external) &&
            any(r->route(r)=="card_replaceable",requests),
        "admission_targeted_replay_and_resume"=>admission["accepted_count"]>0 && replay["reevaluated_count"]>0 &&
            replay["status"]=="complete" && replay["source_receipts_unchanged"]===true &&
            replay["model_library_fingerprint_before"]==initial.fingerprint &&
            replay["model_library_fingerprint_after"]==admission["model_library_fingerprint"]==resumed.fingerprint==derived &&
            replay["reevaluated_count"]+replay["reused_count"]==length(initial.ids) &&
            0<length(initial.ids)<length(resumed.ids) && initial.ids==first(resumed.ids,length(initial.ids)),
        "conservation"=>!isempty(supports) && balance<1e-6,
        "no_engineering_bypass"=>isempty(missing_screens),"complete_exports"=>complete_exports,
        "full_physics_verified_net_gain_false"=>all(r->r["full_physics_verified_net_gain"]===false,resumed.records))
    passed=all(values(checks))
    write_stage6_toml(output,Dict("preflight_passed"=>passed,"checks"=>checks,"wall_s"=>timing["wall_s"],
        "count"=>length(resumed.ids),"computed_support_count"=>length(supports),"max_conservation"=>balance,
        "structural_edit_count"=>summary["structural_edits"],"nonseed_count"=>summary["nonseed_evaluations"],
        "structural_edit_fraction"=>summary["structural_edit_fraction"],"niche_count"=>length(niches),
        "niche_families"=>sort!(collect(families)),"original_archived"=>summary["unique_original_archived_structures"],
        "topology_outcomes"=>outcomes,"hybrids"=>summary["explicit_hybrids"],
        "frontier_A"=>summary["frontier_A"],"frontier_B"=>summary["frontier_B"],
        "pulses"=>pulse_ids,"advanced_fuel_computed"=>advanced,"dd_computed"=>dd,"current_free_computed"=>vacuum_computed,
        "current_free_awaiting_field_evidence"=>vacuum_deferred,"current_free_rejections"=>vacuum_rejections,
        "missing_engineering_screens"=>missing_screens,
        "sol_repairs"=>pairs,"sol_repairs_cooled_and_radiated"=>length(cooled),"frontier_exports"=>exported))
    for key in sort!(collect(keys(checks)))
        println(checks[key] ? "PASS " : "INCOMPLETE ",key)
    end
    passed ? 0 : 1
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==2 || throw(ArgumentError("usage: validate_stage92.jl PREFLIGHT_DIRECTORY AUDIT_TOML"))
    exit(validate_stage92_preflight(ARGS...))
end
