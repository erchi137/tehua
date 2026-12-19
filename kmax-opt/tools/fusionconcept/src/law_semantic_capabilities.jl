function _semantic_row_uncertainty_bounded(row)
    bound_status=("bounded","exact","analytic_identity")
    uncertainty=get(row,"uncertainty",nothing)
    uncertainty isa AbstractString && !(lowercase(strip(uncertainty)) in ("","unknown","not_evaluated")) ||
        return false
    error=get(row,"model_error",nothing)
    error===nothing && return lowercase(strip(uncertainty)) in bound_status
    error isa AbstractDict && get(error,"status","unknown") in bound_status
end

"""Keep the observed response, time coverage and stability decision distinct."""
function stability_window_decision(request,observation)
    request isa AbstractDict || return Dict{String,Any}("status"=>"not_applicable","decision"=>"not_requested")
    decision=Dict{String,Any}("status"=>"computed","decision"=>"met",
        "scope"=>"linearized perturbations of the declared model over the measured interval")
    for name in ("equilibrium","window")
        get(request,name,false)===true || continue
        row=get(observation,name,Dict())
        rate=get(row,"growth_rate_s",nothing)
        resolved=get(row,"status","")=="computed" && rate isa Real && !(rate isa Bool) && isfinite(rate)
        if name=="window"
            observed=get(row,"duration_s",nothing)
            requested=get(request,"duration_s",observed)
            amp=get(row,"amplification",nothing)
            resolved=resolved && all(v->v isa Real && !(v isa Bool) && isfinite(v) && v>0,(requested,observed,amp)) &&
                isapprox(observed,requested;rtol=1e-12,atol=0) &&
                isapprox(log(amp),rate*observed;rtol=1e-10,atol=64eps())
            decision["requested_duration_s"]=something(requested,"unknown")
            decision["observed_duration_s"]=something(observed,"unknown")
            resolved && (decision["amplification"]=amp)
            if resolved && haskey(row,"dominant_direction")
                decision["dominant_direction"]=row["dominant_direction"]
            end
        end
        if !resolved
            decision["status"]="incomplete"
            decision["decision"]="unknown"
            decision[name]="unknown"
            continue
        end
        decision[name*"_growth_rate_s"]=rate
        decision[name]=rate>0 ? "growing" : rate<0 ? "decaying" : "neutral"
        rate>0 && decision["decision"]!="unknown" && (decision["decision"]="not_met")
    end
    decision
end

"""Separate representation, generation, computation, and full evaluation evidence."""
function semantic_evaluation_capabilities(compilation::SemanticCompilation,balances_ok::Bool,
                                          constraints,stability_status,energy,material,cycle,objectives,feedback;
                                          initial_rate_known::Bool=true,applicability=Dict{String,Any}(),
                                          stability_evidence=Dict{String,Any}())
    gaps=String[]
    initial_rate_known || push!(gaps,"initial evaluation rate provenance is unknown")
    balances_ok || push!(gaps,"declared inventory or relation balance is incomplete")
    energy["status"]=="computed" || push!(gaps,"system energy accounting is incomplete")
    material["status"] in ("computed","not_applicable") || push!(gaps,"material inventory or boundary accounting is incomplete")
    get(get(energy,"contribution_requirements",Dict()),"status","")=="computed" || push!(gaps,"required component energy contributions are not established")
    get(get(energy,"useful_boundary",Dict()),"status","")=="computed" || push!(gaps,"useful output and loss boundary uses are unknown")
    constraints["status"] in ("computed","not_met","borderline") || push!(gaps,"required engineering metrics or limit basis unknown")
    task=compilation.model.physical_task
    stability_required=stability_status!="not_applicable"
    stability_ok=!stability_required || (stability_status=="computed" && get(stability_evidence,"status","")=="computed")
    growing=get(stability_evidence,"decision","")=="not_met"
    stability_ok || push!(gaps,"requested full-state stability evidence is missing or incomplete")
    contract=get(compilation.model.physical_task,"system_energy_contract",nothing)
    gain_definitions=contract isa AbstractDict ? get(contract,"gains",nothing) : nothing
    fusion=system_uses_fusion_q(task)
    q=get(energy,"fusion_q",Dict())
    if fusion
        get(q,"status","")=="computed" || push!(gaps,String(get(q,"reason","fusion Q is unavailable")))
    else
        gain_definitions isa AbstractVector && !isempty(gain_definitions) || push!(gaps,"no defined energy gain task")
    end
    if !fusion && energy["status"]=="computed" && gain_definitions isa AbstractVector && !isempty(gain_definitions)
        all(g->get(g,"status","")=="computed",values(energy["gains"])) || push!(gaps,"energy gain denominator is undefined")
    end
    objectives["status"] in ("computed","not_met","borderline") ||
        push!(gaps,"required physical objective decision is not evaluated")
    if !fusion && energy["status"]=="computed" && get(energy,"inventory_depletion_J",nothing) isa Real
        depletion=energy["inventory_depletion_J"]
        resolution=1e-3*max(abs(energy["initial_inventory_J"]),abs(energy["final_inventory_J"]),1e-12)
        coverage=any(get(o,"required",false) && get(o,"metric","") in ("inventory_adjusted_useful_net","cycle_net") &&
            get(o,"status","") in ("met","not_met","borderline") for o in values(objectives["objectives"]))
        depletion>resolution && !coverage && push!(gaps,"depleted inventories are not covered by a required adjusted-net or actual-cycle objective")
    end
    isempty(feedback["unknown"]) || push!(gaps,"one or more required failure-attribution inputs are unknown")
    cycle_requirement=system_cycle_requirement(task)
    cycle_requirement==:invalid && push!(gaps,"cycle requirement declaration is malformed")
    cycle_requirement==:conflict && push!(gaps,"cycle applicability conflicts with a declared cycle task or objective")
    cycle_requirement==:required && get(cycle,"status","")!="computed" &&
        push!(gaps,"requested repeat cycle has not been demonstrated")
    applicability_status=String(get(applicability,"status","unknown"))
    applicability_status=="within_executable_declared_domains" || push!(gaps,"actual closure applicability is unknown or incomplete")
    selected=Any[]
    for key in ("processes","computed_processes","algebraic_relations","residual_relations")
        append!(selected,collect(values(get(compilation.source_map,key,Dict()))))
    end
    bounded=count(_semantic_row_uncertainty_bounded,selected)
    physical=get(applicability,"registered_physical_constraints",Dict())
    physical_bounded=all(r->get(r,"uncertainty_status","unknown")=="bounded",values(physical))
    uncertainty_ok=bounded>0 && bounded==length(selected) && physical_bounded
    uncertainty_status=uncertainty_ok ? "bounded" : bounded>0 ? "partial" : "unknown"
    scope=get(task,"scope",nothing);missing_physics=get(task,"missing_physics",nothing)
    assumptions_ok=scope isa AbstractString && !isempty(strip(scope)) && missing_physics isa AbstractVector &&
        all(x->x isa AbstractString && !isempty(strip(x)),missing_physics)
    assumptions_ok || push!(gaps,"declared assumptions or missing physics are unavailable")
    for cause in get(feedback,"causes",Any[])
        get(cause,"kind","")=="physical_objective_not_met" && !haskey(cause,"editable_processes") &&
            push!(gaps,"a failed objective has no editable physical attribution")
    end
    gains=get(energy,"gains",Dict())
    evidence=Dict{String,Any}(
        "provenance"=>initial_rate_known,
        "account_coverage"=>(balances_ok && get(get(energy,"contribution_requirements",Dict()),"status","")=="computed"),
        "boundary_ownership"=>(get(energy,"status","")=="computed"),
        "material"=>(get(material,"status","") in ("computed","not_applicable")),
        "gain_and_net"=>(get(get(energy,"useful_boundary",Dict()),"status","")=="computed" &&
            (fusion ? get(q,"status","")=="computed" : gain_definitions isa AbstractVector && !isempty(gain_definitions) &&
             !isempty(gains) && all(get(g,"status","")=="computed" for g in values(gains)))),
        "engineering"=>(get(constraints,"status","") in ("computed","not_met","borderline")),
        "stability"=>stability_ok,
        "stability_status"=>(stability_required ? stability_status : "not_applicable"),
        "applicability"=>(applicability_status=="within_executable_declared_domains"),
        "objectives"=>(get(objectives,"status","") in ("computed","not_met","borderline")),
        "attribution"=>system_failure_attribution_complete(feedback),
        "cycle"=>(cycle_requirement==:not_requested || (cycle_requirement==:required && get(cycle,"status","")=="computed")),
        "assumptions_uncertainty"=>assumptions_ok)
    decision=system_declared_task_decision(evidence;constraint_status=String(get(constraints,"status","")),
        objective_status=String(get(objectives,"status","")),physical_failure=(growing || get(feedback,"classification","")=="physical_not_met"),extra_gaps=gaps)
    uncertainty_ok || push!(decision["gaps"],"one or more model or constraint uncertainty bounds are unavailable")
    decision["checked_evidence"]["uncertainty_bounds"]=uncertainty_ok
    # An unresolved Q alone may leave an otherwise accounted candidate useful
    # for coverage-driven exploration. It cannot enter trusted comparison.
    auxiliary_objectives=[id for (id,row) in objectives["objectives"] if id!=FUSION_Q_METRIC && row["required"]]
    auxiliary_manifest=get(task,"required_objectives",String[])
    exploration_ok=fusion && get(q,"status","") in ("unknown","undefined") &&
        get(get(energy,"useful_boundary",Dict()),"status","")=="computed" &&
        all(evidence[key]===true for key in ("provenance","account_coverage","boundary_ownership",
            "material","engineering","stability","applicability","cycle","assumptions_uncertainty")) &&
        auxiliary_manifest isa AbstractVector && Set(auxiliary_manifest)==Set(auxiliary_objectives) &&
        all(id->objectives["objectives"][id]["status"] in ("met","not_met","borderline"),auxiliary_objectives) &&
        all(==("required physical objectives are incomplete or unknown"),get(feedback,"unknown",Any[])) &&
        system_failure_attribution_complete(merge(feedback,Dict("unknown"=>String[])))
    edit_keys=[key for key in ("semantic_g2_basis_add","semantic_g3_rewire","semantic_generation") if haskey(compilation.report,key)]
    generation=isempty(edit_keys) ? Dict("status"=>"unknown","reason"=>"generation history is not established by a compiled input") :
        Dict("status"=>(balances_ok ? "structural_edit_executed_and_computed" : "structural_edit_declared_without_execution_evidence"),"evidence_keys"=>edit_keys)
    Dict{String,Any}(
        "candidate_id"=>compilation.candidate.id,
        "stability_status"=>stability_status,"perturbation_stability"=>stability_evidence,
        "representation"=>Dict("status"=>"compiled","scope"=>"this declared model and assembled graph"),
        "generation"=>generation,
        "computation"=>Dict("status"=>(balances_ok ? "trajectory_and_declared_balances_computed" : "incomplete")),
        "full_evaluation"=>Dict("status"=>decision["status"],"gaps"=>decision["gaps"],"checked_evidence"=>decision["checked_evidence"]),
        "uncertainty_status"=>uncertainty_status,"uncertainty_ok"=>uncertainty_ok,
        "fusion_exploration_ready"=>exploration_ok,
        "result_status"=>decision["result_status"],"model_applicability_status"=>applicability_status,
        "scope"=>"candidate-specific declared model and task; computation or stage acceptance is not device feasibility")
end
