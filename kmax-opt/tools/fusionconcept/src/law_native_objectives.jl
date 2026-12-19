"""Read one task's native objectives and failure-attribution declarations."""
function native_objective_task(candidate::Candidate)
    tasks=[op.metadata["native_objective_task"] for op in values(candidate.operators) if haskey(op.metadata,"native_objective_task")]
    length(tasks)<=1 || throw(ArgumentError("multiple native objective tasks"))
    isempty(tasks) && return Dict{String,Any}()
    only(tasks) isa AbstractDict || throw(ArgumentError("native objective task must be a table"))
    require_system_search_metric(only(tasks))
    only(tasks)
end

function native_fusion_q(candidate,report,energy,samples;initial_rate_known)
    task=native_objective_task(candidate)
    boundaries=get(energy,"boundaries",Dict())
    uses=get(energy,"boundary_uses",nothing)
    resources=Dict("status"=>(initial_rate_known ? "computed" : "incomplete"),
        "energy_inventories"=>Dict(id=>row["initial_J"] for (id,row) in get(energy,"inventories",Dict())),
        "initial_state"=>Dict(block.operator_id=>collect(view(first(samples).y,block.value_range))
            for block in first(samples).state_index.blocks))
    function meter(contract,drives)
        native=native_system_energy_contract(candidate)
        regions=Set(_q_ids(contract,"regions"))
        owners=get(native,"inventory_regions",nothing)
        owners isa AbstractDict && Set(keys(owners))==Set(keys(energy["inventories"])) && all(_q_basis,values(owners)) ||
            throw(ArgumentError("native energy inventories require complete region ownership for the Q cut"))
        rows=Dict{String,Any}[]
        outflows=Dict{String,Any}[]
        direct=Set{String}()
        exchanges=Dict{String,Vector{Any}}()
        terms=energy["actual_contributions"]
        for item in native["contributions"]
            id=item["inventory"];kind=item["kind"]
            if kind=="boundary" && owners[id] in regions
                bid=item["boundary_id"]
                output=boundaries[bid]["energy_output_J"]
                output>0 && push!(outflows,Dict("kind"=>"external_boundary","boundary"=>bid,
                    "inside_store"=>id,"role"=>uses[bid],"output_J"=>output))
                if uses[bid] ∉ ("input","bidirectional_useful","bidirectional_loss")
                    boundaries[bid]["energy_input_J"]>0 &&
                        throw(ArgumentError("unclassified native inward energy at measured boundary $bid"))
                    continue
                end
                push!(direct,bid)
                push!(rows,Dict("kind"=>"external_boundary","boundary"=>bid,"receiving_store"=>id,
                    "processes"=>[item["process"]],"input_J"=>boundaries[bid]["energy_input_J"]))
            elseif kind in ("internal_exchange","numerical_exchange")
                push!(get!(exchanges,item["process"],Any[]),item)
            end
        end
        direct==Set(drives) || throw(ArgumentError("native direct drive ports do not match the selected cut"))
        for (pid,items) in exchanges
            local_items=filter(x->owners[x["inventory"]] in regions,items)
            isempty(local_items) || length(local_items)==length(items) || begin
                length(local_items)==1 && length(items)==2 && first(items)["kind"]=="internal_exchange" ||
                    throw(ArgumentError("native cross-region exchange $pid lacks an unambiguous physical cut"))
                any(haskey(get(get(report,section,Dict()),"inventories",Dict()),item["inventory"])
                    for section in ("spatial_energy_inventories","pointwise_energy_inventories") for item in items) &&
                    throw(ArgumentError("native spatial exchange $pid lacks resolved per-cell crossing direction"))
                term=only(local_items);id=term["inventory"]
                rates=terms[id*"|"*term["term"]]["rates_W"]
                totals=Dict("input"=>0.0,"output"=>0.0)
                for (rate,before,after) in zip(rates,samples,samples[2:end])
                    accumulate_boundary_parts!(totals,[rate],after.time-before.time)
                end
                push!(rows,Dict("kind"=>"cross_region_exchange","receiving_store"=>id,
                    "processes"=>[pid],"input_J"=>totals["input"],"output_J"=>totals["output"]))
                totals["output"]>0 && push!(outflows,Dict("kind"=>"cross_region_exchange","process"=>pid,
                    "inside_store"=>id,"role"=>"cross_region_transfer","output_J"=>totals["output"]))
            end
        end
        Dict("regions"=>sort!(collect(regions)),"contributions"=>rows,"outflows"=>outflows)
    end
    model_evidence=Dict("applicability"=>get(report,"model_applicability",Dict()),
        "assumptions"=>get(task,"model_assumptions",Any[]),"uncertainty"=>get(task,"uncertainty_status","unknown"))
    system_fusion_q(task,energy,boundaries,uses,samples,
        ()->native_fusion_reactions(candidate,energy,get(energy,"reaction_accounts",Dict()),get(task,"fusion_q",Dict())),meter;
        initial_resources=resources,model_evidence)
end

"""Apply the shared cycle core to actual native boundary power samples."""
function native_cycle_assessment(candidate::Candidate,samples::AbstractVector{<:Evaluation},energy::AbstractDict;
                                 initial_rate_known::Bool=true)
    task=get(native_objective_task(candidate),"cycle_evaluation",nothing)
    traces=Tuple{String,String,Float64}[]
    for op in values(candidate.operators)
        op.kind==:ast && haskey(op.ast,op.root) || continue
        push!(traces,(op.id,op.root,parse_si_unit(op.ast[op.root].unit).scale))
    end
    sort!(traces;by=x->(x[1],x[2]))
    function interval(segment)
        source=get(energy,"boundary_series",nothing);full=get(energy,"boundaries",nothing)
        source isa AbstractDict && full isa AbstractDict && Set(keys(source))==Set(keys(full)) || throw(ArgumentError("native boundary power provenance is incomplete"))
        widths=diff(Float64[s.time for s in segment]);all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("native cycle interval is invalid"))
        records=Dict{String,Any}()
        for (id,base) in full
            rows=source[id];rows isa AbstractVector || throw(ArgumentError("native boundary series is invalid"))
            incoming=0.0;outgoing=0.0
            for k in eachindex(widths)
                time=segment[k+1].time;matching=filter(x->x isa AbstractDict && haskey(x,"time_s") &&
                    abs(Float64(x["time_s"])-time)<=64eps(Float64)*max(abs(time),1.0),rows)
                length(matching)==1 || throw(ArgumentError("native cycle boundary sample is missing or ambiguous"))
                parts=Float64.(only(matching)["signed_into_power_W_parts"]);all(isfinite,parts) || throw(ArgumentError("native cycle boundary power is nonfinite"))
                incoming+=sum(max(x,0.0) for x in parts)*widths[k];outgoing+=sum(max(-x,0.0) for x in parts)*widths[k]
            end
            records[String(id)]=Dict{String,Any}("status"=>"computed","energy_input_J"=>incoming,"energy_output_J"=>outgoing,
                "category"=>String(get(base,"category","")),"domain"=>String(get(base,"domain",get(base,"category",""))))
        end
        ledger=Dict{String,Any}("status"=>"computed","boundaries"=>records)
        ledger,system_useful_boundary_summary("computed",records,get(energy,"boundary_uses",nothing))
    end
    function inventory_delta(i,j)
        series=get(energy,"cycle_inventory_samples_J",Dict())
        Dict(group=>v[j]-v[i] for (group,v) in series)
    end
    system_cycle_assessment(task,samples,energy,traces,interval;initial_rate_known,inventory_delta)
end

"""Apply the common objective and failure core to native computed evidence."""
function native_objectives_and_feedback(candidate::Candidate,native::AbstractDict)
    task=native_objective_task(candidate)
    energy=get(native,"system_energy",Dict{String,Any}("status"=>"incomplete"))
    boundary=Dict{String,Any}("boundaries"=>get(energy,"boundaries",Dict{String,Any}()))
    native_stability=get(native,"stability",Dict{String,Any}("status"=>"incomplete"))
    stability=get(native_stability,"kind","")=="multi" ? Dict{String,Any}(
        "equilibrium"=>_native_stability_branch(native_stability,"equilibrium"),
        "window"=>_native_stability_branch(native_stability,"dynamic_window")) :
        String(get(native_stability,"kind","dynamic_window"))=="equilibrium" ?
        Dict{String,Any}("equilibrium"=>native_stability) : Dict{String,Any}("window"=>native_stability)
    cycle=get(native,"cycle",Dict{String,Any}("status"=>"unknown"))
    constraints=get(native,"engineering_constraints",Dict{String,Any}("status"=>"incomplete","constraints"=>Dict{String,Any}()))
    haskey(constraints,"constraints") || (constraints=merge(Dict{String,Any}("constraints"=>Dict{String,Any}()),constraints))
    objectives=system_task_objectives(task,energy,boundary,stability,cycle)
    feedback=system_failure_feedback(constraints,boundary,energy,get(task,"failure_attribution_rules",Any[]);objectives)
    # A source decomposition explains only the observed admissible direction;
    # its conservative contribution must by itself establish the original
    # threshold failure before an editable source can be attached to feedback.
    attribution_stability=get(native_stability,"kind","")=="multi" ? _native_stability_branch(native_stability,"dynamic_window") : native_stability
    evidence=get(attribution_stability,"feasible_source_decomposition",nothing)
    witness=get(attribution_stability,"feasible_tangent_witness",nothing)
    if evidence isa AbstractDict && get(evidence,"status","")=="computed" &&
            witness isa AbstractDict && get(witness,"status","")=="verified_linearized_feasible_witness"
        duration=get(attribution_stability,"duration_s",nothing)
        source=get(evidence,"dominant_source_operator",nothing);port=get(evidence,"dominant_source_port",nothing)
        state=get(evidence,"state",nothing);eqid=get(evidence,"equation",nothing)
        linked=try
            haskey(candidate.operators,source) && haskey(candidate.operators,eqid) &&
                any(x->x.source_operator==source && x.source_port==port,
                    equation_source_leaves(candidate,candidate.operators[eqid],candidate.operators[eqid].root)) &&
                any(e->e.source.operator==state && e.source.port=="rate" && e.target.operator==eqid,candidate.connections)
        catch err
            (is_physical_input_error(err) || err isa KeyError) || rethrow()
            false
        end
        finals=filter(x->get(x,"operator",nothing)==state,get(witness,"final_state_participation",Any[]))
        for cause in feedback["causes"]
            linked && length(finals)==1 || continue
            id=get(cause,"constraint",nothing);row=get(constraints["constraints"],id,nothing)
            row isa AbstractDict && get(row,"value_kind","")=="verified_feasible_lower_bound" || continue
            limit=get(row,"threshold",nothing);input=get(evidence,"normalized_initial_differential_norm",nothing)
            contribution=get(evidence,"conservative_final_component_lower_bound",nothing)
            duration isa Real && limit isa Real && input isa Real && contribution isa Real || continue
            contribution<=get(only(finals),"normalized_magnitude",-Inf)*(1+1e-3) || continue
            factor=unit_conversion_factor(parse_si_unit(String(row["unit"])),parse_si_unit("1/s"))
            required=exp(Float64(limit)*factor*Float64(duration))*Float64(input)
            isfinite(required) && contribution>required || continue
            cause["editable_source"]=evidence["dominant_source_operator"]
            cause["source_equation"]=evidence["equation"]
            cause["source_state"]=evidence["state"]
            cause["source_contribution_lower_bound"]=contribution
            cause["source_contribution_scope"]=evidence["scope"]
            pop!(cause,"editable_cause",nothing)
        end
    end
    (objectives=objectives,feedback=feedback)
end

"""Establish a failed stability threshold from one actual full-DAE witness.

This proves only a failed upper limit. It does not compute the exact global
maximum, prove a stable result, or satisfy a separately required exact metric.
"""
function _native_stability_threshold_evidence(stability,constraints)
    get(stability,"status","")=="computed" && return Dict{String,Any}("status"=>"computed_full_metric")
    get(stability,"kind","")=="dynamic_window" || return Dict{String,Any}("status"=>"incomplete")
    witness=get(stability,"feasible_tangent_witness",nothing)
    witness isa AbstractDict && get(witness,"status","")=="verified_linearized_feasible_witness" ||
        return Dict{String,Any}("status"=>"incomplete")
    checks=get(witness,"directional_residual_checks",nothing);steps=get(stability,"step_amplification",nothing)
    checks isa AbstractVector && steps isa AbstractVector && !isempty(checks) && length(checks)==length(steps) &&
        all(c->c isa AbstractDict && get(c,"relative_residual",Inf) isa Real &&
            isfinite(c["relative_residual"]) && c["relative_residual"]<=1e-3,checks) ||
        return Dict{String,Any}("status"=>"incomplete")
    lower=get(witness,"growth_rate_lower_bound_s",nothing)
    lower isa Real && isfinite(lower) || return Dict{String,Any}("status"=>"incomplete")
    rows=[row for row in values(get(constraints,"constraints",Dict())) if row isa AbstractDict &&
        get(row,"required",false)===true && get(row,"source_kind","")=="stability" && get(row,"stability_kind","")=="dynamic_window"]
    isempty(rows) && return Dict{String,Any}("status"=>"incomplete")
    for row in rows
        get(row,"stability_kind","")=="dynamic_window" && get(row,"comparison","")=="<=" &&
            get(row,"aggregation","")=="scalar" && get(row,"status","")=="not_met" &&
            get(row,"value_kind","")=="verified_feasible_lower_bound" || return Dict{String,Any}("status"=>"incomplete")
        try
            factor=unit_conversion_factor(parse_si_unit("1/s"),parse_si_unit(String(row["unit"])))
            band=get(row,"critical_band",nothing);band=="default" && (band=nothing)
            tol=get(row,"computation_tolerance",nothing);tol=="default" && (tol=nothing)
            assessed=engineering_metric_assessment([lower],factor,Float64(row["threshold"]),"<=","scalar",String(row["threshold_basis"]);
                critical_band=band,computation_tolerance=tol)
            get(assessed,"status","")=="not_met" && isapprox(Float64(row["worst_value"]),Float64(assessed["worst_value"]);rtol=1e-9,atol=1e-12) ||
                return Dict{String,Any}("status"=>"incomplete")
        catch err
            (is_physical_input_error(err) || err isa KeyError) || rethrow()
            return Dict{String,Any}("status"=>"incomplete")
        end
    end
    Dict{String,Any}("status"=>"threshold_not_met_certified","growth_rate_lower_bound_s"=>Float64(lower),
        "exact_global_metric_status"=>"incomplete",
        "scope"=>"one actual state-bound-admissible direction checked against all full-state DAE residuals; sufficient for the declared upper-limit failure, not for a passing decision or an exact global maximum")
end

"""Expose bounded native task capability without inferring unmodeled physics."""
function native_evaluation_capabilities(candidate::Candidate,native::AbstractDict;initial_rate_known::Bool)
    task=native_objective_task(candidate);gaps=String[]
    initial_rate_known || push!(gaps,"initial evaluation rate provenance is unknown")
    applicability=get(get(native,"model_applicability",Dict()),"status","unknown")
    applicability=="within_executable_declared_domains" || push!(gaps,"physical closure applicability is unknown or incomplete")
    equations=get(native,"equations",Dict())
    equations_ok=!isempty(equations) && all(get(x,"status","")=="computed" for x in values(equations))
    equations_ok ||
        push!(gaps,"an assembled spatial balance is incomplete")
    pointwise=get(get(native,"pointwise_state_account",Dict()),"equations",Dict())
    pointwise_ok=all(get(x,"status","")=="computed" for x in values(pointwise))
    pointwise_ok || push!(gaps,"an assembled pointwise balance is incomplete")
    energy=get(native,"system_energy",Dict());get(energy,"status","")=="computed" || push!(gaps,"system energy accounting is incomplete")
    get(get(energy,"useful_boundary",Dict()),"status","")=="computed" || push!(gaps,"useful output and loss boundary uses are unknown")
    gains=get(energy,"gains",Dict())
    fusion=system_uses_fusion_q(task)
    q=get(energy,"fusion_q",Dict())
    gain_ok=fusion ? get(q,"status","")=="computed" : get(energy,"gain_definitions_status","")=="declared" &&
        !isempty(gains) && all(get(g,"status","")=="computed" for g in values(gains))
    gain_ok || push!(gaps,fusion ? String(get(q,"reason","fusion Q is unavailable")) : "defined energy gain is absent or undefined")
    constraints=get(native,"engineering_constraints",Dict());get(constraints,"status","") in ("computed","not_met","borderline") ||
        push!(gaps,"required engineering metrics or limit basis unknown")
    native_stability=get(native,"stability",Dict())
    stability_evidence=if get(native_stability,"kind","")=="multi"
        kinds=get(native_stability,"requested_kinds",Any[])
        parts=Dict(String(kind)=>_native_stability_threshold_evidence(_native_stability_branch(native_stability,String(kind)),constraints) for kind in kinds)
        complete=!isempty(parts) && all(get(x,"status","") in ("computed_full_metric","threshold_not_met_certified") for x in values(parts))
        Dict{String,Any}("status"=>(complete ? (any(get(x,"status","")=="threshold_not_met_certified" for x in values(parts)) ?
            "threshold_not_met_certified" : "computed_full_metric") : "incomplete"),"branches"=>parts)
    else
        _native_stability_threshold_evidence(native_stability,constraints)
    end
    stability_ok=get(stability_evidence,"status","") in ("computed_full_metric","threshold_not_met_certified")
    stability_ok || push!(gaps,"requested full-state stability is unavailable")
    objectives=get(native,"objectives",Dict());get(objectives,"status","") in ("computed","not_met","borderline") ||
        push!(gaps,"required physical objective decision is not evaluated")
    feedback=get(native,"failure_feedback",Dict());unknown=get(feedback,"unknown",["failure attribution is unavailable"])
    isempty(unknown) || push!(gaps,"one or more failure-attribution inputs are unknown")
    for cause in get(feedback,"causes",Any[])
        get(cause,"kind","")=="physical_objective_not_met" && !haskey(cause,"editable_processes") &&
            push!(gaps,"a failed objective has no editable physical attribution")
    end
    cycle_requirement=system_cycle_requirement(task)
    cycle_requirement==:invalid && push!(gaps,"cycle requirement declaration is malformed")
    cycle=get(native,"cycle",Dict())
    cycle_requirement==:required && get(cycle,"status","")!="computed" && push!(gaps,"requested actual repeat cycle is not established")
    cycle_requirement==:conflict && push!(gaps,"cycle applicability conflicts with a declared cycle task or objective")
    assumptions=get(task,"model_assumptions",nothing);uncertainty=get(task,"uncertainty_status",nothing)
    assumptions isa AbstractVector && !isempty(assumptions) && all(x->x isa AbstractString && !isempty(strip(x)) && lowercase(strip(x))!="unknown",assumptions) ||
        push!(gaps,"model assumptions are not declared")
    uncertainty isa AbstractString && !isempty(strip(uncertainty)) || push!(gaps,"uncertainty status is not declared")
    energy_ok=get(energy,"status","")=="computed"
    assumptions_ok=assumptions isa AbstractVector && !isempty(assumptions) &&
        all(x->x isa AbstractString && !isempty(strip(x)) && lowercase(strip(x))!="unknown",assumptions) &&
        uncertainty isa AbstractString && !isempty(strip(uncertainty))
    evidence=Dict{String,Any}(
        "provenance"=>initial_rate_known,
        "account_coverage"=>(equations_ok && pointwise_ok && energy_ok),
        "boundary_ownership"=>energy_ok,
        "material"=>energy_ok,
        "gain_and_net"=>(get(get(energy,"useful_boundary",Dict()),"status","")=="computed" && gain_ok),
        "engineering"=>(get(constraints,"status","") in ("computed","not_met","borderline")),
        "stability"=>stability_ok,
        "applicability"=>(applicability=="within_executable_declared_domains"),
        "objectives"=>(get(objectives,"status","") in ("computed","not_met","borderline")),
        "attribution"=>system_failure_attribution_complete(feedback),
        "cycle"=>(cycle_requirement==:not_requested || (cycle_requirement==:required && get(get(native,"cycle",Dict()),"status","")=="computed")),
        "assumptions_uncertainty"=>assumptions_ok)
    decision=system_declared_task_decision(evidence;constraint_status=String(get(constraints,"status","")),
        objective_status=String(get(objectives,"status","")),physical_failure=(get(feedback,"classification","")=="physical_not_met"),extra_gaps=gaps)
    status=decision["status"];result_status=decision["result_status"];gaps=decision["gaps"]
    constraint_definitions=Dict(String(id)=>Dict(k=>get(row,k,"unknown") for k in
        ("source","diagnostic","unit","threshold","comparison","threshold_basis","required","aggregation",
         "source_kind","stability_kind","critical_band","computation_tolerance"))
        for (id,row) in get(constraints,"constraints",Dict()))
    closure_definitions=sort!([Dict("operator"=>String(get(row,"operator","")),"node"=>String(get(row,"node","")),
        "formula"=>String(get(row,"formula","")),"contract_id"=>String(get(row,"contract_id","unknown")))
        for row in get(get(native,"model_applicability",Dict()),"checks",Any[])];
        by=x->(x["operator"],x["node"],x["formula"]))
    categories=get(energy,"boundary_categories",Dict())
    task_contract=Dict{String,Any}("objective_task"=>task,"constraint_definitions"=>constraint_definitions,
        "boundary_uses"=>get(energy,"boundary_uses","unknown"),"gain_definitions"=>get(energy,"gain_definitions",Any[]),
        "resource_identity_projection"=>get(energy,"resource_identity_projection","not_declared"),
        "fixed_resource_contract"=>get(energy,"fixed_resource_contract","not_declared"),
        "boundary_category_basis"=>Dict(String(k)=>get(v,"basis","unknown") for (k,v) in categories),
        "energy_scope"=>get(energy,"scope","unknown"),"closure_definitions"=>closure_definitions)
    Dict{String,Any}("candidate_id"=>candidate.id,"representation"=>Dict("status"=>"compiled"),
        "generation"=>Dict("status"=>"unknown","reason"=>"generation history is not established by a compiled input"),
        "computation"=>Dict("status"=>(equations_ok && pointwise_ok ? "trajectory_and_declared_balances_computed" : "incomplete")),
        "full_evaluation"=>Dict("status"=>status,"gaps"=>gaps,"checked_evidence"=>decision["checked_evidence"]),"result_status"=>result_status,
        "stability_evidence"=>stability_evidence,
        "model_applicability_status"=>String(applicability),
        "task_contract"=>task_contract,
        "uncertainty_status"=>(uncertainty isa AbstractString ? String(uncertainty) : "unknown"),
        "model_assumptions"=>(assumptions isa AbstractVector ? assumptions : String[]),
        "scope"=>"declared native model and task only; no physical device validation, future integration or cyclic net inferred")
end
