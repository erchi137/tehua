"""Return traceable failure causes only from declared limits and actual accounts.

The numerical thresholds and the designation of boundary roles belong to the
task, not to names of processes, candidates or devices. Missing evidence stays
unknown; a failure diagnosis is not a complete engineering assessment.
"""
function system_failure_attribution_complete(feedback::AbstractDict)
    unknown=get(feedback,"unknown",nothing)
    unknown isa AbstractVector && isempty(unknown) || return false
    for cause in get(feedback,"causes",Any[])
        cause isa AbstractDict || return false
        kind=String(get(cause,"kind",""))
        if kind=="engineering_limit_exceeded"
            source=get(cause,"editable_source",nothing)
            processes=get(cause,"editable_processes",nothing)
            ((source isa AbstractString && !isempty(strip(source))) ||
             (processes isa AbstractVector && !isempty(processes) && all(x->x isa AbstractString && !isempty(strip(x)),processes))) || return false
        elseif kind=="task_window_limit_exceeded"
            window=get(cause,"actual_window_s",nothing)
            window isa AbstractDict && get(window,"basis","")=="actual initial and final accepted samples" || return false
            a=get(window,"start",nothing);b=get(window,"end",nothing);d=get(window,"duration",nothing)
            conversion=try unit_conversion_factor(parse_si_unit("s"),parse_si_unit(String(get(cause,"unit","")))) catch err; err isa Union{ArgumentError,DimensionMismatch} || rethrow(); return false end
            actual=get(cause,"actual",nothing)
            all(x->x isa Real && isfinite(x),(a,b,d)) && b>a &&
                isapprox(b-a,d;rtol=16eps(Float64),atol=16eps(Float64)*max(abs(a),abs(b),1.0)) &&
                actual isa Real && isfinite(actual) && isapprox(actual,d*conversion;rtol=16eps(Float64),atol=16eps(Float64)*max(abs(actual),1.0)) &&
                get(cause,"editable_task","")=="trajectory_window" || return false
        elseif kind in ("physical_objective_not_met","energy_gain_objective_not_met","boundary_objective_not_met",
                         "finite_window_net_objective_not_met","driver_cost_too_high","loss_exceeds_release")
            processes=get(cause,"editable_processes",nothing);inventories=get(cause,"editable_inventories",nothing)
            ((processes isa AbstractVector && !isempty(processes) && all(x->x isa AbstractString && !isempty(strip(x)),processes)) ||
             (inventories isa AbstractDict && !isempty(inventories))) || return false
        end
    end
    true
end

"""Identify measured terms in a single inventory's endpoint balance when only boundaries exchange energy."""
function _single_inventory_boundary_budget(boundaries, energy)
    get(energy,"status","")=="computed" && get(boundaries,"status","")=="computed" || return nothing
    stores=get(energy,"inventories",Dict())
    stores isa AbstractDict && length(stores)==1 || return nothing
    all(k->get(energy,k,nothing) isa AbstractDict && isempty(energy[k]),("release_terms","internal_exchange")) || return nothing
    id,store=only(stores)
    initial=get(store,"initial_J",nothing); final=get(store,"final_J",nothing)
    valid(x)=x isa Real && !(x isa Bool) && isfinite(x)
    valid(initial) && valid(final) || return nothing
    terms=Dict{String,Any}()
    processes=String[]
    input=0.0; output=0.0
    for (boundary,record) in get(boundaries,"boundaries",Dict())
        haskey(record,"energy_input_J") || continue
        channels=get(record,"channels",Dict())
        get(record,"status","")=="computed" && Set(keys(channels))==Set([id]) || return nothing
        channel=channels[id]
        incoming=get(channel,"input",nothing); outgoing=get(channel,"output",nothing)
        get(channel,"quantity","")=="energy" && get(channel,"unit","")=="J" &&
            valid(incoming) && valid(outgoing) && min(incoming,outgoing)>=0 || return nothing
        incoming==get(record,"energy_input_J",nothing) && outgoing==get(record,"energy_output_J",nothing) || return nothing
        names=get(channel,"processes",nothing)
        names isa AbstractVector && !isempty(names) && all(n->n isa AbstractString && !isempty(n),names) || return nothing
        terms[boundary]=Dict("input_J"=>incoming,"output_J"=>outgoing,"processes"=>names)
        append!(processes,names)
        input+=incoming; output+=outgoing
    end
    isempty(terms) && return nothing
    # Resolve transfer differences relative to the transferred energy, with a roundoff
    # allowance for subtracting two large stored inventories.
    tolerance=1e-8*max(input,output,abs(final-initial)) + 32eps(Float64)*max(abs(initial),abs(final))
    for (key,measured) in (("external_input_J",input),("external_output_J",output))
        total=get(energy,key,nothing)
        valid(total) && abs(total-measured)<=tolerance || return nothing
    end
    abs((input-output)-(final-initial))<=tolerance || return nothing
    (inventory_id=id,initial_J=initial,final_J=final,boundaries=terms,processes=unique(processes))
end

function system_failure_feedback(constraints,boundaries,energy,rules;objectives=nothing)
    causes=Dict{String,Any}[]; unknown=String[]
    function editable_sources(processes)
        mapping=get(energy,"process_sources",nothing)
        mapping isa AbstractDict || return unique(String.(processes))
        result=String[]
        for process in processes
            rows=get(mapping,String(process),nothing)
            rows isa AbstractVector || continue
            append!(result,String[x for x in rows if x isa AbstractString && !isempty(strip(x))])
        end
        unique(result)
    end
    if constraints["status"]=="incomplete"
        push!(unknown,"required engineering constraint or its basis is incomplete")
    elseif constraints["status"]=="not_evaluated"
        push!(unknown,"required engineering constraints have not been evaluated")
    end
    for (id,c) in constraints["constraints"]
        get(c,"required",false) && get(c,"status","")=="not_met" || continue
        cause=Dict{String,Any}("kind"=>"engineering_limit_exceeded","constraint"=>id,
            "actual"=>c["worst_value"],"limit"=>c["threshold"],"unit"=>c["unit"],
            "comparison"=>c["comparison"],"basis"=>c["threshold_basis"])
        for field in ("value_kind","bound_scope","margin","margin_lower","time_s","worst_bound_time_s")
            haskey(c,field) && (cause[field]=c[field])
        end
        sourcekind=String(get(c,"source_kind","operator"))
        if sourcekind=="operator"
            cause["editable_source"]=c["source"]
        elseif sourcekind=="registered_physical_model"
            cause["editable_processes"]=sort!(unique(collect(values(c["observation_sources"]))))
        elseif sourcekind=="system_energy" && get(energy,"status","")=="computed"
            active=String[]
            for boundary in values(get(boundaries,"boundaries",Dict()))
                input=get(boundary,"energy_input_J",nothing);output=get(boundary,"energy_output_J",nothing)
                input isa Real && output isa Real && isfinite(input) && isfinite(output) && (input>0 || output>0) || continue
                append!(active,String.(get(boundary,"processes",String[])))
            end
            account=get(energy,"declared_electric_net",Dict())
            append!(active,String.(get(account,"driver_processes",String[])))
            cause["related_processes"]=unique(active);cause["editable_processes"]=editable_sources(active)
        elseif sourcekind=="window_duration" && get(c,"actual_window_s",nothing) isa AbstractDict
            cause["kind"]="task_window_limit_exceeded"
            cause["actual_window_s"]=c["actual_window_s"]
            cause["editable_task"]="trajectory_window"
            cause["action_scope"]="actual sampled task window; changing it can require a new physical solve and does not change the declared limit"
        else
            cause["editable_cause"]="unknown; the calculated window or stability metric has no verified editable causal attribution"
        end
        push!(causes,cause)
    end
    if objectives isa AbstractDict
        objectives["status"] in ("incomplete","not_evaluated") && push!(unknown,"required physical objectives are incomplete or unknown")
        for (id,o) in objectives["objectives"]
            get(o,"required",false) && get(o,"status","")=="not_met" || continue
            cause=Dict{String,Any}("kind"=>"physical_objective_not_met","objective"=>id,
                "metric"=>o["metric"],"actual"=>o["value"],"limit"=>o["threshold"],
                "unit"=>o["unit"],"comparison"=>o["comparison"],"basis"=>o["threshold_basis"])
            if o["metric"]==FUSION_Q_METRIC || (haskey(o,"gain_id") && haskey(get(energy,"gains",Dict()),o["gain_id"]))
                gain=o["metric"]==FUSION_Q_METRIC ? energy["fusion_q"] : energy["gains"][o["gain_id"]]
                ids=[get(gain,"numerator_boundaries",Any[]);get(gain,"denominator_boundaries",Any[])]
                append!(ids,get(gain,"drive_boundaries",Any[]))
                cause["related_boundaries"]=ids
                processes=String[]
                for b in ids;append!(processes,String.(get(boundaries["boundaries"][b],"processes",String[])));end
                append!(processes,String.(get(gain,"numerator_release_processes",String[])))
                append!(processes,String.(get(gain,"denominator_release_processes",String[])))
                append!(processes,String.(collect(keys(get(gain,"reactions",Dict())))))
                for path in get(gain,"drive_contributions",Any[])
                    append!(processes,String.(path["processes"]))
                end
                cause["related_processes"]=unique(processes);cause["editable_processes"]=editable_sources(processes)
                cause["kind"]="energy_gain_objective_not_met"
            elseif haskey(o,"boundary_id") && haskey(boundaries["boundaries"],o["boundary_id"])
                cause["related_boundaries"]=[o["boundary_id"]]
                processes=boundaries["boundaries"][o["boundary_id"]]["processes"]
                cause["related_processes"]=processes;cause["editable_processes"]=editable_sources(processes)
                cause["kind"]="boundary_objective_not_met"
            elseif o["metric"] in ("finite_window_external_net","finite_window_useful_net","inventory_adjusted_useful_net","net_electric_export") &&
                   get(energy,"status","")=="computed"
                active=String[];processes=String[]
                for (bid,b) in boundaries["boundaries"]
                    get(b,"status","")=="computed" || continue
                    input=get(b,"energy_input_J",nothing);output=get(b,"energy_output_J",nothing)
                    input isa Real && output isa Real && isfinite(input) && isfinite(output) || continue
                    (input>0 || output>0) || continue
                    push!(active,String(bid));append!(processes,String.(get(b,"processes",String[])))
                end
                depleted=Dict{String,Float64}()
                inventory_groups=get(energy,"inventory_groups",nothing)
                inventory_groups isa AbstractDict && all(x->x isa AbstractDict,values(inventory_groups)) ||
                    (inventory_groups=get(energy,"inventories",Dict()))
                for (iid,r) in inventory_groups
                    first=get(r,"initial_J",nothing);last=get(r,"final_J",nothing)
                    first isa Real && last isa Real && isfinite(first) && isfinite(last) && first>last || continue
                    depleted[String(iid)]=Float64(first-last)
                end
                cause["kind"]="finite_window_net_objective_not_met"
                cause["related_boundaries"]=active;cause["editable_inventories"]=depleted
                cause["external_input_J"]=get(energy,"external_input_J","unknown")
                cause["external_output_J"]=get(energy,"external_output_J","unknown")
                cause["inventory_depletion_J"]=get(energy,"inventory_depletion_J","unknown")
                if o["metric"]=="net_electric_export"
                    account=get(energy,"declared_electric_net",Dict())
                    get(account,"status","")=="computed" || throw(ArgumentError("electric-net failure lacks its actual detailed account"))
                    cause["electric_net_components"]=Dict(key=>account[key] for key in
                        ("converted_electric_output_J","external_electrical_input_J","external_thermal_input_J",
                         "external_mechanical_input_J","unrecovered_momentum_drag_loss_J","auxiliary_electric_load_J",
                         "reusable_inventory_recovery_input_J","reset_reconditioning_assumption_J"))
                    append!(processes,String.(get(account,"driver_processes",String[])))
                end
                cause["accounting_scope"]="actual boundary contributions and depleted inventories in the declared finite window; no cycle or single-cause inference"
                cause["related_processes"]=unique(processes);editable=editable_sources(processes)
                isempty(editable) || (cause["editable_processes"]=editable)
                isempty(editable) && (cause["editable_cause"]="unknown; actual editable boundary processes are unavailable")
            elseif o["metric"]=="final_inventory" && (budget=_single_inventory_boundary_budget(boundaries,energy))!==nothing
                cause["related_boundaries"]=sort!(collect(keys(budget.boundaries)))
                cause["related_processes"]=budget.processes
                editable=editable_sources(budget.processes)
                isempty(editable) || (cause["editable_processes"]=editable)
                cause["inventory_id"]=budget.inventory_id
                cause["initial_J"]=budget.initial_J
                cause["final_J"]=budget.final_J
                cause["measured_boundary_terms_J"]=budget.boundaries
                cause["accounting_scope"]="actual measured boundary terms reconstruct this single inventory's change; control effects require a counterfactual solve"
            else
                cause["editable_cause"]="unknown; objective alone does not identify a responsible process"
            end
            push!(causes,cause)
        end
    end
    energy["status"]=="computed" || push!(unknown,"complete declared energy account unavailable")
    rules isa AbstractVector || throw(ArgumentError("failure_attribution_rules must be a list"))
    for rule in rules
        rule isa AbstractDict || throw(ArgumentError("failure attribution rule must be a table"))
        id=String(get(rule,"id","")); kind=String(get(rule,"kind",""))
        basis=String(get(rule,"threshold_basis",""))
        !isempty(id) && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
            throw(ArgumentError("failure attribution requires rule id and threshold basis"))
        if kind=="driver_cost_ratio"
            input=String(get(rule,"input_boundary","")); output=String(get(rule,"output_boundary",""))
            limit=get(rule,"maximum_ratio",nothing)
            limit isa Real && !(limit isa Bool) && isfinite(limit) && limit>=0 || throw(ArgumentError("driver cost rule needs a finite nonnegative maximum_ratio"))
            if !haskey(boundaries["boundaries"],input) || !haskey(boundaries["boundaries"],output) ||
               boundaries["boundaries"][input]["status"]!="computed" || boundaries["boundaries"][output]["status"]!="computed" ||
               !haskey(boundaries["boundaries"][input],"energy_input_J") || !haskey(boundaries["boundaries"][output],"energy_output_J")
                push!(unknown,"rule $id lacks measured energy boundary contributions");continue
            end
            amount_in=boundaries["boundaries"][input]["energy_input_J"]
            amount_out=boundaries["boundaries"][output]["energy_output_J"]
            if amount_out<=0
                push!(unknown,"rule $id denominator is zero or undefined");continue
            end
            ratio=amount_in/amount_out
            if ratio>limit
                push!(causes,Dict{String,Any}("kind"=>"driver_cost_too_high","rule"=>id,
                    "input_boundary"=>input,"output_boundary"=>output,"input_J"=>amount_in,
                    "output_J"=>amount_out,"ratio"=>ratio,"maximum_ratio"=>Float64(limit),"basis"=>basis,
                    "related_processes"=>boundaries["boundaries"][input]["processes"],
                    "editable_processes"=>editable_sources(boundaries["boundaries"][input]["processes"])))
            end
        elseif kind=="loss_exceeds_release"
            boundary=String(get(rule,"loss_boundary",""));process=String(get(rule,"release_process",""))
            if energy["status"]!="computed" || !haskey(boundaries["boundaries"],boundary) ||
               !haskey(energy["release_terms"],process) || !haskey(boundaries["boundaries"][boundary],"energy_output_J")
                push!(unknown,"rule $id lacks a declared loss boundary or release process");continue
            end
            loss=boundaries["boundaries"][boundary]["energy_output_J"];release=energy["release_terms"][process]
            if release>0 && loss>release
                push!(causes,Dict{String,Any}("kind"=>"loss_exceeds_release","rule"=>id,
                    "loss_boundary"=>boundary,"loss_J"=>loss,"release_process"=>process,
                    "release_J"=>release,"basis"=>basis,
                    "related_processes"=>boundaries["boundaries"][boundary]["processes"],
                    "editable_processes"=>editable_sources(boundaries["boundaries"][boundary]["processes"])))
            elseif release<=0
                push!(unknown,"rule $id has no positive release")
            end
        else
            throw(ArgumentError("unsupported failure attribution rule $kind"))
        end
    end
    Dict{String,Any}("classification"=>(isempty(causes) ? (isempty(unknown) ? "no_failure_identified" : "unknown") : "physical_not_met"),
        "causes"=>causes,"unknown"=>unknown,"scope"=>"actual declared metrics, same window and task-specific rules; not a total score")
end

function semantic_failure_feedback(compilation::SemanticCompilation,constraints,boundaries,energy;objectives=nothing)
    system_failure_feedback(constraints,boundaries,energy,
        get(compilation.model.physical_task,"failure_attribution_rules",Any[]);objectives=objectives)
end
