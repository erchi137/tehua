"""Assess one unit-converted engineering metric over actual samples."""
function engineering_metric_assessment(samples::AbstractVector,factor::Real,threshold::Real,
                                       comparison::AbstractString,aggregation::AbstractString,basis::AbstractString;
                                       vector_components=nothing,critical_band=nothing,computation_tolerance=nothing)
    isfinite(factor) && isfinite(threshold) || throw(ArgumentError("metric conversion or threshold is nonfinite"))
    comparison in ("<=",">=") && aggregation in ("scalar","maximum","minimum","maximum_absolute","maximum_vector_norm") || throw(ArgumentError("metric comparison or aggregation is invalid"))
    values=Float64[]
    for value in samples
        numbers=value isa Real ? [Float64(value)] : Float64.(vec(value))
        !isempty(numbers) && all(isfinite,numbers) || throw(ArgumentError("nonfinite or empty metric"))
        aggregation=="scalar" && length(numbers)!=1 && throw(ArgumentError("scalar metric has multiple values"))
        reduced=if aggregation=="maximum"
            maximum(numbers)
        elseif aggregation=="minimum"
            minimum(numbers)
        elseif aggregation=="maximum_absolute"
            maximum(abs,numbers)
        elseif aggregation=="maximum_vector_norm"
            vector_components isa Integer && vector_components>0 && length(numbers)%vector_components==0 ||
                throw(ArgumentError("vector-norm metric requires the actual declared component shape"))
            maximum(sqrt.(vec(sum(abs2,reshape(numbers,Int(vector_components),:);dims=1))))
        else
            only(numbers)
        end
        push!(values,reduced*factor)
    end
    isempty(values) && throw(ArgumentError("no samples"))
    all(isfinite,values) || throw(ArgumentError("converted metric is nonfinite"))
    worst=comparison=="<=" ? maximum(values) : minimum(values)
    margin=comparison=="<=" ? Float64(threshold)-worst : worst-Float64(threshold)
    result=Dict{String,Any}("worst_value"=>worst,"nominal_value"=>worst,"margin"=>margin,"margin_lower"=>"unknown")
    if isempty(strip(basis)) || lowercase(strip(basis))=="unknown"
        result["status"]="incomplete";result["reason"]="threshold basis is unknown"
    else
        if critical_band===nothing && computation_tolerance===nothing
            resolution=1e-3*max(abs(worst),abs(threshold),1e-12)
            result["resolution"]=resolution
            result["status"]=abs(margin)<=resolution ? "borderline" : margin>0 ? "met" : "not_met"
        else
            all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>=0,(critical_band,computation_tolerance)) ||
                throw(ArgumentError("declared metric critical band and computation tolerance must both be finite and nonnegative"))
            band=Float64(critical_band);tol=Float64(computation_tolerance)
            result["critical_band"]=band;result["computation_tolerance"]=tol
            result["status"]=margin < -tol ? "not_met" : abs(margin)<=band ? "borderline" : "met"
        end
    end
    result
end

"""Apply the common required-constraint manifest to assessed metrics."""
function engineering_constraint_summary(records::AbstractDict,manifest,declared_required::AbstractVector)
    status="not_evaluated";reason="required engineering constraint manifest not declared"
    if manifest isa AbstractVector && !isempty(manifest) && all(x->x isa AbstractString && !isempty(x),manifest)
        required=String.(manifest);declared=String.(declared_required)
        if length(unique(required))!=length(required) || Set(required)!=Set(declared)
            status="incomplete";reason="required manifest and declared required constraints differ"
        elseif any(!haskey(records,id) || get(records[id],"status","") ∉ ("met","not_met","borderline") for id in required)
            status="incomplete";reason="required metric, unit or threshold basis is unknown"
        elseif any(records[id]["status"]=="not_met" for id in required)
            status="not_met";reason="at least one declared engineering constraint is exceeded"
        elseif any(records[id]["status"]=="borderline" for id in required)
            status="borderline";reason="at least one declared constraint lies within numerical resolution"
        else
            status="computed";reason="declared constraints met; basis remains a stated assumption"
        end
    end
    Dict{String,Any}("status"=>status,"reason"=>reason,"constraints"=>records,
        "scope"=>"declared metrics over saved samples; no inference of missing hardware limits")
end

"""Accumulate signed inventory-rate parts without cancelling flow reversals.

Each part is already in one declared quantity per second; positive means
inventory input. Unit and physical-boundary validation belong to the caller.
"""
function accumulate_boundary_parts!(channel::AbstractDict,parts,dt::Real)
    isfinite(dt) && dt>0 || throw(ArgumentError("boundary interval must be finite and positive"))
    haskey(channel,"input") && haskey(channel,"output") || throw(ArgumentError("boundary channel requires input and output"))
    all(x->x isa Real && isfinite(x),parts) || throw(ArgumentError("boundary parts must be finite numbers"))
    for part in parts
        outward=-Float64(part)*Float64(dt)
        channel["input"]+=max(-outward,0.0)
        channel["output"]+=max(outward,0.0)
    end
    channel
end

"""Shared extensible status envelope; unknown credibility is never a confidence score."""
function semantic_assessment_record(; account_status::AbstractString, account_scope::AbstractString,
                                    constraint_status::AbstractString, stability_status::AbstractString,
                                    failure_classification::AbstractString,
                                    credibility_status::AbstractString="unknown")
    all(!isempty, (account_status,account_scope,constraint_status,stability_status,
                   failure_classification,credibility_status)) ||
        throw(ArgumentError("assessment statuses and scope must be explicit"))
    Dict{String,Any}(
        "schema"=>"semantic_assessment_v1",
        "account"=>Dict("status"=>String(account_status),"scope"=>String(account_scope)),
        "constraints"=>Dict("status"=>String(constraint_status)),
        "stability"=>Dict("status"=>String(stability_status)),
        "failure"=>Dict("classification"=>String(failure_classification)),
        "credibility"=>Dict("status"=>String(credibility_status),
            "note"=>"model uncertainty and evidence limitations remain explicit; no confidence score inferred"))
end


"""Require a stationary full residual or demonstrated repeatable cycle."""
function system_operating_regime(candidate::Candidate,samples,cycle;initial_rate_known::Bool,tolerance::Real=1e-3)
    get(cycle,"status","")=="computed" && return "closed_cycle"
    length(samples)>=2 || return "unverified"
    start=first(samples)
    for block in start.state_index.blocks
        for sample in samples
            all(abs.(sample.y[block.value_range].-start.y[block.value_range]).<=
                tolerance.*block.reference_scale) || return "non_steady_transient"
        end
    end
    initial_rate_known || return "unverified"
    get(_native_stationary_forcing(candidate,samples),"status","")=="verified" || return "non_steady_transient"
    plan=build_execution_plan(candidate)
    rows=residual_row_scales(candidate,start;plan)
    rates=zeros(plan.state_index.differential_count)
    for sample in samples
        equilibrium=try
            with_evaluation_inputs(candidate,sample) do
                assemble_residual(candidate,rates,sample.y,sample.time;plan,residual_trial=true)
            end
        catch err
            err isa DomainError || err isa ArgumentError || err isa SemanticAssemblyError || rethrow()
            return "unverified"
        end
        norm(equilibrium.residual./rows,Inf)<=tolerance || return "non_steady_transient"
    end
    "steady"
end

"""Engineering gain at the declared plant boundary, based on measured electrical flows."""
function system_engineering_gain(energy,boundaries,definition;uses=nothing)
    result=Dict{String,Any}("status"=>"not_declared","unit"=>"1")
    definition===nothing && return result
    result["status"]="incomplete"
    get(energy,"status","")=="computed" || return result
    get(energy,"operating_regime","") in ("closed_cycle","steady") ||
        return merge!(result,Dict("status"=>"closure_required"))
    definition isa AbstractDict && get(definition,"complete_electric_boundary",false)===true || return result
    basis=get(definition,"basis",nothing)
    basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" || return result
    if haskey(definition,"wall_plug_efficiency") || haskey(definition,"thermal_efficiency")
        try
            return _plant_conversion_account!(result,energy,boundaries,definition,uses)
        catch err
            err isa Union{ArgumentError,KeyError,DimensionMismatch,DomainError} || rethrow()
            return merge!(result,Dict("reason"=>sprint(showerror,err)))
        end
    end
    input=get(definition,"recirculating_inputs",nothing)
    output=get(definition,"gross_electric_outputs",nothing)
    electric=Set(id for (id,record) in boundaries if haskey(record,"energy_input_J") &&
        get(record,"domain",get(record,"category",nothing))=="electric")
    for ids in (input,output)
        ids isa AbstractVector && !isempty(ids) && all(id->id isa AbstractString && id in electric,ids) &&
            allunique(ids) || return result
    end
    uses isa AbstractDict || return result
    all(id->get(uses,id,nothing) in ("input","bidirectional_useful","bidirectional_loss"),input) || return result
    all(id->get(uses,id,nothing) in ("useful_output","bidirectional_useful"),output) || return result
    all(id->boundaries[id]["energy_input_J"]==0 || id in input,electric) || return result
    all(id->boundaries[id]["energy_output_J"]==0 || id in output ||
        get(uses,id,nothing) in ("loss","bidirectional_loss"),electric) || return result
    recirc=sum(boundaries[id]["energy_input_J"] for id in input)
    gross=sum(boundaries[id]["energy_output_J"] for id in output)
    if recirc<=max(abs(energy["balance_defect_J"]),64eps(Float64)*max(recirc,gross))
        return merge!(result,Dict("status"=>"undefined","reason"=>"recirculating input is unresolved"))
    end
    merge!(result,Dict("status"=>"computed","value"=>(gross-recirc)/recirc,
        "gross_electric_output_J"=>gross,"recirculating_input_J"=>recirc,
        "net_electric_output_J"=>gross-recirc,"basis"=>String(basis)))
end

function assess_system_energy_closure!(energy,candidate,samples,cycle,task,boundaries;
        initial_rate_known::Bool,contract=get(task,"system_energy_contract",nothing))
    regime=system_operating_regime(candidate,samples,cycle;initial_rate_known)
    energy["operating_regime"]=regime
    energy["Q_sci"]=get(get(energy,"fusion_q",Dict()),"value","unknown")
    get!(energy,"E_net_adj","unknown")
    cycle_requirement=system_cycle_requirement(task)
    closed=regime=="closed_cycle" && cycle_requirement in (:required,:not_requested)
    steady=regime=="steady" && cycle_requirement==:not_requested
    certified=get(energy,"status","")=="computed" && (closed || steady)
    net=regime=="closed_cycle" ? get(cycle,"net_output_by_cycle_J","unknown") : energy["E_net_adj"]
    if certified && (net isa Real || net isa AbstractVector)
        energy["net_output_certification"]=Dict{String,Any}("status"=>"computed","regime"=>regime,"net_output_J"=>net)
        if closed && get(cycle,"first_observed_cycle",1)>1
            merge!(energy["net_output_certification"],Dict("first_observed_cycle"=>cycle["first_observed_cycle"],
                "startup_net_J"=>cycle["startup_net_J"],"full_net_output_by_cycle_J"=>cycle["full_net_output_by_cycle_J"]))
        end
    else
        energy["net_output_certification"]=Dict{String,Any}("status"=>"incomplete","regime"=>regime)
    end
    engineering=contract isa AbstractDict ? get(contract,"engineering_gain",nothing) : nothing
    energy["Q_eng"]=certified || engineering===nothing ?
        system_engineering_gain(energy,boundaries,engineering;
            uses=get(task,"boundary_uses",contract isa AbstractDict ? get(contract,"boundary_uses",nothing) : nothing)) :
        Dict("status"=>"closure_required","unit"=>"1")
    energy
end
