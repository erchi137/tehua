"""Select a requested actual stability branch without inventing a missing one."""
function _native_stability_branch(stability,kind::AbstractString)
    stability isa AbstractDict || return Dict{String,Any}()
    if get(stability,"kind","")=="multi"
        key=kind=="dynamic_window" ? "window" : String(kind)
        value=get(stability,key,nothing)
        return value isa AbstractDict ? value : Dict{String,Any}()
    end
    get(stability,"kind","")==kind ? stability : Dict{String,Any}()
end

"""Assess native declared engineering metrics from actual typed sources."""
function native_declared_constraints(candidate::Candidate,samples::AbstractVector{<:Evaluation};system_energy=nothing,stability=nothing)
    manifests=[op.metadata["native_required_engineering_constraints"] for op in values(candidate.operators) if haskey(op.metadata,"native_required_engineering_constraints")]
    length(manifests)<=1 || throw(ArgumentError("multiple native required-constraint manifests"))
    manifest=isempty(manifests) ? nothing : only(manifests)
    records=Dict{String,Any}();required=String[]
    for op in values(candidate.operators)
        haskey(op.metadata,"native_engineering_constraints") || continue
        specs=op.metadata["native_engineering_constraints"];specs isa AbstractVector || throw(ArgumentError("native constraint declarations must be an array"))
        for spec in specs
            spec isa AbstractDict || throw(ArgumentError("native constraint declaration must be a table"))
            id=String(get(spec,"id",""));!isempty(id) && !haskey(records,id) || throw(ArgumentError("native constraint id is absent or duplicated"))
            must=get(spec,"required",true);must isa Bool || throw(ArgumentError("constraint required flag must be boolean"))
            must && push!(required,id)
            record=Dict{String,Any}("source"=>op.id,"diagnostic"=>String(get(spec,"source_port","")),
                "unit"=>String(get(spec,"unit","")),"threshold"=>get(spec,"threshold","unknown"),
                "comparison"=>String(get(spec,"comparison","")),"threshold_basis"=>String(get(spec,"threshold_basis","")),
                "required"=>must,"aggregation"=>String(get(spec,"aggregation","")),
                "source_kind"=>String(get(spec,"source_kind","operator")),"stability_kind"=>String(get(spec,"stability_kind","not_applicable")),
                "critical_band"=>get(spec,"critical_band","default"),"computation_tolerance"=>get(spec,"computation_tolerance","default"))
            records[id]=record
            try
                port=record["diagnostic"];kind=String(get(spec,"source_kind","operator"))
                kind in ("operator","system_energy","stability","window_duration") || throw(ArgumentError("constraint source kind is invalid"))
                targetunit=parse_si_unit(record["unit"])
                threshold=record["threshold"];threshold isa Real && !(threshold isa Bool) && isfinite(threshold) || throw(ArgumentError("constraint threshold is unknown or nonfinite"))
                components=nothing
                if kind=="system_energy"
                    port=="steady_net_output_J" || throw(ArgumentError("system energy metric is not registered"))
                    certified=get(something(system_energy,Dict()),"net_output_certification",Dict())
                    get(certified,"status","")=="computed" && get(certified,"regime","")=="steady" ||
                        throw(ArgumentError("a verified steady energy account is required"))
                    factor=unit_conversion_factor(parse_si_unit("J"),targetunit);values=[certified["net_output_J"]]
                elseif kind=="stability"
                    port=="growth_rate_s" || throw(ArgumentError("stability metric is not registered"))
                    stability isa AbstractDict || throw(ArgumentError("actual stability result is incomplete"))
                    expected_kind=String(get(spec,"stability_kind",""));expected_kind in ("dynamic_window","equilibrium") ||
                        throw(ArgumentError("stability result differs from the declared constraint kind"))
                    actual_stability=_native_stability_branch(stability,expected_kind)
                    get(actual_stability,"kind","")==expected_kind || throw(ArgumentError("stability result differs from the declared constraint kind"))
                    factor=unit_conversion_factor(parse_si_unit("1/s"),targetunit)
                    if get(actual_stability,"status","")!="computed"
                        witness=get(actual_stability,"feasible_tangent_witness",nothing)
                        witness isa AbstractDict && get(witness,"status","")=="verified_linearized_feasible_witness" &&
                            expected_kind=="dynamic_window" && record["comparison"]=="<=" && record["aggregation"]=="scalar" ||
                            throw(ArgumentError("actual stability result is incomplete"))
                        lower=get(witness,"growth_rate_lower_bound_s",nothing)
                        lower isa Real && isfinite(lower) || throw(ArgumentError("actual feasible stability bound is unavailable"))
                        bounded=engineering_metric_assessment([lower],factor,Float64(threshold),record["comparison"],record["aggregation"],record["threshold_basis"];
                            critical_band=get(spec,"critical_band",nothing),computation_tolerance=get(spec,"computation_tolerance",nothing))
                        get(bounded,"status","")=="not_met" ||
                            throw(ArgumentError("a feasible lower bound alone cannot establish this stability threshold"))
                        merge!(record,bounded)
                        record["value_kind"]="verified_feasible_lower_bound"
                        record["bound_scope"]="one actual state-bound-admissible linearized DAE direction; not an exact global maximum"
                        continue
                    end
                    values=[actual_stability[port]]
                elseif kind=="window_duration"
                    port=="duration" && length(samples)>=2 || throw(ArgumentError("actual window duration is unavailable"))
                    factor=unit_conversion_factor(parse_si_unit("s"),targetunit);values=[last(samples).time-first(samples).time]
                    record["actual_window_s"]=Dict("start"=>first(samples).time,"end"=>last(samples).time,
                        "duration"=>only(values),"basis"=>"actual initial and final accepted samples")
                else
                    haskey(op.outputs,port) || throw(ArgumentError("constraint source output is missing"))
                    factor=unit_conversion_factor(op.outputs[port].type.physical.unit,targetunit)
                    shape=op.outputs[port].type.physical.shape
                    components=length(shape.component_extents)==1 ? only(shape.component_extents) : nothing
                    if op.kind==:state
                    block=only(filter(b->b.operator_id==op.id,first(samples).state_index.blocks))
                    if port=="value"
                        values=[_state_value_shape(block,view(s.y,block.value_range)) for s in samples]
                    elseif port=="rate" && block.rate_range!==nothing
                        values=[_state_value_shape(block,view(s.ydot,block.rate_range)) for s in samples]
                    else
                        throw(ArgumentError("native state constraint requires an actual value or differential-rate output"))
                    end
                    elseif op.kind==:input_data
                        require_consistent_evaluation_inputs(candidate,samples)
                        values=[with_evaluation_inputs(candidate,s) do
                            value=op.outputs[port].value
                            value===nothing && throw(ArgumentError("constraint input value is missing"))
                            deepcopy(value)
                        end for s in samples]
                    else
                        length(op.outputs)==1 && op.root!==nothing || throw(ArgumentError("constraint output has ambiguous trace provenance"))
                        values=[s.operator_traces[op.id][String(op.root)] for s in samples]
                    end
                end
                merge!(record,engineering_metric_assessment(values,factor,Float64(threshold),record["comparison"],record["aggregation"],record["threshold_basis"];
                    vector_components=components,critical_band=get(spec,"critical_band",nothing),computation_tolerance=get(spec,"computation_tolerance",nothing)))
            catch err
                record["status"]="incomplete";record["reason"]=sprint(showerror,err)
            end
        end
    end
    engineering_constraint_summary(records,manifest,required)
end
