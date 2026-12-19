"""Evaluate explicitly declared, unit-bearing engineering constraints.

An absent required-constraint manifest, an unknown threshold basis, or an
unavailable value is not a pass. A manifest is a task declaration, not evidence
that the chosen limits describe real hardware.
"""
function semantic_declared_constraints(compilation::SemanticCompilation, samples)
    model=compilation.model
    manifest=get(model.physical_task,"required_engineering_constraints",nothing)
    records=Dict{String,Any}()
    for spec in model.constraints
        record=Dict{String,Any}("source"=>spec.process_id,"diagnostic"=>spec.diagnostic,
            "unit"=>spec.unit,"threshold"=>spec.threshold,"comparison"=>spec.comparison,
            "threshold_basis"=>spec.threshold_basis,"required"=>spec.required,
            "aggregation"=>spec.aggregation)
        try
            source=spec.process_id
            if haskey(model.stores,source)
                spec.diagnostic=="value" || throw(ArgumentError("store metric requires value diagnostic"))
                entry=compilation.source_map["stores"][source]
                operator=String(entry["state_operator"])
                block=only(filter(b->b.operator_id==operator,first(samples).state_index.blocks))
                input_unit=model.stores[source].type.physical.unit
                readvalue = sample -> _state_value_shape(block,view(sample.y,block.value_range))
            else
                key=haskey(model.computed_processes,source) ? "computed_processes" : "processes"
                entry=compilation.source_map[key][source]
                operator=String(entry[key=="computed_processes" ? "operator" : "model_operator"])
                root=compilation.candidate.operators[operator].root
                if spec.diagnostic=="value"
                    input_unit=compilation.candidate.operators[operator].outputs["value"].type.physical.unit
                    trace_key=root
                else
                    declared=get(model.physical_task,"constraint_diagnostic_units",nothing)
                    declared isa AbstractDict && get(declared,source,nothing) isa AbstractDict ||
                        throw(ArgumentError("diagnostic unit contract is missing for $source"))
                    unit=get(declared[source],spec.diagnostic,nothing)
                    unit isa AbstractString && !isempty(unit) || throw(ArgumentError("diagnostic unit contract is missing for $(spec.diagnostic)"))
                    input_unit=parse_si_unit(unit)
                    trace_key="$root.$(spec.diagnostic)"
                end
                readvalue = sample -> sample.operator_traces[operator][trace_key]
            end
            factor=unit_conversion_factor(input_unit,parse_si_unit(spec.unit))
            merge!(record,engineering_metric_assessment([readvalue(sample) for sample in samples],factor,
                spec.threshold,spec.comparison,spec.aggregation,spec.threshold_basis))
        catch err
            record["status"]="incomplete"
            record["reason"]=sprint(showerror,err)
        end
        records[spec.id]=record
    end
    engineering_constraint_summary(records,manifest,[spec.id for spec in model.constraints if spec.required])
end
