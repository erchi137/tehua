"""Compare explicit required task objectives with actual declared metrics.

Finite-window net is a boundary balance, not cyclic net energy. Unknown inputs,
zero gain denominators and missing objective declarations remain incomplete.
"""
function system_declared_objectives(specs,manifest,energy,boundaries,stability,cycle)
    specs isa AbstractVector || throw(ArgumentError("objectives must be a list"))
    records=Dict{String,Any}()
    for spec in specs
        spec isa AbstractDict || throw(ArgumentError("objective must be a table"))
        id=String(get(spec,"id",""));!isempty(id) && !haskey(records,id) || throw(ArgumentError("objective IDs must be nonempty and unique"))
        metric=String(get(spec,"metric","")); unit=String(get(spec,"unit",""))
        direction=String(get(spec,"comparison",""));threshold=get(spec,"threshold",nothing)
        required=get(spec,"required",nothing);basis=String(get(spec,"threshold_basis",""))
        record=Dict{String,Any}("metric"=>metric,"unit"=>unit,"comparison"=>direction,
            "required"=>(required===true),"threshold_basis"=>basis)
        try
            required isa Bool || throw(ArgumentError("objective required flag must be explicit"))
            direction in ("<=",">=") || throw(ArgumentError("objective comparison must be <= or >="))
            threshold isa Real && !(threshold isa Bool) && isfinite(threshold) || throw(ArgumentError("objective threshold must be finite"))
            !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" || throw(ArgumentError("objective threshold basis is unknown"))
            raw=nothing; sourceunit=""
            if metric==FUSION_Q_METRIC
                q=get(energy,"fusion_q",Dict())
                get(q,"status","")=="computed" || throw(ArgumentError(String(get(q,"reason","fusion Q is unavailable"))))
                raw=q["value"];sourceunit="1"
            elseif metric=="energy_gain"
                gain=String(get(spec,"gain_id","")); g=get(get(energy,"gains",Dict()),gain,nothing)
                g isa AbstractDict && get(g,"status","")=="computed" || throw(ArgumentError("energy gain is undefined or unavailable"))
                raw=g["value"];sourceunit="1";record["gain_id"]=gain
            elseif metric=="finite_window_external_net"
                energy["status"]=="computed" || throw(ArgumentError("system energy is incomplete"))
                raw=energy["finite_window_external_net_J"];sourceunit="J"
            elseif metric in ("finite_window_useful_net","inventory_adjusted_useful_net")
                key=metric=="finite_window_useful_net" ? "finite_window_useful_net_J" : "inventory_adjusted_useful_net_J"
                raw=get(energy,key,nothing);raw isa Real || throw(ArgumentError("useful output or inventory accounting is incomplete"))
                sourceunit="J"
            elseif metric=="steady_net_output"
                certified=get(energy,"net_output_certification",Dict())
                get(certified,"status","")=="computed" && get(certified,"regime","")=="steady" ||
                    throw(ArgumentError("a verified steady energy account is required"))
                raw=certified["net_output_J"];sourceunit="J"
            elseif metric=="engineering_gain"
                gain=get(energy,"Q_eng",Dict())
                get(gain,"status","")=="computed" ||
                    throw(ArgumentError("plant electrical gain is unavailable"))
                raw=gain["value"];sourceunit="1"
            elseif metric=="final_inventory"
                energy["status"]=="computed" || throw(ArgumentError("system energy is incomplete"))
                raw=energy["final_inventory_J"];sourceunit="J"
            elseif metric in ("boundary_input","boundary_output")
                boundary=String(get(spec,"boundary_id",""));b=get(boundaries["boundaries"],boundary,nothing)
                b isa AbstractDict && get(b,"status","")=="computed" || throw(ArgumentError("objective boundary is unavailable"))
                channel_id=get(spec,"channel_store",nothing)
                if channel_id isa AbstractString
                    channel=get(b["channels"],String(channel_id),nothing)
                    channel isa AbstractDict || throw(ArgumentError("objective boundary channel is unavailable"))
                    raw=channel[metric=="boundary_input" ? "input" : "output"];sourceunit=channel["unit"]
                    record["channel_store"]=String(channel_id)
                elseif unit=="J" && haskey(b,"energy_input_J")
                    raw=b[metric=="boundary_input" ? "energy_input_J" : "energy_output_J"];sourceunit="J"
                else
                    get(b,"unit","")!="multiple_channels" || throw(ArgumentError("mixed boundary objective needs an explicit channel"))
                    raw=b[metric=="boundary_input" ? "input" : "output"];sourceunit=b["unit"]
                end
                record["boundary_id"]=boundary
            elseif metric in ("window_growth","equilibrium_growth")
                key=metric=="window_growth" ? "window" : "equilibrium"
                stability isa AbstractDict && get(get(stability,key,Dict()),"status","")=="computed" || throw(ArgumentError("requested stability metric unavailable"))
                raw=stability[key]["growth_rate_s"];sourceunit="1/s"
            elseif metric=="cycle_net"
                cycle["status"]=="computed" || throw(ArgumentError("actual two-cycle net is unavailable"))
                vals=cycle["net_output_by_cycle_J"]
                raw=direction==">=" ? minimum(vals) : maximum(vals);sourceunit="J"
            else
                throw(ArgumentError("unsupported objective metric"))
            end
            raw isa Real && isfinite(raw) || throw(ArgumentError("objective metric is nonfinite"))
            value=Float64(raw)*unit_conversion_factor(parse_si_unit(sourceunit),parse_si_unit(unit))
            margin=direction=="<=" ? Float64(threshold)-value : value-Float64(threshold)
            absolute=get(spec,"absolute_resolution",0.0)
            absolute isa Real && isfinite(absolute) && absolute>=0 || throw(ArgumentError("absolute_resolution must be finite and nonnegative"))
            resolution=max(Float64(absolute),1e-3*max(abs(value),abs(Float64(threshold)),1e-12))
            record["value"]=value;record["threshold"]=Float64(threshold);record["margin"]=margin;record["resolution"]=resolution
            band=get(spec,"critical_band",nothing);tol=get(spec,"computation_tolerance",nothing)
            if band===nothing && tol===nothing
                record["status"]=abs(margin)<=resolution ? "borderline" : margin>0 ? "met" : "not_met"
            else
                all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>=0,(band,tol)) ||
                    throw(ArgumentError("objective critical band and tolerance must both be finite and nonnegative"))
                record["critical_band"]=Float64(band);record["computation_tolerance"]=Float64(tol)
                record["status"]=margin < -tol ? "not_met" : abs(margin)<=band ? "borderline" : "met"
            end
        catch err
            record["status"]="incomplete";record["reason"]=sprint(showerror,err)
        end
        records[id]=record
    end
    status="not_evaluated";reason="required objective manifest is not declared"
    if manifest isa AbstractVector && !isempty(manifest) && all(x->x isa AbstractString && !isempty(x),manifest)
        required=String.(manifest)
        declared=[id for (id,r) in records if r["required"]]
        if length(unique(required))!=length(required) || Set(required)!=Set(declared)
            status="incomplete";reason="required objective manifest differs from declarations"
        elseif any(records[id]["status"]=="incomplete" for id in required)
            status="incomplete";reason="a required objective is unavailable"
        elseif any(records[id]["status"]=="not_met" for id in required)
            status="not_met";reason="a required objective is not met"
        elseif any(records[id]["status"]=="borderline" for id in required)
            status="borderline";reason="a required objective lies within numerical resolution"
        else
            status="computed";reason="declared required objectives met"
        end
    end
    Dict{String,Any}("status"=>status,"reason"=>reason,"objectives"=>records,
        "scope"=>"declared task and window, including stated threshold assumptions")
end

function system_task_objectives(task,energy,boundaries,stability,cycle)
    specs=get(task,"objectives",Any[])
    manifest=get(task,"required_objectives",nothing)
    if system_uses_fusion_q(task)
        contract=get(task,"fusion_q",nothing)
        definition=contract isa AbstractDict ? contract : Dict()
        q=Dict("id"=>FUSION_Q_METRIC,"metric"=>FUSION_Q_METRIC,"unit"=>"1","comparison"=>">=",
            "required"=>true,"threshold"=>get(definition,"target",nothing),
            "threshold_basis"=>get(definition,"target_basis",""),"absolute_resolution"=>get(definition,"absolute_resolution",0.0))
        specs=[specs;q]
        manifest=[something(manifest,String[]);FUSION_Q_METRIC]
    end
    system_declared_objectives(specs,manifest,energy,boundaries,stability,cycle)
end

function semantic_declared_objectives(compilation::SemanticCompilation,energy,boundaries,stability,cycle)
    system_task_objectives(compilation.model.physical_task,energy,boundaries,stability,cycle)
end
