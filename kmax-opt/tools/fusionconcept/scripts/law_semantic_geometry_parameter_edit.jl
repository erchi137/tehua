"""Enumerate multiplicative edits to explicitly bound scalar lengths and areas.

The edit changes a declared geometry input and records a separate task scope.
It does not modify inventories, assert material properties, or consult which
models happen to be registered. Invalid geometry is rejected by normal lowering.
"""
function semantic_geometry_parameter_variants(raw::AbstractDict)
    sem=get(raw,"semantic",Dict());task=get(sem,"physical_task",Dict())
    get(get(task,"system_energy_contract",Dict()),"complete_boundary",false)===true || return []
    params=Dict(String(p["id"])=>p for p in get(sem,"parameters",[]) if haskey(p,"id"))
    processes=vcat(get(sem,"computed_processes",Any[]),get(sem,"conserved_processes",Any[]))
    seen=Set{Tuple{String,String}}();variants=NamedTuple[]
    for process in processes
        process isa AbstractDict || continue
        for (port,ref0) in get(process,"inputs",Dict())
            name=lowercase(String(port))
            length_port=any(token->occursin(token,name),("radius","length","thickness","width","height"))
            area_port=name in ("surface_area","exchange_area","face_area")
            (length_port || area_port) || continue
            ref=String(ref0);startswith(ref,"parameter:") || continue
            id=ref[11:end];haskey(params,id) || continue
            parameter=params[id]
            expected_unit=area_port ? "m^2" : "m"
            get(parameter,"unit","")==expected_unit && get(parameter,"shape","")=="scalar" || continue
            value=get(parameter,"value",nothing)
            value isa Real && !(value isa Bool) && isfinite(value) && value>0 || continue
            key=(id,String(port));key in seen && continue;push!(seen,key)
            for factor in (1/16,1/4,1/2,2.0)
                # When a process explicitly supplies both radii, reject a
                # geometrically impossible ordering before presenting it as a
                # missing physical model. Other declared constraints remain
                # with the ordinary lowerer and evaluator.
                valid=true
                for other in processes
                    inputs=get(other,"inputs",Dict())
                    ref in values(inputs) || continue
                    inner=get(inputs,"inner_radius","");outer=get(inputs,"outer_radius","")
                    startswith(string(inner),"parameter:") && startswith(string(outer),"parameter:") || continue
                    a=get(params,string(inner)[11:end],nothing);b=get(params,string(outer)[11:end],nothing)
                    (a===nothing || b===nothing) && continue
                    x=get(a,"value",nothing);y=get(b,"value",nothing)
                    x isa Real && y isa Real || continue
                    string(inner)==ref && (x=Float64(value)*factor)
                    string(outer)==ref && (y=Float64(value)*factor)
                    x<y || (valid=false;break)
                end
                valid || continue
                child=deepcopy(raw);sem2=child["semantic"];task2=sem2["physical_task"]
                target=only(filter(p->String(p["id"])==id,sem2["parameters"]))
                target["value"]=Float64(value)*factor
                task2["geometry_parameter_edit"]=Dict("parameter"=>ref,"factor"=>factor,
                    "scope"=>"new declared geometry scenario; existing inventories remain independently declared")
                push!(variants,(child=child,process=id,port=String(port),source="scale=$(factor)"))
            end
        end
    end
    variants
end
