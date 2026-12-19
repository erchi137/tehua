function mechanism_roles(declaration,key,fields)
    result=Dict{Any,String}()
    for row in get(declaration,key,Any[])
        row isa AbstractDict || throw(ArgumentError("mechanism $key row must be a table"))
        components=String[String(row[f]) for f in fields]
        index=length(components)==1 ? only(components) : Tuple(components)
        if key=="output_ports" && haskey(row,"process") && haskey(row,"port")
            index=(String(row["process"]),String(row["port"]),String(row["source"]))
        end
        haskey(result,index) && throw(ArgumentError("duplicate mechanism interface role $index"))
        result[index]=String(row["role"])
    end
    result
end

function declared_mechanism(compilation,declaration)
    view=IR.semantic_mechanism_view(compilation,declaration;
        input_roles=mechanism_roles(declaration,"input_ports",("process","port")),
        effect_roles=mechanism_roles(declaration,"effect_ports",("process","store")),
        output_roles=mechanism_roles(declaration,"output_ports",("source",)),
        boundary_roles=mechanism_roles(declaration,"boundary_ports",("process","boundary")),
        constraint_roles=mechanism_roles(declaration,"constraint_ports",("constraint",)))
    # Expose an existing typed output a replacement may consume without
    # wiring a dormant input into the recipient's evaluated model.
    roles=Set(p.role for p in view.ports if p.direction==:input)
    for item in get(declaration,"available_inputs",Any[])
        Set(keys(item))==Set(("role","source")) || throw(ArgumentError("invalid available mechanism input"))
        role=String(item["role"]);source=String(item["source"])
        !isempty(strip(role)) && !(role in roles) || throw(ArgumentError("ambiguous available mechanism input role"))
        IR.mechanism_internal_source(source,view.stores,view.parameters,view.computed) &&
            throw(ArgumentError("available mechanism input must refer to an external source"))
        type=IR.mechanism_source_type(compilation,source)
        push!(roles,role)
        push!(view.ports,IR.SemanticMechanismPort(role,:input,type,"",0,String[],"","",source))
    end
    view
end
