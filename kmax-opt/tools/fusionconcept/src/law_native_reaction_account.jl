"""Read declared reaction accounting from its actual source operator."""
function native_reaction_declarations(candidate::Candidate)
    declarations=Dict{String,Any}()
    for (id,op) in candidate.operators
        haskey(op.metadata,"native_reaction") || continue
        raw=op.metadata["native_reaction"];raw isa AbstractDict || throw(ArgumentError("native reaction metadata must be a table"))
        haskey(raw,"source_operator") && String(raw["source_operator"])!=id && throw(ArgumentError("reaction must be declared on its source operator"))
        declarations[id]=merge(Dict{String,Any}(String(k)=>v for (k,v) in raw),Dict("source_operator"=>id))
    end
    declarations
end

"""Check explicit weighted reaction contributions using the shared balance core.

Only the declared participants and source connection are checked; this does
not infer omitted physics, energy release or a complete material system.
"""
function native_declared_reaction_report(candidate::Candidate,inventories::AbstractDict,declarations::AbstractDict;
                                         tolerance::Real=1e-10)
    records=Dict{String,Any}();issues=String[]
    for (rawid,decl) in declarations
        id=String(rawid);record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            decl isa AbstractDict || throw(ArgumentError("reaction declaration must be a table"))
            all(k->haskey(decl,k) && decl[k] isa AbstractString && !isempty(strip(decl[k])),
                ("source_operator","source_port","process","basis","unit")) || throw(ArgumentError("reaction source, process, unit and basis are required"))
            opid=String(decl["source_operator"]);port=String(decl["source_port"]);process=String(decl["process"])
            haskey(candidate.operators,opid) && haskey(candidate.operators[opid].outputs,port) || throw(ArgumentError("declared reaction source port is missing"))
            members=get(decl,"members",nothing);members isa AbstractVector && !isempty(members) || throw(ArgumentError("declared reaction participants are required"))
            allinv=get(inventories,"inventories",nothing);allinv isa AbstractDict || throw(ArgumentError("inventory records missing"))
            expected=Set{Tuple{String,String}}();contributions=Dict{String,TypedPhysicalValue}();gross=0.0
            unit=parse_si_unit(String(decl["unit"]));scalar=TypedPhysicalType(unit,FieldShape())
            for m in members
                m isa AbstractDict && haskey(m,"inventory") && haskey(m,"lineage") && haskey(m,"weight") || throw(ArgumentError("reaction member requires inventory, lineage and weight"))
                inv=String(m["inventory"]);line=String(m["lineage"]);weight=m["weight"]
                weight isa Real && !(weight isa Bool) && isfinite(weight) && weight>0 || throw(ArgumentError("reaction weight must be positive and finite"))
                pair=(inv,line);pair in expected && throw(ArgumentError("reaction participant is duplicated"));push!(expected,pair)
                haskey(allinv,inv) || throw(ArgumentError("reaction inventory is missing"))
                r=allinv[inv];r["status"]=="computed" && r["physical_source_categories"]=="declared" || throw(ArgumentError("reaction inventory or source classification is incomplete"))
                conversion=unit_conversion_factor(parse_si_unit(String(r["unit"])),unit)
                terms=filter(t->t["lineage"]==line,r["declared_source_classifications"]);length(terms)==1 || throw(ArgumentError("reaction contribution is missing or duplicated"))
                t=only(terms);t["category"]=="reaction" && t["process"]==process && t["source_operator"]==opid && t["source_port"]==port ||
                    throw(ArgumentError("reaction contribution does not share the declared actual source"))
                incoming=Float64(t["in"])*conversion*weight;outgoing=Float64(t["out"])*conversion*weight
                isfinite(incoming) && isfinite(outgoing) && incoming>=0 && outgoing>=0 || throw(ArgumentError("invalid reaction contribution"))
                name=inv*"/"*line;contributions[name]=TypedPhysicalValue(incoming-outgoing,scalar);gross+=incoming+outgoing
            end
            actual=Set{Tuple{String,String}}()
            for (inv,r) in allinv, t in get(r,"declared_source_classifications",Any[])
                t["category"]=="reaction" && t["process"]==process && push!(actual,(String(inv),String(t["lineage"])))
            end
            actual==expected || throw(ArgumentError("reaction participant list differs from the classified inventory contributions"))
            b=independent_balance(TypedPhysicalValue(0.0,scalar),TypedPhysicalValue(0.0,scalar),contributions;
                required=collect(keys(contributions)),scale=max(gross,1e-300),tolerance=tolerance)
            merge!(record,Dict{String,Any}("status"=>(b.status=="within_tolerance" ? "computed" : "incomplete"),
                "source_operator"=>opid,"source_port"=>port,"process"=>process,"basis"=>String(decl["basis"]),
                "unit"=>String(decl["unit"]),"signed_contributions"=>b.signed_contributions,
                "gross_scale"=>gross,"defect"=>b.defect,"relative_defect"=>b.relative_defect))
            record["status"]=="computed" || push!(issues,"$id declared reaction does not balance")
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),
        "reactions"=>records,"issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"explicit weighted reaction participants and actual shared source only; no energy or full-system conclusion")
end
