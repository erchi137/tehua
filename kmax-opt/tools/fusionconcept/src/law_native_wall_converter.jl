"""Verify actual wall cooling is split into modeled electricity and waste heat."""
function native_wall_converter_report(candidate::Candidate,samples::AbstractVector{<:Evaluation};tolerance::Real=1e-10)
    records=Dict{String,Any}();issues=String[]
    function source(id,port)
        edges=filter(e->e.target.operator==id && e.target.port==port,candidate.connections)
        length(edges)==1 || throw(ArgumentError("wall converter input is missing or ambiguous"));only(edges).source
    end
    same(a,b)=a.operator==b.operator && a.port==b.port
    function actual(sample,ref,unit)
        op=candidate.operators[ref.operator];leaf=(kind=:port,source_operator=ref.operator,source_port=ref.port,coefficient=1.0)
        only(vec(sample_source_matrix(candidate,op,sample,leaf,1,1,parse_si_unit(unit))))
    end
    for (id,electric) in candidate.operators
        spec=get(electric.metadata,"native_wall_converter",nothing);spec===nothing && continue
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            spec isa AbstractDict && all(k->get(spec,k,nothing) isa AbstractString && !isempty(strip(spec[k])),
                ("wall_equation","coolant_operator","heat_operator","efficiency_operator","efficiency_port","basis")) ||
                throw(ArgumentError("wall converter declaration is incomplete"))
            wall=candidate.operators[String(spec["wall_equation"])];coolant=candidate.operators[String(spec["coolant_operator"])]
            heat=candidate.operators[String(spec["heat_operator"])]
            wall.kind==:equation && coolant.kind==:ast && heat.kind==:ast && electric.kind==:ast || throw(ArgumentError("wall converter operators have wrong kinds"))
            same(source(coolant.id,"temperature"),source(wall.id,"wall_temperature")) &&
                same(source(coolant.id,"coolant"),source(wall.id,"coolant")) &&
                same(source(coolant.id,"conductance"),source(wall.id,"conductance")) ||
                throw(ArgumentError("converter cooling does not use actual wall temperature, coolant and conductance"))
            qref=(operator=coolant.id,port="value");eref=(operator=id,port="value");href=(operator=heat.id,port="value")
            same(source(id,"heat"),qref) && same(source(heat.id,"heat"),qref) && same(source(heat.id,"electric"),eref) ||
                throw(ArgumentError("converter does not use one actual coolant power"))
            eff=source(id,"efficiency");eff.operator==spec["efficiency_operator"] && eff.port==spec["efficiency_port"] ||
                throw(ArgumentError("converter efficiency does not match the actual connected input"))
            leaves=equation_source_leaves(candidate,wall,String(wall.root))
            for ref in (eref,href)
                rows=filter(x->x.kind==:port && x.source_operator==ref.operator && x.source_port==ref.port && x.coefficient==1.0,leaves)
                length(rows)==1 || throw(ArgumentError("converter output does not occur once in the actual wall residual"))
            end
            worst=0.0
            for sample in samples
                q=actual(sample,qref,"W");e=actual(sample,eref,"W");h=actual(sample,href,"W");eta=actual(sample,eff,"1")
                temp=actual(sample,source(wall.id,"wall_temperature"),"K");cold=actual(sample,source(wall.id,"coolant"),"K")
                conductance=actual(sample,source(wall.id,"conductance"),"W/K")
                isfinite(eta) && 0<eta<=1 && isfinite(conductance) && conductance>=0 || throw(ArgumentError("converter or wall parameters are outside their declared domain"))
                for (a,b) in ((q,conductance*(temp-cold)),(e,eta*max(q,0.0)),(q,e+h))
                    rel=abs(a-b)/max(abs(a),abs(b),1e-12);rel<=tolerance || throw(ArgumentError("actual converter power partition differs"));worst=max(worst,rel)
                end
            end
            merge!(record,Dict("status"=>"computed","wall_equation"=>wall.id,"electric_operator"=>id,"heat_operator"=>heat.id,
                "maximum_relative_difference"=>worst,"basis"=>String(spec["basis"])))
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "partial" : "incomplete"),
        "converters"=>records,"issues"=>issues,"scope"=>"actual connected wall converter only; no cycle or device validation")
end
