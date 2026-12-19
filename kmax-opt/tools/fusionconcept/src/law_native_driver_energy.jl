"""Check actual finite driver reserve, circuit supply and conversion heat.

The primitive consumes abs(V*I). Reverse circuit power is supported only when
the candidate explicitly connects the non-regenerative external heat model.
"""
function native_driver_energy_exchange_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},decompositions::AbstractDict;
                                             tolerance::Real=1e-10)
    records=Dict{String,Any}();issues=String[]
    function arg(op,i)
        ref=String(op.ast[op.root].args[i]);startswith(ref,"\$") || throw(ArgumentError("driver primitive input must be connected"))
        edges=filter(e->e.target.operator==op.id && e.target.port==ref[2:end],candidate.connections)
        length(edges)==1 || throw(ArgumentError("driver primitive connection is ambiguous"));only(edges).source
    end
    same(a,b)=a.operator==b.operator && a.port==b.port
    for (id,op) in candidate.operators
        spec=get(op.metadata,"native_driver_energy_exchange",nothing);spec===nothing && continue
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            spec isa AbstractDict && all(k->get(spec,k,nothing) isa AbstractString && !isempty(strip(spec[k])),
                ("balance_equation","reserve_state","inventory_id","circuit_equation","basis")) || throw(ArgumentError("driver energy declaration is incomplete"))
            op.kind==:ast && op.root!==nothing && op.ast[op.root].op==:driver_resource_rate || throw(ArgumentError("actual driver resource primitive is missing"))
            balance=candidate.operators[String(spec["balance_equation"])];circuit=candidate.operators[String(spec["circuit_equation"])]
            balance.kind==:equation && balance.ast[balance.root].op==:subtract && circuit.kind==:equation && circuit.ast[circuit.root].op==:em_circuit_rl ||
                throw(ArgumentError("actual reserve balance or circuit is missing"))
            state=String(spec["reserve_state"]);reserve=arg(op,4);reserve.operator==state && reserve.port=="value" || throw(ArgumentError("driver reserve state differs"))
            same(arg(op,1),arg(circuit,5)) && same(arg(op,2),arg(circuit,2)) || throw(ArgumentError("driver and circuit do not share actual voltage and current"))
            leaves=equation_source_leaves(candidate,balance,String(balance.root))
            storage=filter(x->x.source_operator==state && x.source_port=="rate" && x.coefficient==1,leaves)
            source=filter(x->x.source_operator==id && x.source_port=="value" && x.coefficient == -1,leaves)
            length(storage)==1 && length(source)==1 ||
                throw(ArgumentError("driver reserve equation is not connected to its actual rate"))
            iid=String(spec["inventory_id"]);pieces=Any[]
            for report in values(decompositions)
                get(report,"inventory","")==iid || continue
                append!(pieces,get(report,"pieces",Any[]))
            end
            function term(diagnostic)
                rows=filter(x->get(x,"source_operator","")==id && get(x,"diagnostic","")==diagnostic,pieces)
                length(rows)==1 || throw(ArgumentError("actual driver energy contribution is missing or ambiguous"));only(rows)
            end
            useful=term("signed_circuit_power_W");loss=term("driver_total_heat_W")
            Float64(useful["coefficient"])==-1 && Float64(loss["coefficient"])==-1 || throw(ArgumentError("driver contribution signs differ"))
            worst=0.0
            for sample in samples[2:end]
                trace=sample.operator_traces[id];ct=sample.equation_traces[circuit.id];p=String(op.root)*".";c=String(circuit.root)*"."
                draw=Float64(trace[p*"driver_resource_draw_W"]);delivered=Float64(trace[p*"signed_circuit_power_W"])
                heat=Float64(trace[p*"driver_total_heat_W"]);power=Float64(ct[c*"circuit_source_power_W"])
                all(isfinite,(draw,delivered,heat,power)) && draw>=0 && heat>=0 || throw(ArgumentError("driver power traces are invalid"))
                power>=0 || get(op.metadata,"reverse_power_model",nothing)=="dissipative_external_heat" ||
                    throw(ArgumentError("reverse circuit power lacks the connected dissipative model"))
                for (a,b) in ((draw,delivered+heat),(power,delivered))
                    rel=abs(a-b)/max(abs(a),abs(b),1e-12);rel<=tolerance || throw(ArgumentError("actual driver and circuit energy transfer differs"));worst=max(worst,rel)
                end
            end
            merge!(record,Dict("status"=>"computed","inventory"=>iid,"circuit_equation"=>circuit.id,
                "circuit_transfer_term"=>String(useful["id"]),"conversion_loss_term"=>String(loss["id"]),
                "maximum_relative_difference"=>worst,"basis"=>String(spec["basis"])))
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "partial" : "incomplete"),
        "exchanges"=>records,"issues"=>issues,"scope"=>"actual bounded driver reserve and circuit transfer only")
end
