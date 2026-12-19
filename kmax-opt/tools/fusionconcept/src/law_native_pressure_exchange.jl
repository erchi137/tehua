"""Check the same actual pressure-gradient work in momentum and thermal equations.

This establishes only the connected pressure force and its thermal shares.
The kinetic energy counterpart and face work are independent obligations of
the complete system contract. It never creates an energy contribution.
"""
function native_pressure_exchange_report(candidate::Candidate,samples::AbstractVector{<:Evaluation};tolerance::Real=1e-10)
    records=Dict{String,Any}();issues=String[]
    function input_source(id,port)
        edges=filter(e->e.target.operator==id && e.target.port==port,candidate.connections)
        length(edges)==1 || throw(ArgumentError("pressure input connection is missing or ambiguous"))
        only(edges).source
    end
    same(a,b)=a.operator==b.operator && a.port==b.port
    for (id,work) in candidate.operators
        spec=get(work.metadata,"native_pressure_exchange",nothing);spec===nothing && continue
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            spec isa AbstractDict || throw(ArgumentError("pressure exchange declaration must be a table"))
            all(k->get(spec,k,nothing) isa AbstractString && !isempty(strip(spec[k])),
                ("momentum_equation","momentum_gradient_port","thermal_term","thermal_work_port","basis")) ||
                throw(ArgumentError("pressure exchange declaration is incomplete"))
            equations=get(spec,"thermal_equations",nothing)
            equations isa AbstractVector && length(equations)>=2 && length(unique(equations))==length(equations) ||
                throw(ArgumentError("pressure exchange needs distinct actual thermal equations"))
            work.kind==:ast && work.root!==nothing && work.ast[work.root].op==:dot || throw(ArgumentError("pressure work is not an actual vector dot product"))
            node=work.ast[work.root];length(node.args)==2 || throw(ArgumentError("pressure work operands are missing"))
            all(x->startswith(String(x),"\$"),node.args) || throw(ArgumentError("pressure work operands must be connected inputs"))
            operands=[input_source(id,String(x)[2:end]) for x in node.args]
            mid=String(spec["momentum_equation"]);m=candidate.operators[mid]
            m.kind==:equation || throw(ArgumentError("pressure momentum owner is not an equation"))
            gradient=input_source(mid,String(spec["momentum_gradient_port"]))
            velocity=input_source(mid,"velocity")
            count(x->same(x,gradient),operands)==1 && count(x->same(x,velocity),operands)==1 ||
                throw(ArgumentError("thermal work is not connected to actual momentum gradient and velocity"))
            mleaves=equation_source_leaves(candidate,m,String(m.ast[m.root].args[8]))
            matches=filter(x->x.kind==:port && x.source_operator==gradient.operator && x.source_port==gradient.port,mleaves)
            length(matches)==1 && only(matches).coefficient==-1.0 || throw(ArgumentError("momentum pressure force does not use the actual negative gradient"))
            geonode=m.ast[m.root];geonode.op==:spatial_balance || throw(ArgumentError("pressure momentum equation is not spatial"))
            checks=Any[]
            for eqid0 in equations
                eqid=String(eqid0);eq=candidate.operators[eqid]
                enode=eq.ast[eq.root];enode.op==:spatial_balance || throw(ArgumentError("thermal pressure equation is not spatial"))
                same(input_source(eqid,"velocity"),velocity) || throw(ArgumentError("thermal and momentum velocities differ"))
                for pos in (3,4)
                    a=String(geonode.args[pos]);b=String(enode.args[pos])
                    startswith(a,"\$") && startswith(b,"\$") || throw(ArgumentError("pressure geometry must use actual ports"))
                    same(input_source(mid,a[2:end]),input_source(eqid,b[2:end])) || throw(ArgumentError("pressure geometries differ"))
                end
                source=input_source(eqid,String(spec["thermal_work_port"]))
                source.operator==id && source.port=="value" || throw(ArgumentError("thermal equation is not connected to actual work"))
                ref=String(spec["thermal_term"]);haskey(eq.ast,ref) && eq.ast[ref].op==:multiply ||
                    throw(ArgumentError("thermal pressure work is not an actual share product"))
                leaves=equation_source_leaves(candidate,eq,String(enode.args[8]))
                length(filter(x->x.kind==:node && x.reference==ref && x.coefficient==1.0,leaves))==1 ||
                    throw(ArgumentError("thermal pressure share is not an actual positive source term"))
                push!(checks,(equation=eqid,node=ref))
            end
            leaf=(kind=:port,source_operator=id,source_port="value",coefficient=1.0)
            worst=0.0
            for sample in samples[2:end]
                volumes=Float64.(vec(sample.equation_traces[mid][String(m.root)*".cell_measures"]))
                expected=vec(sample_source_matrix(candidate,work,sample,leaf,1,length(volumes),parse_si_unit("W/m^3")))
                actual=zeros(length(volumes));magnitude=zeros(length(volumes))
                for c in checks
                    trace=get(sample.equation_traces,c.equation,nothing)
                    trace isa AbstractDict && haskey(trace,c.node) || throw(ArgumentError("actual thermal pressure trace is missing"))
                    values=Float64.(vec(trace[c.node]));length(values)==length(actual) && all(isfinite,values) || throw(ArgumentError("thermal pressure trace is invalid"))
                    actual .+= values;magnitude .+= abs.(values)
                end
                for i in eachindex(actual)
                    rel=abs(actual[i]-expected[i])/max(abs(expected[i]),magnitude[i],1e-300)
                    rel<=tolerance || throw(ArgumentError("thermal pressure shares do not reconstruct the actual momentum work"));worst=max(worst,rel)
                end
            end
            merge!(record,Dict("status"=>"computed","momentum_equation"=>mid,"thermal_equations"=>String.(equations),
                "maximum_relative_difference"=>worst,"basis"=>String(spec["basis"])))
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "partial" : "incomplete"),
        "exchanges"=>records,"issues"=>issues,"scope"=>"connected pressure gradient and actual thermal shares only")
end
