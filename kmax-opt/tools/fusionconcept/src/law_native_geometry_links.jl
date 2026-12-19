"""Verify every native cell integral against actual connected mesh measures.

For each integral the candidate declares its geometric equation and basis.
The volume operand must be an actual connected source in the same cell space;
each accepted sample is checked against the assembled geometry. This supports
fixed or evolving geometry only when the supplied volume field follows it.
"""
function native_cell_integral_geometry_report(candidate::Candidate,samples::AbstractVector{<:Evaluation};tolerance::Real=1e-10)
    records=Dict{String,Any}[];issues=String[]
    for (opid,op) in candidate.operators
        nodes=[(name,node) for (name,node) in op.ast if node.op==:cell_integral]
        isempty(nodes) && continue
        declarations=get(op.metadata,"native_cell_integrals",nothing)
        declarations isa AbstractVector || return Dict{String,Any}("status"=>"incomplete","issues"=>["$opid: cell-integral geometry declarations are missing"])
        for (name,node) in nodes
            record=Dict{String,Any}("operator"=>opid,"node"=>name,"status"=>"incomplete");push!(records,record)
            try
                matched=filter(x->x isa AbstractDict && get(x,"node","")==name,declarations)
                length(matched)==1 || throw(ArgumentError("cell integral needs exactly one actual geometry declaration"))
                d=only(matched);geoid=get(d,"geometry_equation",nothing);basis=get(d,"basis",nothing)
                geoid isa AbstractString && !isempty(strip(geoid)) && basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
                    throw(ArgumentError("cell integral requires a geometry equation and basis"))
                length(node.args)==2 && startswith(String(node.args[2]),"\$") || throw(ArgumentError("cell volumes must be an actual connected input"))
                port=String(node.args[2])[2:end];edges=filter(e->e.target.operator==opid && e.target.port==port,candidate.connections)
                length(edges)==1 || throw(ArgumentError("cell volume input source is ambiguous"))
                source=only(edges).source;valueop=candidate.operators[source.operator];out=valueop.outputs[source.port].type.physical
                out.shape.location==:cells && isempty(out.shape.component_extents) || throw(ArgumentError("cell volumes must be scalar cell data"))
                unit_conversion_factor(out.unit,parse_si_unit("m^3"))
                geo=candidate.operators[String(geoid)];gnodes=[(n,x) for (n,x) in geo.ast if x.op==:spatial_balance]
                length(gnodes)==1 || throw(ArgumentError("cell-integral geometry is ambiguous"));gn,g=only(gnodes)
                startswith(String(g.args[1]),"\$") || throw(ArgumentError("geometry field connection is missing"))
                shape=geo.inputs[String(g.args[1])[2:end]].physical.shape
                shape.space==out.shape.space && shape.spatial_extents==out.shape.spatial_extents || throw(ArgumentError("cell-integral and mesh spaces differ"))
                leaf=(kind=:port,source_operator=source.operator,source_port=source.port,coefficient=1.0)
                worst=0.0
                for sample in samples
                    volumes=Float64.(vec(sample.equation_traces[String(geoid)][String(gn)*".cell_measures"]))
                    actual=vec(sample_source_matrix(candidate,op,sample,leaf,1,length(volumes),parse_si_unit("m^3")))
                    length(actual)==length(volumes) && all(i->isfinite(volumes[i]) && volumes[i]>0 && isfinite(actual[i]) && actual[i]>0,eachindex(volumes)) ||
                        throw(ArgumentError("cell-integral volume samples are invalid"))
                    for i in eachindex(volumes)
                        relative=abs(actual[i]-volumes[i])/max(abs(actual[i]),abs(volumes[i]),1e-300)
                        relative<=tolerance || throw(ArgumentError("integral volume is not the actual mesh measure"));worst=max(worst,relative)
                    end
                end
                merge!(record,Dict("status"=>"computed","geometry_equation"=>String(geoid),"basis"=>String(basis),"maximum_relative_difference"=>worst))
            catch err
                record["reason"]=sprint(showerror,err);push!(issues,"$opid.$name: $(record["reason"])")
            end
        end
        declared=Set(String(get(x,"node","")) for x in declarations if x isa AbstractDict)
        actual=Set(String(name) for (name,_) in nodes)
        declared==actual || push!(issues,"$opid: cell-integral geometry declaration coverage differs")
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "computed" : "incomplete"),
        "integrals"=>records,"issues"=>issues,"scope"=>"actual cell-integral volume source and mesh measures only")
end
