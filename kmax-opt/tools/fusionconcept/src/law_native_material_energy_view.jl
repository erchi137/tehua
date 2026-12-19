"""Verify explicitly declared material/energy state identities at all samples.

The source is an actual connected specific-energy output, and the declared
material and energy inventories must be unique real states on the same mesh.
This verifies a relation, not a second inventory or a complete boundary.
"""
function native_material_specific_energy_view_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},
                                                     material::AbstractDict,native::AbstractDict;tolerance::Real=1e-3)
    records=Dict{String,Any}();issues=String[]
    energy=merge(Dict{String,Any}(String(k)=>v for (k,v) in get(get(native,"spatial_energy_inventories",Dict()),"inventories",Dict())),
                 Dict{String,Any}(String(k)=>v for (k,v) in get(get(native,"pointwise_energy_inventories",Dict()),"inventories",Dict())))
    function connected(op,ref)
        startswith(ref,"\$") || throw(ArgumentError("specific-energy view geometry must use connected ports"))
        edges=filter(e->e.target.operator==op.id && e.target.port==ref[2:end],candidate.connections)
        length(edges)==1 || throw(ArgumentError("specific-energy geometry connection is ambiguous"));only(edges).source
    end
    for op in values(candidate.operators)
        haskey(op.metadata,"native_material_specific_energy_views") || continue
        specs=op.metadata["native_material_specific_energy_views"]
        specs isa AbstractVector || throw(ArgumentError("specific-energy views must be an array"))
        for spec in specs
            id=String(get(spec,"id",""));!isempty(id) && !haskey(records,id) || throw(ArgumentError("specific-energy view id is absent or duplicated"))
            record=Dict{String,Any}("status"=>"incomplete");records[id]=record
            try
                fields=("material_inventory","energy_inventory","specific_energy_operator","specific_energy_port","basis")
                all(k->get(spec,k,nothing) isa AbstractString && !isempty(strip(spec[k])) && lowercase(strip(spec[k]))!="unknown",fields) ||
                    throw(ArgumentError("specific-energy view needs actual inventories, source and basis"))
                mid=String(spec["material_inventory"]);eid=String(spec["energy_inventory"])
                haskey(material["inventories"],mid) && haskey(energy,eid) || throw(ArgumentError("specific-energy inventory is missing"))
                m=material["inventories"][mid];e=energy[eid]
                get(m,"status","")=="computed" && get(e,"status","")=="computed" && get(m,"quantity","")=="number" ||
                    throw(ArgumentError("specific-energy view requires actual number and energy inventories"))
                ms=String(m["state_operator"]);es=String(e["state_operator"]);ms!=es || throw(ArgumentError("material and energy states must be distinct"))
                mop=candidate.operators[ms];eop=candidate.operators[es];mt=mop.outputs["value"].type.physical;et=eop.outputs["value"].type.physical
                mt.shape.location==:cells && et.shape.location==:cells && isempty(mt.shape.component_extents) && isempty(et.shape.component_extents) &&
                    mt.shape.space==et.shape.space && mt.shape.spatial_extents==et.shape.spatial_extents || throw(ArgumentError("specific-energy states do not share scalar cell space"))
                mf=unit_conversion_factor(mt.unit,parse_si_unit("1/m^3"));ef=unit_conversion_factor(et.unit,parse_si_unit("J/m^3"))
                mgeo=String(m["geometry_equation"]);egeo=haskey(e,"geometry_equation") ? String(e["geometry_equation"]) : String(e["equation"])
                mg=candidate.operators[mgeo];eg=candidate.operators[egeo]
                mnodes=[(n,x) for (n,x) in mg.ast if x.op==:spatial_balance];enodes=[(n,x) for (n,x) in eg.ast if x.op==:spatial_balance]
                length(mnodes)==length(enodes)==1 || throw(ArgumentError("specific-energy geometries are ambiguous"))
                mn,mnode=only(mnodes);en,enode=only(enodes)
                for pos in (3,4)
                    a=connected(mg,String(mnode.args[pos]));b=connected(eg,String(enode.args[pos]))
                    a.operator==b.operator && a.port==b.port || throw(ArgumentError("specific-energy geometry connections differ"))
                end
                sid=String(spec["specific_energy_operator"]);port=String(spec["specific_energy_port"]);source=candidate.operators[sid]
                haskey(source.outputs,port) || throw(ArgumentError("specific-energy source output is missing"))
                unit_conversion_factor(source.outputs[port].type.physical.unit,parse_si_unit("J"))
                leaf=(kind=:port,source_operator=sid,source_port=port,coefficient=1.0);worst=0.0;steps=Dict{String,Any}[]
                for sample in samples
                    mb=only(filter(b->b.operator_id==ms,sample.state_index.blocks));eb=only(filter(b->b.operator_id==es,sample.state_index.blocks))
                    mval=Float64.(sample.y[mb.value_range]).*mf;eval=Float64.(sample.y[eb.value_range]).*ef
                    mv=Float64.(vec(sample.equation_traces[mgeo][mn*".cell_measures"]));ev=Float64.(vec(sample.equation_traces[egeo][en*".cell_measures"]))
                    length(mval)==length(eval)==length(mv)==length(ev) || throw(ArgumentError("specific-energy sample shape differs"))
                    all(i->isfinite(mv[i]) && mv[i]>0 && isapprox(mv[i],ev[i];rtol=1e-12,atol=0),eachindex(mv)) ||
                        throw(ArgumentError("specific-energy geometry traces differ"))
                    specific=vec(sample_source_matrix(candidate,op,sample,leaf,1,length(mval),parse_si_unit("J")));localworst=0.0
                    for i in eachindex(mval)
                        all(isfinite,(mval[i],eval[i],specific[i])) && mval[i]>=0 && eval[i]>=0 && specific[i]>0 || throw(ArgumentError("specific-energy state is outside its declared domain"))
                        expected=mval[i]*specific[i];relative=abs(eval[i]-expected)/max(abs(eval[i]),abs(expected),1e-300)
                        localworst=max(localworst,relative)
                    end
                    worst=max(worst,localworst);push!(steps,Dict("time_s"=>sample.time,"maximum_relative_difference"=>localworst))
                end
                merge!(record,Dict("material_inventory"=>mid,"energy_inventory"=>eid,"basis"=>String(spec["basis"]),
                    "maximum_relative_difference"=>worst,"samples"=>steps))
                worst<=tolerance || throw(ArgumentError("specific-energy identity differs at an actual cell or step"))
                record["status"]="computed"
            catch err
                record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
            end
        end
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "computed" : "incomplete"),
        "views"=>records,"issues"=>issues,"scope"=>"declared actual material-to-energy state identities only")
end
