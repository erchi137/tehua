"""Actual frozen-resource residuals for a native declared inventory snapshot.

The projection is the same explicit resource identity mapping used by the
production resource check. Scales here condition Newton's search only; the
unchanged production check decides final resource acceptance.
"""
function native_frozen_resource_residuals(snapshot::AbstractDict, contract::AbstractDict; identity_projection=nothing)
    get(snapshot,"status","")=="computed" || throw(ArgumentError("actual resource snapshot is unavailable"))
    refs=contract["inventories_start_J"];mrefs=contract["species_inventory_start_particles"]
    energy=snapshot["energy_J"];material=snapshot["material"]
    ep=identity_projection===nothing ? Dict(String(k)=>[String(get(get(contract,"energy_inventory_identity",Dict()),k,k))] for k in keys(refs)) : identity_projection["energy_components"]
    mp=identity_projection===nothing ? Dict(String(k)=>[String(get(get(contract,"material_inventory_identity",Dict()),k,k))] for k in keys(mrefs)) : identity_projection["material_components"]
    extra=identity_projection===nothing ? Dict() : identity_projection["additional_energy_reference_J"]
    relations=identity_projection===nothing ? Dict() : identity_projection["derived_material_relations"]
    energy_actual=Dict(String(k)=>sum(Float64(energy[id]) for id in ids) for (k,ids) in ep)
    function number(id)
        item=material[id]
        factor=unit_conversion_factor(parse_si_unit(String(item["unit"])),parse_si_unit("1"))
        Float64(item["value"])*factor
    end
    material_actual=Dict(String(k)=>sum(number(id) for id in ids) for (k,ids) in mp)
    escale=max(sum((abs(Float64(x)) for x in values(refs));init=0.0),
               sum((abs(Float64(x["value_J"])) for x in values(extra));init=0.0),1.0)
    mscale=max(maximum((abs(Float64(x)) for x in values(mrefs));init=0.0),1.0)
    labels=String[];residuals=Float64[];grouped=Set{String}()
    function record(label,actual,target,scale)
        all(isfinite,(actual,target,scale)) && scale>0 || throw(ArgumentError("resource constraint has nonfinite value or scale"))
        push!(labels,label);push!(residuals,(Float64(actual)-Float64(target))/Float64(scale))
    end
    for key in sort!(String.(collect(keys(contract))))
        endswith(key,"_definition") || continue
        prefix=key[1:end-length("_definition")];budgetkey=prefix*"_budget_J"
        haskey(contract,budgetkey) || continue
        members=strip.(split(String(contract[key]),'+'));union!(grouped,members)
        total=sum(energy_actual[id] for id in members)
        upper=Float64(contract[budgetkey])+Float64(get(contract,prefix*"_roundoff_J",0.0))
        violation=total<0 ? total : total>upper ? total-upper : 0.0
        record("energy_group:"*prefix,violation,0.0,max(abs(upper),1e-300))
    end
    for key in sort!(String.(collect(keys(refs))))
        key in grouped && continue
        target=Float64(refs[key]);record("energy:"*key,energy_actual[key],target,target==0 ? escale : abs(target))
    end
    for key in sort!(String.(collect(keys(mrefs))))
        target=Float64(mrefs[key]);record("material:"*key,material_actual[key],target,target==0 ? mscale : abs(target))
    end
    for id in sort!(String.(collect(keys(extra))))
        target=Float64(extra[id]["value_J"]);record("additional:"*id,Float64(energy[id]),target,target==0 ? escale : abs(target))
    end
    for id in sort!(String.(collect(keys(relations))))
        expected=sum(Float64(weight)*number(part) for (part,weight) in relations[id]["components"])
        record("relation:"*id,number(id),expected,max(abs(expected),mscale*eps(Float64)))
    end
    (labels=labels,residuals=residuals)
end

"""Find state coordinates mathematically forced to zero by nonnegative totals.

Only when every declared component maps to an actual nonnegative state already
at zero is the state fixed. Nonzero totals retain all spatial redistribution
degrees of freedom. Unknown or signed ownership never receives this shortcut.
"""
function native_zero_resource_coordinates(candidate::Candidate, sample::Evaluation, contract::AbstractDict; identity_projection=nothing)
    projection=identity_projection
    projection isa AbstractDict || return Int[]
    state_for_id=Dict{String,String}()
    function state_from_equation(eqid,spatial)
        eq=candidate.operators[eqid];root=eq.ast[eq.root]
        ref=spatial ? String(root.args[1]) : String(root.args[1])
        startswith(ref,"\$") || return nothing
        edges=filter(e->e.target.operator==eqid && e.target.port==ref[2:end],candidate.connections)
        length(edges)==1 || return nothing
        src=only(edges).source;op=candidate.operators[src.operator]
        op.kind==:state && src.port==(spatial ? "value" : "rate") ? op.id : nothing
    end
    for (id,d) in native_inventory_declarations(candidate)
        state=state_from_equation(String(d["equation"]),false);state===nothing || (state_for_id[String(id)]=state)
    end
    for (id,d) in native_spatial_material_source_declarations(candidate)
        state=state_from_equation(String(d["equation"]),true);state===nothing || (state_for_id[String(id)]=state)
    end
    for (id,d) in native_spatial_energy_inventory_declarations(candidate)
        state=state_from_equation(String(d["equation"]),true);state===nothing || (state_for_id[String(id)]=state)
    end
    for (id,d) in native_pointwise_energy_inventory_declarations(candidate)
        state=state_from_equation(String(d["equation"]),false);state===nothing || (state_for_id[String(id)]=state)
    end
    for (id,d) in native_derived_energy_inventory_declarations(candidate)
        sid=String(d["source_operator"])
        candidate.operators[sid].kind==:state && get(d,"source_port","")=="value" && (state_for_id[String(id)]=sid)
    end
    zero_groups=Vector{Vector{String}}()
    for (key,ids) in projection["material_components"]
        Float64(contract["species_inventory_start_particles"][key])==0 && push!(zero_groups,String.(ids))
    end
    for (key,ids) in projection["energy_components"]
        Float64(contract["inventories_start_J"][key])==0 && push!(zero_groups,String.(ids))
    end
    for (id,entry) in projection["additional_energy_reference_J"]
        Float64(entry["value_J"])==0 && push!(zero_groups,[String(id)])
    end
    # An explicitly derived nonnegative material inventory is also forced to
    # zero during this frozen-resource solve when every positively weighted
    # component belongs to an actual zero-reference group. This is a logical
    # consequence of the declared relation, not a numerical zero allowance;
    # the state remains dynamic in the subsequent trajectory.
    zero_material=Set{String}()
    for (key,ids) in projection["material_components"]
        Float64(contract["species_inventory_start_particles"][key])==0 || continue
        all(id->haskey(state_for_id,String(id)),ids) || continue
        blocks=[only(filter(b->b.operator_id==state_for_id[String(id)],sample.state_index.blocks)) for id in ids]
        all(b->b.physical_domain==:nonnegative && all(iszero,sample.y[b.value_range]),blocks) || continue
        union!(zero_material,String.(ids))
    end
    for (id,relation) in get(projection,"derived_material_relations",Dict())
        relation isa AbstractDict || continue
        parts=get(relation,"components",nothing);parts isa AbstractDict && !isempty(parts) || continue
        all(w->w isa Real && isfinite(w) && w>0,values(parts)) || continue
        all(k->String(k) in zero_material,keys(parts)) || continue
        haskey(state_for_id,String(id)) || continue
        block=only(filter(b->b.operator_id==state_for_id[String(id)],sample.state_index.blocks))
        block.physical_domain==:nonnegative && all(iszero,sample.y[block.value_range]) || continue
        push!(zero_groups,[String(id)])
    end
    fixed=Int[]
    for ids in zero_groups
        all(id->haskey(state_for_id,id),ids) || continue
        blocks=[only(filter(b->b.operator_id==state_for_id[id],sample.state_index.blocks)) for id in ids]
        all(b->b.physical_domain==:nonnegative && all(iszero,sample.y[b.value_range]),blocks) || continue
        for b in blocks;append!(fixed,b.value_range);end
    end
    sort!(unique(fixed))
end
