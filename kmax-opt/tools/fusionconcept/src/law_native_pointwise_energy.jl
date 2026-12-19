"""Read explicitly declared energy inventories from actual pointwise equations."""
function native_pointwise_energy_inventory_declarations(candidate::Candidate)
    result=Dict{String,Any}()
    for (eq,op) in candidate.operators
        haskey(op.metadata,"native_pointwise_energy_inventory") || continue
        op.kind==:equation || throw(ArgumentError("pointwise energy inventory must be declared by its equation"))
        item=op.metadata["native_pointwise_energy_inventory"]
        item isa AbstractDict || throw(ArgumentError("pointwise energy inventory declaration must be a table"))
        id=String(get(item,"id",""));!isempty(id) && !haskey(result,id) || throw(ArgumentError("pointwise energy inventory id is missing or duplicated"))
        haskey(item,"equation") && String(item["equation"])!=eq && throw(ArgumentError("pointwise energy equation differs from declaring operator"))
        result[id]=merge(Dict{String,Any}(String(k)=>v for (k,v) in item),Dict("equation"=>eq))
    end
    result
end

"""Snapshot individually declared native inventories at one actual state.

The keys and owners come from candidate declarations, never fixed physical
roles. This is an initial-resource view, not proof of trajectory balance.
"""
function native_initial_inventory_snapshot(candidate::Candidate,sample::Evaluation)
    sample.candidate_id==candidate.id || throw(ArgumentError("initial inventory sample belongs to another candidate"))
    contract=native_system_energy_contract(candidate)
    contract isa AbstractDict || throw(ArgumentError("initial inventory snapshot needs the declared system contract"))
    energy=Dict{String,Float64}();material=Dict{String,Any}();owners=Set{String}();states=Set{String}()
    function claim(id,owner,state=nothing)
        !isempty(strip(id)) && !isempty(strip(owner)) && !(id in keys(energy)) && !(owner in owners) ||
            throw(ArgumentError("initial energy inventory id or owner is absent or repeated"))
        push!(owners,owner)
        if state!==nothing
            String(state) in states && throw(ArgumentError("initial energy state is claimed twice"))
            push!(states,String(state))
        end
    end
    function integrate(stateid,geoid,target)
        haskey(candidate.operators,stateid) && haskey(candidate.operators,geoid) || throw(ArgumentError("inventory state or geometry is absent"))
        state=candidate.operators[stateid];state.kind==:state || throw(ArgumentError("inventory source is not a state"))
        shape=state.outputs["value"].type.physical.shape
        shape.location==:cells && isempty(shape.component_extents) || throw(ArgumentError("initial inventory requires scalar cells"))
        geo=candidate.operators[geoid];nodes=[(name,node) for (name,node) in geo.ast if node.op==:spatial_balance]
        length(nodes)==1 || throw(ArgumentError("initial inventory geometry is ambiguous"));name,node=only(nodes)
        startswith(String(node.args[1]),"\$") && startswith(String(node.args[3]),"\$") || throw(ArgumentError("initial inventory geometry ports are not connected"))
        field=geo.inputs[String(node.args[1])[2:end]].physical.shape;coords=geo.inputs[String(node.args[3])[2:end]].physical.shape
        field.location==:cells && field.space==shape.space && field.spatial_extents==shape.spatial_extents &&
            coords.location==:vertices && coords.space==shape.space && length(coords.component_extents)==1 ||
            throw(ArgumentError("initial inventory geometry and state spaces differ"))
        for position in (1,3,4)
            ref=String(node.args[position]);startswith(ref,"\$") || throw(ArgumentError("geometry source must use a connected port"))
            count(e->e.target.operator==geoid && e.target.port==ref[2:end],candidate.connections)==1 || throw(ArgumentError("initial inventory geometry connection is ambiguous"))
        end
        dim=only(coords.component_extents);dim in (2,3) || throw(ArgumentError("initial inventory geometry dimension is unsupported"))
        factor=unit_conversion_factor(unit_multiply(state.outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim)),parse_si_unit(target))
        block=only(filter(b->b.operator_id==stateid,sample.state_index.blocks));q=Float64.(sample.y[block.value_range])
        vol=Float64.(vec(sample.equation_traces[geoid][String(name)*".cell_measures"]))
        length(q)==length(vol) && all(isfinite,q) && all(x->isfinite(x)&&x>0,vol) || throw(ArgumentError("initial inventory state or cell measures are invalid"))
        sum(q.*vol)*factor
    end
    function state_for_pointwise(eq)
        op=candidate.operators[eq];root=op.ast[op.root]
        root.op==:subtract && length(root.args)==2 && startswith(String(root.args[1]),"\$") ||
            throw(ArgumentError("initial pointwise inventory equation is unsupported"))
        port=String(root.args[1])[2:end];edges=filter(e->e.target.operator==eq && e.target.port==port,candidate.connections)
        length(edges)==1 && only(edges).source.port=="rate" || throw(ArgumentError("initial inventory state-rate source is ambiguous"))
        only(edges).source.operator
    end
    for (id,d) in native_spatial_energy_inventory_declarations(candidate)
        eq=String(d["equation"]);op=candidate.operators[eq];node=only([n for n in values(op.ast) if n.op==:spatial_balance])
        port=String(node.args[1])[2:end];edges=filter(e->e.target.operator==eq && e.target.port==port,candidate.connections)
        length(edges)==1 && only(edges).source.port=="value" || throw(ArgumentError("spatial energy state connection is ambiguous"))
        state=only(edges).source.operator;owner=String(get(d,"owner",""));claim(String(id),owner,state)
        energy[String(id)]=integrate(state,eq,"J")
    end
    for (id,d) in native_pointwise_energy_inventory_declarations(candidate)
        eq=String(d["equation"]);state=state_for_pointwise(eq);owner=String(get(d,"owner",""));claim(String(id),owner,state)
        energy[String(id)]=integrate(state,String(d["geometry_equation"]),"J")
    end
    for (id,d) in native_derived_energy_inventory_declarations(candidate)
        sid=String(d["source_operator"]);port=String(d["source_port"]);owner=String(get(d,"owner",""));claim(String(id),owner)
        op=candidate.operators[sid];leaf=(kind=:port,source_operator=sid,source_port=port,coefficient=1.0)
        energy[String(id)]=only(sample_source_matrix(candidate,op,sample,leaf,1,1,parse_si_unit("J")))
    end
    for (id,d) in native_component_energy_declarations(candidate)
        owner=String(get(d,"owner",""));claim(String(id),owner)
        energy[String(id)]=_native_typed_component_diagnostic(candidate,sample,String(d["equation"]),
            String(d["primitive_node"]),String(d["inventory_diagnostic"]),"J")
    end
    for (fieldid,field) in candidate.operators
        d=get(field.metadata,"native_magnetic_energy",nothing);d===nothing && continue
        d isa AbstractDict && field.kind==:ast && field.root!==nothing && field.ast[field.root].op==:em_field_biot_savart ||
            throw(ArgumentError("initial magnetic inventory does not use the actual Green field"))
        all(k->get(d,k,nothing) isa AbstractString && !isempty(strip(d[k])),("self_id","self_owner","mutual_id","mutual_owner")) ||
            throw(ArgumentError("initial magnetic ownership is incomplete"))
        trace=get(sample.operator_traces,fieldid,nothing);prefix=String(field.root)*"."
        trace isa AbstractDict && get(trace,prefix*"field_boundary_model","")=="free space; field decays at infinity" ||
            throw(ArgumentError("initial magnetic field trace or boundary model is missing"))
        self=Float64(trace[prefix*"plasma_self_energy_green_all_space_J"])
        mutual=Float64(trace[prefix*"coil_plasma_mutual_energy_green_all_space_J"])
        psi=Float64(trace[prefix*"plasma_coil_flux_linkage_Wb"])
        ref=String(field.ast[field.root].args[4]);startswith(ref,"\$") || throw(ArgumentError("magnetic coil current must be connected"))
        edges=filter(e->e.target.operator==fieldid && e.target.port==ref[2:end],candidate.connections)
        length(edges)==1 && only(edges).source.port=="value" || throw(ArgumentError("initial coil current connection is ambiguous"))
        currentref=only(edges).source;currentop=candidate.operators[currentref.operator]
        currentop.kind==:state || throw(ArgumentError("initial coil current must be a state"))
        block=only(filter(b->b.operator_id==currentref.operator,sample.state_index.blocks))
        current=only(Float64.(sample.y[block.value_range]))*unit_conversion_factor(currentop.outputs["value"].type.physical.unit,parse_si_unit("A"))
        all(isfinite,(self,mutual,psi,current)) && self>=0 &&
            abs(mutual-current*psi)<=1e-10*max(abs(mutual),abs(current*psi),1e-12) ||
            throw(ArgumentError("initial magnetic self/mutual energies are inconsistent"))
        claim(String(d["self_id"]),String(d["self_owner"]));energy[String(d["self_id"])]=self
        claim(String(d["mutual_id"]),String(d["mutual_owner"]));energy[String(d["mutual_id"])]=mutual
    end
    claims=get(contract,"component_claims",nothing)
    claims isa AbstractDict && Set(String.(keys(claims)))==Set(keys(energy)) || throw(ArgumentError("initial energy claims do not cover actual declared inventories"))
    components=String[]
    for item in values(claims)
        item isa AbstractDict || throw(ArgumentError("initial ownership claim is invalid"))
        parts=get(item,"components",nothing);parts isa AbstractVector && !isempty(parts) && all(x->x isa AbstractString && !isempty(strip(x)),parts) ||
            throw(ArgumentError("initial ownership needs explicit physical components"))
        append!(components,String.(parts))
    end
    length(unique(components))==length(components) || throw(ArgumentError("initial physical energy component is owned twice"))
    coverage=get(contract,"state_coverage",nothing)
    coverage isa AbstractDict && Set(String.(keys(coverage)))==Set(b.operator_id for b in sample.state_index.blocks) ||
        throw(ArgumentError("initial energy coverage does not cover the actual state index"))
    for (id,d) in native_inventory_declarations(candidate)
        eq=String(d["equation"]);state=state_for_pointwise(eq);unit=String(d["unit"])
        material[String(id)]=Dict("quantity"=>String(d["quantity"]),"unit"=>unit,
            "species"=>get(d,"species","unknown"),"value"=>integrate(state,String(d["geometry_equation"]),unit))
    end
    for (eq,op) in candidate.operators
        haskey(op.metadata,"native_spatial_material_inventory") || continue
        d=op.metadata["native_spatial_material_inventory"];node=only([n for n in values(op.ast) if n.op==:spatial_balance])
        port=String(node.args[1])[2:end];edge=only(filter(e->e.target.operator==eq && e.target.port==port,candidate.connections))
        id=String(get(d,"id",eq));haskey(material,id) && throw(ArgumentError("initial material inventory id is duplicated"))
        unit=String(d["unit"]);material[id]=Dict("quantity"=>String(d["quantity"]),"unit"=>unit,
            "species"=>get(d,"species","unknown"),"value"=>integrate(edge.source.operator,eq,unit))
    end
    isempty(energy) && throw(ArgumentError("no declared initial energy inventory"))
    Dict{String,Any}("status"=>"computed","energy_J"=>energy,"material"=>material,
        "scope"=>"actual initial inventories only; full trajectory and physical system completeness are not inferred")
end

"""Integrate actual pointwise energy and its per-step physical source terms.

This adapter supplies only individually measured contributions. Physical
categories, boundary links, interaction ownership and whole-system acceptance
remain the responsibility of the same shared system contract as spatial energy.
"""
function native_pointwise_energy_inventory_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},
                                                   declarations::AbstractDict;pointwise=nothing,tolerance::Real=1e-2)
    pointwise===nothing && (pointwise=native_pointwise_balance_report(candidate,samples;tolerance=tolerance))
    inputs=Dict{String,Any}()
    for (id,d) in declarations
        d isa AbstractDict || throw(ArgumentError("pointwise energy declaration must be a table"))
        all(k->haskey(d,k) && d[k] isa AbstractString && !isempty(strip(d[k])) && lowercase(strip(d[k]))!="unknown",
            ("equation","geometry_equation","owner","basis")) || throw(ArgumentError("pointwise energy needs equation, geometry, owner and basis"))
        inputs[String(id)]=Dict("equation"=>String(d["equation"]),"geometry_equation"=>String(d["geometry_equation"]),
            "quantity"=>"energy","unit"=>"J","owner"=>String(d["owner"]),"basis"=>String(d["basis"]))
    end
    inventories=native_declared_inventory_report(candidate,samples,inputs;tolerance,pointwise)
    records=Dict{String,Any}();issues=String[];widths=diff([s.time for s in samples])
    for (id,d) in inputs
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            inv=get(get(inventories,"inventories",Dict()),id,nothing)
            inv isa AbstractDict && get(inv,"status","")=="computed" || throw(ArgumentError("actual pointwise energy inventory is incomplete"))
            eq=String(d["equation"]);p=pointwise["equations"][eq];steps=get(p,"process_steps",nothing)
            steps isa AbstractVector && length(steps)==length(widths) || throw(ArgumentError("actual pointwise energy source samples are missing"))
            geoid=String(d["geometry_equation"]);geo=candidate.operators[geoid]
            nodes=[(name,node) for (name,node) in geo.ast if node.op==:spatial_balance]
            length(nodes)==1 || throw(ArgumentError("pointwise energy geometry is ambiguous"));name,node=only(nodes)
            coords=geo.inputs[String(node.args[3])[2:end]].physical.shape;dim=only(coords.component_extents)
            state=candidate.operators[String(inv["state_operator"])]
            factor=unit_conversion_factor(unit_multiply(state.outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim)),parse_si_unit("J"))
            terms=Dict{String,Any}[];perstep=Dict{String,Any}[];inventory_samples=Dict{String,Any}[]
            for sample in samples
                block=only(filter(b->b.operator_id==state.id,sample.state_index.blocks))
                values=Float64.(sample.y[block.value_range]);volume=Float64.(vec(sample.equation_traces[geoid][String(name)*".cell_measures"]))
                length(values)==length(volume) || throw(DimensionMismatch("pointwise energy state and geometry differ"))
                push!(inventory_samples,Dict("time_s"=>sample.time,"value_J"=>sum(values.*volume)*factor))
            end
            for term in p["source_terms"]
                tid=String(term["id"])
                tid==get(get(inv,"moving_geometry",Dict()),"dilution_term_id",nothing) && continue
                amount=Float64(inv["signed_sources"][tid])
                push!(terms,Dict("id"=>tid,"lineage"=>String(term["lineage"]),"reference"=>String(term["reference"]),
                    "source_operator"=>String(term["source_operator"]),"source_port"=>String(term["source_port"]),"amount_J"=>amount))
            end
            for k in eachindex(widths)
                sample=samples[k+1];row=steps[k];Float64(row["time_s"])==sample.time || throw(ArgumentError("pointwise energy sample time differs"))
                volume=Float64.(vec(sample.equation_traces[geoid][String(name)*".cell_measures"]))
                rates=Dict{String,Float64}()
                for term in terms
                    values=Float64.(row["source_rates"][term["id"]]);length(values)==length(volume) || throw(DimensionMismatch("pointwise energy source and geometry differ"))
                    rates[term["id"]]=sum(values.*volume)*factor
                end
                push!(perstep,Dict("time_s"=>sample.time,"source_rates_W"=>rates))
            end
            for term in terms
                integrated=sum(perstep[k]["source_rates_W"][term["id"]]*widths[k] for k in eachindex(widths))
                abs(integrated-term["amount_J"])<=1e-10*max(abs(integrated),abs(term["amount_J"]),1e-12) ||
                    throw(ArgumentError("pointwise energy source does not match actual per-step integral"))
            end
            merge!(record,Dict("status"=>"computed","equation"=>eq,"state_operator"=>String(inv["state_operator"]),
                "geometry_equation"=>geoid,"owner"=>String(d["owner"]),"basis"=>String(d["basis"]),"unit"=>"J",
                "initial_J"=>Float64(inv["initial"]),"final_J"=>Float64(inv["final"]),
                "process_terms"=>terms,"per_step"=>perstep,"inventory_samples"=>inventory_samples))
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),
        "inventories"=>records,"issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"declared pointwise energy and connected physical sources on sampled geometry; no complete system inferred")
end
