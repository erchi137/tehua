"""Verify actual reaction-to-energy products and their declared total per event.

Only explicitly connected direct products on the same fixed cell geometry are
accepted. Every release contribution for each active reaction must be linked;
the sum of the actual specific-energy outputs must equal an explicit typed
total. This is a declared model assumption, not experimental validation.
"""
function native_reaction_energy_links(candidate::Candidate,samples::AbstractVector{<:Evaluation},native::AbstractDict,
                                      material::AbstractDict,reactions::AbstractDict,contract::AbstractDict;
                                      prevalidated=Dict{String,Any}[],include_zero::Bool=false)
    active=Dict{String,Any}()
    for (mid,inv) in material["inventories"],source in get(inv,"declared_source_classifications",Any[])
        get(source,"category","")=="reaction" && (include_zero || get(source,"in",0.0)!=0 || get(source,"out",0.0)!=0) || continue
        process=String(source["process"]);line=String(source["lineage"])
        found=filter(x->get(x,"status","")=="computed" && get(x,"process","")==process &&
            haskey(get(x,"signed_contributions",Dict()),String(mid)*"/"*line),collect(values(get(reactions,"reactions",Dict()))))
        length(found)==1 || throw(ArgumentError("nonzero material reaction lacks its unique actual participant balance"))
        if haskey(active,process)
            active[process]["reaction"]==only(found) || throw(ArgumentError("reaction process has conflicting participant balances"))
        else
            active[process]=Dict{String,Any}("reaction"=>only(found),"geometry_inventory"=>String(mid))
        end
    end
    isempty(active) && return Dict{String,Any}[]
    links=get(contract,"reaction_energy_links",nothing);totals=get(contract,"reaction_energy_totals",nothing)
    links isa AbstractVector && totals isa AbstractDict || throw(ArgumentError("nonzero reaction requires declared event-to-energy links and event totals"))
    Set(String.(keys(totals)))==Set(keys(active)) || throw(ArgumentError("reaction energy totals must cover the actual active reactions"))
    sp=get(get(native,"spatial_energy_inventories",Dict()),"inventories",Dict())
    pw=get(get(native,"pointwise_energy_inventories",Dict()),"inventories",Dict())
    isempty(intersect(Set(keys(sp)),Set(keys(pw)))) || throw(ArgumentError("reaction energy inventory id is duplicated"))
    owned=merge(Dict{String,Any}(String(k)=>v for (k,v) in sp),Dict{String,Any}(String(k)=>v for (k,v) in pw))
    declared=get(contract,"contributions",nothing);declared isa AbstractVector || throw(ArgumentError("energy contribution classifications are missing"))
    releasekeys=Set{Tuple{String,String,String}}()
    for c in declared
        c isa AbstractDict && get(c,"kind","")=="release" && haskey(active,String(get(c,"process",""))) || continue
        push!(releasekeys,(String(c["process"]),String(c["inventory"]),String(c["term"])))
    end
    seen=Set{Tuple{String,String,String}}();specifics=Dict{String,Vector{Any}}(p=>Any[] for p in keys(active));records=Dict{String,Any}[]
    for item in prevalidated
        all(k->haskey(item,k),("reaction_process","energy_inventory","energy_term","channel","specific_energy_J","basis")) ||
            throw(ArgumentError("prevalidated reaction energy association is incomplete"))
        process=String(item["reaction_process"]);key=(process,String(item["energy_inventory"]),String(item["energy_term"]))
        haskey(active,process) && key in releasekeys && !(key in seen) || throw(ArgumentError("prevalidated reaction release is absent or repeated"))
        q=Float64(item["specific_energy_J"]);isfinite(q) && q>0 || throw(ArgumentError("prevalidated reaction energy is invalid"))
        ref=material["inventories"][active[process]["geometry_inventory"]]
        state=candidate.operators[String(ref["state_operator"])];nc=prod(state.outputs["value"].type.physical.shape.spatial_extents)
        push!(specifics[process],(channel=String(item["channel"]),samples=[fill(q,nc) for _ in samples[2:end]]))
        push!(seen,key);push!(records,item)
    end
    function connected(op,ref)
        startswith(ref,"\$") || throw(ArgumentError("reaction energy operands must be connected inputs"))
        edges=filter(e->e.target.operator==op.id && e.target.port==ref[2:end],candidate.connections)
        length(edges)==1 || throw(ArgumentError("reaction energy input is ambiguous"));only(edges).source
    end
    reaction_declarations=native_reaction_declarations(candidate)
    for (process,info) in active
        reaction=info["reaction"];sourceid=String(reaction["source_operator"])
        haskey(reaction_declarations,sourceid) || throw(ArgumentError("reaction participant declaration is missing"))
        declaration=reaction_declarations[sourceid]
        String(declaration["process"])==process || throw(ArgumentError("reaction participant process differs"))
        ref=material["inventories"][info["geometry_inventory"]];refid=String(ref["geometry_equation"]);refop=candidate.operators[refid]
        refnodes=[(n,x) for (n,x) in refop.ast if x.op==:spatial_balance];length(refnodes)==1 || throw(ArgumentError("reaction reference geometry is ambiguous"))
        refname,refnode=only(refnodes);members=Any[]
        for member in declaration["members"]
            iid=String(member["inventory"]);inv=material["inventories"][iid]
            get(inv,"quantity","")=="number" || throw(ArgumentError("reaction pointwise balance requires particle-number inventories"))
            eqid=String(inv["equation"]);op=candidate.operators[eqid]
            if haskey(op.metadata,"native_inventory")
                root=op.ast[op.root];leaves=equation_source_leaves(candidate,op,String(root.args[2]))
            else
                eq=native["equations"][eqid];node=op.ast[String(eq["primitive_node"])];leaves=equation_source_leaves(candidate,op,String(node.args[8]))
            end
            found=filter(x->x.trail==String(member["lineage"]),leaves)
            length(found)==1 && only(found).source_operator==sourceid && only(found).source_port==reaction["source_port"] ||
                throw(ArgumentError("reaction participant is not connected to its actual common rate"))
            geoid=String(inv["geometry_equation"]);geo=candidate.operators[geoid]
            nodes=[(n,x) for (n,x) in geo.ast if x.op==:spatial_balance];length(nodes)==1 || throw(ArgumentError("reaction participant geometry is ambiguous"))
            name,node=only(nodes)
            for pos in (3,4)
                a=connected(refop,String(refnode.args[pos]));b=connected(geo,String(node.args[pos]))
                a.operator==b.operator && a.port==b.port || throw(ArgumentError("reaction participants use different connected geometry"))
            end
            push!(members,(op=op,leaf=only(found),weight=Float64(member["weight"]),geometry=geoid,node=name,
                coefficient=get(member,"coefficient",nothing)))
        end
        for sample in samples[2:end]
            volume=Float64.(vec(sample.equation_traces[refid][refname*".cell_measures"]));nc=length(volume);rates=Vector{Vector{Float64}}()
            eventleaf=(kind=:port,source_operator=sourceid,source_port=String(reaction["source_port"]),coefficient=1.0)
            events=include_zero ? vec(sample_source_matrix(candidate,refop,sample,eventleaf,1,nc,
                parse_si_unit("1/(m^3 s)"))) : Float64[]
            all(x->_q_number(x) && x>=0,events) || throw(ArgumentError("actual native fusion event rate is invalid"))
            for member in members
                other=Float64.(vec(sample.equation_traces[member.geometry][member.node*".cell_measures"]))
                length(other)==nc && all(i->isfinite(volume[i]) && volume[i]>0 && isapprox(volume[i],other[i];rtol=1e-12,atol=0),1:nc) ||
                    throw(ArgumentError("reaction participant geometry traces differ"))
                rate=vec(sample_source_matrix(candidate,member.op,sample,member.leaf,1,nc,parse_si_unit("1/(m^3 s)")))
                if include_zero && _q_number(member.coefficient)
                    all(i->isapprox(rate[i],member.coefficient*events[i];rtol=1e-10),eachindex(rate)) ||
                        throw(ArgumentError("actual native participant rate differs from its signed event coefficient"))
                end
                push!(rates,member.weight.*rate)
            end
            for i in 1:nc
                pieces=[x[i] for x in rates]
                abs(sum(pieces))<=1e-10*max(sum(abs,pieces),1e-300) || throw(ArgumentError("reaction participants do not balance at each actual cell and step"))
            end
        end
    end
    for link in links
        link isa AbstractDict || throw(ArgumentError("reaction energy link is not a table"))
        required=("reaction_process","energy_inventory","energy_term","specific_energy_operator","specific_energy_port","basis")
        all(k->get(link,k,nothing) isa AbstractString && !isempty(strip(link[k])) && lowercase(strip(link[k]))!="unknown",required) ||
            throw(ArgumentError("reaction energy link lacks an actual source, term or basis"))
        process=String(link["reaction_process"]);eid=String(link["energy_inventory"]);tid=String(link["energy_term"])
        haskey(active,process) && haskey(owned,eid) || throw(ArgumentError("reaction energy link names an inactive process or inventory"))
        key=(process,eid,tid);key in seen && throw(ArgumentError("reaction energy term is linked twice"));push!(seen,key)
        key in releasekeys || throw(ArgumentError("reaction energy term is not classified as that actual release"))
        inv=owned[eid];eqid=String(inv["equation"]);eop=candidate.operators[eqid]
        if haskey(sp,eid)
            eq=native["equations"][eqid];node=eop.ast[String(eq["primitive_node"])];leaves=equation_source_leaves(candidate,eop,String(node.args[8]))
            geoid=eqid;gnode=String(eq["primitive_node"])
        else
            root=eop.ast[eop.root];root.op==:subtract && length(root.args)==2 || throw(ArgumentError("pointwise reaction energy equation is unsupported"))
            leaves=equation_source_leaves(candidate,eop,String(root.args[2]));geoid=String(inv["geometry_equation"])
            geo=candidate.operators[geoid];nodes=[name for (name,node) in geo.ast if node.op==:spatial_balance]
            length(nodes)==1 || throw(ArgumentError("reaction energy geometry is ambiguous"));gnode=only(nodes)
        end
        terms=filter(x->x.id==tid,leaves);length(terms)==1 || throw(ArgumentError("reaction energy contribution is absent"));term=only(terms)
        if term.kind==:node
            product_op=eop;product_ref=term.reference
        else
            product_op=candidate.operators[term.source_operator];product_ref=product_op.root
            product_op.kind==:ast && length(product_op.outputs)==1 || throw(ArgumentError("reaction energy source is not an explicit product"))
        end
        product_ref===nothing && throw(ArgumentError("reaction energy product has no root"))
        product=product_op.ast[product_ref];product.op==:multiply && product.factor==1 && length(product.args)==2 ||
            throw(ArgumentError("reaction energy source is not a direct unscaled product"))
        operands=[connected(product_op,String(arg)) for arg in product.args]
        reaction=active[process]["reaction"];opid=String(reaction["source_operator"]);port=String(reaction["source_port"])
        eventop=candidate.operators[opid];eventnode=eventop.root===nothing ? nothing : get(eventop.ast,String(eventop.root),nothing)
        channel=String(get(link,"channel",""))
        eventnode!==nothing && eventnode.op==:fusion_dt_rate && !(channel in ("alpha","neutron")) &&
            throw(ArgumentError("D-T reaction energy links need an explicit alpha or neutron channel"))
        index=findall(x->x.operator==opid && x.port==port,operands);length(index)==1 || throw(ArgumentError("energy product does not consume the actual reaction source"))
        specific=operands[3-only(index)];specific.operator==link["specific_energy_operator"] && specific.port==link["specific_energy_port"] ||
            throw(ArgumentError("reaction specific energy does not match its actual connection"))
        sop=candidate.operators[specific.operator];unit_conversion_factor(sop.outputs[specific.port].type.physical.unit,parse_si_unit("J"))
        reference=material["inventories"][active[process]["geometry_inventory"]];mid=String(reference["geometry_equation"]);mop=candidate.operators[mid]
        mnodes=[(n,x) for (n,x) in mop.ast if x.op==:spatial_balance];length(mnodes)==1 || throw(ArgumentError("reaction material geometry is ambiguous"))
        mn,mnode=only(mnodes);egeo=candidate.operators[geoid];enode=egeo.ast[gnode]
        coords=mop.inputs[String(mnode.args[3])[2:end]].physical.shape
        coords.component_extents==(3,) || throw(ArgumentError("reaction energy adapter currently requires a 3D cell geometry"))
        for pos in (3,4)
            a=connected(mop,String(mnode.args[pos]));b=connected(egeo,String(enode.args[pos]))
            a.operator==b.operator && a.port==b.port || throw(ArgumentError("reaction and energy geometry connections differ"))
        end
        rateleaf=(kind=:port,source_operator=opid,source_port=port,coefficient=1.0)
        specl=(kind=:port,source_operator=specific.operator,source_port=specific.port,coefficient=1.0)
        nc=prod(candidate.operators[String(inv["state_operator"])].outputs["value"].type.physical.shape.spatial_extents)
        actual_specific=Vector{Vector{Float64}}();worst=0.0
        for sample in samples[2:end]
            mv=Float64.(vec(sample.equation_traces[mid][mn*".cell_measures"]));ev=Float64.(vec(sample.equation_traces[geoid][gnode*".cell_measures"]))
            length(mv)==length(ev)==nc && all(i->isfinite(mv[i]) && mv[i]>0 && isapprox(mv[i],ev[i];rtol=1e-12,atol=0),1:nc) ||
                throw(ArgumentError("reaction and energy geometry traces differ"))
            rates=vec(sample_source_matrix(candidate,mop,sample,rateleaf,1,nc,parse_si_unit("1/(m^3 s)")))
            spec=vec(sample_source_matrix(candidate,product_op,sample,specl,1,nc,parse_si_unit("J")))
            power=vec(sample_source_matrix(candidate,eop,sample,term,1,nc,parse_si_unit("W/m^3")))
            all(x->isfinite(x)&&x>=0,rates) && all(x->isfinite(x)&&x>=0,spec) || throw(ArgumentError("reaction rate or specific energy is invalid"))
            for i in 1:nc
                expected=rates[i]*spec[i];rel=abs(expected-power[i])/max(abs(expected),abs(power[i]),1e-300)
                rel<=1e-10 || throw(ArgumentError("reaction source does not equal its actual energy product"));worst=max(worst,rel)
            end
            push!(actual_specific,spec)
        end
        push!(specifics[process],(channel=channel,samples=actual_specific))
        push!(records,Dict("reaction_process"=>process,"energy_inventory"=>eid,"energy_term"=>tid,
            "channel"=>channel,"specific_energy_operator"=>specific.operator,"specific_energy_port"=>specific.port,
            "maximum_relative_difference"=>worst,"basis"=>String(link["basis"])))
    end
    seen==releasekeys || throw(ArgumentError("actual reaction release terms and energy links differ"))
    for (process,info) in active
        parts=specifics[process];isempty(parts) && throw(ArgumentError("active reaction has no actual energy release contribution"))
        total=totals[process];total isa AbstractDict || throw(ArgumentError("reaction energy total must be a table"))
        all(k->get(total,k,nothing) isa AbstractString && !isempty(strip(total[k])) && lowercase(strip(total[k]))!="unknown",("source_operator","source_port","basis")) ||
            throw(ArgumentError("reaction energy total lacks an explicit typed source or basis"))
        sid=String(total["source_operator"]);port=String(total["source_port"]);op=candidate.operators[sid]
        haskey(op.outputs,port) || throw(ArgumentError("reaction total energy output is missing"))
        unit_conversion_factor(op.outputs[port].type.physical.unit,parse_si_unit("J"))
        leaf=(kind=:port,source_operator=sid,source_port=port,coefficient=1.0)
        reaction_source=candidate.operators[String(info["reaction"]["source_operator"])]
        reaction_formula=reaction_source.root===nothing ? nothing : get(reaction_source.ast,String(reaction_source.root),nothing)
        event_energy=nothing
        fixed_energy=true
        for (k,sample) in enumerate(samples[2:end])
            nc=length(parts[1].samples[k]);expected=vec(sample_source_matrix(candidate,op,sample,leaf,1,nc,parse_si_unit("J")))
            for i in 1:nc
                actual=sum(part.samples[k][i] for part in parts)
                isfinite(expected[i]) && expected[i]>0 && abs(actual-expected[i])<=1e-10*max(abs(actual),abs(expected[i]),1e-300) ||
                    throw(ArgumentError("reaction energy destinations do not sum to the actual declared energy per event"))
                event_energy===nothing && (event_energy=expected[i])
                fixed_energy &= isapprox(event_energy,expected[i];rtol=1e-12)
                reaction_formula!==nothing && reaction_formula.op==:fusion_dt_rate &&
                    !isapprox(expected[i],DT_RELEASE_ENERGY_J;rtol=1e-12,atol=0.0) &&
                    throw(ArgumentError("D-T event energy differs from the actual fixed channel energy"))
                if reaction_formula!==nothing && reaction_formula.op==:fusion_dt_rate
                    alpha=sum((part.samples[k][i] for part in parts if part.channel=="alpha");init=0.0)
                    neutron=sum((part.samples[k][i] for part in parts if part.channel=="neutron");init=0.0)
                    isapprox(alpha,DT_ALPHA_ENERGY_J;rtol=1e-12,atol=0.0) && isapprox(neutron,DT_NEUTRON_ENERGY_J;rtol=1e-12,atol=0.0) ||
                        throw(ArgumentError("D-T alpha and neutron channels do not match their fixed event energies"))
                end
            end
        end
        if fixed_energy && event_energy!==nothing
            for record in records
                record["reaction_process"]==process && (record["event_energy_J"]=event_energy)
            end
        end
    end
    records
end

"""Adapt checked native event-to-energy contributions to the common Q account."""
function native_fusion_reactions(candidate,energy,reaction_accounts,contract)
    declarations=native_reaction_declarations(candidate)
    releases=get(energy,"release_terms",Dict())
    amounts=get(energy,"actual_contributions",Dict())
    result=Dict{String,Any}()
    outside=Set{String}()
    isempty(releases) && return result
    regions=Set(_q_ids(contract,"regions"))
    native=native_system_energy_contract(candidate)
    material_regions=get(native,"material_inventory_regions",Dict())
    energy_regions=get(native,"inventory_regions",Dict())
    claimed=Set{Tuple{String,String}}()
    for (source,declaration) in declarations
        id=String(get(declaration,"process",""))
        haskey(releases,id) || continue
        participants=get(declaration,"members",Any[])
        roles=[get(material_regions,row["inventory"],nothing) for row in participants]
        !isempty(roles) && all(_q_basis,roles) ||
            throw(ArgumentError("native reaction inventories lack metering region ownership"))
        if all(role->role ∉ regions,roles)
            if !iszero(releases[id]) && any(item->item["kind"]=="release" && item["process"]==id &&
                    get(energy_regions,item["inventory"],nothing) in regions,native["contributions"])
                throw(ArgumentError("outside native reaction $id deposits inside the cut without a verified transfer path"))
            end
            push!(outside,id)
            continue
        end
        all(role->role in regions,roles) ||
            throw(ArgumentError("native reaction participants cross the declared metering regions"))
        reaction=get(reaction_accounts,source,Dict())
        get(reaction,"status","")=="computed" || throw(ArgumentError("native fusion participant account is incomplete"))
        id=String(reaction["process"]);port=String(reaction["source_port"])
        (source,port) in claimed && throw(ArgumentError("fusion event source is claimed more than once"))
        push!(claimed,(source,port))
        links=filter(link->link["reaction_process"]==id,get(energy,"reaction_energy_links",Any[]))
        isempty(links) && throw(ArgumentError("native fusion event-to-energy destinations are missing"))
        destinations=[merge(link,Dict("amount_J"=>amounts[link["energy_inventory"]*"|"*link["energy_term"]]["amount_J"]))
            for link in links]
        release=sum(row["amount_J"] for row in destinations)
        all(row->_q_number(row["amount_J"]) && row["amount_J"]>=0,destinations) &&
            isapprox(release,releases[id];rtol=1e-10) && !haskey(result,id) ||
            throw(ArgumentError("native fusion destinations do not match one unique accounted release"))
        nuclear=[(coefficient=get(row,"coefficient",NaN),nucleons=get(row,"nucleon_number",NaN),
                  charge=get(row,"charge_number",NaN)) for row in participants]
        all(x->_q_number(x.coefficient) && !iszero(x.coefficient),nuclear) ||
            throw(ArgumentError("native fusion is missing signed stoichiometric coefficients"))
        factor=unit_conversion_factor(parse_si_unit(reaction["unit"]),parse_si_unit("1"))
        counts=[factor*reaction["signed_contributions"][row["inventory"]*"/"*row["lineage"]]/(row["weight"]*atom.coefficient)
                for (row,atom) in zip(participants,nuclear)]
        event_energy=get(first(links),"event_energy_J",NaN)
        op=candidate.operators[source]
        node=op.root===nothing ? nothing : get(op.ast,String(op.root),nothing)
        channel=nothing
        if node!==nothing && node.op==:fusion_dt_rate && length(op.outputs)==1
            channel=dt_event_channel()
        elseif haskey(declaration,"channel_model")
            raw=declaration["channel_model"]
            if op.kind==:input_data && raw isa AbstractDict && get(raw,"rate_port",nothing)==port &&
                    get(raw,"rate_scope","")=="prescribed_accounting_only"
                channel=raw
            end
        end
        event=system_verify_fusion_event(nuclear,counts,release,event_energy,channel)
        result[id]=Dict("release_J"=>release,"rate_operator"=>source,"rate_port"=>port,
            "events"=>event.events,"energy_per_event_J"=>event_energy,"channel_kind"=>event.kind,"channel_model"=>channel,
            "participant_balance"=>reaction,"destinations"=>destinations)
    end
    for (id,release) in releases
        (id in outside || haskey(result,id) || iszero(release)) && continue
        destinations=[get(energy_regions,item["inventory"],nothing) for item in native["contributions"]
                      if item["kind"]=="release" && item["process"]==id]
        !isempty(destinations) && all(role->_q_basis(role) && role ∉ regions,destinations) && continue
        throw(ArgumentError("in-scope native release $id lacks a verified fusion event account"))
    end
    result
end
