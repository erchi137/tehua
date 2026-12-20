"""Rebind a verified product-energy partition while retaining the host's event-rate law."""
function semantic_reaction_route_view(compilation, decl)
    model=compilation isa F.IR.SemanticModel ? compilation : compilation.model
    proc=model.conserved_processes[String(decl["reaction"])]
    proc.balance_kind=="reaction" && Set(proc.conservation_laws)==Set(["nucleon_number","charge_number"]) ||
        throw(ArgumentError("energy routing needs a nuclear reaction with both material conservation laws"))
    proc.release_energy_J!==nothing && proc.release_energy_J>0 ||
        throw(ArgumentError("reaction lacks a positive declared event energy"))
    channels=Dict(String(k)=>String(v) for (k,v) in decl["energy_destinations"])
    length(unique(values(channels)))==length(channels) && !isempty(channels) ||
        throw(ArgumentError("reaction destination roles must be distinct"))
    amounts=Dict(role=>0.0 for role in keys(channels))
    roles=Dict(v=>k for (k,v) in channels)
    matter=Tuple{Float64,Float64,Float64}[]
    for c in proc.contributions
        if F.Types.unit_compatible(F.Types.parse_si_unit(c.coefficient_unit),F.Types.parse_si_unit("J"))
            haskey(roles,c.store_id) || throw(ArgumentError("reaction energy destination lacks a declared role"))
            q=c.coefficient*F.Types.unit_conversion_factor(F.Types.parse_si_unit(c.coefficient_unit),F.Types.parse_si_unit("J"))
            q>=0 || throw(ArgumentError("negative reaction event energy"))
            amounts[roles[c.store_id]]+=q
        else
            F.Types.unit_compatible(F.Types.parse_si_unit(c.coefficient_unit),F.Types.parse_si_unit("1")) ||
                throw(ArgumentError("unsupported material event contribution unit"))
            props=model.stores[c.store_id].conserved_properties
            push!(matter,(props["nucleon_number"],props["charge_number"],c.coefficient))
        end
    end
    isapprox(sum(values(amounts)),proc.release_energy_J;rtol=1e-12) ||
        throw(ArgumentError("declared product inventory energy does not equal the reaction release"))
    for id in values(channels)
        store=model.stores[id]
        store.quantity=="energy_density" && store.energy_role=="inventory" && store.state_role=="differential" &&
            store.type.physical.shape.location==:cells ||
            throw(ArgumentError("reaction destination differs from a local cell energy inventory"))
    end
    families=Dict(String(role)=>String(family) for (role,family) in decl["energy_carriers"])
    keys(families)==keys(channels) || throw(ArgumentError("all destinations need a product carrier family"))
    totals=Dict(family=>sum(amounts[k] for k in keys(amounts) if families[k]==family)
        for family in values(families))
    (process=proc,channels=channels,amounts=amounts,matter=sort!(matter),families=families,totals=totals)
end

function semantic_reaction_route_choices(compilation,raw,pdecl,dcomp,donor,ddecl,path,childid,visited,affected)
    parent=semantic_reaction_route_view(compilation,pdecl)
    source=semantic_reaction_route_view(dcomp,ddecl)
    parent.matter==source.matter && parent.families==source.families ||
        throw(ArgumentError("reaction event species or product energy roles differ"))
    isapprox(parent.process.release_energy_J,source.process.release_energy_J;rtol=1e-12) ||
        throw(ArgumentError("reaction event energy differs"))
    all(k->isapprox(parent.totals[k],source.totals[k];rtol=1e-12),keys(parent.totals)) ||
        throw(ArgumentError("individual product-carrier event energies differ"))
    all(k->isapprox(parent.amounts[k],source.amounts[k];rtol=1e-12),keys(parent.amounts)) && return []
    required=String.(get(pdecl,"required_conditions",String[]))
    issubset(required,get(raw["semantic"],"mechanism_conditions",String[])) ||
        throw(F.SemanticAssemblyError("applicability_unknown",parent.process.id,
            "receiving task lacks independently declared reaction routing conditions",
            Dict{String,Any}("required_conditions"=>required)))
    donor_conditions=String.(get(ddecl,"required_conditions",String[]))
    issubset(donor_conditions,get(raw["semantic"],"mechanism_conditions",String[])) &&
        issubset(donor_conditions,get(donor["semantic"],"mechanism_conditions",String[])) ||
        throw(F.SemanticAssemblyError("applicability_unknown",parent.process.id,
            "the declared donor applicability is not satisfied by both evaluated tasks",
            Dict{String,Any}("required_conditions"=>donor_conditions)))
    changing=filter(k->source.amounts[k]>parent.amounts[k],collect(keys(parent.amounts)))
    for key in changing
        key in get(pdecl,"explicit_kinetic_birth_roles",String[]) ||
            throw(F.SemanticAssemblyError("applicability_unknown",parent.process.id,
                "prompt or other thermal deposition requires independently supported local deposition",
                Dict{String,Any}("product_role"=>key)))
        id=parent.channels[key]
        any(p->p.id!=parent.process.id && any(c->c.store_id==id && c.coefficient<0,p.contributions),
            values(compilation.model.conserved_processes)) ||
            throw(F.SemanticAssemblyError("applicability_unknown",parent.process.id,
                "increased product inventory $key lacks a downstream transport or loss connection",
                Dict{String,Any}("product_role"=>key)))
    end
    src=abspath(path)*"#"*String(ddecl["id"])
    pid=String(pdecl["id"]);port="compose_reaction_energy_routing"
    partition=join((key*"="*repr(source.amounts[key]) for key in sort!(collect(keys(source.amounts)))),";")
    physical_choice="reaction_partition:"*pid*":"*partition
    ((pid,port,src) in visited || (pid,port,physical_choice) in visited) && return []
    out=deepcopy(raw);sem=out["semantic"]
    p=only(filter(x->x["id"]==parent.process.id,sem["conserved_processes"]))
    table=[c for c in p["contributions"] if !F.Types.unit_compatible(F.Types.parse_si_unit(c["unit"]),F.Types.parse_si_unit("J"))]
    for k in sort!(collect(keys(source.amounts)))
        q=source.amounts[k]
        q>0 && push!(table,Dict("store"=>parent.channels[k],"coefficient"=>q,"unit"=>"J"))
    end
    added=sort!([parent.channels[k] for k in keys(source.amounts) if parent.amounts[k]==0 && source.amounts[k]>0])
    removed=sort!([parent.channels[k] for k in keys(source.amounts) if parent.amounts[k]>0 && source.amounts[k]==0])
    p["contributions"]=table
    removed_ports=Set("contribution:"*store for store in removed)
    for mechanism in get(sem,"mechanism_subgraphs",[])
        haskey(mechanism,"output_ports") || continue
        filter!(row->get(row,"process","")!=p["id"] || !(get(row,"port","") in removed_ports),
            mechanism["output_ports"])
    end
    end_pairs=[p["id"]*":"*parent.channels[k] for k in keys(source.amounts) if source.amounts[k]>0]
    contract=sem["physical_task"]["system_energy_contract"]
    previous=contract["required_contributions"]
    contract["required_contributions"]=vcat([x for x in previous if !startswith(x,p["id"]*":")],sort!(end_pairs))
    out["candidate"]["id"]=sem["model_id"]=childid
    F.lower_semantic_model(out)
    downstream=Dict(key=>sort!([p.id for p in values(compilation.model.conserved_processes) if
        p.id!=parent.process.id && any(c->c.store_id==parent.channels[key] && c.coefficient<0,p.contributions)])
        for key in changing)
    receipt=Dict("donor_source"=>abspath(path),"donor_module"=>String(ddecl["id"]),
        "reaction"=>parent.process.id,"retained_event_rate_category"=>p["required_closure_category"],
        "previous_energy_J_per_event"=>parent.amounts,"edited_energy_J_per_event"=>source.amounts,
        "retained_downstream_processes"=>downstream,"inventory_roles"=>parent.channels)
    receipt["added_reaction_destinations"]=added
    receipt["removed_reaction_destinations"]=removed
    [(kind="G1",process=pid,port=port,old="declared_product_energy_partition",source=src,
      relevant=any(s->s in affected,values(parent.channels)),child=out,match=port,subkind="scenario",
      composition=receipt,new_connection=!isempty(added),compute_lane="structure",
      physical_choice)]
end
