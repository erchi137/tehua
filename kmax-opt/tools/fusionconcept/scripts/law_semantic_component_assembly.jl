"""Component families offer edits to the same selectable, compiled semantic graph."""
const SEMANTIC_COMPONENT_FAMILIES = Dict{String,Function}()
const SEMANTIC_COMPONENT_IDENTITIES = Dict{String,Function}()

function register_semantic_component_family!(family, provider; identity=nothing)
    haskey(SEMANTIC_COMPONENT_FAMILIES,family) && error("duplicate component family $family")
    SEMANTIC_COMPONENT_FAMILIES[family]=provider
    isnothing(identity) || (SEMANTIC_COMPONENT_IDENTITIES[family]=identity)
end

function component_instances(sem, decl)
    filter(i->i["catalog_id"]==decl["id"] && i["family"]==decl["family"],
           get(sem,"component_instances",Any[]))
end

"""Unordered, distinct occupied sites; an empty port has no invented connection."""
function component_endpoint_sets(eligible, minimum_ports, maximum_ports)
    sites=sort!(unique(String.(eligible)))
    sets=Vector{String}[]
    function grow(selected, first)
        length(selected)>=minimum_ports && push!(sets,copy(selected))
        length(selected)>=maximum_ports && return
        for index in first:length(sites)
            push!(selected,sites[index]); grow(selected,index+1); pop!(selected)
        end
    end
    grow(String[],1)
    sets
end

component_basis(s)=s isa AbstractString && !(lowercase(strip(s)) in ("","unknown","unspecified","none"))

"""Canonicalize interchangeable installed bodies for comparison, preserving their
actual labels in the executed candidate and its lineage. Every physical equation,
coefficient, state, port and third-party connection remains in the comparison.
"""
function component_execution_key(child,compiled_key)
    # Preserve physical task, initial state, model/uncertainty declarations and
    # boundary/drive contracts even where lowering need not create an operator.
    active=deepcopy(child["semantic"])
    for key in ("model_id","component_catalog","component_instances","mechanism_subgraphs",
                "mechanism_conditions","mechanism_sources")
        pop!(active,key,nothing)
    end
    for rows in values(active)
        rows isa AbstractVector && all(r->r isa AbstractDict && haskey(r,"id"),rows) && sort!(rows;by=r->r["id"])
    end
    task=get(active,"physical_task",Dict());contract=get(task,"system_energy_contract",Dict())
    haskey(contract,"required_contributions") && sort!(contract["required_contributions"])
    io=IOBuffer();write(io,compiled_key);write(io,UInt8(0));TOML.print(io,active;sorted=true)
    "component:v1:"*bytes2hex(sha256(take!(io)))
end

function component_physical_key(child,compiled_key)
    sem=child["semantic"];aliases=Dict{String,String}();groups=Dict{String,Vector{Any}}()
    for i in get(sem,"component_instances",[])
        identify=get(SEMANTIC_COMPONENT_IDENTITIES,i["family"],nothing)
        isnothing(identify) && continue
        mapping=identify(sem,i)
        isnothing(mapping) && continue
        base=get(mapping,:prefix,"component_"*i["family"])*"_"*bytes2hex(sha256(repr(mapping.signature)))[1:24]
        push!(get!(groups,base,Any[]),(id=i["instance_id"],names=mapping.names))
    end
    isempty(groups) && return component_execution_key(child,compiled_key)
    used=component_object_names(sem)
    for base in sort!(collect(keys(groups)))
        for (n,i) in enumerate(sort!(groups[base];by=x->x.id))
            canonical=F.IR.unique_operator_id(used,base*"_"*string(n));push!(used,canonical)
            length(unique(values(i.names)))==length(i.names) || throw(ArgumentError("ambiguous component member roles"))
            for (original,role) in sort!(collect(i.names);by=last)
                haskey(aliases,original) && throw(ArgumentError("component member is claimed twice"))
                target=isempty(role) ? canonical : occursin("{id}",role) ? replace(role,"{id}"=>canonical) : canonical*role
                normalized=target==canonical ? target : F.IR.unique_operator_id(used,target)
                push!(used,normalized);aliases[original]=normalized
            end
        end
    end
    function normalize(value)
        value isa AbstractDict && return Dict{String,Any}(normalize(k)=>normalize(v) for (k,v) in value)
        value isa AbstractVector && return map(normalize,value)
        value isa AbstractString || return value
        haskey(aliases,value) && return aliases[value]
        occursin(':',value) || return value
        join([get(aliases,t,t) for t in split(value,':')],':')
    end
    normalized=normalize(child);canonical=F.lower_semantic_model(normalized)
    component_execution_key(normalized,F.IR.structural_identity(canonical.candidate))
end

function component_edit_choice(comp,raw,childid,visited,affected,decl;
                               action,instance_id,endpoints,child,receipt,layer="G1",affected_ids=endpoints)
    child["candidate"]["id"]=childid
    child["semantic"]["model_id"]=childid
    # Only the actual compiled graph can earn a new structure. The catalogue,
    # installation receipt, candidate label and family name do not define one.
    rebuilt=F.lower_semantic_model(child)
    key=F.IR.structural_identity(rebuilt.candidate)
    key==F.IR.structural_identity(comp.candidate) && return nothing
    physical=component_physical_key(child,key)
    process=String(decl["id"]); port=String(action)
    source=join(vcat([String(instance_id)],String.(endpoints)),"|")
    ((process,port,source) in visited || any(v->v[2]==port && v[3]==physical,visited)) && return nothing
    record=merge(Dict{String,Any}(receipt),Dict("action"=>port,"component_family"=>decl["family"],
        "catalog_id"=>process,"instance_id"=>instance_id,"endpoints"=>collect(endpoints)))
    connected = startswith(port,"install_") || (haskey(receipt,"previous_endpoints") &&
        !isempty(setdiff(endpoints,receipt["previous_endpoints"])))
    (kind=layer,process=process,port=port,source=source,old="parent_component_graph",
        child=child,child_structure=key,match=port,subkind="component",compute_lane="structure",
        new_connection=connected,relevant=any(s->s in affected,affected_ids),physical_choice=physical,
        component=record)
end

function semantic_component_assembly_choices(comp,raw,childid,visited,affected)
    sem=raw["semantic"]; catalog=get(sem,"component_catalog",[])
    choices=NamedTuple[]; rejected=Dict{String,Any}[]
    conditions=Set(get(sem,"mechanism_conditions",[]))
    for decl in catalog
        id=get(decl,"id",""); family=get(decl,"family","")
        try
            component_basis(id) && count(c->get(c,"id","")==id,catalog)==1 ||
                throw(ArgumentError("catalogue entry requires a unique id"))
            component_basis(get(decl,"basis",nothing)) || throw(ArgumentError("component physical basis is missing"))
            requirements=get(decl,"required_conditions",nothing)
            requirements isa AbstractVector && all(component_basis,requirements) ||
                throw(ArgumentError("component applicability conditions are missing or invalid"))
            missing=setdiff(requirements,conditions)
            isempty(missing) || throw(ArgumentError("unmet component conditions: "*join(missing,", ")))
            limit=get(decl,"max_units",nothing)
            limit isa Integer && !(limit isa Bool) && limit>0 || throw(ArgumentError("finite component stock required"))
            provider=get(SEMANTIC_COMPONENT_FAMILIES,family,nothing)
            isnothing(provider) && throw(ArgumentError("unsupported component family $family"))
            instances=component_instances(sem,decl)
            length(instances)<=limit || throw(ArgumentError("installed count exceeds physical stock"))
            options, failures=provider(comp,raw,decl,instances,childid,visited,affected)
            append!(choices,options);append!(rejected,failures)
        catch err
            err isa Union{ArgumentError,KeyError,DimensionMismatch,F.SemanticAssemblyError} || rethrow()
            push!(rejected,Dict("rule"=>"component_assembly","process"=>id,"family"=>family,
                "code"=>err isa F.SemanticAssemblyError ? err.code : "incompatible_component",
                "reason"=>sprint(showerror,err)))
        end
    end
    if !isempty(choices)
        parentkey=component_physical_key(raw,F.IR.structural_identity(comp.candidate))
        choices=[merge(option,(parent_component_effective_structure=parentkey,)) for option in choices]
    end
    choices,rejected
end

component_named(rows,id)=only(filter(row->row["id"]==id,rows))

"""Read the two oriented temperatures from the *executed* scalar Fourier contact.
Require a positive existing conductance and exactly equal/opposite inventory terms.
"""
function thermal_component_contact(sem,template_id)
    process=component_named(sem["conserved_processes"],template_id)
    get(process,"balance_kind","")=="internal_exchange" && !haskey(process,"boundary_id") &&
        !haskey(process,"required_closure_category") && length(process["contributions"])==2 ||
        throw(ArgumentError("thermal contact must be an internal two-inventory expression"))
    inputs=process["inputs"];expr=process["expression"];nodes=expr["nodes"];product=nodes[expr["root"]]
    product["op"]=="multiply" && get(product,"factor",1.0)==1 && product["unit"]=="W" && product["shape"]=="scalar" &&
        length(product["args"])==2 || throw(ArgumentError("thermal contact requires G times a temperature difference"))
    args=String.(product["args"])
    g=only(filter(ref->startswith(ref,"\$"),args))[2:end]
    ref=inputs[g]
    startswith(ref,"parameter:") || throw(ArgumentError("thermal contact conductance must be a declared parameter"))
    conductance=component_named(sem["parameters"],ref[11:end])
    conductance["unit"]=="W/K" && conductance["shape"]=="scalar" &&
        conductance["value"] isa Real && isfinite(conductance["value"]) && conductance["value"]>0 ||
        throw(ArgumentError("thermal contact needs a positive scalar W/K conductance"))
    diff=nodes[only(filter(s->!startswith(s,"\$"),args))]
    diff["op"]=="subtract" && get(diff,"factor",1.0)==1 && diff["unit"]=="K" && diff["shape"]=="scalar" &&
        length(diff["args"])==2 && all(s->startswith(s,"\$"),diff["args"]) ||
        throw(ArgumentError("thermal contact requires the two actual temperatures"))
    from,to=(String(s[2:end]) for s in diff["args"])
    Set(keys(inputs))==Set((from,to,g)) && all(k->startswith(inputs[k],"temperature:"),(from,to)) ||
        throw(ArgumentError("thermal contact ports do not bind two inventory temperatures"))
    stores=(inputs[from][13:end],inputs[to][13:end])
    first(stores)!=last(stores) || throw(ArgumentError("thermal contact shorted to one inventory"))
    signs=Dict(c["store"]=>c["coefficient"] for c in process["contributions"] if c["unit"]=="1")
    get(signs,first(stores),0)==-1 && get(signs,last(stores),0)==1 ||
        throw(ArgumentError("contact power sign must drain the hotter first endpoint"))
    (;process,from,to)
end

function component_thermal_store(sem,id)
    row=component_named(sem["stores"],id)
    get(row,"thermal",false)===true && row["quantity"]=="energy" && row["unit"]=="J" &&
        row["shape"]=="scalar" && row["energy_role"]=="inventory" &&
        get(row,"state_role","differential")=="differential" && row["initial_role"]=="independent" &&
        get(row,"heat_capacity_unit","J/K")=="J/K" ||
        throw(ArgumentError("component port needs an independent lumped thermal energy inventory"))
    c=row["heat_capacity"];e=row["initial_value"]
    c isa Real && e isa Real && isfinite(c) && c>0 && isfinite(e) && e>=0 ||
        throw(ArgumentError("component material requires finite physical capacity and initial energy"))
    row
end

function component_object_names(sem)
    Set(String(row["id"]) for section in values(sem) if section isa AbstractVector
        for row in section if row isa AbstractDict && haskey(row,"id"))
end

function thermal_component_bound_contact(contact,body,site,id)
    row=deepcopy(contact.process);row["id"]=id
    row["inputs"][contact.from]="temperature:"*body
    row["inputs"][contact.to]="temperature:"*site
    for c in row["contributions"]
        c["store"]=c["coefficient"]<0 ? body : site
    end
    row
end

function thermal_component_add_contact!(sem,contact,body,site,id)
    push!(sem["conserved_processes"],thermal_component_bound_contact(contact,body,site,id))
    required=sem["physical_task"]["system_energy_contract"]["required_contributions"]
    append!(required,[id*":"*body,id*":"*site])
end

function thermal_component_validate_instance(sem,decl,instance,contact,stock)
    id=instance["instance_id"]
    id!=stock["id"] && !(id in decl["attachment_stores"]) && instance["stock_store"]==stock["id"] ||
        throw(ArgumentError("installed component has ambiguous stock ownership"))
    count(i->i["instance_id"]==id,sem["component_instances"])==1 ||
        throw(ArgumentError("component instance is claimed more than once"))
    body=component_thermal_store(sem,id)
    body["ownership"]==id && body["region_id"]==stock["region_id"] &&
        body["heat_capacity"]==decl["unit_capacity_J_per_K"] ||
        throw(ArgumentError("installed component does not match the inventory claimed by the receipt"))
    mutable_fields=Set(("id","ownership","heat_capacity","initial_value"))
    Dict(k=>v for (k,v) in body if !(k in mutable_fields))==
        Dict(k=>v for (k,v) in stock if !(k in mutable_fields)) ||
        throw(ArgumentError("installed material and stock no longer have matching physical properties"))
    contract=sem["physical_task"]["system_energy_contract"]
    get(contract["inventory_owners"],id,nothing)==id ||
        throw(ArgumentError("energy owner differs from installed component"))
    sites=instance["endpoints"];ids=instance["processes"]
    length(unique(sites))==length(unique(ids))==length(sites)==length(ids) &&
        1<=length(sites)<=2 && issubset(sites,decl["attachment_stores"]) ||
        throw(ArgumentError("installed contact endpoints or members have changed"))
    for (site,pid) in zip(sites,ids)
        expected=thermal_component_bound_contact(contact,id,site,pid)
        startswith(pid,id*"_to_"*site) && component_named(sem["conserved_processes"],pid)==expected ||
            throw(ArgumentError("installed contact no longer matches its original owned physical equation"))
        all(s->count(==(pid*":"*s),contract["required_contributions"])==1,(id,site)) ||
            throw(ArgumentError("installed contact has incomplete or duplicated energy ownership"))
    end
end

function component_refers_to(value,ids)
    if value isa AbstractDict
        return any(v->component_refers_to(v,ids),keys(value)) || any(v->component_refers_to(v,ids),values(value))
    elseif value isa AbstractVector
        return any(v->component_refers_to(v,ids),value)
    elseif value isa AbstractString
        return any(token->token in ids,split(value,':'))
    end
    false
end

function thermal_component_drop_contacts!(sem,instance)
    ids=Set(instance["processes"])
    filter!(row->!(row["id"] in ids),sem["conserved_processes"])
    filter!(s->!(first(split(s,':';limit=2)) in ids),
            sem["physical_task"]["system_energy_contract"]["required_contributions"])
end

function thermal_component_claim!(contract,id,stock)
    haskey(contract["inventory_owners"],stock) || throw(ArgumentError("stock inventory has no energy owner"))
    contract["inventory_owners"][id]=id
    if haskey(contract,"inventory_groups") || haskey(contract,"energy_component_claims")
        contract["inventory_groups"][id]=contract["inventory_groups"][stock]
        contract["energy_component_claims"][id]=["material_portion_"*id]
    end
end

function thermal_material_basis(sem,stock)
    allocations=filter(i->get(i,"family","")=="lumped_thermal_body" && get(i,"stock_store","")==stock["id"],
                       get(sem,"component_instances",[]))
    isempty(allocations) && return (capacity=stock["heat_capacity"],energy=stock["initial_value"],parts=Dict{String,Any}())
    base=first(allocations)
    capacity=base["original_stock_capacity_J_per_K"]; energy=base["original_stock_initial_J"]
    parts=Dict{String,Any}()
    for i in allocations
        i["original_stock_capacity_J_per_K"]==capacity && i["original_stock_initial_J"]==energy ||
            throw(ArgumentError("inconsistent finite material basis across installed portions"))
        body=component_thermal_store(sem,i["instance_id"])
        e=energy*(body["heat_capacity"]/capacity)
        body["initial_value"]==e || throw(ArgumentError("installed material initial energy has changed"))
        parts[body["id"]]=(capacity=body["heat_capacity"],energy=e)
    end
    residual=thermal_remaining_stock(capacity,energy,parts)
    stock["heat_capacity"]==residual.capacity && stock["initial_value"]==residual.energy ||
        throw(ArgumentError("remaining material differs from the original stock less installed portions"))
    (;capacity,energy,parts)
end

function thermal_remaining_stock(capacity,energy,parts)
    # Compute each residual from the original finite stock, avoiding accumulation
    # of rounding errors and restoring the original literals on last removal.
    capacities=sort!([part.capacity for part in values(parts)])
    energies=sort!([part.energy for part in values(parts)])
    (capacity=capacity-sum(capacities;init=0.0),energy=energy-sum(energies;init=0.0))
end

function thermal_component_edit(comp,raw,decl,childid,visited,affected,contact,instance,sites,action)
    child=deepcopy(raw);sem=child["semantic"];contract=sem["physical_task"]["system_energy_contract"]
    stock=component_thermal_store(sem,decl["stock_store"])
    members=get!(sem,"component_instances",Any[])
    used=component_object_names(sem)
    id=isnothing(instance) ? F.IR.unique_operator_id(used,"installed_thermal_body") : instance["instance_id"]
    capacity=Float64(decl["unit_capacity_J_per_K"]);before_capacity=stock["heat_capacity"];before_energy=stock["initial_value"]
    material=thermal_material_basis(sem,stock)
    prior_sites=String[];ports=String[]
    if !isnothing(instance)
        old=only(filter(i->i["instance_id"]==id,members))
        thermal_component_validate_instance(sem,decl,old,contact,stock)
        prior_sites=String.(old["endpoints"])
        thermal_component_drop_contacts!(sem,old)
        filter!(i->i!==old,members)
        discarded=Set(String(pid) for (site,pid) in zip(prior_sites,old["processes"]) if !(site in sites))
        !isempty(discarded) && component_refers_to(sem,discarded) &&
            throw(ArgumentError("an external process, constraint or interface references a detached contact"))
    end
    if action=="install_thermal_component"
        energy=material.energy*(capacity/material.capacity)
        row=deepcopy(stock)
        row["id"]=id;row["ownership"]=id;row["heat_capacity"]=capacity;row["initial_value"]=energy
        material.parts[id]=(;capacity,energy)
        push!(sem["stores"],row)
        thermal_component_claim!(contract,id,stock["id"])
    elseif action=="remove_thermal_component"
        delete!(material.parts,id)
        filter!(row->row["id"]!=id,sem["stores"])
        for key in ("inventory_owners","inventory_groups","energy_component_claims")
            haskey(contract,key) && delete!(contract[key],id)
        end
        component_refers_to(sem,Set(vcat([id],String.(instance["processes"])))) &&
            throw(ArgumentError("an external process, constraint or interface still references this component"))
    end
    remaining=thermal_remaining_stock(material.capacity,material.energy,material.parts)
    stock["heat_capacity"]=remaining.capacity;stock["initial_value"]=remaining.energy
    if action!="remove_thermal_component"
        names=component_object_names(sem)
        for site in sites
            name=F.IR.unique_operator_id(names,id*"_to_"*site)
            thermal_component_add_contact!(sem,contact,id,site,name)
            push!(names,name);push!(ports,name)
        end
        push!(members,Dict("catalog_id"=>decl["id"],"family"=>decl["family"],"instance_id"=>id,
            "endpoints"=>copy(sites),"processes"=>ports,"stock_store"=>stock["id"],
            "original_stock_capacity_J_per_K"=>material.capacity,"original_stock_initial_J"=>material.energy))
    end
    receipt=Dict{String,Any}("ports"=>ports,"previous_endpoints"=>prior_sites,"contact_template"=>contact.process["id"],
        "contact_rating"=>decl["contact_rating"],
        "redistributed_initial_resources"=>action!="rewire_thermal_component",
        "basis"=>decl["basis"],"contact_basis"=>decl["contact_basis"],
        "resources"=>Dict("stock_store"=>stock["id"],"stock_capacity_before_J_per_K"=>before_capacity,
            "stock_capacity_after_J_per_K"=>stock["heat_capacity"],"body_capacity_J_per_K"=>capacity,
            "stock_initial_before_J"=>before_energy,"stock_initial_after_J"=>stock["initial_value"]))
    component_edit_choice(comp,raw,childid,visited,affected,decl;action,instance_id=id,endpoints=sites,child,receipt,
        affected_ids=union(sites,prior_sites,[stock["id"]]))
end

function thermal_component_options(comp,raw,decl,instances,childid,visited,affected)
    sem=raw["semantic"]; stock=component_thermal_store(sem,decl["stock_store"])
    get(stock,"partitionable",true)===true && get(decl,"stock_divisible",false)===true ||
        throw(ArgumentError("stock is declared indivisible"))
    component_basis(get(decl,"contact_basis",nothing)) || throw(ArgumentError("contact placement basis missing"))
    get(decl,"contact_rating","")=="per_contact" ||
        throw(ArgumentError("individual contacts require an explicit per_contact conductance rating"))
    capacity=decl["unit_capacity_J_per_K"]
    capacity isa Real && !(capacity isa Bool) && isfinite(capacity) && capacity>0 ||
        throw(ArgumentError("unit thermal capacity must be finite and positive"))
    sites=decl["attachment_stores"]
    sites isa AbstractVector && length(unique(sites))==length(sites)>=2 || throw(ArgumentError("distinct thermal installation sites required"))
    all(s->component_thermal_store(sem,s)["region_id"]==stock["region_id"],sites) ||
        throw(ArgumentError("attachment sites must belong to the declared stock region"))
    contact=thermal_component_contact(sem,decl["contact_process"])
    for existing in instances
        thermal_component_validate_instance(sem,decl,existing,contact,stock)
    end
    # Aliases of the same material and unit size use the same finite supply.
    caps=[c["max_units"] for c in sem["component_catalog"] if get(c,"family","")==decl["family"] &&
        get(c,"stock_store","")==stock["id"] && get(c,"unit_capacity_J_per_K",nothing)==capacity]
    all(limit->limit isa Integer && !(limit isa Bool) && limit>0,caps) ||
        throw(ArgumentError("each declaration sharing a finite material stock needs a positive unit limit"))
    allocated=thermal_material_basis(sem,stock).parts
    available=count(part->part.capacity==capacity,values(allocated))<minimum(caps)
    for port in (contact.from,contact.to)
        id=contact.process["inputs"][port][13:end]
        component_thermal_store(sem,id)["region_id"]==stock["region_id"] ||
            throw(ArgumentError("reference contact lies outside the declared physical region"))
    end
    options=NamedTuple[];rejections=Dict{String,Any}[]
    bindings=component_endpoint_sets(sites,1,2)
    function offer(instance, endpoints, action)
        try
            option=thermal_component_edit(comp,raw,decl,childid,visited,affected,contact,instance,endpoints,action)
            isnothing(option) || push!(options,option)
        catch err
            err isa Union{ArgumentError,DimensionMismatch,KeyError,F.SemanticAssemblyError} || rethrow()
            push!(rejections,Dict("rule"=>action,"process"=>decl["id"],"endpoints"=>endpoints,
                "code"=>err isa F.SemanticAssemblyError ? err.code : "incompatible_component","reason"=>sprint(showerror,err)))
        end
    end
    if available && stock["heat_capacity"]>capacity
        for endpoints in bindings
            offer(nothing,endpoints,"install_thermal_component")
        end
    elseif available
        push!(rejections,Dict("rule"=>"install_thermal_component","process"=>decl["id"],
            "code"=>"insufficient_component_stock","reason"=>"remaining stock would have nonpositive heat capacity"))
    end
    for instance in instances
        for endpoints in bindings
            Set(endpoints)==Set(instance["endpoints"]) && continue
            offer(instance,endpoints,"rewire_thermal_component")
        end
        offer(instance,String[],"remove_thermal_component")
    end
    options,rejections
end

function thermal_component_identity(sem,i)
    id=i["instance_id"];body=component_named(sem["stores"],id)
    signature=(i["stock_store"],body["heat_capacity"],sort(String.(i["endpoints"])))
    names=Dict(id=>"{id}","material_portion_"*id=>"material_portion_{id}")
    for (port,site) in zip(i["processes"],i["endpoints"])
        names[port]="{id}_to_"*site
    end
    (;signature,names,prefix="component_thermal")
end

register_semantic_component_family!("lumped_thermal_body",thermal_component_options;identity=thermal_component_identity)
