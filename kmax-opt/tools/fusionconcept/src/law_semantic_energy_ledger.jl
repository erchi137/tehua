"""Check required declared process-to-inventory contributions without guessing losses."""
function semantic_energy_requirements(compilation::SemanticCompilation,contract::AbstractDict)
    required=get(contract,"required_contributions",nothing)
    basis=get(contract,"required_contributions_basis",nothing)
    declared=Set(String.(collect(keys(compilation.source_map["contributions"]))))
    required isa AbstractVector && !isempty(required) && all(x->x isa AbstractString && !isempty(x),required) &&
        basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
        return Dict{String,Any}("status"=>"incomplete","reason"=>"required contribution contract or its basis is missing")
    names=String.(required)
    length(names)==length(unique(names)) || return Dict{String,Any}("status"=>"incomplete","reason"=>"required contributions contain duplicates")
    missing=sort!(collect(setdiff(Set(names),declared)))
    isempty(missing) || return Dict{String,Any}("status"=>"incomplete","reason"=>"required contributions are missing","missing"=>missing)
    all(name->compilation.model.stores[String(compilation.source_map["contributions"][name]["store_id"])].quantity in ("energy","energy_density"),names) ||
        return Dict{String,Any}("status"=>"incomplete","reason"=>"energy contribution contract references a non-energy state")
    Dict{String,Any}("status"=>"computed","required"=>names,"basis"=>String(basis),
        "scope"=>"declared component requirements only; no unmodeled loss is inferred")
end

function semantic_nuclear_event_channel(model,p,selected)
    registered=get(semantic_model_registry(),get(selected,"formula",""),nothing)
    if registered!==nothing && registered.event_channel!==nothing
        return registered.event_channel
    end
    channels=get(model.physical_task,"reaction_channel_models",Dict())
    channel=get(channels,p.id,nothing)
    channel isa AbstractDict || return nothing
    input=registered===nothing ? nothing : registered.prescribed_event_input
    if isempty(p.required_closure_category) && haskey(p.expression,p.root)
        node=p.expression[p.root]
        if node.op==:scale && node.factor==1 && length(node.args)==1 && startswith(only(node.args),"\$")
            input=only(node.args)[2:end]
        end
    end
    input!==nothing && get(channel,"rate_input",nothing)==input &&
        startswith(get(p.inputs,input,""),"parameter:") &&
        get(channel,"rate_scope","")=="prescribed_accounting_only" ||
        throw(ArgumentError("declared channel must bind its prescribed event source to the executed rate input"))
    channel
end

"""Reconcile all in-scope releases with checked nuclear event balances."""
function semantic_fusion_reactions(compilation,balances,energy,samples,material,contract;step_method=:backward_euler)
    model=compilation.model
    result=Dict{String,Any}()
    releases=energy["release_terms"]
    isempty(releases) && return result
    regions=Set(_q_ids(contract,"regions"))
    for (id,release) in releases
        p=model.conserved_processes[id]
        species=[c for c in p.contributions if model.stores[c.store_id].quantity=="species_density"]
        coefficient(c)=c.coefficient*unit_conversion_factor(parse_si_unit(c.coefficient_unit),parse_si_unit("1"))
        participants_for_scope=isempty(species) ? p.contributions : species
        if !any(c->model.stores[c.store_id].region_id in regions,participants_for_scope)
            iszero(release) || !any(c->begin
                store=model.stores[c.store_id]
                store.region_id in regions && store.quantity in ("energy","energy_density")
            end,p.contributions) || throw(ArgumentError("outside reaction $id deposits inside the cut without a verified transfer path"))
            continue
        end
        if !(p.balance_kind=="reaction" && all(law->law in p.conservation_laws,("nucleon_number","charge_number")))
            iszero(release) && continue
            throw(ArgumentError("in-scope release $id lacks verified nuclear reaction stoichiometry"))
        end
        all(c->model.stores[c.store_id].region_id in regions,species) ||
            throw(ArgumentError("fusion reaction participants cross the declared metering regions"))
        get(material,"status","")=="computed" && all(c->haskey(material["inventories"],c.store_id),species) ||
            throw(ArgumentError("fusion reaction lacks complete material inventory accounting"))
        process=compilation.source_map["processes"][id]
        op=process["model_operator"]
        output=compilation.candidate.operators[op].outputs["value"].type.physical
        unit_conversion_factor(output.unit,parse_si_unit("1/(m^3 s)"))
        for sample in view(samples,(step_method===:backward_euler ? 2 : 1):length(samples))
            rate=sample.operator_traces[op][compilation.candidate.operators[op].root]
            all(x->_q_number(x) && x>=0,rate isa Real ? (rate,) : rate) ||
                throw(ArgumentError("fusion event rate is negative or nonfinite"))
        end
        participants=Dict{String,Float64}()
        for c in species
            sid=c.store_id
            amount,unit=_sem_integrated_store_parts(compilation,sid,balances[sid]["contributions"][id*":"*sid])
            unit=="1" || throw(ArgumentError("fusion participant must integrate to a particle count"))
            participants[sid]=sum(amount)/coefficient(c)
        end
        nuclear=[(coefficient=coefficient(c),nucleons=model.stores[c.store_id].conserved_properties["nucleon_number"],
            charge=model.stores[c.store_id].conserved_properties["charge_number"]) for c in species]
        channel=semantic_nuclear_event_channel(model,p,process)
        event=try
            system_verify_fusion_event(nuclear,[participants[c.store_id] for c in species],release,p.release_energy_J,channel)
        catch err
            err isa ArgumentError || rethrow()
            iszero(release) && continue
            throw(ArgumentError("in-scope release $id: "*err.msg))
        end
        destinations=Dict(c.store_id=>sum(first(_sem_integrated_store_parts(compilation,c.store_id,
                balances[c.store_id]["contributions"][id*":"*c.store_id])))
            for c in p.contributions if model.stores[c.store_id].quantity in ("energy","energy_density"))
        escape=isempty(p.boundary_id) ? 0.0 : release-sum(values(destinations))
        result[id]=Dict("release_J"=>release,"events"=>event.events,"energy_per_event_J"=>p.release_energy_J,
            "channel_kind"=>event.kind,"channel_model"=>channel,
            "rate_operator"=>op,"rate_port"=>"value","participant_event_counts"=>participants,
            "destinations_J"=>destinations,"prompt_escape_J"=>escape)
    end
    result
end

function semantic_fusion_meter(compilation,boundaries,contract,drives,samples;step_method=:backward_euler)
    model=compilation.model
    regions=Set(_q_ids(contract,"regions"))
    issubset(regions,Set(keys(model.regions))) || throw(ArgumentError("Q references unavailable metering regions"))
    records=Dict{String,Any}()
    contributions=Dict{String,Any}[]
    outflows=Dict{String,Any}[]
    uses=model.physical_task["boundary_uses"]
    parameters=Set{String}()
    supplied=get(contract,"external_service_parameters",nothing)
    supplied isa AbstractVector && all(_q_basis,supplied) && allunique(supplied) &&
        all(id->haskey(model.parameters,id),supplied) ||
        throw(ArgumentError("Q requires an explicit external service parameter list"))
    design=get(contract,"drive_design_parameters",String[])
    design isa AbstractVector && all(_q_basis,design) && allunique(design) &&
        all(id->haskey(model.parameters,id),design) && isempty(intersect(design,supplied)) ||
        throw(ArgumentError("drive design parameters must be explicit and distinct from fixed services"))
    graph=compilation.candidate
    incoming=Dict((edge.target.operator,edge.target.port)=>edge.source.operator for edge in graph.connections)
    function dependencies(pid)
        seen=Set{String}()
        found=Set{String}()
        function visit(id)
            id in seen && return
            push!(seen,id)
            op=graph.operators[id]
            if get(op.metadata,"semantic_kind","")=="independent_parameter"
                push!(found,String(op.metadata["semantic_id"]))
                return
            end
            op.kind==:ast && op.root!==nothing || return
            function expression(ref)
                if startswith(ref,"\$")
                    upstream=get(incoming,(id,ref[2:end]),nothing)
                    upstream===nothing || visit(upstream)
                else
                    for child in op.ast[ref].args;expression(child);end
                end
            end
            expression(op.root)
        end
        visit(compilation.source_map["processes"][pid]["model_operator"])
        found
    end
    function input_path!(ids)
        bindings=Dict(pid=>sort!(collect(dependencies(pid))) for pid in ids)
        for deps in values(bindings);union!(parameters,deps);end
        bindings
    end
    direct=Set{String}()
    for (id,row) in boundaries
        haskey(row,"energy_input_J") || continue
        channels=sort!([sid for (sid,c) in row["channels"] if c["unit"]=="J" &&
            haskey(model.stores,sid) && model.stores[sid].region_id in regions])
        role=uses[id]
        for sid in channels
            channel=row["channels"][sid]
            if channel["output"]>0
                push!(outflows,Dict("kind"=>"external_boundary","boundary"=>id,"inside_store"=>sid,
                    "role"=>role,"output_J"=>channel["output"]))
            end
        end
        for (sid,channel) in row["channels"]
            startswith(sid,"prompt_escape:") || continue
            p=model.conserved_processes[only(channel["processes"])]
            any(c->model.stores[c.store_id].quantity=="species_density" &&
                model.stores[c.store_id].region_id in regions,p.contributions) && channel["output"]>0 &&
                push!(outflows,Dict("kind"=>"external_boundary","boundary"=>id,"role"=>role,"output_J"=>channel["output"]))
        end
        isempty(channels) && continue
        if role ∉ ("input","bidirectional_useful","bidirectional_loss")
            any(sid->row["channels"][sid]["input"]>0,channels) &&
                throw(ArgumentError("unclassified inward energy at measured boundary $id"))
            continue
        end
        push!(direct,id)
        for sid in channels
            channel=row["channels"][sid]
            all(pid->model.conserved_processes[pid].balance_kind in ("external_boundary","spatial_flux"),channel["processes"]) ||
                throw(ArgumentError("metered drive must be an actual external boundary contribution"))
            push!(contributions,Dict("kind"=>"external_boundary","boundary"=>id,"receiving_store"=>sid,
                "processes"=>channel["processes"],"input_J"=>channel["input"],
                "parameter_bindings"=>input_path!(channel["processes"])))
        end
        records[id]=Dict("domain"=>row["domain"],"processes"=>sort!(unique(vcat([row["channels"][sid]["processes"] for sid in channels]...))),
            "receiving_stores"=>channels)
    end
    direct==Set(drives) || throw(ArgumentError("direct drive ports do not match the inward-capable ports on the selected boundary"))
    for (id,p) in model.conserved_processes
        p.balance_kind in ("internal_exchange","integrated_exchange") || continue
        energy=[c.store_id for c in p.contributions if model.stores[c.store_id].quantity in ("energy","energy_density")]
        inside=filter(sid->model.stores[sid].region_id in regions,energy)
        outside=setdiff(energy,inside)
        isempty(inside) || isempty(outside) || begin
            length(inside)==length(outside)==1 || throw(ArgumentError("ambiguous cross-region energy exchange $id"))
            receiving=only(inside);sending=only(outside)
            use_outside=model.stores[receiving].quantity=="energy" && model.stores[sending].quantity=="energy_density"
            meter_store=use_outside ? sending : receiving
            orientation=use_outside ? -1.0 : 1.0
            op=compilation.source_map["contributions"][id*":"*meter_store]["operator"]
            totals=Dict("input"=>0.0,"output"=>0.0)
            for k in 2:length(samples), (sample,dt) in _sem_step_quadrature(samples,k,step_method)
                raw=sample.operator_traces[op][compilation.candidate.operators[op].root]
                parts,unit=_sem_integrated_store_parts(compilation,meter_store,raw)
                unit=="J" || throw(ArgumentError("cross-region energy exchange has incompatible units"))
                accumulate_boundary_parts!(totals,orientation.*parts,dt)
            end
            deps=dependencies(id)
            # A declared design input remains attached to its compiled path
            # even when that path delivers no energy in this trajectory.
            design_controlled=any(in(deps),design)
            meter_drive=design_controlled || totals["input"]>0
            bindings=Dict{String,Any}()
            if meter_drive
                union!(parameters,deps)
                bindings[id]=sort!(collect(deps))
            end
            push!(contributions,Dict("kind"=>"cross_region_exchange","processes"=>[id],
                "outside_store"=>sending,"receiving_store"=>receiving,"input_J"=>totals["input"],
                "output_J"=>totals["output"],"parameter_bindings"=>bindings,
                "design_controlled_drive"=>design_controlled))
            totals["output"]>0 && push!(outflows,Dict("kind"=>"cross_region_exchange","process"=>id,
                "inside_store"=>receiving,"outside_store"=>sending,"role"=>"cross_region_transfer","output_J"=>totals["output"]))
        end
    end
    missing=setdiff(parameters,union(Set(supplied),Set(design)))
    isempty(missing) ||
        throw(ArgumentError("undeclared drive input dependencies on the selected cut: "*join(sort!(collect(missing)),", ")))
    services=Dict(id=>Dict("unit"=>model.parameters[id].type.unit,"value"=>model.parameters[id].value) for id in supplied)
    Dict("ports"=>records,"regions"=>sort!(collect(regions)),"external_service_parameters"=>services,
        "contributions"=>contributions,"outflows"=>outflows)
end

function semantic_fusion_q(compilation,balances,energy,boundaries,material,samples,initial,applicability;step_method=:backward_euler)
    task=compilation.model.physical_task
    contract=get(task,"fusion_q",nothing)
    resources=copy(initial)
    resources["profiles"]=Dict(id=>Dict("unit"=>row["unit"],"initial"=>row["start"])
        for (id,row) in balances if haskey(row,"start") &&
            compilation.model.stores[id].quantity in ("energy","energy_density","species_density","species","particle_inventory","mass"))
    model_evidence=Dict("applicability"=>applicability,"processes"=>compilation.source_map["processes"],
        "computed_processes"=>compilation.source_map["computed_processes"],
        "missing_physics"=>get(task,"missing_physics",Any[]))
    system_fusion_q(task,energy,boundaries["boundaries"],get(task,"boundary_uses",nothing),samples,
        ()->semantic_fusion_reactions(compilation,balances,energy,samples,material,
            contract isa AbstractDict ? contract : Dict();step_method),
        (definition,drives)->semantic_fusion_meter(compilation,boundaries["boundaries"],definition,drives,samples;step_method);
        initial_resources=resources,model_evidence)
end

"""Validate declared physical-component ownership without guessing from IDs.

Interaction components must be grouped with their actual field inventories;
component claims are explicit assumptions and cannot prove omitted physics.
"""
function _sem_energy_ownership_groups(model::SemanticModel,contract::AbstractDict,energy_ids)
    interaction=[id for id in energy_ids if model.stores[id].energy_role=="interaction"]
    owned_derived=[id for id in energy_ids if model.stores[id].energy_role in ("derived_field","derived_inventory")]
    rawgroups=get(contract,"inventory_groups",nothing)
    rawclaims=get(contract,"energy_component_claims",nothing)
    if rawgroups===nothing && rawclaims===nothing && isempty(interaction) && isempty(owned_derived)
        return (groups=Dict(id=>id for id in energy_ids),claims=Dict{String,Any}(),basis="one independent store per inventory")
    end
    rawgroups isa AbstractDict && rawclaims isa AbstractDict || throw(ArgumentError("grouped or interaction energy requires explicit groups and component claims"))
    Set(String.(keys(rawgroups)))==Set(energy_ids) && Set(String.(keys(rawclaims)))==Set(energy_ids) ||
        throw(ArgumentError("energy groups and component claims must cover each inventory exactly"))
    basis=get(contract,"energy_component_claims_basis",nothing)
    basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" || throw(ArgumentError("component ownership basis is missing"))
    groups=Dict{String,String}();claims=Dict{String,Any}();allclaims=String[]
    for id in energy_ids
        group=rawgroups[id];parts=rawclaims[id]
        group isa AbstractString && !isempty(strip(group)) || throw(ArgumentError("inventory group must be a nonempty string"))
        parts isa AbstractVector && !isempty(parts) && all(x->x isa AbstractString && !isempty(strip(x)),parts) ||
            throw(ArgumentError("each inventory needs nonempty explicit physical component claims"))
        names=String.(parts);length(unique(names))==length(names) || throw(ArgumentError("duplicate component in one inventory"))
        groups[id]=String(group);claims[id]=names;append!(allclaims,names)
    end
    length(unique(allclaims))==length(allclaims) || throw(ArgumentError("physical energy component claimed by multiple inventories"))
    for id in interaction
        members=[sid for sid in energy_ids if groups[sid]==groups[id]]
        length(members)>=2 && all(sid->model.stores[sid].account_class=="magnetic_inventory",members) ||
            throw(ArgumentError("interaction must share one group with its field energy components"))
    end
    (groups=groups,claims=claims,basis=String(basis))
end

function _sem_energy_inventory_offsets(compilation,contract,owners)
    model=compilation.model
    references=get(contract,"inventory_reference_parameters",Dict{String,String}())
    references isa AbstractDict || throw(ArgumentError("inventory reference parameters must be a table"))
    offsets=Dict{String,Float64}()
    for (id,reference) in references
        haskey(owners,id) && haskey(model.stores,id) && reference isa AbstractString && haskey(model.parameters,reference) ||
            throw(ArgumentError("inventory reference must bind an owned store to an explicit parameter"))
        store,parameter=model.stores[id],model.parameters[reference]
        store.quantity in ("energy","energy_density") && store.energy_role=="inventory" && store.state_role=="differential" &&
            store.type.shape in (:scalar,:cells) && store.type.physical.shape==parameter.type.physical.shape &&
            store.physical_domain=="signed" && !store.thermal && store.lower_bound isa Real ||
            throw(ArgumentError("inventory reference requires a matching signed, nonthermal energy store"))
        scale=unit_conversion_factor(parameter.type.physical.unit,store.type.physical.unit)
        value=parameter.value.*scale
        lower=store.type.shape==:scalar ? store.lower_bound : fill(store.lower_bound,size(value))
        baseline,unit=_sem_integrated_store_parts(compilation,id,value)
        limit,limit_unit=_sem_integrated_store_parts(compilation,id,lower)
        offset=sum(baseline)
        unit==limit_unit=="J" && isfinite(offset) && offset>0 && all(>=(0.0),baseline) &&
            all(>=(0.0),baseline.+limit) ||
            throw(ArgumentError("inventory reference requires a positive baseline and bounded physical energy"))
        offsets[id]=offset
    end
    offsets
end

function _sem_reaction_reservoirs(model,contract,offsets)
    reservoirs=get(contract,"non_fusion_reaction_reservoirs",Dict())
    reservoirs isa AbstractDict || throw(ArgumentError("non-fusion reaction reservoirs must be a table"))
    for (id,pid) in reservoirs
        haskey(offsets,id) && pid isa AbstractString && haskey(model.conserved_processes,pid) ||
            throw(ArgumentError("reaction reservoir needs a referenced inventory and a declared reaction transfer"))
        process=model.conserved_processes[pid]
        owners=[p.id for p in values(model.conserved_processes) if any(c->c.store_id==id,p.contributions)]
        owners==[pid] && process.account_role=="non_fusion" && process.balance_kind=="internal_exchange" &&
            length(process.contributions)==2 && isempty(process.boundary_id) ||
            throw(ArgumentError("reaction reservoir must participate only in its paired non-fusion conversion"))
    end
    keys(reservoirs)
end

function _sem_absolute_energy_J(coordinate,offset)
    total=coordinate+offset
    isfinite(total) && (iszero(offset) || total>=0) || throw(ArgumentError("invalid physical energy inventory"))
    total
end

"""Combine explicit energy inventories and boundary contributions.

Completeness is relative to the declared model and its task contract. A model
cannot be made physically complete simply by declaring a boundary complete.
No reset energy or cycle output is inferred from a finite window.
"""
function semantic_system_accounting(compilation::SemanticCompilation,balances,boundaries;
                                tolerance::Real=1e-2,samples=nothing)
    model=compilation.model
    contract=get(model.physical_task,"system_energy_contract",nothing)
    result=Dict{String,Any}("status"=>"incomplete", "cycle_net_output"=>"unknown",
        "scope"=>"declared system energy only; physical completeness and reset cost are not inferred")
    contract isa AbstractDict || return merge!(result,Dict("reason"=>"system energy contract is not declared"))
    try
        get(contract,"complete_boundary",false)===true || throw(ArgumentError("complete_boundary must be explicitly declared"))
        scope=get(contract,"scope",nothing)
        scope isa AbstractString && !isempty(strip(scope)) || throw(ArgumentError("system energy scope must be explicitly declared"))
        boundaries["status"]=="computed" || throw(ArgumentError("physical boundary categories are incomplete"))
        owners=get(contract,"inventory_owners",nothing)
        owners isa AbstractDict || throw(ArgumentError("explicit inventory ownership is required"))
        all_derived=Set(id for (id,s) in model.stores if s.quantity in ("energy","energy_density") && s.energy_role in ("derived_field","derived_inventory"))
        owned_specs=get(contract,"derived_energy_inventories",Dict{String,Any}())
        view_specs=get(contract,"derived_energy_views",Dict{String,Any}())
        owned_specs isa AbstractDict && view_specs isa AbstractDict || throw(ArgumentError("derived energy ownership declarations must be tables"))
        owned_ids=Set(String.(keys(owned_specs)));view_ids=Set(String.(keys(view_specs)))
        all(id->haskey(model.stores,id) && model.stores[id].energy_role=="derived_field",view_ids) ||
            throw(ArgumentError("non-field derived energy must be explicitly owned, not an unsupported view"))
        isempty(intersect(owned_ids,view_ids)) && union(owned_ids,view_ids)==all_derived ||
            throw(ArgumentError("each derived energy must be declared exactly once as owned inventory or a view"))
        for id in owned_ids
            declaration=owned_specs[id];basis=declaration isa AbstractDict ? get(declaration,"basis",nothing) : nothing
            basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
                throw(ArgumentError("owned derived energy needs an explicit physical ownership basis"))
        end
        derived_ids=sort!(collect(view_ids))
        energy_ids=sort!([id for (id,s) in model.stores if s.quantity in ("energy","energy_density") && (!(s.energy_role in ("derived_field","derived_inventory")) || id in owned_ids)])
        !isempty(energy_ids) || throw(ArgumentError("no energy inventory declared"))
        Set(String.(collect(keys(owners))))==Set(energy_ids) || throw(ArgumentError("inventory ownership does not cover every energy store exactly once"))
        labels=collect(values(owners))
        all(x->x isa AbstractString && !isempty(strip(x)),labels) || throw(ArgumentError("inventory owner keys must be nonempty"))
        length(unique(labels))==length(labels) || throw(ArgumentError("duplicate physical energy ownership"))
        ownership=_sem_energy_ownership_groups(model,contract,energy_ids)
        requirement_status=semantic_energy_requirements(compilation,contract)
        result["contribution_requirements"]=requirement_status
        offsets=_sem_energy_inventory_offsets(compilation,contract,owners)
        reaction_reservoirs=_sem_reaction_reservoirs(model,contract,offsets)
        inventories=Dict{String,Any}()
        for id in energy_ids
            store=model.stores[id]; store.energy_role in ("inventory","interaction","derived_field","derived_inventory") || throw(ArgumentError("energy store $id is not a declared inventory component"))
            b=balances[id]; get(b,"status","")=="within_tolerance" || throw(ArgumentError("energy store $id has incomplete balance"))
            firstparts,firstunit=_sem_integrated_store_parts(compilation,id,b["start"])
            lastparts,lastunit=_sem_integrated_store_parts(compilation,id,b["end"])
            firstunit=="J" && lastunit=="J" || throw(ArgumentError("energy store $id does not integrate to joules"))
            offset=get(offsets,id,0.0)
            start_coordinate,end_coordinate=sum(firstparts),sum(lastparts)
            first=_sem_absolute_energy_J(start_coordinate,offset)
            last=_sem_absolute_energy_J(end_coordinate,offset)
            inventories[id]=Dict("owner"=>String(owners[id]),"initial_J"=>first,"final_J"=>last,
                "delta_J"=>end_coordinate-start_coordinate)
            iszero(offset) || (inventories[id]["reference_J"]=offset)
        end
        if !isempty(owned_ids)
            samples isa AbstractVector && length(samples)>=2 || throw(ArgumentError("owned derived energies require actual samples"))
            for id in owned_ids
                model.stores[id].account_class=="magnetic_inventory" || continue
                op=String(compilation.source_map["stores"][id]["state_operator"])
                for sample in samples
                    block=only(filter(b->b.operator_id==op,sample.state_index.blocks))
                    value=_state_value_shape(block,view(sample.y,block.value_range))
                    parts,unit=_sem_integrated_store_parts(compilation,id,value);unit=="J" || throw(ArgumentError("owned derived field is not energy"))
                    sum(parts)>=-64eps(Float64)*max(sum(abs,parts),1.0) || throw(ArgumentError("owned derived magnetic energy becomes negative"))
                end
            end
        end
        interaction_groups=Set(ownership.groups[id] for id in energy_ids if model.stores[id].energy_role=="interaction")
        if !isempty(interaction_groups)
            samples isa AbstractVector && length(samples)>=2 || throw(ArgumentError("interaction energy requires actual samples for grouped positivity"))
            for group in interaction_groups
                members=[id for id in energy_ids if ownership.groups[id]==group]
                for sample in samples
                    total=0.0;gross=0.0
                    for id in members
                        op=String(compilation.source_map["stores"][id]["state_operator"])
                        block=only(filter(b->b.operator_id==op,sample.state_index.blocks))
                        value=_state_value_shape(block,view(sample.y,block.value_range))
                        parts,unit=_sem_integrated_store_parts(compilation,id,value)
                        unit=="J" || throw(ArgumentError("interaction group component is not energy"))
                        total+=sum(parts);gross+=sum(abs,parts)
                    end
                    # Nonnegative magnetic energy is a physical domain, not
                    # the looser 1% balance residual tolerance.
                    total >= -64eps(Float64)*max(gross,1.0) || throw(ArgumentError("grouped field energy becomes negative"))
                end
            end
        end
        # A derived total field is a checked view of already owned components,
        # never another inventory. Its component set and physical grouping are
        # explicit and its value is checked against actual samples.
        declared_views=get(contract,"derived_energy_views",Dict{String,Any}())
        declared_views isa AbstractDict && Set(String.(keys(declared_views)))==Set(derived_ids) ||
            throw(ArgumentError("derived field view declarations do not cover exactly the derived states"))
        derived_views=Dict{String,Any}()
        if !isempty(derived_ids)
            samples isa AbstractVector && length(samples)>=2 || throw(ArgumentError("derived field views require actual samples"))
            for id in derived_ids
                declaration=declared_views[id]
                declaration isa AbstractDict || throw(ArgumentError("derived field view needs an explicit declaration"))
                group=String(get(declaration,"inventory_group",""));basis=get(declaration,"basis",nothing)
                group in values(ownership.groups) && basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
                    throw(ArgumentError("derived field view group or basis is missing"))
                members=[id for id in energy_ids if ownership.groups[id]==group]
                all(sid->model.stores[sid].account_class=="magnetic_inventory",members) || throw(ArgumentError("derived field view must reference a magnetic inventory group"))
                declared=get(declaration,"component_claims",nothing)
                expected=String[]
                for sid in members;append!(expected,get(ownership.claims,sid,String[]));end
                declared isa AbstractVector && !isempty(declared) && all(x->x isa AbstractString && !isempty(x),declared) &&
                    length(unique(declared))==length(declared) && Set(String.(declared))==Set(expected) ||
                    throw(ArgumentError("derived field view must claim exactly its group's declared components"))
                op=String(compilation.source_map["stores"][id]["state_operator"]);worst=0.0
                for sample in samples
                    viewblock=only(filter(b->b.operator_id==op,sample.state_index.blocks))
                    value=_state_value_shape(viewblock,view(sample.y,viewblock.value_range))
                    parts,unit=_sem_integrated_store_parts(compilation,id,value);unit=="J" || throw(ArgumentError("derived field view is not energy"))
                    actual=sum(parts);expected_total=0.0;gross=0.0
                    for sid in members
                        sidop=String(compilation.source_map["stores"][sid]["state_operator"])
                        block=only(filter(b->b.operator_id==sidop,sample.state_index.blocks))
                        v=_state_value_shape(block,view(sample.y,block.value_range));q,u=_sem_integrated_store_parts(compilation,sid,v)
                        u=="J" || throw(ArgumentError("derived field component is not energy"))
                        expected_total+=sum(q);gross+=sum(abs,q)
                    end
                    relative=abs(actual-expected_total)/max(abs(actual),gross,1e-12)
                    isfinite(relative) && relative<=1e-3 || throw(ArgumentError("derived field view disagrees with owned field components"))
                    worst=max(worst,relative)
                end
                derived_views[id]=Dict{String,Any}("inventory_group"=>group,"component_claims"=>String.(declared),"basis"=>String(basis),
                    "status"=>"computed","maximum_relative_difference"=>worst,"counted_as_inventory"=>false)
            end
        end
        releases=get(contract,"release_processes",String[])
        releases isa AbstractVector && all(x->x isa AbstractString,releases) || throw(ArgumentError("release_processes must be a list of process IDs"))
        releaseids=Set(String.(releases)); energyprocesses=Set{String}()
        internal=Dict{String,Any}(); release_terms=Dict{String,Float64}();process_records=Dict{String,Any}()
        for (pid,p) in model.conserved_processes
            selected=[c for c in p.contributions if c.store_id in energy_ids]
            isempty(selected) && continue
            if p.balance_kind=="integrated_exchange" || (p.balance_kind=="reaction" && haskey(p.spatial_relation,"volume_input"))
                samples isa AbstractVector && length(samples)>=2 || throw(ArgumentError("integrated process $pid requires actual input samples"))
                require_consistent_evaluation_inputs(compilation.candidate,samples)
                port=p.spatial_relation["volume_input"]
                parameter_id=p.inputs[port][length("parameter:")+1:end]
                expected=model.parameters[parameter_id].value
                opid="semantic_parameter_$(_sem_safe_id(parameter_id))"
                for sample in samples
                    with_evaluation_inputs(compilation.candidate,sample) do
                        actual=compilation.candidate.operators[opid].outputs["value"].value
                        isequal(actual,expected) || throw(ArgumentError("integrated process $pid volume differs from its fixed accounting measure"))
                    end
                end
            end
            push!(energyprocesses,pid)
            amounts=Float64[]
            for c in selected
                store=model.stores[c.store_id]
                val=balances[c.store_id]["contributions"]["$pid:$(c.store_id)"]
                parts,unit=_sem_integrated_store_parts(compilation,c.store_id,val)
                unit=="J" || throw(ArgumentError("process $pid energy contribution is not in joules"))
                append!(amounts,parts)
            end
            total=sum(amounts)
            if p.balance_kind=="reaction"
                species=[c for c in p.contributions if model.stores[c.store_id].quantity=="species_density"]
                props(c)=model.stores[c.store_id].conserved_properties
                participants(sign)=_nuclear_inventory([Dict("nucleon_number"=>get(props(c),"nucleon_number",nothing),
                    "charge_number"=>get(props(c),"charge_number",nothing),
                    "count"=>sign*c.coefficient*unit_conversion_factor(parse_si_unit(c.coefficient_unit),SI_UNITY))
                    for c in species if sign*c.coefficient>0])
                verify_nuclear_mass_defect(participants(-1),participants(1),p.release_energy_J)
            end
            if p.balance_kind=="reaction" && !isempty(p.boundary_id)
                pid in releaseids || throw(ArgumentError("prompt escape process $pid needs a declared gross release"))
                channel=boundaries["boundaries"][p.boundary_id]["channels"]["prompt_escape:"*pid]
                escaped=Float64(channel["output"])
                release_terms[pid]=total+escaped
                process_records[pid]=Dict("kind"=>"release","amounts_J"=>[amounts;escaped])
                process_records["$pid:prompt_escape"]=Dict("kind"=>"boundary","amounts_J"=>[-escaped],
                    "boundary_ids"=>[p.boundary_id])
            elseif !isempty(p.boundary_id)
                pid in releaseids && throw(ArgumentError("boundary process $pid cannot also be release"))
                process_records[pid]=Dict("kind"=>"boundary","amounts_J"=>amounts,"boundary_ids"=>[p.boundary_id])
            elseif p.balance_kind=="spatial_flux"
                matching=[r for r in values(boundaries["boundaries"]) if get(r,"spatial_face_process","")==pid]
                matching_ids=[bid for (bid,r) in boundaries["boundaries"] if get(r,"spatial_face_process","")==pid]
                requests=get(model.physical_task,"spatial_face_accounts",Dict{String,Any}())
                config=requests isa AbstractDict ? get(requests,pid,nothing) : nothing
                split=config isa AbstractDict ? get(config,"split_components",nothing) : nothing
                if split===nothing
                    length(matching)==1 && only(matching)["status"]=="computed" &&
                        haskey(only(matching),"energy_input_J") && !haskey(only(matching),"split_component") ||
                        throw(ArgumentError("spatial energy process $pid lacks a unique validated face boundary"))
                else
                    split isa AbstractVector && length(split)>=2 && length(matching)==length(split) ||
                        throw(ArgumentError("spatial energy process $pid lacks all declared split boundaries"))
                    ids=String[];groups=String[]
                    for item in split
                        item isa AbstractDict || throw(ArgumentError("split boundary declaration must be a table"))
                        id=String(get(item,"id",""));group=String(get(item,"boundary_id",""))
                        !isempty(id) && !isempty(group) || throw(ArgumentError("split boundary needs component and boundary identifiers"))
                        push!(ids,id);push!(groups,group)
                        record=get(boundaries["boundaries"],group,nothing)
                        record isa AbstractDict && get(record,"status","")=="computed" &&
                            get(record,"spatial_face_process","")==pid && get(record,"split_component","")==id &&
                            haskey(record,"energy_input_J") && haskey(record,"energy_output_J") ||
                            throw(ArgumentError("spatial energy process $pid has an incomplete split boundary"))
                    end
                    length(unique(ids))==length(ids) && length(unique(groups))==length(groups) ||
                        throw(ArgumentError("spatial energy split boundaries or components are duplicated"))
                end
                process_records[pid]=Dict("kind"=>"boundary","amounts_J"=>amounts,"boundary_ids"=>matching_ids)
            elseif p.balance_kind in ("internal_exchange","integrated_exchange","closed_spatial_flux")
                pid in releaseids && throw(ArgumentError("internal exchange $pid cannot also be release"))
                scale=max(sum(abs,amounts),1e-12)
                abs(total)<=tolerance*scale || throw(ArgumentError("internal energy exchange $pid does not cancel"))
                internal[pid]=Dict("net_J"=>total,"gross_J"=>sum(abs,amounts))
                process_records[pid]=Dict("kind"=>"internal_exchange","amounts_J"=>amounts)
            elseif pid in releaseids
                release_terms[pid]=total
                process_records[pid]=Dict("kind"=>"release","amounts_J"=>amounts)
            else
                throw(ArgumentError("energy process $pid has neither a boundary, paired exchange nor declared release"))
            end
        end
        issubset(releaseids,energyprocesses) || throw(ArgumentError("release list contains a missing energy process"))
        records=boundaries["boundaries"]
        energy_boundary_ids=sort!([id for (id,r) in records if haskey(r,"energy_input_J")])
        snapshot=system_accounting_snapshot(inventories,[records[id] for id in energy_boundary_ids],
            internal,release_terms,ownership.groups;tolerance,processes=process_records,boundary_ids=energy_boundary_ids,
            reaction_reservoirs)
        uses=get(model.physical_task,"boundary_uses",nothing)
        merge!(result,system_energy_summary(snapshot,records,uses,get(contract,"gains",nothing),release_terms))
        merge!(result,Dict{String,Any}("scope"=>String(scope),"inventories"=>inventories,
            "derived_energy_views"=>derived_views,"internal_exchange"=>internal,
            "owned_derived_energy"=>Dict(id=>owned_specs[id] for id in owned_ids),
            "energy_component_claims"=>ownership.claims,"component_ownership_basis"=>ownership.basis))
    catch err
        (is_physical_input_error(err) || err isa KeyError) || rethrow()
        result["reason"]=sprint(showerror,err)
    end
    result
end
