"""Verify that two declared spatial processes describe the same physical faces.

This is an exact declared-geometry check, not a device or flow validation.
"""
function _sem_same_material_face_scope(model::SemanticModel,first_id::String,second_id::String)
    haskey(model.conserved_processes,first_id) && haskey(model.conserved_processes,second_id) || return false
    a=model.conserved_processes[first_id];b=model.conserved_processes[second_id]
    a.balance_kind=="spatial_flux" && b.balance_kind=="spatial_flux" || return false
    for key in ("coordinates","connectivity","region_ids","boundary_vertices","boundary_kinds","periodic_pair_vertices")
        ar=get(a.spatial_relation,key,"");br=get(b.spatial_relation,key,"")
        startswith(ar,"parameter:") && startswith(br,"parameter:") || return false
        ai=ar[length("parameter:")+1:end];bi=br[length("parameter:")+1:end]
        haskey(model.parameters,ai) && haskey(model.parameters,bi) || return false
        ap=model.parameters[ai];bp=model.parameters[bi]
        ap.type.physical==bp.type.physical && isequal(ap.value,bp.value) || return false
    end
    accounts=get(model.physical_task,"spatial_face_accounts",nothing)
    accounts isa AbstractDict || return false
    ac=get(accounts,first_id,nothing);bc=get(accounts,second_id,nothing)
    ac isa AbstractDict && bc isa AbstractDict || return false
    get(ac,"boundary_kind_codes",nothing)==get(bc,"boundary_kind_codes",nothing)
end

function _sem_computed_depends_on(model::SemanticModel,start::String,target::String,seen=Set{String}())
    start==target && return haskey(model.computed_processes,start)
    start in seen && return false
    haskey(model.computed_processes,start) || return false
    push!(seen,start)
    any(ref->startswith(ref,"process:") && _sem_computed_depends_on(model,ref[length("process:")+1:end],target,copy(seen)),
        values(model.computed_processes[start].inputs))
end

"""Account separately for explicitly identified material inventories.

The task declares the inventory identities and required contributions; no
species, mass, energy or missing particle transport is guessed from names.
"""
function semantic_material_ledger(compilation::SemanticCompilation,balances,boundaries)
    task=compilation.model.physical_task
    inventories=get(task,"material_inventories",nothing)
    category=get(boundaries["categories"],"material","unknown")
    known_material=any(s->s.quantity in ("species_density","species","particle_inventory","mass"),values(compilation.model.stores))
    if inventories===nothing && category=="declared_absent" && !known_material
        return Dict{String,Any}("status"=>"not_applicable","scope"=>"no material inventory or external material boundary declared")
    end
    result=Dict{String,Any}("status"=>"incomplete","scope"=>"explicit material inventories and boundaries; no omitted species inferred")
    try
        inventories isa AbstractVector && !isempty(inventories) && all(x->x isa AbstractString && !isempty(x),inventories) ||
            throw(ArgumentError("material inventory list is missing"))
        ids=String.(inventories);length(unique(ids))==length(ids) || throw(ArgumentError("duplicate material inventory"))
        excluded=get(task,"excluded_material_stores",Dict{String,Any}())
        excluded isa AbstractDict || throw(ArgumentError("excluded material stores must have explicit reasons"))
        all(v->v isa AbstractString && !isempty(strip(v)),values(excluded)) || throw(ArgumentError("excluded material store has no reason"))
        known=Set(id for (id,s) in compilation.model.stores if s.quantity in ("species_density","species","particle_inventory","mass"))
        isempty(intersect(Set(ids),Set(String.(collect(keys(excluded)))))) || throw(ArgumentError("material store cannot be both counted and excluded"))
        issubset(known,union(Set(ids),Set(String.(collect(keys(excluded)))))) || throw(ArgumentError("a declared material state is neither inventoried nor explicitly excluded"))
        required=get(task,"required_material_contributions",nothing);basis=get(task,"required_material_contributions_basis",nothing)
        required isa AbstractVector && !isempty(required) && all(x->x isa AbstractString && !isempty(x),required) &&
            basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
            throw(ArgumentError("required material contributions or basis are missing"))
        names=String.(required);length(unique(names))==length(names) || throw(ArgumentError("duplicate material contribution requirement"))
        contribution_map=compilation.source_map["contributions"]
        missing=sort!(collect(setdiff(Set(names),Set(String.(collect(keys(contribution_map)))))))
        isempty(missing) || throw(ArgumentError("missing required material contributions: $(join(missing, ", "))"))
        all(name->String(contribution_map[name]["store_id"]) in ids,names) || throw(ArgumentError("material requirement refers to a non-material inventory"))
        stores=Dict{String,Any}()
        for id in ids
            haskey(compilation.model.stores,id) && haskey(balances,id) || throw(ArgumentError("missing material inventory $id"))
            b=balances[id];get(b,"status","")=="within_tolerance" || throw(ArgumentError("material balance $id is incomplete"))
            a,unit=_sem_integrated_store_parts(compilation,id,b["start"])
            z,endunit=_sem_integrated_store_parts(compilation,id,b["end"])
            unit==endunit || throw(ArgumentError("material inventory unit changed"))
            stores[id]=Dict{String,Any}("unit"=>unit,"initial"=>sum(a),"final"=>sum(z),"change"=>sum(z)-sum(a))
        end
        material_boundaries=Dict{String,Any}(); energy_only=Dict{String,Any}()
        for (bid,b) in boundaries["boundaries"]
            b["domain"]=="material" || continue
            b["status"]=="computed" || throw(ArgumentError("material boundary $bid is incomplete"))
            channels=Dict{String,Any}(); carried_energy=Dict{String,Any}()
            for (sid,channel) in b["channels"]
                if sid in ids
                    channels[sid]=channel
                elseif compilation.model.stores[sid].quantity in ("energy","energy_density")
                    carried_energy[sid]=channel
                elseif compilation.model.stores[sid].quantity in ("momentum","momentum_density")
                    # The classified boundary ledger already owns this momentum flux.
                    continue
                else
                    throw(ArgumentError("material boundary $bid has an unidentified or excluded material channel $sid"))
                end
            end
            if !isempty(channels)
                # A material feed can carry enthalpy across the same declared
                # boundary. Keep the channels separate and associate them at
                # the boundary identity; the energy ledger still owns the
                # energy contribution and this ledger records its material
                # companion without double-counting it as material inventory.
                material_boundaries[bid]=isempty(carried_energy) ? channels :
                    Dict{String,Any}("material_channels"=>channels,"carried_energy_channels"=>carried_energy,
                        "energy_material_association"=>"same explicitly declared external material boundary")
            elseif !isempty(carried_energy)
                energy_only[bid]=carried_energy
            else
                throw(ArgumentError("material boundary $bid has no identified material or carried-energy channel"))
            end
        end
        links=get(task,"material_energy_companions",Dict{String,Any}())
        links isa AbstractDict && Set(String.(keys(links)))==Set(keys(energy_only)) ||
            throw(ArgumentError("each energy-only material boundary needs exactly one explicit companion declaration"))
        for (bid,energy_channels) in energy_only
            declaration=links[bid];declaration isa AbstractDict || throw(ArgumentError("material energy companion must be a table"))
            companions=get(declaration,"material_boundaries",nothing);basis=get(declaration,"basis",nothing)
            companions isa AbstractVector && !isempty(companions) && all(x->x isa AbstractString && !isempty(x),companions) &&
                length(unique(companions))==length(companions) && basis isa AbstractString && !isempty(strip(basis)) &&
                lowercase(strip(basis))!="unknown" || throw(ArgumentError("material energy companion boundaries and basis are required"))
            energy_boundary=boundaries["boundaries"][bid];energy_pid=String(get(energy_boundary,"spatial_face_process",""))
            component=String(get(energy_boundary,"split_component",""));accounts=task["spatial_face_accounts"]
            energy_config=get(accounts,energy_pid,nothing);energy_config isa AbstractDict || throw(ArgumentError("energy face process declaration is missing"))
            specs=get(energy_config,"split_components",nothing)
            specs isa AbstractVector || throw(ArgumentError("energy-only material boundary requires an explicit face component"))
            hits=filter(x->x isa AbstractDict && get(x,"id","")==component && get(x,"boundary_id","")==bid,specs)
            length(hits)==1 || throw(ArgumentError("energy boundary component is not uniquely declared"))
            component_process=String(get(only(hits),"process",""));energy_flow=String(get(declaration,"energy_flow_process",""))
            _sem_computed_depends_on(compilation.model,component_process,energy_flow) || throw(ArgumentError("energy component is not connected to its declared flow process"))
            eproc=compilation.model.computed_processes[energy_flow]
            for other in String.(companions)
                haskey(material_boundaries,other) || throw(ArgumentError("companion material boundary has no accounted inventory"))
                material_boundary=boundaries["boundaries"][other];material_pid=String(get(material_boundary,"spatial_face_process",""))
                _sem_same_material_face_scope(compilation.model,energy_pid,material_pid) || throw(ArgumentError("material and energy boundary faces do not match"))
                relation=compilation.model.conserved_processes[material_pid].spatial_relation
                actual_flux=String(get(relation,"face_flux",""));material_flow=String(get(declaration,"material_flow_process",""))
                _sem_computed_depends_on(compilation.model,actual_flux,material_flow) || throw(ArgumentError("material boundary is not connected to its declared flow process"))
                mproc=compilation.model.computed_processes[material_flow]
                for port in ("velocity","mesh_velocity")
                    haskey(eproc.inputs,port) && haskey(mproc.inputs,port) && eproc.inputs[port]==mproc.inputs[port] ||
                        throw(ArgumentError("material and carried-energy flow must share their declared $port source"))
                end
            end
            material_boundaries[bid]=Dict{String,Any}("energy_channels"=>energy_channels,
                "companion_material_boundaries"=>String.(companions),"basis"=>String(basis),
                "scope"=>"declared same-face and same-velocity association; no unmodeled species inferred")
        end
        merge!(result,Dict{String,Any}("status"=>"computed","inventories"=>stores,
            "boundaries"=>material_boundaries,"required_contributions"=>names,"basis"=>String(basis)))
    catch err
        result["reason"]=sprint(showerror,err)
    end
    result
end
