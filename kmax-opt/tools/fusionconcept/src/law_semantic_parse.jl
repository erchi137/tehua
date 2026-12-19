function parse_semantic_model(raw::AbstractDict)::SemanticModel
    cand = get(raw, "candidate", nothing)
    cand isa AbstractDict || throw(ArgumentError("semantic input requires [candidate] metadata"))
    sem = get(raw, "semantic", nothing)
    sem isa AbstractDict || throw(ArgumentError("semantic input requires [semantic] declarations"))
    Int(get(sem, "version", 0)) == 1 || throw(ArgumentError("semantic.version must be 1"))
    candidate_id = String(get(cand, "id", ""))
    candidate_name = String(get(cand, "name", ""))
    !isempty(candidate_id) && !isempty(candidate_name) ||
        throw(ArgumentError("candidate.id and candidate.name are required metadata"))

    regions = Dict{String,SemanticRegion}()
    stores = Dict{String,SemanticStore}()
    semantic_parameters = Dict{String,SemanticParameter}()
    conserved_processes = Dict{String,SemanticConservedProcess}()
    algebraic_relations = Dict{String,SemanticAlgebraicRelation}()
    computed_processes = Dict{String,SemanticComputedProcess}()
    residual_relations = Dict{String,SemanticResidualRelation}()
    derived_relations = Dict{String,SemanticDerivedRelation}()
    boundaries = Dict{String,SemanticBoundary}()
    processes = Dict{String,SemanticProcess}()
    all_ids = Set{String}()

    for item in _sem_items(sem, "regions")
        id = _sem_unique_id(get(item, "id", ""), all_ids, "object")
        geometry = String(get(item, "geometry_kind", ""))
        owner = String(get(item, "owner", ""))
        !isempty(geometry) && !isempty(owner) || throw(ArgumentError("semantic region $id needs geometry_kind and owner"))
        regions[id] = SemanticRegion(id, geometry, owner,
            Dict{String,Any}(String(k)=>v for (k,v) in get(item, "properties", Dict{String,Any}())))
    end

    for item in _sem_items(sem, "stores")
        id = _sem_unique_id(get(item, "id", ""), all_ids, "object")
        quantity = String(get(item, "quantity", ""))
        unit = String(get(item, "unit", ""))
        isempty(quantity) && throw(ArgumentError("semantic store $id must declare its physical quantity"))
        legacy_store=quantity=="energy" && !haskey(item,"shape")
        type_raw=Dict{String,Any}(String(k)=>v for (k,v) in item)
        legacy_store && (type_raw["shape"]="scalar")
        haskey(type_raw,"shape") || throw(ArgumentError("semantic store $id requires an explicit shape"))
        type = parse_port_type(type_raw)
        if type.shape in (:cells,:faces,:edges)
            haskey(item,"space") && !isempty(String(item["space"])) && haskey(item,"spatial_extents") ||
                throw(ArgumentError("semantic field store $id needs an explicit space, location and spatial extents"))
            shape=FieldShape(;components=Tuple(Int.(get(item,"component_extents",Int[]))),
                space=String(item["space"]),location=type.shape,spatial=Tuple(Int.(item["spatial_extents"])))
            type=TypeSpec(unit,type.shape,TypedPhysicalType(parse_si_unit(unit),shape))
        end
        expected_units=Dict("energy"=>"J","energy_density"=>"J/m^3",
            "particle_inventory"=>"1","species"=>"1","mass"=>"kg",
            "species_density"=>"1/m^3","momentum"=>"kg m/s","momentum_density"=>"kg/(m^2 s)","charge_density"=>"C/m^3")
        haskey(expected_units,quantity) && !unit_compatible(type.physical.unit,parse_si_unit(expected_units[quantity])) &&
            throw(ArgumentError("semantic store $id quantity $quantity has incompatible unit '$unit'"))
        raw_initial=get(item,"initial_value",nothing)
        raw_initial===nothing && throw(ArgumentError("semantic store $id requires an explicit initial value"))
        initial = normalize_port_value(raw_initial,type)
        TypedPhysicalValue(initial,type.physical;context="semantic store $id initial value")
        raw_scale=get(item,"reference_scale",initial isa Real ? abs(initial) : nothing)
        raw_scale isa Real && !(raw_scale isa Bool) || throw(ArgumentError("semantic store $id requires an explicit positive scalar reference_scale"))
        scale=Float64(raw_scale)
        region = String(get(item, "region_id", ""))
        owner = String(get(item, "ownership", ""))
        haskey(regions, region) || throw(ArgumentError("semantic store $id refers to missing physical region '$region'"))
        !isempty(owner) || throw(ArgumentError("semantic store $id must declare ownership"))
        isfinite(scale) && scale > 0 || throw(ArgumentError("semantic store $id requires a positive finite reference_scale"))
        legacy_store && !(initial>0) && throw(ArgumentError("semantic store $id requires positive finite initial energy"))
        thermal = Bool(get(item, "thermal", legacy_store))
        capacity = nothing
        capacity_type = nothing
        temperature_min = nothing
        temperature_max = nothing
        if thermal
            quantity=="energy" && type.shape==:scalar || throw(ArgumentError("thermal capacity closure currently requires a global energy scalar"))
            capacity = Float64(get(item, "heat_capacity", NaN))
            capacity_unit = String(get(item, "heat_capacity_unit", "J/K"))
            capacity_type = TypeSpec(capacity_unit, :scalar)
            unit_compatible(capacity_type.physical.unit, parse_si_unit("J/K")) ||
                throw(ArgumentError("semantic store $id heat_capacity must have energy/temperature units"))
            isfinite(capacity) && capacity > 0 || throw(ArgumentError("semantic store $id heat_capacity must be finite and positive"))
            bounds = Float64.(get(item, "temperature_domain_K", Float64[]))
            length(bounds) == 2 && all(isfinite, bounds) && bounds[1] > 0 && bounds[1] < bounds[2] ||
                throw(ArgumentError("semantic store $id temperature_domain_K must be [positive_min, larger_max]"))
            temperature_min, temperature_max = bounds
        else
            any(haskey(item, key) for key in ("heat_capacity", "heat_capacity_unit", "temperature_domain_K")) &&
                throw(ArgumentError("nonthermal semantic store $id must not declare heat capacity or a temperature domain"))
        end
        !legacy_store && !haskey(item,"physical_domain") && throw(ArgumentError("semantic store $id requires an explicit physical_domain"))
        physical_domain = String(get(item, "physical_domain", "positive"))
        physical_domain in ("positive", "nonnegative", "signed") ||
            throw(ArgumentError("semantic store $id physical_domain must be positive, nonnegative or signed"))
        values_initial=initial isa Real ? (initial,) : initial
        physical_domain=="positive" && !all(>(0),values_initial) && throw(ArgumentError("semantic store $id initial value violates positive domain"))
        physical_domain=="nonnegative" && !all(>=(0),values_initial) && throw(ArgumentError("semantic store $id initial value violates nonnegative domain"))
        !legacy_store && !haskey(item,"initial_role") && throw(ArgumentError("semantic store $id requires independent or derived initial_role"))
        state_role=String(get(item,"state_role","differential"))
        state_role in ("differential","algebraic") || throw(ArgumentError("semantic store $id state_role must be differential or algebraic"))
        initial_role=String(get(item,"initial_role","independent"))
        if state_role=="differential"
            initial_role in ("independent","derived","projected","constructed") || throw(ArgumentError("semantic differential store $id requires an independent, derived, constructed or explicitly projected initial role"))
        else
            initial_role=="guess" || throw(ArgumentError("algebraic store $id requires an initial guess, not an independent or derived initial value"))
        end
        raw_properties=get(item,"conserved_properties",Dict{String,Any}())
        raw_properties isa AbstractDict || throw(ArgumentError("semantic store $id conserved_properties must be a table"))
        properties=Dict{String,Float64}()
        for (name,value) in raw_properties
            value isa Real && !(value isa Bool) && isfinite(value) ||
                throw(ArgumentError("semantic store $id conserved property $name must be finite"))
            properties[String(name)]=Float64(value)
        end
        energy_role=String(get(item,"energy_role","unknown"))
        energy_role in ("unknown","inventory","derived_field","derived_inventory","interaction") ||
            throw(ArgumentError("semantic store $id has unsupported energy_role '$energy_role'"))
        rate_scale_raw=get(item,"reference_rate_scale",nothing)
        rate_scale = if rate_scale_raw===nothing
            nothing
        else
            values=rate_scale_raw isa Real && !(rate_scale_raw isa Bool) ? [Float64(rate_scale_raw)] :
                rate_scale_raw isa AbstractVector ? Float64.(vec(rate_scale_raw)) :
                throw(ArgumentError("semantic store $id reference_rate_scale must be a scalar or flattened vector"))
            count=length(initial isa Real ? [initial] : vec(initial))
            all(x->isfinite(x)&&x>0,values) && length(values) in (1,count) ||
                throw(ArgumentError("semantic store $id reference_rate_scale must be positive and match its state dimensions"))
            length(values)==1 ? only(values) : values
        end
        raw_rate_guess=get(item,"initial_rate_guess",nothing)
        state_role=="algebraic" && raw_rate_guess!==nothing && throw(ArgumentError("algebraic store $id cannot declare an initial rate guess"))
        rate_guess = if raw_rate_guess===nothing
            nothing
        else
            rate_unit="$(type.unit)/s"
            rate_type=TypeSpec(rate_unit,type.shape,TypedPhysicalType(parse_si_unit(rate_unit),type.physical.shape))
            value=normalize_port_value(raw_rate_guess,rate_type)
            TypedPhysicalValue(value,rate_type.physical;context="semantic store $id initial rate guess")
            value
        end
        function parse_bound(key)
            raw=get(item,key,nothing);raw===nothing && return nothing
            values=raw isa Real && !(raw isa Bool) ? [Float64(raw)] : raw isa AbstractVector ? Float64.(vec(raw)) :
                throw(ArgumentError("semantic store $id $key must be a finite scalar or flattened vector"))
            all(isfinite,values) && length(values) in (1,length(initial isa Real ? [initial] : vec(initial))) ||
                throw(ArgumentError("semantic store $id $key must match its state dimensions"))
            length(values)==1 ? only(values) : values
        end
        lower=parse_bound("lower_bound");upper=parse_bound("upper_bound")
        flat=initial isa Real ? [Float64(initial)] : Float64.(vec(initial))
        lo=lower===nothing ? fill(-Inf,length(flat)) : lower isa Real ? fill(lower,length(flat)) : lower
        hi=upper===nothing ? fill(Inf,length(flat)) : upper isa Real ? fill(upper,length(flat)) : upper
        all(lo .<= hi) && all(flat .>= lo) && all(flat .<= hi) ||
            throw(ArgumentError("semantic store $id initial value conflicts with its explicit bounds"))
        layer=String(get(item,"layer","G1"))
        layer in ("G1","G2","G3") || throw(ArgumentError("semantic store $id has invalid layer $layer"))
        account_class=String(get(item,"account_class","unclassified"))
        isempty(account_class) && throw(ArgumentError("semantic store $id account_class cannot be empty"))
        initial_construction=String(get(item,"initial_construction",""))
        (initial_role=="constructed") == !isempty(initial_construction) || throw(ArgumentError("semantic store $id constructed initial role requires explicit construction provenance"))
        store = SemanticStore(id, quantity, type, initial, scale, region, owner,
            thermal, capacity, capacity_type, temperature_min, temperature_max, physical_domain,initial_role,
            properties,energy_role,rate_scale,state_role,rate_guess,lower,upper,layer,account_class,initial_construction)
        if thermal
            temp = _sem_store_temperature(store, initial)
            store.temperature_min_K <= temp <= store.temperature_max_K ||
                throw(ArgumentError("semantic store $id initial state $(temp) K is outside its declared temperature domain [$(store.temperature_min_K), $(store.temperature_max_K)] K"))
        end
        stores[id] = store
    end
    isempty(stores) && throw(ArgumentError("semantic input declares no stores"))

    for item in _sem_items(sem,"parameters")
        id=_sem_unique_id(get(item,"id",""),all_ids,"parameter")
        haskey(item,"unit") && haskey(item,"shape") && haskey(item,"value") ||
            throw(ArgumentError("semantic parameter $id requires unit, shape and value"))
        type=parse_port_type(item)
        if type.shape in (:cells,:faces,:edges)
            haskey(item,"space") && !isempty(String(item["space"])) && haskey(item,"spatial_extents") ||
                throw(ArgumentError("semantic field parameter $id needs explicit space and extents"))
            shape=FieldShape(;components=Tuple(Int.(get(item,"component_extents",Int[]))),
                space=String(item["space"]),location=type.shape,spatial=Tuple(Int.(item["spatial_extents"])))
            type=TypeSpec(String(item["unit"]),type.shape,TypedPhysicalType(parse_si_unit(String(item["unit"])),shape))
        end
        value=normalize_port_value(item["value"],type)
        TypedPhysicalValue(value,type.physical;context="semantic parameter $id")
        domain_raw=get(item,"domain",Dict{String,Any}())
        domain_raw isa AbstractDict || throw(ArgumentError("semantic parameter $id domain must be a table"))
        domain=Dict{String,Any}(String(k)=>v for (k,v) in domain_raw)
        if !isempty(domain)
            value isa Real || throw(ArgumentError("semantic parameter $id domain currently requires a scalar"))
            issubset(Set(keys(domain)),Set(["lower","upper","lower_inclusive","upper_inclusive"])) || throw(ArgumentError("semantic parameter $id has unknown domain keys"))
            for side in ("lower","upper")
                haskey(domain,side*"_inclusive") && !haskey(domain,side) && throw(ArgumentError("semantic parameter $id domain inclusivity requires its bound"))
            end
            for (key,cmp,default) in (("lower",>=,true),("upper",<=,true))
                haskey(domain,key) || continue
                limit=domain[key]
                limit isa Real && !(limit isa Bool) && isfinite(limit) || throw(ArgumentError("semantic parameter $id domain limit must be finite"))
                inclusive=get(domain,key*"_inclusive",default)
                inclusive isa Bool || throw(ArgumentError("semantic parameter $id domain inclusivity must be Boolean"))
                ok=inclusive ? cmp(value,limit) : (key=="lower" ? value>limit : value<limit)
                ok || throw(ArgumentError("semantic parameter $id violates its declared $key domain"))
            end
        end
        semantic_parameters[id]=SemanticParameter(id,type,value,domain)
    end

    for item in _sem_items(sem, "boundaries")
        id = _sem_unique_id(get(item, "id", ""), all_ids, "object")
        exchange_type = String(get(item, "exchange_type", ""))
        medium = String(get(item, "external_medium", ""))
        category = String(get(item, "category", ""))
        temperature = nothing
        if exchange_type == "thermal"
            temperature_raw = Float64(get(item, "temperature", NaN))
            temperature_unit = TypeSpec(String(get(item, "temperature_unit", "K")), :scalar)
            unit_compatible(temperature_unit.physical.unit, parse_si_unit("K")) ||
                throw(ArgumentError("semantic boundary $id temperature must use temperature units"))
            temperature = temperature_raw * unit_conversion_factor(
                temperature_unit.physical.unit,parse_si_unit("K"))
            isfinite(temperature) && temperature > 0 ||
                throw(ArgumentError("semantic thermal boundary $id requires a positive finite temperature"))
        elseif !(exchange_type in ("power","species","material","charge","momentum"))
            throw(ArgumentError("semantic boundary $id exchange_type must be thermal, power, species, material, charge or momentum"))
        end
        side = String(get(item, "side", ""))
        sign = Float64(get(item, "sign", NaN))
        side == "system_boundary_exchange" ||
            throw(ArgumentError("semantic boundary $id must declare side=system_boundary_exchange"))
        !isempty(medium) && !isempty(category) && sign in (-1.0, 1.0) ||
            throw(ArgumentError("semantic boundary $id needs external_medium, category and sign +1 or -1"))
        boundaries[id] = SemanticBoundary(id, exchange_type, medium, temperature,
                                           sign, category)
    end

    for item in _sem_items(sem, "processes")
        id = _sem_unique_id(get(item, "id", ""), all_ids, "object")
        kind = String(get(item, "kind", ""))
        quantity = String(get(item, "quantity", ""))
        from_store = String(get(item, "from_store", ""))
        to_store = String(get(item, "to_store", ""))
        boundary_id = String(get(item, "boundary_id", ""))
        from_coef = Float64(get(item, "from_coefficient", NaN))
        to_coef = Float64(get(item, "to_coefficient", NaN))
        required = String(get(item, "required_closure_category", ""))
        quantity == "energy" || throw(ArgumentError("semantic process $id must declare the transported energy quantity"))
        haskey(stores, from_store) || throw(ArgumentError("semantic process $id refers to missing source store '$from_store'"))
        !isempty(required) || throw(ArgumentError("semantic process $id must declare required_closure_category"))
        if kind == "internal_exchange"
            haskey(stores, to_store) || throw(ArgumentError("semantic process $id refers to missing target store '$to_store'"))
            from_store != to_store || throw(ArgumentError("semantic process $id cannot exchange a store with itself"))
            all(isfinite, (from_coef, to_coef)) && from_coef != 0 && to_coef != 0 &&
                abs(from_coef + to_coef) <= 1e-12 ||
                throw(ArgumentError("semantic internal process $id requires finite, nonzero equal/opposite store coefficients"))
            isempty(boundary_id) || throw(ArgumentError("internal process $id cannot also name a boundary"))
        elseif kind == "boundary_exchange"
            haskey(boundaries, boundary_id) || throw(ArgumentError("semantic process $id refers to missing boundary '$boundary_id'"))
            isempty(to_store) || throw(ArgumentError("boundary process $id cannot target an internal store"))
            from_coef == -1.0 || throw(ArgumentError("boundary process $id uses source coefficient -1 for outward-positive flow"))
            to_coef == 0.0 || throw(ArgumentError("boundary process $id must use target_coefficient=0"))
        else
            throw(ArgumentError("semantic process $id kind '$kind' is unsupported; expected internal_exchange or boundary_exchange"))
        end
        ports_raw = get(item, "ports", nothing)
        ports_raw isa AbstractDict || throw(ArgumentError("semantic process $id must declare typed ports"))
        ports = Dict{String,TypeSpec}(String(k)=>_sem_type(v,"semantic process $id port $k")
                                      for (k,v) in ports_raw)
        "power" in keys(ports) || throw(ArgumentError("semantic process $id must declare an output power port"))
        sources_raw = get(item, "input_sources", Dict{String,Any}())
        sources_raw isa AbstractDict || throw(ArgumentError("semantic process $id input_sources must be a table of typed store bindings"))
        input_sources = Dict{String,String}(String(k)=>String(v) for (k,v) in sources_raw)
        for (input_name, source_ref) in input_sources
            input_name in ("temperature_from", "temperature_to", "energy") &&
                throw(ArgumentError("semantic process $id input_sources cannot override built-in input $input_name"))
            startswith(source_ref, "store:") ||
                throw(ArgumentError("semantic process $id input_sources.$input_name must use store:<id>"))
            store_id = source_ref[length("store:")+1:end]
            haskey(stores, store_id) ||
                throw(ArgumentError("semantic process $id input_sources.$input_name refers to missing store '$store_id'"))
        end
        processes[id] = SemanticProcess(id, kind, quantity, from_store, to_store,
            boundary_id, from_coef, to_coef, required, ports, input_sources)
    end
    raw_computed=_sem_items(sem,"computed_processes")
    computed_ids=Set{String}()
    for item in raw_computed
        id=_sem_unique_id(get(item,"id",""),all_ids,"computed process")
        push!(computed_ids,id)
    end
    raw_sources=Dict("process:"*String(item["id"])=>values(get(item,"inputs",Dict())) for item in raw_computed)
    task=get(sem,"physical_task",Dict())
    function context_reads_limit(name,ref)
        pending=[ref];seen=Set{String}()
        while !isempty(pending)
            source=pop!(pending)
            source in seen && continue
            push!(seen,source)
            _sem_context_is_limit(name,source,task) && return true
            append!(pending,get(raw_sources,source,()))
        end
        false
    end
    for item in raw_computed
        id=String(item["id"]);category=String(get(item,"required_closure_category",""))
        raw_expression=get(item,"expression",nothing)
        (isempty(category) != (raw_expression===nothing)) || throw(ArgumentError("computed process $id must declare exactly one closure category or expression"))
        if haskey(item,"model_card_category")
            raw_expression!==nothing || throw(ArgumentError("inline card category requires a baseline expression"))
            category=String(item["model_card_category"])
        end
        raw_inputs=get(item,"inputs",nothing)
        raw_inputs isa AbstractDict && !isempty(raw_inputs) || throw(ArgumentError("computed process $id requires input bindings"))
        bindings=Dict{String,String}()
        context=get(item,"available_context_ports",Dict{String,String}())
        context isa AbstractDict && (isempty(context) || (!isempty(category) && raw_expression!==nothing)) ||
            throw(ArgumentError("computed process $id requires an inline closure slot for available context ports"))
        isempty(intersect(keys(raw_inputs),keys(context))) ||
            throw(ArgumentError("computed process $id context cannot shadow baseline inputs"))
        for (port,raw_ref) in merge(raw_inputs,context)
            ref=String(raw_ref)
            if haskey(context,port)
                context_reads_limit(String(port),ref) &&
                    throw(ArgumentError("constraint_limit_input: computed process $id cannot bind context $port from $ref"))
                (startswith(ref,"rate:") || ref=="time") &&
                    throw(ArgumentError("computed process $id context $port requires a read-only physical source"))
            end
            if startswith(ref,"store:")
                haskey(stores,ref[length("store:")+1:end]) || throw(ArgumentError("computed process $id binds missing store $ref"))
            elseif startswith(ref,"rate:")
                sid=ref[length("rate:")+1:end]
                haskey(stores,sid) && stores[sid].state_role=="differential" || throw(ArgumentError("computed process $id binds missing differential rate $ref"))
            elseif startswith(ref,"temperature:")
                sid=ref[length("temperature:")+1:end]
                haskey(stores,sid) && stores[sid].thermal || throw(ArgumentError("computed process $id binds missing thermal store $ref"))
            elseif startswith(ref,"parameter:")
                haskey(semantic_parameters,ref[length("parameter:")+1:end]) || throw(ArgumentError("computed process $id binds missing parameter $ref"))
            elseif startswith(ref,"process:")
                ref[length("process:")+1:end] in computed_ids || throw(ArgumentError("computed process $id binds missing process $ref"))
            elseif ref=="time"
                nothing
            else
                throw(ArgumentError("computed process $id binding $port has unsupported source"))
            end
            bindings[String(port)]=ref
        end
        layer=String(get(item,"layer",""))
        layer in ("G1","G2","G3") || throw(ArgumentError("computed process $id requires an explicit G1, G2 or G3 layer"))
        nodes=Dict{String,ASTNode}(); root=""
        if raw_expression!==nothing
            nodes,root=_sem_process_expression(id,raw_expression)
        end
        error=haskey(item,"model_error") ? _sem_process_model_error(id,bindings,item["model_error"]) : Dict{String,Any}()
        context_bindings=Dict{String,String}(k=>pop!(bindings,k) for k in keys(context))
        computed_processes[id]=SemanticComputedProcess(id,category,bindings,layer,nodes,root,error,context_bindings)
    end

    for item in _sem_items(sem,"conserved_processes")
        id=_sem_unique_id(get(item,"id",""),all_ids,"process")
        category=String(get(item,"required_closure_category",""))
        raw_expression=get(item,"expression",nothing)
        (isempty(category) != (raw_expression===nothing)) || throw(ArgumentError("semantic process $id must declare exactly one closure category or expression"))
        raw_inputs=get(item,"inputs",nothing)
        raw_inputs isa AbstractDict && !isempty(raw_inputs) || throw(ArgumentError("semantic process $id requires input bindings"))
        bindings=Dict{String,String}()
        for (key,raw_ref) in raw_inputs
            ref=String(raw_ref)
            if startswith(ref,"store:")
                haskey(stores,ref[length("store:")+1:end]) || throw(ArgumentError("semantic process $id binds missing store $ref"))
            elseif startswith(ref,"rate:")
                sid=ref[length("rate:")+1:end]
                haskey(stores,sid) && stores[sid].state_role=="differential" || throw(ArgumentError("semantic process $id binds missing differential rate $ref"))
            elseif startswith(ref,"temperature:")
                sid=ref[length("temperature:")+1:end]
                haskey(stores,sid) && stores[sid].thermal || throw(ArgumentError("semantic process $id binds missing thermal store $ref"))
            elseif startswith(ref,"parameter:")
                haskey(semantic_parameters,ref[length("parameter:")+1:end]) || throw(ArgumentError("semantic process $id binds missing parameter $ref"))
            elseif startswith(ref,"process:")
                haskey(computed_processes,ref[length("process:")+1:end]) || throw(ArgumentError("semantic process $id binds missing computed process $ref"))
            elseif ref=="time"
                nothing
            else
                throw(ArgumentError("semantic process $id binding $key must refer to a store or parameter"))
            end
            bindings[String(key)]=ref
        end
        raw_contributions=get(item,"contributions",nothing)
        raw_contributions isa AbstractVector && !isempty(raw_contributions) ||
            throw(ArgumentError("semantic process $id requires declared conserved-store contributions"))
        contributions=SemanticContribution[]
        targets=Set{String}()
        for contribution in raw_contributions
            contribution isa AbstractDict || throw(ArgumentError("semantic process $id contribution must be a table"))
            store_id=String(get(contribution,"store",""))
            haskey(stores,store_id) || throw(ArgumentError("semantic process $id targets missing store $store_id"))
            store_id in targets && throw(ArgumentError("semantic process $id repeats store $store_id; declare its net coefficient explicitly"))
            coefficient=get(contribution,"coefficient",nothing)
            coefficient isa Real && !(coefficient isa Bool) && isfinite(coefficient) && !iszero(coefficient) ||
                throw(ArgumentError("semantic process $id requires finite nonzero contribution coefficient"))
            unit=String(get(contribution,"unit","")); isempty(unit) && throw(ArgumentError("semantic process $id contribution unit is required"))
            parse_si_unit(unit)
            push!(targets,store_id)
            push!(contributions,SemanticContribution(store_id,Float64(coefficient),unit))
        end
        raw_laws=get(item,"conservation_laws",String[])
        raw_laws isa AbstractVector && all(x->x isa AbstractString && !isempty(x),raw_laws) ||
            throw(ArgumentError("semantic process $id conservation_laws must be a string array"))
        laws=String.(raw_laws)
        length(unique(laws))==length(laws) || throw(ArgumentError("semantic process $id repeats a conservation law"))
        boundary_id=String(get(item,"boundary_id",""))
        !isempty(boundary_id) && !haskey(boundaries,boundary_id) && throw(ArgumentError("semantic process $id references missing boundary $boundary_id"))
        nodes,root=raw_expression===nothing ? (Dict{String,ASTNode}(),"") : _sem_process_expression(id,raw_expression)
        kind=String(get(item,"balance_kind","unspecified"))
        kind in ("unspecified","internal_exchange","external_boundary","source","reaction","closed_spatial_flux","spatial_flux","integrated_exchange") || throw(ArgumentError("semantic process $id has unsupported balance_kind $kind"))
        release_raw=get(item,"release_energy",nothing); release=nothing
        if release_raw!==nothing
            release_raw isa AbstractDict || throw(ArgumentError("process $id release_energy requires value and unit"))
            v=get(release_raw,"value",nothing); unit=String(get(release_raw,"unit",""))
            v isa Real && !(v isa Bool) && isfinite(v) && v>0 || throw(ArgumentError("process $id release_energy must be positive and finite"))
            u=parse_si_unit(unit); unit_compatible(u,parse_si_unit("J")) || throw(DimensionMismatch("process $id release_energy must have energy units"))
            release=Float64(v)*unit_conversion_factor(u,parse_si_unit("J"))
        end
        (kind=="reaction") == (release!==nothing) || throw(ArgumentError("process $id requires release_energy exactly for reaction balance"))
        spatial_raw=get(item,"spatial_relation",Dict{String,Any}())
        spatial_raw isa AbstractDict || throw(ArgumentError("process $id spatial_relation must be a table"))
        spatial=Dict{String,String}(String(k)=>String(v) for (k,v) in spatial_raw)
        if kind in ("spatial_flux","integrated_exchange")
            isempty(spatial) && throw(ArgumentError("process $id requires a spatial_relation"))
        elseif kind!="reaction" && !isempty(spatial)
            throw(ArgumentError("process $id cannot declare a spatial_relation"))
        end
        channels_raw=get(item,"reaction_channels",Any[])
        channels_raw isa AbstractVector && all(x->x isa AbstractDict,channels_raw) || throw(ArgumentError("process $id reaction_channels must be tables"))
        !isempty(channels_raw) && kind!="reaction" && throw(ArgumentError("process $id reaction_channels require reaction balance"))
        channels=Dict{String,Any}[Dict{String,Any}(String(k)=>v for (k,v) in entry) for entry in channels_raw]
        account_role=String(get(item,"account_role","unclassified"))
        isempty(account_role) && throw(ArgumentError("semantic process $id account_role cannot be empty"))
        error=haskey(item,"model_error") ? _sem_process_model_error(id,bindings,item["model_error"]) : Dict{String,Any}()
        if get(error,"status","")=="bounded"
            kind in ("spatial_flux","closed_spatial_flux") && throw(ArgumentError("process $id model error must be applied to the shared face flux, not its divergence"))
        end
        conserved_processes[id]=SemanticConservedProcess(id,category,bindings,contributions,laws,boundary_id,nodes,root,kind,release,spatial,channels,account_role,error)
    end
    for item in _sem_items(sem,"algebraic_relations")
        id=_sem_unique_id(get(item,"id",""),all_ids,"algebraic relation")
        state_id=String(get(item,"state",""))
        haskey(stores,state_id) && stores[state_id].state_role=="algebraic" ||
            throw(ArgumentError("semantic relation $id requires a declared algebraic state"))
        category=String(get(item,"required_closure_category",""))
        isempty(category) && throw(ArgumentError("semantic relation $id requires a closure category"))
        raw_inputs=get(item,"inputs",nothing)
        raw_inputs isa AbstractDict && !isempty(raw_inputs) || throw(ArgumentError("semantic relation $id requires input bindings"))
        inputs=Dict{String,String}()
        for (port,raw_ref) in raw_inputs
            ref=String(raw_ref)
            if startswith(ref,"store:")
                haskey(stores,ref[length("store:")+1:end]) || throw(ArgumentError("semantic relation $id binds missing store $ref"))
            elseif startswith(ref,"rate:")
                sid=ref[length("rate:")+1:end]
                haskey(stores,sid) && stores[sid].state_role=="differential" || throw(ArgumentError("semantic relation $id binds missing differential rate $ref"))
            elseif startswith(ref,"parameter:")
                haskey(semantic_parameters,ref[length("parameter:")+1:end]) || throw(ArgumentError("semantic relation $id binds missing parameter $ref"))
            elseif startswith(ref,"process:")
                haskey(computed_processes,ref[length("process:")+1:end]) || throw(ArgumentError("semantic relation $id binds missing computed process $ref"))
            elseif ref=="time"
                nothing
            else
                throw(ArgumentError("semantic relation $id binding $port must refer to a store or parameter"))
            end
            inputs[String(port)]=ref
        end
        scale=get(item,"residual_scale",nothing)
        scale isa Real && !(scale isa Bool) && isfinite(scale) && scale>0 ||
            throw(ArgumentError("semantic relation $id requires positive finite residual_scale in its model output unit"))
        algebraic_relations[id]=SemanticAlgebraicRelation(id,state_id,category,inputs,Float64(scale))
    end
    for item in _sem_items(sem,"residual_relations")
        id=_sem_unique_id(get(item,"id",""),all_ids,"residual relation")
        sid=String(get(item,"state",""));haskey(stores,sid) || throw(ArgumentError("residual relation $id requires a declared state"))
        category=String(get(item,"required_closure_category",""));isempty(category) && throw(ArgumentError("residual relation $id requires a closure category"))
        raw_inputs=get(item,"inputs",nothing);raw_inputs isa AbstractDict && !isempty(raw_inputs) || throw(ArgumentError("residual relation $id requires bindings"))
        bindings=Dict{String,String}()
        for (port,raw_ref) in raw_inputs
            ref=String(raw_ref)
            if startswith(ref,"store:")
                haskey(stores,ref[length("store:")+1:end]) || throw(ArgumentError("residual relation $id binds missing store $ref"))
            elseif startswith(ref,"rate:")
                target=ref[length("rate:")+1:end]
                haskey(stores,target) && stores[target].state_role=="differential" || throw(ArgumentError("residual relation $id binds missing differential rate $ref"))
            elseif startswith(ref,"parameter:")
                haskey(semantic_parameters,ref[length("parameter:")+1:end]) || throw(ArgumentError("residual relation $id binds missing parameter $ref"))
            elseif startswith(ref,"process:")
                haskey(computed_processes,ref[length("process:")+1:end]) || throw(ArgumentError("residual relation $id binds missing process $ref"))
            elseif ref!="time"
                throw(ArgumentError("residual relation $id has unsupported source $ref"))
            end
            bindings[String(port)]=ref
        end
        scale=get(item,"residual_scale",nothing)
        scale isa Real && !(scale isa Bool) && isfinite(scale) && scale>0 || throw(ArgumentError("residual relation $id needs a positive finite residual_scale"))
        residual_relations[id]=SemanticResidualRelation(id,sid,category,bindings,Float64(scale))
    end
    for item in _sem_items(sem,"derived_relations")
        id=_sem_unique_id(get(item,"id",""),all_ids,"derived relation")
        sid=String(get(item,"state",""));haskey(stores,sid) || throw(ArgumentError("derived relation $id requires a declared state"))
        ref=String(get(item,"source",""));startswith(ref,"process:") || throw(ArgumentError("derived relation $id requires a computed-process source"))
        source=ref[length("process:")+1:end];haskey(computed_processes,source) || throw(ArgumentError("derived relation $id binds missing process $ref"))
        scale=get(item,"residual_scale",nothing)
        scale isa Real && !(scale isa Bool) && isfinite(scale) && scale>0 || throw(ArgumentError("derived relation $id needs a positive finite residual_scale"))
        derived_relations[id]=SemanticDerivedRelation(id,sid,source,Float64(scale))
    end
    isempty(processes) && isempty(conserved_processes) && isempty(algebraic_relations) && isempty(residual_relations) && isempty(derived_relations) && throw(ArgumentError("semantic input declares no processes or relations"))

    closures = ClosureContract[]
    for item in _sem_items(sem, "closures")
        id = _sem_unique_id(get(item, "id", ""), all_ids, "object")
        category = String(get(item, "category", ""))
        formula = String(get(item, "formula", ""))
        haskey(semantic_model_registry(),formula) && throw(ArgumentError(
            "semantic closure $id must select a registered model through its process category, not redefine registered formula '$formula'"))
        input_raw = get(item, "input_types", nothing)
        input_raw isa AbstractDict || throw(ArgumentError("semantic closure $id must declare input_types"))
        inputs = Dict{String,TypeSpec}(String(k)=>_sem_type(v,"semantic closure $id input $k")
                                       for (k,v) in input_raw)
        output = _sem_type(get(item, "output_type", nothing), "semantic closure $id output_type")
        conductance = Float64(get(item, "conductance", NaN))
        input_order = String.(get(item, "input_order", String[]))
        isempty(input_order) && formula == "linear_conductance" &&
            (input_order = ["temperature_from", "temperature_to", "conductance"])
        parameters_raw = get(item, "parameters", Dict{String,Any}())
        parameters_raw isa AbstractDict || throw(ArgumentError("semantic closure $id parameters must be a table of typed input values"))
        parameters = Dict{String,Float64}(String(k)=>Float64(v) for (k,v) in parameters_raw)
        if formula == "linear_conductance" && isempty(parameters) && isfinite(conductance)
            parameters["conductance"] = conductance
        end
        lo = Float64(get(item, "temperature_min_K", NaN))
        hi = Float64(get(item, "temperature_max_K", NaN))
        all(isfinite, (lo, hi)) && lo > 0 && hi > lo ||
            throw(ArgumentError("semantic closure $id requires an ordered positive temperature domain"))
        fidelity = String(get(item, "fidelity", ""))
        uncertainty = String(get(item, "uncertainty", ""))
        source = String(get(item, "source", ""))
        !isempty(category) && !isempty(fidelity) && !isempty(uncertainty) && !isempty(source) ||
            throw(ArgumentError("semantic closure $id must declare category, fidelity, uncertainty, and formula/validation source"))
        formula in ("linear_conductance", "boundary_power", "magnetic_mirror_loss",
            "inertial_disassembly_loss", "iec_upscatter_loss", "tandem_mirror_loss",
            "tandem_mirror_capture", "tandem_mirror_escape",
            "spitzer_electron_ion_exchange",
            "sonic_enthalpy_flow", "sonic_material_energy_flow", "hydrogenic_bremsstrahlung") ||
            throw(ArgumentError("semantic closure $id formula '$formula' is unsupported"))
        length(input_order) == length(inputs) && Set(input_order) == Set(keys(inputs)) ||
            throw(ArgumentError("semantic closure $id input_order must list each typed input exactly once"))
        all(isfinite, values(parameters)) ||
            throw(ArgumentError("semantic closure $id parameter values must be finite"))
        issubset(Set(keys(parameters)), Set(keys(inputs))) ||
            throw(ArgumentError("semantic closure $id parameters must name declared typed inputs"))
        if formula == "linear_conductance"
            isfinite(conductance) && conductance > 0 ||
                throw(ArgumentError("semantic closure $id linear_conductance needs a positive conductance"))
            Set(keys(inputs)) == Set(("temperature_from", "temperature_to", "conductance")) ||
                throw(ArgumentError("semantic closure $id linear_conductance inputs must be temperature_from, temperature_to, conductance"))
            for key in ("temperature_from", "temperature_to")
                _sem_is_compatible(TypeSpec("K",:scalar), inputs[key], "semantic closure $id input $key")
            end
            _sem_is_compatible(TypeSpec("W/K",:scalar), inputs["conductance"], "semantic closure $id input conductance")
        else
            isfinite(conductance) || (conductance = 0.0)
        end
        _sem_is_compatible(TypeSpec("K",:scalar), inputs["temperature_from"], "semantic closure $id input temperature_from")
        _sem_is_compatible(output, TypeSpec("W",:scalar), "semantic closure $id output")
        for (key, value) in parameters
            haskey(inputs,key) || throw(ArgumentError("semantic closure $id parameter $key has no typed input"))
            isfinite(value) || throw(ArgumentError("semantic closure $id parameter $key must be finite"))
        end
        assumptions_raw = get(item, "assumptions", ["unknown"])
        assumptions_raw isa AbstractVector && !isempty(assumptions_raw) &&
            all(x->x isa AbstractString && !isempty(x), assumptions_raw) ||
            throw(ArgumentError("semantic closure $id assumptions must be a nonempty string array"))
        conditions = Dict{String,Any}[]
        for condition in get(item, "applicability", Any[])
            condition isa AbstractDict || throw(ArgumentError("semantic closure $id applicability entries must be tables"))
            input = String(get(condition,"input",""))
            haskey(inputs,input) || throw(ArgumentError("semantic closure $id applicability input '$input' is not declared"))
            comparison = String(get(condition,"comparison",""))
            comparison in (">",">=","<","<=") || throw(ArgumentError("semantic closure $id applicability comparison must be >, >=, <, or <="))
            value = get(condition,"value",nothing)
            value isa Real && !(value isa Bool) && isfinite(value) || throw(ArgumentError("semantic closure $id applicability threshold must be finite"))
            unit = String(get(condition,"unit",""))
            isempty(unit) && throw(ArgumentError("semantic closure $id applicability unit is required"))
            unit_compatible(inputs[input].physical.unit,parse_si_unit(unit)) || throw(DimensionMismatch("semantic closure $id applicability unit for $input is incompatible"))
            push!(conditions,Dict{String,Any}("input"=>input,"comparison"=>comparison,"value"=>Float64(value),"unit"=>unit))
        end
        error_raw = get(item, "model_error", Dict{String,Any}("status"=>"unknown"))
        error_raw isa AbstractDict || throw(ArgumentError("semantic closure $id model_error must be a table"))
        if get(error_raw,"status","unknown")=="bounded" && haskey(error_raw,"domain")
            error=_sem_process_model_error(id,Dict(name=>name for name in keys(inputs)),error_raw)
            for condition in error["domain"]
                name=String(condition["input"])
                unit_compatible(inputs[name].physical.unit,parse_si_unit(String(condition["unit"]))) || throw(DimensionMismatch("semantic closure $id model error domain unit incompatible for $name"))
            end
        else
            error = Dict{String,Any}(String(k)=>deepcopy(v) for (k,v) in error_raw)
            status = String(get(error,"status","unknown"))
            status in ("unknown", "bounded") || throw(ArgumentError("semantic closure $id model_error status must be unknown or bounded"))
            status == "unknown" && haskey(error,"sample") && throw(ArgumentError("unknown model error cannot carry an executable sample"))
            if status == "bounded"
                String(get(error,"effect","")) == "relative_output" || throw(ArgumentError("semantic closure $id model_error effect must be relative_output"))
                String(get(error,"unit","")) == "1" || throw(ArgumentError("relative model error must be dimensionless"))
                String(get(error,"shape","")) == "scalar" || throw(ArgumentError("relative model error factor must be scalar"))
                for key in ("basis", "factor", "validity", "unquantified")
                    value=get(error,key,nothing)
                    value isa AbstractString && !isempty(strip(value)) || throw(ArgumentError("semantic closure $id model_error requires $key"))
                end
                loerr=get(error,"lower",nothing); hierr=get(error,"upper",nothing)
                loerr isa Real && !(loerr isa Bool) && isfinite(loerr) && hierr isa Real && !(hierr isa Bool) && isfinite(hierr) && loerr<=hierr ||
                    throw(ArgumentError("semantic closure $id model_error needs ordered finite bounds"))
                get(error,"input_dependence",nothing) == "constant" || throw(ArgumentError("only declared constant model error is currently supported"))
                error["validity"] == "closure_applicability" || throw(ArgumentError("model error validity must be the executable closure applicability domain"))
                if haskey(error,"sample")
                    sample=error["sample"]
                    sample isa Real && !(sample isa Bool) && isfinite(sample) && loerr<=sample<=hierr || throw(ArgumentError("semantic closure $id model_error sample outside declared bounds"))
                end
            end
        end
        push!(closures, ClosureContract(id, category, formula, inputs, input_order, parameters, output,
            conductance, lo, hi, Bool(get(item,"temperature_max_inclusive",true)),
            Int(get(item,"priority",0)), fidelity, uncertainty, source, String.(assumptions_raw), conditions, error))
    end
    # Fail closed for paths not yet wired to the common process-output node.
    unsupported_categories=union(Set(p.required_closure_category for p in values(algebraic_relations)),
        Set(p.required_closure_category for p in values(computed_processes)),
        Set(p.required_closure_category for p in values(residual_relations)))
    shared_samples=Dict{String,Float64}()
    for closure in closures
        error=closure.model_error
        get(error,"status","") == "bounded" && haskey(error,"sample") || continue
        closure.category in unsupported_categories && throw(ArgumentError("sampled model error is not yet supported for non-process closure $(closure.id)"))
        factor=String(error["factor"]); sample=Float64(error["sample"])
        haskey(shared_samples,factor) && shared_samples[factor] != sample &&
            throw(ArgumentError("model error factor $factor has inconsistent samples"))
        shared_samples[factor]=sample
    end
    for process in Iterators.flatten((values(conserved_processes),values(computed_processes)))
        error=process.model_error
        get(error,"status","")=="bounded" && haskey(error,"sample") || continue
        factor=String(error["factor"]); sample=Float64(error["sample"])
        haskey(shared_samples,factor) && shared_samples[factor]!=sample && throw(ArgumentError("model error factor $factor has inconsistent samples"))
        shared_samples[factor]=sample
    end
    # A shared factor cannot be applied to only a subset of its declared
    # outputs: missing samples are not zero and must not silently decorrelate.
    for item in Iterators.flatten((closures,values(conserved_processes),values(computed_processes)))
        error=item.model_error
        get(error,"status","")=="bounded" || continue
        factor=String(error["factor"])
        haskey(shared_samples,factor) && !haskey(error,"sample") &&
            throw(ArgumentError("model error factor $factor is sampled on only part of its declared outputs"))
    end
    required_categories=union(Set(p.required_closure_category for p in values(processes)),
        Set(p.required_closure_category for p in values(conserved_processes)),
        Set(p.required_closure_category for p in values(algebraic_relations)),
        Set(p.required_closure_category for p in values(computed_processes)),
        Set(p.required_closure_category for p in values(residual_relations)))
    for entry in values(semantic_model_registry())
        contract=entry.contract
        contract.category in required_categories || continue
        # Legacy declarations select their explicitly declared models. A
        # previous import may have registered a mathematically identical leaf
        # in the same category; adding that leaf here would create an
        # artificial same-priority ambiguity on the next parse.
        legacy_only=!isempty(processes) && isempty(conserved_processes) && isempty(computed_processes) &&
            isempty(algebraic_relations) && isempty(residual_relations) && isempty(derived_relations)
        legacy_only && any(c->c.category==contract.category,closures) && continue
        _sem_unique_id(contract.id,all_ids,"registered closure")
        push!(closures,contract)
    end
    isempty(closures) && !any(!isempty(p.expression) for p in values(computed_processes)) &&
        !any(!isempty(p.expression) for p in values(conserved_processes)) &&
        !any(_semantic_library_category_available,required_categories) &&
        throw(ArgumentError("semantic input declares no closure contracts or typed expressions"))

    constraints = SemanticConstraintSpec[]
    constraint_ids = Set{String}()
    for item in _sem_items(sem, "constraints")
        id = String(get(item,"id",""))
        _sem_unique_id(id,constraint_ids,"constraint")
        name = String(get(item,"name",""))
        process_id = String(get(item,"process_id",""))
        diagnostic = String(get(item,"diagnostic",""))
        unit = String(get(item,"unit",""))
        comparison = String(get(item,"comparison",""))
        threshold_raw = get(item,"threshold",nothing)
        required_raw = get(item,"required",nothing)
        !isempty(name) && !isempty(diagnostic) && !isempty(unit) ||
            throw(ArgumentError("semantic constraint $id requires explicit name, diagnostic, and unit"))
        any(haskey(collection,process_id) for collection in
            (processes,stores,computed_processes,conserved_processes)) || throw(ArgumentError(
            "semantic constraint $id refers to missing declared source '$process_id'"))
        comparison in (">=","<=") || throw(ArgumentError(
            "semantic constraint $id comparison must be '>=' or '<='"))
        threshold_raw isa Real && !(threshold_raw isa Bool) || throw(ArgumentError(
            "semantic constraint $id requires a numeric threshold"))
        threshold = Float64(threshold_raw)
        isfinite(threshold) || throw(ArgumentError(
            "semantic constraint $id threshold must be finite"))
        required_raw isa Bool || throw(ArgumentError(
            "semantic constraint $id must explicitly declare required = true or false"))
        parse_si_unit(unit)
        basis=String(get(item,"threshold_basis","unknown"))
        aggregation=String(get(item,"aggregation","scalar"))
        aggregation in ("scalar","maximum","minimum") || throw(ArgumentError("constraint $id has unsupported aggregation"))
        push!(constraints,SemanticConstraintSpec(id,name,process_id,diagnostic,unit,
            comparison,threshold,required_raw,basis,aggregation))
    end

    g3 = Dict{String,Vector{SemanticSignalObject}}()
    for key in ("drivers", "sensors", "controls")
        g3[key] = SemanticSignalObject[]
        for item in _sem_items(sem,key)
            id=_sem_unique_id(get(item,"id",""),all_ids,"object")
            ports_raw=get(item,"ports",nothing)
            ports_raw isa AbstractDict && !isempty(ports_raw) ||
                throw(ArgumentError("semantic G3 $key object $id must declare typed ports"))
            ports=Dict{String,TypeSpec}(String(k)=>_sem_type(v,"semantic G3 $key $id port $k")
                                        for (k,v) in ports_raw)
            dependencies=String.(get(item,"dependencies",String[]))
            all(!isempty,dependencies) || throw(ArgumentError("semantic G3 $key object $id has an empty dependency reference"))
            push!(g3[key],SemanticSignalObject(id,ports,dependencies))
        end
    end
    for key in ("drivers", "sensors", "controls")
        isempty(g3[key]) || throw(ArgumentError("semantic G3 $key declarations are parsed with typed ports/dependencies, but dynamic lowering is deferred in Phase 02; refusing to ignore them"))
    end
    isempty(_sem_items(sem,"reactions")) || throw(ArgumentError(
        "semantic reaction declarations are outside this thermal Phase 02 slice; reaction stoichiometry and release channels remain explicit Phase 05 work"))

    raw_task=get(sem,"physical_task",nothing)
    !(isempty(conserved_processes) && isempty(algebraic_relations) && isempty(computed_processes) && isempty(residual_relations) && isempty(derived_relations)) && !(raw_task isa AbstractDict) && throw(ArgumentError(
        "semantic conserved processes require an explicit physical_task, including energy boundary and missing physics"))
    physical_task=raw_task isa AbstractDict ? Dict{String,Any}(String(k)=>v for (k,v) in raw_task) :
        Dict{String,Any}("status"=>"unknown_legacy_input")
    require_system_search_metric(physical_task)
    if !(isempty(conserved_processes) && isempty(algebraic_relations) && isempty(computed_processes) && isempty(residual_relations) && isempty(derived_relations))
        for key in ("scope","energy_boundary","missing_physics")
            haskey(physical_task,key) || throw(ArgumentError("semantic physical_task requires $key"))
        end
    end

    model_id=String(get(sem,"model_id",""))
    !isempty(model_id) || throw(ArgumentError("semantic.model_id is required"))
    typed_surfaces=get(sem,"_typed_surface_sources",SemanticSurfaceSource[])
    typed_surfaces isa AbstractVector && all(x->x isa SemanticSurfaceSource,typed_surfaces) ||
        throw(ArgumentError("surface sources must be built from declared physical geometry"))
    SemanticModel(model_id, candidate_id, candidate_name,
        Int(get(cand,"format_version",1)), regions, stores, boundaries, processes,
        closures, g3, constraints,semantic_parameters,conserved_processes,algebraic_relations,computed_processes,residual_relations,derived_relations,physical_task,SemanticSurfaceSource[typed_surfaces...])
end
