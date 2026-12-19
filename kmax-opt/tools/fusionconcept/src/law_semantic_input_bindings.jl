function _sem_store_temperature(store::SemanticStore, value::Real)
    store.thermal && store.heat_capacity !== nothing && store.heat_capacity_type !== nothing ||
        throw(ArgumentError("semantic store $(store.id) has no thermal temperature mapping"))
    energy_J = Float64(value) * unit_conversion_factor(store.type.physical.unit, parse_si_unit("J"))
    capacity_J_K = store.heat_capacity *
        unit_conversion_factor(store.heat_capacity_type.physical.unit, parse_si_unit("J/K"))
    energy_J / capacity_J_K
end

function _sem_store_energy_in_unit(store::SemanticStore, temperature_K::Real)
    store.thermal && store.heat_capacity !== nothing && store.heat_capacity_type !== nothing ||
        throw(ArgumentError("semantic store $(store.id) has no thermal temperature mapping"))
    capacity_J_K = store.heat_capacity *
        unit_conversion_factor(store.heat_capacity_type.physical.unit, parse_si_unit("J/K"))
    capacity_J_K * Float64(temperature_K) /
        unit_conversion_factor(store.type.physical.unit, parse_si_unit("J"))
end

function _sem_temperature_inputs(model::SemanticModel, process::SemanticProcess)
    from = model.stores[process.from_store]
    from.thermal || throw(SemanticAssemblyError("missing_thermal_state",process.id,
        "semantic process $(process.id) requires temperature_from but source store $(from.id) is nonthermal",
        Dict{String,Any}("process_id"=>process.id,"store_id"=>from.id)))
    temperatures = Dict("temperature_from"=>_sem_store_temperature(from,from.initial_value))
    if process.kind == "internal_exchange"
        to = model.stores[process.to_store]
        to.thermal && (temperatures["temperature_to"] = _sem_store_temperature(to,to.initial_value))
    else
        boundary = model.boundaries[process.boundary_id]
        if boundary.temperature_K !== nothing
            temperatures["temperature_to"] = Float64(boundary.temperature_K)
        end
    end
    temperatures
end

function _sem_condition_value(model::SemanticModel, process::SemanticProcess,
                              closure::ClosureContract, input::String)
    temperatures = _sem_temperature_inputs(model,process)
    if haskey(temperatures,input)
        return (temperatures[input], "K")
    elseif input == "energy"
        store = model.stores[process.from_store]
        return (store.initial_value, store.type.unit)
    elseif haskey(process.input_sources,input)
        ref=process.input_sources[input]
        store=model.stores[ref[length("store:")+1:end]]
        return (store.initial_value,store.type.unit)
    elseif haskey(closure.parameters,input)
        return (closure.parameters[input],closure.input_types[input].unit)
    end
    nothing
end

function _sem_choose_closure(model::SemanticModel, process::SemanticProcess)
    available = filter(c->c.category==process.required_closure_category,model.closures)
    temperatures = _sem_temperature_inputs(model,process)
    isempty(available) && throw(SemanticAssemblyError("missing_closure",process.id,
        "semantic process $(process.id) requires closure category '$(process.required_closure_category)', but no contract is registered; actual inputs=$(temperatures)",
        Dict{String,Any}("process_id"=>process.id,
            "required_closure_category"=>process.required_closure_category,
            "actual_temperature_inputs_K"=>temperatures,
            "available_conditions"=>Any[])))
    unknown = Tuple{ClosureContract,String}[]
    applicable = filter(available) do c
        all(_sem_in_domain(v,c) for v in values(temperatures)) || return false
        for condition in c.applicability
            input=String(condition["input"])
            value=_sem_condition_value(model,process,c,input)
            if value===nothing
                push!(unknown,(c,"$(c.id).$input"))
                return false
            end
            _sem_condition_matches(condition,value[1],value[2]) || return false
        end
        if haskey(semantic_model_registry(),c.formula)
            bound=Dict{String,TypedPhysicalValue}()
            for name in c.input_order
                value=_sem_condition_value(model,process,c,name)
                if value===nothing
                    push!(unknown,(c,"$(c.id).$name"))
                    return false
                end
                physical=TypedPhysicalType(parse_si_unit(value[2]),c.input_types[name].physical.shape)
                bound[name]=TypedPhysicalValue(value[1],physical)
            end
            try
                registered_model_applicable(c,bound) || return false
            catch err
                if err isa SemanticAssemblyError && err.code=="applicability_unknown"
                    push!(unknown,(c,"$(c.id).predicate"))
                    return false
                end
                rethrow()
            end
        end
        true
    end
    best_priority=isempty(applicable) ? typemin(Int) : maximum(c.priority for c in applicable)
    relevant_unknown=[name for (c,name) in unknown if c.priority>=best_priority]
    !isempty(relevant_unknown) && throw(SemanticAssemblyError("applicability_unknown",process.id,
        "semantic process $(process.id) has unknown required applicability inputs: $(join(relevant_unknown, ", "))",
        Dict{String,Any}("process_id"=>process.id,"unknown_inputs"=>relevant_unknown)))
    isempty(applicable) && throw(SemanticAssemblyError("closure_domain_uncovered",process.id,
        "semantic process $(process.id) has no applicable closure in category '$(process.required_closure_category)' at actual temperatures $(temperatures) K; available conditions=$(join([string(c.id,": [",c.temperature_min_K,", ",c.temperature_max_K,c.temperature_max_inclusive ? "]" : ")") for c in available], "; "))",
        Dict{String,Any}("process_id"=>process.id,
            "required_closure_category"=>process.required_closure_category,
            "actual_temperature_inputs_K"=>temperatures,
            "available_conditions"=>[Dict("closure_id"=>c.id,
                "temperature_min_K"=>c.temperature_min_K,
                "temperature_max_K"=>c.temperature_max_K,
                "maximum_inclusive"=>c.temperature_max_inclusive,
                "priority"=>c.priority) for c in available])))
    # Highest declared priority and then narrowest temperature interval are
    # physical selection rules. Names cannot silently decide a remaining tie.
    candidates=filter(c->c.priority==best_priority,applicable)
    narrowest=minimum(c.temperature_max_K-c.temperature_min_K for c in candidates)
    winners=filter(c->c.temperature_max_K-c.temperature_min_K==narrowest,candidates)
    length(winners)==1 || throw(SemanticAssemblyError("ambiguous_closure",process.id,
        "multiple applicable closures have the same priority and domain width",
        Dict{String,Any}("process_id"=>process.id,"closures"=>[c.id for c in winners])))
    only(winners)
end

function _sem_validate_process_contract(process::SemanticProcess, closure::ClosureContract,
                                        model::SemanticModel)
    expected_ports = Set(vcat(collect(keys(closure.input_types)), ["power"]))
    Set(keys(process.ports)) == expected_ports ||
        throw(SemanticAssemblyError("port_type_mismatch",process.id,
            "semantic process $(process.id) ports $(sort!(collect(keys(process.ports)))) do not match closure $(closure.id) inputs and power output $(sort!(collect(expected_ports)))",
            Dict{String,Any}("process_id"=>process.id,"closure_id"=>closure.id,
                "process_ports"=>sort!(collect(keys(process.ports))),
                "required_ports"=>sort!(collect(expected_ports)))))
    for key in keys(closure.input_types)
        try
            _sem_is_compatible(process.ports[key],closure.input_types[key],
                "semantic process $(process.id) port $key against closure $(closure.id)")
        catch err
            throw(SemanticAssemblyError("port_type_mismatch",process.id,
                "semantic process $(process.id) port $key is incompatible with closure $(closure.id): $(sprint(showerror,err))",
                Dict{String,Any}("process_id"=>process.id,"port"=>key,
                    "process_type_unit"=>process.ports[key].unit,
                    "closure_input_unit"=>closure.input_types[key].unit,
                    "closure_id"=>closure.id)))
        end
    end
    reserved = Set(("temperature_from", "temperature_to", "energy"))
    for key in keys(process.input_sources)
        key in keys(closure.input_types) ||
            throw(SemanticAssemblyError("missing_closure_input",process.id,
                "semantic process $(process.id) binds undeclared closure input $key",
                Dict{String,Any}("process_id"=>process.id,"input_port"=>key,"closure_id"=>closure.id)))
    end
    for key in keys(closure.input_types)
        if key == "temperature_from"
            model.stores[process.from_store].thermal || throw(SemanticAssemblyError(
                "missing_thermal_state",process.id,
                "semantic process $(process.id) closure $(closure.id) requires temperature_from from a nonthermal store",
                Dict{String,Any}("process_id"=>process.id,"input_port"=>key,"store_id"=>process.from_store)))
        elseif key == "temperature_to"
            has_target_temperature = if process.kind == "internal_exchange"
                model.stores[process.to_store].thermal
            else
                model.boundaries[process.boundary_id].temperature_K !== nothing
            end
            has_target_temperature || throw(SemanticAssemblyError("missing_closure_input",process.id,
                "semantic process $(process.id) closure $(closure.id) requires temperature_to, but no thermal target state is declared",
                Dict{String,Any}("process_id"=>process.id,"input_port"=>key,"closure_id"=>closure.id)))
        elseif key == "energy"
            nothing # The source store energy is a built-in typed binding.
        elseif haskey(process.input_sources,key)
            haskey(closure.parameters,key) && throw(SemanticAssemblyError(
                "ambiguous_closure_input",process.id,
                "semantic process $(process.id) input $key is declared both as a store binding and a closure parameter",
                Dict{String,Any}("process_id"=>process.id,"input_port"=>key,"closure_id"=>closure.id)))
            source_ref = process.input_sources[key]
            source_id = source_ref[length("store:")+1:end]
            _sem_is_compatible(model.stores[source_id].type,closure.input_types[key],
                "semantic process $(process.id) bound input $key from store $source_id")
        elseif haskey(closure.parameters,key)
            nothing
        else
            throw(SemanticAssemblyError("missing_closure_input",process.id,
                "semantic process $(process.id) closure $(closure.id) input $key has neither a typed source binding nor a declared parameter",
                Dict{String,Any}("process_id"=>process.id,"input_port"=>key,"closure_id"=>closure.id)))
        end
    end
    # The account currently records semantic process traces in watts. Do not
    # silently interpret a scaled output port as watts until that common
    # trace/account interface is generalized.
    if closure.formula in ("spitzer_electron_ion_exchange", "sonic_enthalpy_flow",
            "sonic_material_energy_flow", "hydrogenic_bremsstrahlung")
        unit_conversion_factor(process.ports["power"].physical.unit, parse_si_unit("W")) == 1.0 ||
            throw(ArgumentError("semantic process $(process.id) requires a watt-scaled power port for the shared account"))
    end
    if closure.formula == "spitzer_electron_ion_exchange"
        process.kind == "internal_exchange" ||
            throw(ArgumentError("Spitzer exchange requires two internal thermal stores"))
        all(haskey(closure.parameters, key) for key in ("density", "volume")) ||
            throw(ArgumentError("Spitzer exchange requires fixed density and volume parameters"))
        density = closure.parameters["density"] * unit_conversion_factor(
            closure.input_types["density"].physical.unit, parse_si_unit("1/m^3"))
        volume = closure.parameters["volume"] * unit_conversion_factor(
            closure.input_types["volume"].physical.unit, parse_si_unit("m^3"))
        expected_capacity = 1.5 * density * volume * SI_BOLTZMANN_J_K
        for store_id in (process.from_store, process.to_store)
            store = model.stores[store_id]
            store.thermal || throw(ArgumentError("Spitzer exchange requires thermal stores"))
            actual_capacity = store.heat_capacity * unit_conversion_factor(
                store.heat_capacity_type.physical.unit, parse_si_unit("J/K"))
            isapprox(actual_capacity, expected_capacity; rtol=1e-6, atol=0.0) ||
                throw(ArgumentError("Spitzer exchange requires each heat capacity to equal 3 n V kB / 2"))
        end
    elseif closure.formula in ("sonic_enthalpy_flow", "sonic_material_energy_flow")
        haskey(process.input_sources,"other_energy") && haskey(closure.parameters,"other_capacity") ||
            throw(ArgumentError("sonic flow requires an other_energy store binding and other_capacity"))
        other_id = process.input_sources["other_energy"][length("store:")+1:end]
        other = model.stores[other_id]
        other.thermal || throw(ArgumentError("sonic flow requires a thermal other_energy store"))
        declared = closure.parameters["other_capacity"] * unit_conversion_factor(
            closure.input_types["other_capacity"].physical.unit, parse_si_unit("J/K"))
        actual = other.heat_capacity * unit_conversion_factor(
            other.heat_capacity_type.physical.unit, parse_si_unit("J/K"))
        isapprox(declared,actual; rtol=1e-6,atol=0.0) ||
            throw(ArgumentError("sonic flow other_capacity does not match its bound thermal store"))
    end
    any(key->key in reserved,keys(process.input_sources)) && throw(SemanticAssemblyError(
        "invalid_closure_binding",process.id,
        "semantic process $(process.id) input_sources cannot override built-in state inputs",
        Dict{String,Any}("process_id"=>process.id,"bound_inputs"=>collect(keys(process.input_sources)))))
    any(key->key in reserved,keys(closure.parameters)) && throw(SemanticAssemblyError(
        "invalid_closure_parameter",process.id,
        "semantic process $(process.id) closure $(closure.id) cannot parameterize built-in state inputs",
        Dict{String,Any}("process_id"=>process.id,"parameter_names"=>collect(keys(closure.parameters)))))
    try
        _sem_is_compatible(process.ports["power"],closure.output_type,
            "semantic process $(process.id) output port power against closure $(closure.id)")
    catch err
        throw(SemanticAssemblyError("port_type_mismatch",process.id,
            "semantic process $(process.id) output port power is incompatible with closure $(closure.id): $(sprint(showerror,err))",
            Dict{String,Any}("process_id"=>process.id,"port"=>"power",
                "process_type_unit"=>process.ports["power"].unit,
                "closure_output_unit"=>closure.output_type.unit,"closure_id"=>closure.id)))
    end
end

function _sem_input_operator(id::String, layer::String, port_name::String,
        type::TypeSpec, value, metadata::Dict{String,Any})
    HyperOperator(id,layer,:input_data,Dict{String,TypeSpec}(),
        Dict(port_name=>PortSpec(type,value)),Dict{String,ASTNode}(),"",metadata)
end

function _sem_ast_operator(id::String, layer::String, kind::Symbol,
        inputs::Dict{String,TypeSpec}, output_name::String, output_type::TypeSpec,
        ast::Dict{String,ASTNode}, root::String, metadata::Dict{String,Any})
    if kind==:equation && get(metadata,"semantic_kind","")=="storage_balance"
        metadata["_compiled_semantic_balance"]=_CompiledSemanticBalance()
    end
    HyperOperator(id,layer,kind,inputs,Dict(output_name=>PortSpec(output_type,nothing)),
                  ast,root,metadata)
end

function _sem_guard(process::SemanticProcess, closure::ClosureContract,
                    model::SemanticModel)
    from = model.stores[process.from_store]
    to = process.kind == "internal_exchange" ? model.stores[process.to_store] : nothing
    outside = process.kind == "boundary_exchange" ? model.boundaries[process.boundary_id] : nothing
    guard=Dict{String,Any}(
        "process_id"=>process.id,"closure_id"=>closure.id,
        "from_store"=>from.id,"from_capacity"=>something(from.heat_capacity,0.0),
        "from_capacity_unit"=>(from.heat_capacity_type===nothing ? "J/K" : from.heat_capacity_type.unit),"from_energy_unit"=>from.type.unit,
        "to_store"=>(to===nothing || !to.thermal ? "" : to.id),
        "to_capacity"=>(to===nothing ? 0.0 : something(to.heat_capacity,0.0)),
        "to_capacity_unit"=>(to===nothing || to.heat_capacity_type===nothing ? "J/K" : to.heat_capacity_type.unit),
        "to_energy_unit"=>(to===nothing ? "J" : to.type.unit),
        "temperature_min_K"=>closure.temperature_min_K,
        "temperature_max_K"=>closure.temperature_max_K,
        "temperature_max_inclusive"=>closure.temperature_max_inclusive)
    conditions=Dict{String,Any}[]
    for condition in closure.applicability
        input=String(condition["input"])
        entry=copy(condition)
        if input in ("temperature_from","temperature_to")
            entry["source_kind"]="temperature"
        elseif input=="energy" || haskey(process.input_sources,input)
            entry["source_kind"]="store"
            entry["store_id"]=input=="energy" ? process.from_store : process.input_sources[input][length("store:")+1:end]
        elseif haskey(closure.parameters,input)
            entry["source_kind"]="parameter"
            entry["parameter_value"]=closure.parameters[input]
            entry["parameter_unit"]=closure.input_types[input].unit
        else
            throw(SemanticAssemblyError("applicability_unknown",process.id,
                "required applicability input $input is unbound",Dict{String,Any}("input"=>input)))
        end
        push!(conditions,entry)
    end
    guard["additional_applicability"]=conditions
    # TOML has no null; the runtime guard already treats an absent key as an
    # undeclared external temperature. Do not turn it into a numeric zero.
    if outside!==nothing && outside.temperature_K!==nothing
        guard["external_temperature_K"]=Float64(outside.temperature_K)
    end
    guard
end
