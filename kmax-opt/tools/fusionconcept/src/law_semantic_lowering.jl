"""Select contracts from physical input state and lower declarations to the normal Candidate."""
function lower_semantic_model(raw::AbstractDict)::SemanticCompilation
    physical_input=raw
    g2_edit_report=nothing
    if haskey(raw,"semantic_g2_basis_add")
        physical_input,g2_edit_report=apply_declared_surface_basis(raw)
    end
    prepared=physical_input
    g2_report=nothing
    haskey(physical_input,"semantic") && haskey(physical_input["semantic"],"g2_revolved") && haskey(physical_input["semantic"],"g2_surface") &&
        throw(ArgumentError("declare one G2 surface input; mixed formats cannot be silently discarded"))
    if haskey(physical_input,"semantic") && (haskey(physical_input["semantic"],"g2_revolved") || haskey(physical_input["semantic"],"g2_surface"))
        prepared,g2_report=_r3_expand_revolved(physical_input)
    end
    radial_report=nothing
    if haskey(prepared,"semantic") && haskey(prepared["semantic"],"radial_wall_expansions")
        prepared,radial_report=_sem_expand_radial_walls(prepared)
    end
    model=parse_semantic_model(prepared)
    !(isempty(model.conserved_processes) && isempty(model.algebraic_relations) && isempty(model.computed_processes) && isempty(model.residual_relations) && isempty(model.derived_relations)) && (haskey(raw,"semantic_evolution") || haskey(raw,"semantic_power_evolution")) &&
        throw(ArgumentError("legacy semantic evolution cannot silently discard conserved processes"))
    generation=nothing
    if haskey(raw,"semantic_evolution")
        spec=raw["semantic_evolution"]
        spec isa AbstractDict || throw(ArgumentError("semantic_evolution must be a table"))
        String(get(spec,"rule",""))=="semantic_prescribed_outward_loss" ||
            throw(ArgumentError("unsupported semantic evolution rule"))
        matches=semantic_prescribed_loss_matches(model)
        index=Int(get(spec,"match_index",1))
        1<=index<=length(matches) || throw(ArgumentError("no compatible outward-loss match at index $index"))
        child_id=String(get(spec,"child_id",""))
        isempty(child_id) && throw(ArgumentError("semantic offspring requires a child id"))
        model,generation=semantic_insert_prescribed_loss(model,matches[index];
            child_id,loss_W=Float64(get(spec,"loss_W",NaN)))
        generation["available_matches"]=length(matches)
    end
    power_spec=get(raw,"semantic_power_evolution",nothing)
    power_match=nothing;power_loss=""
    if power_spec!==nothing
        power_spec isa AbstractDict || throw(ArgumentError("semantic_power_evolution must be a table"))
        matches=semantic_power_actuator_matches(model)
        index=Int(get(power_spec,"match_index",1))
        1<=index<=length(matches) || throw(ArgumentError("no compatible bounded-power input match"))
        power_match=matches[index]
        child_id=String(get(power_spec,"child_id",""));isempty(child_id) && throw(ArgumentError("power child id required"))
        model,power_loss=_sem_power_actuator_model(model,power_match,child_id)
    end
    compilation=lower_semantic_model(model)
    if radial_report!==nothing
        compilation.source_map["radial_wall_expansions"]=radial_report
        compilation.report["radial_wall_expansions"]=radial_report
    end
    if g2_report!==nothing
        key=haskey(physical_input["semantic"],"g2_surface") ? "g2_surface" : "g2_revolved"
        compilation.source_map[key]=g2_report
        compilation.report[key]=g2_report
    end
    if haskey(raw,"semantic_g3_rewire")
        spec=raw["semantic_g3_rewire"]
        spec isa AbstractDict || throw(ArgumentError("semantic_g3_rewire must be a table"))
        Set(String.(keys(spec)))==Set(["process","input","source"]) || throw(ArgumentError("G3 rewire requires exactly process, input and source"))
        process=String(spec["process"]);port=String(spec["input"]);source=String(spec["source"])
        site=only(filter(x->x.process_id==process && x.input_port==port,semantic_g3_editable_positions(compilation)))
        edited=semantic_rewire_g3(compilation,process,port,source)
        compilation=semantic_recompile_g3(compilation,edited)
        if g2_report!==nothing
            # Record the actual child semantic identity, not the pre-edit parent.
            child_raw=deepcopy(physical_input)
            item=only(filter(x->String(x["id"])==process,child_raw["semantic"]["computed_processes"]))
            item["inputs"][port]=source
            ids=semantic_surface_identities(child_raw)
            key=haskey(child_raw["semantic"],"g2_surface") ? "g2_surface" : "g2_revolved"
            compilation.source_map[key]["design_identity"]=ids.design
            compilation.source_map[key]["evaluation_identity_inputs"]=ids.evaluation
            compilation.source_map[key]["identity_status"]="recomputed_for_edited_child"
        end
        compilation.report["semantic_g3_rewire"]=Dict("process"=>process,"input"=>port,
            "previous_source"=>site.current_source,"new_source"=>source,"unit"=>site.unit,
            "shape"=>site.shape,"physical_solution_reused"=>false)
    end
    g2_edit_report===nothing || (compilation.report["semantic_g2_basis_add"]=g2_edit_report)
    generation===nothing || (compilation.report["semantic_generation"]=generation)
    power_spec===nothing || (compilation=_sem_attach_power_actuator(compilation,power_match,power_loss,power_spec))
    compilation
end

function lower_semantic_model(model::SemanticModel)::SemanticCompilation
    register_semantic_fv_energy_for_model!(model)
    r08_register_rigid_models!(model)
    semantic_control_contracts(model)
    isempty(model.conserved_processes) && isempty(model.algebraic_relations) && isempty(model.computed_processes) && isempty(model.residual_relations) && isempty(model.derived_relations) || return _sem_lower_conserved(model)
    chosen = Dict{String,ClosureContract}()
    for process in values(model.processes)
        closure = _sem_choose_closure(model,process)
        _sem_validate_process_contract(process,closure,model)
        chosen[process.id] = closure
    end

    operators = Dict{String,HyperOperator}()
    connections = Connection[]
    source_map = Dict{String,Any}("regions"=>Dict{String,Any}(),
        "stores"=>Dict{String,Any}(),"processes"=>Dict{String,Any}(),
        "boundaries"=>Dict{String,Any}())
    flow_by_process = Dict{String,String}()
    equations_by_store = Dict{String,String}()
    terms_by_store = Dict{String,Vector{Tuple{String,Float64,String}}}(
        id=>Tuple{String,Float64,String}[] for id in keys(model.stores))

    for id in sort!(collect(keys(model.regions)))
        region=model.regions[id]
        source_map["regions"][id] = Dict{String,Any}(
            "layer"=>"G2","geometry_kind"=>region.geometry_kind,
            "owner"=>region.owner,"properties"=>region.properties,
            "discretization_status"=>"not_discretized_lumped_case")
    end

    for id in sort!(collect(keys(model.stores)))
        store=model.stores[id]
        sid = _sem_safe_id(id)
        state_id = "semantic_state_$(sid)"
        capacity_id = "semantic_capacity_$(sid)"
        temperature_id = "semantic_temperature_$(sid)"
        inventory_id = "semantic_inventory_$(sid)"
        rate_type = TypeSpec("$(store.type.unit)/s",:scalar)
        energy_factor = unit_conversion_factor(store.type.physical.unit,parse_si_unit("J"))
        metadata = Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"storage",
            "semantic_region_id"=>store.region_id,"ownership"=>store.ownership,
            "state_role"=>"differential","reference_scale"=>store.reference_scale,
            "physical_domain"=>store.physical_domain,"raw_initial_value"=>store.initial_value,
            "initial_value_is_derived"=>false)
        if store.thermal
            capacity_type = something(store.heat_capacity_type)
            capacity = something(store.heat_capacity)
            capacity_factor = unit_conversion_factor(capacity_type.physical.unit,parse_si_unit("J/K"))
            lower = capacity*capacity_factor*something(store.temperature_min_K)/energy_factor
            upper = capacity*capacity_factor*something(store.temperature_max_K)/energy_factor
            metadata["lower_bound"] = lower
            metadata["upper_bound"] = upper
        end
        operators[state_id] = HyperOperator(state_id,"G1",:state,
            Dict{String,TypeSpec}(),
            Dict("value"=>PortSpec(store.type,store.initial_value),
                 "rate"=>PortSpec(rate_type,nothing)),
            Dict{String,ASTNode}(),"",metadata)
        if store.thermal
            capacity_type = something(store.heat_capacity_type)
            capacity = something(store.heat_capacity)
            operators[capacity_id] = _sem_input_operator(capacity_id,"G1","value",
                capacity_type,capacity,
                Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"storage_parameter",
                                 "parameter"=>"constant_heat_capacity"))
            temp_inputs = Dict("energy"=>store.type,"capacity"=>capacity_type)
            temp_ast = Dict("temperature"=>ASTNode(:divide,["\$energy","\$capacity"],
                                                     "K",:scalar,1.0,1))
            operators[temperature_id] = _sem_ast_operator(temperature_id,"G1",:ast,
                temp_inputs,"value",TypeSpec("K",:scalar),temp_ast,"temperature",
                Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"derived_temperature",
                                 "not_an_independent_state"=>true))
            push!(connections,Connection(PortRef(state_id,"value"),PortRef(temperature_id,"energy")))
            push!(connections,Connection(PortRef(capacity_id,"value"),PortRef(temperature_id,"capacity")))
        end
        inventory_ast = Dict("stored_energy"=>ASTNode(:scale,["\$energy"],
            store.type.unit,:scalar,1.0,1))
        inventory_meta = Dict{String,Any}("semantic_id"=>id,
            "semantic_kind"=>"stored_energy_trace",
            "contribution_links"=>Dict("stored_energy"=>[Dict{String,Any}(
                "path"=>"$(inventory_id).stored_energy","store_key"=>id,
                "quantity"=>store.quantity,"unit"=>store.type.unit)]))
        operators[inventory_id] = _sem_ast_operator(inventory_id,"G1",:ast,
            Dict("energy"=>store.type),"value",store.type,inventory_ast,"stored_energy",inventory_meta)
        push!(connections,Connection(PortRef(state_id,"value"),PortRef(inventory_id,"energy")))
        source_map["stores"][id] = Dict{String,Any}(
            "quantity"=>store.quantity,"unit"=>store.type.unit,
            "initial_value"=>store.initial_value,"initial_value_source"=>"semantic input; preserved raw",
            "state_operator"=>state_id,"temperature_operator"=>(store.thermal ? temperature_id : "not_thermal"),
            "inventory_trace"=>"$(inventory_id).stored_energy",
            "region_id"=>store.region_id,"ownership"=>store.ownership,
            "thermal"=>store.thermal,
            "heat_capacity"=>(store.thermal ? store.heat_capacity : "not_declared_nonthermal"),
            "heat_capacity_unit"=>(store.thermal ? store.heat_capacity_type.unit : "not_applicable"),
            "declared_temperature_domain_K"=>(store.thermal ?
                [store.temperature_min_K,store.temperature_max_K] : "not_defined_nonthermal"))
    end

    for id in sort!(collect(keys(model.boundaries)))
        boundary=model.boundaries[id]
        source_map["boundaries"][id] = Dict{String,Any}(
            "exchange_type"=>boundary.exchange_type,"external_medium"=>boundary.external_medium,
            "temperature_K"=>(boundary.temperature_K===nothing ? "not_declared" : boundary.temperature_K),
            "side"=>boundary.category,
            "sign"=>boundary.sign,
            "port"=>(boundary.temperature_K===nothing ? "no_temperature_port" : "semantic_ambient_$(id).value"))
    end

    for id in sort!(collect(keys(model.processes)))
        process=model.processes[id]
        sid = _sem_safe_id(id)
        closure = chosen[id]
        effective_from_coefficient = process.source_coefficient
        from_temp = "semantic_temperature_$(_sem_safe_id(process.from_store))"
        if process.kind == "internal_exchange"
            to_temp = "semantic_temperature_$(_sem_safe_id(process.to_store))"
            push!(terms_by_store[process.from_store],(id,process.source_coefficient,"from"))
            push!(terms_by_store[process.to_store],(id,process.target_coefficient,"to"))
        else
            to_temp = "semantic_ambient_$(_sem_safe_id(process.boundary_id))"
            # The process coefficient sets the local edge convention; the
            # boundary sign maps that convention to system energy direction.
            effective_from_coefficient *= model.boundaries[process.boundary_id].sign
            push!(terms_by_store[process.from_store],(id,effective_from_coefficient,"from"))
        end
        flow_id = "semantic_flow_$sid"
        if process.kind == "boundary_exchange" &&
                "temperature_to" in closure.input_order
            boundary = model.boundaries[process.boundary_id]
            boundary.temperature_K === nothing &&
                throw(SemanticAssemblyError("missing_boundary_state",id,
                    "semantic process $id requires a thermal boundary temperature",
                    Dict{String,Any}("process_id"=>id,"boundary_id"=>boundary.id)))
            operators[to_temp] = _sem_input_operator(to_temp,"G2","value",
                TypeSpec("K",:scalar),Float64(boundary.temperature_K),
                Dict{String,Any}("semantic_id"=>boundary.id,"semantic_kind"=>"external_boundary_state"))
        end
        flow_inputs = Dict{String,TypeSpec}(name=>closure.input_types[name]
            for name in closure.input_order)
        flow_ast = Dict{String,ASTNode}()
        if closure.formula == "linear_conductance"
            flow_ast["temperature_difference"] = ASTNode(:subtract,
                ["\$temperature_from","\$temperature_to"],"K",:scalar,1.0,1)
            flow_ast["power"] = ASTNode(:multiply,
                ["temperature_difference","\$conductance"],process.ports["power"].unit,:scalar,1.0,1)
        else
            args = ["\$" * name for name in closure.input_order]
            flow_ast["power"] = ASTNode(:semantic_process_rate,args,
                process.ports["power"].unit,:scalar,1.0,1)
        end
        guard = _sem_guard(process,closure,model)
        links = if process.kind == "internal_exchange"
            Dict{String,Any}("internal_exchange"=>[Dict{String,Any}(
                "path"=>"$(flow_id).power","output_port"=>"power",
                "pair_equations"=>Any[],"semantic_process_id"=>id)])
        else
            boundary = model.boundaries[process.boundary_id]
            Dict{String,Any}("system_boundary_exchange"=>[Dict{String,Any}(
                "path"=>"$(flow_id).power","side"=>boundary.category,
                "sign"=>boundary.sign,"semantic_process_id"=>id)])
        end
        flow_meta = Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>process.kind,
            "semantic_closure_id"=>closure.id,"semantic_closure_category"=>closure.category,
            "semantic_formula"=>closure.formula,
            "semantic_model_error"=>deepcopy(closure.model_error),
            "semantic_formula_input_order"=>closure.input_order,
            "semantic_formula_parameters"=>closure.parameters,
            "semantic_runtime_guards"=>[guard],
            "semantic_source_from_store"=>process.from_store,
            "semantic_source_to_store"=>(process.kind=="internal_exchange" ? process.to_store : ""),
            "port_contribution_links"=>Dict("power"=>links))
        if get(closure.model_error,"status","")=="bounded" && haskey(closure.model_error,"sample")
            # Preserve the historical power trace as the perturbed output.
            flow_ast["model_base_power"]=pop!(flow_ast,"power")
            flow_ast,root=_sem_apply_process_error(flow_ast,"model_base_power",process.ports["power"],flow_inputs,closure.model_error,flow_meta,id)
            flow_ast["power"]=pop!(flow_ast,root)
        end
        operators[flow_id] = _sem_ast_operator(flow_id,"G1",:ast,flow_inputs,
            "power",process.ports["power"],flow_ast,"power",flow_meta)
        for input_name in closure.input_order
            source_operator = ""
            source_port = "value"
            if haskey(process.input_sources,input_name)
                source_ref = process.input_sources[input_name]
                bound_store_id = source_ref[length("store:")+1:end]
                source_operator = "semantic_state_$(_sem_safe_id(bound_store_id))"
            elseif input_name == "temperature_from"
                source_operator = from_temp
            elseif input_name == "temperature_to"
                if process.kind == "internal_exchange"
                    source_operator = to_temp
                else
                    source_operator = to_temp
                end
            elseif input_name == "energy"
                source_operator = "semantic_state_$(_sem_safe_id(process.from_store))"
            else
                parameter_id = "semantic_parameter_$(sid)_$(_sem_safe_id(input_name))"
                haskey(closure.parameters,input_name) ||
                    throw(SemanticAssemblyError("missing_closure_input",id,
                        "semantic closure $(closure.id) has no declared value for typed input $input_name",
                        Dict{String,Any}("process_id"=>id,"closure_id"=>closure.id,
                            "input_port"=>input_name)))
                operators[parameter_id] = _sem_input_operator(parameter_id,"G1","value",
                    closure.input_types[input_name],closure.parameters[input_name],
                    Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"typed_closure_input",
                        "closure_id"=>closure.id,"input_port"=>input_name))
                source_operator = parameter_id
            end
            push!(connections,Connection(PortRef(source_operator,source_port),
                                         PortRef(flow_id,input_name)))
        end
        flow_by_process[id] = flow_id
        process_source = Dict{String,Any}(
            "kind"=>process.kind,"quantity"=>process.quantity,
            "from_store"=>process.from_store,"to_store"=>process.to_store,
            "boundary_id"=>process.boundary_id,"required_closure_category"=>process.required_closure_category,
            "selected_closure_id"=>closure.id,"closure_formula"=>closure.formula,
            "closure_fidelity"=>closure.fidelity,"closure_uncertainty"=>closure.uncertainty,
            "closure_model_error"=>deepcopy(closure.model_error),
            "closure_source"=>closure.source,"closure_assumptions"=>closure.assumptions,
            "closure_applicability"=>closure.applicability,"closure_condition_K"=>[closure.temperature_min_K,closure.temperature_max_K],
            "temperature_max_inclusive"=>closure.temperature_max_inclusive,
            "actual_binding_temperatures_K"=>_sem_temperature_inputs(model,process),
            "formula_input_order"=>closure.input_order,
            "formula_input_types"=>Dict(k=>v.unit for (k,v) in closure.input_types),
            "formula_parameters"=>closure.parameters,
            "input_sources"=>process.input_sources,
            "flow_operator"=>flow_id,"flow_trace"=>"$(flow_id).power",
            "direction_coefficients"=>Dict("from_store"=>process.source_coefficient,
                 "to_store"=>process.target_coefficient),
             "effective_store_coefficients"=>Dict("from_store"=>effective_from_coefficient,
                 "to_store"=>process.target_coefficient),
             "boundary_sign"=>(process.kind=="boundary_exchange" ?
                 model.boundaries[process.boundary_id].sign : 1.0))
        if closure.formula == "linear_conductance"
            process_source["conductance"] = closure.conductance
            process_source["conductance_unit"] = closure.input_types["conductance"].unit
        end
        source_map["processes"][id] = process_source
    end

    for id in sort!(collect(keys(model.stores)))
        store=model.stores[id]
        sid = _sem_safe_id(id)
        eq_id = "semantic_balance_$sid"
        equation_inputs = Dict{String,TypeSpec}("rate"=>TypeSpec("W",:scalar))
        ast = Dict{String,ASTNode}("rate_term"=>ASTNode(:scale,["\$rate"],"W",:scalar,1.0,1))
        terms = String["rate_term"]
        for (process_id,coefficient,_) in terms_by_store[id]
            port = "flow_$(_sem_safe_id(process_id))"
            equation_inputs[port] = TypeSpec("W",:scalar)
            term_id = "term_$(_sem_safe_id(process_id))"
            # Residual is dE/dt minus the process's signed store contribution.
            ast[term_id] = ASTNode(:scale,["\$$(port)"],"W",:scalar,-coefficient,1)
            push!(terms,term_id)
        end
        current = first(terms)
        for n in 2:length(terms)
            next_id = "sum_$n"
            ast[next_id] = ASTNode(:add,[current,terms[n]],"W",:scalar,1.0,1)
            current = next_id
        end
        ast["residual"] = ast[current]
        current == "residual" || delete!(ast,"residual")
        # Keep an explicit root node even for a single-port balance row.
        if current == "rate_term"
            ast["residual"] = ASTNode(:scale,["\$rate"],"W",:scalar,1.0,1)
        else
            ast["residual"] = ASTNode(:scale,[current],"W",:scalar,1.0,1)
        end
        equation_inputs["rate"] = TypeSpec("W",:scalar)
        operators[eq_id] = _sem_ast_operator(eq_id,"G1",:equation,equation_inputs,
            "residual",TypeSpec("W",:scalar),ast,"residual",
            Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"storage_balance",
                             "semantic_store_id"=>id))
        state_id = "semantic_state_$sid"
        push!(connections,Connection(PortRef(state_id,"rate"),PortRef(eq_id,"rate")))
        for (process_id,_,_) in terms_by_store[id]
            flow_id = flow_by_process[process_id]
            port = "flow_$(_sem_safe_id(process_id))"
            push!(connections,Connection(PortRef(flow_id,"power"),PortRef(eq_id,port)))
        end
        equations_by_store[id] = eq_id
    end

    # Add concrete equation-side mappings to internal exchange links only after
    # all storage equations have stable generated ids.
    for id in sort!(collect(keys(model.processes)))
        process=model.processes[id]
        process.kind == "internal_exchange" || continue
        flow_id = flow_by_process[id]
        flow = operators[flow_id]
        by_port = flow.metadata["port_contribution_links"]
        links = by_port["power"]["internal_exchange"]
        links[1]["pair_equations"] = Any[
            Dict{String,Any}("equation"=>equations_by_store[process.from_store],
                "input_port"=>"flow_$(_sem_safe_id(id))",
                "expected_coefficient"=>-process.source_coefficient,
                "store_operator"=>"semantic_state_$(_sem_safe_id(process.from_store))"),
            Dict{String,Any}("equation"=>equations_by_store[process.to_store],
                "input_port"=>"flow_$(_sem_safe_id(id))",
                "expected_coefficient"=>-process.target_coefficient,
                "store_operator"=>"semantic_state_$(_sem_safe_id(process.to_store))")]
    end

    _sem_validate_active_error_factors(operators,model.physical_task)
    candidate = Candidate(model.candidate_id,model.candidate_name,model.format_version,
                          operators,connections)
    validate_candidate!(candidate)
    plan = build_execution_plan(candidate)
    plan.state_index.unknown_count == length(plan.equation_ids) ||
        throw(DimensionMismatch("semantic lowering produced $(plan.state_index.unknown_count) unknowns and $(length(plan.equation_ids)) equation blocks"))
    row_by_equation = Dict(id=>row for (row,id) in enumerate(plan.equation_ids))
    for (id,eq) in equations_by_store
        source_map["stores"][id]["residual_equation"] = eq
        source_map["stores"][id]["residual_row"] = row_by_equation[eq]
    end
    for id in sort!(collect(keys(model.processes)))
        process=model.processes[id]
        entry = source_map["processes"][id]
        rows = Dict{String,Any}(process.from_store=>row_by_equation[equations_by_store[process.from_store]])
        process.kind == "internal_exchange" && (rows[process.to_store]=row_by_equation[equations_by_store[process.to_store]])
        entry["residual_rows"] = rows
        entry["residual_equations"] = Dict{String,Any}(store=>equations_by_store[store] for store in keys(rows))
    end
    contract_report = [Dict{String,Any}("id"=>c.id,"category"=>c.category,
        "formula"=>c.formula,"input_types"=>Dict(k=>v.unit for (k,v) in c.input_types),
        "typed_input_ports"=>Dict(k=>Dict("unit"=>v.unit,"shape"=>String(v.shape)) for (k,v) in c.input_types),
        "input_order"=>c.input_order,"parameters"=>c.parameters,
        "output_type"=>c.output_type.unit,"typed_output_port"=>Dict("unit"=>c.output_type.unit,"shape"=>String(c.output_type.shape)),"temperature_min_K"=>c.temperature_min_K,
        "temperature_max_K"=>c.temperature_max_K,
        "temperature_max_inclusive"=>c.temperature_max_inclusive,"priority"=>c.priority,
        "fidelity"=>c.fidelity,"uncertainty"=>c.uncertainty,"model_error"=>deepcopy(c.model_error),"source"=>c.source,
        "assumptions"=>c.assumptions,"applicability"=>c.applicability)
        for c in model.closures]
    g3_report=Dict{String,Any}(key=>[Dict{String,Any}("id"=>obj.id,
        "ports"=>Dict(name=>Dict("unit"=>port.unit,"shape"=>String(port.shape))
                       for (name,port) in obj.ports),
        "dependencies"=>obj.dependencies) for obj in values]
        for (key,values) in model.declared_g3)
    report = Dict{String,Any}("status"=>"lowered_to_shared_candidate",
        "semantic_model_id"=>model.model_id,"candidate_id"=>candidate.id,
        "candidate_name_is_metadata_only"=>true,"typed_ir"=>"existing HyperOperator/Connection/TypeSpec",
        "shared_state_index_unknowns"=>plan.state_index.unknown_count,
        "shared_equation_rows"=>length(plan.equation_ids),
        "regions"=>source_map["regions"],"stores"=>source_map["stores"],
        "processes"=>source_map["processes"],"boundaries"=>source_map["boundaries"],
        "closure_contracts"=>contract_report,
        "g3_declarations"=>g3_report,
        "g2_scope"=>"lumped region metadata only; no geometry field or mesh in this Phase 02 case",
        "g3_scope"=>"empty in solved cases; nonempty declarations are rejected rather than ignored",
        "reaction_scope"=>"no reaction process in selected examples; stoichiometry and release-channel lowering deferred",
        "principal_repeatable_cycle_net_electric_export_J"=>"unknown",
        "terminal_inventory_credit"=>false)
    SemanticCompilation(model,candidate,source_map,report)
end
