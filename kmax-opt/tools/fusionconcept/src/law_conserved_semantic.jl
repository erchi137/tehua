function _sem_bind_declared(model::SemanticModel,bindings::Dict{String,String},store_map,computed_values)
    bound=Dict{String,TypedPhysicalValue}(); sources=Dict{String,PortRef}()
    for (port,ref) in bindings
        if startswith(ref,"store:")
            sid=ref[length("store:")+1:end]; store=model.stores[sid]
            bound[port]=TypedPhysicalValue(store.initial_value,store.type.physical)
            sources[port]=PortRef(String(store_map[sid]["state_operator"]),"value")
        elseif startswith(ref,"rate:")
            sid=ref[length("rate:")+1:end]; store=model.stores[sid]
            store.state_role=="differential" || throw(ArgumentError("$ref requires a differential state"))
            store.initial_rate_guess===nothing && throw(SemanticAssemblyError("initial_rate_unknown",sid,
                "an explicit initial rate guess is required for model selection on $ref",Dict{String,Any}("state_id"=>sid)))
            unit="$(store.type.unit)/s"
            rate_type=TypedPhysicalType(parse_si_unit(unit),store.type.physical.shape)
            bound[port]=TypedPhysicalValue(store.initial_rate_guess,rate_type)
            sources[port]=PortRef(String(store_map[sid]["state_operator"]),"rate")
        elseif startswith(ref,"temperature:")
            sid=ref[length("temperature:")+1:end]; store=model.stores[sid]
            store.thermal || throw(ArgumentError("$ref requires a thermal store"))
            bound[port]=TypedPhysicalValue(_sem_store_temperature(store,store.initial_value),TypeSpec("K",:scalar).physical)
            sources[port]=PortRef(String(store_map[sid]["temperature_operator"]),"value")
        elseif startswith(ref,"parameter:")
            pid=ref[length("parameter:")+1:end]; parameter=model.parameters[pid]
            bound[port]=TypedPhysicalValue(parameter.value,parameter.type.physical)
            sources[port]=PortRef("semantic_parameter_$(_sem_safe_id(pid))","value")
        elseif startswith(ref,"process:")
            pid=ref[length("process:")+1:end]
            haskey(computed_values,pid) || throw(ArgumentError("computed process $pid has not been assembled"))
            bound[port]=computed_values[pid].value
            sources[port]=computed_values[pid].source
        elseif ref=="time"
            bound[port]=TypedPhysicalValue(Float64(model.physical_task["initial_time_s"]),TypeSpec("s",:scalar).physical)
            sources[port]=PortRef("semantic_time","value")
        else
            throw(ArgumentError("unsupported semantic source $ref"))
        end
    end
    bound,sources
end

function _sem_continuity_construction_metadata(bound,sources,ops)
    required=("coordinates","connectivity","boundary_vertices","boundary_kinds","periodic_pair_vertices",
        "region_ids","gauge_cell","current_scale","potential_scale","current","potential")
    all(k->haskey(bound,k),required) || throw(ArgumentError("continuity model needs explicit geometry, boundary, gauge and scale ports"))
    for key in required
        key in ("current","potential") && continue
        ops[sources[key].operator].kind==:input_data || throw(ArgumentError(
            "finite-volume continuity construction currently requires fixed explicit $key"))
    end
    value(k)=bound[k].value
    vertices=value("boundary_vertices");kinds=value("boundary_kinds");pair=value("periodic_pair_vertices");regions=value("region_ids")
    all(isinteger,vertices) && all(isinteger,kinds) && all(isinteger,pair) && all(isinteger,regions) ||
        throw(ArgumentError("continuity boundary and region identifiers must be integral"))
    names=Dict(1=>"wall",2=>"open",3=>"periodic")
    all(k->haskey(names,Int(k)),kinds) || throw(ArgumentError("continuity boundary kind is unsupported"))
    iseven(size(pair,2)) || throw(ArgumentError("continuity periodic face columns must form explicit pairs"))
    gauge=value("gauge_cell");isinteger(gauge) || throw(ArgumentError("continuity gauge cell must be integral"))
    si(key,unit)=Float64(value(key))*unit_conversion_factor(bound[key].type.unit,parse_si_unit(unit))
    current_scale=si("current_scale","A");potential_scale=si("potential_scale","V")
    current_scale>0 && potential_scale>0 || throw(ArgumentError("continuity physical scales must be positive"))
    Dict{String,Any}("semantic_construction_role"=>"finite_volume_current_continuity",
        "boundary_faces"=>[collect(Int.(vertices[:,i])) for i in axes(vertices,2)],
        "boundary_kinds"=>[names[Int(k)] for k in kinds],"region_ids"=>Int.(regions),
        "periodic_pairs"=>[Dict("face_a"=>collect(Int.(pair[:,i])),"face_b"=>collect(Int.(pair[:,i+1]))) for i in 1:2:size(pair,2)],
        "gauge_cell"=>Int(gauge),"current_scale_A"=>current_scale,"voltage_scale_V"=>potential_scale)
end

"""Lower declared stores and multi-store process contributions to the shared graph.

This first migration slice requires explicit registered models and independent
initial states. Legacy boundary/exchange declarations cannot be mixed until
their contributions have been migrated; rejecting them prevents omission.
"""
function _sem_selected_model_error(contract::ClosureContract, process_error::AbstractDict, id)
    a=get(contract.model_error,"status","unknown")=="bounded"
    b=get(process_error,"status","unknown")=="bounded"
    fallback=get(process_error,"fallback_for_registered_card",false)===true &&
        !isempty(semantic_model_registry()[contract.formula].card_digest)
    a && b && !fallback &&
        throw(ArgumentError("process $id declares model error both on the selected closure and on its output"))
    a ? contract.model_error : process_error
end

# Arithmetic, coordinate projections and discrete conservation operators
# are exact in the declared model. Constitutive primitives need evidence.
const _SEM_EXACT_AST_OPS = (:constant,:add,:subtract,:minimum,:maximum,:multiply,:divide,
    :scale,:negate,:absolute,:power,:dimensionless_power,:exp,:log,:matvec,:component,
    :sum_components,:dot,:inner,:outer,:cell_integral,:gradient_1d,:uniform_face_average_1d,
    :face_difference,:boundary_cell,:shell_conductive_flux,:shell_divergence)

# Exact analytic applicability-domain predicates evaluated directly on solved states.
# Constitutive transport, radiation, and equilibrium closures remain excluded.
const _SEM_EXACT_DOMAIN_PREDICATE_OPS = (:plasma_minimum_coulomb_log,
    :shell_gas_dynamic_collisionality, :shell_pitch_scattering_collisionality)

function _inline_semantic_model_error(ast,error)
    if isempty(error)
        all(node->node.op in _SEM_EXACT_AST_OPS,values(ast)) &&
            return Dict{String,Any}("status"=>"exact")
        all(node->node.op in _SEM_EXACT_AST_OPS || node.op in _SEM_EXACT_DOMAIN_PREDICATE_OPS,values(ast)) &&
            return Dict{String,Any}("status"=>"analytic_identity")
        return Dict{String,Any}("status"=>"unknown")
    end
    error
end

# Apply at one process output, upstream of all consumers, including face
# divergence and boundary accounting. Domain conditions use bound input ports.
function _sem_apply_process_error(ast,root,output_type,inputs,error,metadata,id)
    ast=deepcopy(ast)
    if get(error,"status","")=="bounded"
        domain=get(error,"domain",Any[])
        isempty(domain) && get(error,"validity","")!="closure_applicability" &&
            throw(ArgumentError("process $id bounded model error lacks executable domain"))
        for condition in domain
            name=String(condition["input"])
            unit_compatible(inputs[name].physical.unit,parse_si_unit(String(condition["unit"]))) ||
                throw(DimensionMismatch("process $id model error domain unit incompatible for $name"))
        end
        effect=String(get(error,"effect","relative_output"))
        if effect=="additive_output"
            unit_compatible(parse_si_unit(String(error["unit"])),output_type.physical.unit) || throw(DimensionMismatch("process $id additive model error output unit mismatch"))
            String(error["shape"])=="scalar" && !is_global_scalar(output_type.physical.shape) && throw(DimensionMismatch("process $id scalar additive model error cannot target a field"))
        end
        dependence=String(get(error,"input_dependence","constant"))
        if dependence=="proportional_to_input"
            name=String(error["dependence_input"]);haskey(inputs,name) || throw(ArgumentError("process $id model error dependence input missing"))
            is_global_scalar(inputs[name].physical.shape) || throw(DimensionMismatch("process $id model error dependence requires a scalar input"))
            unit_compatible(inputs[name].physical.unit,parse_si_unit(String(error["reference_unit"]))) || throw(DimensionMismatch("process $id model error reference unit mismatch"))
        end
        if haskey(error,"sample")
            newroot="model_error_output"
            while haskey(ast,newroot); newroot *= "_"; end
            if effect=="relative_output" && dependence=="constant"
                ast[newroot]=ASTNode(:scale,[root],output_type.unit,output_type.shape,1.0+Float64(error["sample"]),1)
            else
                args=dependence=="proportional_to_input" ? [root,"\$"*String(error["dependence_input"])] : [root]
                ast[newroot]=ASTNode(:model_error_apply,args,output_type.unit,output_type.shape,Float64(error["sample"]),1)
            end
            root=newroot
            isempty(domain) || (metadata["semantic_model_error_domain"]=deepcopy(domain))
        end
    end
    metadata["semantic_model_error"]=deepcopy(error)
    ast,root
end

function _sem_conserved_inventory(store::SemanticStore)
    store.quantity in ("energy","energy_density","species","species_density","particle_inventory",
        "mass","momentum","momentum_density","charge_density") && return true
    store.layer=="G3" && store.account_class in ("sensor_state","actuator_state") &&
        store.energy_role=="unknown" && return false
    _law_dimensional_inventory(store.type)
end

function _sem_validate_conserved_source_bindings(model::SemanticModel)
    for process in values(model.conserved_processes)
        process.balance_kind in ("source","unspecified") || continue
        isempty(process.boundary_id) || throw(ArgumentError(
            "process $(process.id) must declare external_boundary to use a boundary"))
        any(c->_sem_conserved_inventory(model.stores[c.store_id]),process.contributions) &&
            throw(SemanticAssemblyError("unphysical_open_reservoir",process.id,
                "conserved inventories require paired terms, a typed boundary, a closed flux or a reaction",
                Dict{String,Any}("balance_kind"=>process.balance_kind)))
    end
    for relations in (model.algebraic_relations, model.residual_relations, model.derived_relations), relation in values(relations)
        store=model.stores[relation.state_id]
        store.state_role=="differential" && _sem_conserved_inventory(store) &&
            throw(SemanticAssemblyError("unphysical_open_reservoir",relation.id,
                "differential conserved inventories must evolve through declared process contributions",
                Dict{String,Any}("store_id"=>store.id)))
    end
    nothing
end

function _sem_lower_conserved(model::SemanticModel)::SemanticCompilation
    isempty(model.processes) || throw(ArgumentError("legacy and conserved processes cannot yet be mixed in one assembly"))
    _sem_validate_conserved_source_bindings(model)
    referenced_boundaries=Set(p.boundary_id for p in values(model.conserved_processes) if !isempty(p.boundary_id))
    Set(keys(model.boundaries))==referenced_boundaries || throw(ArgumentError(
        "every declared boundary must be connected to a conserved process; unused or missing boundaries are rejected"))
    ops=Dict{String,HyperOperator}(); edges=Connection[]
    store_map=Dict{String,Any}(); process_map=Dict{String,Any}(); relation_map=Dict{String,Any}(); computed_map=Dict{String,Any}()
    contribution_map=Dict{String,Any}()
    by_store=Dict(id=>Tuple{String,String}[] for id in keys(model.stores))
    rate_types=Dict{String,TypeSpec}()
    for id in sort!(collect(keys(model.stores)))
        store=model.stores[id]
        ((store.state_role=="differential" && store.initial_role in ("independent","derived","projected","constructed")) ||
         (store.state_role=="algebraic" && store.initial_role=="guess")) ||
            throw(ArgumentError("store $id requires explicit independent initial state or algebraic guess"))
        if store.energy_role in ("derived_field","derived_inventory")
            store.quantity in ("energy","energy_density") && store.state_role=="algebraic" &&
                count(r->r.state_id==id,values(model.derived_relations))==1 || throw(ArgumentError(
                    "derived energy $id requires one explicit algebraic derived relation and explicit ownership"))
        end
        store.energy_role=="interaction" && !(store.quantity in ("energy","energy_density") && store.account_class=="magnetic_inventory") &&
            throw(ArgumentError("interaction store $id requires an explicitly magnetic energy component"))
        if store.account_class in ("electrical_resource_inventory","thermal_inventory","magnetic_inventory","mechanical_inventory")
            store.quantity in ("energy","energy_density") &&
                (store.energy_role in ("inventory","derived_inventory") || (store.account_class=="magnetic_inventory" && store.energy_role in ("interaction","derived_field"))) || throw(ArgumentError(
                "store $id account class $(store.account_class) requires an energy inventory or declared magnetic interaction"))
        elseif store.account_class in ("sensor_state","actuator_state")
            store.layer=="G3" || throw(ArgumentError("store $id control account class requires a G3 state"))
        elseif store.account_class=="current_state"
            unit_compatible(store.type.physical.unit,parse_si_unit("A")) || throw(ArgumentError("store $id current account class requires current units"))
        elseif store.account_class=="momentum_state"
            ((store.quantity=="momentum" && unit_compatible(store.type.physical.unit,parse_si_unit("kg m/s"))) ||
             (store.quantity=="momentum_density" && unit_compatible(store.type.physical.unit,parse_si_unit("kg/(m^2 s)")))) ||
                throw(ArgumentError("store $id momentum account class requires momentum units"))
        end
        rate_unit="$(store.type.unit)/s"
        rate_type=TypeSpec(rate_unit,store.type.shape,TypedPhysicalType(parse_si_unit(rate_unit),store.type.physical.shape))
        rate_types[id]=rate_type
        state_id="semantic_state_$(_sem_safe_id(id))"
        outputs=Dict("value"=>PortSpec(store.type,store.initial_value))
        store.state_role=="differential" && (outputs["rate"]=PortSpec(rate_type,store.initial_rate_guess))
        state_metadata=Dict{String,Any}("state_role"=>store.state_role,
            "reference_scale"=>store.reference_scale,"physical_domain"=>store.physical_domain,
            "semantic_id"=>id,"semantic_kind"=>"storage","quantity"=>store.quantity,
            "region_id"=>store.region_id,"ownership"=>store.ownership,"initial_role"=>store.initial_role,
            "energy_role"=>store.energy_role,"conserved_properties"=>store.conserved_properties,"account_class"=>store.account_class)
        store.initial_role=="derived" && (state_metadata["construction_value_role"]="derived")
        store.initial_role=="constructed" && (state_metadata["initial_construction"]=store.initial_construction)
        store.lower_bound===nothing || (state_metadata["lower_bound"]=store.lower_bound)
        store.upper_bound===nothing || (state_metadata["upper_bound"]=store.upper_bound)
        ops[state_id]=HyperOperator(state_id,store.layer,:state,Dict{String,TypeSpec}(),outputs,
            Dict{String,ASTNode}(),"",state_metadata)
        store_map[id]=Dict{String,Any}("state_operator"=>state_id,"quantity"=>store.quantity,
            "unit"=>store.type.unit,"shape"=>String(store.type.shape),"region_id"=>store.region_id,
            "ownership"=>store.ownership,"initial_role"=>store.initial_role,"state_role"=>store.state_role,
            "energy_role"=>store.energy_role,"conserved_properties"=>store.conserved_properties,"layer"=>store.layer,
            "account_class"=>store.account_class,"initial_construction"=>store.initial_construction)
        if store.thermal
            capacity_id="semantic_capacity_$(_sem_safe_id(id))"
            temp_id="semantic_temperature_$(_sem_safe_id(id))"
            capacity_type=something(store.heat_capacity_type)
            ops[capacity_id]=_sem_input_operator(capacity_id,"G1","value",capacity_type,
                something(store.heat_capacity),Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"storage_parameter"))
            temp_ast=Dict("temperature"=>ASTNode(:divide,["\$energy","\$capacity"],"K",:scalar,1.0))
            ops[temp_id]=_sem_ast_operator(temp_id,"G1",:ast,Dict("energy"=>store.type,"capacity"=>capacity_type),
                "value",TypeSpec("K",:scalar),temp_ast,"temperature",
                Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"derived_temperature","not_an_independent_state"=>true))
            push!(edges,Connection(PortRef(state_id,"value"),PortRef(temp_id,"energy")))
            push!(edges,Connection(PortRef(capacity_id,"value"),PortRef(temp_id,"capacity")))
            store_map[id]["temperature_operator"]=temp_id
        end
    end
    for id in sort!(collect(keys(model.parameters)))
        parameter=model.parameters[id]
        pid="semantic_parameter_$(_sem_safe_id(id))"
        ops[pid]=_sem_input_operator(pid,"G1","value",parameter.type,parameter.value,
            Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"independent_parameter","domain"=>parameter.domain))
    end
    time_required=any(ref=="time" for process in values(model.computed_processes) for ref in values(process.inputs)) ||
        any(ref=="time" for process in values(model.conserved_processes) for ref in values(process.inputs)) ||
        any(ref=="time" for relation in values(model.algebraic_relations) for ref in values(relation.inputs)) ||
        any(ref=="time" for relation in values(model.residual_relations) for ref in values(relation.inputs))
    if time_required
        start=get(model.physical_task,"initial_time_s",nothing)
        start isa Real && !(start isa Bool) && isfinite(start) || throw(ArgumentError("time-dependent semantic models require physical_task.initial_time_s"))
        iszero(start) || throw(ArgumentError("the current production construction starts at t=0; nonzero initial_time_s is not yet supported"))
        ops["semantic_time"]=HyperOperator("semantic_time","G3",:time,Dict{String,TypeSpec}(),
            Dict("value"=>PortSpec(TypeSpec("s",:scalar),nothing)),Dict{String,ASTNode}(),"",
            Dict{String,Any}("semantic_kind"=>"declared_independent_time"))
    end
    computed_values=Dict{String,Any}()
    pending=Set(keys(model.computed_processes))
    while !isempty(pending)
        ready=sort!([id for id in pending if all(!startswith(ref,"process:") ||
            haskey(computed_values,ref[length("process:")+1:end])
            for bindings in (model.computed_processes[id].inputs,model.computed_processes[id].available_context_ports)
            for ref in values(bindings))])
        isempty(ready) && throw(SemanticAssemblyError("cyclic_process_dependency","computed_processes",
            "computed processes contain a cycle or unresolved source",Dict{String,Any}("processes"=>sort!(collect(pending)))))
        for id in ready
            process=model.computed_processes[id]
            bound,sources=_sem_bind_declared(model,process.inputs,store_map,computed_values)
            context,context_sources=_sem_bind_declared(model,process.available_context_ports,store_map,computed_values)
            context_types=Dict(k=>_type_dict(ops[s.operator].outputs[s.port].type) for (k,s) in context_sources)
            core_types=Dict(k=>ops[s.operator].outputs[s.port].type for (k,s) in sources)
            exclusions=Dict{String,Any}[]
            function record_slot!(row)
                isempty(context_types) || (row["available_context_types"]=context_types;
                    row["baseline_input_types"]=Dict(k=>_type_dict(t) for (k,t) in core_types))
                isempty(exclusions) || (row["oracle_static_exclusions"]=sort!(exclusions;by=e->e["card"]))
                row
            end
            op_id="semantic_computed_$(_sem_safe_id(id))"
            contract=nothing
            if !isempty(process.expression)
                input_types=core_types
                # Infer from the same AST and physical types used by the common
                # graph validator and runtime, including field location/extents.
                probe=HyperOperator(op_id,process.layer,:ast,input_types,Dict{String,PortSpec}(),
                    process.expression,process.root,Dict{String,Any}())
                inferred=Dict{String,TypeSpec}()
                for node in keys(process.expression)
                    _infer_ast_type(probe,node,Set{String}(),inferred)
                end
                haskey(inferred,process.root) || throw(ArgumentError("computed process $id expression root is missing"))
                output_type=inferred[process.root]
                contract=_inline_card_choice(process.required_closure_category,merge(bound,context),output_type,
                    isempty(process.required_closure_category) ? nothing :
                        _card_expression_identity(process.expression,process.root),
                    merge(process.inputs,process.available_context_ports),exclusions;core=keys(bound))
            end
            if !isempty(process.expression) && contract===nothing
                metadata=Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"computed_expression")
                error=_inline_semantic_model_error(process.expression,process.model_error)
                ast,root=_sem_apply_process_error(process.expression,process.root,output_type,input_types,error,metadata,id)
                op=_sem_ast_operator(op_id,process.layer,:ast,input_types,"value",output_type,ast,root,metadata)
                values=Dict{String,Any}(name=>bound[name].value for name in keys(bound))
                output=_value_ast(op,root,values)
                value=TypedPhysicalValue(output,output_type.physical;context="computed expression $id")
                ops[op_id]=op
                for name in keys(input_types)
                    push!(edges,Connection(sources[name],PortRef(op_id,name)))
                end
                computed_values[id]=(value=value,source=PortRef(op_id,"value"))
                computed_map[id]=record_slot!(Dict{String,Any}("operator"=>op_id,"category"=>"typed_expression",
                    "layer"=>process.layer,"inputs"=>process.inputs,"root"=>process.root,
                    "nodes"=>sort!(collect(keys(process.expression))),"uncertainty"=>error["status"],
                    "model_error"=>deepcopy(error),"source"=>"candidate-declared expression"))
                delete!(pending,id)
                continue
            end
            if contract===nothing
                contract=select_semantic_model(process.required_closure_category,bound)
            else
                for name in intersect(keys(context),keys(contract.input_types))
                    bound[name]=context[name]
                    sources[name]=context_sources[name]
                end
            end
            r08_require_rigid_semantic_context(model,process,contract)
            Set(keys(bound))==Set(contract.input_order) || throw(ArgumentError("computed process $id bindings differ from selected model ports"))
            input_types=Dict(name=>begin
                t=contract.input_types[name]
                TypeSpec(t.unit,t.shape,_runtime_physical_type(t,bound[name].value))
            end for name in contract.input_order)
            output_type=_registered_output_type(contract,Base.values(input_types))
            ast=Dict("root"=>ASTNode(:semantic_process_rate,["\$"*name for name in contract.input_order],
                output_type.unit,output_type.shape,1.0))
            metadata=Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"computed_process",
                "semantic_formula"=>contract.formula,"semantic_closure_id"=>contract.id)
            isempty(process.expression) || merge!(metadata,Dict(
                "structural_expression"=>_ast_dict(process.expression),"structural_root"=>process.root))
            used_context=sort!(collect(intersect(keys(context),keys(input_types))))
            isempty(used_context) || (metadata["model_context_inputs"]=used_context)
            effective_error=_sem_selected_model_error(contract,process.model_error,id)
            ast,root=_sem_apply_process_error(ast,"root",output_type,input_types,effective_error,metadata,id)
            ops[op_id]=_sem_ast_operator(op_id,process.layer,:ast,input_types,"value",output_type,ast,root,metadata)
            output=_value_ast(ops[op_id],root,Dict{String,Any}(name=>bound[name].value for name in keys(bound)))
            value=TypedPhysicalValue(output,output_type.physical;context="computed process $id")
            for name in contract.input_order
                push!(edges,Connection(sources[name],PortRef(op_id,name)))
            end
            computed_values[id]=(value=value,source=PortRef(op_id,"value"))
            computed_map[id]=record_slot!(Dict{String,Any}("operator"=>op_id,"category"=>contract.category,
                "closure_id"=>contract.id,"formula"=>contract.formula,"layer"=>process.layer,"inputs"=>process.inputs,
                "source"=>contract.source,"fidelity"=>contract.fidelity,"uncertainty"=>contract.uncertainty,
                "model_error"=>deepcopy(effective_error),"assumptions"=>contract.assumptions,"applicability"=>contract.applicability,
                "additional_applicability"=>semantic_model_registry()[contract.formula].applicability_description))
            digest=semantic_model_registry()[contract.formula].card_digest
            isempty(digest) || (computed_map[id]["card_digest"]=digest)
            delete!(pending,id)
        end
    end
    for id in sort!(collect(keys(model.conserved_processes)))
        process=model.conserved_processes[id]
        prompt_escape_J=nothing
        if process.account_role=="external_replenishment"
            process.balance_kind=="external_boundary" && length(process.contributions)==1 &&
                only(process.contributions).coefficient>0 &&
                model.stores[only(process.contributions).store_id].quantity in ("energy","energy_density") ||
                throw(ArgumentError("external replenishment $id requires a positive declared energy boundary input"))
        elseif process.account_role in ("conversion_dissipation","resistive_dissipation","electrical_transfer","mechanical_work","mechanical_dissipation")
            process.balance_kind=="internal_exchange" &&
                all(c->model.stores[c.store_id].quantity in ("energy","energy_density"),process.contributions) &&
                any(c->c.coefficient<0,process.contributions) && any(c->c.coefficient>0,process.contributions) ||
                throw(ArgumentError("account role $(process.account_role) for $id requires paired energy transfer contributions"))
        elseif process.account_role=="mechanical_momentum_exchange"
            process.balance_kind=="internal_exchange" &&
                all(c->model.stores[c.store_id].quantity in ("momentum","momentum_density"),process.contributions) &&
                any(c->c.coefficient<0,process.contributions) && any(c->c.coefficient>0,process.contributions) ||
                throw(ArgumentError("mechanical momentum exchange $id requires paired momentum contributions"))
        end
        if process.balance_kind=="internal_exchange"
            isempty(process.boundary_id) || throw(ArgumentError("internal exchange $id cannot be an external boundary"))
            length(process.contributions)>=2 || throw(ArgumentError("internal exchange $id requires paired contributions"))
            base=model.stores[first(process.contributions).store_id]
            weights=Float64[]
            for c in process.contributions
                store=model.stores[c.store_id]
                store.quantity==base.quantity || throw(ArgumentError("internal exchange $id requires the same conserved quantity"))
                require_type_compatible(store.type.physical,base.type.physical;context="internal exchange $id store")
                cu=parse_si_unit(c.coefficient_unit)
                unit_compatible(cu,parse_si_unit("1")) || throw(DimensionMismatch("internal exchange $id coefficients must be dimensionless"))
                push!(weights,c.coefficient*unit_conversion_factor(cu,parse_si_unit("1")))
            end
            any(>(0),weights) && any(<(0),weights) && abs(sum(weights))<=1e-12*sum(abs,weights) ||
                throw(ArgumentError("internal exchange $id contributions must sum to zero"))
        elseif process.balance_kind=="integrated_exchange"
            isempty(process.boundary_id) && length(process.contributions)==2 ||
                throw(ArgumentError("integrated exchange $id requires exactly two internal contributions"))
            Set(keys(process.spatial_relation))==Set(["volume_input"]) ||
                throw(ArgumentError("integrated exchange $id requires exactly one volume_input"))
            port=process.spatial_relation["volume_input"]
            ref=get(process.inputs,port,"")
            startswith(ref,"parameter:") || throw(ArgumentError("integrated exchange $id requires an explicit fixed volume parameter"))
            fields=[c for c in process.contributions if model.stores[c.store_id].quantity=="energy_density"]
            scalars=[c for c in process.contributions if model.stores[c.store_id].quantity=="energy"]
            length(fields)==1 && length(scalars)==1 || throw(ArgumentError("integrated exchange $id requires one energy density and one scalar energy"))
            field=only(fields); scalar=only(scalars)
            shape=model.stores[field.store_id].type.physical.shape
            shape.location==:cells && isempty(shape.component_extents) && model.stores[scalar.store_id].type.shape==:scalar ||
                throw(ArgumentError("integrated exchange $id requires scalar cells and a scalar inventory"))
            measures=get(model.physical_task,"cell_volume_measures",nothing)
            measures isa AbstractDict && get(measures,field.store_id,nothing)==ref[length("parameter:")+1:end] ||
                throw(ArgumentError("integrated exchange $id volume must match the field accounting measure"))
            volume=model.parameters[ref[length("parameter:")+1:end]]
            volume.type.physical.shape==shape && unit_compatible(volume.type.physical.unit,parse_si_unit("m^3")) &&
                all(x->isfinite(x) && x>0,volume.value) || throw(ArgumentError("integrated exchange $id needs positive volumes on the same cell space"))
            all(c->unit_compatible(parse_si_unit(c.coefficient_unit),parse_si_unit("1")),process.contributions) ||
                throw(ArgumentError("integrated exchange $id coefficients must be dimensionless"))
            f=field.coefficient*unit_conversion_factor(parse_si_unit(field.coefficient_unit),parse_si_unit("1"))
            s=scalar.coefficient*unit_conversion_factor(parse_si_unit(scalar.coefficient_unit),parse_si_unit("1"))
            sign(f)*sign(s)==-1 && abs(f+s)<=1e-12*(abs(f)+abs(s)) ||
                throw(ArgumentError("integrated exchange $id coefficients must cancel"))
        elseif process.balance_kind=="external_boundary"
            !isempty(process.boundary_id) && !isempty(process.contributions) ||
                throw(ArgumentError("external boundary $id requires at least one store contribution and an explicit boundary"))
        elseif process.balance_kind=="closed_spatial_flux"
            isempty(process.boundary_id) && length(process.contributions)==1 ||
                throw(ArgumentError("closed spatial flux $id requires one field target and no external boundary"))
            c=only(process.contributions); store=model.stores[c.store_id]
            store.type.physical.shape.location==:cells && c.coefficient==1.0 &&
                unit_compatible(parse_si_unit(c.coefficient_unit),parse_si_unit("1")) ||
                throw(ArgumentError("closed spatial flux $id requires a cell field and unit positive coefficient"))
            metric = haskey(process.inputs,"volume") ? "volume" : "dx"
            Set(keys(process.inputs))==Set(["flux",metric]) || throw(ArgumentError("closed spatial flux $id requires a shared flux and cell measure"))
            if metric=="volume"
                measures=get(model.physical_task,"cell_volume_measures",Dict())
                measure=get(measures,c.store_id,nothing)
                measure isa AbstractString && process.inputs[metric]=="parameter:"*measure ||
                    throw(ArgumentError("closed shell flux $id must use its inventory's declared volume parameter"))
            end
            startswith(process.inputs["flux"],"process:") || throw(ArgumentError("closed spatial flux $id requires a declared face-flux process"))
            haskey(process.expression,process.root) || throw(ArgumentError("closed spatial flux $id needs a divergence expression"))
            r=process.expression[process.root]
            r.op==:negate && length(r.args)==1 && haskey(process.expression,r.args[1]) || throw(ArgumentError("closed spatial flux $id must negate a divergence"))
            division=process.expression[r.args[1]]
            division.op==:divide && length(division.args)==2 && division.args[2]=="\$"*metric && haskey(process.expression,division.args[1]) || throw(ArgumentError("closed spatial flux $id requires face difference divided by its cell measure"))
            difference=process.expression[division.args[1]]
            difference.op==:face_difference && difference.args==["\$flux"] || throw(ArgumentError("closed spatial flux $id requires a shared oriented face difference"))
        elseif process.balance_kind=="spatial_flux"
            isempty(process.boundary_id) && length(process.contributions)==1 || throw(ArgumentError("spatial flux $id needs one field contribution and explicit face relation"))
            c=only(process.contributions)
            c.coefficient==1.0 && unit_compatible(parse_si_unit(c.coefficient_unit),parse_si_unit("1")) ||
                throw(ArgumentError("spatial flux $id requires a unit coefficient"))
            relation=process.spatial_relation
            required=Set(["face_flux","divergence","coordinates","connectivity","region_ids",
                "boundary_vertices","boundary_kinds","periodic_pair_vertices"])
            Set(keys(relation))==required || throw(ArgumentError("spatial flux $id requires all explicit flux, geometry and boundary relations"))
            fid=relation["face_flux"]; did=relation["divergence"]
            haskey(model.computed_processes,fid) && haskey(model.computed_processes,did) || throw(ArgumentError("spatial flux $id references missing computed processes"))
            div=model.computed_processes[did]
            get(div.inputs,"flux","")=="process:"*fid || throw(ArgumentError("spatial flux $id divergence is not connected to its face flux"))
            get(process.inputs,"transport","")=="process:"*did && length(process.inputs)==1 ||
                throw(ArgumentError("spatial flux $id must consume its declared divergence"))
            length(process.expression)==1 && haskey(process.expression,process.root) || throw(ArgumentError("spatial flux $id must consume the divergence without undeclared terms"))
            node=process.expression[process.root]
            node.op==:scale && node.args==["\$transport"] && node.factor==1.0 || throw(ArgumentError("spatial flux $id must preserve its divergence"))
            # A face flux may itself be a typed AST composed from another
            # face process. Follow only AST-reachable inputs, preserving the
            # geometry and boundary identity through the actual graph.
            function reachable_flux_bindings(pid,name,seen=Set{String}())
                pid in seen && throw(ArgumentError("spatial flux $id has cyclic upstream processes"))
                push!(seen,pid); upstream=model.computed_processes[pid]
                ports=Set{String}()
                if isempty(upstream.expression)
                    union!(ports,keys(upstream.inputs))
                else
                    visited=Set{String}()
                    function visit(nodeid)
                        nodeid in visited && return
                        push!(visited,nodeid)
                        haskey(upstream.expression,nodeid) || throw(ArgumentError("spatial flux $id references a missing AST node"))
                        for arg in upstream.expression[nodeid].args
                            startswith(arg,"\$") ? push!(ports,arg[2:end]) : visit(arg)
                        end
                    end
                    visit(upstream.root)
                end
                refs=String[]
                for port in ports
                    haskey(upstream.inputs,port) || throw(ArgumentError("spatial flux $id has an unbound AST port $port"))
                    source=upstream.inputs[port]
                    port==name && push!(refs,source)
                    if startswith(source,"process:")
                        append!(refs,reachable_flux_bindings(source[length("process:")+1:end],name,copy(seen)))
                    end
                end
                refs
            end
            for name in ("coordinates","connectivity","region_ids","boundary_vertices","boundary_kinds","periodic_pair_vertices")
                ref=relation[name]
                startswith(ref,"parameter:") && haskey(model.parameters,ref[length("parameter:")+1:end]) ||
                    throw(ArgumentError("spatial flux $id requires declared geometry/boundary parameter $name"))
                refs=reachable_flux_bindings(fid,name)
                !isempty(refs) && all(==(ref),refs) || throw(ArgumentError("spatial flux $id face model geometry/boundary $name disagrees"))
                name in ("coordinates","connectivity","region_ids") && get(div.inputs,name,"")!=ref &&
                    throw(ArgumentError("spatial flux $id divergence geometry $name disagrees"))
            end
            computed_values[fid].value.type.shape.location==:faces || throw(DimensionMismatch("spatial flux $id must use a face field"))
            require_type_compatible(computed_values[did].value.type,rate_types[c.store_id].physical;context="spatial flux $id divergence")
        elseif process.balance_kind=="reaction"
            if !isempty(process.boundary_id)
                boundary=model.boundaries[process.boundary_id]
                boundary.exchange_type=="power" && boundary.sign==1.0 && haskey(process.spatial_relation,"volume_input") ||
                    throw(ArgumentError("prompt reaction escape $id needs an outward power boundary and an explicit cell measure"))
            end
            isempty(process.conservation_laws) && throw(ArgumentError("reaction $id requires declared stoichiometric conservation laws"))
            species=[c for c in process.contributions if model.stores[c.store_id].quantity=="species_density"]
            any(c->c.coefficient<0,species) && any(c->c.coefficient>0,species) ||
                throw(ArgumentError("reaction $id requires explicit reactant and product contributions"))
            energy=[c for c in process.contributions if model.stores[c.store_id].quantity in ("energy_density","energy")]
            isempty(energy) && throw(ArgumentError("reaction $id requires explicit release-energy destinations"))
            length(species)+length(energy)==length(process.contributions) ||
                throw(ArgumentError("reaction $id contributions must be verified species or release-energy channels"))
            deposited=0.0
            for c in energy
                u=parse_si_unit(c.coefficient_unit)
                unit_compatible(u,parse_si_unit("J")) || throw(DimensionMismatch("reaction $id energy coefficient must be energy per event"))
                c.coefficient>0 || throw(ArgumentError("reaction $id release destination must be positive"))
                deposited+=c.coefficient*unit_conversion_factor(u,parse_si_unit("J"))
            end
            if isempty(process.boundary_id)
                abs(deposited-process.release_energy_J)<=1e-10*process.release_energy_J ||
                    throw(ArgumentError("reaction $id release-energy destinations do not sum to declared release"))
            else
                prompt_escape_J=process.release_energy_J-deposited
                prompt_escape_J>0 || throw(ArgumentError("reaction $id has no positive release remaining for prompt escape"))
            end
            if !isempty(process.reaction_channels)
                names=Set{String}(); allocations=Dict{String,Float64}(); channel_total=0.0
                energy_value(raw,label)=begin
                    raw isa AbstractDict || throw(ArgumentError("reaction $id $label needs value and energy unit"))
                    v=get(raw,"value",nothing); u=parse_si_unit(String(get(raw,"unit","")))
                    v isa Real && !(v isa Bool) && isfinite(v) && v>0 || throw(ArgumentError("reaction $id $label must be positive and finite"))
                    unit_compatible(u,parse_si_unit("J")) || throw(DimensionMismatch("reaction $id $label must have energy units"))
                    Float64(v)*unit_conversion_factor(u,parse_si_unit("J"))
                end
                for channel in process.reaction_channels
                    name=String(get(channel,"name",""))
                    !isempty(name) && !(name in names) || throw(ArgumentError("reaction $id channel names must be unique and nonempty"))
                    push!(names,name)
                    q=energy_value(get(channel,"energy",nothing),"channel $name")
                    destinations=get(channel,"destinations",nothing)
                    destinations isa AbstractVector && !isempty(destinations) || throw(ArgumentError("reaction $id channel $name needs destinations"))
                    subtotal=0.0
                    for destination in destinations
                        destination isa AbstractDict || throw(ArgumentError("reaction $id channel $name destination must be a table"))
                        if haskey(destination,"boundary")
                            prompt_escape_J!==nothing && !haskey(destination,"store") && destination["boundary"]==process.boundary_id ||
                                throw(ArgumentError("reaction $id channel $name references an undeclared prompt boundary"))
                            sid="boundary:"*process.boundary_id
                        else
                            sid=String(get(destination,"store",""))
                            any(c->c.store_id==sid,energy) || throw(ArgumentError("reaction $id channel $name references an undeclared energy destination $sid"))
                        end
                        qdest=energy_value(destination,"channel $name destination $sid")
                        subtotal+=qdest; allocations[sid]=get(allocations,sid,0.0)+qdest
                    end
                    abs(subtotal-q)<=1e-10*q || throw(ArgumentError("reaction $id channel $name destinations do not sum to its energy"))
                    channel_total+=q
                end
                abs(channel_total-process.release_energy_J)<=1e-10*process.release_energy_J ||
                    throw(ArgumentError("reaction $id channel energies do not sum to release"))
                for c in energy
                    expected=c.coefficient*unit_conversion_factor(parse_si_unit(c.coefficient_unit),parse_si_unit("J"))
                    actual=get(allocations,c.store_id,0.0)
                    abs(actual-expected)<=1e-10*process.release_energy_J ||
                        throw(ArgumentError("reaction $id channel allocations disagree with store $(c.store_id)"))
                end
                if prompt_escape_J!==nothing
                    actual=get(allocations,"boundary:"*process.boundary_id,0.0)
                    abs(actual-prompt_escape_J)<=1e-10*process.release_energy_J ||
                        throw(ArgumentError("reaction $id channel allocations disagree with prompt escape"))
                end
            end
        end
        if !isempty(process.boundary_id) && prompt_escape_J===nothing
            boundary=model.boundaries[process.boundary_id]
            allowed=Dict("thermal"=>Set(["energy","energy_density"]),"power"=>Set(["energy","energy_density"]),
                "species"=>Set(["species_density"]),"charge"=>Set(["charge_density"]),
                "material"=>Set(["species_density","particle_inventory","species","mass","energy","energy_density",
                                 "momentum","momentum_density"]),
                "momentum"=>Set(["momentum","momentum_density"]))
            for contribution in process.contributions
                quantity=model.stores[contribution.store_id].quantity
                quantity in allowed[boundary.exchange_type] || throw(ArgumentError(
                    "boundary $(process.boundary_id) exchange type $(boundary.exchange_type) is incompatible with store quantity $quantity in process $id"))
            end
        end
        checks=Dict{String,Any}()
        species=[c for c in process.contributions if model.stores[c.store_id].quantity=="species_density"]
        for law in process.conservation_laws
            isempty(species) && throw(ArgumentError("semantic process $id declares $law but has no species contributions"))
            terms=Float64[]
            for contribution in species
                store=model.stores[contribution.store_id]
                haskey(store.conserved_properties,law) || throw(SemanticAssemblyError("conservation_property_unknown",id,
                    "semantic process $id requires $law for species $(store.id)",
                    Dict{String,Any}("process_id"=>id,"store_id"=>store.id,"law"=>law)))
                unit= parse_si_unit(contribution.coefficient_unit)
                unit_compatible(unit,parse_si_unit("1")) || throw(DimensionMismatch("species coefficient for $id must be dimensionless"))
                push!(terms,contribution.coefficient*unit_conversion_factor(unit,parse_si_unit("1"))*store.conserved_properties[law])
            end
            defect=sum(terms); scale=max(sum(abs,terms),1.0)
            abs(defect)<=1e-12*scale || throw(SemanticAssemblyError("conservation_relation_failed",id,
                "semantic process $id violates declared $law stoichiometry",
                Dict{String,Any}("process_id"=>id,"law"=>law,"defect"=>defect,"scale"=>scale)))
            checks[law]=Dict("status"=>"satisfied","defect"=>defect,"scale"=>scale)
        end
        bound,source_refs=_sem_bind_declared(model,process.inputs,store_map,computed_values)
        volume_ratio_port=get(process.spatial_relation,"volume_ratio_input",nothing)
        ratio_type=nothing
        if volume_ratio_port!==nothing
            process.balance_kind=="reaction" && isempty(process.expression) &&
                startswith(get(process.inputs,volume_ratio_port,""),"process:") ||
                throw(ArgumentError("reaction $id volume ratio requires a computed input and a selected physical event closure"))
            ratio=pop!(bound,volume_ratio_port)
            is_global_scalar(ratio.type.shape) && unit_compatible(ratio.type.unit,parse_si_unit("1")) &&
                ratio.value isa Real && isfinite(ratio.value) && ratio.value>0 ||
                throw(ArgumentError("reaction $id volume ratio must be a positive dimensionless scalar"))
            src=source_refs[volume_ratio_port]
            ratio_type=ops[src.operator].outputs[src.port].type
        end
        flow_id="semantic_model_$(_sem_safe_id(id))"
        if isempty(process.expression)
            selected=get(model.physical_task,"legacy_selected_closures",Dict())
            legacy_id=selected isa AbstractDict ? get(selected,id,nothing) : nothing
            is_legacy=legacy_id isa AbstractString
            selection_report=Dict{String,Any}()
            contract=if is_legacy
                matches=filter(c->c.id==legacy_id && c.category==process.required_closure_category,model.closures)
                length(matches)==1 || throw(ArgumentError("legacy process $id lacks its actual selected local closure"))
                only(matches)
            else
                select_semantic_model(process.required_closure_category,bound;selection_report)
            end
            r08_require_rigid_semantic_context(model,process,contract)
            Set(keys(bound))==Set(contract.input_order) || throw(ArgumentError("semantic process $id bindings differ from selected model ports"))
            for name in contract.input_order
                require_type_compatible(bound[name].type,contract.input_types[name].physical;
                    context="semantic process $id input $name")
            end
            if is_legacy
                for name in ("temperature_from","temperature_to")
                    haskey(bound,name) || continue
                    value=bound[name]
                    temp=Float64(value.value)*unit_conversion_factor(value.type.unit,parse_si_unit("K"))
                    _sem_in_domain(temp,contract) || throw(SemanticAssemblyError("closure_domain_exit",id,
                        "legacy selected closure is outside its actual temperature domain",Dict{String,Any}("input"=>name,"temperature_K"=>temp)))
                end
                for condition in contract.applicability
                    name=String(condition["input"]);haskey(bound,name) || throw(ArgumentError("legacy applicability input $name is unavailable"))
                    value=bound[name];condition_values=value.value isa Real ? (value.value,) : value.value
                    all(x->_sem_condition_matches(condition,x,value.type.unit),condition_values) ||
                        throw(SemanticAssemblyError("closure_domain_exit",id,"legacy selected closure is outside its actual declared condition",Dict{String,Any}("input"=>name)))
                end
            end
            inputs=Dict(name=>contract.input_types[name] for name in contract.input_order)
            ast=Dict("root"=>ASTNode(:semantic_process_rate,["\$"*name for name in contract.input_order],
                contract.output_type.unit,contract.output_type.shape,1.0))
            output_type=contract.output_type
            metadata=Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"conserved_process",
                "semantic_formula"=>contract.formula,"semantic_closure_id"=>contract.id)
            effective_error=_sem_selected_model_error(contract,process.model_error,id)
            ast,root=_sem_apply_process_error(ast,"root",output_type,inputs,effective_error,metadata,id)
            if volume_ratio_port!==nothing
                inputs[volume_ratio_port]=ratio_type
                ast["reference_volume_rate"]=ASTNode(:multiply,[root,"\$"*volume_ratio_port],
                    output_type.unit,output_type.shape,1.0)
                root="reference_volume_rate"
            end
            if is_legacy
                guards=get(model.physical_task,"legacy_runtime_guards",Dict())
                guard=guards isa AbstractDict ? get(guards,id,nothing) : nothing
                guard isa AbstractDict && get(guard,"closure_id",nothing)==contract.id ||
                    throw(ArgumentError("legacy process $id lacks its original executable applicability guard"))
                # Temperature guards remain available to the common residual and
                # its diagnostic probes. Other conditions must use the actual
                # bound inputs, which can be rewired to a dynamic operator.
                runtime_guard=deepcopy(guard)
                runtime_guard["additional_applicability"]=Any[]
                metadata["semantic_runtime_guards"]=[runtime_guard]
                metadata["semantic_local_closure"]=Dict{String,Any}(
                    "input_order"=>copy(contract.input_order),
                    "temperature_min_K"=>contract.temperature_min_K,
                    "temperature_max_K"=>contract.temperature_max_K,
                    "temperature_max_inclusive"=>contract.temperature_max_inclusive,
                    "applicability"=>deepcopy(contract.applicability))
            end
            ops[flow_id]=_sem_ast_operator(flow_id,"G1",:ast,inputs,"value",output_type,ast,root,
                metadata)
            info=Dict{String,Any}("closure_id"=>contract.id,"formula"=>contract.formula,"category"=>contract.category,
                "fidelity"=>contract.fidelity,"uncertainty"=>contract.uncertainty,"model_error"=>deepcopy(effective_error),"source"=>contract.source,
                "assumptions"=>contract.assumptions,"applicability"=>contract.applicability,
                "additional_applicability"=>(is_legacy ? "original candidate-local runtime guard" :
                    semantic_model_registry()[contract.formula].applicability_description))
            is_legacy || (info["selection_report"]=selection_report)
        else
            inputs=Dict(name=>ops[src.operator].outputs[src.port].type for (name,src) in source_refs)
            probe=HyperOperator(flow_id,"G1",:ast,inputs,Dict{String,PortSpec}(),process.expression,process.root,Dict{String,Any}())
            inferred=Dict{String,TypeSpec}()
            for node in keys(process.expression)
                _infer_ast_type(probe,node,Set{String}(),inferred)
            end
            haskey(inferred,process.root) || throw(ArgumentError("semantic process $id expression root is missing"))
            output_type=inferred[process.root]
            metadata=Dict{String,Any}("semantic_id"=>id,"semantic_kind"=>"conserved_expression")
            if process.balance_kind=="closed_spatial_flux"
                if haskey(bound,"volume")
                    volume=bound["volume"]
                    store=model.stores[only(process.contributions).store_id]
                    volume.type.shape==store.type.physical.shape && unit_compatible(volume.type.unit,parse_si_unit("m^3")) &&
                        all(x->isfinite(x)&&x>0,volume.value) || throw(ArgumentError("closed shell flux $id requires positive cell volumes"))
                    metadata["fixed_cell_volume"]=copy(volume.value)
                else
                    dx=bound["dx"]
                    is_global_scalar(dx.type.shape) && unit_compatible(dx.type.unit,parse_si_unit("m")) && dx.value>0 ||
                        throw(ArgumentError("closed spatial flux $id requires a positive scalar cell width"))
                    metadata["positive_width_port"]="dx"
                end
                division=process.expression[process.expression[process.root].args[1]]
                metadata["closed_flux_node"]=division.args[1]
            end
            error=_inline_semantic_model_error(process.expression,process.model_error)
            ast,root=_sem_apply_process_error(process.expression,process.root,output_type,inputs,error,metadata,id)
            ops[flow_id]=_sem_ast_operator(flow_id,"G1",:ast,inputs,"value",output_type,ast,root,metadata)
            info=Dict{String,Any}("category"=>"typed_expression","root"=>process.root,
                "nodes"=>sort!(collect(keys(process.expression))),"uncertainty"=>error["status"],
                "model_error"=>deepcopy(error),"source"=>"candidate-declared expression")
        end
        if process.balance_kind=="internal_exchange" && length(process.contributions)==2 &&
                all(c->model.stores[c.store_id].thermal,process.contributions)
            donor=only(c.store_id for c in process.contributions if c.coefficient<0)
            receiver=only(c.store_id for c in process.contributions if c.coefficient>0)
            ports=["passive_thermal_donor","passive_thermal_receiver"]
            for (port,store) in zip(ports,(donor,receiver))
                haskey(inputs,port) && throw(ArgumentError("reserved passive thermal port $port"))
                temperature=store_map[store]["temperature_operator"]
                source_refs[port]=PortRef(temperature,"value")
                inputs[port]=ops[temperature].outputs["value"].type
            end
            ops[flow_id].metadata["passive_thermal_ports"]=ports
        end
        for name in keys(inputs)
            push!(edges,Connection(source_refs[name],PortRef(flow_id,name)))
        end
        process_map[id]=merge(info,Dict{String,Any}("model_operator"=>flow_id,
            "inputs"=>process.inputs,"boundary_id"=>process.boundary_id,"balance_kind"=>process.balance_kind,
            "account_role"=>process.account_role,
            "conservation_relations"=>checks,
            "conservation_relation_status"=>(isempty(process.conservation_laws) ? "unknown_not_declared" : "declared_relations_checked")))
        process.release_energy_J===nothing || (process_map[id]["release_energy_J_per_event"]=process.release_energy_J)
        isempty(process.spatial_relation) || (process_map[id]["spatial_relation"]=process.spatial_relation)
        if process.balance_kind=="reaction"
            process_map[id]["energy_partition_status"]=isempty(process.reaction_channels) ? "release_total_only" : "declared_channels_checked"
            isempty(process.reaction_channels) || (process_map[id]["reaction_channels"]=process.reaction_channels)
            all(k->k in ("volume_input","volume_ratio_input"),keys(process.spatial_relation)) ||
                throw(ArgumentError("reaction $id has an unsupported spatial binding"))
            if haskey(process.spatial_relation,"volume_input")
                port=process.spatial_relation["volume_input"]
                ref=get(process.inputs,port,"")
                startswith(ref,"parameter:") || throw(ArgumentError("reaction $id requires an explicit fixed volume parameter"))
                volume_id=ref[length("parameter:")+1:end]
                volume=model.parameters[volume_id]
                measure=get(model.physical_task,"cell_volume_measures",nothing)
                for c in process.contributions
                    store=model.stores[c.store_id]
                    store.type.shape==:scalar && continue
                    measure isa AbstractDict && get(measure,c.store_id,nothing)==volume_id ||
                        throw(ArgumentError("reaction $id volume must match the accounting measure of $(c.store_id)"))
                end
                event_count_rate=infer_primitive_type(:cell_integral,[output_type.physical,volume.type.physical];
                    context="reaction $id integrated event rate")
                unit_compatible(event_count_rate.unit,parse_si_unit("1/s")) &&
                    all(v->isfinite(v) && v>0,volume.value) ||
                    throw(ArgumentError("reaction $id needs an event-rate density and positive cell volumes"))
                if prompt_escape_J!==nothing
                    escape_id="semantic_prompt_escape_$(_sem_safe_id(id))"
                    coefficient="semantic_prompt_escape_coefficient_$(_sem_safe_id(id))"
                    joules=TypeSpec("J",:scalar)
                    ops[coefficient]=_sem_input_operator(coefficient,"G1","value",joules,prompt_escape_J,Dict{String,Any}())
                    ast=Dict("events"=>ASTNode(:cell_integral,["\$event","\$volume"],"1/s",:scalar,1.0),
                        "root"=>ASTNode(:multiply,["events","\$coefficient"],"W",:scalar,1.0))
                    ops[escape_id]=_sem_ast_operator(escape_id,"G1",:ast,
                        Dict("event"=>output_type,"volume"=>volume.type,"coefficient"=>joules),
                        "value",TypeSpec("W",:scalar),ast,"root",Dict{String,Any}())
                    push!(edges,Connection(PortRef(flow_id,"value"),PortRef(escape_id,"event")),
                        Connection(source_refs[port],PortRef(escape_id,"volume")),
                        Connection(PortRef(coefficient,"value"),PortRef(escape_id,"coefficient")))
                    process_map[id]["prompt_escape_operator"]=escape_id
                    process_map[id]["prompt_escape_J_per_event"]=prompt_escape_J
                end
            end
        end
        for contribution in process.contributions
            sid=contribution.store_id; target=rate_types[sid]
            contract=get(model.physical_task,"system_energy_contract",Dict{String,Any}())
            owned=contract isa AbstractDict ? get(contract,"derived_energy_inventories",Dict{String,Any}()) : Dict{String,Any}()
            accounting_only=model.stores[sid].state_role=="algebraic" && model.stores[sid].energy_role in ("derived_field","derived_inventory") &&
                owned isa AbstractDict && haskey(owned,sid)
            (model.stores[sid].state_role=="differential" || accounting_only) || throw(ArgumentError(
                "process $id cannot add a time-rate contribution to algebraic state $sid without an explicit owned derived-energy account"))
            coeff_type=TypeSpec(contribution.coefficient_unit,:scalar)
            inferred=infer_primitive_type(:multiply,[output_type.physical,coeff_type.physical];
                context="semantic process $id contribution to $sid")
            integrate=process.balance_kind in ("integrated_exchange","reaction") &&
                haskey(process.spatial_relation,"volume_input") && model.stores[sid].quantity=="energy"
            if integrate
                volume_port=process.spatial_relation["volume_input"]
                inferred=infer_primitive_type(:cell_integral,[inferred,inputs[volume_port].physical];
                    context="semantic process $id integrated contribution to $sid")
            end
            require_type_compatible(inferred,target.physical;context="semantic process $id contribution to $sid")
            suffix="$(_sem_safe_id(id))_$(_sem_safe_id(sid))"
            coeff_id="semantic_coefficient_$suffix"; contribution_id="semantic_contribution_$suffix"
            haskey(ops,coeff_id) && throw(ArgumentError("semantic process contribution names collide"))
            ops[coeff_id]=_sem_input_operator(coeff_id,"G1","value",coeff_type,contribution.coefficient,
                Dict{String,Any}("semantic_process_id"=>id,"semantic_store_id"=>sid))
            contribution_inputs=Dict("event"=>output_type,"coefficient"=>coeff_type)
            contribution_ast=if integrate
                volume_port=process.spatial_relation["volume_input"]
                contribution_inputs["volume"]=inputs[volume_port]
                density_unit=process.balance_kind=="integrated_exchange" ? output_type.unit :
                    "("*output_type.unit*")*("*coeff_type.unit*")"
                Dict("density"=>ASTNode(:multiply,["\$event","\$coefficient"],density_unit,output_type.shape,1.0),
                     "root"=>ASTNode(:cell_integral,["density","\$volume"],target.unit,target.shape,1.0))
            else
                Dict("root"=>ASTNode(:multiply,["\$event","\$coefficient"],target.unit,target.shape,1.0))
            end
            ops[contribution_id]=_sem_ast_operator(contribution_id,"G1",:ast,
                contribution_inputs,"value",target,
                contribution_ast,"root",Dict{String,Any}("semantic_process_id"=>id,"semantic_store_id"=>sid))
            push!(edges,Connection(PortRef(flow_id,"value"),PortRef(contribution_id,"event")))
            push!(edges,Connection(PortRef(coeff_id,"value"),PortRef(contribution_id,"coefficient")))
            integrate && push!(edges,Connection(source_refs[process.spatial_relation["volume_input"]],PortRef(contribution_id,"volume")))
            accounting_only || push!(by_store[sid],(id,contribution_id))
            contribution_map["$id:$sid"]=Dict{String,Any}("operator"=>contribution_id,
                "process_id"=>id,"store_id"=>sid,"coefficient"=>contribution.coefficient,
                "coefficient_unit"=>contribution.coefficient_unit,"rate_unit"=>target.unit,
                "accounting_only_derived_inventory"=>accounting_only)
        end
    end
    relation_targets=String[r.state_id for r in values(model.algebraic_relations)]
    append!(relation_targets,[r.state_id for r in values(model.residual_relations)])
    append!(relation_targets,[r.state_id for r in values(model.derived_relations)])
    length(unique(relation_targets))==length(relation_targets) || throw(SemanticAssemblyError("overconstrained","relations",
        "multiple explicit relations govern the same state",Dict{String,Any}("states"=>relation_targets)))
    for (sid,store) in model.stores
        if store.initial_role=="derived" && !any(r.state_id==sid for r in values(model.derived_relations))
            throw(SemanticAssemblyError("initial_relation_missing",sid,"derived initial state $sid needs a declared derived relation",Dict{String,Any}("state_id"=>sid)))
        end
        if store.initial_role=="projected"
            matching=[r for r in values(model.residual_relations) if get(r.inputs,"current","")=="store:"*sid &&
                any(entry.contract.category==r.required_closure_category && entry.construction_role=="finite_volume_current_continuity"
                    for entry in values(semantic_model_registry()))]
            length(matching)==1 || throw(SemanticAssemblyError("initial_relation_missing",sid,
                "projected current state $sid requires exactly one declared compatible continuity model",Dict{String,Any}("state_id"=>sid)))
        end
    end
    for sid in sort!(collect(keys(model.stores)))
        model.stores[sid].state_role=="algebraic" && continue
        terms=sort!(by_store[sid];by=first)
        if sid in relation_targets
            isempty(terms) || throw(SemanticAssemblyError("overconstrained",sid,
                "state $sid has both contribution balance and explicit residual relation",Dict{String,Any}("state_id"=>sid)))
            continue
        end
        isempty(terms) && throw(SemanticAssemblyError("missing_equation",sid,
            "semantic store $sid has no declared process contribution; zero evolution is not inferred",
            Dict{String,Any}("store_id"=>sid)))
        target=rate_types[sid]; inputs=Dict("rate"=>target)
        ast=Dict{String,ASTNode}("start"=>ASTNode(:scale,["\$rate"],target.unit,target.shape,1.0))
        previous="start"; eq_id="semantic_balance_$(_sem_safe_id(sid))"
        push!(edges,Connection(PortRef(String(store_map[sid]["state_operator"]),"rate"),PortRef(eq_id,"rate")))
        for (n,(_,contribution_id)) in enumerate(terms)
            port="term$n"; inputs[port]=target
            node="sum$n"; ast[node]=ASTNode(:subtract,[previous,"\$"*port],target.unit,target.shape,1.0)
            previous=node
            push!(edges,Connection(PortRef(contribution_id,"value"),PortRef(eq_id,port)))
        end
        equation_metadata=Dict{String,Any}("semantic_id"=>sid,"semantic_kind"=>"storage_balance")
        model.stores[sid].reference_rate_scale===nothing ||
            (equation_metadata["residual_scale"]=model.stores[sid].reference_rate_scale)
        ops[eq_id]=_sem_ast_operator(eq_id,"G1",:equation,inputs,"residual",target,ast,previous,equation_metadata)
        store_map[sid]["residual_equation"]=eq_id
    end
    governed=Set{String}()
    for id in sort!(collect(keys(model.algebraic_relations)))
        relation=model.algebraic_relations[id]
        relation.state_id in governed && throw(SemanticAssemblyError("overconstrained",relation.state_id,
            "algebraic state $(relation.state_id) has multiple declared relations",
            Dict{String,Any}("state_id"=>relation.state_id)))
        push!(governed,relation.state_id)
        bound,sources=_sem_bind_declared(model,relation.inputs,store_map,computed_values)
        contract=select_semantic_model(relation.required_closure_category,bound)
        Set(keys(bound))==Set(contract.input_order) || throw(ArgumentError("semantic relation $id bindings differ from selected model ports"))
        require_shape_compatible(contract.output_type.physical.shape,model.stores[relation.state_id].type.physical.shape;
            context="algebraic relation $id residual/state")
        eq_id="semantic_relation_$(_sem_safe_id(id))"
        ast=Dict("root"=>ASTNode(:semantic_process_rate,["\$"*name for name in contract.input_order],
            contract.output_type.unit,contract.output_type.shape,1.0))
        ops[eq_id]=_sem_ast_operator(eq_id,"G1",:equation,
            Dict(name=>contract.input_types[name] for name in contract.input_order),"residual",contract.output_type,
            ast,"root",Dict{String,Any}("semantic_formula"=>contract.formula,
                "semantic_relation_id"=>id,"semantic_state_id"=>relation.state_id,"residual_scale"=>relation.residual_scale))
        for name in contract.input_order
            push!(edges,Connection(sources[name],PortRef(eq_id,name)))
        end
        relation_map[id]=Dict{String,Any}("equation"=>eq_id,"state_id"=>relation.state_id,
            "closure_id"=>contract.id,"formula"=>contract.formula,"fidelity"=>contract.fidelity,"category"=>contract.category,"residual_unit"=>contract.output_type.unit,
            "residual_scale"=>relation.residual_scale,"source"=>contract.source,"uncertainty"=>contract.uncertainty,
            "assumptions"=>contract.assumptions,"applicability"=>contract.applicability,
            "additional_applicability"=>semantic_model_registry()[contract.formula].applicability_description)
        store_map[relation.state_id]["residual_equation"]=eq_id
    end
    residual_map=Dict{String,Any}()
    for id in sort!(collect(keys(model.residual_relations)))
        relation=model.residual_relations[id]
        push!(governed,relation.state_id)
        bound,sources=_sem_bind_declared(model,relation.inputs,store_map,computed_values)
        contract=select_semantic_model(relation.required_closure_category,bound)
        Set(keys(bound))==Set(contract.input_order) || throw(ArgumentError("residual relation $id bindings differ from selected model ports"))
        require_shape_compatible(contract.output_type.physical.shape,model.stores[relation.state_id].type.physical.shape;
            context="residual relation $id residual/state")
        eq_id="semantic_residual_$(_sem_safe_id(id))"
        ast=Dict("root"=>ASTNode(:semantic_process_rate,["\$"*name for name in contract.input_order],
            contract.output_type.unit,contract.output_type.shape,1.0))
        md=Dict{String,Any}("semantic_formula"=>contract.formula,"semantic_relation_id"=>id,
            "semantic_state_id"=>relation.state_id,"residual_scale"=>relation.residual_scale)
        role=semantic_model_registry()[contract.formula].construction_role
        role=="finite_volume_current_continuity" && merge!(md,_sem_continuity_construction_metadata(bound,sources,ops))
        ops[eq_id]=_sem_ast_operator(eq_id,"G1",:equation,Dict(name=>contract.input_types[name] for name in contract.input_order),
            "residual",contract.output_type,ast,"root",md)
        for name in contract.input_order
            push!(edges,Connection(sources[name],PortRef(eq_id,name)))
        end
        residual_map[id]=Dict{String,Any}("equation"=>eq_id,"state_id"=>relation.state_id,"closure_id"=>contract.id,
            "formula"=>contract.formula,"fidelity"=>contract.fidelity,"category"=>contract.category,"residual_unit"=>contract.output_type.unit,"residual_scale"=>relation.residual_scale,
            "source"=>contract.source,"uncertainty"=>contract.uncertainty,"assumptions"=>contract.assumptions,
            "applicability"=>contract.applicability,"additional_applicability"=>semantic_model_registry()[contract.formula].applicability_description)
        store_map[relation.state_id]["residual_equation"]=eq_id
        store_map[relation.state_id]["explicit_residual"]=true
    end
    derived_map=Dict{String,Any}()
    for id in sort!(collect(keys(model.derived_relations)))
        relation=model.derived_relations[id];store=model.stores[relation.state_id]
        store.state_role=="differential" && store.initial_role!="derived" && throw(SemanticAssemblyError("initial_role_conflict",relation.state_id,
            "differential derived relation requires a derived initial role",Dict{String,Any}("state_id"=>relation.state_id)))
        push!(governed,relation.state_id)
        source=computed_values[relation.source_process]
        require_type_compatible(source.value.type,store.type.physical;context="derived relation $id state/source")
        eq_id="semantic_derived_$(_sem_safe_id(id))"
        ast=Dict("root"=>ASTNode(:subtract,["\$state","\$computed"],store.type.unit,store.type.shape,1.0))
        md=Dict{String,Any}("semantic_relation_id"=>id,"semantic_state_id"=>relation.state_id,"residual_scale"=>relation.residual_scale)
        store.state_role=="differential" && (md["consistent_initialization_constraint"]="differentiate")
        ops[eq_id]=_sem_ast_operator(eq_id,"G1",:equation,Dict("state"=>store.type,"computed"=>store.type),
            "residual",store.type,ast,"root",md)
        push!(edges,Connection(PortRef(String(store_map[relation.state_id]["state_operator"]),"value"),PortRef(eq_id,"state")))
        push!(edges,Connection(source.source,PortRef(eq_id,"computed")))
        derived_map[id]=Dict{String,Any}("equation"=>eq_id,"state_id"=>relation.state_id,
            "source_process"=>relation.source_process,"residual_unit"=>store.type.unit,"residual_scale"=>relation.residual_scale,
            "initialization"=>(store.state_role=="differential" ? "derived_and_differentiated" : "algebraic_guess"))
        store_map[relation.state_id]["residual_equation"]=eq_id
        store_map[relation.state_id]["explicit_residual"]=true
    end
    for (sid,store) in model.stores
        store.state_role=="algebraic" && !(sid in governed) && throw(SemanticAssemblyError("underdetermined",sid,
            "algebraic state $sid has no declared relation",Dict{String,Any}("state_id"=>sid)))
    end
    step_inputs=get(model.physical_task,"numerical_step_inputs",Dict{String,Any}())
    step_inputs isa AbstractDict || throw(ArgumentError("numerical_step_inputs must be a table"))
    for (rawid,port) in step_inputs
        id=String(rawid);in_process=haskey(process_map,id);in_computed=haskey(computed_map,id)
        xor(in_process,in_computed) || throw(ArgumentError("numerical step declaration must name exactly one actual process"))
        operator=String(in_process ? process_map[id]["model_operator"] : computed_map[id]["operator"])
        op=ops[operator]
        port isa AbstractString && haskey(op.inputs,String(port)) ||
            throw(ArgumentError("numerical step declaration for $id needs one actual process input port"))
        links=filter(e->e.target.operator==operator && e.target.port==String(port),edges)
        length(links)==1 || throw(ArgumentError("numerical step declaration for $id has no unique input"))
        ref=only(links).source;source=ops[ref.operator]
        source.kind==:input_data && haskey(source.outputs,ref.port) ||
            throw(ArgumentError("numerical step declaration for $id must use input data"))
        p=source.outputs[ref.port]
        p.value isa Real && !(p.value isa Bool) && isfinite(p.value) && p.value>0 ||
            throw(ArgumentError("numerical step input for $id must be a positive scalar"))
        seconds=Float64(p.value)*unit_conversion_factor(p.type.physical.unit,parse_si_unit("s"))
        op.metadata["numerical_step_input"]=Dict{String,Any}(
            "scheme"=>"implicit_euler","step_port"=>String(port),"dt_s"=>seconds)
    end
    _sem_validate_active_error_factors(ops,model.physical_task)
    candidate=Candidate(model.candidate_id,model.candidate_name,model.format_version,ops,edges)
    validate_candidate!(candidate)
    plan=build_execution_plan(candidate)
    for (id,entry) in residual_map
        expected=String(store_map[String(entry["state_id"])]["state_operator"])
        dependencies=operator_state_sources(candidate,plan,String(entry["equation"]))
        any(d->d[1]==expected,dependencies) || throw(SemanticAssemblyError("underdetermined",String(entry["state_id"]),
            "residual relation $id does not depend on its declared state or rate",Dict{String,Any}("state_id"=>entry["state_id"])))
    end
    source_map=Dict{String,Any}("stores"=>store_map,"processes"=>process_map,
        "contributions"=>contribution_map,"algebraic_relations"=>relation_map,"computed_processes"=>computed_map,
        "residual_relations"=>residual_map,"derived_relations"=>derived_map,
        "parameters"=>Dict(id=>Dict("unit"=>p.type.unit,"shape"=>String(p.type.shape),"domain"=>p.domain) for (id,p) in model.parameters))
    report=Dict{String,Any}("status"=>"lowered_to_shared_candidate",
        "semantic_model_id"=>model.model_id,"candidate_id"=>candidate.id,
        "mode"=>"declared_conserved_processes","stores"=>store_map,"processes"=>process_map,
        "physical_task"=>model.physical_task,
        "contributions"=>contribution_map,"algebraic_relations"=>relation_map,"computed_processes"=>computed_map,
        "residual_relations"=>residual_map,"derived_relations"=>derived_map,"parameters"=>source_map["parameters"],"shared_state_index_unknowns"=>plan.state_index.unknown_count,
        "shared_equation_blocks"=>length(plan.equation_ids),
        "limitations"=>["only declared boundary contributions are accounted", "legacy constraints not yet migrated"])
    SemanticCompilation(model,candidate,source_map,report)
end
