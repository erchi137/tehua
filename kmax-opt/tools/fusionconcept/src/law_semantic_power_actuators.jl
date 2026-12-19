"""Find existing outward energy boundaries and compatible prescribed-power contracts."""
function semantic_prescribed_loss_matches(model::SemanticModel)
    matches=NamedTuple[]
    for process in values(model.processes)
        process.kind=="boundary_exchange" && process.quantity=="energy" || continue
        boundary=model.boundaries[process.boundary_id]
        boundary.sign==1.0 && boundary.exchange_type=="power" || continue
        store=model.stores[process.from_store]
        store.thermal || continue
        temperature=_sem_store_temperature(store,store.initial_value)
        for contract in model.closures
            contract.formula=="boundary_power" &&
                contract.input_order==["temperature_from","source_power_W"] || continue
            haskey(contract.input_types,"temperature_from") && haskey(contract.input_types,"source_power_W") || continue
            _compatible(contract.input_types["temperature_from"],TypeSpec("K",:scalar)) &&
                _compatible(contract.input_types["source_power_W"],TypeSpec("W",:scalar)) &&
                _compatible(contract.output_type,TypeSpec("W",:scalar)) || continue
            _sem_in_domain(temperature,contract) || continue
            push!(matches,(rule="semantic_prescribed_outward_loss",layer="G1",
                store_id=store.id,boundary_id=boundary.id,donor_contract_id=contract.id,
                evidence=(quantity="energy",direction="outward",power_unit="W",
                          closure_formula="boundary_power")))
        end
    end
    sort!(matches;by=m->(m.store_id,m.boundary_id,m.donor_contract_id))
end

function semantic_insert_prescribed_loss(model::SemanticModel,match;child_id::String,loss_W::Real)
    any(m->m.store_id==match.store_id && m.boundary_id==match.boundary_id &&
        m.donor_contract_id==match.donor_contract_id,semantic_prescribed_loss_matches(model)) ||
        throw(ArgumentError("prescribed loss match is stale or outside its closure domain"))
    power=Float64(loss_W)
    isfinite(power) && power>0 || throw(ArgumentError("prescribed outward loss must be positive finite watts"))
    donor=only(filter(c->c.id==match.donor_contract_id,model.closures))
    ids=union(Set(keys(model.regions)),Set(keys(model.stores)),Set(keys(model.boundaries)),
              Set(keys(model.processes)),Set(c.id for c in model.closures))
    process_id=_part05_unique_name(ids,"semantic_prescribed_loss")
    push!(ids,process_id)
    contract_id=_part05_unique_name(ids,"semantic_prescribed_loss_contract")
    categories=Set(c.category for c in model.closures)
    category=_part05_unique_name(categories,"prescribed_outward_power_loss")
    params=copy(donor.parameters); params["source_power_W"]=power
    contract=ClosureContract(contract_id,category,donor.formula,copy(donor.input_types),
        copy(donor.input_order),params,donor.output_type,donor.conductance,
        donor.temperature_min_K,donor.temperature_max_K,donor.temperature_max_inclusive,
        donor.priority,"0D prescribed outward power boundary",
        "unknown: this is an uncalibrated declared loss, not a modeled loss mechanism",
        "Existing semantic boundary_power closure; explicit passive outward-power assumption.",
        copy(donor.assumptions),deepcopy(donor.applicability))
    ports=copy(contract.input_types); ports["power"]=contract.output_type
    process=SemanticProcess(process_id,"boundary_exchange","energy",match.store_id,"",
        match.boundary_id,-1.0,0.0,category,ports,Dict{String,String}())
    processes=copy(model.processes); processes[process_id]=process
    child=SemanticModel(model.model_id,child_id,"$(model.candidate_name) / prescribed outward loss",
        model.format_version,model.regions,model.stores,model.boundaries,processes,
        vcat(model.closures,[contract]),model.declared_g3,model.constraints)
    _sem_validate_process_contract(process,_sem_choose_closure(child,process),child)
    child,Dict{String,Any}("rule"=>"semantic_prescribed_outward_loss",
        "parent_candidate_id"=>model.candidate_id,"candidate_id"=>child_id,
        "matched_store"=>match.store_id,"existing_boundary"=>match.boundary_id,
        "new_process"=>process_id,"selected_contract"=>contract_id,"declared_loss_W"=>power,
        "scope"=>"explicit uncalibrated prescribed boundary loss; no new system boundary, driver reduction, or empirical validation")
end

"""Match a declared positive external power input to an existing thermal store."""
function semantic_power_actuator_matches(model::SemanticModel)
    matches=NamedTuple[]
    for p in values(model.processes)
        p.kind=="boundary_exchange" && p.quantity=="energy" || continue
        b=model.boundaries[p.boundary_id]
        b.exchange_type=="power" && b.sign == -1.0 && p.source_coefficient == -1.0 || continue
        model.stores[p.from_store].thermal || continue
        c=_sem_choose_closure(model,p)
        c.formula=="boundary_power" && c.input_order==["temperature_from","source_power_W"] || continue
        power=get(c.parameters,"source_power_W",NaN)
        isfinite(power) && power>0 || continue
        push!(matches,(rule="semantic_bounded_power_actuator",layer="G3",
            process_id=p.id,store_id=p.from_store,boundary_id=b.id,closure_id=c.id,power_W=power))
    end
    sort!(matches;by=m->(m.process_id,m.store_id,m.boundary_id))
end

"""Add the declared conversion-loss boundary while keeping the original input."""
function _sem_power_actuator_model(model::SemanticModel,match,child_id::String)
    any(m->m.process_id==match.process_id && m.store_id==match.store_id &&
        m.boundary_id==match.boundary_id,semantic_power_actuator_matches(model)) ||
        throw(ArgumentError("power actuator match is stale"))
    ids=union(Set(keys(model.regions)),Set(keys(model.stores)),Set(keys(model.boundaries)),
        Set(keys(model.processes)),Set(c.id for c in model.closures))
    boundary_id=_part05_unique_name(ids,"semantic_power_conversion_boundary");push!(ids,boundary_id)
    process_id=_part05_unique_name(ids,"semantic_power_conversion_loss");push!(ids,process_id)
    closure_id=_part05_unique_name(ids,"semantic_power_conversion_contract")
    category=_part05_unique_name(Set(c.category for c in model.closures),"bounded_power_conversion")
    donor=only(filter(c->c.id==match.closure_id,model.closures))
    params=copy(donor.parameters);params["source_power_W"]=0.2*match.power_W
    contract=ClosureContract(closure_id,category,"boundary_power",copy(donor.input_types),
        copy(donor.input_order),params,donor.output_type,donor.conductance,
        donor.temperature_min_K,donor.temperature_max_K,donor.temperature_max_inclusive,
        donor.priority,"bounded power driver conversion and unused-input loss",
        "assumed efficiency limit and response; conversion hardware is not experimentally calibrated",
        "typed power balance: fixed input = effective heating + conversion/unused-input loss",
        copy(donor.assumptions),deepcopy(donor.applicability))
    ports=copy(contract.input_types);ports["power"]=contract.output_type
    loss=SemanticProcess(process_id,"boundary_exchange","energy",match.store_id,"",boundary_id,
        -1.0,0.0,category,ports,Dict{String,String}())
    boundaries=copy(model.boundaries)
    boundaries[boundary_id]=SemanticBoundary(boundary_id,"power","power-driver conversion and unused input",nothing,1.0,"driver_conversion_loss")
    processes=copy(model.processes);processes[process_id]=loss
    child=SemanticModel(model.model_id,child_id,"$(model.candidate_name) / bounded power driver",
        model.format_version,model.regions,model.stores,boundaries,processes,
        vcat(model.closures,[contract]),model.declared_g3,model.constraints)
    _sem_validate_process_contract(loss,_sem_choose_closure(child,loss),child)
    child,process_id
end

function _sem_attach_power_actuator(compilation::SemanticCompilation,match,loss_id,spec)
    parent=compilation.candidate;ops=copy(parent.operators);edges=copy(parent.connections)
    P=Float64(match.power_W);dt=Float64(get(spec,"dt_s",NaN));steps=Int(get(spec,"steps",0))
    isfinite(dt)&&dt>0&&steps>0 || throw(ArgumentError("power actuator requires positive protocol dt and steps"))
    tau=3dt; qmax=0.8P; initial=qmax; command=0.6P
    stage=Int(get(spec,"stage",0));stage in (1,2,3) || throw(ArgumentError("unsupported power edit stage"))
    store=compilation.model.stores[match.store_id];T0=_sem_store_temperature(store,store.initial_value)
    for temperature in (Float64(store.temperature_min_K),Float64(store.temperature_max_K))
        0 <= 0.6+0.05*(T0-temperature)/T0 <= 0.8 ||
            throw(ArgumentError("temperature feedback command exceeds declared power bounds over store domain"))
    end
    W=TypeSpec("W",:scalar); Ws=TypeSpec("W/s",:scalar); sec=TypeSpec("s",:scalar)
    K=TypeSpec("K",:scalar); one=TypeSpec("1",:scalar)
    qid="semantic_power_actuator_state";tid="semantic_power_actuator_tau"
    cmdid="semantic_power_actuator_command";rid="semantic_power_actuator_rate";eid="semantic_power_actuator_balance"
    all(!haskey(ops,id) for id in (qid,tid,cmdid,rid,eid)) || throw(ArgumentError("power actuator IDs collide"))
    ops[qid]=HyperOperator(qid,"G3",:state,Dict{String,TypeSpec}(),
        Dict("value"=>PortSpec(W,initial),"rate"=>PortSpec(Ws,0.0)),Dict{String,ASTNode}(),"",
        Dict{String,Any}("state_role"=>"differential","physical_domain"=>"nonnegative",
            "lower_bound"=>0.0,"upper_bound"=>qmax,"reference_scale"=>P,
            "control_state_role"=>"bounded_effective_heating_power",
            "semantic_control_rate_operator"=>rid,"not_energy_inventory"=>true))
    ops[tid]=_sem_input_operator(tid,"G3","value",sec,tau,Dict{String,Any}("physical_role"=>"power actuator response time"))
    supply="semantic_parameter_$(_sem_safe_id(match.process_id))_source_power_W"
    haskey(ops,supply) || throw(ArgumentError("input power parameter missing"))
    if stage==1
        ops[cmdid]=_sem_input_operator(cmdid,"G3","value",W,command,Dict{String,Any}("physical_role"=>"bounded open-loop power command"))
    else
        refid="semantic_power_temperature_reference";biasid="semantic_power_command_fraction"
        ops[refid]=_sem_input_operator(refid,"G3","value",K,T0,Dict{String,Any}("physical_role"=>"initial thermal measurement reference"))
        ops[biasid]=_sem_input_operator(biasid,"G3","value",one,0.6,Dict{String,Any}("physical_role"=>"power command fraction"))
        nodes=Dict("delta"=>ASTNode(:subtract,["\$reference","\$measurement"],"K",:scalar,1.0,1),
            "ratio"=>ASTNode(:divide,["delta","\$reference"],"1",:scalar,1.0,1),
            "gain"=>ASTNode(:scale,["ratio"],"1",:scalar,0.05,1),
            "fraction"=>ASTNode(:add,["\$bias","gain"],"1",:scalar,1.0,1),
            "command"=>ASTNode(:multiply,["\$supply","fraction"],"W",:scalar,1.0,1))
        ops[cmdid]=_sem_ast_operator(cmdid,"G3",:ast,Dict("reference"=>K,"measurement"=>K,"bias"=>one,"supply"=>W),
            "value",W,nodes,"command",Dict{String,Any}("physical_role"=>"temperature-feedback bounded power command"))
        temperature="semantic_temperature_$(_sem_safe_id(match.store_id))"
        measurement=PortRef(temperature,"value")
        if stage==3
            # Reuse the existing bounded actuator response time for a first-order
            # temperature measurement path. This is one new control state, not
            # an energy store or a new adjustable physical-loss parameter.
            sid="semantic_power_sensor_temperature";srid="semantic_power_sensor_rate";seid="semantic_power_sensor_balance"
            all(!haskey(ops,id) for id in (sid,srid,seid)) || throw(ArgumentError("sensor operator IDs collide"))
            Ks=TypeSpec("K/s",:scalar)
            ops[sid]=HyperOperator(sid,"G3",:state,Dict{String,TypeSpec}(),
                Dict("value"=>PortSpec(K,T0),"rate"=>PortSpec(Ks,0.0)),Dict{String,ASTNode}(),"",
                Dict{String,Any}("state_role"=>"differential","physical_domain"=>"nonnegative",
                    "reference_scale"=>T0,"control_state_role"=>"temperature_sensor",
                    "semantic_control_rate_operator"=>srid,"not_energy_inventory"=>true))
            snodes=Dict("difference"=>ASTNode(:subtract,["\$measurement","\$sensor"],"K",:scalar,1.0,1),
                "value"=>ASTNode(:divide,["difference","\$tau"],"K/s",:scalar,1.0,1))
            ops[srid]=_sem_ast_operator(srid,"G3",:ast,Dict("measurement"=>K,"sensor"=>K,"tau"=>sec),
                "value",Ks,snodes,"value",Dict{String,Any}("physical_role"=>"temperature sensor response"))
            senodes=Dict("residual"=>ASTNode(:subtract,["\$state_rate","\$computed_rate"],"K/s",:scalar,1.0,1))
            ops[seid]=_sem_ast_operator(seid,"G3",:equation,Dict("state_rate"=>Ks,"computed_rate"=>Ks),
                "residual",Ks,senodes,"residual",Dict{String,Any}("state_equation_for"=>sid,"residual_scale"=>T0/tau))
            append!(edges,[Connection(PortRef(temperature,"value"),PortRef(srid,"measurement")),
                Connection(PortRef(sid,"value"),PortRef(srid,"sensor")),Connection(PortRef(tid,"value"),PortRef(srid,"tau")),
                Connection(PortRef(sid,"rate"),PortRef(seid,"state_rate")),Connection(PortRef(srid,"value"),PortRef(seid,"computed_rate"))])
            measurement=PortRef(sid,"value")
        end
        append!(edges,[Connection(PortRef(refid,"value"),PortRef(cmdid,"reference")),
            Connection(measurement,PortRef(cmdid,"measurement")),
            Connection(PortRef(biasid,"value"),PortRef(cmdid,"bias")),
            Connection(PortRef(supply,"value"),PortRef(cmdid,"supply"))])
    end
    rate_nodes=Dict("difference"=>ASTNode(:subtract,["\$command","\$power"],"W",:scalar,1.0,1),
        "value"=>ASTNode(:divide,["difference","\$tau"],"W/s",:scalar,1.0,1))
    ops[rid]=_sem_ast_operator(rid,"G3",:ast,Dict("command"=>W,"power"=>W,"tau"=>sec),"value",Ws,
        rate_nodes,"value",Dict{String,Any}("physical_role"=>"first-order power actuator"))
    eqnodes=Dict("residual"=>ASTNode(:subtract,["\$state_rate","\$computed_rate"],"W/s",:scalar,1.0,1))
    ops[eid]=_sem_ast_operator(eid,"G3",:equation,Dict("state_rate"=>Ws,"computed_rate"=>Ws),
        "residual",Ws,eqnodes,"residual",Dict{String,Any}("state_equation_for"=>qid,"residual_scale"=>P/tau))
    append!(edges,[Connection(PortRef(cmdid,"value"),PortRef(rid,"command")),
        Connection(PortRef(qid,"value"),PortRef(rid,"power")),Connection(PortRef(tid,"value"),PortRef(rid,"tau")),
        Connection(PortRef(qid,"rate"),PortRef(eid,"state_rate")),Connection(PortRef(rid,"value"),PortRef(eid,"computed_rate"))])
    lossparam="semantic_parameter_$(_sem_safe_id(loss_id))_source_power_W"
    haskey(ops,lossparam) || throw(ArgumentError("conversion-loss input missing"))
    lossnodes=Dict("value"=>ASTNode(:subtract,["\$supply","\$delivered"],"W",:scalar,1.0,1))
    ops[lossparam]=_sem_ast_operator(lossparam,"G3",:ast,Dict("supply"=>W,"delivered"=>W),"value",W,
        lossnodes,"value",Dict{String,Any}("physical_role"=>"input minus effective heating",
            "semantic_dynamic_binding"=>true))
    append!(edges,[Connection(PortRef(supply,"value"),PortRef(lossparam,"supply")),
        Connection(PortRef(qid,"value"),PortRef(lossparam,"delivered"))])
    child=Candidate(parent.id,parent.name,parent.format_version,ops,edges,
        String(get(spec,"parent_id","")),stage==1 ? "G3 insert bounded power actuator" : stage==2 ? "G3 connect thermal feedback to bounded power actuator" : "G3 insert finite-response temperature measurement into bounded power feedback")
    validate_candidate!(child)
    plan=build_execution_plan(child)
    plan.state_index.unknown_count==length(plan.equation_ids) || throw(DimensionMismatch("power actuator adds unmatched equation/state"))
    rows=Dict(id=>row for (row,id) in enumerate(plan.equation_ids))
    for entry in values(compilation.source_map["stores"])
        entry["residual_row"]=rows[String(entry["residual_equation"])]
    end
    for entry in values(compilation.source_map["processes"])
        entry["residual_rows"]=Dict(k=>rows[String(eq)] for (k,eq) in entry["residual_equations"])
    end
    compilation.source_map["processes"][loss_id]["dynamic_power_input"]="$(lossparam).value"
    compilation.report["power_actuator"]=Dict{String,Any}("stage"=>stage,"matched_process"=>match.process_id,
        "store_id"=>match.store_id,"loss_process"=>loss_id,"state_operator"=>qid,"rate_operator"=>rid,
        "command_operator"=>cmdid,"input_power_W"=>P,"max_effective_power_W"=>qmax,
        "initial_effective_power_W"=>initial,"initial_command_W"=>command,"time_constant_s"=>tau,
        "max_slew_W_s"=>qmax/tau,"resource_limit_J"=>P*dt*steps,"dt_s"=>dt,"steps"=>steps,
        "temperature_reference_K"=>T0,"feedback_gain_fraction"=>0.05,
        "control_state_is_energy_inventory"=>false,"loss_input_binding"=>"$(lossparam).value")
    if stage==3
        compilation.report["power_actuator"]["sensor_state_operator"]="semantic_power_sensor_temperature"
        compilation.report["power_actuator"]["sensor_energy_accounting"]="sensor/control operation is assumed covered by the already charged conversion and unused-input loss P minus delivered power; no extra input or free energy credited; allocation and real hardware cost remain unknown"
        compilation.report["power_actuator"]["sensor_time_constant_s"]=tau
    end
    compilation.report["g3_scope"]="bounded power actuator and optional thermal feedback; assumed conversion model"
    SemanticCompilation(compilation.model,child,compilation.source_map,compilation.report)
end

"""Validate explicitly declared conversion and numerical time-scale contracts.

These checks apply only to declarations present in the physical task. They do
not establish hardware validity or infer an unknown signal bandwidth.
"""
function semantic_control_contracts(model::SemanticModel;dt=nothing)
    task=model.physical_task;result=Dict{String,Any}[]
    function scalar_parameter(id,unit)
        haskey(model.parameters,id) || throw(ArgumentError("control contract references missing parameter $id"))
        p=model.parameters[id]
        p.value isa Real || throw(ArgumentError("control contract parameter $id must be scalar"))
        target=parse_si_unit(unit)
        unit_compatible(p.type.physical.unit,target) || throw(DimensionMismatch("control contract parameter $id has wrong unit"))
        Float64(p.value)*unit_conversion_factor(p.type.physical.unit,target)
    end
    conversions=get(task,"conversion_constraints",Any[])
    conversions isa AbstractVector || throw(ArgumentError("conversion_constraints must be an array"))
    for entry in conversions
        entry isa AbstractDict || throw(ArgumentError("conversion constraint must be a table"))
        eta_id=String(entry["efficiency_parameter"]);ratio_id=String(entry["loss_ratio_parameter"])
        eta=scalar_parameter(eta_id,"1");ratio=scalar_parameter(ratio_id,"1")
        0<eta<=1 && ratio>=0 && abs(eta*(1+ratio)-1)<=1e-9 || throw(ArgumentError("declared conversion efficiency and loss ratio disagree"))
        push!(result,Dict("kind"=>"conversion_efficiency","efficiency_parameter"=>eta_id,"loss_ratio_parameter"=>ratio_id,"status"=>"satisfied"))
    end
    limits=get(task,"time_step_constraints",Any[])
    limits isa AbstractVector || throw(ArgumentError("time_step_constraints must be an array"))
    for entry in limits
        entry isa AbstractDict || throw(ArgumentError("time-step constraint must be a table"))
        id=String(entry["time_constant_parameter"]);tau=scalar_parameter(id,"s")
        fraction=Float64(entry["maximum_step_fraction"])
        isfinite(tau) && tau>0 && isfinite(fraction) && 0<fraction<=1 || throw(ArgumentError("invalid time-scale contract"))
        if dt!==nothing
            isfinite(dt) && 0<dt<=fraction*tau || throw(ArgumentError("time step exceeds declared fraction of $id"))
        end
        push!(result,Dict("kind"=>"time_step_over_time_constant","parameter"=>id,"time_constant_s"=>tau,
            "maximum_step_s"=>fraction*tau,"status"=>(dt===nothing ? "not_yet_evaluated" : "satisfied")))
    end
    delays=get(task,"delay_approximation_constraints",Any[])
    delays isa AbstractVector || throw(ArgumentError("delay_approximation_constraints must be an array"))
    for entry in delays
        entry isa AbstractDict || throw(ArgumentError("delay approximation constraint must be a table"))
        lag_id=String(entry["lag_time_parameter"]);signal_id=String(entry["assumed_signal_angular_time_parameter"])
        lag=scalar_parameter(lag_id,"s");signal_time=scalar_parameter(signal_id,"s")
        max_ratio=Float64(entry["maximum_omega_tau"])
        isfinite(lag) && lag>0 && isfinite(signal_time) && signal_time>0 &&
            isfinite(max_ratio) && 0<max_ratio<1 || throw(ArgumentError("invalid delay approximation time-scale contract"))
        ratio=lag/signal_time
        ratio<=max_ratio || throw(ArgumentError("declared signal time scale violates first-order delay approximation contract"))
        push!(result,Dict("kind"=>"first_order_lag_delay_approximation","lag_parameter"=>lag_id,
            "assumed_signal_angular_time_parameter"=>signal_id,"assumed_omega_tau"=>ratio,
            "maximum_omega_tau"=>max_ratio,"status"=>"declared_assumption_satisfied_signal_and_hardware_unverified"))
    end
    result
end
