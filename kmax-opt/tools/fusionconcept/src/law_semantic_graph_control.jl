function _sem_graph_rewire_and_delay!(candidate::Candidate,spec::AbstractDict)
    source=_sem_graph_ref(String(get(spec,"sensor_source","")),"semantic G3 sensor_source")
    sensor_operator=candidate.operators[source.operator]
    haskey(sensor_operator.outputs,source.port) || throw(KeyError("semantic G3 sensor source is absent"))
    _compatible(sensor_operator.outputs[source.port].type,TypeSpec("K",:scalar)) ||
        throw(DimensionMismatch("semantic G3 measurement source must be a global scalar kelvin port"))
    direct=filter(match->match.source==source && match.position==:controller_measurement,
        part05_topology_control_matches(candidate))
    length(direct)<=1 || throw(ArgumentError("semantic G3 source matches multiple PI measurement groups"))
    if isempty(direct)
        rewire=filter(match->match.new_source==source,part05_control_rule_matches(candidate))
        length(rewire)==1 || throw(ArgumentError("semantic G3 measurement source must uniquely match one connected PI measurement group"))
        candidate=part05_apply_control_rule(candidate,only(rewire);child_id="semantic_g3_measurement_rewired")
    end
    order=Int(get(spec,"delay_order",0))
    order in (0,2) || throw(ArgumentError("this bounded Phase 05 sensor approximation supports delay_order 0 or 2"))
    selected=filter(match->match.source==source && match.position==:controller_measurement,
        part05_topology_control_matches(candidate))
    length(selected)==1 || throw(ArgumentError("semantic G3 measurement source is not uniquely connected to the PI controller"))
    if order==0
        return Dict{String,Any}(
            "measurement_source"=>"$(source.operator).$(source.port)",
            "delay_approximation"=>"zero delay; direct typed measurement connection",
            "order"=>0,"effective_mean_delay_s"=>0.0,"per_stage_time_constant_s"=>0.0,
            "frequency_response_band"=>Dict{String,Any}(),"lag_states"=>Any[],
            "source_change"=>"none; the declared measurement source remains connected"),candidate
    end
    effective_delay=Float64(get(spec,"effective_delay_s",NaN))
    isfinite(effective_delay) && effective_delay>0 || throw(ArgumentError("semantic G3 effective delay must be positive and finite"))
    tau=effective_delay/order
    omega_tau_max=Float64(get(spec,"omega_tau_max",0.5))
    max_transfer_error=Float64(get(spec,"max_transfer_error",0.061))
    isfinite(omega_tau_max) && 0<omega_tau_max<=0.5 ||
        throw(ArgumentError("semantic G3 approximation band must satisfy 0 < omega*effective_delay <= 0.5"))
    isfinite(max_transfer_error) && 0<max_transfer_error<=0.061 ||
        throw(ArgumentError("semantic G3 declared transfer-error bound must lie in (0,0.061]"))
    initial_source=PortRef(source.operator,source.port)
    first_matches=filter(match->match.source==initial_source && match.position==:controller_measurement,
        part05_topology_control_matches(candidate))
    length(first_matches)==1 || throw(ArgumentError("G3 first lag stage does not match the connected measurement source"))
    candidate=part05_topology_apply_control(candidate,only(first_matches);
        child_id="semantic_g3_sensor_lag_1",choice_time_constant_s=tau)
    first_states=[op for op in values(candidate.operators) if op.kind==:state &&
        get(op.metadata,"control_state_role","")=="filtered_temperature"]
    length(first_states)==1 || throw(ArgumentError("G3 first lag stage did not produce one temperature state"))
    first_ref=PortRef(only(first_states).id,"value")
    second_matches=filter(match->match.source==first_ref && match.position==:controller_measurement,
        part05_topology_control_matches(candidate))
    length(second_matches)==1 || throw(ArgumentError("G3 second lag stage does not match the first lag state"))
    candidate=part05_topology_apply_control(candidate,only(second_matches);
        child_id="semantic_g3_sensor_lag_2",choice_time_constant_s=tau)
    filter_states=sort!([op for op in values(candidate.operators) if op.kind==:state &&
        get(op.metadata,"control_state_role","")=="filtered_temperature"];by=op->op.id)
    length(filter_states)==2 || throw(ArgumentError("G3 delay chain did not produce exactly two serial filter states"))
    traces=Dict{String,Any}[]
    for state in filter_states
        rate_targets=[edge.target for edge in candidate.connections if edge.source==PortRef(state.id,"rate")]
        length(rate_targets)==1 || throw(ArgumentError("sensor lag state $(state.id) has no unique balance equation"))
        equation=candidate.operators[only(rate_targets).operator]
        push!(traces,Dict("state_operator"=>state.id,"initial_delayed_temperature_K"=>Float64(state.outputs["value"].value),
            "time_constant_s"=>tau,"balance_equation"=>equation.id))
    end
    Dict{String,Any}(
        "measurement_source"=>"$(source.operator).$(source.port)","delay_approximation"=>"two cascaded first-order lag states (Erlang-2); not an exact pure delay",
        "order"=>order,"effective_mean_delay_s"=>effective_delay,"per_stage_time_constant_s"=>tau,
        "frequency_response_band"=>Dict("omega_times_effective_delay_max"=>omega_tau_max,
            "maximum_complex_transfer_error_bound"=>max_transfer_error,
            "comparison"=>"| (1+i*omega*effective_delay/2)^(-2) - exp(-i*omega*effective_delay) |"),
        "lag_states"=>traces,"source_change"=>"the declared typed measurement is preserved and the serial lag chain is inserted before both PI measurement consumers"),
        candidate
end

function _sem_graph_apply_controller_parameters!(candidate::Candidate,spec::AbstractDict)
    isempty(spec) && return Dict{String,Any}("status"=>"inherited_from_base_configuration")
    finite_values=Dict{String,Float64}()
    for key in ("bias_V","lower_V","upper_V","setpoint_K","drive_start_s","drive_end_s",
                "kp_V_K","ki_V_K_s","actuator_tau_s","actuator_slew_V_s")
        haskey(spec,key) && (finite_values[key]=Float64(spec[key]))
    end
    all(isfinite,values(finite_values)) || throw(ArgumentError("semantic G3 controller parameters must be finite"))
    lower=get(finite_values,"lower_V",NaN); upper=get(finite_values,"upper_V",NaN)
    isfinite(lower) && isfinite(upper) && 0<=lower<upper ||
        throw(ArgumentError("semantic G3 controller voltage bounds must satisfy 0 <= lower < upper"))
    get(finite_values,"setpoint_K",1.0)>0 || throw(ArgumentError("semantic G3 temperature setpoint must be positive"))
    get(finite_values,"drive_start_s",0.0)>=0 || throw(ArgumentError("semantic G3 drive start must be nonnegative"))
    get(finite_values,"drive_end_s",Inf)>get(finite_values,"drive_start_s",0.0) ||
        throw(ArgumentError("semantic G3 drive end must be after its start"))
    get(finite_values,"kp_V_K",0.0)>=0 && get(finite_values,"ki_V_K_s",0.0)>=0 ||
        throw(ArgumentError("semantic G3 PI gains must be nonnegative"))
    get(finite_values,"actuator_tau_s",1.0)>0 && get(finite_values,"actuator_slew_V_s",1.0)>0 ||
        throw(ArgumentError("semantic G3 actuator time constant and slew limit must be positive"))
    groups=((:controller_command,("bias_V","lower_V","upper_V","setpoint_K","drive_start_s","drive_end_s","kp_V_K","ki_V_K_s")),
            (:controller_integral_rate,("bias_V","lower_V","upper_V","setpoint_K","drive_start_s","drive_end_s","kp_V_K","ki_V_K_s")),
            (:actuator_rate,("lower_V","upper_V","actuator_tau_s","actuator_slew_V_s")))
    selected=String[]
    for (formula,keys) in groups
        operators=operators_using_primitive(candidate,formula)
        length(operators)==1 || throw(ArgumentError("semantic G3 controller requires one active $formula operator"))
        operator=only(operators)
        metadata=copy(operator.metadata)
        for key in keys
            haskey(metadata,key) || throw(ArgumentError("G3 $formula operator $(operator.id) lacks parameter $key"))
            haskey(finite_values,key) && (metadata[key]=finite_values[key])
        end
        candidate.operators[operator.id]=copy_graph_operator(operator;metadata)
        push!(selected,operator.id)
    end
    Dict{String,Any}("status"=>"selected_and_updated_shared_controller_operators",
        "selected_operators"=>selected,"effective_parameters"=>finite_values,
        "inherited_parameters"=>"base configuration values for omitted fields")
end

function _sem_graph_add_driver_resource!(candidate::Candidate,spec::AbstractDict)
    tau=Float64(get(spec,"power_release_time_s",NaN))
    initial_energy=Float64(get(spec,"initial_energy_J",NaN))
    efficiency=Float64(get(spec,"conversion_efficiency",NaN))
    voltage_max=Float64(get(spec,"maximum_voltage_V",NaN))
    all(isfinite,(tau,initial_energy,efficiency,voltage_max)) && tau>0 && initial_energy>0 &&
        0<efficiency<=1 && voltage_max>0 || throw(ArgumentError("driver resource settings must be finite, positive and physically bounded"))
    circuit_ops=operators_using_primitive(candidate,:em_circuit_rl)
    length(circuit_ops)==1 || throw(ArgumentError("driver resource limiter requires one active shared RL circuit equation"))
    circuit=circuit_ops |> only
    circuit_voltage=connected_source(candidate,PortRef(circuit.id,"voltage"))
    circuit_current=connected_source(candidate,PortRef(circuit.id,"current"))
    voltage_state=candidate.operators[circuit_voltage.operator]
    current_state=candidate.operators[circuit_current.operator]
    voltage_state.kind==:state && circuit_voltage.port=="value" || throw(ArgumentError("RL source voltage must be a typed state value"))
    current_state.kind==:state && circuit_current.port=="value" || throw(ArgumentError("RL source current must be a typed state value"))
    actuator_rates=operators_using_primitive(candidate,:actuator_rate)
    length(actuator_rates)==1 || throw(ArgumentError("driver resource limiter requires one connected rate-limited actuator"))
    actuator_rate=only(actuator_rates)
    actuator_balance_targets=[edge.target for edge in candidate.connections
        if edge.source==PortRef(voltage_state.id,"rate") && candidate.operators[edge.target.operator].kind==:equation]
    length(actuator_balance_targets)==1 || throw(ArgumentError("rate-limited actuator state must have one balance equation"))
    actuator_balance=candidate.operators[only(actuator_balance_targets).operator]
    raw_initial=Float64(voltage_state.outputs["value"].value)
    current_initial=Float64(current_state.outputs["value"].value)
    actual_cap=efficiency*initial_energy/(tau*abs(current_initial))
    actual_initial=sign(raw_initial)*min(abs(raw_initial),voltage_max,actual_cap)
    time_ops=[op for op in values(candidate.operators) if op.kind==:time && haskey(op.outputs,"value")]
    length(time_ops)==1 || throw(ArgumentError("driver resource limiter requires the shared solver time port"))
    time_ref=PortRef(only(time_ops).id,"value")

    raw_id="actuator_internal_voltage"
    resource_id="driver_energy_reserve"
    parameters_id="driver_resource_parameters"
    limiter_id="driver_resource_limited_voltage"
    limiter_balance_id="driver_resource_voltage_balance"
    rate_id="driver_resource_rate"
    reserve_balance_id="driver_resource_energy_balance"
    ids=(raw_id,resource_id,parameters_id,limiter_id,limiter_balance_id,rate_id,reserve_balance_id)
    any(id->haskey(candidate.operators,id),ids) && throw(ArgumentError("driver resource operator ids collide with the base typed graph"))
    vtype=TypeSpec("V",:scalar); vdot=TypeSpec("V/s",:scalar)
    jtype=TypeSpec("J",:scalar); ptype=TypeSpec("W",:scalar)
    stype=TypeSpec("s",:scalar); one=TypeSpec("1",:scalar)
    raw_outputs=Dict("value"=>PortSpec(vtype,raw_initial),"rate"=>PortSpec(vdot,0.0))
    raw_meta=copy(voltage_state.metadata); raw_meta["state_role"]="differential"
    raw_meta["control_state_role"]="actuator_pre_resource_state"
    candidate.operators[raw_id]=HyperOperator(raw_id,"G3",:state,Dict{String,TypeSpec}(),raw_outputs,
        Dict{String,ASTNode}(),"",raw_meta)
    actual_outputs=Dict("value"=>PortSpec(vtype,actual_initial))
    actual_meta=copy(voltage_state.metadata); actual_meta["state_role"]="algebraic"
    actual_meta["physical_domain"]="nonnegative"
    candidate.operators[voltage_state.id]=copy_graph_operator(voltage_state;outputs=actual_outputs,metadata=actual_meta)
    reserve_meta=Dict{String,Any}("state_role"=>"differential","physical_domain"=>"nonnegative",
        "lower_bound"=>0.0,"reference_scale"=>initial_energy,"control_state_role"=>"finite_driver_energy_reserve",
        "driver_resource_account"=>Dict{String,Any}("rate_operator"=>rate_id,
            "limiter_operator"=>limiter_id,"draw_trace"=>"root.driver_resource_draw_W",
            "useful_power_trace"=>"root.useful_circuit_power_W","loss_trace"=>"root.driver_conversion_loss_W",
            "limited_trace"=>"root.resource_limit_active","relative_balance_tolerance"=>1e-2))
    candidate.operators[resource_id]=HyperOperator(resource_id,"G3",:state,Dict{String,TypeSpec}(),
        Dict("value"=>PortSpec(jtype,initial_energy),"rate"=>PortSpec(ptype,0.0)),
        Dict{String,ASTNode}(),"",reserve_meta)
    params=HyperOperator(parameters_id,"G3",:input_data,Dict{String,TypeSpec}(),
        Dict("power_release_time"=>PortSpec(stype,tau),"efficiency"=>PortSpec(one,efficiency),
             "maximum_voltage"=>PortSpec(vtype,voltage_max)),Dict{String,ASTNode}(),"",
        Dict{String,Any}("physical_role"=>"finite driver reserve power-withdrawal parameters",
            "power_release_time_s"=>tau,"conversion_efficiency"=>efficiency,
            "auxiliary_draw_W"=>0.0,"resource_limiter_rule"=>"useful power <= efficiency * reserve / release time"))
    candidate.operators[parameters_id]=params
    limiter_inputs=Dict("actuator"=>vtype,"reserve"=>jtype,"current"=>TypeSpec("A",:scalar),
        "release_time"=>stype,"efficiency"=>one,"maximum_voltage"=>vtype)
    limiter=HyperOperator(limiter_id,"G3",:ast,limiter_inputs,
        Dict("value"=>PortSpec(vtype,nothing)),
        Dict("root"=>ASTNode(:resource_limited_voltage,["\$actuator","\$reserve","\$current",
            "\$release_time","\$efficiency","\$maximum_voltage"],"V",:scalar,1.0)),
        "root",Dict{String,Any}("physical_role"=>"finite driver-resource voltage limiter",
            "release_time_s"=>tau,"conversion_efficiency"=>efficiency,
            "resource_model"=>"P_useful,max=eta*E/tau; actual voltage is clipped by this power budget and the declared actuator maximum"))
    candidate.operators[limiter_id]=limiter
    rate_inputs=Dict("voltage"=>vtype,"current"=>TypeSpec("A",:scalar),"efficiency"=>one,"reserve"=>jtype)
    rate_op=HyperOperator(rate_id,"G3",:ast,rate_inputs,
        Dict("value"=>PortSpec(ptype,nothing)),
        Dict("root"=>ASTNode(:driver_resource_rate,["\$voltage","\$current","\$efficiency","\$reserve"],"W",:scalar,1.0)),
        "root",Dict{String,Any}("physical_role"=>"driver reserve withdrawal and conversion-loss rate",
            "resource_equation"=>"dE/dt=-abs(V_actual*I)/eta",
            "conversion_loss_equation"=>"P_loss=abs(V_actual*I)*(1/eta-1)","auxiliary_draw_W"=>0.0))
    candidate.operators[rate_id]=rate_op
    limit_residual=HyperOperator(limiter_balance_id,"G3",:equation,
        Dict("actual"=>vtype,"computed"=>vtype),Dict("residual"=>PortSpec(vtype,nothing)),
        Dict("root"=>ASTNode(:subtract,["\$actual","\$computed"],"V",:scalar,1.0)),"root",
        Dict{String,Any}("residual_scale"=>max(voltage_max,1.0),"state_equation_for"=>voltage_state.id,
            "physical_role"=>"resource-limited actual actuator output"))
    candidate.operators[limiter_balance_id]=limit_residual
    reserve_residual=HyperOperator(reserve_balance_id,"G3",:equation,
        Dict("rate"=>ptype,"computed_rate"=>ptype),Dict("residual"=>PortSpec(ptype,nothing)),
        Dict("root"=>ASTNode(:subtract,["\$rate","\$computed_rate"],"W",:scalar,1.0)),"root",
        Dict{String,Any}("residual_scale"=>max(initial_energy/tau,1e-12),"state_equation_for"=>resource_id,
            "physical_role"=>"dynamic finite driver-energy reserve balance"))
    candidate.operators[reserve_balance_id]=reserve_residual

    command_edges=Connection[]
    raw_rate_ref=PortRef(raw_id,"rate"); raw_value_ref=PortRef(raw_id,"value")
    for edge in candidate.connections
        if edge.target==PortRef(actuator_rate.id,"actuator")
            push!(command_edges,Connection(raw_value_ref,edge.target))
        elseif edge.target==PortRef(actuator_balance.id,"rate")
            push!(command_edges,Connection(raw_rate_ref,edge.target))
        else
            push!(command_edges,edge)
        end
    end
    append!(command_edges,[
        Connection(raw_value_ref,PortRef(limiter_id,"actuator")),
        Connection(PortRef(resource_id,"value"),PortRef(limiter_id,"reserve")),
        Connection(circuit_current,PortRef(limiter_id,"current")),
        Connection(PortRef(parameters_id,"power_release_time"),PortRef(limiter_id,"release_time")),
        Connection(PortRef(parameters_id,"efficiency"),PortRef(limiter_id,"efficiency")),
        Connection(PortRef(parameters_id,"maximum_voltage"),PortRef(limiter_id,"maximum_voltage")),
        Connection(PortRef(resource_id,"value"),PortRef(rate_id,"reserve")),
        Connection(circuit_current,PortRef(rate_id,"current")),
        Connection(circuit_voltage,PortRef(rate_id,"voltage")),
        Connection(PortRef(parameters_id,"efficiency"),PortRef(rate_id,"efficiency")),
        Connection(time_ref,PortRef(limiter_id,"time")),
        Connection(circuit_voltage,PortRef(limiter_balance_id,"actual")),
        Connection(PortRef(limiter_id,"value"),PortRef(limiter_balance_id,"computed")),
        Connection(PortRef(resource_id,"rate"),PortRef(reserve_balance_id,"rate")),
        Connection(PortRef(rate_id,"value"),PortRef(reserve_balance_id,"computed_rate"))])
    # Time is retained as a typed input for eligibility and traceability; the
    # release-time cap itself is state based and independent of run-window size.
    limiter_inputs=copy(limiter.inputs); limiter_inputs["time"]=TypeSpec("s",:scalar)
    candidate.operators[limiter_id]=copy_graph_operator(limiter;inputs=limiter_inputs)
    candidate=Candidate(candidate.id,candidate.name,candidate.format_version,
        candidate.operators,command_edges,candidate.parent_id,candidate.edit_description)
    Dict{String,Any}("resource_state"=>resource_id,"actual_output_state"=>voltage_state.id,
        "internal_actuator_state"=>raw_id,"release_time_s"=>tau,"initial_energy_J"=>initial_energy,
        "conversion_efficiency"=>efficiency,"initial_actual_voltage_V"=>actual_initial,
        "initial_resource_power_cap_W"=>initial_energy/tau,
        "initial_useful_power_cap_W"=>efficiency*initial_energy/tau,
        "resource_limiter_active_at_start"=>(abs(actual_initial-raw_initial)>64eps(max(abs(raw_initial),1.0))),
        "auxiliary_draw_W"=>0.0,"resource_depletion_policy"=>"nonnegative state with an energy-proportional useful-power cap; near-zero reserve drives actual voltage to zero",
        "accounting"=>"Part04 retains actual controlled_voltage*coil_current as circuit boundary input; this resource ledger separately integrates input/efficiency and conversion loss"),
        candidate
end
