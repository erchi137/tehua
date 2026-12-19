const _NATIVE_INTRINSIC_EXACT_FORMULAS=Set((:temperature_sensor,:controller_command,
    :controller_integral_rate,:actuator_rate,:em_lorentz_force,:em_current_continuity,
    :em_circuit_rl,:em_joule_heat))
const _NATIVE_INTRINSIC_MODEL_FORMULAS=Set((:matter_pressure,:matter_electron_ion_exchange,
    :fusion_dt_rate,:em_field_biot_savart,:em_flux_linkage,:em_electric_field,
    :bounded_inventory_flow,:thermal_reservoir_power,:material_enthalpy_transfer,
    :periodic_voltage_pulse,:momentum_reservoir_force))

function _native_applicability_value_matches(a,b)
    if a isa Real && b isa Real
        return isfinite(a) && isfinite(b) && isapprox(Float64(a),Float64(b);rtol=1e-9,atol=1e-300)
    end
    if a isa AbstractArray && b isa AbstractArray && size(a)==size(b)
        return all(_native_applicability_value_matches(x,y) for (x,y) in zip(a,b))
    end
    false
end

"""Replay actual accepted states once to observe numeric kernel domains.

No candidate metadata is fabricated and no new solve or admission guard is
introduced. All residuals and the targeted actual operator values must match the
provided samples before observations can inform the common evaluator.
"""
function _native_builtin_domain_observations(candidate::Candidate,samples,targets)
    records=Dict{Tuple{String,String},Vector{Any}}(key=>Any[] for key in targets)
    isempty(targets) && return records
    plan=build_execution_plan(candidate)
    for sample in samples
        replay=with_evaluation_inputs(candidate,sample) do
            assemble_residual(candidate,sample.ydot,sample.y,sample.time;
                plan,observe_builtin_domains=true)
        end
        _native_applicability_value_matches(sample.residual,replay.residual) ||
            throw(ArgumentError("actual residual differs during applicability replay"))
        for (id,name) in targets
            op=candidate.operators[id]
            actual=op.kind==:equation ? get(sample.equation_traces,id,Dict()) : get(sample.operator_traces,id,Dict())
            observed=op.kind==:equation ? get(replay.equation_traces,id,Dict()) : get(replay.operator_traces,id,Dict())
            haskey(actual,name) && haskey(observed,name) &&
                _native_applicability_value_matches(actual[name],observed[name]) ||
                throw(ArgumentError("actual operator value $id.$name differs during applicability replay"))
            push!(records[(id,name)],get(observed,name*".builtin_domain_observation",nothing))
        end
    end
    records
end

"""Read a direct, typed node input from the actual connected sample."""
function _native_actual_closure_input(candidate::Candidate,sample::Evaluation,op::HyperOperator,node::ASTNode,i::Int,unit::String)
    arg=String(node.args[i]);startswith(arg,"\$") || throw(ArgumentError("closure input is not a direct connected port"))
    _native_actual_connected_input(candidate,sample,op,arg[2:end],unit)
end

function _native_actual_connected_input(candidate::Candidate,sample::Evaluation,op::HyperOperator,port::String,unit::String)
    edge=only(filter(e->e.target.operator==op.id && e.target.port==port,candidate.connections))
    source=candidate.operators[edge.source.operator];sourceport=edge.source.port
    spec=source.outputs[sourceport];targetunit=parse_si_unit(unit)
    unit_compatible(op.inputs[port].physical.unit,targetunit) || throw(ArgumentError("closure input unit differs"))
    value=if source.kind==:input_data
        with_evaluation_inputs(candidate,sample) do
            deepcopy(spec.value)
        end
    elseif source.kind==:state
        block=only(filter(b->b.operator_id==source.id,sample.state_index.blocks))
        if sourceport=="value"
            _state_value_shape(block,view(sample.y,block.value_range))
        elseif sourceport=="rate" && block.rate_range!==nothing
            _state_value_shape(block,view(sample.ydot,block.rate_range))
        else
            throw(ArgumentError("closure state source is not a value or rate"))
        end
    elseif source.kind==:time
        sample.time*unit_conversion_factor(parse_si_unit("s"),spec.type.physical.unit)
    elseif source.kind in (:ast,:equation)
        traces=source.kind==:equation ? sample.equation_traces : sample.operator_traces
        length(source.outputs)==1 && source.root!==nothing || throw(ArgumentError("closure source output is ambiguous"))
        traces[source.id][String(source.root)]
    else
        throw(ArgumentError("unsupported closure input source"))
    end
    value===nothing && throw(ArgumentError("closure input value is absent"))
    factor=unit_conversion_factor(spec.type.physical.unit,targetunit)
    value isa Real ? Float64(value)*factor : Float64.(value).*factor
end

"""Verify an actual selected low-order kernel and retain its model error.

This establishes the declared mathematical task and connected samples, not
that a real device satisfies the model's unmeasured physical assumptions.
"""
function _native_verified_builtin_model(candidate::Candidate,samples,op::HyperOperator,node::ASTNode,name::String,system)
    result=Dict{String,Any}("status"=>"unknown")
    try
        assumptions=String[]
        if node.op in (:matter_pressure,:matter_electron_ion_exchange,:fusion_dt_rate)
            for sample in samples
                trace=op.kind==:equation ? sample.equation_traces[op.id] : sample.operator_traces[op.id]
                actual=Float64.(trace[name]);arg(i,unit)=_native_actual_closure_input(candidate,sample,op,node,i,unit)
                if node.op==:matter_pressure
                    ee=Float64.(arg(1,"J/m^3"));ei=Float64.(arg(2,"J/m^3"))
                    size(ee)==size(ei)==size(actual) && all(>(0),ee) && all(>(0),ei) || error("actual pressure inputs differ")
                    _native_applicability_value_matches(actual,(2/3).*(ee.+ei)) || error("actual ideal pressure differs")
                    get(trace,name*".equation_of_state","")=="classical fully-ionized monatomic ideal gas, gamma=5/3" || error("actual pressure model is not declared")
                elseif node.op==:matter_electron_ion_exchange
                    ne=Float64.(arg(1,"1/m^3"));ni=Float64.(arg(2,"1/m^3"))
                    ee=Float64.(arg(3,"J/m^3"));ei=Float64.(arg(4,"J/m^3"));coefficient=arg(5,"W/(m^3 K)")
                    size(ne)==size(ni)==size(ee)==size(ei)==size(actual) || error("actual temperature-exchange shapes differ")
                    all(>(0),ne) && all(>(0),ni) && all(>(0),ee) && all(>(0),ei) || error("actual temperature-exchange domain differs")
                    k=coefficient isa Real ? fill(Float64(coefficient),size(ne)) : Float64.(coefficient)
                    size(k)==size(ne) && all(isfinite,k) && all(>=(0),k) || error("actual exchange coefficient differs")
                    te=ee./(1.5.*ne.*LAW_MATTER_KB);ti=ei./(1.5.*ni.*LAW_MATTER_KB)
                    expected=k.*(ti.-te)
                    _native_applicability_value_matches(actual,expected) &&
                        _native_applicability_value_matches(Float64.(trace[name*".exchange_to_ion_W_m3"]),-expected) ||
                        error("actual electron/ion exchange is not equal and opposite")
                else
                    nd=Float64.(arg(1,"1/m^3"));nt=Float64.(arg(2,"1/m^3"))
                    ee=Float64.(arg(3,"J/m^3"));ne=Float64.(arg(4,"1/m^3"))
                    size(nd)==size(nt)==size(ee)==size(ne)==size(actual) || error("actual reaction input shapes differ")
                    all(>=(0),nd) && all(>=(0),nt) && all(>(0),ee) && all(>(0),ne) || error("actual reaction input domain differs")
                    temperature=if length(node.args) in (6,7)
                        ei=Float64.(arg(length(node.args)-1,"J/m^3"));ni=Float64.(arg(length(node.args),"1/m^3"))
                        size(ei)==size(ni)==size(nd) && all(>(0),ei) && all(>(0),ni) || error("actual ion reaction temperature is invalid")
                        ei./(1.5.*ni.*_LAW_BOLTZMANN_J_K)
                    else
                        ee./(1.5.*ne.*_LAW_BOLTZMANN_J_K)
                    end
                    expected=nd.*nt.*dt_bosch_hale_reactivity_m3_s.(temperature)
                    _native_applicability_value_matches(actual,expected) &&
                        _native_applicability_value_matches(Float64.(trace[name*".reaction_temperature_K"]),temperature) ||
                        error("actual D-T temperature or event rate differs")
                    desc=get(trace,name*".reaction_assumptions",nothing)
                    assumption(key)=desc isa AbstractDict ? get(desc,key,"") :
                        desc isa NamedTuple ? get(desc,Symbol(key),"") : ""
                    occursin("Maxwellian",String(assumption("temperature_closure"))) &&
                        occursin("Bosch-Hale",String(assumption("rate_model"))) || error("actual reaction model assumption is missing")
                end
            end
            if node.op==:matter_pressure
                push!(assumptions,"classical fully ionized monatomic ideal-gas pressure; real equation-of-state discrepancy is unquantified")
            elseif node.op==:matter_electron_ion_exchange
                push!(assumptions,"declared linear electron-ion temperature exchange coefficient; model and parameter errors are unquantified")
            else
                push!(assumptions,"Bosch-Hale D-T Maxwellian fit within its actual 0.2–100 keV domain; non-Maxwellian discrepancy is unquantified")
            end
        elseif node.op in (:bounded_inventory_flow,:thermal_reservoir_power,
                           :material_enthalpy_transfer,:periodic_voltage_pulse,:momentum_reservoir_force)
            # Check the selected mathematical law at the actual connected
            # samples. These checks do not imply calibrated hardware, missing
            # material/energy channels, or a complete system account.
            for sample in samples
                trace=op.kind==:equation ? sample.equation_traces[op.id] : sample.operator_traces[op.id]
                actual=trace[name];arg(i,unit)=_native_actual_closure_input(candidate,sample,op,node,i,unit)
                if node.op==:bounded_inventory_flow
                    inventory=Float64.(vec(arg(1,"1/m^3")));reaction=Float64.(vec(arg(2,"1/(m^3 s)")))
                    target=Float64.(get(op.metadata,"target_density_m3",Float64[]))
                    tau=Float64(get(op.metadata,"response_time_s",NaN));cap=Float64(get(op.metadata,"maximum_rate_m3_s",NaN))
                    mode=String(get(op.metadata,"mode",""))
                    length(inventory)==length(reaction)==length(target) && all(isfinite,inventory) && all(>=(0),inventory) &&
                        all(isfinite,reaction) && all(>=(0),reaction) && all(isfinite,target) && all(>=(0),target) &&
                        isfinite(tau) && tau>0 && isfinite(cap) && cap>0 && mode in ("feed","ash") || error("bounded flow inputs differ")
                    correction=mode=="feed" ? (target.-inventory)./tau : (inventory.-target)./tau
                    expected=clamp.(reaction.+correction,0.0,cap)
                    _native_applicability_value_matches(actual,expected) || error("bounded inventory-flow formula differs")
                elseif node.op==:thermal_reservoir_power
                    energy=Float64.(vec(arg(1,"J/m^3")));target=Float64.(get(op.metadata,"target_energy_density_J_m3",Float64[]))
                    feedforward=Float64.(get(op.metadata,"feedforward_power_density_W_m3",zeros(length(energy))))
                    tau=Float64(get(op.metadata,"response_time_s",NaN));cap=Float64(get(op.metadata,"maximum_abs_power_density_W_m3",NaN))
                    length(energy)==length(target)==length(feedforward) && all(isfinite,energy) && all(>(0),energy) &&
                        all(isfinite,target) && all(>(0),target) && all(isfinite,feedforward) && isfinite(tau) && tau>0 &&
                        isfinite(cap) && cap>0 || error("thermal reservoir inputs differ")
                    expected=clamp.((target.-energy)./tau.+feedforward,-cap,cap)
                    _native_applicability_value_matches(actual,expected) || error("thermal reservoir formula differs")
                elseif node.op==:material_enthalpy_transfer
                    flows=[Float64.(vec(arg(i,"1/(m^3 s)"))) for i in 1:5]
                    energy=Float64.(vec(arg(6,"J/m^3")));density=Float64.(vec(arg(7,"1/m^3")))
                    temperature=Float64(get(op.metadata,"feed_temperature_K",NaN));n=length(energy)
                    all(x->length(x)==n && all(isfinite,x) && all(>=(0),x),flows) && length(density)==n &&
                        all(isfinite,energy) && all(>(0),energy) && all(isfinite,density) && all(>(0),density) &&
                        isfinite(temperature) && temperature>=0 || error("ion material-transfer inputs differ")
                    incoming=(1.5*_LAW_BOLTZMANN_J_K*temperature).*(flows[1].+flows[2])
                    outgoing=(energy./density).*(flows[3].+flows[4].+flows[5])
                    _native_applicability_value_matches(actual,incoming.-outgoing) &&
                        _native_applicability_value_matches(trace[name*".feed_enthalpy_power_density_W_m3"],incoming) &&
                        _native_applicability_value_matches(trace[name*".exit_enthalpy_power_density_W_m3"],outgoing) ||
                        error("ion material enthalpy formula or actual components differ")
                elseif node.op==:periodic_voltage_pulse
                    time=Float64(arg(1,"s"));period=Float64(get(op.metadata,"period_s",NaN))
                    origin=Float64(get(op.metadata,"phase_origin_s",NaN));beginning=Float64(get(op.metadata,"start_phase_s",NaN))
                    ending=Float64(get(op.metadata,"end_phase_s",NaN));ramp=Float64(get(op.metadata,"ramp_s",NaN))
                    amplitude=Float64(get(op.metadata,"amplitude_V",NaN))
                    all(isfinite,(time,period,origin,beginning,ending,ramp,amplitude)) && period>0 && beginning>=0 &&
                        ending>beginning && ending<=period && ramp>0 && 2ramp<=ending-beginning || error("periodic pulse parameters differ")
                    phase=mod(time-origin,period)
                    envelope=phase<beginning || phase>=ending ? 0.0 : phase<beginning+ramp ?
                        0.5*(1.0-cos(pi*(phase-beginning)/ramp)) : phase<=ending-ramp ? 1.0 :
                        0.5*(1.0-cos(pi*(ending-phase)/ramp))
                    _native_applicability_value_matches(actual,amplitude*envelope) || error("periodic voltage waveform differs")
                else
                    momentum=Matrix{Float64}(arg(1,"kg/(m^2 s)"));density=Float64.(vec(arg(2,"1/m^3")))
                    target=_coupled_matrix_metadata(get(op.metadata,"target_velocity_m_s",Any[]),"target velocity")
                    feedforward=_coupled_matrix_metadata(get(op.metadata,"feedforward_force_density_N_m3",Any[]),"feedforward force")
                    mass=Float64(get(op.metadata,"ion_mass_kg",NaN));tau=Float64(get(op.metadata,"response_time_s",NaN))
                    cap=Float64(get(op.metadata,"maximum_force_density_N_m3",NaN))
                    size(momentum)==size(target)==size(feedforward)==(3,length(density)) && all(isfinite,momentum) &&
                        all(isfinite,density) && all(>(0),density) && all(isfinite,target) && all(isfinite,feedforward) &&
                        isfinite(mass) && mass>0 && isfinite(tau) && tau>0 && isfinite(cap) && cap>0 || error("momentum controller inputs differ")
                    rho=density.*mass;velocity=momentum./reshape(rho,1,:)
                    raw=feedforward.+(target.-velocity).*reshape(rho./tau,1,:);expected=copy(raw)
                    for cell in axes(raw,2)
                        magnitude=norm(view(raw,:,cell))
                        magnitude>cap && (expected[:,cell].*=cap/magnitude)
                    end
                    _native_applicability_value_matches(actual,expected) &&
                        _native_applicability_value_matches(trace[name*".mechanical_power_density_W_m3"],vec(sum(expected.*velocity;dims=1))) ||
                        error("momentum controller force or mechanical power differs")
                end
            end
            push!(assumptions,node.op==:material_enthalpy_transfer ?
                "declared ion-side feed and outflow enthalpy; electron energy, additional channels and model error remain separate and unknown" :
                "declared parameterized control law and actual limits; actuator calibration and model error remain unknown")
        elseif node.op in (:em_field_biot_savart,:em_flux_linkage,:em_electric_field)
            # Model selection depends on this operator's actual formula and
            # inputs, not on whether a separate system account exists. Energy
            # ownership and field-to-resource links are checked independently.
            for sample in samples
                trace=op.kind==:equation ? sample.equation_traces[op.id] : sample.operator_traces[op.id]
                actual=trace[name]
                if node.op==:em_field_biot_savart
                    coil=Float64.(trace[name*".coil_field_T"]);plasma=Float64.(trace[name*".plasma_self_field_T"])
                    size(coil)==size(plasma) && _native_applicability_value_matches(actual,coil.+plasma) ||
                        error("actual magnetic field components differ")
                    description=get(trace,name*".field_approximation",nothing)
                    boundary=get(trace,name*".field_boundary_model",nothing)
                    description isa AbstractString && !isempty(strip(description)) &&
                        boundary isa AbstractString && !isempty(strip(boundary)) || error("actual field model or boundary is unavailable")
                elseif node.op==:em_flux_linkage
                    values=Float64.(vec(trace[name*".flux_linkage_cell_contributions_Wb"]))
                    value=Float64(actual);all(isfinite,values) && isfinite(value) || error("actual flux contributions are invalid")
                    scale=max(abs(value),sum(abs,values),1e-18)
                    abs(value-sum(values))<=1e-3*scale || error("actual flux differs from its cell contributions")
                    description=get(trace,name*".mutual_field_coupling",nothing)
                    description isa AbstractString && !isempty(strip(description)) || error("actual flux model is unavailable")
                else
                    coil=Float64.(trace[name*".coil_inductive_electric_field_V_m"])
                    plasma=Float64.(trace[name*".plasma_self_inductive_electric_field_V_m"])
                    electrostatic=Float64.(trace[name*".electrostatic_electric_field_V_m"])
                    physical=Float64.(trace[name*".physical_electric_field_V_m"])
                    motion=Float64.(trace[name*".motional_electric_field_V_m"])
                    moving=Float64.(trace[name*".moving_surface_emf_V_m"])
                    size(coil)==size(plasma)==size(electrostatic)==size(physical)==size(motion)==size(moving) &&
                        _native_applicability_value_matches(physical,coil.+plasma.+electrostatic) &&
                        _native_applicability_value_matches(moving,physical.+motion) || error("actual electric-field components differ")
                    frame=String(get(trace,name*".output_frame",""))
                    frame in ("lab","moving_surface") &&
                        _native_applicability_value_matches(actual,frame=="lab" ? physical : moving) || error("actual electric-field frame differs")
                end
            end
            push!(assumptions,"actual declared magnetoquasistatic field, flux or electric model; boundary approximation and model error remain unquantified")
        else
            error("no executable selected-model verification")
        end
        merge!(result,Dict("status"=>"verified_for_declared_model","assumptions"=>assumptions,
            "model_error_uncertainty_status"=>"unknown",
            "scope"=>"actual connected samples and stated numerical model; not empirical closure or device validation"))
    catch err
        result["reason"]=sprint(showerror,err)
    end
    result
end

"""Verify recognized source-defined conditions against every actual sample.

Unrecognized prose remains unknown. These checks recompute the actual selected
formula from connected values; they do not certify unmodeled physics.
"""
function _native_verified_closure_conditions(candidate::Candidate,samples,op::HyperOperator,node::ASTNode,name::String)
    verified=Set{String}()
    node.op in (:em_ohm_residual,:resource_limited_voltage,:driver_resource_rate) || return verified
    try
        validate_candidate!(candidate)
        for sample in samples
            trace=op.kind==:equation ? sample.equation_traces[op.id] : sample.operator_traces[op.id]
            actual=trace[name]
            arg(i,unit)=_native_actual_closure_input(candidate,sample,op,node,i,unit)
            if node.op==:em_ohm_residual
                sigma=vec(arg(1,"S/m"));E=Matrix{Float64}(arg(2,"V/m"));B=Matrix{Float64}(arg(3,"T"))
                u=Matrix{Float64}(arg(4,"m/s"));J=Matrix{Float64}(arg(5,"A/m^2"))
                size(J)==size(E)==size(B)==size(u) && size(J,1)==3 && length(sigma)==size(J,2) || error("Ohm input shapes differ")
                all(isfinite,sigma) && all(>(0),sigma) && all(isfinite,E) && all(isfinite,B) && all(isfinite,u) && all(isfinite,J) || error("Ohm input domain differs")
                expected=similar(J)
                for c in axes(J,2);expected[:,c].=view(J,:,c).-sigma[c].*(view(E,:,c).+cross(view(u,:,c),view(B,:,c)));end
                observed=Matrix{Float64}(actual)
                size(observed)==size(expected) && all(isfinite,observed) || error("Ohm output differs")
                norm(observed-expected,Inf)<=1e-10*max(norm(J,Inf),norm(expected,Inf),1e-12) || error("Ohm formula differs")
            elseif node.op==:resource_limited_voltage
                requested,reserve,current,tau,eta,vmax=(Float64(arg(i,u)) for (i,u) in enumerate(("V","J","A","s","1","V")))
                all(isfinite,(requested,reserve,current,tau,eta,vmax)) && reserve>=0 && tau>0 && 0<eta<=1 && vmax>0 || error("resource limit input domain differs")
                cap=iszero(reserve) ? 0.0 : abs(current)>0 ? eta*reserve/(tau*abs(current)) : vmax
                expected=sign(requested)*min(abs(requested),cap,vmax)
                abs(Float64(actual)-expected)<=1e-10*max(abs(expected),abs(Float64(actual)),1e-12) || error("resource-limited voltage differs")
            else
                voltage,current,eta,reserve=(Float64(arg(i,u)) for (i,u) in enumerate(("V","A","1","J")))
                all(isfinite,(voltage,current,eta,reserve)) && reserve>=0 && 0<eta<=1 || error("driver input domain differs")
                useful=abs(voltage*current);draw=useful/eta;loss=draw-useful
                for (key,expected) in ((name,-draw),(name*".driver_resource_draw_W",draw),
                                       (name*".useful_circuit_power_W",useful),(name*".driver_conversion_loss_W",loss))
                    measured=Float64(trace[key]);abs(measured-expected)<=1e-10*max(abs(measured),abs(expected),1e-12) || error("driver power identity differs")
                end
            end
        end
        if node.op==:em_ohm_residual
            union!(verified,("Cell conductivity, electric field, magnetic field, velocity, and current density use matching spatial domains and typed SI units",
                "The selected residual is J minus sigma times (E plus u cross B)","All field inputs remain finite and conductivity remains positive"))
        elseif node.op==:resource_limited_voltage
            union!(verified,("positive finite release time, efficiency in (0,1], and a nonnegative reserve energy state",
                "limited voltage is no larger than the command, voltage bound, or eta*reserve/(release_time*abs(current))"))
        else
            union!(verified,("reserve draw is abs(actual_voltage*current)/efficiency",
                "conversion loss is retained as draw minus useful circuit power"))
        end
    catch err
        (is_physical_input_error(err) || err isa KeyError) || rethrow()
        # A missing source, non-finite input, failed identity, or malformed
        # candidate is not proof; keep every affected condition unknown.
        empty!(verified)
    end
    verified
end
