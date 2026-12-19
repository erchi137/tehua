"""Declared transient stores outside the primary thermal mesh.

The return leg is one mixed volume. The supply temperature is prescribed
by the heat exchanger. A fixed extraction rate at the cold mass and a fixed
mechanical load on each shaft are independent controls. Optional phase
controls dispatch the installed load, motor and refrigerator on the
measured cycle grid. Motor losses are rejected at the external sink. This model does
not measure secondary fluid residence or validate an off-design turbine.
"""
function service_initial_state(data,services)
    setup=get(data,"service_initialization",nothing)
    setup===nothing && !haskey(data,"service_initialization") && return nothing
    function fields(d,names)
        d isa AbstractDict && Set(keys(d))==Set(names) ||
            throw(ArgumentError("incomplete or unsupported service declaration, expected $names"))
    end
    function value(x;zero_allowed=false)
        FusionConceptStage01.card_number(x) && (zero_allowed ? x>=0 : x>0) ||
            throw(ArgumentError("invalid service inventory or load"))
        Float64(x)
    end
    function window(x,initial)
        x isa AbstractVector && length(x)==2 && value(first(x))<=initial<=value(last(x)) ||
            throw(ArgumentError("service state outside the declared interval"))
        (Float64(first(x)),Float64(last(x)))
    end
    scheduled=haskey(setup,"phase_controls")
    fields(setup,scheduled ? ("loops","cold","phase_controls") : ("loops","cold"))
    haskey(data,"thermal_initialization") && haskey(data,"external_loops") && !haskey(data,"dec_stages") ||
        throw(ArgumentError("service transients require resolved primary stores, external pipes and no unmetered DEC"))
    cold=setup["cold"]
    fields(cold,("heat_capacity_J_K","initial_temperature_K","temperature_limits_K","refrigeration_lift_W"))
    T=value(cold["initial_temperature_K"])
    bounds=window(cold["temperature_limits_K"],T)
    T==services.cold_temperature_K && last(bounds)<services.ambient_temperature_K ||
        throw(ArgumentError("cold initial state differs from winding or outside refrigeration domain"))
    capacity=value(cold["heat_capacity_J_K"])
    lift=value(cold["refrigeration_lift_W"];zero_allowed=true)
    names=Set(get(p,"primary_loop",p["name"]) for p in data["coolant_passages"])
    !isempty(names) || throw(ArgumentError("no primary loop"))
    fields(setup["loops"],names)
    fields(data["external_loops"],names)
    loops=Dict{String,NamedTuple}()
    for name in names
        init=setup["loops"][name]
        fields(init,("return_initial_K","moment_of_inertia_kg_m2","initial_speed_rad_s",
            "speed_limits_rad_s","generator_shaft_load_W"))
        pipe=data["external_loops"][name]["return_pipe"]
        parallel=pipe["parallel_pipes"]
        parallel isa Integer && !(parallel isa Bool) && parallel>0 || throw(ArgumentError("invalid return pipe count"))
        volume=π/4*value(pipe["diameter_m"])^2*value(pipe["length_m"])*parallel
        pipes=filter(p->get(p,"primary_loop",p["name"])==name,data["coolant_passages"])
        inlet=value(first(pipes)["inlet_K"])
        cp=value(first(pipes)["heat_capacity_J_kg_K"])
        material=first(pipes)["material"]
        all(p->p["inlet_K"]==inlet && p["heat_capacity_J_kg_K"]==cp && p["material"]==material,pipes) ||
            throw(ArgumentError("different coolants, inlet states or heat capacities on one return"))
        m=data["materials"][material]
        mass=value(volume*value(m["density_kg_m3"]))
        initial=value(init["return_initial_K"])
        limits=window(m["temperature_limits_K"],initial)
        window(m["temperature_limits_K"],inlet)
        inertia=value(init["moment_of_inertia_kg_m2"])
        speed=value(init["initial_speed_rad_s"])
        speeds=window(init["speed_limits_rad_s"],speed)
        demand=value(init["generator_shaft_load_W"];zero_allowed=true)
        loops[name]=(;mass,cp,inlet,limits,inertia,speeds,demand,reference_return_K=initial,reference_speed=speed,
            rise=initial-inlet,spin_J=value(inertia*speed^2/2))
    end
    schedule=Dict{String,NamedTuple}()
    if scheduled
        plan=setup["phase_controls"]
        fields(plan,("preparation","operation","recovery","reset"))
        for (phase,entry) in plan
            fields(entry,("lift_fraction","loops"))
            f=value(entry["lift_fraction"];zero_allowed=true)
            f<=1 || throw(ArgumentError("refrigerator exceeds rated lift"))
            fields(entry["loops"],names)
            controls=Dict{String,NamedTuple}()
            for k in names
                ctrl=entry["loops"][k]
                fields(ctrl,("generator_fraction","motor_electric_W","motor_efficiency"))
                g=value(ctrl["generator_fraction"];zero_allowed=true)
                electric_W=value(ctrl["motor_electric_W"];zero_allowed=true)
                efficiency=value(ctrl["motor_efficiency"])
                g<=1 && efficiency<=1 && (iszero(g) || iszero(electric_W)) ||
                    throw(ArgumentError("invalid load or concurrent motoring and generation"))
                controls[k]=(;demand=g*loops[k].demand,electric_W,efficiency)
            end
            schedule[phase]=(;lift=f*lift,controls)
        end
    end
    base=(;T,bounds,capacity,lift,loops,schedule,phase=nothing)
    if haskey(data,"nominal_secondary")
        !haskey(data,"service_response") && get(data,"periodic_initialization",false) ||
            throw(ArgumentError("nominal secondary is exclusive to uncalibrated periodic operation"))
        specs=data["nominal_secondary"]
        fields(specs,names)
        h=Dict{String,Float64}()
        for (key,spec) in specs
            fields(spec,("mass_kg","enthalpy_limits_J_kg","initial_enthalpy_J_kg"))
            value(spec["mass_kg"])
            h[key]=value(spec["initial_enthalpy_J_kg"])
            window(spec["enthalpy_limits_J_kg"],h[key])
        end
        # A fixed-efficiency nameplate and constant cold Cp supply a
        # numerical trajectory only. No holdout error is inferred.
        return merge(base,(;response=(;h,slope=0.,reference=T,contracts=deepcopy(specs),nominal=true)))
    end
    haskey(data,"service_response") || return base
    c=data["service_response"]
    fields(c,("calibration_source","holdout_source","loops","cold"))
    all(k->c[k] isa AbstractString && !isempty(strip(c[k])),("calibration_source","holdout_source")) &&
        c["calibration_source"]!=c["holdout_source"] || throw(ArgumentError("missing independent service holdout"))
    fields(c["loops"],names)
    h=Dict{String,Float64}()
    for name in names
        spec=c["loops"][name]
        fields(spec,("mass_kg","initial_enthalpy_J_kg","enthalpy_limits_J_kg","map"))
        h[name]=value(spec["initial_enthalpy_J_kg"])
        value(spec["mass_kg"])
        window(spec["enthalpy_limits_J_kg"],h[name])
        loop=loops[name]
        Plant.service_efficiencies(spec["map"],sqrt(2loop.spin_J/loop.inertia))
    end
    material=c["cold"]
    fields(material,("slope_J_K2","holdout","relative_error"))
    slope=material["slope_J_K2"]
    FusionConceptStage01.card_number(slope) && all(x->capacity+slope*(x-T)>0,bounds) &&
        !isempty(material["holdout"]) && 0<material["relative_error"]<1 ||
        throw(ArgumentError("missing cold mass heat capacity validation"))
    error=maximum(material["holdout"]) do row
        x=row["temperature_K"]
        bounds[1]<=x<=bounds[2] && x!=T || throw(ArgumentError("cold holdout outside limits or used in fit"))
        abs((capacity+slope*(x-T))/value(row["capacity_J_K"])-1)
    end
    error<=material["relative_error"] || throw(DomainError(error,"cold Cp holdout exceeds envelope"))
    response=(;h,slope,reference=T,cold_error=error,contracts=deepcopy(c["loops"]),
        calibration_source=c["calibration_source"],holdout_source=c["holdout_source"])
    merge(base,(;response))
end

function service_return_step(s,m,dt)
    m.inlet_K==s.inlet && m.mass_flow_kg_s>0 || throw(ArgumentError("primary mass or temperature mismatch"))
    transported=dt*m.mass_flow_kg_s
    # Backward Euler in rise above the supply, using the metered enthalpy
    # rather than subtracting two nearly equal absolute temperatures.
    delta=(dt*m.heat_W/s.cp-transported*s.rise)/(s.mass+transported)
    rise=s.rise+delta
    K=s.inlet+rise
    first(s.limits)<=K<=last(s.limits) || throw(DomainError(K,"return pipe temperature"))
    heat_W=m.mass_flow_kg_s*s.cp*rise
    storage=s.mass*s.cp*delta
    meter=merge(m,(;heat_W,outlet_K=K))
    (;meter,storage,rise)
end

function service_conversion_port(parameters,meter,spec,speed)
    eta=haskey(spec,"map") ? Plant.service_efficiencies(spec["map"],speed) :
        (;parameters.turbine_efficiency,parameters.compressor_efficiency)
    pars=merge(parameters,(;eta.turbine_efficiency,eta.compressor_efficiency))
    convert_heat(W)=Plant.co2_brayton_cycle(;heat_input_W=W,source_hot_K=meter.outlet_K,
        source_return_K=meter.inlet_K,pars...)
    port=convert_heat(meter.heat_W)
    port.feasible || throw(DomainError(speed,"off-design heat exchanger infeasible"))
    function discharge(h)
        boundary=Plant.SecondaryDischarge(port.co2_mass_flow_kg_s,h,port.controlled_recuperator_heat_J_kg)
        Plant.co2_brayton_cycle(;heat_input_W=meter.heat_W,source_hot_K=meter.outlet_K,
            source_return_K=meter.inlet_K,pars...,discharge=boundary)
    end
    (;convert_heat,flow_kg_s=port.co2_mass_flow_kg_s,speed,eta,heat=meter.heat_W,discharge,
        nominal_h=port.states.heated_in.enthalpy_J_kg,
        pressure_Pa=parameters.high_pressure_Pa*(1-get(parameters,:hot_side_pressure_loss_fraction,0.)))
end

# The declared excess enthalpy uses the installed inlet as its datum.
# Keep it fixed as recuperation, return temperature and speed evolve.
function secondary_reference(parameters,loop,spec)
    hasproperty(loop,:reference_h) && return loop.reference_h
    meter=(;heat_W=1.,outlet_K=loop.reference_return_K,inlet_K=loop.inlet)
    service_conversion_port(parameters,meter,spec,loop.reference_speed).nominal_h
end

function service_conversion_step(port,spec,h,dt;reference_h=port.nominal_h)
    (;speed,eta,flow_kg_s)=port
    mass=spec["mass_kg"]
    x=dt*flow_kg_s/mass
    factor=-expm1(-x)
    mean_weight=factor/x
    rise=port.heat/flow_kg_s
    # The pressurised, well-mixed volume receives the heater outlet.
    # Its time-mean discharge sets the turbine state, hence the incoming
    # recuperator enthalpy. Iterate the two conditions on one mass flux.
    target=port.nominal_h-reference_h+rise
    previous=nothing
    for iteration=1:48
        average=h+(1-mean_weight)*(target-h)
        cycle=port.discharge(reference_h+average)
        offset=cycle.states.heated_in.enthalpy_J_kg-reference_h
        residual=offset+rise-target
        if abs(residual)<=2e-13*rise
            cycle.feasible && cycle.co2_mass_flow_kg_s==flow_kg_s ||
                throw(DomainError(speed,"infeasible transient conversion"))
            step=Plant.secondary_residence(spec,h,flow_kg_s,target*flow_kg_s,dt)
            output=cycle.heat_input_W
            defect=abs((port.heat-output)*dt-step.storage)/max(dt*port.heat,dt*output,abs(step.storage))
            defect<1e-12 || throw(DomainError(defect,"secondary discharge energy mismatch"))
            secondary=merge(step,(;speed,eta,flow_kg_s,transported_kg=dt*flow_kg_s,
                turbine_kg=dt*cycle.co2_mass_flow_kg_s,reference_h,offset,target,average,
                heater_out_K=cycle.heater_out.temperature_K,turbine_in_K=cycle.states.turbine_in.temperature_K,
                heater_entropy_W_K=cycle.heater_entropy_W_K,engine_entropy_W_K=cycle.entropy_generation_W_K,
                output,defect,iteration))
            return (;secondary,cycle)
        end
        next=target+residual
        if previous!==nothing && residual!=previous.residual
            secant=target-residual*(target-previous.target)/(residual-previous.residual)
            isfinite(secant) && 0<secant<=port.nominal_h-reference_h+rise && (next=secant)
        end
        previous=(;target,residual)
        target=next
    end
    throw(ArgumentError("secondary enthalpy and recuperator did not converge"))
end

function service_rotor_step(s,cycle,demand,motor,dt)
    delivered=motor===nothing ? 0. : motor.electric_W*motor.efficiency
    drive=cycle.shaft_net_W+delivered
    spin=dt*(drive-demand)
    spin_J=s.spin_J+spin
    spin_J>0 || throw(DomainError(spin_J,"rotor depleted"))
    speed=sqrt(2spin_J/s.inertia)
    first(s.speeds)<=speed<=last(s.speeds) || throw(DomainError(speed,"shaft speed limit"))
    (;drive,delivered,spin,spin_J,speed)
end

function service_power_step(card,measurements,services,pump,nuclear,state,dt)
    streams=card.primary_streams
    names=[s.name for s in streams]
    length(names)==length(measurements)==length(state.loops) && Set(names)==Set(keys(state.loops)) ||
        throw(ArgumentError("service and thermal streams differ"))
    mixed=[service_return_step(state.loops[key],m,dt) for (key,m) in zip(names,measurements)]
    hx_face=(;outlet_enthalpy_rise_W=sum(x.meter.heat_W for x in mixed))
    response=get(state,:response,nothing)
    secondary=Dict{String,NamedTuple}()
    cycles=if response===nothing
        Plant.primary_brayton_cycles(hx_face,streams,[x.meter for x in mixed];screening_mode=true)
    else
        map(eachindex(streams)) do i
            name=names[i]
            spec=response.contracts[name]
            loop=state.loops[name]
            speed=sqrt(2loop.spin_J/loop.inertia)
            port=service_conversion_port(streams[i].cycle_parameters,mixed[i].meter,spec,speed)
            reference_h=secondary_reference(streams[i].cycle_parameters,loop,spec)
            step=service_conversion_step(port,spec,response.h[name],dt;reference_h)
            secondary[name]=step.secondary
            step.cycle
        end
    end
    all(x->x.feasible,cycles) || throw(DomainError(names,"infeasible transient conversion"))
    ctrl=if !isempty(state.schedule)
        haskey(state.schedule,state.phase) || throw(ArgumentError("missing service phase"))
        state.schedule[state.phase]
    end
    demand=[ctrl===nothing ? state.loops[key].demand : ctrl.controls[key].demand for key in names]
    motors=ctrl===nothing ? nothing : [ctrl.controls[key] for key in names]
    lift=ctrl===nothing ? state.lift : ctrl.lift
    slope=response===nothing ? 0. : response.slope
    reference=response===nothing ? state.T : response.reference
    cold_in=(nuclear+services.cold_static_heat_W)*dt
    cold_out=lift*dt
    cold=Plant.cold_enthalpy_step(state.T,cold_in-cold_out,
        state.capacity,slope,reference,services.ambient_temperature_K)
    T=state.T+cold.delta
    first(state.bounds)<=T<=last(state.bounds) || throw(DomainError(T,"cold mass temperature"))
    mean_K=cold.mean_K
    service=merge(services,(;cold_temperature_K=mean_K))
    power=Plant.plant_power_balance(cycles,nothing;hydraulic_power_W=pump,coil_nuclear_heat_W=nuclear,
        service...,refrigeration_lift_W=lift,shaft_loads_W=demand,shaft_motors=motors)
    # Cooling a warmed cold mass consumes work even though its raw heat
    # content increased. Debit lost availability at the declared heat sink.
    # The two supply meters are primary. Reconstructing the stored
    # enthalpy by inverting an already rounded temperature is a check.
    cold_in==power.coil_cold_heat_W*dt || throw(ArgumentError("cold input meter differs"))
    cold_J=cold_in-cold_out
    availability=cold.availability
    changes=Dict("cold_availability"=>availability)
    incoming=Dict("cold"=>power.coil_cold_heat_W*dt)
    outgoing=Dict("cold"=>lift*dt)
    storage=Dict("cold"=>cold_J)
    before=Dict("cold"=>state.T)
    after=Dict("cold"=>T)
    loops=Dict{String,NamedTuple}()
    recharge=Dict{String,Float64}()
    for (i,key) in pairs(names)
        s=state.loops[key]
        cycle=cycles[i]
        motor=motors===nothing ? nothing : motors[i]
        (;drive,delivered,spin,spin_J,speed)=service_rotor_step(s,cycle,demand[i],motor,dt)
        if motor!==nothing
            recharge["motor_electric/"*key]=motor.electric_W*dt
            recharge["motor_shaft/"*key]=delivered*dt
            recharge["motor_loss/"*key]=(motor.electric_W-delivered)*dt
            recharge["turbomachinery/"*key]=cycle.shaft_net_W*dt
            recharge["generation/"*key]=demand[i]*cycle.gross_electric_W/cycle.shaft_net_W*dt
        end
        pipe="return/"*key
        rotor="rotor/"*key
        incoming[pipe]=measurements[i].heat_W*dt
        outgoing[pipe]=mixed[i].meter.heat_W*dt
        if response!==nothing
            channel="secondary/"*key
            incoming[channel]=outgoing[pipe]
            outgoing[channel]=cycle.heat_input_W*dt
            before[channel]=response.h[key]
            after[channel]=secondary[key].after
            changes[channel]=storage[channel]=secondary[key].storage
        end
        changes[pipe]=storage[pipe]=mixed[i].storage
        before[pipe]=s.inlet+s.rise
        after[pipe]=mixed[i].meter.outlet_K
        incoming[rotor]=drive*dt
        outgoing[rotor]=demand[i]*dt
        changes[rotor]=storage[rotor]=spin
        before[rotor]=sqrt(2s.spin_J/s.inertia)
        after[rotor]=speed
        loops[key]=merge(s,(;mixed[i].rise,spin_J))
        response===nothing || (loops[key]=merge(loops[key],(;reference_h=secondary[key].reference_h)))
    end
    defect=maximum(abs(incoming[k]-outgoing[k]-v)/max(abs(incoming[k]),abs(outgoing[k]),abs(v),floatmin(Float64))
        for (k,v) in storage)
    defect<1e-12 || throw(DomainError(defect,"service step imbalance"))
    # Keep the dimensional coefficients needed to recompute the state
    # increments independently of the inlet-minus-outlet balance.
    coefficients=Dict("cold"=>state.capacity)
    for (key,loop) in state.loops
        coefficients["return/"*key]=loop.mass*loop.cp
        coefficients["rotor/"*key]=loop.inertia
        response===nothing || (coefficients["secondary/"*key]=response.contracts[key]["mass_kg"])
    end
    cold_work=lift*dt*(services.ambient_temperature_K/mean_K-1)/services.cryogenic_second_law_efficiency
    # Retain the two actual throughputs, not a residence time inferred
    # from an averaged phase heat flux. Secondary inventory mass is distinct.
    residence=Dict{String,NamedTuple}()
    for (i,(name,meter)) in enumerate(zip(names,measurements))
        bin=(;dt_s=dt,heat_J=meter.heat_W*dt,primary_kg=meter.mass_flow_kg_s*dt)
        residence[name]=if response===nothing
            bin
        else
            v=secondary[name]
            s=state.loops[name]
            installation=(;parameters=streams[i].cycle_parameters,secondary=response.contracts[name],
                s.cp,s.mass,s.reference_return_K,s.reference_speed,inlet_K=s.inlet)
            merge(bin,(;installation,speed_rad_s=v.speed,primary_heat_W=mixed[i].meter.heat_W,
                return_K=mixed[i].meter.outlet_K,shaft_J=cycles[i].shaft_net_W*dt,
                motor_shaft_J=get(recharge,"motor_shaft/"*name,0.),load_J=demand[i]*dt,
                secondary_kg=v.transported_kg,v.turbine_kg,reference_J_kg=v.reference_h,
                inlet_offset_J_kg=v.offset,heater_excess_J_kg=v.target,turbine_excess_J_kg=v.average,
                v.heater_out_K,v.turbine_in_K,v.heater_entropy_W_K,v.engine_entropy_W_K))
        end
    end
    sample=(;changes,storage,incoming,outgoing,before,after,defect,recharge,coefficients,cold_work,residence,
        ambient_K=services.ambient_temperature_K)
    next=merge(state,(;loops,T))
    if response!==nothing
        h=Dict(k=>secondary[k].after for k in names)
        next=merge(next,(;response=merge(response,(;h))))
        sample=merge(sample,(;secondary,slope,reference))
        if !get(response,:nominal,false)
            sample=merge(sample,(;cold_error=response.cold_error,calibration_source=response.calibration_source,
                holdout_source=response.holdout_source))
        end
    end
    merge(power,(;service_sample=sample,next_service_state=next))
end

# For z' = (1-f)z + f*q, accumulate 1-product(1-f) directly.
# A nanosecond step can be shorter than one ulp of a large store.
function periodic_mixed_state(bins)
    loss=b=0.
    for (fraction,target) in bins
        0<fraction<=1 && isfinite(target) || throw(ArgumentError("invalid mixing port"))
        loss+=fraction*(1-loss)
        b+=fraction*(target-b)
    end
    loss>0 && isfinite(b/loss) || throw(ArgumentError("unresolved residence map"))
    b/loss
end

"""Solve for periodic return enthalpy, secondary enthalpy and shaft energy.
Use the actual dispatch and efficiency curves. A fixed cold lift has no
temperature root if the integrated heat mismatch is nonzero.
"""
function periodic_service_start(card,state,rows,dt)
    hasproperty(state,:response) && !isempty(state.schedule) && !isempty(rows) ||
        throw(ArgumentError("missing periodic service model"))
    incoming=sum(x.cold+card.services.cold_static_heat_W for x in rows)
    lifted=sum(state.schedule[x.phase].lift for x in rows)
    dispatch=get(card.data,"periodic_dispatch","fixed")
    dispatch in ("fixed","rated_duty") || throw(ArgumentError("unknown periodic service dispatch"))
    governed=dispatch=="rated_duty"
    # In rated-duty mode the schedule is an upper bound on each
    # actuator. Motors retain their declared draws. A single duty per
    # loop applies to all phases, including warmup and both repeats.
    cold_duty=governed && lifted>0 ? incoming/lifted : 1.
    0<=cold_duty<=1 || throw(DomainError(cold_duty,"insufficient refrigeration rating"))
    lifted*=cold_duty
    cold_residual=abs(incoming-lifted)/max(incoming,lifted,floatmin(Float64))
    cold_residual<1e-12 || throw(DomainError(cold_residual,"no periodic cold state at prescribed lift"))
    loops=copy(state.loops)
    h=copy(state.response.h)
    residuals=Dict{String,Float64}()
    duties=Dict{String,Float64}()
    for (i,stream) in pairs(card.primary_streams)
        key=stream.name
        s=state.loops[key]
        spec=state.response.contracts[key]
        meters=[x.meters[i] for x in rows]
        rise0=periodic_mixed_state((dt*m.mass_flow_kg_s/(s.mass+dt*m.mass_flow_kg_s),
            m.heat_W/(m.mass_flow_kg_s*s.cp)) for m in meters)
        rise=rise0
        bins=map(zip(meters,rows)) do (m,x)
            primary=service_return_step(merge(s,(;rise)),m,dt)
            rise=primary.rise
            (;primary,ctrl=state.schedule[x.phase].controls[key])
        end
        heat=sum(abs(x.primary.meter.heat_W)*dt for x in bins)
        heat>0 || throw(ArgumentError("no periodic conversion heat"))
        pipe_error=abs(service_signed_energy(x.primary.storage for x in bins))/heat
        pipe_error<1e-12 || throw(DomainError(pipe_error,"return enthalpy failed to reset"))
        full_load=sum(x.ctrl.demand*dt for x in bins)
        reference_h=secondary_reference(stream.cycle_parameters,s,spec)
        function shoot(speed0)
            card.check_deadline()
            speeds=fill(speed0,length(bins))
            offsets=zeros(length(bins))
            spin_J=s.inertia*speed0^2/2
            duty=1.
            for iteration in 1:10
                ports=[service_conversion_port(stream.cycle_parameters,x.primary.meter,spec,v)
                    for (x,v) in zip(bins,speeds)]
                h0=periodic_mixed_state((-expm1(-dt*p.flow_kg_s/spec["mass_kg"]),
                    p.heat/p.flow_kg_s+(iteration==1 ? p.nominal_h-reference_h : offsets[k])) for (k,p) in pairs(ports))
                fluid=h0
                spin=storage=work=0.
                shaft_sum=heat_sum=zero(Rational{BigInt})
                energy=spin_J
                speed=speed0
                for (j,x) in pairs(bins)
                    speeds[j]=speed
                    port=ports[j].speed==speed ? ports[j] :
                        service_conversion_port(stream.cycle_parameters,x.primary.meter,spec,speed)
                    step=service_conversion_step(port,spec,fluid,dt;reference_h)
                    offsets[j]=step.secondary.offset
                    fluid=step.secondary.after
                    heat_sum+=Rational{BigInt}(step.secondary.storage)
                    storage=Float64(heat_sum)
                    demand=duty*x.ctrl.demand
                    shaft=service_rotor_step(merge(s,(;spin_J=energy)),step.cycle,demand,x.ctrl,dt)
                    energy=shaft.spin_J
                    speed=shaft.speed
                    shaft_sum+=Rational{BigInt}(shaft.spin)
                    spin=Float64(shaft_sum)
                    work+=dt*(abs(shaft.drive)+demand)
                end
                work>0 || throw(ArgumentError("unresolved rotor activity"))
                if governed && abs(spin)>=1e-12*work && full_load>0
                    next=duty+spin/full_load
                    if 0<=next<=1
                        duty=next
                        continue
                    end
                end
                abs(storage)<1e-12*heat && return (;spin_J,h0,spin,duty,error=max(pipe_error,abs(storage)/heat,abs(spin)/work))
            end
            throw(ArgumentError("secondary enthalpy and shaft map did not converge"))
        end
        # Bracket roots separately on each calibrated speed interval.
        knots=haskey(spec,"map") ? spec["map"]["speed_rad_s"] : collect(s.speeds)
        lo=max(first(s.speeds),first(knots))
        hi=min(last(s.speeds),last(knots))
        v0=sqrt(2s.spin_J/s.inertia)
        lo<=v0<=hi || throw(DomainError(v0,"shaft outside speed map"))
        answer=shoot(v0)
        if answer.error>=1e-12
            previous=nothing
            for v in sort!(unique([lo;knots[lo.<knots.<hi];v0;hi]))
                q=try
                    v==v0 ? answer : shoot(v)
                catch err
                    err isa DomainError || rethrow()
                    previous=nothing
                    continue
                end
                if q.error<1e-12
                    answer=q
                    break
                end
                if previous!==nothing && signbit(previous.spin)!=signbit(q.spin)
                    a,b=previous.v,v
                    for _ in 1:48
                        mid=(a+b)/2
                        answer=shoot(mid)
                        answer.error<1e-12 && break
                        signbit(previous.spin)==signbit(answer.spin) ? (a=mid) : (b=mid)
                    end
                    break
                end
                previous=(;v,q.spin)
            end
        end
        answer.error<1e-12 || throw(DomainError(answer.error,"no resolved periodic shaft solution at declared dispatch"))
        loops[key]=merge(s,(;rise=rise0,answer.spin_J,reference_h))
        h[key]=answer.h0
        residuals[key]=answer.error
        duties[key]=answer.duty
    end
    schedule=service_dispatch_schedule(state,dispatch,cold_duty,duties)
    initial=merge(state,(;loops,schedule,response=merge(state.response,(;h))))
    (;initial,cold_residual,residuals,cold_duty,duties,dispatch)
end

function service_dispatch_schedule(state,dispatch,cold_duty,duties)
    valid(x)=FusionConceptStage01.card_number(x) && 0<=x<=1 && (dispatch=="rated_duty" || x==1)
    dispatch in ("fixed","rated_duty") && valid(cold_duty) && duties isa AbstractDict &&
        keys(duties)==keys(state.loops) && all(valid,values(duties)) ||
        throw(ArgumentError("invalid generator or refrigerator dispatch"))
    schedule=Dict{String,NamedTuple}()
    for (phase,settings) in state.schedule
        controls=Dict(key=>merge(v,(;demand=v.demand*duties[key])) for (key,v) in settings.controls)
        schedule[phase]=(;lift=settings.lift*cold_duty,controls)
    end
    schedule
end

function cold_phase_availability(initial,storage,capacity,slope,reference,ambient)
    # Evaluate the endpoint potential with guard digits for small lifts.
    v=Plant.cold_enthalpy_step(BigFloat.((initial,storage,capacity,slope,reference,ambient))...)
    Float64(v.availability)
end

# Sum signed increments before the final rounding. A phase boundary is
# not a reset. Opposite work or heat later in the same interval must not
# erase a smaller intervening debit. Use the state update itself for the
# return pipe, shaft and secondary loop, not rounded throughput differences.
service_signed_energy(xs)=Float64(sum(x->Rational{BigInt}(x),xs;init=zero(Rational{BigInt})))

function service_stock_delta(rows,k)
    service_signed_energy(step["services"]["storage_J"][k] for row in rows
        for step in get(row,"service_steps",(row,)))
end

# Use the original cold heat and lift ports for every requested interval,
# including intervals that cross multiple switches. Availability is not an
# additive Float64 meter. Apply the potential once, from the interval's
# own initial state. Older phase-only receipts remain diagnostic.
function service_interval_changes(rows)
    first_meter=first(rows)["services"]
    basis=first_meter["recharge_basis_J"]
    changes=Dict(k=>(k=="cold_availability" ? sum(r["services"]["recharge_basis_J"][k] for r in rows) :
        service_stock_delta(rows,k)) for k in keys(basis))
    detailed=map(r->haskey(r,"service_steps"),rows)
    if !any(detailed)
        return (;changes,cold_J=sum(r["services"]["storage_J"]["cold"] for r in rows))
    end
    all(detailed) || throw(ArgumentError("partial service step history"))
    name="heat_capacity_J_K_or_inertia_kg_m2"
    initial=first_meter["initial_state"]["cold"]
    capacity=first_meter[name]["cold"]
    ambient=first_meter["ambient_K"]
    slope=get(first_meter,"cold_slope_J_K2",0.)
    reference=get(first_meter,"cold_reference_K",initial)
    T=Rational{BigInt}
    net=zero(T)
    previous=initial
    for row in rows
        m=row["services"]
        steps=row["service_steps"]
        length(steps)==m["samples"]>0 && m["initial_state"]["cold"]==previous ||
            throw(ArgumentError("incomplete cold interval"))
        for step in steps
            s=step["services"]
            s["initial_state"]["cold"]==previous && s[name]["cold"]==capacity &&
                s["ambient_K"]==ambient && get(s,"cold_slope_J_K2",0.)==slope &&
                (iszero(slope) || s["cold_reference_K"]==reference) ||
                throw(ArgumentError("inconsistent cold state or heat capacity"))
            net+=T(s["inputs_J"]["cold"])-T(s["outputs_J"]["cold"])
            previous=s["final_state"]["cold"]
        end
        m["final_state"]["cold"]==previous || throw(ArgumentError("different final cold state"))
    end
    changes["cold_availability"]=cold_phase_availability(initial,net,capacity,slope,reference,ambient)
    (;changes,cold_J=Float64(net))
end

function integrated_service_meters(samples)
    isempty(samples) && throw(ArgumentError("missing service history"))
    first_sample=first(samples)
    for (i,s) in pairs(samples)
        s.coefficients==first_sample.coefficients && s.ambient_K==first_sample.ambient_K &&
            keys(s.storage)==keys(s.coefficients)==keys(s.before)==keys(s.after)==keys(s.incoming)==keys(s.outgoing) &&
            keys(s.changes)==keys(first_sample.changes) &&
            (i==1 || samples[i-1].after==s.before) ||
            throw(ArgumentError("discontinuous or inconsistent service sample"))
    end
    sums(key)=Dict(k=>(key in (:storage,:changes) ?
        service_signed_energy(getproperty(s,key)[k] for s in samples) :
        sum(getproperty(s,key)[k] for s in samples)) for k in keys(getproperty(first(samples),key)))
    result=Dict{String,Any}("initial_state"=>first(samples).before,"final_state"=>last(samples).after,
        "heat_capacity_J_K_or_inertia_kg_m2"=>first_sample.coefficients,
        "ambient_K"=>first_sample.ambient_K,"samples"=>length(samples),
        "refrigeration_electric_J"=>sum(s.cold_work for s in samples),
        "state_units"=>"K for cooling circuits and rad/s for shafts",
        "inputs_J"=>sums(:incoming),"outputs_J"=>sums(:outgoing),"storage_J"=>sums(:storage),
        "recharge_basis_J"=>sums(:changes),"maximum_step_defect"=>maximum(s.defect for s in samples))
    # Cold availability is a state function of enthalpy at fixed ambient
    # temperature. Sum signed enthalpies exactly before applying it. Adding
    # rounded heating and cooling work can reverse a nearly zero residual.
    if length(samples)>1
        T=Rational{BigInt}
        net=Float64(sum(T(s.incoming["cold"])-T(s.outgoing["cold"]) for s in samples))
        result["storage_J"]["cold"]=net
        result["recharge_basis_J"]["cold_availability"]=cold_phase_availability(first_sample.before["cold"],
            net,first_sample.coefficients["cold"],get(first_sample,:slope,0.),
            get(first_sample,:reference,first_sample.before["cold"]),first_sample.ambient_K)
    end
    all(s->keys(s.recharge)==keys(first(samples).recharge),samples) ||
        throw(ArgumentError("motor channels changed within phase"))
    if hasproperty(first_sample,:residence)
        all(s->hasproperty(s,:residence) && keys(s.residence)==keys(first_sample.residence),samples) ||
            throw(ArgumentError("incomplete residence meters"))
        result["residence_steps"]=Dict(name=>Receipts.portable_mhd([s.residence[name] for s in samples])
            for name in keys(first_sample.residence))
    end
    if hasproperty(first_sample,:secondary)
        result["state_units"]="K, rad/s and secondary excess enthalpy J/kg"
        result["secondary_mass_kg"]=Dict(k=>sum(s.secondary[k].transported_kg for s in samples)
            for k in keys(first_sample.secondary))
        result["cold_slope_J_K2"]=first_sample.slope
        result["cold_reference_K"]=first_sample.reference
        if !hasproperty(first_sample,:holdout_source)
            result["service_model"]=Dict("basis"=>"nominal fixed efficiency and constant cold heat capacity",
                "model_contract_numerical_verified"=>false,"experimental_calibration_status"=>"missing",
                "maximum_residence_defect"=>maximum(q.defect for s in samples for q in values(s.secondary)))
        else
            result["service_model"]=Dict("calibration_source"=>first_sample.calibration_source,
            "holdout_source"=>first_sample.holdout_source,"cold_relative_error"=>first_sample.cold_error,
            "maximum_residence_defect"=>maximum(q.defect for s in samples for q in values(s.secondary)),
            "maximum_efficiency_error"=>maximum(q.eta.error for s in samples for q in values(s.secondary)),
            "model_contract_numerical_verified"=>all(q.defect<1e-12 && q.eta.error<=q.eta.bound
                for s in samples for q in values(s.secondary)),
            "experimental_calibration_status"=>"unverified")
        end
    end
    isempty(first(samples).recharge) || (result["shaft_meters_J"]=sums(:recharge))
    result
end

function check_secondary_trajectory(m,label,prior)
    same(a,b)=isfinite(a) && isfinite(b) && isapprox(a,b;rtol=1e-12,atol=0)
    seq=m["residence_steps"][label]
    spec=first(seq)["installation"]
    prior===nothing || spec==last(prior["residence_steps"][label])["installation"] ||
        throw(ArgumentError("secondary installation changed"))
    parameters=(; (Symbol(k)=>v for (k,v) in spec["parameters"])...)
    loop=(;inlet=spec["inlet_K"],reference_return_K=spec["reference_return_K"],reference_speed=spec["reference_speed"])
    installed=spec["secondary"]
    ref=secondary_reference(parameters,loop,installed)
    pipe="return/"*label
    rotor="rotor/"*label
    inertia=m["heat_capacity_J_K_or_inertia_kg_m2"][rotor]
    cp=spec["cp"]
    mass=spec["mass"]
    same(cp*mass,m["heat_capacity_J_K_or_inertia_kg_m2"][pipe]) &&
        same(installed["mass_kg"],m["heat_capacity_J_K_or_inertia_kg_m2"]["secondary/"*label]) ||
        throw(ArgumentError("wrong secondary or pipe mass"))
    u=m["initial_state"][pipe]-loop.inlet
    spin=inertia*m["initial_state"][rotor]^2/2
    shaft=motor=load=0.
    for s in seq
        dt=s["dt_s"]
        p=s["primary_kg"]
        speed=s["speed_rad_s"]
        dt>0 && p>0 && same(s["reference_J_kg"],ref) && s["installation"]==spec &&
            same(speed,sqrt(2spin/inertia)) || throw(ArgumentError("inconsistent secondary service reference"))
        u+=(s["heat_J"]/cp-p*u)/(mass+p)
        heat=cp*p*u/dt
        # Recover the physical temperatures from the pressure and measured
        # enthalpy. No temperature or shaft result is used as a state input.
        same(s["return_K"],loop.inlet+u) && same(heat,s["primary_heat_W"]) ||
            throw(ArgumentError("inconsistent conversion inlet"))
        meter=(;outlet_K=s["return_K"],heat_W=s["primary_heat_W"],inlet_K=loop.inlet)
        port=service_conversion_port(parameters,meter,installed,speed)
        cycle=port.discharge(ref+s["turbine_excess_J_kg"])
        drive=cycle.shaft_net_W*dt
        cycle.feasible && same(port.flow_kg_s*dt,s["turbine_kg"]) &&
            same(cycle.states.heated_in.enthalpy_J_kg,ref+s["inlet_offset_J_kg"]) &&
            same(cycle.heater_out.temperature_K,s["heater_out_K"]) &&
            same(cycle.states.turbine_in.temperature_K,s["turbine_in_K"]) &&
            same(cycle.heater_entropy_W_K,s["heater_entropy_W_K"]) &&
            same(cycle.entropy_generation_W_K,s["engine_entropy_W_K"]) &&
            same(drive,s["shaft_J"]) || throw(ArgumentError("inconsistent secondary thermodynamic record"))
        shaft+=drive
        motor+=s["motor_shaft_J"]
        load+=s["load_J"]
        spin+=drive+s["motor_shaft_J"]-s["load_J"]
    end
    same(m["inputs_J"][rotor],shaft+motor) && same(m["outputs_J"][rotor],load) &&
        same(sqrt(2spin/inertia),m["final_state"][rotor]) ||
        throw(ArgumentError("unmatched secondary shaft and drive"))
    if haskey(m,"shaft_meters_J")
        meters=m["shaft_meters_J"]
        same(shaft,meters["turbomachinery/"*label]) && same(motor,meters["motor_shaft/"*label]) &&
            same(load*parameters.generator_efficiency,meters["generation/"*label]) ||
            throw(ArgumentError("unmatched secondary power meter"))
    else
        iszero(motor) || throw(ArgumentError("unmetered motor"))
    end
end

# Check each independent store. The cryostat heat is not an electrical
# credit. Its availability is the reversible work lost or gained.
function check_service_meters(row,prior)
    m=row["services"]
    inc=m["inputs_J"]
    out=m["outputs_J"]
    gains=m["storage_J"]
    before=m["initial_state"]
    after=m["final_state"]
    basis=m["recharge_basis_J"]
    other=filter(!=("cold"),collect(keys(gains)))
    keys(inc)==keys(out)==keys(gains)==keys(before)==keys(after) && haskey(gains,"cold") &&
        Set(keys(basis))==Set(["cold_availability";other]) && !isempty(other) ||
        throw(ArgumentError("service meters have inconsistent ports"))
    prior===nothing || prior["final_state"]==before || throw(ArgumentError("service trajectory discontinuity"))
    coefficients=m["heat_capacity_J_K_or_inertia_kg_m2"]
    n=m["samples"]
    n isa Integer && !(n isa Bool) && n>0 && keys(coefficients)==keys(gains) &&
        all(x->isfinite(x) && x>0,values(coefficients)) ||
        throw(ArgumentError("invalid service state coefficients"))
    prior===nothing || (prior["heat_capacity_J_K_or_inertia_kg_m2"]==coefficients &&
        prior["ambient_K"]==m["ambient_K"]) || throw(ArgumentError("service inventory basis changed"))
    if haskey(row,"loads_J")
        cryo=get(row["loads_J"],"cryogenic_refrigeration",NaN)
        isfinite(cryo) && cryo>=0 && isapprox(cryo,m["refrigeration_electric_J"];rtol=1e-12,atol=0) ||
            throw(ArgumentError("refrigeration bus measurement differs"))
    end
    for (k,v) in gains
        a,b=before[k],after[k]
        all(x->isfinite(x) && x>0,(a,b)) || throw(ArgumentError("invalid service state at $k"))
        rotor=startswith(k,"rotor/")
        secondary=startswith(k,"secondary/")
        if secondary
            label=chopprefix(k,"secondary/")
            pipe="return/"*label
            seq=m["residence_steps"][label]
            length(seq)==n && !isempty(seq) || throw(ArgumentError("missing turbine mass history"))
            check_secondary_trajectory(m,label,prior)
            reference_h=first(seq)["reference_J_kg"]
            prior===nothing || last(prior["residence_steps"][label])["reference_J_kg"]==reference_h ||
                throw(ArgumentError("secondary enthalpy datum changed across phases"))
            h=a
            heat=engine=0.
            for s in seq
                z=s["secondary_kg"]
                offset=s["inlet_offset_J_kg"]
                target=s["heater_excess_J_kg"]
                average=s["turbine_excess_J_kg"]
                x=z/coefficients[k]
                all(isfinite,(z,offset,target,average,reference_h,x)) && z==s["turbine_kg"]>0 &&
                    s["reference_J_kg"]==reference_h && min(target,average)>0 &&
                    isapprox(average,target+(h-target)*(-expm1(-x)/x);rtol=1e-12) ||
                    throw(ArgumentError("secondary discharge and turbine mass or enthalpy differ"))
                h+=-expm1(-x)*(target-h)
                heat+=z*(target-offset)
                engine+=z*(average-offset)
            end
            isapprox(sum(s["secondary_kg"] for s in seq),m["secondary_mass_kg"][label];rtol=1e-12) &&
                isapprox(h,b;rtol=1e-12) && isapprox(heat,inc[k];rtol=1e-12) &&
                isapprox(engine,out[k];rtol=1e-12) || throw(ArgumentError("secondary enthalpy trajectory differs"))
            haskey(m,"service_model") && inc[k]==out[pipe] ||
                throw(ArgumentError("secondary inlet differs from return meter"))
        end
        rotor || startswith(k,"return/") || secondary || k=="cold" || throw(ArgumentError("unknown service store"))
        slope=get(m,"cold_slope_J_K2",0.)
        reference=get(m,"cold_reference_K",a)
        factor=coefficients[k]*(rotor ? (a+b)/2 : 1.)+(k=="cold" ? slope*((a+b)/2-reference) : 0.)
        # Integrated increments can be smaller than one ulp of the
        # absolute state. Bound only the endpoint subtraction roundoff.
        resolution=8n*factor*eps(max(a,b))
        abs(factor*(b-a)-v)<=resolution+1e-12*abs(v) ||
            throw(ArgumentError("service endpoint energy mismatch at $k"))
        abs(inc[k]-out[k]-v)<=1e-12*max(abs(inc[k]),abs(out[k]),abs(v),floatmin(Float64)) ||
            throw(ArgumentError("service store balance at $k"))
        if k=="cold"
            x=basis["cold_availability"]
            ambient=m["ambient_K"]
            expected=Plant.cold_enthalpy_step(a,v,coefficients[k],slope,reference,ambient).availability
            isfinite(ambient) && ambient>max(a,b) && isfinite(x) && sign(x)==-sign(v) &&
                isapprox(x,expected;rtol=1e-12,atol=0) || throw(ArgumentError("inconsistent cold availability"))
        else
            v==basis[k] || throw(ArgumentError("unreconciled service debit"))
        end
    end
    delivered=sum(v for (k,v) in inc if startswith(k,"return/"))
    isapprox(delivered,row["outlet_enthalpy_J"];rtol=1e-12,atol=0) ||
        throw(ArgumentError("external pipe and primary outlet differ"))
    haskey(m,"shaft_meters_J")==haskey(get(row,"loads_J",Dict()),"shaft_recharge") ||
        throw(ArgumentError("unmetered shaft recharge"))
    if haskey(m,"shaft_meters_J")
        drives=m["shaft_meters_J"]
        eq(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
        motors=power=0.
        rotors=filter(x->startswith(x,"rotor/"),other)
        !isempty(rotors) && length(drives)==5length(rotors) &&
            all(x->isfinite(x) && x>=0,values(drives)) || throw(ArgumentError("invalid motor measurements"))
        for k in rotors
            name=chopprefix(k,"rotor/")
            input=drives["motor_electric/"*name]
            shaft=drives["motor_shaft/"*name]
            generation=drives["generation/"*name]
            eq(input,shaft+drives["motor_loss/"*name]) && eq(inc[k],drives["turbomachinery/"*name]+shaft) &&
                (iszero(input) || iszero(out[k])) && (generation<=out[k] || eq(generation,out[k])) ||
                throw(ArgumentError("inconsistent shaft conversion at $k"))
            motors+=input
            power+=generation
        end
        eq(motors,row["loads_J"]["shaft_recharge"]) && eq(power,row["gross_J"]) ||
            throw(ArgumentError("motor or generator bus measurement differs"))
    end
    if haskey(row,"service_steps")
        service_phase_steps(row)
    end
    basis
end
