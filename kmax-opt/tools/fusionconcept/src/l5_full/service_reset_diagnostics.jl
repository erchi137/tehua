# Legacy single-step primary histories can recover the prescribed flow
# from the as-installed passage cross section. A secondary flow is never
# inferred from the secondary inventory or from a phase-average power.
function service_primary_flow(data,name)
    pipes=filter(p->get(p,"primary_loop",p["name"])==name,data["coolant_passages"])
    isempty(pipes) && return nothing
    flow=0.
    for p in pipes
        all(k->haskey(p,k),("mean_velocity_m_s","lower_m","upper_m","axis")) || return nothing
        p["axis"] in 1:3 && length(p["lower_m"])==length(p["upper_m"])==3 || return nothing
        widths=p["upper_m"].-p["lower_m"]
        all(>(0),widths) || return nothing
        area=prod(widths[j] for j in 1:3 if j!=p["axis"])
        flow+=area*p["mean_velocity_m_s"]*data["materials"][p["material"]]["density_kg_m3"]
    end
    flow
end

function service_residence_bins(row,name,flow,secondary)
    m=row["services"]
    dt=row["end_s"]-row["start_s"]
    q=m["inputs_J"]["return/"*name]
    seq=if haskey(m,"residence_steps")
        m["residence_steps"][name]
    elseif m["samples"]==1 && flow!==nothing
        x=Dict("heat_J"=>q,"primary_kg"=>dt*flow,"dt_s"=>dt)
        secondary && haskey(m,"secondary_mass_kg") && (x["secondary_kg"]=m["secondary_mass_kg"][name])
        [x]
    else
        return nothing
    end
    same(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
    length(seq)==m["samples"] && same(sum(s["dt_s"] for s in seq),dt) &&
        same(sum(s["heat_J"] for s in seq),q) || throw(ArgumentError("residence step clock or heat differs"))
    for s in seq
        all(k->FusionConceptStage01.card_number(s[k]) && s[k]>0,("primary_kg","dt_s")) &&
            isfinite(s["heat_J"]) && same(s["dt_s"],dt/length(seq)) &&
            (flow===nothing || same(s["primary_kg"],s["dt_s"]*flow)) ||
            throw(ArgumentError("primary circuit flow or exposure differs"))
    end
    if secondary && haskey(m,"secondary_mass_kg")
        all(s->haskey(s,"secondary_kg") && isfinite(s["secondary_kg"]) && s["secondary_kg"]>0,seq) &&
            same(sum(s["secondary_kg"] for s in seq),m["secondary_mass_kg"][name]) ||
            throw(ArgumentError("secondary circuit transport differs"))
    elseif any(s->haskey(s,"secondary_kg"),seq)
        throw(ArgumentError("unbound secondary circuit transport"))
    end
    seq
end

# Compose u'=(1-d)u+b and h'=(1-f)h+c*u+g in chronological
# order. The small diagonal losses d,f are carried directly.
function service_residence_reset(rows,indices,name,loop,response,flow)
    pipe="return/"*name
    channel="secondary/"*name
    init=rows[first(indices)]["services"]["initial_state"]
    initial=init[pipe]-loop.inlet
    out=Dict{String,Any}("actual_initial_rise_K"=>initial,
        "actual_return_storage_J"=>service_stock_delta(view(rows,indices),pipe))
    bins=[service_residence_bins(rows[i],name,flow,response!==nothing) for i in indices]
    any(isnothing,bins) && return merge(out,Dict("status"=>"missing_primary_step_history"))
    secondary=response!==nothing && all(seq->all(x->haskey(x,"secondary_kg"),seq),bins)
    if response!==nothing
        out["actual_secondary_storage_J"]=service_stock_delta(view(rows,indices),channel)
    end
    spec=secondary ? response.contracts[name] : nothing
    d=b=f=c=g=0.
    for (i,seq) in zip(indices,bins)
        m=rows[i]["services"]
        isapprox(m["heat_capacity_J_K_or_inertia_kg_m2"][pipe],loop.mass*loop.cp;rtol=1e-12) ||
            throw(ArgumentError("return pipe capacity differs"))
        u=m["initial_state"][pipe]-loop.inlet
        h=secondary ? m["initial_state"][channel] : 0.
        secondary && m["heat_capacity_J_K_or_inertia_kg_m2"][channel]!=spec["mass_kg"] &&
            throw(ArgumentError("secondary inventory mass differs"))
        delivered=stored=held=0.
        for s in seq
            p=s["primary_kg"]; q=s["heat_J"]
            di=p/(loop.mass+p)
            d+=di*(1-d)
            b+=q/(loop.cp*(loop.mass+p))-di*b
            du=(q/loop.cp-p*u)/(loop.mass+p)
            u+=du
            stored+=loop.mass*loop.cp*du
            delivered+=p*loop.cp*u
            if secondary
                z=s["secondary_kg"]
                fi=-expm1(-z/spec["mass_kg"])
                scale=p*loop.cp/z
                c+=fi*(scale*(1-d)-c)
                offset=get(s,"inlet_offset_J_kg",0.)
                if haskey(s,"reference_J_kg")
                    isapprox(z,s["turbine_kg"];rtol=1e-12) &&
                        isapprox(scale*u+offset,s["heater_excess_J_kg"];rtol=1e-12) ||
                        throw(ArgumentError("secondary mass or inlet enthalpy differs"))
                end
                g+=fi*(scale*b+offset-g)
                f+=fi*(1-f)
                dh=fi*(scale*u+offset-h)
                h+=dh
                held+=spec["mass_kg"]*dh
            end
        end
        # Check the measured initial state replay before solving a new one.
        close(x,y)=isapprox(x,y;rtol=1e-12,atol=1e-12*max(abs(delivered),abs(m["inputs_J"][pipe])))
        close(delivered,m["outputs_J"][pipe]) && close(stored,m["storage_J"][pipe]) &&
            isapprox(loop.inlet+u,m["final_state"][pipe];rtol=1e-12) &&
            (!secondary || (close(held,m["storage_J"][channel]) &&
                isapprox(h,m["final_state"][channel];rtol=1e-12))) ||
            throw(ArgumentError("residence replay differs from measured storage"))
    end
    d>0 && isfinite(b) || throw(ArgumentError("unresolved primary return map"))
    u0=b/d
    u=u0
    h0=h=0.
    if secondary
        f>0 && all(isfinite,(c,g)) || throw(ArgumentError("unresolved secondary return map"))
        h0=h=(c*u0+g)/f
    end
    ulo=uhi=u
    hlo=hhi=h
    du_sum=dh_sum=0.
    for seq in bins,s in seq
        p=s["primary_kg"]
        du=(s["heat_J"]/loop.cp-p*u)/(loop.mass+p)
        u+=du
        du_sum+=du
        ulo=min(ulo,u);uhi=max(uhi,u)
        if secondary
            z=s["secondary_kg"]
            target=p*loop.cp*u/z+get(s,"inlet_offset_J_kg",0.)
            dh=-expm1(-z/spec["mass_kg"])*(target-h)
            h+=dh
            dh_sum+=dh
            hlo=min(hlo,target,h);hhi=max(hhi,target,h)
        end
    end
    merge!(out,Dict("status"=>secondary ? "conditional_two_store_map" : "primary_only",
        "return_diagonal_loss"=>d,"required_initial_rise_K"=>u0,"rise_shift_K"=>u0-initial,
        "replayed_final_rise_K"=>u,"return_reset_residual_J"=>du_sum*loop.mass*loop.cp,
        "return_within_limits"=>first(loop.limits)<=loop.inlet+ulo<=loop.inlet+uhi<=last(loop.limits)))
    if secondary
        limits=spec["enthalpy_limits_J_kg"]
        merge!(out,Dict("secondary_diagonal_loss"=>f,"secondary_coupling_J_kg_K"=>c,
            "secondary_offset_J_kg"=>g,"required_initial_secondary_J_kg"=>h0,
            "secondary_shift_J_kg"=>h0-init[channel],"replayed_final_secondary_J_kg"=>h,
            "secondary_reset_residual_J"=>dh_sum*spec["mass_kg"],
            "secondary_within_limits"=>first(limits)<=hlo<=hhi<=last(limits)))
    else
        out["secondary_gap"]=response===nothing ? "no finite secondary inventory" : "missing transported secondary mass"
    end
    out
end

# Minimise the largest absolute cycle displacement over one common
# motor fraction. Positive and negative envelopes are monotone in opposite
# directions. A flat envelope includes a shaft with no motor work.
function service_motor_minimax(lines,lo=0.,hi=1.)
    !isempty(lines) && 0<=lo<=hi<=1 &&
        all(x->isfinite(x.a) && isfinite(x.b) && x.b>=0,lines) ||
        throw(ArgumentError("invalid motor envelope"))
    residual(x,r)=x.a isa Rational ? Float64(x.a+x.b*Rational{BigInt}(r)) : muladd(x.b,r,x.a)
    difference(r)=sum(extrema(residual(x,r) for x in lines))
    left=lo
    right=hi
    if difference(left)>=0
        right=left
    elseif difference(right)<=0
        left=right
    else
        while nextfloat(left)<right
            mid=left+(right-left)/2
            if difference(mid)<0
                left=mid
            else
                right=mid
            end
        end
    end
    worst(r)=maximum(abs(residual(x,r)) for x in lines)
    scale=worst(left)<=worst(right) ? left : right
    Dict("scale"=>scale,"maximum_absolute_drift_J"=>worst(scale),
        "cycle_drift_J"=>[residual(x,scale) for x in lines])
end

function service_rotor_reset(rows,indices,name,loop,periodic)
    rotor="rotor/"*name
    speed=rows[first(indices)]["services"]["initial_state"][rotor]
    offset(v)=loop.inertia*(v-speed)*(v+speed)/2
    low,high=offset.(loop.speeds)
    lo=0.;hi=1.
    T=Rational{BigInt}
    a=b=electric=zero(T)
    available=false
    attainable=true
    lines=NamedTuple[]
    ca=cb=zero(T)
    for i in indices
        for step in get(rows[i],"service_steps",(rows[i],))
            m=step["services"]
            meters=get(m,"shaft_meters_J",nothing)
            motor=zero(T)
            if meters!==nothing
                available=true
                motor=T(meters["motor_shaft/"*name])
                electric+=T(meters["motor_electric/"*name])
            end
            # Anchor scale one to the actual signed rotor update. Taking
            # a difference of cumulative turbine and load totals here
            # would discard small work around a reversal.
            work=T(m["storage_J"][rotor])-motor
            a+=work
            b+=motor
            ca+=work
            cb+=motor
        end
        if iszero(b)
            attainable &= T(low)<=a<=T(high)
        else
            lo=max(lo,Float64((T(low)-a)/b,RoundUp))
            hi=min(hi,Float64((T(high)-a)/b,RoundDown))
        end
        if periodic && iszero(i%4)
            push!(lines,(;a=ca,b=cb))
            ca=cb=zero(T)
        end
    end
    attainable &= lo<=hi
    result=Dict{String,Any}("turbine_minus_demand_J"=>Float64(a),"motor_mechanical_J"=>Float64(b),
        "motor_electric_J"=>Float64(electric),"measured_drift_J"=>Float64(a+b),
        "phase_boundary_domain"=>attainable ? [lo,hi] : Float64[],
        "motor_status"=>!available ? "no_motor" : iszero(b) ? "zero_mechanical_work" : "metered")
    if !iszero(b)
        ratio=-a/b
        r=Float64(ratio)
        result["required_scale"]=r
        result["reset_residual_J"]=Float64(a+b*T(r))
        attainable && T(lo)<=ratio<=T(hi) && (result["conditional_motor_electric_J"]=Float64(ratio*electric))
    else
        result["reset_residual_J"]=Float64(a)
        attainable && iszero(a) && (result["conditional_motor_electric_J"]=Float64(electric))
    end
    if periodic
        result["common_scale"]=service_motor_minimax(lines)
        attainable && (result["speed_limited_common_scale"]=service_motor_minimax(lines,lo,hi))
    end
    result
end

"""Necessary net-electric ceilings conditional on the metered topology.

The fixed-control and hypothetical reset problems have different premises.
Neither is an achieved duty, a gain lower bound or an independent calibration.
"""
function service_observed_state(e,data,services)
    state=service_initial_state(data,services)
    state===nothing && throw(ArgumentError("missing service initialization"))
    proof=get(get(e,"thermal_cycle",Dict()),"periodic_start",nothing)
    active=get(data,"periodic_initialization",false)
    if !active
        proof===nothing || throw(ArgumentError("undeclared periodic service"))
        return state
    end
    dispatch=get(data,"periodic_dispatch","fixed")
    proof isa AbstractDict && get(proof,"dispatch",nothing)==dispatch && !isempty(state.schedule) ||
        throw(ArgumentError("missing periodic dispatch record"))
    schedule=service_dispatch_schedule(state,dispatch,get(proof,"lift_duty",nothing),get(proof,"generator_duty",nothing))
    merge(state,(;schedule))
end

function service_power_limits(e,data,services;has_dec)
    has_dec && throw(ArgumentError("direct conversion outside the thermal-only service bounds"))
    state=service_observed_state(e,data,services)
    periodic=haskey(e,"thermal_cycle")
    history=e[periodic ? "thermal_cycle" : "thermal_window"]
    history["all_electric_steps"]===true || throw(ArgumentError("incomplete electric service history"))
    rows=history["phases"]
    check_phase_inventory(rows,e["electric_inventory"],e["start_s"],e["end_s"])
    same(a,b)=FusionConceptStage01.card_number(a) && FusionConceptStage01.card_number(b) &&
        isapprox(a,b;rtol=1e-12,atol=0.)
    le(a,b)=a<=b || same(a,b)
    valid(x)=FusionConceptStage01.card_number(x) && x>=0
    if periodic
        kinetic=e["kinetic_cycle"]["phases"]
        length(rows)==length(kinetic) && iszero(length(rows)%4) ||
            throw(ArgumentError("missing complete kinetic cycles"))
    else
        [r["phase"] for r in rows] in (["window"],["preheat","observation"]) ||
            throw(ArgumentError("unrecognized thermal interval"))
    end
    fixed=if hasproperty(services,:fixed_services_W)
        Dict("fixed_services"=>services.fixed_services_W)
    else
        Dict("plant_utilities"=>services.utilities_W,"vacuum"=>services.vacuum_W,
            "tritium_processing"=>services.tritium_processing_W)
    end
    lead=get(services,:lead_electric_W,0.)
    lead>0 && (fixed["current_leads"]=lead)
    all(valid,values(fixed)) && valid(lead) && lead<=services.cold_static_heat_W ||
        throw(ArgumentError("invalid fixed services"))
    fixed_W=sum(values(fixed))
    hot=services.ambient_temperature_K
    cold_max=last(state.bounds)
    factor=hot/cold_max-1
    factor>0 && isfinite(factor) || throw(ArgumentError("missing refrigerator temperature limit"))
    ports=Set(["cold"])
    for name in keys(state.loops)
        push!(ports,"rotor/"*name,"return/"*name)
        hasproperty(state,:response) && push!(ports,"secondary/"*name)
    end
    samples=NamedTuple[]
    for (i,row) in pairs(rows)
        dt=row["end_s"]-row["start_s"]
        if periodic
            ref=kinetic[i]
            row["phase"]==ref["phase"]==("preparation","operation","recovery","reset")[mod1(i,4)] &&
                row["cycle"]==ref["cycle"]==cld(i,4) &&
                all(k->same(row[k],ref[k]),("start_s","end_s")) ||
                throw(ArgumentError("service phase clock differs from burn"))
        end
        check_grid_exchange(row)
        check_service_meters(row,i==1 ? nothing : rows[i-1]["services"])
        m=row["services"];loads=row["loads_J"]
        a=m["inputs_J"];b=m["outputs_J"]
        all(valid,values(loads)) && all(valid,values(a)) && all(valid,values(b)) &&
            Set(keys(a))==ports && same(m["ambient_K"],hot) &&
            all(k->first(state.bounds)<=m[k]["cold"]<=cold_max,("initial_state","final_state")) &&
            all(same(loads[k],dt*x) for (k,x) in fixed) &&
            same(get(loads,"current_leads",0.),lead*dt) &&
            same(m["heat_capacity_J_K_or_inertia_kg_m2"]["cold"],state.capacity) &&
            le(services.cold_static_heat_W*dt,a["cold"]) &&
            le(b["cold"]*factor,loads["cryogenic_refrigeration"]) ||
            throw(ArgumentError("unmatched fixed service or cold-side meters"))
        ctrl=isempty(state.schedule) ? nothing : state.schedule[row["phase"]]
        same(b["cold"],dt*(ctrl===nothing ? state.lift : ctrl.lift)) &&
            haskey(m,"shaft_meters_J")==!isnothing(ctrl) ||
            throw(ArgumentError("service controls differ from installed duty"))
        shaft=motor=heat=mechanical=0.
        for (name,loop) in state.loops
            rotor="rotor/"*name;pipe="return/"*name
            actual=b[rotor]
            if hasproperty(state,:response)
                bins=m["residence_steps"][name]
                !isempty(bins) && haskey(first(bins),"installation") ||
                    throw(ArgumentError("missing installed service specification"))
                spec=first(bins)["installation"]
                passages=filter(p->get(p,"primary_loop",p["name"])==name,data["coolant_passages"])
                !isempty(passages) && all(p->get(p,"cycle",nothing)==spec["parameters"],passages) &&
                    spec["secondary"]==state.response.contracts[name] &&
                    same(spec["reference_speed"],loop.reference_speed) &&
                    same(spec["reference_return_K"],loop.reference_return_K) &&
                    same(spec["inlet_K"],loop.inlet) && same(spec["mass"],loop.mass) &&
                    same(spec["cp"],loop.cp) || throw(ArgumentError("secondary specification differs from installation"))
            end
            same(actual,dt*(ctrl===nothing ? loop.demand : ctrl.controls[name].demand)) &&
                same(m["heat_capacity_J_K_or_inertia_kg_m2"][rotor],loop.inertia) &&
                all(k->first(loop.speeds)<=m[k][rotor]<=last(loop.speeds),("initial_state","final_state")) ||
                throw(ArgumentError("shaft duty outside installed control"))
            drive=a[rotor]
            if ctrl!==nothing
                meters=m["shaft_meters_J"]
                input=meters["motor_electric/"*name]
                same(input,ctrl.controls[name].electric_W*dt) &&
                    same(meters["motor_shaft/"*name],input*ctrl.controls[name].efficiency) ||
                    throw(ArgumentError("motor differs from declared control"))
                motor+=input
                drive=meters["turbomachinery/"*name]
            end
            le(drive,b[hasproperty(state,:response) ? "secondary/"*name : pipe]) ||
                throw(ArgumentError("shaft work exceeds thermal input"))
            mechanical+=drive;shaft+=actual;heat+=a[pipe]
        end
        le(row["gross_J"],shaft) || throw(ArgumentError("unmetered generator"))
        push!(samples,(;shaft,motor,heat,mechanical,lift=b["cold"],cold=a["cold"]))
    end
    flows=Dict(name=>service_primary_flow(data,name) for name in keys(state.loops))
    function interval(indices)
        start=rows[first(indices)]["start_s"];stop=rows[last(indices)]["end_s"]
        seconds=stop-start
        total(key)=sum(getproperty(samples[i],key) for i in indices)
        budget=total(:heat)/seconds-fixed_W
        cold=total(:cold)/seconds
        shaft=total(:shaft);motor=total(:motor);lift=total(:lift)
        upper=shaft-motor-fixed_W*seconds-factor*lift
        result=Dict{String,Any}("start_s"=>start,"end_s"=>stop,"shaft_output_J"=>shaft,"motor_electric_J"=>motor,
            "fixed_W"=>fixed_W,"lift_J"=>lift,"thermal_input_W"=>total(:heat)/seconds,"cold_input_W"=>cold,
            "fixed_control_net_upper_J"=>upper,"fixed_control_net_upper_W"=>upper/seconds,
            "rated_no_motor_same_lift_upper_W"=>sum(s.demand for s in values(state.loops))-fixed_W-factor*lift/seconds,
            "thermal_reset_net_upper_W"=>budget-factor*cold,
            "same_turbomachinery_reset_net_upper_W"=>total(:mechanical)/seconds-fixed_W-factor*cold)
        rotors=Dict(name=>service_rotor_reset(rows,indices,name,loop,periodic) for (name,loop) in state.loops)
        result["rotor_reset"]=rotors
        result["cold_storage_drift_J"]=service_interval_changes(view(rows,indices)).cold_J
        result["residence_reset"]=Dict(name=>service_residence_reset(rows,indices,name,loop,
            get(state,:response,nothing),flows[name]) for (name,loop) in state.loops)
        result["reset_scope"]="prescribed heat and flows, turbine work and generator demand frozen; phase boundaries only, no grid sign or coupled feasibility claim"
        if all(x->haskey(x,"conditional_motor_electric_J"),values(rotors))
            required=sum(x["conditional_motor_electric_J"] for x in values(rotors))
            generated=sum(rows[i]["gross_J"] for i in indices)
            result["rotor_reset_motor_electric_J"]=required
            result["rotor_reset_net_change_J"]=motor-required
            result["rotor_reset_same_generation_lift_upper_W"]=(generated-required-factor*lift)/seconds-fixed_W
        end
        if budget>=0
            result["maximum_break_even_cold_W"]=budget/factor
            cold>0 && (result["required_cold_limit_K"]=hot/(1+budget/cold))
        end
        result
    end
    out=Dict{String,Any}("status"=>"computed","ambient_K"=>hot,"cold_limit_K"=>cold_max,
        "scope"=>"thermal only, no additional generation; fixed controls or separately hypothetical reset of all service stores",
        "whole_window"=>interval(eachindex(rows)))
    if periodic
        out["cycles"]=[interval(i:i+3) for i in 1:4:length(rows)]
    end
    if haskey(e,"preheat_account")
        obs=e["preheat_account"]["observation"]
        i=only(findall(r->same(r["start_s"],obs["start_s"]),rows))
        i>1 && (!periodic || mod1(i,4)==1) && same(last(rows)["end_s"],obs["end_s"]) ||
            throw(ArgumentError("observation does not span full service intervals"))
        out["observation"]=interval(i:length(rows))
    end
    out
end

# Conditional shooting with the measured supply heat and phase loads held fixed.
# This never changes the submitted plant initialization or its verification state.
function service_periodic_axis(data,state,rows,name,max_iterations)
    loop=state.loops[name]
    spec=state.response.contracts[name]
    pipes=filter(p->get(p,"primary_loop",p["name"])==name,data["coolant_passages"])
    cycle=only(unique([p["cycle"] for p in pipes]))
    fields=("sink_K","compressor_inlet_K","low_pressure_Pa","high_pressure_Pa","turbine_efficiency",
        "compressor_efficiency","generator_efficiency","recuperator_effectiveness","minimum_pinch_K",
        "hot_side_pressure_loss_fraction","cold_side_pressure_loss_fraction")
    Set(keys(cycle))==Set(fields) || throw(ArgumentError("incomplete or unsupported cycle parameters"))
    pars=mainline_l5_fields(cycle,fields)
    flow=service_primary_flow(data,name)
    flow!==nothing && flow>0 || throw(ArgumentError("missing primary flow"))
    prior=service_residence_reset(rows,eachindex(rows),name,loop,state.response,flow)
    prior["return_within_limits"] || throw(DomainError(name,"periodic primary outside limits"))
    rise=prior["required_initial_rise_K"]
    initial=first(rows)["services"]["initial_state"]
    speed0=initial["rotor/"*name]
    first(loop.speeds)<=speed0<=last(loop.speeds) || throw(DomainError(speed0,"initial speed"))
    steps=map(rows) do row
        bin=only(service_residence_bins(row,name,flow,true))
        dt=bin["dt_s"]
        ctrl=state.schedule[row["phase"]].controls[name]
        history=row["services"]
        motors=history["shaft_meters_J"]
        isapprox(history["outputs_J"]["rotor/"*name],dt*ctrl.demand;rtol=1e-12) &&
            isapprox(motors["motor_electric/"*name],dt*ctrl.electric_W;rtol=1e-12) &&
            isapprox(motors["motor_shaft/"*name],dt*ctrl.electric_W*ctrl.efficiency;rtol=1e-12) ||
            throw(ArgumentError("step shaft dispatch differs"))
        m=(;inlet_K=loop.inlet,mass_flow_kg_s=flow,heat_W=bin["heat_J"]/dt)
        primary=service_return_step(merge(loop,(;rise)),m,dt)
        rise=primary.rise
        (;dt,ctrl,primary)
    end
    reference_h=secondary_reference(pars,loop,spec)
    offsets=zeros(length(steps))
    speeds=fill(speed0,length(steps))
    motor_J=sum(Rational{BigInt}((x.ctrl.electric_W*x.ctrl.efficiency)*x.dt) for x in steps)
    demand_J=sum(x.dt*x.ctrl.demand for x in steps)
    heat_J=sum(x.dt*x.primary.meter.heat_W for x in steps)
    for iteration in 1:max_iterations
        ports=[service_conversion_port(pars,x.primary.meter,spec,v) for (x,v) in zip(steps,speeds)]
        loss=b=0.
        for (j,(x,p)) in enumerate(zip(steps,ports))
            f=-expm1(-x.dt*p.flow_kg_s/spec["mass_kg"])
            loss+=f*(1-loss)
            b+=f*(p.heat/p.flow_kg_s+(iteration==1 ? p.nominal_h-reference_h : offsets[j])-b)
        end
        loss>0 && isfinite(b) || throw(ArgumentError("unresolved secondary map"))
        h=h0=b/loss
        deficit=zero(Rational{BigInt})
        for (x,p) in zip(steps,ports)
            z=service_conversion_step(p,spec,h,x.dt;reference_h)
            h=z.secondary.after
            deficit+=Rational{BigInt}(x.dt*(x.ctrl.demand-z.cycle.shaft_net_W))
        end
        # An out-of-range trial may update the speed track at a boundary,
        # but cannot be accepted as an interior solution.
        scale=iszero(motor_J) ? nothing : deficit/motor_J
        admissible=scale===nothing || 0<=scale<=1
        required=scale===nothing ? nothing : Float64(scale)
        r=required===nothing ? 0. : clamp(required,0.,1.)
        h=h0
        speed=speed0
        energy=loop.inertia*speed0^2/2
        drift=0.
        cumulative=zero(Rational{BigInt})
        trace=map(steps) do x
            (;dt,ctrl,primary)=x
            p=service_conversion_port(pars,primary.meter,spec,speed)
            (;secondary,cycle)=service_conversion_step(p,spec,h,dt;reference_h)
            h=secondary.after
            motor=merge(ctrl,(;electric_W=r*ctrl.electric_W))
            rotor=service_rotor_step(merge(loop,(;spin_J=energy)),cycle,ctrl.demand,motor,dt)
            energy=rotor.spin_J
            cumulative+=Rational{BigInt}(rotor.spin)
            drift=Float64(cumulative)
            speed=rotor.speed
            (;dt,primary,secondary,rotor,shaft_W=cycle.shaft_net_W,motor_J=motor.electric_W*dt,
                gross_J=ctrl.demand*(cycle.gross_electric_W/cycle.shaft_net_W)*dt)
        end
        secondary_J=service_signed_energy(x.secondary.storage for x in trace)
        primary_J=service_signed_energy(x.primary.storage for x in trace)
        shaft_J=sum(x.shaft_W*x.dt for x in trace)
        residual=max(abs(secondary_J)/heat_J,abs(primary_J)/heat_J,abs(drift)/max(demand_J,shaft_J))
        next=[x.secondary.speed for x in trace]
        updates=[x.secondary.offset for x in trace]
        stable=next==speeds && updates==offsets
        offsets=updates
        converged=admissible && residual<1e-12
        if converged || stable || iteration==max_iterations
            status=converged ? (required===nothing ? :balanced_no_motor : :conditional_periodic) :
                stable && !admissible ? :outside_motor_range_at_trial :
                stable && required===nothing ? :unbalanced_no_motor : :unresolved
            return (;status,converged,prior,iteration,required,r,h0,initial_h=initial["secondary/"*name],
                speed0,loss,primary_J,secondary_J,rotor_J=drift,shaft_J,residual,trace)
        end
        speeds=next
    end
end

# Single-step legacy receipts already contain the complete phase meter.
# A longer phase requires the individual production records; no subdivision.
function service_phase_steps(row)
    m=row["services"]
    if !haskey(row,"service_steps")
        m["samples"]==1 || throw(ArgumentError("missing individual service steps"))
        return [row]
    end
    steps=row["service_steps"]
    length(steps)==m["samples"]>0 || throw(ArgumentError("service sample count differs"))
    same(a,b)=isfinite(a) && isfinite(b) && isapprox(a,b;rtol=1e-12,atol=0)
    prior=nothing
    t=row["start_s"]
    imports=exports=0.
    for (i,x) in enumerate(steps)
        b=x["services"]
        x["phase"]==row["phase"] && x["cycle"]==row["cycle"] && !haskey(x,"service_steps") &&
            b["samples"]==1 && x["start_s"]==t && x["dt_s"]>0 &&
            same(x["end_s"]-t,x["dt_s"]) || throw(ArgumentError("service step clock differs"))
        t=x["end_s"]
        check_service_meters(x,prior)
        secondary=haskey(m,"secondary_mass_kg")
        secondary==haskey(b,"secondary_mass_kg")==any(k->startswith(k,"secondary/"),keys(b["initial_state"])) ||
            throw(ArgumentError("partial secondary inventory"))
        for k in ("heat_capacity_J_K_or_inertia_kg_m2","ambient_K")
            b[k]==m[k] || throw(ArgumentError("service step inventory differs"))
        end
        for k in ("cold_slope_J_K2","cold_reference_K")
            haskey(m,k)==haskey(b,k)==secondary && (!secondary || b[k]==m[k]) ||
                throw(ArgumentError("service cold law differs"))
        end
        keys(b["residence_steps"])==keys(m["residence_steps"]) &&
            all(only(v)==m["residence_steps"][k][i] && same(only(v)["dt_s"],x["dt_s"]) &&
                same(only(v)["heat_J"],b["inputs_J"]["return/"*k]) &&
                haskey(only(v),"secondary_kg")==secondary &&
                (!secondary || same(only(v)["secondary_kg"],b["secondary_mass_kg"][k])) for (k,v) in b["residence_steps"]) ||
            throw(ArgumentError("step throughput differs"))
        keys(x["loads_J"])==keys(row["loads_J"]) && all(v->isfinite(v) && v>=0,values(x["loads_J"])) &&
            all(v->isfinite(v) && v>=0,values(b["inputs_J"])) && all(v->isfinite(v) && v>=0,values(b["outputs_J"])) ||
            throw(ArgumentError("invalid step load"))
        net=x["gross_J"]-sum(values(x["loads_J"]))
        imports+=max(-net,0.)
        exports+=max(net,0.)
        if haskey(row,"grid_steps")
            g=row["grid_steps"][i]
            g["start_s"]==x["start_s"] && g["end_s"]==t && same(g["gross_J"],x["gross_J"]) &&
                same(g["draw_J"],sum(values(x["loads_J"]))) || throw(ArgumentError("grid step differs"))
        end
        prior=b
    end
    scale=max(row["gross_J"],sum(values(row["loads_J"])))
    t==row["end_s"] && first(steps)["services"]["initial_state"]==m["initial_state"] &&
        prior["final_state"]==m["final_state"] &&
        (!haskey(row,"grid_steps") || length(row["grid_steps"])==length(steps)) &&
        same(sum(x["gross_J"] for x in steps),row["gross_J"]) &&
        all(same(sum(x["loads_J"][k] for x in steps),v) for (k,v) in row["loads_J"]) &&
        abs(imports-row["grid_import_J"])<=1e-12scale && abs(exports-row["grid_export_J"])<=1e-12scale ||
        throw(ArgumentError("service phase bus differs"))
    for k in ("storage_J","inputs_J","outputs_J","shaft_meters_J","secondary_mass_kg","recharge_basis_J")
        haskey(m,k) || continue
        all(keys(x["services"][k])==keys(m[k]) for x in steps) ||
            throw(ArgumentError("service step channels differ"))
        for (q,v) in m[k]
            if (k=="storage_J" && q=="cold") || (k=="recharge_basis_J" && q=="cold_availability")
                # Each signed step was independently checked above. The net
                # cooling potential is evaluated on the physical enthalpy.
                T=Rational{BigInt}
                net=Float64(sum(T(x["services"]["inputs_J"]["cold"])-T(x["services"]["outputs_J"]["cold"]) for x in steps))
                initial=m["initial_state"]["cold"]
                expected=q=="cold" ? net : cold_phase_availability(initial,net,
                    m["heat_capacity_J_K_or_inertia_kg_m2"]["cold"],get(m,"cold_slope_J_K2",0.),
                    get(m,"cold_reference_K",initial),m["ambient_K"])
                same(expected,v) || throw(ArgumentError("cold phase enthalpy or availability differs"))
            elseif k in ("storage_J","recharge_basis_J")
                same(service_stock_delta((row,),q),v) ||
                    throw(ArgumentError("service signed storage accumulation differs"))
            else
                same(sum(x["services"][k][q] for x in steps),v) ||
                    throw(ArgumentError("service phase accumulation differs"))
            end
        end
    end
    steps
end

# The half-spaces are in phase lift powers (W). Each prefix k bounds
# sum_j(seconds[k,j]*lift[j]); the final prefix also supplies the equality.
function service_cold_domain(rows,state,services)
    initial=first(rows)["services"]["initial_state"]["cold"]
    slope=state.response.slope
    reference=state.response.reference
    ambient=services.ambient_temperature_K
    eta=services.cryogenic_second_law_efficiency
    0<eta<=1 || throw(ArgumentError("invalid refrigeration efficiency"))
    C=state.capacity+slope*(initial-reference)
    enthalpy(T)=(T-initial)*(C+slope*(T-initial)/2)
    lo,hi=enthalpy.(state.bounds)
    lo<=0<=hi && all(T->state.capacity+slope*(T-reference)>0,state.bounds) ||
        throw(ArgumentError("invalid cold domain"))
    phases=unique([x["phase"] for x in rows])
    seconds=zeros(BigFloat,length(phases))
    shape=[state.schedule[k].lift for k in phases]
    rating=state.lift
    total=fixed=drift=big"0.0"
    bounds=NamedTuple[]
    for x in rows
        b=x["services"]
        j=findfirst(==(x["phase"]),phases)
        dt=get(x,"dt_s",x["end_s"]-x["start_s"])
        input=b["inputs_J"]["cold"]
        lift=b["outputs_J"]["cold"]
        b["cold_slope_J_K2"]==slope && b["cold_reference_K"]==reference &&
            isapprox(lift,dt*shape[j];rtol=1e-12) && input>=dt*services.cold_static_heat_W*(1-1e-12) ||
            throw(ArgumentError("cold duty differs from installed plant"))
        old=Plant.cold_enthalpy_step(b["initial_state"]["cold"],b["storage_J"]["cold"],
            state.capacity,slope,reference,ambient)
        isapprox(lift*(ambient/old.mean_K-1)/eta,x["loads_J"]["cryogenic_refrigeration"];rtol=1e-12) ||
            throw(ArgumentError("refrigerator work differs"))
        seconds[j]+=dt
        total+=input
        fixed+=BigFloat(dt)*shape[j]
        drift+=b["storage_J"]["cold"]
        push!(bounds,(;seconds=copy(seconds),lower_J=total-hi,upper_J=total-lo,input_J=total))
    end
    duration=sum(seconds)
    mean=total/duration
    scale=iszero(fixed) ? nothing : total/fixed
    uniform=fill(mean,length(phases))
    fits(w)=all(b->b.lower_J<=sum(b.seconds.*w)<=b.upper_J,bounds)
    flat=fits(uniform)
    base=(;phases,bounds,required_J=total,lower_W=0.,upper_W=rating,minimum_average_W=mean,
        minimum_rating_W=flat ? mean : nothing,capacity_gap_W=mean-rating,fixed_drift_J=drift,
        shape_scale=scale,initial,lo,hi)
    mean>rating && return merge(base,(;status=:insufficient_capacity,steps=nothing))
    w=scale===nothing ? nothing : scale.*shape
    if w===nothing || maximum(w)>rating || !fits(w)
        flat || return merge(base,(;status=:other_shapes_unresolved,steps=nothing))
        w=uniform
        status=:uniform
    else
        status=:scaled_schedule
    end
    H=big"0.0"
    trace=map(rows) do x
        dt=get(x,"dt_s",x["end_s"]-x["start_s"])
        lift=w[findfirst(==(x["phase"]),phases)]*dt
        q=BigFloat(x["services"]["inputs_J"]["cold"])-lift
        T=initial+Plant.cold_enthalpy_step(initial,Float64(H),state.capacity,slope,reference,ambient).delta
        step=Plant.cold_enthalpy_step(T,Float64(q),state.capacity,slope,reference,ambient)
        H+=q
        lo<=H<=hi || throw(DomainError(H,"cold inventory outside limits"))
        (;storage_J=Float64(q),enthalpy_J=Float64(H),lift_J=Float64(lift),
            electric_J=Float64(lift)*(ambient/step.mean_K-1)/eta)
    end
    abs(H)<=1e-12total || throw(ArgumentError("cold reset residual"))
    merge(base,(;status,steps=trace,lift_W=w,residual_J=H))
end

function service_response_grid(rows,axes,cooling=nothing)
    map(eachindex(rows)) do i
        row=rows[i]
        loads=copy(row["loads_J"])
        haskey(loads,"shaft_recharge") && haskey(loads,"cryogenic_refrigeration") ||
            throw(ArgumentError("missing motor or refrigerator meter"))
        loads["shaft_recharge"]=sum(x.trace[i].motor_J for x in values(axes))
        gross_J=sum(x.trace[i].gross_J for x in values(axes))
        isapprox(gross_J,row["gross_J"];rtol=1e-12) || throw(ArgumentError("generation differs"))
        cold_J=row["services"]["storage_J"]["cold"]
        if cooling!==nothing
            cold_J=cooling[i].storage_J
            loads["cryogenic_refrigeration"]=cooling[i].electric_J
        end
        net_J=gross_J-sum(values(loads))
        (;phase=row["phase"],start_s=row["start_s"],end_s=row["end_s"],loads,gross_J,net_J,
            purchase_J=max(-net_J,0.),sale_J=max(net_J,0.),cold_J)
    end
end

function service_periodic_response(e,data,services,period::Integer;has_dec,max_iterations::Integer=6)
    1<=max_iterations<=8 || throw(ArgumentError("iteration budget"))
    service_power_limits(e,data,services;has_dec)
    state=service_observed_state(e,data,services)
    hasproperty(state,:response) && !isempty(state.schedule) || throw(ArgumentError("missing dynamic controls"))
    phases=filter(x->x["cycle"]==period,e["thermal_cycle"]["phases"])
    length(phases)==4 || throw(ArgumentError("missing cycle phases"))
    rows=reduce(vcat,service_phase_steps.(phases))
    cold=service_cold_domain(rows,state,services)
    axes=Dict(k=>service_periodic_axis(data,state,rows,k,max_iterations) for k in keys(state.loops))
    fuel=get(get(e,"tritium_cycle",Dict()),"phases",[])
    selected=filter(x->x["cycle"]==period,fuel)
    reserve_change_kg=length(selected)==4 && all(x[k]==p[k] for (x,p) in zip(selected,phases)
        for k in ("phase","start_s","end_s")) ? sum(x["reserve_change_kg"] for x in selected) : nothing
    base=(;axes,cold,reserve_change_kg)
    all(x->x.converged,values(axes)) || return merge(base,(;grid=nothing,reset_grid=nothing))
    grid=service_response_grid(rows,axes)
    reset_grid=cold.steps===nothing ? nothing : service_response_grid(rows,axes,cold.steps)
    merge(base,(;grid,reset_grid,phase_grid=service_grid_totals(grid),
        reset_phase_grid=reset_grid===nothing ? nothing : service_grid_totals(reset_grid)))
end

function service_grid_totals(grid)
    map(unique([s.phase for s in grid])) do phase
        steps=filter(s->s.phase==phase,grid)
        (;phase,gross_J=sum(x.gross_J for x in steps),net_J=sum(x.net_J for x in steps),
            purchase_J=sum(x.purchase_J for x in steps),sale_J=sum(x.sale_J for x in steps),
            cold_J=sum(x.cold_J for x in steps),
            loads=Dict(k=>sum(x.loads[k] for x in steps) for k in keys(first(steps).loads)))
    end
end
