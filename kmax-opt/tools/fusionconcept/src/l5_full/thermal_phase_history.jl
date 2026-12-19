"""Thermal state declared on the materials of this exact installation.

Temperatures and heat capacities are inputs, never inferred from the
result of the stationary calculation. Temperature limits still apply at
every sample. Batch-specific material validation is a separate requirement.
"""
function thermal_cycle_cells(data,material,volumes)
    states=data["thermal_initialization"]
    length(material)==length(volumes) && !isempty(material) && Set(keys(states))==Set(material) ||
        throw(ArgumentError("thermal initialization must cover exactly the warm material set"))
    n=length(volumes)
    initial=zeros(n);capacity=zeros(n)
    lower=zeros(n);upper=zeros(n)
    for (name,init) in states
        m=data["materials"][name]
        T=init["initial_temperature_K"]
        cp=init["heat_capacity_J_kg_K"]
        ρ=m["density_kg_m3"]
        lo,hi=m["temperature_limits_K"]
        all(x->FusionConceptStage01.card_number(x) && x>0,(T,cp,ρ,lo,hi)) && lo<=T<=hi ||
            throw(ArgumentError("invalid initial thermal material state for $name"))
        for c in data["coolant_passages"]
            c["material"]==name || continue
            c["heat_capacity_J_kg_K"]==cp || throw(ArgumentError("different coolant storage and enthalpy coefficients"))
        end
        for i in eachindex(material)
            material[i]==name || continue
            capacity[i]=ρ*volumes[i]*cp
            initial[i]=T
            lower[i]=lo
            upper[i]=hi
        end
    end
    all(x->isfinite(x)&&x>0,capacity) || throw(ArgumentError("invalid extensive cell heat capacity"))
    (;initial,capacity,lower,upper)
end

function burn_step_plant_load(w,i,card)
    row=w.step_observations[i]
    bin=w.source_bins[i]
    dt=w.integration_step_s
    isapprox(row.time_start_s,bin.time_start_s;rtol=1e-12,atol=0) &&
        isapprox(row.time_end_s,bin.time_end_s;rtol=1e-12,atol=0) ||
        throw(ArgumentError("thermal load and neutron samples are out of phase"))
    n=length(card.transports)
    rates=if hasproperty(row,:shell_observations)
        [zone.neutron_count/dt for zone in row.shell_observations]
    elseif n==1
        [bin.neutron_count/dt]
    else
        throw(ArgumentError("unresolved spatial heating on multiple source regions"))
    end
    length(rates)==n && all(x->isfinite(x)&&x>=0,rates) &&
        isapprox(sum(rates)*dt,bin.neutron_count;rtol=1e-12,atol=0) ||
        throw(ArgumentError("time-resolved neutron heating differs from burn counts"))
    powers=Dict(k=>v/dt for (k,v) in row.boundary_J)
    ports=Dict(k=>v./dt for (k,v) in row.particle_ports)
    target=-powers["target_heat"]
    step=(;target_heat_W=target,target_heat_flux_W_m2=target/w.target_area_m2,
        w.target_area_m2,signed_boundary_powers_W=powers,signed_particle_ports_s=ports)
    external=reactor_burn_external_inputs(step)
    heat=reactor_surface_heat(step,card.grid,card.target_faces,card.wall_power_ports)
    warm=Plant.surface_heat_source(card.grid,heat.fluxes).heat_W.+card.plant.hydraulic.heat_W
    cold=0.
    timed=get(card,:timed_response,nothing)
    columns=timed===nothing ? card.transports : timed[i]
    length(columns)==length(rates) || throw(DimensionMismatch("thermal response bins"))
    for (transport,rate) in zip(columns,rates)
        iszero(rate) && continue
        transfer=Plant.transport_heat_source(transport,card.grid,rate;require_full_coverage=false,cell_map=card.cell_map)
        coil=sum(transport.regional_mean[1:2,card.winding_regions])*rate*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
        isapprox(sum(transfer.heat_W)+coil,transfer.total_transport_heat_W;rtol=1e-12,atol=0) ||
            throw(ArgumentError("nuclear heat coverage differs on a cycle step"))
        warm.+=transfer.heat_W
        cold+=coil
    end
    (;warm,cold,external)
end

function thermal_step_power(card,thermal,load,state,dt)
    card.has_dec && throw(ArgumentError("phase-resolved DEC input unavailable"))
    meters=Plant.primary_enthalpy_meters(thermal,card.primary_streams,card.channels)
    # Instantaneous response of the existing plant model. Retain a gap
    # for any unrepresented dynamics of the secondary cycle or cryostat.
    service=merge(card.services,(;load.external.auxiliary_deposited_W,load.external.fuel_feed_enthalpy_W))
    pump=card.plant.hydraulic.hydraulic_power_W+card.plant.external_hydraulic_power_W
    power=if state===nothing
        cycles=Plant.primary_brayton_cycles(thermal,card.primary_streams,meters;screening_mode=true)
        Plant.plant_power_balance(cycles,nothing;hydraulic_power_W=pump,coil_nuclear_heat_W=load.cold,
            service...,allow_infeasible_cycles=true)
    else
        service_power_step(card,meters,service,pump,load.cold,state,dt)
    end
    power.bop_feasible && power.balance.relative_defect<1e-6 || throw(DomainError(power.failure_reason,
        "unavailable phase electric balance"))
    power
end

function thermal_service_drift(samples,periodic)
    isempty(samples) && throw(ArgumentError("missing service history"))
    initial=first(samples).before
    isempty(initial) && throw(ArgumentError("missing service state"))
    previous=initial
    worst=0.
    for s in samples
        all(t->keys(t)==keys(initial),(s.before,s.after,s.incoming,s.outgoing,s.storage)) &&
            all(k->isapprox(s.before[k],previous[k];rtol=1e-12,atol=0),keys(initial)) ||
            throw(ArgumentError("discontinuous service history"))
        for (key,x) in s.after
            y=initial[key]
            all(v->FusionConceptStage01.card_number(v) && v>0,(x,y)) ||
                throw(ArgumentError("invalid observed service state"))
            # A periodic excursion is allowed between equal-phase samples.
            # Stationary operation must stay close throughout observation.
            periodic || (worst=max(worst,abs(x-y)/y))
        end
        previous=s.after
    end
    for (k,a) in initial
        b=previous[k]
        flux=sum(abs(s.incoming[k])+abs(s.outgoing[k]) for s in samples)
        drift=k=="cold" ? Float64(sum(Rational{BigInt}(s.incoming[k])-Rational{BigInt}(s.outgoing[k]) for s in samples)) :
            service_signed_energy(s.storage[k] for s in samples)
        all(isfinite,(flux,drift)) || throw(ArgumentError("nonfinite service history"))
        worst=max(worst,abs(b-a)/a,abs(drift)/max(flux,floatmin(Float64)))
    end
    worst
end

# Keep equal-phase states and actual increments. Normalizing the reset by
# the heat exchanged over a cycle prevents a large cold mass from hiding a
# repeated energy withdrawal.
function thermal_phase_trajectory(load,clock,task,operator,cells;check_deadline=()->nothing,power_meter=nothing,service_state=nothing,steady_reference=nothing,preheat_end_s=nothing,reduce_fill=false,periodic_target=nothing)
    dt=operator.dt
    periodic=task!==nothing
    !periodic && service_state!==nothing && !isempty(service_state.schedule) &&
        throw(ArgumentError("phase-controlled loads require a declared cycle"))
    grid=if periodic
        FusionConceptStage01.Accounting.cycle_sample_grid(task,clock)
    elseif preheat_end_s!==nothing
        j=findall(t->isapprox(t,preheat_end_s;rtol=1e-12),clock)
        length(j)==1 && 1<only(j)<length(clock) || throw(ArgumentError("thermal clock misses preheat boundary"))
        (;indexes=[[1,only(j),length(clock)]],names=["preheat","observation"])
    else
        (;indexes=[[1,length(clock)]],names=["window"])
    end
    all(t->isapprox(t,dt;rtol=1e-12,atol=0),diff(clock)) ||
        throw(ArgumentError("inconsistent thermal sample spacing"))
    tol=periodic ? get(task,"reset_tolerance",1e-3) : 1e-3
    FusionConceptStage01.card_number(tol) && 0<tol<=1e-2 || throw(ArgumentError("invalid cycle tolerance"))
    length(cells.initial)==length(cells.capacity)==length(cells.lower)==length(cells.upper) &&
        all(cells.lower.<=cells.initial.<=cells.upper) ||
        throw(ArgumentError("thermal initial state is outside the declared domain"))
    reference=operator.system.reference_temperature_K
    T=cells.initial.-reference
    phases=Dict{String,Any}[]
    increments=Vector{Float64}[]
    meters=Vector{Float64}[]
    first_measured=periodic ? FusionConceptStage01.Accounting.first_observed_cycle(task) : 1
    first_grid=grid.indexes[first_measured]
    missing_electric=String[]
    worst_step=worst_storage=worst_rate=worst_port=worst_state=0.
    warm=periodic ? preheat_boundary(task) : preheat_end_s
    handoff=nothing
    total_heat=zeros(length(T))
    service_worst=service_phase_drift=target_error=0.
    if periodic_target!==nothing
        periodic && service_state!==nothing && warm!==nothing ||
            throw(ArgumentError("a periodic target requires a physical warmup and service state"))
    end
    mismatch(x)=maximum(abs.(x.-steady_reference)./steady_reference)
    thermal_error=steady_reference===nothing ? 0. : mismatch(cells.initial)
    absolute_storage=0.
    split_steady=!periodic && warm!==nothing && steady_reference!==nothing
    observation_heat=split_steady ? zero(total_heat) : nothing
    lowest=similar(T,0)
    highest=similar(T,0)
    reference_states=Dict{String,Float64}[]
    for (cycle,indexes) in pairs(grid.indexes)
        indexes.-first(indexes)==first_grid.-first(first_grid) ||
            throw(ArgumentError("thermal phase grids differ"))
        if periodic_target!==nothing && cycle>task["preheat_cycles"]
            target_error=max(target_error,periodic_handoff_defect(T.+reference,service_state,periodic_target))
        end
        change=zeros(length(T))
        activity=0.
        service_cycle=NamedTuple[]
        for j in eachindex(grid.names)
            a,b=indexes[j:j+1]
            energy=outlet=loss=storage=gross=rejected=imported=exported=0.
            uses=Dict{String,Float64}()
            minimum_margin=Inf
            measured=true
            if service_state!==nothing && !isempty(service_state.schedule)
                service_state=merge(service_state,(;phase=grid.names[j]))
            end
            grid_steps=Dict{String,Any}[]
            service_samples=NamedTuple[]
            service_steps=Dict{String,Any}[]
            observing=!split_steady || j==2
            if split_steady && observing
                lowest=T.+reference
                highest=copy(lowest)
            end
            for i in a:b-1
                check_deadline()
                inputs=load(i)
                restart=warm!==nothing && isapprox(clock[i],warm;rtol=1e-12,atol=0) ?
                    restore_preheat("thermal_service",clock[i],dt,(;T,service_state)) : nothing
                if restart!==nothing && last(restart)["read_existing"]
                    prior=(;T,service_state)
                    T,service_state=first(restart).T,first(restart).service_state
                    restart=(prior,last(restart))
                end
                result=Plant.thermal_implicit_step(operator,T,inputs.warm)
                total_heat.+=dt.*inputs.warm
                step=result.increment_K
                T=result.relative_temperature_K
                change.+=step
                if steady_reference!==nothing && observing
                    if split_steady
                        observation_heat.+=dt.*inputs.warm
                        lowest.=min.(lowest,result.temperature_K)
                        highest.=max.(highest,result.temperature_K)
                    else
                        thermal_error=max(thermal_error,mismatch(result.temperature_K))
                    end
                    absolute_storage+=dot(cells.capacity,abs.(step))
                end
                margin=min(minimum(result.temperature_K.-cells.lower),minimum(cells.upper.-result.temperature_K))
                margin>=0 || throw(DomainError(margin,"transient thermal material limits exceeded"))
                minimum_margin=min(minimum_margin,margin)
                worst_step=max(worst_step,result.relative_defect)
                energy+=result.source_J
                outlet+=result.outlet_J
                loss+=result.boundary_J
                storage+=result.storage_change_J
                activity+=abs(result.source_J)+abs(result.outlet_J)+abs(result.boundary_J)
                electric=if power_meter!==nothing && isempty(missing_electric)
                    try
                        service_state===nothing ? power_meter(result,inputs) : power_meter(result,inputs,service_state)
                    catch err
                        err isa Union{ArgumentError,DomainError} || rethrow()
                        push!(missing_electric,"step $i: "*sprint(showerror,err))
                        nothing
                    end
                end
                if restart!==nothing && electric!==nothing && service_state!==nothing
                    q,handoff=restart
                    direct=Plant.thermal_implicit_step(operator,q.T,inputs.warm)
                    check=power_meter(direct,inputs,q.service_state)
                    snapshot(u,v)=(u.relative_temperature_K,u.increment_K,v.service_sample.after,
                        v.service_sample.incoming,v.service_sample.outgoing,v.loads,v.gross_electric_W)
                    preheat_overlap!(handoff,snapshot(result,electric),snapshot(direct,check))
                end
                boundary=[result.source_J,result.outlet_J,result.boundary_J]
                if electric===nothing
                    measured=false
                else
                    if service_state!==nothing
                        sample=electric.service_sample
                        service_state=electric.next_service_state
                        push!(service_samples,sample)
                        push!(service_steps,Dict{String,Any}("phase"=>grid.names[j],"cycle"=>cycle,
                                "start_s"=>clock[i],"end_s"=>clock[i+1],"dt_s"=>dt,
                                "gross_J"=>electric.gross_electric_W*dt,"outlet_enthalpy_J"=>result.outlet_J,
                                "loads_J"=>Dict(k=>v*dt for (k,v) in electric.loads),
                                "services"=>integrated_service_meters([sample])))
                        observing && push!(service_cycle,sample)
                        if cycle==first_measured
                            push!(reference_states,sample.after)
                        elseif cycle>first_measured
                            prior=reference_states[i-first(indexes)+1]
                            keys(prior)==keys(sample.after) || throw(ArgumentError("service state channels changed"))
                            for (k,x) in sample.after
                                service_phase_drift=max(service_phase_drift,abs(x-prior[k])/max(x,prior[k]))
                            end
                        end
                        for k in sort!(collect(keys(sample.storage)))
                            append!(boundary,(sample.incoming[k],sample.outgoing[k],sample.storage[k]))
                        end
                    end
                    net=electric.gross_electric_W-sum(values(electric.loads))
                    if warm!==nothing
                        meter=Dict{String,Any}("start_s"=>clock[i],"end_s"=>clock[i+1],
                            "gross_J"=>electric.gross_electric_W*dt,"draw_J"=>sum(values(electric.loads))*dt)
                        periodic || (meter["loads_J"]=Dict(k=>v*dt for (k,v) in electric.loads))
                        push!(grid_steps,meter)
                    end
                    imported+=max(0.,-net)*dt
                    exported+=max(0.,net)*dt
                    gross+=electric.gross_electric_W*dt
                    rejected+=electric.rejected_heat_W*dt
                    append!(boundary,(electric.gross_electric_W*dt,electric.rejected_heat_W*dt))
                    for k in sort!(collect(keys(electric.loads)))
                        uses[k]=get(uses,k,0.)+electric.loads[k]*dt
                        push!(boundary,electric.loads[k]*dt)
                    end
                end
                periodic && cycle>=first_measured || continue
                if cycle==first_measured
                    push!(increments,step)
                    push!(meters,boundary)
                else
                    k=i-first(indexes)+1
                    scale=max(norm(step,Inf),norm(increments[k],Inf),floatmin(Float64))
                    worst_rate=max(worst_rate,norm(step-increments[k],Inf)/scale)
                    count=min(length(boundary),length(meters[k]))
                    for meter in 1:count
                        x=boundary[meter];y=meters[k][meter]
                        worst_port=max(worst_port,abs(x-y)/max(abs(x),abs(y),floatmin(Float64)))
                    end
                end
            end
            row=Dict{String,Any}("cycle"=>cycle,"phase"=>grid.names[j],"start_s"=>clock[a],"end_s"=>clock[b],
                "source_J"=>energy,"outlet_enthalpy_J"=>outlet,"thermal_loss_J"=>loss,"storage_change_J"=>storage,
                "minimum_material_margin_K"=>minimum_margin,"minimum_K"=>minimum(T)+reference,"maximum_K"=>maximum(T)+reference)
            if measured
                isempty(grid_steps) || (row["grid_steps"]=grid_steps)
                row["grid_import_J"]=imported
                row["grid_export_J"]=exported
                row["gross_J"]=gross
                row["rejected_J"]=rejected
                row["loads_J"]=uses
                row["net_J"]=gross-sum(values(uses))
                if service_state!==nothing
                    row["services"]=integrated_service_meters(service_samples)
                    isempty(service_steps) || (row["service_steps"]=service_steps)
                    check_service_meters(row,isempty(phases) ? nothing : last(phases)["services"])
                end
            end
            push!(phases,row)
        end
        activity>0 || throw(ArgumentError("no measured thermal activity"))
        cycle>=first_measured || continue
        if service_state!==nothing && isempty(missing_electric)
            # Check both endpoint state and drift per unit throughput to
            # resolve steady withdrawal from massive reservoirs.
            service_worst=max(service_worst,thermal_service_drift(service_cycle,periodic))
        end
        worst_storage=max(worst_storage,dot(cells.capacity,abs.(change))/activity)
        worst_state=max(worst_state,maximum(abs.(change)./cells.initial))
    end
    report=Dict{String,Any}("status"=>"finite_window","phases"=>phases,
        "initial_heat_capacity_J_K"=>sum(cells.capacity),
        "initial_enthalpy_relative_to_reference_J"=>dot(cells.capacity,cells.initial.-reference),
        "storage_change_J"=>sum(row["storage_change_J"] for row in phases),
        "maximum_step_balance_defect"=>worst_step,"electric_gaps"=>missing_electric,
        "all_electric_steps"=>power_meter!==nothing && isempty(missing_electric),
        "scope"=>"implicit primary heat balance, prescribed flow, fixed MC response, quasi-static secondary conversion")
    if service_state!==nothing && isempty(missing_electric)
        if hasproperty(service_state,:response)
            report["scope"]=replace(report["scope"],"quasi-static secondary conversion"=>
                "finite mixed secondary inventory, speed maps and integrated cold Cp")
        end
        report["scope"]*=", mixed return pipes, shaft inertia and cold thermal mass under prescribed controls"
        report["service_changes_J"]=service_interval_changes(phases).changes
        report["service_storage_defect"]=service_worst
        periodic && (report["service_same_phase_drift"]=service_phase_drift)
    end
    if periodic
        if periodic_target!==nothing
            target_error=max(target_error,periodic_handoff_defect(T.+reference,service_state,periodic_target))
            report["periodic_handoff_defect"]=target_error
        end
        worst=maximum((worst_state,worst_rate,worst_port,worst_storage,service_worst,service_phase_drift,target_error))
        merge!(report,Dict("status"=>worst<=tol ? "computed" : "not_met",
            "state_defect"=>worst_state,"rate_defect"=>worst_rate,"port_defect"=>worst_port,
            "inventory_defect"=>worst_storage,"reset_tolerance"=>tol))
    end
    if steady_reference!==nothing
        if split_steady
            # The transient is never initialized from the comparison solve.
            # Use the mean of the actual observed cell loads, not startup heat.
            check_deadline()
            system=operator.system
            heat_W=observation_heat./(last(clock)-clock[first_grid[2]])
            change_W=heat_W.-system.heat_W
            steady=Plant.solve_thermal(merge(system,(;heat_W,b=system.b.+change_W,
                shifted_b=system.shifted_b.+change_W));reduce_fill)
            steady.relative_linear_residual<1e-6 && steady.balance.relative_defect<1e-6 &&
                all(cells.lower.<=steady.temperature_K.<=cells.upper) ||
                throw(ArgumentError("invalid observed stationary thermal reference"))
            ref=steady.temperature_K
            thermal_error=maximum(max.(abs.(lowest.-ref),abs.(highest.-ref))./ref)
            report["observation_outlet_reference_W"]=steady.outlet_enthalpy_rise_W
            report["observation_reference_residual"]=steady.relative_linear_residual
        end
        report["overlap_temperature_error"]=thermal_error
        report["overlap_storage_fraction"]=absolute_storage/max(norm(split_steady ? observation_heat : total_heat,1),floatmin(Float64))
    end
    handoff===nothing || (report["preheat"]=handoff)
    (;report,total_heat)
end

# A periodic backward Euler orbit has A*mean(T) = mean(rhs). Solve
# this sparse system once, then infer the initial offset from the mean
# cumulative increment of the actual stepper. No subtraction of two
# absolute temperature fields is used to judge a small storage drift.
function periodic_thermal_start(w,task,card,op,cells,state,times)
    grid=FusionConceptStage01.Accounting.cycle_sample_grid(task,times)
    ix=grid.indexes[1+task["preheat_cycles"]]
    loads=[burn_step_plant_load(w,i,card) for i in first(ix):last(ix)-1]
    phases=[grid.names[j] for j in eachindex(grid.names) for _ in ix[j]:ix[j+1]-1]
    system=op.system
    avg=sum(x.warm for x in loads)/length(loads)
    mean_T=Plant.thermal_factor(system.A,get(card,:reduce_thermal_fill,false))\((system.shifted_b.-system.heat_W).+avg)
    start=copy(mean_T)
    for iteration in 1:10
        delta=zeros(length(start))
        offsets=zero(delta)
        rows=NamedTuple[]
        activity=0.
        for (x,phase) in zip(loads,phases)
            card.check_deadline()
            t=Plant.thermal_implicit_step(op,start.+delta,x.warm)
            delta.+=t.increment_K
            offsets.+=delta
            activity+=abs(t.source_J)+abs(t.outlet_J)+abs(t.boundary_J)
            meters=Plant.primary_enthalpy_meters(t,card.primary_streams,card.channels)
            push!(rows,(;phase,meters,x.cold))
        end
        activity>0 || throw(ArgumentError("unresolved warm cycle"))
        drift=dot(cells.capacity,abs.(delta))
        if drift<1e-10*activity
            initial=start.+system.reference_temperature_K
            all(cells.lower.<=initial.<=cells.upper) || throw(DomainError(extrema(initial),"periodic wall outside limits"))
            services=periodic_service_start(card,state,rows,op.dt)
            proof=Dict("reference_cycle"=>task["preheat_cycles"]+1,"iterations"=>iteration,
                "warm_residual_J"=>drift,"warm_relative_residual"=>drift/activity,
                "cold_relative_residual"=>services.cold_residual,"loop_relative_residuals"=>services.residuals,
                "dispatch"=>services.dispatch,"lift_duty"=>services.cold_duty,"generator_duty"=>services.duties)
            return (;cells=merge(cells,(;initial)),state=services.initial,proof)
        end
        start=mean_T.-offsets./length(loads)
    end
    throw(ArgumentError("unresolved primary thermal periodic map"))
end

# Compare the *advanced* cell temperatures and independent actuator states.
# The reference orbit supplies control duties, never initial enthalpy or spin.
function periodic_handoff_defect(temperatures,state,target)
    relative(x,y)=abs(x-y)/max(abs(x),abs(y),floatmin(Float64))
    expected=target.state
    keys(state.loops)==keys(expected.loops)==keys(state.response.h)==keys(expected.response.h) ||
        throw(ArgumentError("periodic service loops changed"))
    length(temperatures)==length(target.cells.initial) || throw(DimensionMismatch("periodic thermal grid changed"))
    worst=max(maximum(relative.(temperatures,target.cells.initial)),relative(state.T,expected.T))
    for (name,s) in state.loops
        t=expected.loops[name]
        worst=max(worst,relative(s.rise,t.rise),relative(s.spin_J,t.spin_J),
            relative(state.response.h[name],expected.response.h[name]))
    end
    isfinite(worst) || throw(ArgumentError("invalid thermal or service handoff"))
    worst
end

function reactor_thermal_cycle_audit(w,task,card)
    system=card.plant.thermal.system
    cells=thermal_cycle_cells(card.data,card.material,card.grid.volumes_m3)
    # Follow the installed mesh's sparse ordering for the transient solve too.
    op=Plant.thermal_time_operator(system,cells.capacity,w.integration_step_s;
        reduce_fill=get(card,:reduce_thermal_fill,false))
    times=[w.time_start_s;[r.time_end_s for r in w.step_observations]]
    state=service_initial_state(card.data,card.services)
    seed=if get(card.data,"periodic_initialization",false)
        periodic_thermal_start(w,task,card,op,cells,state,times)
    end
    if seed!==nothing
        state=merge(state,(;schedule=seed.state.schedule))
        seed.proof["installed_to_target_defect"]=periodic_handoff_defect(cells.initial,state,seed)
    end
    result=thermal_phase_trajectory(i->burn_step_plant_load(w,i,card),times,task,op,cells;
        check_deadline=card.check_deadline,service_state=state,periodic_target=seed,reduce_fill=get(card,:reduce_thermal_fill,false),
        preheat_end_s=get(get(card.data,"steady_overlap",Dict()),"preheat_end_s",nothing),
        steady_reference=task===nothing && haskey(card.data,"steady_overlap") ? card.plant.thermal.temperature_K : nothing,
        power_meter=(thermal,input,state=nothing)->thermal_step_power(card,thermal,input,state,w.integration_step_s))
    expected=system.heat_W.*w.duration_s
    heat_defect=norm(result.total_heat.-expected,1)/max(norm(expected,1),floatmin(Float64))
    heat_defect<1e-12 || throw(DomainError(heat_defect,"thermal steps do not integrate to the same cell heat inputs"))
    if seed!==nothing
        result.report["periodic_start"]=seed.proof
        result.report["scope"]=replace(result.report["scope"],"fixed MC response"=>"birth-weighted group MC on each burn step")
    end
    result.report["mapped_heat_defect"]=heat_defect
    result.report
end
