using LinearAlgebra: I, LAPACKException, SingularException, pinv

const PULSE_SHOOTING_TOLERANCE=1e-9
const PULSE_SHOOTING_ITERATIONS=12
const PULSE_SHOOTING_BACKTRACKS=8

function pulse_initial_coordinates(plan,reference_radius,axial_reference)
    index=plan.state_index
    state(name)=get(plan.state_blocks_by_id,"semantic_state_"*name,nothing)
    coordinate(name)=only(state(name).value_range)
    liner=coordinate("liner_heat")
    displacement=coordinate("liner_displacement")
    axial=state("compressed_axial_field")===nothing ? nothing : coordinate("compressed_axial_field")
    blocks=[b for b in index.blocks if b.rate_range!==nothing]
    differential=reduce(vcat,[collect(b.value_range) for b in blocks];init=Int[])
    conversion=reduce(vcat,[fill(b.rate_conversion,length(b.value_range)) for b in blocks];init=Float64[])
    free=findall(i->i!=liner && i!=axial,differential)
    rates=reduce(vcat,[collect(b.rate_range) for b in blocks];init=Int[])
    (;liner,displacement,reference_radius,axial,axial_reference,coordinates=differential[free],differential,conversion,rates)
end

pulse_radius(coords,y)=coords.reference_radius+y[coords.displacement]

function pulse_axial_energy_offset(coords,y)
    displacement=y[coords.displacement]
    # Equivalent to Eref * ((rref/r)^2 - 1), evaluated without cancellation.
    -coords.axial_reference*displacement*(2*coords.reference_radius+displacement)/pulse_radius(coords,y)^2
end

function pulse_static_guess(config,scenario,candidate,plan;tol,max_iterations,check_deadline)
    stationary=deepcopy(config)
    delete!(stationary,"radial_dynamics")
    retain_compatible_mechanism_modules!(stationary)
    data,_=concept_shell_input(stationary,scenario)
    base=compile_plasma_concept(data).candidate
    base_plan=build_execution_plan(base)
    prepared=solve_steady(base;plan=base_plan,tolerance=tol,max_iterations,
        on_accepted_iteration=(_...)->check_deadline())
    guess=initial_state(candidate)
    prepared.status==:converged || return guess
    for block in plan.state_index.blocks
        prior=get(base_plan.state_blocks_by_id,block.operator_id,nothing)
        prior===nothing && continue
        block.role==prior.role && block.unit==prior.unit && length(block.value_range)==length(prior.value_range) || continue
        guess[block.value_range].=prepared.y[prior.value_range]
    end
    guess
end

function pulse_mean_state(candidate,plan,period,coordinates,y0;tol,max_iterations,check_deadline)
    c=coordinates
    anchor(ev)=(ev.y[c.axial]-pulse_axial_energy_offset(c,ev.y))/c.axial_reference
    resources=c.axial===nothing ? (;) : (;resource_residuals=ev->[anchor(ev)],
        resource_acceptance=ev->abs(anchor(ev))<=tol)
    # The declared sin² envelope has mean one half. This solve supplies only
    # a starting guess for shooting on the original time-dependent graph.
    solve_steady(candidate;plan,y0,time=period/4,tolerance=tol,max_iterations,
        fixed_state_indices=[c.liner],on_accepted_iteration=(_...)->check_deadline(),resources...)
end

function pulse_run_on_grid(candidate,plan,start,grid,cycles;tol,max_iterations,progress,dt,step_method=:backward_euler,
        waveform=nothing,capture_step_traces=true,search_jacobians=nothing)
    phase=last(grid)
    stops=[k*phase+t for k in 0:cycles-1 for t in grid]
    end_time=pop!(stops)
    step_state_guess=if waveform===nothing
        nothing
    else
        times=getproperty.(waveform,:time)
        roundoff=32eps(phase)
        function guess(t)
            relative=mod(t,phase)
            relative<=roundoff && (relative=phase)
            i=searchsortedfirst(times,relative-roundoff)
            i<=length(times) && abs(times[i]-relative)<=roundoff ? waveform[i].evaluation : nothing
        end
    end
    on_step_linearization=if search_jacobians===nothing
        nothing
    else
        function record(_step,time,J,_state,_residual,rows,_acceptance,_previous,columns,basis)
            size(J,2)==length(columns)==length(basis) &&
                all(i->basis[i].indices==[i] && basis[i].weights==[1.0],eachindex(basis)) || return
            search_jacobians[time]=(;J,rows,columns)
        end
    end
    solve_trajectory(candidate;plan,y0=start.y,initial_evaluation=start,start_time=start.time,
        dt,end_time,time_stops=stops,restart_width_at_time_stops=true,adaptive=true,tolerance=tol,max_iterations,
        step_error_tolerance=1e-6,on_search_progress=progress,step_method,step_state_guess,capture_step_traces,on_step_linearization,
        bisect_time_intervals=step_method===:implicit_trapezoid,
        step_growth=step_method===:implicit_trapezoid ? 2.0 : 1.25)
end

function pulse_repeated_phase_grid(times,period)
    half=period/2
    # The sin² envelope is complementary one half-period apart. Pair the
    # actual step widths so quadrature of that input retains its stated mean.
    roundoff=32eps(period)
    first_half=Float64[]
    for t in sort!([mod(time,half) for time in times])
        (t<=roundoff || half-t<=roundoff) && continue
        (isempty(first_half) || t-last(first_half)>roundoff) && push!(first_half,t)
    end
    push!(first_half,half)
    [first_half;first_half.+half]
end

pulse_same_grid(a,b,period)=length(a)==length(b) && maximum(abs.(a.-b))<=32eps(period)

function pulse_shooting_direction(mapping,residual,z,lower,upper)
    free=collect(eachindex(z))
    step=zeros(length(z))
    while !isempty(free)
        step[free].=-(pinv(mapping[:,free];rtol=1e-10)*residual)
        outward=filter(i->(z[i]<=lower[i]+16eps(z[i]) && step[i]<0) ||
            (z[i]>=upper[i]-16eps(z[i]) && step[i]>0),free)
        isempty(outward) && break
        step[outward].=0
        setdiff!(free,outward)
    end
    step
end

function pulse_shooting_secant!(mapping,displacement,change)
    denominator=dot(displacement,displacement)
    denominator>0 && (mapping .+= (change.-mapping*displacement)*transpose(displacement)/denominator)
    mapping
end

function pulse_anderson_direction(history,residual)
    isempty(history) && return copy(residual)
    displacement=hcat(getproperty.(history,:displacement)...)
    change=hcat(getproperty.(history,:change)...)
    residual-(displacement+change)*(pinv(change;rtol=1e-9)*residual)
end

function pulse_period_tangent(candidate,plan,start,trajectory,coords,scales,lower,upper,check_deadline;
        search_jacobians=nothing)
    c=coords.coordinates
    sensitivity=zeros(length(scales),length(c))
    for (j,i) in enumerate(c)
        sensitivity[i,j]=1
    end
    if coords.axial!==nothing
        r,a=coords.displacement,coords.axial
        # The initial axial energy lies on the fixed frozen-flux manifold.
        total_energy=coords.axial_reference+start.y[a]
        sensitivity[a,:].=(-2total_energy*scales[r]/(pulse_radius(coords,start.y)*scales[a])).*sensitivity[r,:]
    end
    trapezoid=first(trajectory).step_method===:implicit_trapezoid
    d=coords.differential
    mass=trapezoid ? Solvers._law_constant_storage_rate_columns(candidate,plan,start,scales) : nothing
    column_rows=trapezoid ? Solvers._law_jacobian_column_rows(candidate,plan,start) : nothing
    function linearization(point,rate_width)
        z=point.y./scales
        rows=Solvers.residual_row_scales(candidate,point;plan)
        function residual(q,implicit_rates)
            y=q.*scales
            rates=copy(point.ydot)
            if implicit_rates
                rates[coords.rates].+=(q[d].-z[d]).*scales[d].*coords.conversion./rate_width
            end
            assemble_residual(candidate,rates,y,point.time;plan,residual_trial=true,capture_traces=false).residual./rows
        end
        base=residual(z,false)
        diff(f)=Solvers._law_scaled_jacobian(f,z,base;lower_bounds=lower,upper_bounds=upper,column_rows)
        fixed_rates=diff(q->residual(q,false))
        if mass===nothing
            current=diff(q->residual(q,true))
            return (;current,fixed_rates,rate_increment=current-fixed_rates)
        end
        rate_increment=mass./(rows.*rate_width)
        (;current=fixed_rates+rate_increment,fixed_rates,rate_increment)
    end
    rate_sensitivity=if trapezoid
        # The shooting coordinates specify the initial differential values.
        # Differentiate the DAE consistency solve for algebraic values and rates.
        width=(first(trajectory).time-start.time)/2
        jac=linearization(start,width)
        algebraic=setdiff(eachindex(scales),d)
        unknowns=copy(jac.fixed_rates)
        unknowns[:,d].=jac.rate_increment[:,d]
        consistent=unknowns\(-jac.fixed_rates*sensitivity)
        sensitivity[algebraic,:].=consistent[algebraic,:]
        consistent[d,:]./width
    else
        nothing
    end
    previous_time=start.time
    for step in trajectory
        check_deadline()
        point=step.evaluation
        dt=point.time-previous_time
        previous_time=point.time
        width=trapezoid ? dt/2 : dt
        cached=mass===nothing || search_jacobians===nothing ? nothing : get(search_jacobians,point.time,nothing)
        jac=if cached===nothing
            linearization(point,width)
        else
            # This optional matrix is used only for a preparation direction.
            # Its rate column uses the actual width and generated storage equation.
            rows=Solvers.residual_row_scales(candidate,point;plan)
            current=cached.J.*(cached.rows./rows).*permutedims(scales./cached.columns)
            (;current,rate_increment=mass./(rows.*width))
        end
        previous=sensitivity
        incoming=copy(previous)
        trapezoid && (incoming[d,:].+=width.*rate_sensitivity)
        sensitivity=jac.current\(jac.rate_increment*incoming)
        trapezoid && (rate_sensitivity=(sensitivity[d,:].-previous[d,:])./width.-rate_sensitivity)
    end
    sensitivity[c,:]-I
end

function solve_concept_pulse(compilation,plan,config,scenario;nominal_state,nominal_grid=nothing,nominal_mean=nothing,
        tol,max_iterations,progress,check_deadline)
    candidate=compilation.candidate
    cycle=compilation.model.physical_task["cycle_evaluation"]
    phase=cycle["phase_edges_s"][2:end]
    period=last(phase)
    parameters=compilation.model.parameters
    axial_reference=haskey(parameters,"radial_axial_energy_reference") ? parameters["radial_axial_energy_reference"].value : nothing
    coords=pulse_initial_coordinates(plan,parameters["radial_reference_radius"].value,axial_reference)
    step_method=concept_pulse_step_method(config["radial_dynamics"])
    trapezoid=step_method===:implicit_trapezoid
    y0=nominal_state===nothing ? pulse_static_guess(config,scenario,candidate,plan;tol,max_iterations,check_deadline) : nominal_state
    mean=trapezoid && nominal_state!==nothing && nominal_mean===nothing ? nothing :
        pulse_mean_state(candidate,plan,period,coords,y0;tol,max_iterations=min(12,max_iterations),check_deadline)
    failure(reason,iterations)=(;start=nothing,solved=nothing,reason,iterations)
    mean_state=mean!==nothing && mean.status==:converged ? mean.y : nothing
    guess=copy(something(mean_state,y0))
    dt=config["run"]["step_s"]
    @debug "Starting periodic shooting" step_method mean_status=(mean===nothing ? :nominal_guess : mean.status)
    c=coords.coordinates
    lower,upper,reference=Solvers._law_bounds(plan.state_index)
    if trapezoid && nominal_state!==nothing && nominal_mean!==nothing && mean_state!==nothing
        # Center the warm displacement around this support's own mean DAE solution.
        guess[c].=clamp.(guess[c].+nominal_state[c].-nominal_mean[c],lower[c],upper[c])
    end
    full_scale=max.(reference,abs.(guess))
    scale=full_scale[c]
    scaled_lower,scaled_upper=lower[c]./scale,upper[c]./scale
    function phase_evaluation(z)
        check_deadline()
        y=copy(guess)
        y[c].=z.*scale
        if coords.axial!==nothing
            y[coords.axial]=pulse_axial_energy_offset(coords,y)
        end
        initialization_tolerance=trapezoid ? tol/8 : tol
        init=Solvers.consistent_initialize(candidate,plan;y0=y,tolerance=initialization_tolerance,max_iterations)
        init.status==:converged || throw(DomainError(z,"periodic initial DAE consistency failed: $(init.failure)"))
        init.evaluation
    end
    function period_map(start,trajectory;search_jacobians=nothing)
        try
            pulse_period_tangent(candidate,plan,start,trajectory,coords,full_scale,
                lower./full_scale,upper./full_scale,check_deadline;search_jacobians),nothing
        catch err
            (IR.is_physical_input_error(err) || err isa Union{SingularException,LAPACKException}) || rethrow()
            nothing,"periodic shooting tangent failed: $(sprint(showerror,err))"
        end
    end
    function cached_period_map(start,shot,search_jacobians)
        search_jacobians===nothing && return nothing
        coverage=count(step->haskey(search_jacobians,step.time),shot.trajectory)/length(shot.trajectory)
        coverage>=0.9 || return nothing
        proposal,_=period_map(start,shot.trajectory;search_jacobians)
        proposal!==nothing && all(isfinite,proposal) || return nothing
        @debug "Prepared period direction from step linearizations" coverage
        proposal
    end
    z=guess[c]./scale
    mapping=nothing
    exact_mapping=false
    has_period_tangent=false
    anchor=nothing
    pilot_fallback=nothing
    history=NamedTuple[]
    # A nominal grid is a proposal only. Every support repeats preparation and the strict audit.
    grid=trapezoid && nominal_grid!==nothing ? copy(nominal_grid) : copy(phase)
    previous_z=previous_residual=direction=nothing
    previous_merit=Inf
    damping=1.0
    for iteration in 1:PULSE_SHOOTING_ITERATIONS
        start=shot=residual=nothing
        merit=Inf
        grid_changed=false
        search_jacobians=trapezoid && mapping===nothing ? Dict{Float64,Any}() : nothing
        for backtrack in 0:PULSE_SHOOTING_BACKTRACKS
            z=previous_z===nothing ? z : clamp.(previous_z.+damping.*direction,scaled_lower,scaled_upper)
            start=try
                phase_evaluation(z)
            catch err
                IR.is_physical_input_error(err) || rethrow()
                @debug "Periodic trial initialization failed" iteration backtrack damping exception=err
                nothing
            end
            if start!==nothing
                shot=pulse_run_on_grid(candidate,plan,start,grid,1;tol,max_iterations,progress,dt,step_method,
                    capture_step_traces=!trapezoid,search_jacobians)
                if shot.status==:converged
                    @debug "Computed period trial radius" iteration radial_support=scenario["radial"] extrema_m=extrema(
                        pulse_radius(coords,s.y) for s in shot.trajectory)
                    times=getproperty.(shot.trajectory,:time)
                    new_grid=pulse_repeated_phase_grid(times,period)
                    if !pulse_same_grid(new_grid,grid,period)
                        if previous_z===nothing && pulse_same_grid(new_grid,times,period)
                            # The initial adaptive solve already found the paired
                            # grid. Keep its actual times for the period map.
                            grid=times
                        else
                            grid=new_grid
                            if previous_z===nothing
                                if trapezoid
                                    # The pilot map supplies only a guess for the new paired mesh.
                                    pilot=cached_period_map(start,shot,search_jacobians)
                                    final=shot.final_state[c]./scale
                                    if pilot===nothing
                                        z=final
                                    else
                                        correction=pulse_shooting_direction(pilot,final.-z,z,scaled_lower,scaled_upper)
                                        z=all(isfinite,correction) ? clamp.(z.+correction,scaled_lower,scaled_upper) : final
                                        pilot_fallback=final
                                    end
                                end
                            elseif !trapezoid || norm(shot.final_state[c]./scale.-z)>=previous_merit
                                z=previous_z
                            end
                            previous_z=previous_residual=direction=mapping=nothing
                            anchor=nothing
                            empty!(history)
                            exact_mapping=false
                            has_period_tangent=false
                            previous_merit=Inf
                            damping=1.0
                            grid_changed=true
                            @debug "Refined periodic step grid" iteration steps=length(grid) minimum_width=minimum(diff([0.0;grid]))
                            break
                        end
                    end
                    residual=shot.final_state[c]./scale.-z
                    merit=norm(residual)
                    merit<previous_merit && break
                    if previous_z!==nothing
                        # An unsuccessful trial still measures the tangent on
                        # this exact step grid. Keep the old iterate and revise
                        # its next search direction using that secant.
                        pulse_shooting_secant!(mapping,z.-previous_z,residual.-previous_residual)
                        direction=pulse_shooting_direction(mapping,previous_residual,previous_z,scaled_lower,scaled_upper)
                    end
                end
            end
            @debug "Periodic trial rejected" iteration backtrack damping merit status=(shot===nothing ? :initialization_failed : shot.status) final_time=(shot===nothing ? 0.0 : shot.final_time) failure=(shot===nothing ? nothing : shot.failure) residual_norm=(shot===nothing || isempty(shot.trajectory) ? Inf : last(shot.trajectory).residual_norm)
            previous_z===nothing && break
            damping*=0.5
        end
        grid_changed && continue
        if !isfinite(merit) || merit>=previous_merit
            if previous_z===nothing && pilot_fallback!==nothing
                z=pilot_fallback
                pilot_fallback=nothing
                continue
            end
            trapezoid && !exact_mapping && anchor!==nothing ||
                return failure("periodic shooting could not reduce the full period-map defect",iteration)
            mapping,reason=period_map(anchor.start,anchor.trajectory)
            reason===nothing || return failure(reason,iteration)
            exact_mapping=true
            direction=pulse_shooting_direction(mapping,previous_residual,previous_z,scaled_lower,scaled_upper)
            damping=1.0
            continue
        end
        pilot_fallback=nothing
        defect=norm(residual,Inf)
        @debug "Periodic shooting" iteration defect steps=length(grid) damping coordinate=c[argmax(abs.(residual))]
        if defect<=PULSE_SHOOTING_TOLERANCE
            # A new trajectory independently spans the complete audit window.
            # No preparation samples or endpoint corrections enter its ledger.
            solved=pulse_run_on_grid(candidate,plan,start,grid,cycle["cycles"];
                tol,max_iterations,progress,dt,step_method,
                waveform=trapezoid ? shot.trajectory : nothing)
            if trapezoid && solved.status===:converged
                audit_grid=pulse_repeated_phase_grid(getproperty.(solved.trajectory,:time),period)
                if !pulse_same_grid(audit_grid,grid,period)
                    grid=audit_grid
                    previous_z=previous_residual=direction=mapping=anchor=nothing
                    previous_merit=Inf
                    exact_mapping=false
                    has_period_tangent=false
                    empty!(history)
                    damping=1.0
                    @debug "Paired audit added accepted intervals" iteration steps=length(grid)
                    continue
                end
            end
            return (;start,solved,grid,mean_state,reason=nothing,iterations=iteration)
        end
        if !trapezoid && mapping===nothing
            mapping,reason=period_map(start,shot.trajectory)
            reason===nothing || return failure(reason,iteration)
            exact_mapping=true
        elseif mapping===nothing
            # Initially try the measured end state as the next initial value.
            # Subsequent secants use only full-period defects on this mesh.
            mapping=-Matrix{Float64}(I,length(c),length(c))
            proposal=cached_period_map(start,shot,search_jacobians)
            if proposal!==nothing
                mapping=proposal
                has_period_tangent=true
            end
        elseif previous_z!==nothing
            displacement=z.-previous_z
            change=residual.-previous_residual
            pulse_shooting_secant!(mapping,displacement,change)
            if trapezoid && !exact_mapping && !has_period_tangent
                push!(history,(;displacement,change))
                length(history)>6 && popfirst!(history)
            end
        end
        direction=trapezoid && !exact_mapping && !has_period_tangent && previous_z!==nothing ? pulse_anderson_direction(history,residual) :
            pulse_shooting_direction(mapping,residual,z,scaled_lower,scaled_upper)
        all(isfinite,direction) || return failure("periodic shooting correction is nonfinite",iteration)
        damping=min(1.0,2damping)
        previous_z,previous_residual,previous_merit=z,residual,merit
        anchor=(;start,trajectory=shot.trajectory)
    end
    failure("periodic shooting did not reach a fixed point in the declared preparation iterations",PULSE_SHOOTING_ITERATIONS)
end
