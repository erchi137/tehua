function _law_check_trajectory_step(previous_evaluation,result,check_accepted_step)
    check_accepted_step !== nothing || return result
    result.status in (:converged,:balance_check_failed) || return result
    result.status == :balance_check_failed && result.evaluation === nothing && return result
    # The shared account accepts equation-converged samples. A refinement
    # failure can still have such an actual assembled sample; adapt its input
    # status only for this check and retain the original failed result below.
    account_sample=result.status == :balance_check_failed ?
        LawSolveResult(:converged,result.y,result.ydot,result.time,result.iterations,
            result.residual_norm,result.residual,result.evaluation,nothing,result.trace,result.step_method) : result
    checked = try
        check_accepted_step(previous_evaluation,account_sample)
    catch err
        (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
        (passed=false,reason="required prefix check failed: $(sprint(showerror,err))")
    end
    checked.passed && return result
    reason=String(checked.reason)
    result.status == :balance_check_failed && result.failure!==nothing &&
        (reason=String(result.failure)*"; "*reason)
    trace=copy(result.trace)
    push!(trace,(event=:required_prefix_check_failed,reason=reason))
    LawSolveResult(:balance_check_failed,result.y,result.ydot,result.time,
        result.iterations,result.residual_norm,result.residual,result.evaluation,reason,trace,result.step_method)
end

# Difference between the backward-Euler increment and the trapezoidal
# increment implied by the two computed endpoint rates. No extra solve.
function _law_backward_euler_step_error(index::StateIndex, previous::Evaluation, result::LawSolveResult)
    error=0.0
    dt=result.time-previous.time
    for block in index.blocks
        r=block.rate_range
        r===nothing && continue
        for (j,k,scale) in zip(block.value_range,r,block.reference_scale)
            state_scale=max(scale,abs(previous.y[j]),abs(result.y[j]))
            difference=0.5*dt*abs(result.ydot[k]-previous.ydot[k])/block.rate_conversion
            error=max(error,difference/state_scale)
        end
    end
    error
end

function _law_trapezoid_step_error(index,earlier,previous,result,refined)
    dt=result.time-previous.time
    error=0.0
    for block in index.blocks
        block.rate_range===nothing && continue
        for (j,k,scale) in zip(block.value_range,block.rate_range,block.reference_scale)
            state_scale=max(scale,abs(previous.y[j]),abs(result.y[j]))
            difference=if refined!==nothing
                # Retain the full step. Its leading error is four thirds of
                # the discrepancy between one full and two half steps.
                (4/3)*abs(refined.y[j]-result.y[j])
            else
                prior_dt=previous.time-earlier.time
                curvature=((result.ydot[k]-previous.ydot[k])/dt-
                    (previous.ydot[k]-earlier.ydot[k])/prior_dt)/(dt+prior_dt)
                dt^3/6*abs(curvature)/block.rate_conversion
            end
            error=max(error,difference/state_scale)
        end
    end
    error
end

function _law_check_time_error(result,tolerance,estimate)
    event=result.step_method===:implicit_trapezoid ? :implicit_trapezoid_step_error : :backward_euler_step_error
    push!(result.trace,(;event,estimate,tolerance))
    estimate<=tolerance && return result
    LawSolveResult(:step_error_exceeded,result.y,result.ydot,result.time,result.iterations,
        result.residual_norm,result.residual,result.evaluation,
        "estimated local time error $estimate exceeds $tolerance",result.trace,result.step_method)
end

"""Advance a candidate using the common implicit DAE step.

Supply either nominal `steps` or an explicit `end_time`. With `end_time`,
the adaptive solver treats `dt` as the proposed width for that window.
Interior `time_stops` are required accepted endpoints for adaptive integration.
With `restart_width_at_time_stops`, the next interval starts at the original
proposed width. `bisect_time_intervals` preserves nested endpoints when repeated
phase intervals are refined, with the same retry and local error checks.
"""
function solve_trajectory(candidate::Candidate; y0=initial_state(candidate),
                          start_time::Real=0.0, dt::Real, steps::Union{Integer,Nothing}=nothing,
                          end_time::Union{Real,Nothing}=nothing,time_stops::AbstractVector{<:Real}=Float64[],
                          restart_width_at_time_stops::Bool=false, step_growth::Real=1.25,
                          bisect_time_intervals::Bool=false,
                          tolerance::Real=1e-3, acceptance_tolerance::Real=tolerance,
                          max_iterations::Integer=30, adaptive::Bool=true,
                          min_dt::Union{Real,Nothing}=nothing, max_dt::Union{Real,Nothing}=nothing,
                          step_error_tolerance::Union{Real,Nothing}=nothing,
                          plan::Union{Nothing,LawExecutionPlan}=nothing,
                          linear_solver::Symbol=:dense_reference, scale_records::Union{Nothing,AbstractVector}=nothing,
                          on_accepted_step::Union{Nothing,Function}=nothing,
                          search_refinement::Union{Nothing,Function}=nothing,
                          check_accepted_step::Union{Nothing,Function}=nothing,
                          initial_evaluation::Union{Nothing,Evaluation}=nothing,
                          first_step_guess=nothing, parent_state_guess=nothing, step_state_guess=nothing,
                          on_step_linearization::Union{Nothing,Function}=nothing,
                          on_search_progress::Union{Nothing,Function}=nothing,
                          step_method::Symbol=:backward_euler,capture_step_traces::Bool=true,
                          compensate_inventories::Bool=false)
    linear_solver in (:dense_reference,:sparse_lu) || throw(ArgumentError("unsupported linear solver: $linear_solver"))
    isfinite(dt) && dt > 0 || throw(ArgumentError("trajectory dt must be finite and positive"))
    isfinite(step_growth) && 1<=step_growth<=2 || throw(ArgumentError("step growth must lie in [1, 2]"))
    (steps===nothing) != (end_time===nothing) ||
        throw(ArgumentError("supply exactly one of steps or end_time"))
    steps===nothing || steps>0 || throw(ArgumentError("trajectory steps must be positive"))
    min_dt===nothing || (isfinite(min_dt) && 0<min_dt<=dt) ||
        throw(ArgumentError("min_dt must lie in (0, dt]"))
    max_dt===nothing || (isfinite(max_dt) && max_dt>0 && (min_dt===nothing || min_dt<=max_dt)) ||
        throw(ArgumentError("max_dt must be finite, positive, and no smaller than min_dt"))
    width_locked=!isempty(numerical_step_contracts(candidate))
    width_locked && validate_numerical_step_contract(candidate,dt)
    adaptive &= !width_locked
    end_time===nothing || adaptive ||
        throw(ArgumentError("end_time requires an adaptive trajectory without a fixed step contract"))
    bisect_time_intervals && !adaptive && throw(ArgumentError("interval bisection requires adaptive integration"))
    execution = plan===nothing ? build_execution_plan(candidate) : plan
    execution.candidate===candidate || throw(ArgumentError("execution plan belongs to another Candidate"))
    index = execution.state_index
    y = Float64.(y0)
    length(y) == index.unknown_count || throw(DimensionMismatch("initial state length differs from graph"))
    t = Float64(start_time)
    require_implicit_step_method(step_method)
    trapezoid=step_method===:implicit_trapezoid
    trapezoid && search_refinement!==nothing && throw(ArgumentError("prefix search refinement uses backward Euler"))
    capture_step_traces || check_accepted_step===nothing || throw(ArgumentError("accepted step checks require step traces"))
    predictor_bounds=trapezoid ? _law_bounds(index) : nothing
    linearization_cache=trapezoid ? Ref{Any}(nothing) : nothing
    if step_error_tolerance!==nothing
        isfinite(step_error_tolerance) && step_error_tolerance>0 ||
            throw(ArgumentError("step_error_tolerance must be finite and positive"))
    end
    if trapezoid || step_error_tolerance!==nothing
        initial_evaluation!==nothing && initial_evaluation.candidate_id==candidate.id &&
            initial_evaluation.y==y && initial_evaluation.time==t &&
            length(initial_evaluation.ydot)==index.differential_count ||
            throw(ArgumentError("time error control requires the actual initial state and rate evaluation"))
        rows=residual_row_scales(candidate,initial_evaluation;plan=execution)
        norm(initial_evaluation.residual./rows,Inf)<=acceptance_tolerance ||
            throw(ArgumentError("time error control requires consistent initial rates"))
    end
    column_rows=trapezoid ? _law_jacobian_column_rows(candidate,execution,initial_evaluation) : nothing
    rate_columns=trapezoid ? _law_constant_storage_rate_columns(candidate,execution,initial_evaluation,ones(length(y))) : nothing
    previous_evaluation=initial_evaluation
    earlier_evaluation=nothing
    history = LawSolveResult[]
    nominal_dt=Float64(dt)
    stop_time=end_time===nothing ? t+steps*nominal_dt : Float64(end_time)
    isfinite(t) && isfinite(stop_time) && stop_time>t && t+nominal_dt>t ||
        throw(ArgumentError("trajectory time window is not representable"))
    stops=Float64.(time_stops)
    isempty(stops) || (adaptive && all(s->t<s<stop_time,stops) && all(>(0),diff(stops))) ||
        throw(ArgumentError("required time stops need adaptive integration and must increase inside its window"))
    stop_index=1
    interval_limits=Float64[]
    ceiling=min(nominal_dt,Float64(something(max_dt,dt)))
    width=adaptive ? ceiling : nominal_dt
    initial_width=min(width,(isempty(stops) ? stop_time : first(stops))-t)
    numerical_floor=max(nextfloat(0.0),ldexp(initial_width,-24))
    retry_floor=something(min_dt,numerical_floor)
    if adaptive && initial_width<nominal_dt
        on_search_progress===nothing || on_search_progress((event=:time_step_limited,
            requested_dt=nominal_dt,time_window_s=stop_time-t,max_dt=ceiling))
    end
    rejected=NamedTuple[]
    function check_time_error(result,step)
        (step_error_tolerance===nothing || result.status!=:converged) && return result
        previous=previous_evaluation
        estimate=if !trapezoid
            _law_backward_euler_step_error(index,previous,result)
        elseif earlier_evaluation!==nothing
            _law_trapezoid_step_error(index,earlier_evaluation,previous,result,nothing)
        else
            middle=previous.time+(result.time-previous.time)/2
            function estimate_step(from,to,guess)
                on_search_progress===nothing || on_search_progress((event=:time_error_estimator_step_started,step,target_time=to))
                solve_implicit_step(candidate,from.y,to-from.time;time=to,tolerance,acceptance_tolerance,max_iterations,compensate_inventories,
                    plan=execution,linear_solver,initial_guess=guess,step_method,previous_evaluation=from,column_rows,
                    capture_step_traces=false)
            end
            half=estimate_step(previous,middle,0.5.*(previous.y.+result.y))
            refined=half.status==:converged ? estimate_step(half.evaluation,result.time,result.y) : half
            refined.status==:converged ? _law_trapezoid_step_error(index,nothing,previous,result,refined) : Inf
        end
        _law_check_time_error(result,step_error_tolerance,estimate)
    end
    while adaptive ? t<stop_time : length(history)<steps
        step=length(history)+1
        required_time=stop_index<=length(stops) ? stops[stop_index] : stop_time
        target_time=if bisect_time_intervals
            isempty(interval_limits) && push!(interval_limits,required_time)
            limit=last(interval_limits)
            while limit-t>width+8eps(limit) || (max_dt!==nothing && limit-t>max_dt)
                middle=t+(limit-t)/2
                t<middle<limit || throw(ArgumentError("required interval cannot be bisected at this time precision"))
                limit=middle
                push!(interval_limits,limit)
            end
            limit
        else
            adaptive && required_time-t<=width+8eps(required_time) ? required_time : t+width
        end
        if adaptive && max_dt!==nothing && target_time-t>max_dt
            # Round the endpoint down and split a tiny terminal remainder off earlier.
            target_time=prevfloat(min(target_time,t+Float64(max_dt)))
            if 0<required_time-target_time<(target_time-t)/2
                target_time=t+(required_time-t)/2
            end
        elseif adaptive && !bisect_time_intervals && 0<required_time-target_time<min(numerical_floor,(target_time-t)/2)
            # Redistribute a round-off tail below the numerical step floor before solving it.
            target_time=t+(required_time-t)/2
        end
        dt=adaptive ? target_time-t : width
        target_time>t || throw(ArgumentError("time step cannot advance trajectory time"))
        previous_scale_count=scale_records===nothing ? 0 : length(scale_records)
        refine=search_refinement===nothing ? nothing : ev->search_refinement(previous_evaluation,ev)
        linearization=on_step_linearization===nothing ? nothing :
            (J,z,r,work,rows,previous,columns,basis)->on_step_linearization(step,target_time,J,z,r,work,rows,previous,columns,basis)
        warm=step==1 && isempty(rejected) && first_step_guess!==nothing ? Float64.(first_step_guess) : nothing
        continuation_trace=NamedTuple[];zero_search_indices=Int[];hints=nothing
        if parent_state_guess!==nothing && !adaptive
            guess=parent_state_guess(step,y)
            lo,hi,_=_law_bounds(index)
            if length(guess)==length(y) && _law_in_domain(index,guess,lo,hi)
                trial=solve_implicit_step(candidate,y,dt;time=target_time,tolerance,max_iterations,compensate_inventories,
                    acceptance_tolerance,plan=execution,linear_solver,scale_records,
                    search_refinement=refine,require_balance_acceptance=check_accepted_step!==nothing,
                    initial_guess=guess,on_linearization=linearization,step_method,previous_evaluation,linearization_cache,column_rows,rate_columns,
                    capture_step_traces)
                trial=_law_check_trajectory_step(previous_evaluation,trial,check_accepted_step)
                trial=check_time_error(trial,step)
                event=(event=:parent_trajectory_guess,step=step,target_time=target_time,status=trial.status,
                    iterations=trial.iterations,residual_norm=trial.residual_norm)
                on_search_progress===nothing || on_search_progress(event)
                if trial.status==:converged
                    push!(trial.trace,event)
                    push!(history,trial)
                    y=trial.y
                    t=trial.time
                    earlier_evaluation,previous_evaluation=previous_evaluation,trial.evaluation
                    on_accepted_step===nothing || on_accepted_step(history,y,t)
                    continue
                end
                scale_records===nothing || resize!(scale_records,previous_scale_count)
                push!(continuation_trace,event)
            end
        end
        if warm!==nothing
            length(warm)==length(y) || throw(DimensionMismatch("first-step search guess differs from graph"))
            lo,hi,_=_law_bounds(index)
            _law_in_domain(index,warm,lo,hi) || throw(ArgumentError("first-step search guess is outside the state domain"))
            push!(continuation_trace,(event=:saved_failure_search_guess,accepted_physical_step=false))
        end
        if warm===nothing && step_state_guess!==nothing
            guess=step_state_guess(target_time)
            if guess!==nothing
                lo,hi,_=_law_bounds(index)
                state=guess isa Evaluation ? guess.y : guess
                length(state)==length(y) && _law_in_domain(index,state,lo,hi) && (warm=guess)
            end
        end
        if trapezoid && warm===nothing
            interval=earlier_evaluation===nothing ? nothing : previous_evaluation.time-earlier_evaluation.time
            predicted=interval===nothing ? copy(y) : y.+(dt/interval).*(y.-earlier_evaluation.y)
            for block in index.blocks
                block.rate_range===nothing && continue
                rates=previous_evaluation.ydot[block.rate_range]
                if interval!==nothing
                    rates=rates.+(dt/(2interval)).*(rates.-earlier_evaluation.ydot[block.rate_range])
                end
                predicted[block.value_range].=y[block.value_range].+(dt/block.rate_conversion).*rates
            end
            lo,hi,_=predictor_bounds
            _law_in_domain(index,predicted,lo,hi) && (warm=predicted)
        end
        if warm===nothing && refine!==nothing && previous_evaluation!==nothing
            lower,_,_=_law_bounds(index)
            base=try assemble_residual(candidate,backward_euler_rate(index,y,y,dt),y,target_time;plan=execution,residual_trial=true) catch err; is_physical_input_error(err) || rethrow(); nothing end
            hint=base===nothing ? nothing : try refine(base) catch err; is_physical_input_error(err) || rethrow(); nothing end
            # Freeze only a zero nonnegative state whose actual target-time
            # declared fixed-cell equation also gives exactly zero correction.
            # This is a reversible search subspace, never a physical assertion.
            if hint isa NamedTuple && hasproperty(hint,:fixed_cell_corrections)
                rates=Dict(i=>j for block in index.blocks if block.rate_range!==nothing for (i,j) in zip(block.value_range,block.rate_range))
                for (id,map) in hint.fixed_cell_corrections
                    startswith(id,"derived:") && continue
                    for (i,delta) in zip(map.indices,map.delta)
                        haskey(rates,i) && y[i]==0.0 && lower[i]==0.0 &&
                            previous_evaluation.ydot[rates[i]]==0.0 && delta==0.0 && push!(zero_search_indices,i)
                    end
                end
                sort!(unique!(zero_search_indices))
            end
            hints=hint isa NamedTuple && hasproperty(hint,:scales) ? hint.scales : nothing
            # The continuation changes only the derivative coefficient in a
            # mathematical warm start; time, controls and target-step input
            # stay fixed. No intermediate point is a physical trajectory step.
            fraction=0.0;increment=0.05;prior_warm=nothing;prior_fraction=0.0
            for attempt in 1:24
                next_fraction=min(1.0,fraction+increment)
                guess=warm
                if warm!==nothing && prior_warm!==nothing && fraction>prior_fraction
                    ratio=(next_fraction-fraction)/(fraction-prior_fraction)
                    candidate_guess=warm.+ratio.*(warm.-prior_warm)
                    lo,hi,_=_law_bounds(index)
                    _law_in_domain(index,candidate_guess,lo,hi) && (guess=candidate_guess)
                end
                on_search_progress===nothing || on_search_progress((event=:homotopy_started,step=step,
                    target_time=target_time,fraction=next_fraction,attempt=attempt))
                stage=solve_implicit_step(candidate,y,dt*next_fraction;time=target_time,tolerance,compensate_inventories,
                    acceptance_tolerance, max_iterations,plan=execution,linear_solver,
                    initial_guess=guess,search_scale_hints=hints,require_search_convergence=true,
                    enforce_aggregates=true,mathematical_trial=true,fixed_state_indices=zero_search_indices)
                push!(continuation_trace,(event=:time_homotopy_stage,fraction=next_fraction,status=stage.status,
                    residual_norm=stage.residual_norm,iterations=stage.iterations,accepted_physical_step=false,
                    failure=something(stage.failure,"")))
                on_search_progress===nothing || on_search_progress((event=:homotopy_finished,step=step,
                    target_time=target_time,fraction=next_fraction,attempt=attempt,status=stage.status,
                    residual_norm=stage.residual_norm,iterations=stage.iterations))
                if stage.status==:converged
                    prior_warm=warm;prior_fraction=fraction
                    warm=stage.y;fraction=next_fraction
                    fraction==1.0 && break
                    increment=min(0.4,increment*2)
                else
                    increment*=0.5
                    increment<1e-3 && break
                end
            end
        end
        on_search_progress===nothing || on_search_progress((event=:physical_step_search_started,step=step,target_time=target_time))
        result = solve_implicit_step(candidate, y, dt; time=target_time, tolerance, max_iterations,compensate_inventories,
                                     acceptance_tolerance,plan=execution,linear_solver,scale_records,
                                     search_refinement=refine,require_balance_acceptance=check_accepted_step!==nothing,
                                     initial_guess=warm,search_scale_hints=hints,
                                     fixed_state_indices=zero_search_indices,on_linearization=linearization,
                                     step_method,previous_evaluation,linearization_cache,column_rows,rate_columns,capture_step_traces)
        result=_law_check_trajectory_step(previous_evaluation,result,check_accepted_step)
        on_search_progress===nothing || on_search_progress((event=:physical_step_search_finished,step=step,
            target_time=target_time,status=result.status,residual_norm=result.residual_norm,iterations=result.iterations))
        if result.status!=:converged && !isempty(zero_search_indices)
            push!(continuation_trace,(event=:zero_subspace_released,indices=copy(zero_search_indices),
                reason="full original equation or account did not pass",failure=something(result.failure,""),
                residual_norm=result.residual_norm,state=copy(result.y),residual=copy(result.residual),accepted_physical_step=false))
            result=solve_implicit_step(candidate,y,dt;time=target_time,tolerance,max_iterations,compensate_inventories,
                acceptance_tolerance,plan=execution,linear_solver,scale_records,
                search_refinement=refine,require_balance_acceptance=check_accepted_step!==nothing,
                initial_guess=warm,search_scale_hints=hints,on_linearization=linearization,
                step_method,previous_evaluation,linearization_cache,column_rows,rate_columns,capture_step_traces)
            result=_law_check_trajectory_step(previous_evaluation,result,check_accepted_step)
        end
        result=check_time_error(result,step)
        if adaptive && result.status in (:balance_check_failed,:line_search_failed,:iteration_limit,
                :linear_solve_failed,:nonfinite_step,:out_of_domain,:step_error_exceeded) && dt/2>=retry_floor
            push!(rejected,(event=:rejected_time_step,time=target_time,dt=dt,status=result.status,
                residual_norm=result.residual_norm,failure=something(result.failure,"")))
            on_search_progress===nothing || on_search_progress(last(rejected))
            scale_records===nothing || resize!(scale_records,previous_scale_count)
            width=dt/2
            continue
        end
        prepend!(continuation_trace,rejected)
        empty!(rejected)
        if !isempty(continuation_trace)
            result=LawSolveResult(result.status,result.y,result.ydot,result.time,result.iterations,
                result.residual_norm,result.residual,result.evaluation,result.failure,
                vcat(continuation_trace,result.trace),result.step_method)
        end
        push!(history, result)
        result.status == :converged || return (status=result.status, trajectory=history,
            final_state=y, final_time=t, failure=result.failure)
        y = result.y
        t = result.time
        bisect_time_intervals && t==last(interval_limits) && pop!(interval_limits)
        reached_stop=t==required_time
        reached_stop && (stop_index+=1)
        earlier_evaluation,previous_evaluation=previous_evaluation,result.evaluation
        on_accepted_step===nothing || on_accepted_step(history,y,t)
        if adaptive
            growth=step_growth
            if trapezoid && step_error_tolerance!==nothing
                estimate=last(result.trace).estimate
                estimate*step_growth^3>step_error_tolerance && (growth=1.0)
            end
            width=restart_width_at_time_stops && reached_stop ? ceiling : min(ceiling,growth*dt)
        end
    end
    (status=:converged, trajectory=history, final_state=y, final_time=t, failure=nothing)
end
