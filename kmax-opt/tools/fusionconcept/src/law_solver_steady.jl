function _law_failure(index, y, t, status, reason, iterations=0, norm=Inf, residual=Float64[], evaluation=nothing, trace=NamedTuple[])
    LawSolveResult(status, Float64.(y), zeros(index.differential_count), Float64(t),
                   Int(iterations), Float64(norm), Float64.(residual), evaluation,
                   String(reason), collect(trace))
end

function _law_refinement_failure_result(require_balance::Bool,fallback::LawSolveResult,
                                        y,ydot,time,iteration,residual_norm,residual,evaluation,reason,trace)
    if require_balance
        return LawSolveResult(:balance_check_failed,copy(y),copy(ydot),Float64(time),Int(iteration),
            Float64(residual_norm),copy(residual),evaluation,String(reason),copy(trace))
    end
    LawSolveResult(fallback.status,fallback.y,fallback.ydot,fallback.time,fallback.iterations,
        fallback.residual_norm,fallback.residual,fallback.evaluation,fallback.failure,copy(trace))
end

"""Solve `F(0,y,t)=0` using bounded, scaled damped Newton.

After the declared equations converge, `search_refinement` may check the
physical evaluation and return a named tuple with `refined` and `scales`. A false `refined` requires
another Newton step. `scales` maps equation IDs to positive component scales
(`Inf` leaves a component unchanged) and can only tighten the Newton search.
"""
function solve_steady(candidate::Candidate; y0=initial_state(candidate), time::Real=0.0,
                     tolerance::Real=1e-3, max_iterations::Integer=30,
                     max_backtracks::Integer=18,
                     plan::Union{Nothing,LawExecutionPlan}=nothing,
                     linear_solver::Symbol=:dense_reference,
                     on_accepted_iteration::Union{Nothing,Function}=nothing,
                     resource_residuals::Union{Nothing,Function}=nothing,
                     resource_acceptance::Union{Nothing,Function}=nothing,
                     fixed_state_indices::AbstractVector{<:Integer}=Int[],
                     on_resource_linearization::Union{Nothing,Function}=nothing,
                     search_relations::Union{Nothing,Function}=nothing,
                     search_refinement::Union{Nothing,Function}=nothing,
                     mathematical_trial::Bool=false,jacobian_workers::Int=1,resolve_depletion::Bool=false)
    linear_solver in (:dense_reference,:sparse_lu) || throw(ArgumentError("unsupported linear solver: $linear_solver"))
    isfinite(time) && isfinite(tolerance) && tolerance > 0 ||
        throw(ArgumentError("time and positive tolerance must be finite"))
    max_iterations > 0 && max_backtracks >= 0 || throw(ArgumentError("invalid Newton iteration limits"))
    1<=jacobian_workers<=Threads.nthreads() || throw(ArgumentError("invalid steady Jacobian worker count"))
    execution = plan===nothing ? build_execution_plan(candidate) : plan
    execution.candidate===candidate || throw(ArgumentError("execution plan belongs to another Candidate"))
    index = execution.state_index
    y = Float64.(y0)
    length(y) == index.unknown_count || throw(DimensionMismatch("initial state length differs from graph"))
    lower, upper, colscale = _law_bounds(index)
    _law_in_domain(index, y, lower, upper) ||
        return _law_failure(index, y, time, :out_of_domain, "initial guess violates a declared state domain or bound")
    rates = zeros(Float64, index.differential_count)
    trace = NamedTuple[]
    initial = try
        assemble_residual(candidate, rates, y, time; plan=execution)
    catch err
        (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
        return _law_failure(index, y, time, :invalid, sprint(showerror, err))
    end
    rowscale = try residual_row_scales(candidate, initial; plan=execution) catch err
        (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
        return _law_failure(index, y, time, :invalid, sprint(showerror, err), 0, Inf, initial.residual, initial)
    end
    workscale = rowscale
    original_norm(rr) = workscale===rowscale ? norm(rr,Inf) : norm(rr .* (workscale./rowscale),Inf)
    z = y ./ colscale
    initial_z = resolve_depletion ? copy(z) : nothing
    state_directions=_law_difference_directions(length(z),_law_periodic_state_groups(candidate,execution,y),colscale)
    function evaluate_z(zz,local_plan=execution)
        yy = zz .* colscale
        ev = assemble_residual(candidate, rates, yy, time; plan=local_plan,residual_trial=mathematical_trial,
                              capture_traces=false)
        ev.residual ./ workscale
    end
    column_evaluators=if jacobian_workers>1 && resource_residuals===nothing
        map(1:jacobian_workers) do _
            registry=copy(current_registry_context())
            local_plan=build_execution_plan(candidate)
            zz->with_registry_context(()->evaluate_z(zz,local_plan),registry)
        end
    else
        nothing
    end
    function evaluate_resource_z(zz)
        ev=assemble_residual(candidate,rates,zz.*colscale,time;plan=execution)
        resources=Float64.(resource_residuals(ev))
        hints=search_relations===nothing ? Float64[] : Float64.(search_relations(ev))
        (ev.residual./workscale,vcat(resources,hints),ev)
    end
    r = initial.residual ./ rowscale
    search_relations===nothing || resource_residuals!==nothing ||
        throw(ArgumentError("steady search relations require the actual resource interface"))
    h=resource_residuals===nothing ? Float64[] : vcat(Float64.(resource_residuals(initial)),
        search_relations===nothing ? Float64[] : Float64.(search_relations(initial)))
    all(isfinite,h) || throw(ArgumentError("resource constraint residuals must be finite"))
    resource_residuals===nothing || resource_acceptance!==nothing ||
        throw(ArgumentError("resource-constrained steady solve needs the actual acceptance check"))
    base_fixed=sort!(unique(Int.(fixed_state_indices)))
    all(i->1<=i<=length(z),base_fixed) || throw(ArgumentError("fixed resource coordinate is out of range"))
    nr = norm(r, Inf)
    valid_fallback=nothing
    balance_pending=false
    function preserve_steady_fallback(reason)
        push!(trace,(event=:steady_search_refinement_fallback,reason=String(reason),
            scope="original resource and equation acceptance retained; optional search did not finish"))
        f=valid_fallback
        LawSolveResult(f.status,f.y,f.ydot,f.time,f.iterations,f.residual_norm,
                       f.residual,f.evaluation,f.failure,copy(trace))
    end
    push!(trace, (event=:initial, residual_norm=nr, time=Float64(time)))
    on_accepted_iteration===nothing || on_accepted_iteration(0,y,nr,trace)
    for iteration in 0:max_iterations
        if nr <= tolerance && (resource_residuals===nothing || resource_acceptance(assemble_residual(candidate,rates,y,time;plan=execution)))
            ev = assemble_residual(candidate, rates, y, time; plan=execution)
            accepted_norm=norm(ev.residual./rowscale,Inf)
            accepted_norm<=tolerance || return _law_failure(index,y,time,:invalid,
                "physical reassembly did not meet the original steady tolerance",iteration,accepted_norm,ev.residual,ev,trace)
            decision=search_refinement===nothing ? nothing : search_refinement(ev)
            balance_pending=decision!==nothing && !decision.refined
            if balance_pending
                push!(trace,(event=:steady_balance_search_refinement,iteration=iteration,
                    residual_norm=accepted_norm))
                workscale===rowscale && (workscale=copy(rowscale))
                _apply_refinement_scales!(workscale,execution,ev,decision.scales)
                r=ev.residual./workscale
                nr=accepted_norm
            else
                solution=LawSolveResult(:converged,copy(y),copy(rates),Float64(time),iteration,accepted_norm,
                                        copy(ev.residual),ev,nothing,copy(trace))
                if search_relations===nothing || norm(search_relations(ev),Inf)<=1e-7
                    return solution
                end
                valid_fallback=solution
                push!(trace,(event=:steady_search_refinement,iteration=iteration,
                    original_residual_norm=nr,scope="search only; original acceptance unchanged"))
            end
        end
        if iteration == max_iterations
            valid_fallback===nothing || return preserve_steady_fallback("search iteration limit")
            reason=balance_pending ? "steady inventory balance refinement reached the iteration limit" :
                "scaled residual did not meet tolerance"
            return _law_failure(index, y, time, :iteration_limit, reason, iteration, nr, r .* workscale, nothing, trace)
        end
        J=nothing;C=nothing
        direction = try
            if resource_residuals===nothing
                # A fixed 2e-6 probe can exceed a depleted state. Reduce
                # its dimensionless floor only after initially resolved
                # coordinates drop into the probe range. Keep row scales,
                # bounded trials and nonlinear acceptance unchanged.
                depleted=resolve_depletion && any(i->abs(initial_z[i])>=0.1 &&
                    0<abs(z[i])<1e-4,eachindex(z))
                _law_newton_direction(evaluate_z,z,r;coordinate_floor=depleted ? 1e-3 : 1.0,
                    plan=execution,lower_bounds=lower./colscale,upper_bounds=upper./colscale,
                    fixed_columns=base_fixed,coupled_directions=state_directions,column_evaluators,linear_solver)
            else
                combined(q)=begin rr,hh,_=evaluate_resource_z(q);vcat(rr,hh) end
                matrix=_law_scaled_jacobian(combined,z,vcat(r,h);lower_bounds=lower./colscale,
                    upper_bounds=upper./colscale,directions=state_directions)
                J=matrix[1:length(r),:];C=matrix[length(r)+1:end,:]
                on_resource_linearization===nothing || on_resource_linearization(J,C,z,r,h,state_directions,base_fixed)
                proposed=_law_resource_box_direction(J,C,r,h,state_directions,z,lower./colscale,upper./colscale,base_fixed)
                if search_relations!==nothing && norm(proposed.direction,Inf)>1
                    # Ill-conditioned feasible directions can be enormous even
                    # when the aggregate defect is small. Compare bounded,
                    # regularized solutions of the same full physical system
                    # against the actual nonlinear merit; retain all rows.
                    best=proposed;best_merit=Inf
                    m=length(state_directions);identity=Matrix{Float64}(I,m,m)
                    for regularization in (1.0,1000.0)
                        alternative=try
                            _law_resource_box_direction(vcat(J,regularization*identity),C,
                                vcat(r,zeros(m)),h,state_directions,z,lower./colscale,upper./colscale,base_fixed)
                        catch err
                            err isa Union{ArgumentError,SingularException,LinearAlgebra.LAPACKException} || rethrow()
                            continue
                        end
                        q=z.+alternative.direction
                        _law_in_domain(index,q.*colscale,lower,upper) || continue
                        trial=try evaluate_resource_z(q) catch err; is_physical_input_error(err) || rethrow(); nothing end
                        trial===nothing && continue
                        rr,hh,_=trial;all(isfinite,rr) && all(isfinite,hh) || continue
                        candidate_merit=sum(abs2,rr)+1e6*sum(abs2,hh)
                        if candidate_merit<best_merit
                            best=alternative;best_merit=candidate_merit
                        end
                    end
                    proposed=best
                end
                proposed
            end
        catch err
            (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
            valid_fallback===nothing || return preserve_steady_fallback("search direction: $(sprint(showerror,err))")
            return _law_failure(index, y, time, :linear_solve_failed, sprint(showerror, err), iteration, nr, r .* workscale, nothing, trace)
        end
        # Use the same feasible Newton-direction search already used by the
        # implicit solver. This fixes only direction components that would
        # cross actual active state bounds; it does not clip a state, alter any
        # equation, or relax the full physical residual acceptance test.
        if resource_residuals!==nothing
            push!(trace,(event=:resource_bound_direction,iteration=iteration+1,
                active_direction_bounds=direction.active_direction_bounds,
                resource_linear_residual=direction.resource_linear_residual,
                linear_relative_residual=direction.linear_relative_residual))
        else
            lower_z=lower./colscale;upper_z=upper./colscale;fixed=copy(base_fixed)
            minimum_search_alpha=ldexp(1.0,-max_backtracks)
            while true
                outward=[i for i in eachindex(z) if !(i in fixed) &&
                    ((isfinite(lower_z[i]) && direction.direction[i]<0 &&
                      (z[i]-lower_z[i])/(-direction.direction[i]) <
                        (z[i]-lower_z[i]<=128eps(Float64)*max(abs(z[i]),1.0) ? 1/16 : minimum_search_alpha)) ||
                     (isfinite(upper_z[i]) && direction.direction[i]>0 &&
                      (upper_z[i]-z[i])/direction.direction[i] <
                        (upper_z[i]-z[i]<=128eps(Float64)*max(abs(z[i]),1.0) ? 1/16 : minimum_search_alpha)))]
                isempty(outward) && break
                append!(fixed,outward)
                direction=try
                    resource_residuals===nothing ? _law_newton_direction(evaluate_z,z,r;
                        plan=execution,lower_bounds=lower_z,upper_bounds=upper_z,
                        fixed_columns=fixed,coupled_directions=state_directions,
                        linearization=direction.linearization,linear_solver) :
                        _law_resource_constrained_direction(J,C,r,h,state_directions,length(z),fixed)
                catch err
                    (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                    return _law_failure(index,y,time,:linear_solve_failed,
                        "active-bound steady direction failed: $(sprint(showerror,err))",iteration,nr,r.*workscale,nothing,trace)
                end
            end
            isempty(fixed) || push!(trace,(event=:active_bound_direction,iteration=iteration+1,
                fixed_state_indices=sort(fixed),linear_relative_residual=direction.linear_relative_residual))
        end
        dz=direction.direction
        push!(trace,(event=:linear_solve,iteration=iteration+1,
            iterations=direction.linear_iterations,
            relative_residual=direction.linear_relative_residual,
            preconditioner=direction.preconditioner_type))
        if !all(isfinite,dz)
            valid_fallback===nothing || return preserve_steady_fallback("nonfinite search direction")
            return _law_failure(index, y, time, :nonfinite_step, "Newton step is non-finite", iteration, nr, r .* workscale, nothing, trace)
        end
        accepted = false
        alpha = 1.0
        best = nothing
        for backtrack in 0:max_backtracks
            ztrial = z .+ alpha .* dz
            ytrial = ztrial .* colscale
            if _law_in_domain(index, ytrial, lower, upper)
                trial_error = ""
                trial_h=Float64[]
                trial = try
                    if resource_residuals===nothing
                        evaluate_z(ztrial)
                    else
                        rr,hh,_=evaluate_resource_z(ztrial);trial_h=hh;rr
                    end
                catch err
                    (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                    trial_error = sprint(showerror, err)
                    nothing
                end
                if trial !== nothing && all(isfinite, trial)
                    ntrial = original_norm(trial)
                    merit=sum(abs2,r)+1e6*sum(abs2,h)
                    trial_merit=sum(abs2,trial)+1e6*sum(abs2,trial_h)
                    if resource_residuals!==nothing && sum(abs2,trial)<sum(abs2,r) && trial_merit>=merit
                        restored=try
                            _law_restore_resource_trial(evaluate_resource_z,ztrial,trial_h,state_directions,
                                lower./colscale,upper./colscale,base_fixed;target_norm=norm(h,Inf))
                        catch err
                            (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                            push!(trace,(event=:resource_restoration_failed,iteration=iteration+1,
                                alpha=alpha,reason=sprint(showerror,err)))
                            nothing
                        end
                        if restored!==nothing && _law_in_domain(index,restored.z.*colscale,lower,upper)
                            restored_nr=original_norm(restored.r);restored_merit=sum(abs2,restored.r)+1e6*sum(abs2,restored.h)
                            push!(trace,(event=:resource_restoration,iteration=iteration+1,alpha=alpha,
                                resource_before=restored.resource_before,resource_after=restored.resource_after,
                                residual_norm=restored_nr))
                            if restored_merit<trial_merit
                                ztrial=restored.z;ytrial=ztrial.*colscale;trial=restored.r;trial_h=restored.h
                                ntrial=restored_nr;trial_merit=restored_merit
                            end
                        end
                    end
                    if trial_merit < merit * (1 - 1e-4 * alpha)
                        z, y, r, nr = ztrial, ytrial, trial, ntrial
                        resource_residuals===nothing || (h=trial_h)
                        accepted = true
                        best = (event=:accepted, iteration=iteration + 1, alpha=alpha, residual_norm=nr)
                        break
                    end
                    push!(trace, (event=:backtrack, iteration=iteration + 1,
                                  alpha=alpha, residual_norm=ntrial, reason="did not reduce scaled residual"))
                else
                    push!(trace, (event=:backtrack, iteration=iteration + 1,
                                  alpha=alpha, residual_norm=Inf,
                                  reason=isempty(trial_error) ? "nonfinite residual" : trial_error))
                end
            else
                push!(trace, (event=:backtrack, iteration=iteration + 1,
                              alpha=alpha, residual_norm=Inf, reason="trial violates state bounds"))
            end
            alpha *= 0.5
        end
        if !accepted
            valid_fallback===nothing || return preserve_steady_fallback("search line failed")
            return _law_failure(index, y, time, :line_search_failed,
                                "no bounded Newton step reduced the shared scaled residual", iteration, nr,
                                r .* workscale, nothing, trace)
        end
        push!(trace, best)
        on_accepted_iteration===nothing || on_accepted_iteration(iteration+1,y,nr,trace)
    end
    error("unreachable")
end
