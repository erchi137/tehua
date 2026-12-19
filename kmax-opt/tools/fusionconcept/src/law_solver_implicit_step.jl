function _law_sum_roundoff(previous,increment,rounded)
    portion=rounded-previous
    (previous-(rounded-portion))+(increment-portion)
end

"""One backward-Euler or implicit trapezoid step of the common DAE residual.

The trapezoid uses the consistent rate in `previous_evaluation`. Algebraic
entries remain in `y` and have no artificial time derivative. State bounds
are enforced in the Newton line search.
"""
function solve_implicit_step(candidate::Candidate, yprevious::AbstractVector{<:Real}, dt::Real;
                             time::Real=0.0, tolerance::Real=1e-3,
                             acceptance_tolerance::Real=tolerance,
                             max_iterations::Integer=30, max_backtracks::Integer=18,
                             plan::Union{Nothing,LawExecutionPlan}=nothing,
                             linear_solver::Symbol=:dense_reference, scale_records::Union{Nothing,AbstractVector}=nothing,
                             search_refinement::Union{Nothing,Function}=nothing,
                             require_balance_acceptance::Bool=false,
                             initial_guess=nothing, search_scale_hints=nothing,
                             require_search_convergence::Bool=false, enforce_aggregates::Bool=false,
                             mathematical_trial::Bool=false, fixed_state_indices::AbstractVector{<:Integer}=Int[],
                             on_linearization::Union{Nothing,Function}=nothing,
                             step_method::Symbol=:backward_euler, previous_evaluation::Union{Nothing,Evaluation}=nothing,
                             linearization_cache::Union{Nothing,Ref}=nothing,column_rows=nothing,rate_columns=nothing,
                             capture_step_traces::Bool=true,compensate_inventories::Bool=false)
    linear_solver in (:dense_reference,:sparse_lu) || throw(ArgumentError("unsupported linear solver: $linear_solver"))
    isfinite(dt) && dt > 0 || throw(ArgumentError("implicit step size must be finite and positive"))
    mathematical_trial || validate_numerical_step_contract(candidate,dt)
    isfinite(time) || throw(ArgumentError("implicit step time must be finite"))
    capture_step_traces || search_refinement===nothing || throw(ArgumentError("balance refinement requires step traces"))
    isfinite(tolerance) && 0<tolerance<=acceptance_tolerance && isfinite(acceptance_tolerance) ||
        throw(ArgumentError("internal tolerance must be positive and no greater than physical acceptance tolerance"))
    execution = plan===nothing ? build_execution_plan(candidate) : plan
    execution.candidate===candidate || throw(ArgumentError("execution plan belongs to another Candidate"))
    index = execution.state_index
    yprev = Float64.(yprevious)
    length(yprev) == index.unknown_count || throw(DimensionMismatch("previous state length differs from graph"))
    require_implicit_step_method(step_method)
    trapezoid=step_method===:implicit_trapezoid
    if trapezoid
        !mathematical_trial && !isempty(numerical_step_contracts(candidate)) &&
            throw(ArgumentError("implicit Euler step contracts are incompatible with implicit trapezoid"))
        previous_evaluation!==nothing && previous_evaluation.candidate_id==candidate.id &&
            previous_evaluation.y==yprev && length(previous_evaluation.ydot)==index.differential_count &&
            all(isfinite,previous_evaluation.ydot) &&
            isapprox(Float64(time)-previous_evaluation.time,dt;rtol=32eps(Float64),atol=8eps(Float64(time))) ||
            throw(ArgumentError("implicit trapezoid requires the actual preceding state, rate and time"))
        search_refinement===nothing || throw(ArgumentError("prefix search refinement uses backward Euler"))
    end
    rate_width=trapezoid ? dt/2 : dt
    lower, upper, colscale = _law_bounds(index)
    conditioned_states=String[]
    for block in index.blocks
        op=candidate.operators[block.operator_id]
        scale=get(op.metadata,"numerical_iteration_scale",nothing)
        if scale isa Real && isfinite(scale) && scale>0
            colscale[block.value_range].=max.(colscale[block.value_range],Float64(scale))
            push!(conditioned_states,block.operator_id)
        end
    end
    # Keep trapezoid increments in Newton coordinates. Reconstructing an
    # endpoint rate by subtracting two rounded inventories loses digits as
    # the step shrinks, even when the physical DAE has a well resolved root.
    origin=zeros(length(yprev))
    if trapezoid
        for block in index.blocks
            block.rate_range===nothing || (origin[block.value_range].=yprev[block.value_range])
        end
    end
    # Slow displacement may be far from its geometric reference even when
    # successive accepted changes are only a few ulps of the current value.
    # Carry the discarded state bits into the next increment independently
    # of the boundary rates used by the conservation audit.
    compensated=Int[]
    if trapezoid
        for block in index.blocks
            block.rate_range===nothing && continue
            quantity=get(candidate.operators[block.operator_id].metadata,"quantity","")
            quantity=="geometry_displacement" || (compensate_inventories &&
                quantity in ("species_density","energy_density","charge_density","momentum_density","energy")) || continue
            append!(compensated,block.value_range)
        end
    end
    prior_roundoff=trapezoid ? previous_evaluation.state_roundoff : nothing
    prior_low(j)=prior_roundoff===nothing ? 0.0 : prior_roundoff[j]
    increment(z,j)=muladd(z[j],colscale[j],prior_low(j))
    scaled_lower=(lower.-origin)./colscale
    scaled_upper=(upper.-origin)./colscale
    function step_rates(state,coordinates)
        trapezoid || return backward_euler_rate(index,state,yprev,rate_width)
        prior=previous_evaluation.ydot
        rates=similar(prior)
        for block in index.blocks
            block.rate_range===nothing && continue
            for (j,k) in zip(block.value_range,block.rate_range)
                rates[k]=muladd(coordinates[j],colscale[j]*(block.rate_conversion/rate_width),-prior[k])
            end
        end
        rates
    end
    _law_in_domain(index, yprev, lower, upper) ||
        return _law_failure(index, yprev, time, :out_of_domain, "previous state violates a declared state domain or bound")
    sample_guess=trapezoid && initial_guess isa Evaluation ? initial_guess : nothing
    if sample_guess!==nothing
        sample_guess.candidate_id==candidate.id && length(sample_guess.ydot)==index.differential_count &&
            all(isfinite,sample_guess.ydot) || throw(ArgumentError("warm evaluation belongs to a different DAE"))
    end
    y = initial_guess===nothing ? copy(yprev) : Float64.(sample_guess===nothing ? initial_guess : sample_guess.y)
    length(y)==length(yprev) || throw(DimensionMismatch("implicit initial guess differs from state dimension"))
    all(i->1<=i<=length(y),fixed_state_indices) ||
        throw(ArgumentError("fixed state coordinate is out of range"))
    y[fixed_state_indices] .= yprev[fixed_state_indices]
    function physical_state(zz)
        yy=trapezoid ? muladd.(zz,colscale,origin) : zz.*colscale
        for j in compensated
            yy[j]=origin[j]+increment(zz,j)
        end
        yy[fixed_state_indices] .= yprev[fixed_state_indices]
        yy
    end
    _law_in_domain(index,y,lower,upper) || return _law_failure(index,y,time,:out_of_domain,"implicit initial guess violates state bounds")
    z = (y.-origin)./colscale
    if initial_guess!==nothing
        for j in compensated
            j in fixed_state_indices || (z[j]=(y[j]-origin[j]-prior_low(j))/colscale[j])
        end
    end
    if sample_guess!==nothing
        proposed=copy(z)
        for block in index.blocks
            block.rate_range===nothing && continue
            for (j,k) in zip(block.value_range,block.rate_range)
                j in fixed_state_indices && continue
                proposed[j]=(sample_guess.ydot[k]+previous_evaluation.ydot[k])*rate_width/(colscale[j]*block.rate_conversion)
            end
        end
        _law_in_domain(index,physical_state(proposed),lower,upper) && (z=proposed)
    end
    trapezoid && (y=physical_state(z))
    state_directions=_law_difference_directions(length(z),_law_periodic_state_groups(candidate,execution,y),colscale)
    rates = step_rates(y,z)
    # A saved waveform supplies a guess only. This assembles the actual DAE
    # with the current step's prior state, rate, and target-time inputs.
    physical_initial=sample_guess===nothing || mathematical_trial ? nothing : try
        assemble_residual(candidate,rates,y,time;plan=execution,capture_traces=capture_step_traces)
    catch err
        (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
        nothing
    end
    initial = physical_initial===nothing ? try assemble_residual(candidate, rates, y, time;
        plan=execution,residual_trial=true,capture_traces=!trapezoid) catch err
        (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
        # A state predictor may respect scalar bounds while sending, for
        # example, heat back into a one-way exhaust. Only a trial-domain
        # error is retryable. Structural input errors stay fatal.
        status=err isa DomainError && initial_guess!==nothing ? :out_of_domain : :invalid
        return _law_failure(index, y, time, status, sprint(showerror, err))
    end : physical_initial
    rowscale = try residual_row_scales(candidate, initial; plan=execution) catch err
        (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
        return _law_failure(index, y, time, :invalid, sprint(showerror, err), 0, Inf, initial.residual, initial)
    end
    scale_records===nothing || push!(scale_records,_law_scale_snapshot(candidate,execution,initial,rowscale))
    workscale,conditioned_rows=_law_iteration_row_scales(candidate,initial,execution,rowscale)
    if search_scale_hints isa AbstractDict
        # Physical account hints may tighten a row, but the search must not
        # simultaneously hide another original equation behind an enlarged
        # iteration-only scale.  Otherwise a decreasing search norm can
        # accompany arbitrarily worse residuals under the real row scales.
        # This changes the search metric only; physical acceptance below
        # continues to use the original declared scales and tolerance.
        workscale .= min.(workscale,rowscale)
        empty!(conditioned_rows) # enlarged iteration-only rows were discarded
        offset=0
        for id in execution.equation_ids
            value=initial.residual_by_equation[id];count=value isa Number ? 1 : length(vec(value))
            hint=get(search_scale_hints,id,nothing)
            if hint isa Real && isfinite(hint) && hint>0
                workscale[offset+1:offset+count].=min.(workscale[offset+1:offset+count],Float64(hint))
            end
            offset+=count
        end
    end
    strict_mode=require_search_convergence || all(workscale.==rowscale)
    cache=trapezoid && search_refinement===nothing && isempty(fixed_state_indices) && !enforce_aggregates ? linearization_cache : nothing
    cached=cache===nothing ? nothing : cache[]
    reused=cached!==nothing && cached.candidate===candidate && cached.basis==state_directions && cached.columns==colscale &&
        (rate_columns!==nothing || isapprox(cached.width,rate_width;rtol=1e-10)) && length(cached.rows)==length(workscale)
    recent_linearization=if reused
        matrix=cached.jac.jacobian.*(cached.rows./workscale)
        if rate_columns!==nothing && cached.width!=rate_width
            # Shift the exact storage-rate coefficient for the new width.
            # The cached state derivative is only a Newton search direction.
            shift=(inv(rate_width)-inv(cached.width))./workscale
            for (column,j) in enumerate(cached.jac.free)
                d=state_directions[j]
                for (i,weight) in zip(d.indices,d.weights)
                    @views matrix[:,column].+=rate_columns[:,i].*(weight*colscale[i]).*shift
                end
            end
        end
        (free=cached.jac.free,jacobian=matrix)
    else
        nothing
    end
    track_search=trapezoid && on_linearization!==nothing
    accepted_search=track_search && recent_linearization!==nothing ?
        (matrix=recent_linearization.jacobian,scale=copy(workscale)) : nothing
    function evaluate_z(zz)
        yy = physical_state(zz)
        yd = step_rates(yy,zz)
        ev = assemble_residual(candidate, yd, yy, time; plan=execution,residual_trial=true,capture_traces=false)
        ev.residual ./ workscale
    end
    function evaluate_delta(zbase, delta)
        ybase = physical_state(zbase)
        yy = ybase .+ delta .* colscale
        yy[fixed_state_indices] .= yprev[fixed_state_indices]
        yd = step_rates(ybase,zbase)
        for block in index.blocks
            block.rate_range === nothing && continue
            yd[block.rate_range] .+= delta[block.value_range] .* colscale[block.value_range] .* (block.rate_conversion/rate_width)
        end
        ev = assemble_residual(candidate, yd, yy, time; plan=execution,residual_trial=true,capture_traces=false)
        ev.residual ./ workscale
    end
    # Difference along actual step increments for connected block solves.
    # The exact delta-rate callback avoids subtracting two huge inventories in
    # a Jacobian probe; accepted trials still reconstruct rates from actual y.
    function increment_scaled_jacobian(zbase)
        differential=Set(i for block in index.blocks if block.rate_range!==nothing for i in block.value_range)
        basis=state_directions
        rbase=evaluate_delta(zbase,zeros(length(zbase)))
        matrix=zeros(length(rbase),length(basis));ybase=physical_state(zbase)
        for (j,d) in enumerate(basis)
            any(i->i in fixed_state_indices,d.indices) && continue
            if any(i->i in differential,d.indices)
                movement=maximum([abs((ybase[i]-yprev[i])/colscale[i]/w) for (i,w) in zip(d.indices,d.weights) if !iszero(w)];init=0.0)
                ulp=maximum([64eps(ybase[i])/(colscale[i]*abs(w)) for (i,w) in zip(d.indices,d.weights) if !iszero(w)];init=0.0)
                h=max(1e-4*max(movement,1e-10),ulp,sqrt(floatmin(Float64)))
            else
                h=2e-6*max(1.0,maximum(abs.(zbase[d.indices])))
            end
            f=q->evaluate_delta(zbase,q.-zbase)
            probe,actual_h=_law_domain_difference_probe(f,zbase,d.indices,d.weights,h,
                trial->all(scaled_lower[i]<trial[i]<=scaled_upper[i] for i in d.indices))
            matrix[:,j].=(probe.-rbase)./actual_h
        end
        all(isfinite,matrix) || throw(ArgumentError("increment-scaled block Jacobian is nonfinite"))
        matrix
    end
    r = initial.residual ./ workscale
    nr = norm(r, Inf)
    merit = 0.5*dot(r,r)
    strict_norm()=norm(r.*workscale./rowscale,Inf)
    trace = NamedTuple[(event=:initial, residual_norm=strict_norm(), time=Float64(time))]
    # A declared aggregate view can provide a linear search relation without
    # removing any state or physical equation. Invalid or unsupported views
    # remain for the normal evaluator to report, rather than rejecting a solve.
    aggregate_search=if search_refinement===nothing && !enforce_aggregates
        zeros(0,length(z))
    else
        try
            aggregate_state_search_matrix(candidate,execution)
        catch err
            (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
            push!(trace,(event=:aggregate_search_unavailable,reason=sprint(showerror,err)))
            zeros(0,length(z))
        end
    end
    aggregate_transform=zeros(length(z),length(state_directions))
    for (j,d) in enumerate(state_directions), (i,weight) in zip(d.indices,d.weights)
        aggregate_transform[i,j]+=weight*colscale[i]
    end
    aggregate_jacobian=aggregate_search*aggregate_transform
    aggregate_defect()=aggregate_search*y
    isempty(aggregate_search) || (merit+=0.5*sum(abs2,aggregate_defect()))
    valid_fallback=nothing
    best_balance_defect=Inf
    best_balance_search_norm=Inf
    refinement_reference_scale=nothing
    projection_decision=nothing
    current_iteration=0
    last_physical_evaluation=nothing
    function preserved_fallback(reason)
        push!(trace,(event=:search_refinement_fallback,reason=String(reason),
            scope=require_balance_acceptance ? "actual stopping iterate retained; balance not established" :
                "equation-converged fallback retained; refinement did not establish balance"))
        f=valid_fallback
        actual_evaluation=last_physical_evaluation!==nothing && last_physical_evaluation.y==y ? last_physical_evaluation : nothing
        _law_refinement_failure_result(require_balance_acceptance,f,y,step_rates(y,z),
            time,current_iteration,strict_norm(),r.*workscale,actual_evaluation,reason,trace)
    end
    if !isempty(conditioned_rows) || !isempty(conditioned_states)
        push!(trace,(event=:numerical_preconditioning,rows=conditioned_rows,
                     states=conditioned_states,acceptance_scales_unchanged=true))
    end
    for iteration in 0:max_iterations
        current_iteration=iteration
        original_norm=strict_norm()
        if (require_search_convergence ? (original_norm <= acceptance_tolerance && nr <= tolerance) : original_norm <= tolerance)
            rates = step_rates(y,z)
            # Trial states need not satisfy Ohm's law yet. Once the original
            # residual has converged, reassemble without trial privileges so
            # the existing passive-heating guard still applies to the result.
            ev = iteration==0 && physical_initial!==nothing ? physical_initial : try
                assemble_residual(candidate, rates, y, time; plan=execution,residual_trial=mathematical_trial,
                capture_traces=capture_step_traces) catch err
                (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                valid_fallback===nothing || return preserved_fallback("physical reassembly: $(sprint(showerror,err))")
                return _law_failure(index,y,time,:invalid,
                    "converged state failed its physical guard: $(sprint(showerror,err))",
                    iteration,original_norm,r.*workscale,nothing,trace)
            end
            last_physical_evaluation=ev
            decision=search_refinement===nothing ? true : search_refinement(ev)
            projection_decision=decision isa NamedTuple && hasproperty(decision,:balance_projection) ? decision : nothing
            refined=decision isa NamedTuple ? decision.refined : decision
            if refined
                if !isempty(compensated)
                    roundoff=zeros(length(y))
                    for j in compensated
                        roundoff[j]=j in fixed_state_indices ? prior_low(j) :
                            _law_sum_roundoff(origin[j],increment(z,j),y[j])
                        if (y[j]==lower[j] && roundoff[j]<0) || (y[j]==upper[j] && roundoff[j]>0)
                            return _law_failure(index,y,time,:out_of_domain,
                                "compensated increment violates its state bound",iteration,original_norm,
                                copy(ev.residual),ev,trace)
                        end
                    end
                    ev=Evaluation(ev.candidate_id,ev.candidate_name,ev.state_index,ev.y,ev.ydot,ev.time,
                        ev.residual,ev.residual_by_equation,ev.equation_traces,ev.operator_traces,roundoff)
                end
                if accepted_search!==nothing
                    on_linearization(accepted_search.matrix,z,r,accepted_search.scale,rowscale,yprev,colscale,state_directions)
                end
                return LawSolveResult(:converged,copy(y),copy(rates),Float64(time),iteration,original_norm,
                                      copy(ev.residual),ev,nothing,copy(trace),step_method)
            end
            push!(trace,(event=:physical_balance_search_refinement,iteration=iteration,
                residual_norm=original_norm,scope="search only; original acceptance tolerance unchanged"))
            defect=decision isa NamedTuple ? decision.balance_defect : Inf
            if decision isa NamedTuple
                _apply_refinement_scales!(workscale,execution,ev,decision.scales)
                refinement_reference_scale===nothing && (refinement_reference_scale=copy(workscale))
                r=ev.residual./workscale;nr=norm(r,Inf)
                merit=0.5*(dot(r,r)+sum(abs2,aggregate_defect()));strict_mode=true
            end
            search_norm=refinement_reference_scale===nothing ? norm(r) : norm(ev.residual./refinement_reference_scale)
            if valid_fallback===nothing || defect<best_balance_defect ||
                    (defect==best_balance_defect && search_norm<best_balance_search_norm)
                valid_fallback=LawSolveResult(:converged,copy(y),copy(rates),Float64(time),iteration,original_norm,
                                              copy(ev.residual),ev,nothing,copy(trace),step_method)
                best_balance_defect=defect;best_balance_search_norm=search_norm
            end
        end
        # A balance refinement may temporarily leave the final equation gate.
        # Rebuild the same balance projection at every such actual trial state;
        # this does not make that state an accepted physical time step.
        if valid_fallback!==nothing && original_norm>tolerance && search_refinement!==nothing
            trial_ev=try
                assemble_residual(candidate,step_rates(y,z),y,time;
                                  plan=execution,residual_trial=true)
            catch err
                is_physical_input_error(err) || rethrow()
                nothing
            end
            trial_decision=trial_ev===nothing ? nothing : try search_refinement(trial_ev) catch err; is_physical_input_error(err) || rethrow(); nothing; end
            projection_decision=trial_decision isa NamedTuple && hasproperty(trial_decision,:balance_projection) ? trial_decision : nothing
        end
        if nr<=tolerance && !strict_mode
            # The preconditioned residual is a search aid only. Continue from
            # that iterate with the original row scales before accepting it.
            r=r.*workscale./rowscale;workscale=copy(rowscale);strict_mode=true
            recent_linearization=nothing
            nr=norm(r,Inf);merit=0.5*(dot(r,r)+sum(abs2,aggregate_defect()))
            push!(trace,(event=:original_acceptance_scales,iteration=iteration,residual_norm=nr))
        end
        if iteration == max_iterations
            valid_fallback===nothing || return preserved_fallback("refinement iteration limit")
            return _law_failure(index, y, time, :iteration_limit, "scaled implicit residual did not meet tolerance", iteration, strict_norm(), r .* workscale, nothing, trace)
        end
        # Correct one actual failing conservation block at a time. A reduced
        # full-equation solve adjusts all remaining states while preserving the
        # declared aggregate identities. The active set constrains directions,
        # never clips states. Actual common balances drive the search filter;
        # ordinary physical and complete prefix checks still accept steps.
        if valid_fallback!==nothing && projection_decision!==nothing &&
                projection_decision.balance_projection!==nothing &&
                hasproperty(projection_decision,:fixed_cell_corrections) &&
                !isempty(projection_decision.fixed_cell_corrections)
            p=projection_decision.balance_projection
            extras=hasproperty(projection_decision,:balance_extra) ? projection_decision.balance_extra : Float64[]
            scores=hasproperty(projection_decision,:balance_scores) ? projection_decision.balance_scores : Dict{String,Float64}()
            J=try
                _law_scaled_jacobian(evaluate_z,z,r;lower_bounds=scaled_lower,
                    upper_bounds=scaled_upper,directions=state_directions)
            catch err
                (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                push!(trace,(event=:conservation_block_jacobian_unavailable,reason=sprint(showerror,err)));nothing
            end
            J===nothing && return preserved_fallback("conservation block Jacobian unavailable")
            on_linearization===nothing || on_linearization(J,z,r,workscale,rowscale,yprev,colscale,state_directions)
            P=p.matrix .* permutedims(workscale)
            A=vcat(Diagonal(workscale./rowscale./tolerance)*J,P*J)
            rhs=vcat(r.*workscale./rowscale./tolerance,P*r)
            balance_before=vcat(P*r,extras);base_balance=0.5*sum(abs2,balance_before)
            base_equation=norm(r.*workscale./rowscale,Inf)
            maps=projection_decision.fixed_cell_corrections
            ids=sort!(collect(keys(maps));by=id->(-get(scores,id,0.0),id))
            accepted=false;trials=0;domain_rejections=0;best_balance=Inf
            for id in ids
                get(scores,id,0.0)>1 || continue
                map=maps[id];target=Dict{Int,Float64}()
                for (i,value) in zip(map.indices,map.delta)
                    target[i]=((y[i]<=lower[i] && value<0) || (y[i]>=upper[i] && value>0)) ? 0.0 : value/colscale[i]
                end
                fixed=Dict{Int,Float64}()
                for (j,d) in enumerate(state_directions)
                    any(i->haskey(target,i),d.indices) || continue
                    any(i->i in fixed_state_indices,d.indices) && continue
                    all(i->haskey(target,i),d.indices) || continue
                    v=[target[i]/w for (i,w) in zip(d.indices,d.weights) if !iszero(w)]
                    isempty(v) && continue
                    maximum(v)-minimum(v)<=1e-10*max(maximum(abs,v),1e-20) || continue
                    fixed[j]=sum(v)/length(v)
                end
                isempty(fixed) && continue
                direction=nothing
                # Activate any other state already at a bound if the coupled
                # solve points outward; solve again with those directions fixed.
                for _ in 1:length(state_directions)+1
                    direction=try _law_resource_constrained_direction(A,aggregate_jacobian,rhs,aggregate_defect(),
                        state_directions,length(z),fixed_state_indices;fixed_directions=fixed) catch err; err isa Union{ArgumentError,SingularException,LinearAlgebra.LAPACKException} || rethrow(); nothing end
                    direction===nothing && break
                    outward=Int[];minimum_alpha=ldexp(1.0,-max_backtracks)
                    for (j,d) in enumerate(state_directions)
                        get(fixed,j,nothing)===0.0 && continue
                        for i in d.indices
                            change=direction.direction[i]*colscale[i]
                            limit=change<0 && isfinite(lower[i]) ? (y[i]-lower[i])/(-change) :
                                  change>0 && isfinite(upper[i]) ? (upper[i]-y[i])/change : Inf
                            if limit<minimum_alpha
                                push!(outward,j);break
                            end
                        end
                    end
                    isempty(outward) && break
                    for j in outward;fixed[j]=0.0;end
                end
                direction===nothing && continue
                for k in 0:max_backtracks
                    alpha=ldexp(1.0,-k);q=z.+alpha.*direction.direction;yy=physical_state(q)
                    if !_law_in_domain(index,yy,lower,upper);domain_rejections+=1;continue;end
                    norm(aggregate_search*yy,Inf)<=max(norm(aggregate_defect(),Inf),1e-10)*1.01+1e-12 || continue
                    ev=try assemble_residual(candidate,step_rates(yy,q),yy,time;
                                             plan=execution,residual_trial=true) catch err; is_physical_input_error(err) || rethrow(); nothing end
                    ev===nothing && continue
                    decision=try search_refinement(ev) catch err; is_physical_input_error(err) || rethrow(); nothing end
                    decision isa NamedTuple && hasproperty(decision,:balance_projection) &&
                        decision.balance_projection!==nothing || continue
                    tp=decision.balance_projection;ex=hasproperty(decision,:balance_extra) ? decision.balance_extra : Float64[]
                    length(ex)==length(extras) && size(tp.matrix,1)==size(p.matrix,1) || continue
                    joint=vcat(tp.matrix*ev.residual,ex);actual=0.5*sum(abs2,joint);trials+=1
                    isfinite(actual) && (best_balance=min(best_balance,actual))
                    equation=norm(ev.residual./rowscale,Inf)
                    if isfinite(actual) && actual<=base_balance*(1-1e-3) &&
                            equation<=max(tolerance,base_equation*(1+1e-5))
                        z=q;y=yy;r=ev.residual./workscale;nr=norm(r,Inf)
                        merit=0.5*(dot(r,r)+sum(abs2,aggregate_search*y))
                        push!(trace,(event=:conservation_block_step,iteration=iteration+1,block=id,alpha=alpha,
                            balance_merit_before=base_balance,balance_merit_after=actual,
                            original_residual_norm=equation,accepted_physical_step=false))
                        accepted=true;break
                    end
                end
                accepted && break
            end
            accepted && continue
            push!(trace,(event=:conservation_block_rejected,trials=trials,domain_rejections=domain_rejections,
                balance_merit_before=base_balance,best_balance_merit=best_balance))
            # If no local balance correction preserves the original equation
            # accuracy, let the coupled full-system search try instead. The
            # eventual physical check still requires every account to pass.
        end
        # If one equation block dominates, try solving its actual connected
        # state block with the rest held fixed. The block is discovered from
        # typed graph links and the full Jacobian, not a candidate or device
        # name. Reassemble every trial and accept only a decrease of the
        # complete residual merit with the actual aggregate constraint intact.
        if (search_refinement!==nothing || enforce_aggregates) &&
                strict_norm()>tolerance
            jac=try increment_scaled_jacobian(z) catch err
                (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                push!(trace,(event=:increment_block_jacobian_unavailable,reason=sprint(showerror,err)));nothing
            end
            if jac!==nothing
                offset=0;block_rows=Tuple{String,UnitRange{Int},Float64}[]
                for id in execution.equation_ids
                    value=initial.residual_by_equation[id];count=value isa Number ? 1 : length(vec(value))
                    rows=offset+1:offset+count;offset+=count
                    push!(block_rows,(id,rows,maximum(abs.(r[rows].*workscale[rows]./rowscale[rows]);init=0.0)))
                end
                sort!(block_rows;by=x->-x[3]);best=nothing;best_merit=merit
                # Compare a few damped full-system directions using actual
                # nonlinear trials. Stronger damping can avoid a direction
                # whose linear prediction is good but whose coupled field
                # products grow sharply at the trial point. This remains a
                # search choice; the original equations and accounts decide
                # whether a physical step is accepted.
                full_jac=try _law_scaled_jacobian(evaluate_z,z,r;lower_bounds=scaled_lower,
                    upper_bounds=scaled_upper,directions=state_directions) catch err; is_physical_input_error(err) || rethrow(); nothing end
                if full_jac!==nothing
                    m=length(state_directions)
                    # Aggregate views are part of the nonlinear search merit,
                    # not extra exact equations on an intermediate Newton
                    # direction. Final aggregate acceptance remains unchanged.
                    joint_jac=vcat(full_jac,aggregate_jacobian)
                    joint_rhs=vcat(r,aggregate_defect())
                    no_constraints=zeros(0,m)
                    for damping in (10.0,100.0,1000.0)
                        candidate_direction=try _law_resource_box_direction(
                            vcat(joint_jac,damping.*Matrix{Float64}(I,m,m)),no_constraints,
                            vcat(joint_rhs,zeros(m)),Float64[],state_directions,
                            z,scaled_lower,scaled_upper,fixed_state_indices) catch err; is_physical_input_error(err) || rethrow(); nothing end
                        candidate_direction===nothing && continue
                        for k in 0:max_backtracks
                            alpha=ldexp(1.0,-k);q=z.+alpha.*candidate_direction.direction;yy=physical_state(q)
                            _law_in_domain(index,yy,lower,upper) || continue
                            trial=try evaluate_z(q) catch err; is_physical_input_error(err) || rethrow(); nothing end
                            trial===nothing && continue
                            all(isfinite,trial) || continue
                            value=0.5*(dot(trial,trial)+sum(abs2,aggregate_search*yy))
                            if value<best_merit && value<=merit*(1-1e-3)
                                best=(z=q,y=yy,r=trial,alpha=alpha,equation="damped_full_system",
                                      state="damping=$(damping)")
                                best_merit=value
                            end
                        end
                    end
                end
                # Multiple dominant balance equations may describe coupled
                # aggregate views. Discover their actual differential states
                # from matching value/rate connections and solve the whole
                # selected group with all aggregate constraints at once.
                group_states=Set{String}();group_rows=Int[]
                for (eqid,rows,blocknorm) in block_rows
                    blocknorm>=0.5*strict_norm() || break
                    refs=[ref for ((target,_),ref) in execution.incoming if target==eqid &&
                          haskey(execution.state_blocks_by_id,ref.operator)]
                    matched=false
                    for ref in refs
                        ref.port=="value" || continue
                        any(x->x.operator==ref.operator && x.port=="rate",refs) || continue
                        block=execution.state_blocks_by_id[ref.operator]
                        if length(block.value_range)==length(rows)
                            push!(group_states,ref.operator);matched=true
                        end
                    end
                    matched && append!(group_rows,rows)
                end
                if length(group_states)>=2 && !isempty(group_rows)
                    # Enforce the dominant group's linearized equations as
                    # search constraints while retaining every other state as
                    # a coupled degree of freedom. Actual residual/account
                    # checks, not this linear prediction, decide acceptance.
                    constraints=vcat(aggregate_jacobian,jac[group_rows,:])
                    defects=vcat(aggregate_defect(),r[group_rows])
                    grouped=try _law_resource_box_direction(jac,constraints,r,defects,
                        state_directions,z,scaled_lower,scaled_upper,fixed_state_indices) catch err; err isa Union{ArgumentError,SingularException,LinearAlgebra.LAPACKException} || rethrow(); nothing end
                    if grouped!==nothing
                        for k in 0:max_backtracks
                            alpha=ldexp(1.0,-k);q=z.+alpha.*grouped.direction;yy=physical_state(q)
                            _law_in_domain(index,yy,lower,upper) || continue
                            norm(aggregate_search*yy,Inf)<=max(norm(aggregate_defect(),Inf),1e-10)*1.01+1e-12 || continue
                            trial=try evaluate_z(q) catch err; is_physical_input_error(err) || rethrow(); nothing end
                            trial===nothing && continue
                            all(isfinite,trial) || continue
                            value=0.5*(dot(trial,trial)+sum(abs2,aggregate_search*yy))
                            if value<best_merit && value<=merit*(1-1e-3)
                                best=(z=q,y=yy,r=trial,alpha=alpha,equation="connected_group",
                                      state=join(sort!(collect(group_states)),","))
                                best_merit=value
                            end
                        end
                    end
                end
                for (eqid,rows,blocknorm) in block_rows
                    blocknorm>=0.5*strict_norm() || break
                    sources=sort!(unique([ref.operator for ((target,_),ref) in execution.incoming
                        if target==eqid && ref.port=="value" && haskey(execution.state_blocks_by_id,ref.operator)]))
                    for sid in sources
                        block=execution.state_blocks_by_id[sid]
                        length(block.value_range)==length(rows) || continue
                        any(i->i in fixed_state_indices,block.value_range) && continue
                        columns=Int[]
                        for i in block.value_range
                            found=findall(d->length(d.indices)==1 && only(d.indices)==i,state_directions)
                            length(found)==1 || break
                            push!(columns,only(found))
                        end
                        length(columns)==length(rows) || continue
                        localJ=jac[rows,columns]
                        all(isfinite,localJ) && rank(localJ;rtol=1e-10)==length(columns) || continue
                        localstep=try -(localJ\r[rows]) catch err; err isa SingularException || rethrow(); continue end
                        all(isfinite,localstep) || continue
                        dz=zeros(length(z))
                        for (j,value) in zip(columns,localstep)
                            d=state_directions[j];dz[only(d.indices)]+=only(d.weights)*value
                        end
                        for k in 0:max_backtracks
                            alpha=ldexp(1.0,-k);q=z.+alpha.*dz;yy=physical_state(q)
                            _law_in_domain(index,yy,lower,upper) || continue
                            norm(aggregate_search*yy,Inf)<=max(norm(aggregate_defect(),Inf),1e-10)*1.01+1e-12 || continue
                            trial=try evaluate_z(q) catch err; is_physical_input_error(err) || rethrow(); nothing end
                            trial===nothing && continue
                            all(isfinite,trial) || continue
                            value=0.5*(dot(trial,trial)+sum(abs2,aggregate_search*yy))
                            # Do not let a nearly stationary block monopolize
                            # iterations that could use the full coupled solve.
                            if value<best_merit && value<=merit*(1-1e-3)
                                best=(z=q,y=yy,r=trial,alpha=alpha,equation=eqid,state=sid)
                                best_merit=value
                            end
                        end
                    end
                end
                if best!==nothing
                    before=merit;z=best.z;y=best.y;r=best.r;nr=norm(r,Inf);merit=best_merit
                    push!(trace,(event=:equation_state_block_step,iteration=iteration+1,equation=best.equation,
                        state=best.state,alpha=best.alpha,merit_before=before,merit_after=merit,
                        original_residual_norm=strict_norm(),accepted_physical_step=false))
                    continue
                end
            end
        end
        reused_direction=recent_linearization!==nothing
        direction = try
            if (search_refinement!==nothing || enforce_aggregates)
                jac= _law_scaled_jacobian(evaluate_z,z,r;lower_bounds=scaled_lower,
                    upper_bounds=scaled_upper,directions=state_directions)
                on_linearization===nothing || on_linearization(jac,z,r,workscale,rowscale,yprev,colscale,state_directions)
                # Minimize the same complete residual and aggregate merit used
                # by the nonlinear line search. An exact aggregate tangent
                # can conflict with the finite-difference DAE Jacobian even
                # though the aggregate must hold at the accepted state.
                joint_jac=vcat(jac,aggregate_jacobian)
                joint_rhs=vcat(r,aggregate_defect())
                no_constraints=zeros(0,length(state_directions))
                proposed=_law_resource_box_direction(joint_jac,no_constraints,joint_rhs,Float64[],state_directions,
                    z,scaled_lower,scaled_upper,fixed_state_indices)
                if norm(proposed.direction,Inf)>1
                    # A very large dimensionless direction can have a tiny
                    # linear defect but a poor nonlinear trial. Test a
                    # regularized solve of the same complete equations and
                    # constraints, and use it only on actual merit decrease.
                    m=length(state_directions)
                    alternative=try
                        _law_resource_box_direction(vcat(joint_jac,Matrix{Float64}(I,m,m)),no_constraints,
                            vcat(joint_rhs,zeros(m)),Float64[],state_directions,
                            z,scaled_lower,scaled_upper,fixed_state_indices)
                    catch err
                        (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                        push!(trace,(event=:regularized_direction_failed,iteration=iteration+1,
                            reason=sprint(showerror,err)))
                        nothing
                    end
                    if alternative!==nothing
                        # Compare the actual first admissible backtracked
                        # decrease of both directions. A regularized full step
                        # is not automatically better than a feasible Newton
                        # direction at a smaller step.
                        function first_decrease(d)
                            for k in 0:max_backtracks
                                alpha=ldexp(1.0,-k);q=z.+alpha.*d.direction;yy=physical_state(q)
                                _law_in_domain(index,yy,lower,upper) || continue
                                trial=try evaluate_z(q) catch err; is_physical_input_error(err) || rethrow(); nothing end
                                trial===nothing && continue
                                all(isfinite,trial) || continue
                                value=0.5*(dot(trial,trial)+sum(abs2,aggregate_search*yy))
                                value<merit*(1-1e-4*alpha) && return (value,alpha)
                            end
                            (Inf,0.0)
                        end
                        plain_value,plain_alpha=first_decrease(proposed)
                        regularized_value,regularized_alpha=first_decrease(alternative)
                        if regularized_value<plain_value
                            proposed=merge(alternative,(preconditioner_type="regularized constrained full residual",))
                        end
                        push!(trace,(event=:direction_merit_comparison,iteration=iteration+1,
                            newton_merit=plain_value,newton_alpha=plain_alpha,
                            regularized_merit=regularized_value,regularized_alpha=regularized_alpha))
                    end
                end
                if valid_fallback!==nothing
                    # A balance refinement can magnify row scales by many
                    # orders of magnitude. Penalize directions according to
                    # actual Jacobian column sensitivity and prefer this
                    # candidate only when the real trial both improves the
                    # search merit and remains within the original residual
                    # tolerance. This is a direction choice, not an extra
                    # acceptance condition.
                    column_norms=[norm(view(joint_jac,:,j)) for j in axes(joint_jac,2)]
                    weights=100 .* max.(sqrt.(column_norms),1.0)
                    if all(isfinite,weights)
                        m=length(state_directions)
                        scaled=try
                            _law_resource_box_direction(vcat(joint_jac,Matrix(Diagonal(weights))),no_constraints,
                                vcat(joint_rhs,zeros(m)),Float64[],state_directions,
                                z,scaled_lower,scaled_upper,fixed_state_indices)
                        catch err
                            (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                            push!(trace,(event=:scaled_direction_failed,iteration=iteration+1,
                                reason=sprint(showerror,err)))
                            nothing
                        end
                        if scaled!==nothing
                            q=z.+scaled.direction;yy=physical_state(q)
                            trial=if _law_in_domain(index,yy,lower,upper)
                                try evaluate_z(q) catch err
                                    (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                                    push!(trace,(event=:scaled_trial_failed,iteration=iteration+1,
                                        reason=sprint(showerror,err)))
                                    nothing
                                end
                            else
                                nothing
                            end
                            if trial!==nothing && all(isfinite,trial)
                                trial_merit=0.5*(dot(trial,trial)+sum(abs2,aggregate_search*yy))
                                original_trial=norm(trial.*workscale./rowscale,Inf)
                                if trial_merit<merit && original_trial<=tolerance
                                    proposed=merge(scaled,(preconditioner_type="column-scaled constrained full residual",))
                                end
                            end
                        end
                    end
                end
                proposed
            else
                _law_newton_direction(evaluate_z,z,r;
                    plan=execution,lower_bounds=scaled_lower,upper_bounds=scaled_upper,
                    fixed_columns=fixed_state_indices,coupled_directions=state_directions,linearization=recent_linearization,
                    column_rows,linear_solver)
            end
        catch err
            (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
            if reused_direction
                recent_linearization=nothing
                cache[]=nothing
                continue
            end
            valid_fallback===nothing || return preserved_fallback("direction: $(sprint(showerror,err))")
            return _law_failure(index, y, time, :linear_solve_failed, sprint(showerror, err), iteration, strict_norm(), r .* workscale, nothing, trace)
        end
        if cache!==nothing && !reused_direction
            cache[]=(;candidate,width=rate_width,basis=state_directions,columns=copy(colscale),rows=copy(workscale),jac=direction.linearization)
        elseif reused_direction
            push!(trace,(event=:reused_implicit_linearization,iteration=iteration+1))
        end
        if track_search && hasproperty(direction,:linearization)
            accepted_search=(matrix=direction.linearization.jacobian,scale=copy(workscale))
        end
        # At an active bound, or so close that no configured backtrack can
        # remain feasible, re-solve the complete residual with the limiting
        # direction component fixed. This is a search direction only: the
        # physical state is not clipped, its bounds remain in force, and the
        # original full-residual tolerance still decides acceptance.
        if search_refinement===nothing
            fixed=collect(fixed_state_indices)
            minimum_search_alpha=ldexp(1.0,-max_backtracks)
            while true
                outward=[i for i in eachindex(z) if !(i in fixed) &&
                    ((isfinite(scaled_lower[i]) && direction.direction[i]<0 &&
                      (z[i]-scaled_lower[i])/(-direction.direction[i]) <
                        (z[i]-scaled_lower[i]<=128eps(Float64)*max(abs(z[i]),1.0) ? 1/16 : minimum_search_alpha)) ||
                     (isfinite(scaled_upper[i]) && direction.direction[i]>0 &&
                      (scaled_upper[i]-z[i])/direction.direction[i] <
                        (scaled_upper[i]-z[i]<=128eps(Float64)*max(abs(z[i]),1.0) ? 1/16 : minimum_search_alpha)))]
                isempty(outward) && break
                append!(fixed,outward)
                direction=try _law_newton_direction(evaluate_z,z,r;
                    plan=execution,lower_bounds=scaled_lower,upper_bounds=scaled_upper,
                    fixed_columns=fixed,coupled_directions=state_directions,
                    linearization=direction.linearization,linear_solver) catch err
                    (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                    valid_fallback===nothing || return preserved_fallback("active direction: $(sprint(showerror,err))")
                    return _law_failure(index,y,time,:linear_solve_failed,
                        "active-bound direction failed: $(sprint(showerror,err))",iteration,strict_norm(),r.*workscale,nothing,trace)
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
            valid_fallback===nothing || return preserved_fallback("nonfinite direction")
            return _law_failure(index, y, time, :nonfinite_step, "implicit Newton step is non-finite", iteration, strict_norm(), r .* workscale, nothing, trace)
        end
        accepted = false
        alpha = 1.0
        for backtrack in 0:max_backtracks
            ztrial = z .+ alpha .* dz
            ytrial = physical_state(ztrial)
            if _law_in_domain(index, ytrial, lower, upper)
                trial_error = ""
                trial = try
                    evaluate_z(ztrial)
                catch err
                    (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                    trial_error = sprint(showerror, err)
                    nothing
                end
                if trial !== nothing && all(isfinite, trial)
                    ntrial = norm(trial, Inf)
                    original_trial_norm=norm(trial.*workscale./rowscale,Inf)
                    trial_merit = 0.5*(dot(trial,trial)+sum(abs2,aggregate_search*ytrial))
                    # The dense constrained Newton direction minimizes the
                    # complete scaled residual in L2. Globalize against the
                    # same merit; acceptance still checks every row in Inf.
                    if trial_merit < merit * (1 - 1e-4 * alpha) || (search_refinement===nothing && ntrial <= tolerance)
                        if cache!==nothing
                            recent_linearization=alpha==1 && ntrial<=0.5nr ?
                                (reused_direction ? recent_linearization : cache[].jac) : nothing
                            reused_direction && recent_linearization===nothing && (cache[]=nothing)
                        end
                        z, y, r, nr, merit = ztrial, ytrial, trial, ntrial, trial_merit
                        push!(trace, (event=:accepted, iteration=iteration + 1,
                                      alpha=alpha, residual_norm=original_trial_norm,
                                      iteration_residual_norm=nr, residual_l2=sqrt(2merit)))
                        accepted = true
                        break
                    end
                    push!(trace, (event=:backtrack, iteration=iteration + 1,
                                  alpha=alpha, residual_norm=original_trial_norm,
                                  iteration_residual_norm=ntrial, residual_l2=sqrt(2trial_merit),
                                  reason="did not reduce complete scaled residual merit"))
                else
                    push!(trace, (event=:backtrack, iteration=iteration + 1,
                                  alpha=alpha, residual_norm=Inf,
                                  reason=isempty(trial_error) ? "nonfinite residual" : trial_error))
                end
            else
                push!(trace, (event=:backtrack, iteration=iteration + 1,
                              alpha=alpha, residual_norm=Inf, reason="trial violates state bounds"))
                # A root near an empty pool can put the full Newton trial
                # just beyond the face for many successive iterations.
                # Try the interior fraction of the feasible ray before
                # halving. Never project the state or change the merit test.
                if backtrack==0 && search_refinement===nothing
                    limit=Inf
                    face=0
                    for i in eachindex(z)
                        iszero(dz[i]) && continue
                        bound=dz[i]>0 ? scaled_upper[i] : scaled_lower[i]
                        distance=(bound-z[i])/dz[i]
                        if distance<limit
                            limit=distance
                            face=i
                        end
                    end
                    interior=(1-sqrt(eps(Float64)))*limit
                    if 0.5<interior<alpha
                        push!(trace,(event=:fraction_to_boundary,iteration=iteration+1,
                            state_index=face,limit=limit,alpha=interior))
                        alpha=interior
                        continue
                    end
                end
            end
            alpha *= 0.5
        end
        if !accepted
            if reused_direction
                recent_linearization=nothing
                cache[]=nothing
                continue
            end
            # Near a turning point the unconstrained Newton direction can
            # be tangent to a face of the state box. Rebuild the full
            # derivative (including cross-column couplings), then reduce
            # the trust radius in column-equilibrated coordinates. Only
            # actual decrease of the original merit can restart Newton.
            if valid_fallback===nothing
                try
                    A=_law_scaled_jacobian(evaluate_z,z,r;lower_bounds=scaled_lower,
                        upper_bounds=scaled_upper,directions=state_directions)
                    Jaug=vcat(A,aggregate_jacobian)
                    m=size(Jaug,2)
                    column_scale=[max(norm(c),sqrt(eps(Float64))) for c in eachcol(Jaug)]
                    rhs=vcat(r,aggregate_defect(),zeros(m))
                    damping=sqrt(eps(Float64))
                    while damping<=inv(sqrt(eps(Float64)))
                        model=vcat(Jaug,Diagonal(sqrt(damping).*column_scale))
                        step=_law_resource_box_direction(model,zeros(0,m),rhs,Float64[],
                            state_directions,z,scaled_lower,scaled_upper,fixed_state_indices)
                        proposal=z.+step.direction
                        proposal==z && break
                        state=physical_state(proposal)
                        damping*=16
                        _law_in_domain(index,state,lower,upper) || continue
                        residual=try
                            evaluate_z(proposal)
                        catch err
                            is_physical_input_error(err) || rethrow()
                            continue
                        end
                        value=0.5*(dot(residual,residual)+sum(abs2,aggregate_search*state))
                        value<merit || continue
                        cache===nothing || (cache[]=nothing)
                        recent_linearization=nothing
                        z,y,r,nr,merit=proposal,state,residual,norm(residual,Inf),value
                        accepted=true
                        push!(trace,(event=:bounded_damped_step,iteration=iteration+1,
                            regularization=damping/16,residual_norm=strict_norm(),residual_l2=sqrt(2merit)))
                        break
                    end
                catch err
                    (is_physical_input_error(err) || err isa Union{SingularException,LinearAlgebra.LAPACKException}) || rethrow()
                    push!(trace,(event=:bounded_damping_failed,reason=sprint(showerror,err)))
                end
                accepted && continue
            end
            valid_fallback===nothing || return preserved_fallback("no bounded residual descent")
            return _law_failure(index, y, time, :line_search_failed,
                "no bounded implicit Newton step reduced the shared scaled residual", iteration, strict_norm(),
                r .* workscale, nothing, trace)
        end
    end
    error("unreachable")
end
