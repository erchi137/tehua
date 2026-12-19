"""Evaluate requested local stability using every state of the assembled residual.

The equilibrium is the supplied initial state, never a trajectory point silently
assumed to be an equilibrium. The window is the actual accepted implicit
trajectory. Missing requests are not interpreted as a stability pass.
"""
function semantic_declared_stability(compilation::SemanticCompilation, start::Evaluation,
                                    trajectory; equilibrium::Bool=false, window::Bool=false,
                                    tolerance::Real=1e-3)
    candidate = compilation.candidate
    index = start.state_index
    plan = build_execution_plan(candidate)
    signature(idx)=(idx.unknown_count,idx.differential_count,[(b.operator_id,b.role,b.value_range,b.rate_range) for b in idx.blocks])
    signature(index)==signature(plan.state_index) ||
        throw(DimensionMismatch("stability state index differs from complete assembled candidate"))
    scales = zeros(Float64, index.unknown_count)
    for block in index.blocks
        scales[block.value_range] .= block.reference_scale
    end
    function sampled_residual(samples)
        require_consistent_evaluation_inputs(candidate,samples)
        by_time=Dict(Float64(s.time)=>s for s in samples)
        length(by_time)==length(samples) || throw(ArgumentError("stability samples have duplicate times"))
        probe_cache=(;plan,valid=Ref(false),time=Ref(NaN),
            computed=Dict{Tuple{String,String},Any}(),dirty=Set{Tuple{String,String}}(),
            y=zeros(index.unknown_count),rates=zeros(index.differential_count))
        (ydot,y,t)->begin
            sample=get(by_time,Float64(t),nothing)
            sample===nothing && throw(ArgumentError("stability residual time has no actual input snapshot"))
            function probe()
                assemble_residual(candidate,ydot,y,t;plan,residual_trial=true,
                    capture_traces=false,probe_cache).residual
            end
            # The first probe materializes the accepted input and time
            # ports. Later probes read those private copies in graph order.
            probe_cache.valid[] && isequal(probe_cache.time[],Float64(t)) ? probe() :
                with_evaluation_inputs(probe,candidate,sample)
        end
    end
    rows = residual_row_scales(candidate, start;plan=plan)
    result = Dict{String,Any}(
        "state_count"=>index.unknown_count,
        "differential_state_count"=>index.differential_count,
        "algebraic_state_count"=>index.unknown_count-index.differential_count,
        "scope"=>"assembled model only; local perturbations, declared discretization and task; unmodeled modes excluded",
        "equilibrium"=>Dict{String,Any}("status"=>"not_requested"),
        "window"=>Dict{String,Any}("status"=>"not_requested"))
    if equilibrium
        try
            forcing_samples=Evaluation[start]
            for step in trajectory
                step.status==:converged && step.evaluation isa Evaluation || throw(ArgumentError("actual forcing window contains an unaccepted sample"))
                push!(forcing_samples,step.evaluation)
            end
            forcing=_native_stationary_forcing(candidate,forcing_samples)
            get(forcing,"status","")=="verified" || throw(ArgumentError("explicit forcing is not verified constant over the actual window"))
            residual=sampled_residual(forcing_samples)
            eq = law_dae_equilibrium_stability(residual,index,start.y,start.time;
                state_scales=scales,residual_scales=rows,equilibrium_tolerance=tolerance)
            result["equilibrium"] = Dict{String,Any}(
                "status"=>String(eq.status), "growth_rate_s"=>eq.growth_rate_s,
                "finite_modes_s_inv"=>[Dict("real"=>real(x),"imag"=>imag(x)) for x in eq.finite_modes_s_inv],
                "infinite_mode_count"=>eq.infinite_mode_count,
                "indeterminate_mode_count"=>eq.indeterminate_mode_count,
                "algebraic_constraints_included"=>eq.algebraic_constraints_included,
                "algebraic_state_count"=>eq.algebraic_state_count,
                "algebraic_constraint_count"=>eq.algebraic_constraint_count,
                "effective_dynamic_mode_count"=>(eq.status==:computed ? eq.effective_dynamic_mode_count : "unknown"),
                "constrained_differential_mode_count"=>(eq.status==:computed ? eq.constrained_differential_mode_count : "unknown"),
                "stationary_forcing"=>forcing,
                "scaled_residual_norm"=>eq.scaled_residual_norm,"failure"=>eq.failure,
                "method"=>"complete residual generalized DAE pencil at supplied initial state")
        catch err
            result["equilibrium"] = Dict{String,Any}("status"=>"incomplete","failure"=>sprint(showerror,err))
        end
    end
    if window
        try
            samples = Evaluation[start]
            for step in trajectory
                step.evaluation === nothing && throw(ArgumentError("accepted trajectory is missing an evaluation"))
                step.status==:converged || throw(ArgumentError("stability window contains an unaccepted step"))
                signature(step.evaluation.state_index)==signature(index) || throw(DimensionMismatch("stability window omits or reorders an assembled state"))
                push!(samples,step.evaluation)
            end
            length(samples)>=2 || throw(ArgumentError("window requires at least one accepted step"))
            residual=sampled_residual(samples)
            # Reconstruct the exact row-scale inputs used by each implicit
            # step: zero rate at the preceding state and the new step time.
            # Explicitly declared scales remain fixed; fallback scales may vary.
            step_rows=_law_implicit_predictor_row_scales(candidate,samples;plan=plan)
            method=only(unique(step.step_method for step in trajectory))
            win = law_dae_window_growth(residual,index,[x.y for x in samples],[x.time for x in samples];
                state_scales=scales,residual_scales=rows,step_residual_scales=step_rows,
                initial_rates=start.ydot,step_method=method,recorded_rates=[x.ydot for x in samples],trajectory_tolerance=tolerance)
            result["window"] = Dict{String,Any}(
                "status"=>String(win.status),"growth_rate_s"=>win.window_growth_rate_s,
                "amplification"=>win.amplification,"duration_s"=>win.duration_s,
                "step_amplification"=>win.step_amplification,
                "scaled_step_residual_norm"=>win.scaled_step_residual_norm,
                "failure"=>win.failure,
                "time_start_s"=>start.time,"time_end_s"=>last(samples).time,
                "method"=>"full $method discrete tangent including algebraic constraints",
                "perturbation_scale"=>"declared state reference scales")
            win.status==:computed && (result["window"]["dominant_direction"]=win.dominant_direction)
        catch err
            result["window"] = Dict{String,Any}("status"=>"incomplete","failure"=>sprint(showerror,err))
        end
    end
    for kind in ("equilibrium","window")
        row=result[kind]
        rate=get(row,"growth_rate_s",nothing)
        row["perturbation_response"]=if row["status"]=="not_requested"
            "not_requested"
        elseif row["status"]!="computed" || !(rate isa Real && isfinite(rate))
            "unknown"
        elseif rate>0
            "growing"
        elseif rate<0
            "decaying"
        else
            "neutral"
        end
    end
    result
end
