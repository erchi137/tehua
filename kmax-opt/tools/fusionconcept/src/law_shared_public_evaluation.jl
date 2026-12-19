"""Shared production evaluation for actual assembled native trajectories."""
function evaluate(candidate::Candidate,start::Evaluation,trajectory::AbstractVector{<:LawSolveResult};
                  initial_rate_known::Bool=true,stability_tolerance::Real=1e-3)
    native_spatial_account_for_trajectory(candidate,start,trajectory;
        include_initial=initial_rate_known,stability_tolerance=stability_tolerance)
end

"""Translate a legacy semantic compilation without dropping actual power states."""
function _shared_semantic_compilation(compilation::SemanticCompilation)
    model=compilation.model
    conserved=!(isempty(model.conserved_processes) && isempty(model.algebraic_relations) &&
        isempty(model.computed_processes) && isempty(model.residual_relations) && isempty(model.derived_relations))
    conserved && return (compilation,Dict{String,String}())
    imported=import_legacy_thermal(model)
    mapping=Dict{String,String}()
    power=get(compilation.report,"power_actuator",nothing)
    power_metadata=nothing
    if power isa AbstractDict
        matches=filter(m->String(m.process_id)==String(get(power,"matched_process","")) &&
            String(m.store_id)==String(get(power,"store_id","")),semantic_power_actuator_matches(model))
        length(matches)==1 || throw(ArgumentError("legacy power actuator source cannot be matched to its actual declared input"))
        loss=String(get(power,"loss_process",""));isempty(loss) && throw(ArgumentError("legacy power conversion process is missing"))
        translated=_sem_import_legacy_power(imported,model,only(matches),loss,power)
        imported=translated.model
        power_metadata=translated.metadata
        mapping[String(power["state_operator"])]= "semantic_state_"*String(translated.metadata["actuator_state"])
        if Int(get(power,"stage",0))==3
            mapping[String(power["sensor_state_operator"])]= "semantic_state_"*String(translated.metadata["sensor_state"])
        end
    end
    shared=lower_semantic_model(imported)
    haskey(compilation.report,"semantic_generation") &&
        (shared.report["semantic_generation"]=deepcopy(compilation.report["semantic_generation"]))
    power_metadata===nothing || (shared.report["legacy_power_translation"]=power_metadata)
    shared,mapping
end

"""Map actual old state/rate blocks and verify each declared physical process."""
function _shared_semantic_sample(old::SemanticCompilation,new::SemanticCompilation,ev::Evaluation,mapping;
                                 reconstruction_tolerance::Real=1e-3)
    isfinite(reconstruction_tolerance) && reconstruction_tolerance>0 ||
        throw(ArgumentError("legacy reconstruction tolerance must be finite and positive"))
    oldidx=state_index(old.candidate);newidx=state_index(new.candidate)
    oldidx.unknown_count==newidx.unknown_count && oldidx.differential_count==newidx.differential_count ||
        throw(ArgumentError("legacy and shared dynamic states do not match"))
    targets=Dict(b.operator_id=>b for b in newidx.blocks)
    y=fill(NaN,newidx.unknown_count);ydot=fill(NaN,newidx.differential_count)
    for b in oldidx.blocks
        id=get(mapping,b.operator_id,b.operator_id);haskey(targets,id) || throw(ArgumentError("legacy state $id has no declared shared state"))
        target=targets[id]
        b.role==target.role && length(b.value_range)==length(target.value_range) || throw(ArgumentError("state role or shape changed for $id"))
        y[target.value_range]=ev.y[b.value_range]
        if b.rate_range!==nothing
            target.rate_range!==nothing && length(b.rate_range)==length(target.rate_range) || throw(ArgumentError("state rate shape changed for $id"))
            ydot[target.rate_range]=ev.ydot[b.rate_range]
        end
    end
    all(isfinite,y) && all(isfinite,ydot) || throw(ArgumentError("actual legacy state or rate is incomplete"))
    converted=assemble_residual(new.candidate,ydot,y,ev.time)
    # The generated legacy actuator/sensor names differ from their declared
    # conserved counterparts. Check every actual equation, including their
    # dynamic rows, after applying that exact state translation. Use the
    # declared scaled trajectory criterion (default 1e-3), not the separate
    # 1e-2 production balance criterion or a stricter diagnostic threshold.
    equation_mapping=Dict{String,String}()
    power=get(old.report,"power_actuator",nothing)
    if power isa AbstractDict
        equation_mapping["semantic_power_actuator_balance"]="semantic_balance_legacy_power_evolution_actuator"
        Int(get(power,"stage",0))==3 &&
            (equation_mapping["semantic_power_sensor_balance"]="semantic_balance_legacy_power_evolution_sensor")
    end
    mapped=Set(get(equation_mapping,String(id),String(id)) for id in keys(ev.residual_by_equation))
    mapped==Set(String.(keys(converted.residual_by_equation))) ||
        throw(ArgumentError("legacy and shared equation coverage differs"))
    for (id,oldvalue) in ev.residual_by_equation
        target=get(equation_mapping,String(id),String(id))
        newvalue=converted.residual_by_equation[target]
        a=oldvalue isa Real ? [Float64(oldvalue)] : Float64.(vec(oldvalue))
        b=newvalue isa Real ? [Float64(newvalue)] : Float64.(vec(newvalue))
        length(a)==length(b) && all(isfinite,a) && all(isfinite,b) ||
            throw(ArgumentError("legacy or shared assembled residual is invalid for $id"))
        fallback=max(maximum(abs,a;init=0.0),maximum(abs,b;init=0.0),1.0)
        scales=_law_component_values(get(old.candidate.operators[String(id)].metadata,"residual_scale",nothing),
            length(a),fallback,"legacy equation $id residual")
        all(i->abs(a[i]-b[i])<=reconstruction_tolerance*scales[i]+16eps(Float64)*max(abs(a[i]),abs(b[i])),eachindex(a)) ||
            throw(ArgumentError("legacy and shared assembled residual differ for $id"))
    end
    for (id,entry) in get(old.source_map,"processes",Dict())
        haskey(new.source_map["processes"],id) || throw(ArgumentError("legacy physical process $id is absent from shared model"))
        oldop=String(get(entry,"flow_operator",""));newop=String(get(new.source_map["processes"][id],"model_operator",""))
        oldtrace=get(ev.operator_traces,oldop,nothing);newtrace=get(converted.operator_traces,newop,nothing)
        oldtrace isa AbstractDict && newtrace isa AbstractDict || throw(ArgumentError("actual process trace is unavailable for $id"))
        a=get(oldtrace,"power",nothing);b=get(newtrace,"root",nothing)
        # Both values are power in watts; the 1 W reference follows the
        # existing legacy replay, independently of the system balance.
        a isa Real && b isa Real && isfinite(a) && isfinite(b) &&
            isapprox(a,b;rtol=reconstruction_tolerance,atol=reconstruction_tolerance*1.0) ||
            throw(ArgumentError("legacy and shared process power differ for $id"))
    end
    converted
end

"""Translate actual semantic states and return the common evaluated trajectory."""
function _semantic_shared_reassessment(compilation::SemanticCompilation,start::Evaluation,
        trajectory::AbstractVector{<:LawSolveResult};reconstruction_tolerance::Real=1e-3,
        initial_rate_known::Bool=true,stability_duration_s=nothing)
    shared,mapping=_shared_semantic_compilation(compilation)
    if shared === compilation
        initial=start;steps=trajectory
    else
        initial=_shared_semantic_sample(compilation,shared,start,mapping;reconstruction_tolerance)
        steps=LawSolveResult[]
        for step in trajectory
            step.status==:converged && step.evaluation isa Evaluation || throw(ArgumentError("actual legacy trajectory is incomplete"))
            ev=_shared_semantic_sample(compilation,shared,step.evaluation,mapping;reconstruction_tolerance)
            push!(steps,LawSolveResult(step.status,ev.y,ev.ydot,step.time,step.iterations,step.residual_norm,
                ev.residual,ev,step.failure,step.trace,step.step_method))
        end
    end
    report=semantic_conserved_report(shared,initial,steps;initial_rate_known,stability_duration_s)
    (report=report,compilation=shared,start=initial,trajectory=steps)
end

"""Evaluate semantic models through declared contributions; reference is optional."""
function evaluate(compilation::SemanticCompilation,start::Evaluation,
                  trajectory::AbstractVector{<:LawSolveResult},reference::AbstractDict=Dict{String,Any}();
                  reconstruction_tolerance::Real=1e-3,initial_rate_known::Bool=true,stability_duration_s=nothing)
    converted=_semantic_shared_reassessment(compilation,start,trajectory;reconstruction_tolerance,initial_rate_known,stability_duration_s)
    report=converted.report;shared=converted.compilation;initial=converted.start;steps=converted.trajectory
    isempty(reference) || semantic_apply_compatible_reference!(report,shared,initial,steps,reference)
    report
end

semantic_reference_report(compilation::SemanticCompilation,start::Evaluation,
                          trajectory::AbstractVector{<:LawSolveResult},reference::AbstractDict=Dict{String,Any}();kwargs...) =
    evaluate(compilation,start,trajectory,reference;kwargs...)
