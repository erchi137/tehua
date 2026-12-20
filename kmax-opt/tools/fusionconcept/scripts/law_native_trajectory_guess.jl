"""Read a source-bound trajectory to initialize Newton iterations on a related graph."""
function native_parent_trajectory_guess(candidate, path, digest, start, dt, steps, tolerance, trajectory_tolerance,
                                        child_initial, child_initial_rate)
    source_bytes=read(path)
    bytes2hex(sha256(IOBuffer(source_bytes)))==digest || error("warm-start trajectory checksum differs")
    saved=TOML.parse(String(source_bytes))
    solver=saved["solver"]
    frames=saved["implicit_trajectory"]
    solver["status"]=="converged" && solver["completed_steps"]==solver["requested_steps"]==steps==length(frames) &&
        solver["dt_s"]==dt && solver["trajectory_initial_time_s"]==start &&
        solver["acceptance_tolerance"]==tolerance && solver["trajectory_numerical_tolerance"]==trajectory_tolerance ||
        error("warm-start trajectory has a different accepted window or numerical protocol")
    parent=FusionConceptStage01.IR.candidate_from_dict(saved["candidate_graph"])
    parent.id in (candidate.parent_id,candidate.id) || error("warm-start source is not the selected parent")
    if parent.id==candidate.id
        initialized=saved_constructed_state_ports(saved,parent)
        native_evaluation_graph_equal(parent,candidate;initialized_state_ports=initialized) ||
            error("warm-start source reuses the candidate ID for a different graph")
    end
    prior_index=state_index(parent)
    next_index=state_index(candidate)
    parent_blocks=Dict(b.operator_id=>b for b in prior_index.blocks)
    pairs=Tuple{UnitRange{Int},UnitRange{Int}}[]
    shared=String[]
    unmatched=String[]
    initial_comparison=Dict{String,Any}()
    parent_initial=Float64.(solver["trajectory_initial_state"])
    parent_rate=Float64.(solver["trajectory_initial_rate"])
    get(solver,"trajectory_initial_rate_known",false)===true && length(parent_initial)==prior_index.unknown_count &&
        length(parent_rate)==prior_index.differential_count && all(isfinite,parent_initial) && all(isfinite,parent_rate) ||
        error("warm-start parent lacks its actual constructed initial state and rates")
    for block in next_index.blocks
        id=block.operator_id
        prior=get(parent_blocks,id,nothing)
        if prior===nothing || block.role!=prior.role || block.physical_domain!=prior.physical_domain ||
                length(block.value_range)!=length(prior.value_range) ||
                candidate.operators[id].outputs["value"].type.physical!=parent.operators[id].outputs["value"].type.physical
            push!(unmatched,id)
        else
            push!(pairs,(block.value_range,prior.value_range))
            push!(shared,id)
            source_values=parent_initial[prior.value_range]
            actual_values=child_initial[block.value_range]
            row=Dict{String,Any}("parent"=>source_values,"child"=>actual_values,"unit"=>block.unit,
                "maximum_absolute_difference"=>maximum(abs.(actual_values.-source_values)))
            if block.rate_range!==nothing
                row["parent_initial_rate"]=parent_rate[prior.rate_range]
                row["child_initial_rate"]=child_initial_rate[block.rate_range]
            end
            initial_comparison[id]=row
        end
    end
    isempty(shared) && error("warm-start graphs have no compatible states")
    hints=Vector{Vector{Float64}}()
    expected_time=Float64(start)
    for frame in frames
        expected_time+=dt
        isapprox(frame["time_s"],expected_time;rtol=16eps(Float64),atol=0) ||
            error("warm-start times do not match the integration grid")
        values=Float64.(frame["y"])
        length(values)==prior_index.unknown_count && all(isfinite,values) || error("invalid warm-start state")
        push!(hints,values)
    end
    function guess(step,previous)
        initial=copy(previous)
        for (target,source) in pairs
            initial[target].=view(hints[step],source)
        end
        initial
    end
    receipt=Dict("parent_candidate"=>parent.id,"source_result"=>abspath(path),"source_sha256"=>digest,
        "shared_states"=>shared,"unmatched_child_states"=>unmatched,"initial_state_comparison"=>initial_comparison,
        "usage"=>"Newton initial iterates only; every accepted step evaluates the child equations and declared interval accounts")
    (guess=guess,receipt=receipt)
end
