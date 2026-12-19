"""Rule matches exposed by the Part 05 layer-specific editors."""
function part05_rule_matches(candidate::Candidate)
    validate_candidate!(candidate)
    matches = NamedTuple[]
    append!(matches, part05_physical_rule_matches(candidate))
    append!(matches, semantic_surface_geometry_matches(candidate))
    append!(matches, part05_control_rule_matches(candidate))
    append!(matches, part05_topology_control_matches(candidate))
    matches
end

function _part05_layer(match)
    hasproperty(match, :layer) || throw(ArgumentError("Part 05 rule match is missing its layer"))
    String(getproperty(match, :layer))
end

"""Apply one match selected by the caller's search state and RNG."""
function part05_apply_rule(candidate::Candidate, match::NamedTuple;
                           rng=Random.default_rng(), child_id::String)
    layer = _part05_layer(match)
    if layer == "G2" && get(match, :action, nothing) == :reshape_semantic_surface
        return semantic_apply_surface_geometry(candidate, match; child_id)
    end
    if layer in ("G1", "G2")
        return part05_apply_physical_rule(candidate, match; rng, child_id)
    elseif layer == "G3"
        if hasproperty(match, :action) && match.action == :insert_control_filter
            return part05_topology_apply_control(candidate,match;child_id,
                choice_time_constant_s=Float64(get(match,:choice_time_constant_s,5.0e-5)))
        end
        return part05_apply_control_rule(candidate, match; rng, child_id)
    end
    throw(ArgumentError("unsupported Part 05 rule layer '$layer'"))
end

"""ID/name-independent exact input key plus the task settings that affect reuse.

The key deliberately includes the candidate graph's literal input/state values,
typed ASTs, operator metadata and port connections through `structural_identity`.
Solver/evaluation settings are supplied separately by the caller because they
are part of the evaluated task even though they are not graph nodes.
"""
part05_evaluation_key(candidate::Candidate, evaluation_settings, solve_settings) =
    repr((candidate.format_version, structural_identity(candidate), evaluation_settings,
          solve_settings))

