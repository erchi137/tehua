# Bounded typed G3 edits over the common Candidate graph.
# This file deliberately does not declare or alter the public graph types.

import Random

function _law_g3_reachable_ast(op::HyperOperator)
    op.kind == :ast || return String[]
    reachable = String[]
    seen = Set{String}()
    function visit(id::String)
        id in seen && return
        haskey(op.ast, id) || throw(ArgumentError("$(op.id) references missing AST node '$id'"))
        push!(seen, id)
        push!(reachable, id)
        for arg in op.ast[id].args
            startswith(arg, "\$") || visit(arg)
        end
    end
    visit(op.root)
    reachable
end

"""Find the K-valued measurement input used by a reachable PI AST primitive."""
function _law_g3_measurement_input(op::HyperOperator)
    op.layer == "G3" && op.kind == :ast || return nothing
    for node_id in _law_g3_reachable_ast(op)
        node = op.ast[node_id]
        node.op in (:controller_command, :controller_integral_rate) || continue
        isempty(node.args) && throw(ArgumentError("$(op.id).$node_id has no controller measurement argument"))
        arg = first(node.args)
        startswith(arg, "\$") || throw(ArgumentError("$(op.id).$node_id measurement must be an input port"))
        port = arg[2:end]
        haskey(op.inputs, port) || throw(ArgumentError("$(op.id).$node_id uses undeclared measurement input '$port'"))
        _compatible(op.inputs[port], TypeSpec("K", :scalar)) ||
            throw(ArgumentError("$(op.id).$port is a controller measurement but is not scalar temperature"))
        return port
    end
    nothing
end

"""Return typed controller-measurement sinks and their current sources."""
function _law_g3_measurement_sinks(candidate::Candidate)
    sinks = NamedTuple{(:target, :source),Tuple{PortRef,PortRef}}[]
    for op in values(candidate.operators)
        port = _law_g3_measurement_input(op)
        port === nothing && continue
        edges = [c for c in candidate.connections if c.target.operator == op.id && c.target.port == port]
        length(edges) == 1 || throw(ArgumentError("$(op.id).$port must have exactly one measurement connection"))
        edge = only(edges)
        push!(sinks, (target=edge.target, source=edge.source))
    end
    sinks
end

"""Find typed measurement inputs for PI controllers and first-order filters."""
function _law_g3_control_measurement_inputs(candidate::Candidate)
    targets = Dict{Tuple{String,String},TypeSpec}()
    for op in values(candidate.operators)
        op.layer == "G3" && op.kind == :ast || continue
        for node_id in _law_g3_reachable_ast(op)
            node = op.ast[node_id]
            node.op in (:controller_command, :controller_integral_rate,
                        :first_order_filter_rate) || continue
            isempty(node.args) && continue
            arg = first(node.args)
            startswith(arg, "\$") || continue
            port = arg[2:end]
            haskey(op.inputs, port) || continue
            _compatible(op.inputs[port], TypeSpec("K", :scalar)) || continue
            targets[(op.id, port)] = op.inputs[port]
        end
    end
    targets
end

"""Enumerate safe inverse splices for generated continuous G3 temperature filters."""
function _law_g3_filter_removal_matches(candidate::Candidate)
    measurement_inputs = _law_g3_control_measurement_inputs(candidate)
    matches = NamedTuple[]
    for state in values(candidate.operators)
        state.layer == "G3" && state.kind == :state || continue
        get(state.metadata, "control_state_role", "") == "filtered_temperature" || continue
        haskey(state.outputs, "value") && haskey(state.outputs, "rate") || continue

        equations = [op for op in values(candidate.operators)
                     if op.layer == "G3" && op.kind == :equation &&
                        get(op.metadata, "state_equation_for", "") == state.id]
        length(equations) == 1 || continue
        equation = only(equations)
        rate_ids = [edge.source.operator for edge in candidate.connections
                    if edge.target == PortRef(equation.id, "computed_rate")]
        length(rate_ids) == 1 || continue
        rate = get(candidate.operators, only(rate_ids), nothing)
        rate === nothing && continue
        rate.layer == "G3" && rate.kind == :ast || continue
        rate_nodes = [node_id for node_id in _law_g3_reachable_ast(rate)
                      if rate.ast[node_id].op == :first_order_filter_rate]
        length(rate_nodes) == 1 || continue
        all(haskey(rate.inputs, p) for p in ("measurement", "filter_state", "time_constant")) || continue

        state_rate_edges = [edge for edge in candidate.connections
                            if edge.target == PortRef(equation.id, "state_rate")]
        length(state_rate_edges) == 1 || continue
        only(state_rate_edges).source == PortRef(state.id, "rate") || continue
        state_value = PortRef(state.id, "value")
        filter_state_target = PortRef(rate.id, "filter_state")
        internal_state_edges = [edge for edge in candidate.connections
                                if edge.source == state_value && edge.target == filter_state_target]
        length(internal_state_edges) == 1 || continue
        upstream_edges = [edge for edge in candidate.connections
                          if edge.target == PortRef(rate.id, "measurement")]
        length(upstream_edges) == 1 || continue
        upstream = only(upstream_edges).source

        tau_edges = [edge for edge in candidate.connections
                     if edge.target == PortRef(rate.id, "time_constant")]
        length(tau_edges) == 1 || continue
        tau_source = only(tau_edges).source
        tau_op = get(candidate.operators, tau_source.operator, nothing)
        tau_op === nothing && continue
        tau_op.kind == :input_data && tau_source.port == "value" || continue

        # The state may only feed its own filter dynamics and typed measurement
        # sinks. Any unrelated consumer makes removal unsafe.
        state_consumers = [edge for edge in candidate.connections if edge.source == state_value]
        targets = PortRef[]
        safe = true
        for edge in state_consumers
            edge.target == filter_state_target && continue
            if haskey(measurement_inputs, (edge.target.operator, edge.target.port))
                push!(targets, edge.target)
            else
                safe = false
                break
            end
        end
        safe && !isempty(targets) || continue
        sort!(unique!(targets); by=x -> (x.operator, x.port))
        haskey(candidate.operators[upstream.operator].outputs, upstream.port) || continue
        all(_compatible(candidate.operators[upstream.operator].outputs[upstream.port].type,
                        candidate.operators[target.operator].inputs[target.port]) for target in targets) || continue

        # All helper nodes must be private to this filter path.
        rate_outputs = [edge for edge in candidate.connections if edge.source.operator == rate.id]
        length(rate_outputs) == 1 && only(rate_outputs).target == PortRef(equation.id, "computed_rate") || continue
        tau_outputs = [edge for edge in candidate.connections if edge.source == tau_source]
        length(tau_outputs) == 1 && only(tau_outputs).target == PortRef(rate.id, "time_constant") || continue
        state_rate_outputs = [edge for edge in candidate.connections
                              if edge.source == PortRef(state.id, "rate")]
        length(state_rate_outputs) == 1 && only(state_rate_outputs).target == PortRef(equation.id, "state_rate") || continue

        push!(matches, (layer="G3", rule="typed_G3_remove_control_filter",
            action=:remove_control_filter, position=:control_measurement,
            state_id=state.id, rate_id=rate.id, equation_id=equation.id,
            time_constant_id=tau_source.operator, source=upstream, targets=targets,
            removed_operator_ids=sort([state.id, rate.id, equation.id, tau_source.operator]),
            evidence=(state_removed=true, equation_removed=true, target_count=length(targets),
                      typed_upstream=wire_op_type(candidate, upstream))))
    end
    sort!(matches; by=m -> (m.state_id, join((t.operator * "." * t.port for t in m.targets), ",")))
    matches
end

"""Enumerate state outputs that can physically feed a K-valued G3 measurement."""
function _law_g3_measurement_state_sources(candidate::Candidate)
    expected = TypeSpec("K", :scalar)
    sources = PortRef[]
    for op in values(candidate.operators)
        op.kind == :state && haskey(op.outputs, "value") || continue
        port = op.outputs["value"]
        port.value === nothing && continue
        _compatible(port.type, expected) || continue
        # A selectable state must already be consumed by a physical equation.
        # This prevents detached or bookkeeping-only state blocks from being
        # mistaken for a meaningful control measurement.
        any(c -> c.source.operator == op.id && c.source.port == "value" &&
                 candidate.operators[c.target.operator].kind == :equation,
            candidate.connections) || continue
        push!(sources, PortRef(op.id, "value"))
    end
    sort!(sources; by=x -> (x.operator, x.port))
end

"""List unit/port-matched G3 measurement reconnections available in `candidate`."""
function part05_control_rule_matches(candidate::Candidate)::Vector{NamedTuple}
    validate_candidate!(candidate)
    removal_matches = _law_g3_filter_removal_matches(candidate)
    sinks = _law_g3_measurement_sinks(candidate)
    isempty(sinks) && return removal_matches
    state_sources = _law_g3_measurement_state_sources(candidate)
    isempty(state_sources) && return removal_matches

    # Keep sinks that share a measurement source together; this preserves one
    # coherent measurement for both the PI command and its integral dynamics.
    groups = Dict{PortRef,Vector{PortRef}}()
    for sink in sinks
        push!(get!(groups, sink.source, PortRef[]), sink.target)
    end
    matches = NamedTuple[]
    for (old_source, targets) in groups, new_source in state_sources
        new_source == old_source && continue
        source_op = candidate.operators[new_source.operator]
        source_type = source_op.outputs[new_source.port].type
        all(_compatible(source_type, candidate.operators[t.operator].inputs[t.port]) for t in targets) || continue
        push!(matches, (layer="G3", rule="typed_G3_measurement_reconnect", old_source=old_source,
                        targets=copy(targets), new_source=new_source))
    end
    sort!(matches; by=x -> (x.old_source.operator, x.old_source.port,
                            join((t.operator * "." * t.port for t in x.targets), ","),
                            x.new_source.operator, x.new_source.port))
    append!(matches, removal_matches)
    matches
end

"""Remove a generated filter state/equation and reconnect its saved input."""
function _law_g3_apply_filter_removal(parent::Candidate, match::NamedTuple;
                                      child_id::AbstractString)
    current = _law_g3_filter_removal_matches(parent)
    is_current = any(m -> m.state_id == match.state_id && m.rate_id == match.rate_id &&
        m.equation_id == match.equation_id && m.time_constant_id == match.time_constant_id &&
        m.source.operator == match.source.operator && m.source.port == match.source.port &&
        sort([t.operator * "." * t.port for t in m.targets]) ==
        sort([t.operator * "." * t.port for t in match.targets]), current)
    is_current || throw(ArgumentError("G3 control-filter removal match is stale or no longer safe"))
    isempty(String(child_id)) && throw(ArgumentError("child_id cannot be empty"))

    removed = Set{String}(match.removed_operator_ids)
    operators = Dict{String,HyperOperator}(id => op for (id, op) in parent.operators if !(id in removed))
    for (id, op) in collect(operators)
        contract=get(op.metadata,"native_system_energy_contract",nothing)
        contract isa AbstractDict && haskey(contract,"state_coverage") || continue
        coverage=contract["state_coverage"]
        entry=get(coverage,match.state_id,nothing)
        entry isa AbstractDict && get(entry,"role",nothing)=="no_energy_inventory" &&
            isempty(get(entry,"inventories",String[])) ||
            throw(ArgumentError("removed measurement filter lacks an explicit non-energy-state declaration"))
        # The coverage map inventories the states that actually exist. The
        # deleted filter carried a signal and owned no stored energy.
        updated=copy(coverage)
        delete!(updated,match.state_id)
        metadata=copy(op.metadata)
        metadata["native_system_energy_contract"]=merge(contract,Dict("state_coverage"=>updated))
        operators[id]=HyperOperator(op.id,op.layer,op.kind,op.inputs,op.outputs,op.ast,op.root,metadata)
    end
    connections = Connection[edge for edge in parent.connections
                             if !(edge.source.operator in removed || edge.target.operator in removed)]
    for target in match.targets
        push!(connections, Connection(match.source, target))
    end
    target_text = join(sort([t.operator * "." * t.port for t in match.targets]), ",")
    description = "typed_G3_remove_control_filter($(match.state_id); upstream=$(match.source.operator).$(match.source.port); sinks=$(target_text))"
    child = Candidate(String(child_id), "$(parent.name) / G3 control filter removed",
        parent.format_version, operators, connections, parent.id, description)
    validate_candidate!(child)
    child
end

"""Apply the exact typed G3 source in a currently matched rule record."""
function part05_apply_control_rule(parent::Candidate, match::NamedTuple;
                                   rng=Random.default_rng(), child_id::AbstractString)
    validate_candidate!(parent)
    hasproperty(match, :layer) && match.layer == "G3" ||
        throw(ArgumentError("control match must declare layer=G3"))
    if hasproperty(match, :rule) && match.rule == "typed_G3_remove_control_filter"
        return _law_g3_apply_filter_removal(parent, match; child_id)
    end
    match.rule == "typed_G3_measurement_reconnect" ||
        throw(ArgumentError("unsupported G3 edit rule $(match.rule)"))
    hasproperty(match, :old_source) && hasproperty(match, :targets) && hasproperty(match, :new_source) ||
        throw(ArgumentError("G3 match is missing its measured source, sinks, or replacement source"))
    # A match is a proposal, not a capability token: check it against the current
    # graph so stale matches cannot silently target an already edited graph.
    current = part05_control_rule_matches(parent)
    is_current = any(m -> m.old_source.operator == match.old_source.operator &&
        m.old_source.port == match.old_source.port &&
        m.new_source.operator == match.new_source.operator &&
        m.new_source.port == match.new_source.port &&
        sort([t.operator * "." * t.port for t in m.targets]) ==
        sort([t.operator * "." * t.port for t in match.targets]), current)
    is_current || throw(ArgumentError("G3 match is stale or no longer type-compatible"))

    # The caller samples `match` from this generated rule list using its saved
    # RNG. Apply that exact source so the stored match is the actual edit.
    # `rng` remains in the API to share one proposal/apply call signature across
    # layers; this deterministic application consumes no additional draw.
    _ = rng
    new_source = match.new_source
    old_source, targets = match.old_source, match.targets

    connections = Connection[]
    for edge in parent.connections
        if edge.source.operator == old_source.operator && edge.source.port == old_source.port &&
           any(t -> edge.target.operator == t.operator && edge.target.port == t.port, targets)
            continue
        end
        push!(connections, edge)
    end
    for target in targets
        push!(connections, Connection(new_source, target))
    end
    isempty(String(child_id)) && throw(ArgumentError("child_id cannot be empty"))
    target_text = join(sort([t.operator * "." * t.port for t in targets]), ",")
    description = "typed_G3_measurement_reconnect($(old_source.operator).$(old_source.port)->$(new_source.operator).$(new_source.port); sinks=$(target_text))"
    child = Candidate(String(child_id), "$(parent.name) / G3 measurement reconnection",
                      parent.format_version, copy(parent.operators), connections,
                      parent.id, description)
    validate_candidate!(child)
    child
end

"""Ablate dynamic measurement feedback by reconnecting its PI sinks to the closest declared K reference input."""
function part05_control_disconnect(parent::Candidate; child_id::AbstractString)
    validate_candidate!(parent)
    isempty(String(child_id)) && throw(ArgumentError("child_id cannot be empty"))
    sinks = _law_g3_measurement_sinks(parent)
    groups = Dict{PortRef,Vector{PortRef}}()
    for sink in sinks
        push!(get!(groups, sink.source, PortRef[]), sink.target)
    end
    expected = TypeSpec("K", :scalar)
    source_candidates = PortRef[]
    source_values = Dict{PortRef,Float64}()
    for op in values(parent.operators)
        op.kind == :input_data || continue
        for (port_name, port) in op.outputs
            port.value isa Real && isfinite(port.value) || continue
            _compatible(port.type, expected) || continue
            ref = PortRef(op.id, port_name)
            push!(source_candidates, ref)
            source_values[ref] = Float64(port.value)
        end
    end
    isempty(source_candidates) && throw(ArgumentError("no declared scalar-K reference input is available for a feedback disconnect"))

    eligible = Tuple{PortRef,Vector{PortRef},PortRef,Float64}[]
    for (old_source, targets) in groups
        parent.operators[old_source.operator].kind == :input_data && continue
        setpoints = Float64[]
        for target in targets
            op = parent.operators[target.operator]
            haskey(op.metadata, "setpoint_K") && push!(setpoints, Float64(op.metadata["setpoint_K"]))
        end
        isempty(setpoints) && continue
        reference = sum(setpoints) / length(setpoints)
        for source in source_candidates
            source == old_source && continue
            all(_compatible(parent.operators[source.operator].outputs[source.port].type,
                            parent.operators[t.operator].inputs[t.port]) for t in targets) || continue
            push!(eligible, (old_source, targets, source, abs(source_values[source] - reference)))
        end
    end
    isempty(eligible) && throw(ArgumentError("no connected dynamic measurement has a typed constant reference for ablation"))
    sort!(eligible; by=x -> (x[4], x[1].operator, x[1].port, x[3].operator, x[3].port))
    old_source, targets, new_source, _ = first(eligible)
    connections = Connection[]
    for edge in parent.connections
        if edge.source.operator == old_source.operator && edge.source.port == old_source.port &&
           any(t -> edge.target.operator == t.operator && edge.target.port == t.port, targets)
            continue
        end
        push!(connections, edge)
    end
    for target in targets
        push!(connections, Connection(new_source, target))
    end
    target_text = join(sort([t.operator * "." * t.port for t in targets]), ",")
    description = "typed_G3_feedback_disconnect($(old_source.operator).$(old_source.port)->$(new_source.operator).$(new_source.port); sinks=$(target_text))"
    child = Candidate(String(child_id), "$(parent.name) / G3 feedback disconnected",
                      parent.format_version, copy(parent.operators), connections,
                      parent.id, description)
    validate_candidate!(child)
    child
end
