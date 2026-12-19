# Small typed edits for the Stage 03 offspring slice. Unchanged operators remain
# shared by identity; every changed AST or port map is rebuilt locally.

const _STAGE03_CHILD_SEQUENCE = Ref(0)

_type_key(type::TypeSpec) = (type.unit, type.shape,
    type.physical.unit.dimension.exponents, type.physical.unit.scale,
    type.physical.shape.component_extents, type.physical.shape.space,
    type.physical.shape.location, type.physical.shape.spatial_extents)
_value_key(value::Nothing) = nothing
_value_key(value::Real) = Float64(value)
_value_key(value::AbstractArray) = (size(value), Tuple(Float64.(vec(value))))

function _ast_tree(op::HyperOperator, id::String)
    node = op.ast[id]
    args = Tuple(startswith(arg, "\$") ? (:input, arg[2:end]) : (:node, _ast_tree(op, arg))
                 for arg in node.args)
    factor = node.op in (:multiply, :scale, :component) ? node.factor : nothing
    key=(node.op, factor, node.exponent, node.unit, node.shape, args)
    node.data===nothing ? key : (key,_ast_data_key(node.data))
end

function _operator_key(op::HyperOperator)
    inputs = sort([(name, _type_key(type)) for (name, type) in op.inputs]; by=repr)
    outputs = sort([(name, _type_key(port.type), _value_key(port.value))
                    for (name, port) in op.outputs]; by=repr)
    expression = isempty(op.ast) ? nothing : _ast_tree(op, op.root)
    metadata = _semantic_metadata(op.metadata)
    repr((op.layer, op.kind, inputs, outputs, expression, metadata))
end

const _PRESENTATION_METADATA_KEYS = Set(("id", "operator_id", "candidate_id", "name",
    "label", "display_name", "description", "edit_description"))

function _semantic_metadata(value::AbstractDict)
    pairs = [(String(key), _semantic_metadata(item)) for (key, item) in value
             if lowercase(String(key)) ∉ _PRESENTATION_METADATA_KEYS]
    Tuple(sort!(pairs; by=first))
end
_semantic_metadata(value::AbstractVector) = Tuple(_semantic_metadata(item) for item in value)
_semantic_metadata(value::Tuple) = Tuple(_semantic_metadata(item) for item in value)
_semantic_metadata(value) = value

"""Canonical exact encoding of the typed operator graph, excluding display IDs/labels."""
function structural_identity(candidate::Candidate)
    ids = collect(keys(candidate.operators))
    base = Dict(id => _operator_key(candidate.operators[id]) for id in ids)
    initial_colors = sort(unique(collect(values(base))))
    colors = Dict(id => searchsortedfirst(initial_colors, base[id]) for id in ids)
    function refine(seed_colors)
        partition = seed_colors
        function same_partition(a, b)
            forward = Dict{Int,Int}()
            reverse = Dict{Int,Int}()
            for id in ids
                ca, cb = a[id], b[id]
                haskey(forward, ca) && forward[ca] != cb && return false
                haskey(reverse, cb) && reverse[cb] != ca && return false
                forward[ca] = cb
                reverse[cb] = ca
            end
            true
        end
        while true
            signatures = Dict{String,String}()
            for id in ids
                incoming = [(c.source.port, c.target.port, partition[c.source.operator])
                            for c in candidate.connections if c.target.operator == id]
                outgoing = [(c.source.port, c.target.port, partition[c.target.operator])
                            for c in candidate.connections if c.source.operator == id]
                sort!(incoming; by=repr)
                sort!(outgoing; by=repr)
                signatures[id] = repr((base[id], partition[id], incoming, outgoing))
            end
            palette = sort(unique(collect(values(signatures))))
            refined = Dict(id => searchsortedfirst(palette, signatures[id]) for id in ids)
            same_partition(refined, partition) && return refined
            partition = refined
        end
    end

    function encode(colors_now)
        partition = refine(colors_now)
        classes = Dict{Int,Vector{String}}()
        for id in ids
            push!(get!(classes, partition[id], String[]), id)
        end
        tied = [(color, members) for (color, members) in classes if length(members) > 1]
        sort!(tied; by=x -> (length(x[2]), x[1]))
        if !isempty(tied)
            cell = tied[1][2]
            best = nothing
            individualized = maximum(values(partition); init=0) + 1
            for id in cell
                branch = copy(partition)
                branch[id] = individualized
                value = encode(branch)
                (best === nothing || value < best) && (best = value)
            end
            return best::String
        end
        order = sort(ids; by=id -> partition[id])
        canonical_id = Dict(id => index for (index, id) in enumerate(order))
        nodes = [base[id] for id in order]
        edges = [(canonical_id[c.source.operator], c.source.port,
                  canonical_id[c.target.operator], c.target.port)
                 for c in candidate.connections]
        sort!(edges; by=repr)
        repr((nodes, edges))
    end
    encode(colors)
end

function _copy_node(node::ASTNode; op=node.op, args=copy(node.args), factor=node.factor,
                    exponent=node.exponent)
    ASTNode(op, args, node.unit, node.shape, factor, exponent)
end

function _copy_operator(op::HyperOperator; inputs=op.inputs, outputs=op.outputs,
                        ast=op.ast, root=op.root)
    HyperOperator(op.id, op.layer, op.kind, inputs, outputs, ast, root, copy(op.metadata))
end

function _unique_ast_id(ast::Dict{String,ASTNode}, preferred::String)
    haskey(ast, preferred) && throw(ArgumentError("AST node '$preferred' already exists"))
    preferred
end

function _reachable_ast(op::HyperOperator, root::String)
    steps, _ = _ast_plan_signature(op, root)
    steps
end

function _prune_ast(ast::Dict{String,ASTNode}, root::String)
    reachable = Set{String}()
    function visit(id)
        id in reachable && return
        haskey(ast, id) || throw(ArgumentError("AST reference '$id' does not exist"))
        push!(reachable, id)
        for arg in ast[id].args
            startswith(arg, "\$") || visit(arg)
        end
    end
    visit(root)
    Dict(id => node for (id, node) in ast if id in reachable)
end

function _new_child(parent::Candidate, operators::Dict{String,HyperOperator},
                    connections::Vector{Connection}, description::String)
    _STAGE03_CHILD_SEQUENCE[] += 1
    id = "$(parent.id)--d03-$(_STAGE03_CHILD_SEQUENCE[])"
    child = Candidate(id, "$(parent.name) / $(description)", parent.format_version,
                      operators, connections, parent.id, description)
    validate_candidate!(child)
    child
end

function _compose_parallel_flux(parent::Candidate, transfer_W_m2::Real)
    isfinite(transfer_W_m2) && transfer_W_m2 > 0.0 ||
        throw(ArgumentError("inter-region flux must be finite and positive"))
    matches = [op for op in values(parent.operators)
               if op.layer == "G1" && op.kind == :ast && haskey(op.outputs, "flux_W_m2")]
    length(matches) == 1 || throw(ArgumentError("expected one G1 flux AST"))
    op = only(matches)
    root = op.root
    original = op.ast[root]
    original.op == :multiply && length(original.args) == 2 ||
        throw(ArgumentError("flux composition currently requires a multiplicative Fourier root"))
    haskey(op.inputs, "interzone_flux_W_m2") &&
        throw(ArgumentError("G1 interzone flux input already exists"))

    edge_ports = [(port, port.value) for source in values(parent.operators)
                  if source.kind == :input_data for (name, port) in source.outputs
                  if name == "radial_edges_m" && port.type == TypeSpec("m", :edges)]
    length(edge_ports) == 1 || throw(ArgumentError("expected one radial edge input for the flux profile"))
    radial_edges = Float64.(only(edge_ports)[2])
    n = length(radial_edges) - 1
    n >= 2 || throw(ArgumentError("inter-region transport requires at least two radial regions"))
    transport_profile = zeros(Float64, n + 1)
    for face in 2:n
        transport_profile[face] = Float64(transfer_W_m2)
    end

    ast = Dict(id => _copy_node(node) for (id, node) in op.ast)
    base_id = _unique_ast_id(ast, "stage03_base_flux")
    # Add a distinct, typed inter-region transport path. It acts only on internal
    # faces, so it redistributes shell heat without injecting heat through the axis
    # or outer boundary. The existing Fourier subtree remains intact.
    ast[base_id] = _copy_node(original)
    for (id, node) in collect(ast)
        id == base_id && continue
        args = [arg == root ? base_id : arg for arg in node.args]
        args == node.args || (ast[id] = _copy_node(node; args=args))
    end
    output_type = op.outputs["flux_W_m2"].type
    transport_type = TypeSpec("W/m^2", :faces)
    _compatible(transport_type, output_type) ||
        throw(ArgumentError("inter-region flux has incompatible units or shape for G1_flux"))
    ast[root] = ASTNode(:add, [base_id, "\$interzone_flux_W_m2"],
                        output_type.unit, output_type.shape, 1.0)
    ast = _prune_ast(ast, root)

    transport_id = "G1_interzone_transport"
    haskey(parent.operators, transport_id) &&
        throw(ArgumentError("operator '$transport_id' already exists"))
    transport = HyperOperator(transport_id, "G1", :input_data,
        Dict{String,TypeSpec}(),
        Dict("interzone_flux_W_m2" => PortSpec(transport_type, transport_profile)),
        Dict{String,ASTNode}(), "")
    inputs = copy(op.inputs)
    inputs["interzone_flux_W_m2"] = transport_type
    operators = copy(parent.operators)
    operators[op.id] = _copy_operator(op; inputs=inputs, ast=ast)
    operators[transport.id] = transport
    connections = copy(parent.connections)
    push!(connections, Connection(PortRef(transport.id, "interzone_flux_W_m2"),
                                 PortRef(op.id, "interzone_flux_W_m2")))
    description = "compose_parallel_flux(transfer_W_m2=$(Float64(transfer_W_m2)))"
    _new_child(parent, operators, connections, description)
end

function _split_cell_vector(values::AbstractVector, cell::Int)
    length(values) >= cell || throw(DimensionMismatch("cell vector is shorter than the selected region"))
    result = collect(values)
    insert!(result, cell + 1, values[cell])
    result
end

function _split_face_vector(values::AbstractVector, cell::Int, fraction::Float64)
    length(values) > cell || throw(DimensionMismatch("face vector is shorter than the selected region"))
    result = collect(values)
    inserted = (1.0 - fraction) * Float64(values[cell]) + fraction * Float64(values[cell + 1])
    insert!(result, cell + 1, inserted)
    result
end

function _split_region(parent::Candidate, split_radius_m::Real)
    isfinite(split_radius_m) || throw(ArgumentError("split radius must be finite"))
    geometry_inputs = [(op, name, port) for op in values(parent.operators)
                       if op.kind == :input_data for (name, port) in op.outputs
                       if name == "radial_edges_m" && port.type == TypeSpec("m", :edges)]
    length(geometry_inputs) == 1 || throw(ArgumentError("expected one radial edge input"))
    _, _, edge_port = only(geometry_inputs)
    edges = Float64.(edge_port.value)
    n = length(edges) - 1
    cell = findfirst(index -> edges[index] < split_radius_m < edges[index + 1], 1:n)
    cell === nothing && throw(ArgumentError("split radius must lie strictly inside one existing region"))
    fraction = (Float64(split_radius_m) - edges[cell]) / (edges[cell + 1] - edges[cell])

    operators = copy(parent.operators)
    for (id, op) in parent.operators
        op.kind in (:input_data, :state) || continue
        outputs = copy(op.outputs)
        changed = false
        for (name, port) in op.outputs
            value = port.value
            value isa AbstractVector || continue
            remapped = if port.type.shape == :cells
                length(value) == n || throw(DimensionMismatch("$id.$name must have one value per radial cell"))
                _split_cell_vector(value, cell)
            elseif port.type.shape == :faces
                length(value) == n + 1 || throw(DimensionMismatch("$id.$name must have one value per radial face"))
                _split_face_vector(value, cell, fraction)
            elseif port.type.shape == :edges
                length(value) == n + 1 || throw(DimensionMismatch("$id.$name must have one value per radial edge"))
                updated = collect(value)
                insert!(updated, cell + 1, Float64(split_radius_m))
                updated
            else
                continue
            end
            outputs[name] = PortSpec(port.type, remapped)
            changed = true
        end
        changed && (operators[id] = _copy_operator(op; outputs=outputs))
    end
    description = "split_region(r=$(Float64(split_radius_m)) m)"
    _new_child(parent, operators, copy(parent.connections), description)
end

function _insert_source_control(parent::Candidate, factor::Real)
    isfinite(factor) && 0.0 < factor < 1.0 ||
        throw(ArgumentError("source control factor must be finite and strictly between 0 and 1"))
    haskey(parent.operators, "G3_control") && throw(ArgumentError("G3_control already exists"))
    source = get(parent.operators, "G3_source", nothing)
    source === nothing && throw(ArgumentError("G3_source operator is missing"))
    haskey(source.inputs, "profile") || throw(ArgumentError("G3_source.profile input is missing"))
    source_connection_indices = findall(c -> c.target.operator == source.id && c.target.port == "profile",
                                        parent.connections)
    length(source_connection_indices) == 1 ||
        throw(ArgumentError("G3_source.profile must have exactly one current connection"))
    old_connection = parent.connections[only(source_connection_indices)]
    input = get(parent.operators, old_connection.source.operator, nothing)
    input !== nothing && input.kind == :input_data && haskey(input.outputs, old_connection.source.port) ||
        throw(ArgumentError("source profile must currently come from an input_data port"))
    profile_type = input.outputs[old_connection.source.port].type
    _compatible(profile_type, source.inputs["profile"]) ||
        throw(ArgumentError("source profile type does not match G3_source.profile"))

    control = HyperOperator(
        "G3_control", "G3", :ast,
        Dict("profile" => profile_type),
        Dict("controlled_profile" => PortSpec(profile_type, nothing)),
        Dict("controlled" => ASTNode(:scale, ["\$profile"], profile_type.unit,
                                     profile_type.shape, Float64(factor))),
        "controlled",
    )
    operators = copy(parent.operators)
    operators[control.id] = control
    connections = copy(parent.connections)
    deleteat!(connections, only(source_connection_indices))
    push!(connections, Connection(old_connection.source, PortRef(control.id, "profile")))
    push!(connections, Connection(PortRef(control.id, "controlled_profile"),
                                  PortRef(source.id, "profile")))
    description = "insert_G3_source_control(factor=$(Float64(factor)))"
    _new_child(parent, operators, connections, description)
end

function _scale_input(parent::Candidate, operator_id::String, port_name::String, factor::Real)
    isfinite(factor) || throw(ArgumentError("input scale factor must be finite"))
    haskey(parent.operators, operator_id) || throw(ArgumentError("input operator '$operator_id' is missing"))
    source = parent.operators[operator_id]
    source.kind == :input_data || throw(ArgumentError("parameter scaling requires an input_data operator"))
    haskey(source.outputs, port_name) || throw(ArgumentError("input port '$operator_id.$port_name' is missing"))
    port = source.outputs[port_name]
    port.value === nothing && throw(ArgumentError("input port '$operator_id.$port_name' has no value"))
    port.value isa Real || port.value isa AbstractVector ||
        throw(ArgumentError("input port '$operator_id.$port_name' must contain real numeric data"))
    value = port.value isa Real ? Float64(port.value) * Float64(factor) : Float64.(port.value) .* Float64(factor)
    all(isfinite, value isa Real ? (value,) : value) ||
        throw(ArgumentError("scaled input '$operator_id.$port_name' must remain finite"))

    outputs = copy(source.outputs)
    outputs[port_name] = PortSpec(port.type, value)
    operators = copy(parent.operators)
    operators[source.id] = _copy_operator(source; outputs=outputs)
    description = "scale_input($(operator_id).$(port_name), factor=$(Float64(factor)))"
    _new_child(parent, operators, copy(parent.connections), description)
end

function _subgraph_type(op::HyperOperator, root::String)
    _infer_ast_type(op, root, Set{String}(), Dict{String,TypeSpec}())
end

function _subgraph_inputs(op::HyperOperator, root::String)
    names = Set{String}()
    for id in _reachable_ast(op, root), arg in op.ast[id].args
        startswith(arg, "\$") && push!(names, arg[2:end])
    end
    names
end

function _candidate_region_count(candidate::Candidate)
    matches = [port for op in values(candidate.operators) if op.kind == :input_data
              for (name, port) in op.outputs
              if name == "radial_edges_m" && port.type == TypeSpec("m", :edges)]
    length(matches) == 1 || throw(ArgumentError("candidate must have one radial edge input"))
    length(only(matches).value) - 1
end

function _check_mesh_value_shape(candidate::Candidate, type::TypeSpec, value, context::String)
    type.shape == :scalar && return true
    value isa AbstractVector || throw(ArgumentError("$context must be a vector for shape $(type.shape)"))
    cells = _candidate_region_count(candidate)
    expected = type.shape == :cells ? cells : type.shape in (:faces, :edges) ? cells + 1 : nothing
    expected === nothing && return true
    length(value) == expected ||
        throw(DimensionMismatch("$context has $(length(value)) entries; recipient mesh requires $expected for $(type.shape)"))
    true
end

function _replace_subgraph(parent::Candidate, donor::Candidate, target_operator::String,
                           target_node::String, donor_operator::String, donor_node::String)
    validate_candidate!(donor)
    haskey(parent.operators, target_operator) || throw(ArgumentError("target operator '$target_operator' is missing"))
    haskey(donor.operators, donor_operator) || throw(ArgumentError("donor operator '$donor_operator' is missing"))
    target = parent.operators[target_operator]
    source = donor.operators[donor_operator]
    target.kind == :ast && source.kind == :ast || throw(ArgumentError("subgraph replacement requires AST operators"))
    target_type = _subgraph_type(target, target_node)
    source_type = _subgraph_type(source, donor_node)
    _compatible(target_type, source_type) ||
        throw(ArgumentError("donor subgraph type $(source_type.unit)/$(source_type.shape) does not match target $(target_type.unit)/$(target_type.shape)"))

    operators = copy(parent.operators)
    connections = copy(parent.connections)
    target_inputs = copy(target.inputs)
    transferred_inputs = String[]
    for port in _subgraph_inputs(source, donor_node)
        if haskey(target_inputs, port)
            _compatible(source.inputs[port], target_inputs[port]) ||
                throw(ArgumentError("donor input '$port' has incompatible type or shape"))
            target_edges = [connection for connection in connections
                            if connection.target.operator == target.id && connection.target.port == port]
            if length(target_edges) == 1
                producer = parent.operators[only(target_edges).source.operator]
                if producer.kind in (:input_data, :state)
                    value = producer.outputs[only(target_edges).source.port].value
                    value === nothing || _check_mesh_value_shape(parent, target_inputs[port], value,
                                                                  "recipient $(target.id).$port")
                end
            end
            continue
        end
        upstream = [connection for connection in donor.connections
                    if connection.target.operator == source.id && connection.target.port == port]
        length(upstream) == 1 ||
            throw(ArgumentError("donor input '$port' has no unique transferable boundary connection"))
        source_ref = only(upstream).source
        source_operator = donor.operators[source_ref.operator]
        source_operator.kind == :input_data ||
            throw(ArgumentError("donor input '$port' depends on a computed operator; boundary import is unsupported"))
        output_type = source_operator.outputs[source_ref.port].type
        _compatible(output_type, source.inputs[port]) ||
            throw(ArgumentError("donor boundary for '$port' has incompatible units or shape"))
        _check_mesh_value_shape(parent, output_type, source_operator.outputs[source_ref.port].value,
                                "donor boundary $port")
        imported_id = "stage03_xover_input_$(source_operator.id)"
        suffix = 1
        while haskey(operators, imported_id)
            suffix += 1
            imported_id = "stage03_xover_input_$(source_operator.id)_$suffix"
        end
        imported_outputs = Dict(name => PortSpec(output.type,
            output.value isa AbstractVector ? copy(output.value) : output.value)
            for (name, output) in source_operator.outputs)
        operators[imported_id] = HyperOperator(imported_id, source_operator.layer,
            :input_data, Dict{String,TypeSpec}(), imported_outputs,
            Dict{String,ASTNode}(), "")
        target_inputs[port] = source.inputs[port]
        push!(connections, Connection(PortRef(imported_id, source_ref.port), PortRef(target.id, port)))
        push!(transferred_inputs, port)
    end

    ast = Dict(id => _copy_node(node) for (id, node) in target.ast)
    source_steps = _reachable_ast(source, donor_node)
    rename = Dict{String,String}(donor_node => target_node)
    for id in source_steps
        id == donor_node && continue
        candidate_id = "stage03_xover_$(id)"
        suffix = 1
        while haskey(ast, candidate_id) || candidate_id in values(rename)
            suffix += 1
            candidate_id = "stage03_xover_$(id)_$suffix"
        end
        rename[id] = candidate_id
    end
    for id in source_steps
        node = source.ast[id]
        args = [startswith(arg, "\$") ? arg : rename[arg] for arg in node.args]
        ast[rename[id]] = _copy_node(node; args=args)
    end
    ast = _prune_ast(ast, target.root)
    operators[target_operator] = _copy_operator(target; inputs=target_inputs, ast=ast)
    transferred = isempty(transferred_inputs) ? "" : "; imported inputs=$(join(sort(transferred_inputs), ","))"
    description = "replace_subgraph($(target_operator).$(target_node) <- $(donor.id):$(donor_operator).$(donor_node))$(transferred)"
    _new_child(parent, operators, connections, description)
end

"""Apply one bounded typed structural edit and return the ordinary `Candidate` type."""
function edit(parent::Candidate, action::Symbol; kwargs...)::Candidate
    validate_candidate!(parent)
    if action == :compose_parallel_flux
        return _compose_parallel_flux(parent, get(kwargs, :transfer_W_m2, 0.2))
    elseif action == :split_region
        return _split_region(parent, get(kwargs, :split_radius_m, NaN))
    elseif action == :insert_source_control
        return _insert_source_control(parent, get(kwargs, :factor, 0.8))
    elseif action == :scale_input
        return _scale_input(parent, String(get(kwargs, :operator_id, "")),
                            String(get(kwargs, :port_name, "")), get(kwargs, :factor, NaN))
    elseif action == :replace_subgraph
        donor = get(kwargs, :donor, nothing)
        donor isa Candidate || throw(ArgumentError("replace_subgraph requires donor::Candidate"))
        target_operator = String(get(kwargs, :target_operator, ""))
        target_node = String(get(kwargs, :target_node, ""))
        donor_operator = String(get(kwargs, :donor_operator, target_operator))
        donor_node = String(get(kwargs, :donor_node, target_node))
        return _replace_subgraph(parent, donor, target_operator, target_node, donor_operator, donor_node)
    end
    throw(ArgumentError("unsupported Stage 03 edit '$action'"))
end

function crossover(parent::Candidate, donor::Candidate; operator_id::String,
                   node_id::String, donor_operator_id::String=operator_id,
                   donor_node_id::String=node_id)::Candidate
    edit(parent, :replace_subgraph; donor=donor, target_operator=operator_id,
         target_node=node_id, donor_operator=donor_operator_id, donor_node=donor_node_id)
end

"""Try a bounded list of `(parent, action, keyword NamedTuple)` edits.

Rejected edits and structural duplicates are skipped independently. Returns only
ordinary `Candidate` values; parent/edit metadata lives on that same type.
"""
function propose(jobs::AbstractVector; initial::AbstractVector{Candidate}=Candidate[],
                 limit::Int=length(jobs))::Vector{Candidate}
    limit >= 0 || throw(ArgumentError("proposal limit cannot be negative"))
    seen = Set{String}()
    for candidate in initial
        validate_candidate!(candidate)
        push!(seen, structural_identity(candidate))
    end
    offspring = Candidate[]
    attempts = 0
    for job in jobs
        attempts >= limit && break
        attempts += 1
        try
            length(job) == 3 || throw(ArgumentError("each proposal job is (parent, action, options)"))
            parent, action, options = job
            parent isa Candidate || throw(ArgumentError("proposal parent must be Candidate"))
            action isa Symbol || throw(ArgumentError("proposal action must be a Symbol"))
            options isa NamedTuple || throw(ArgumentError("proposal options must be a NamedTuple"))
            child = edit(parent, action; options...)
            key = structural_identity(child)
            if key in seen
                @info "proposal skipped: structurally duplicate" parent=parent.id action=action
                continue
            end
            push!(seen, key)
            push!(offspring, child)
        catch err
            err isa InterruptException && rethrow()
            @warn "proposal rejected locally; continuing" attempt=attempts error=sprint(showerror, err)
        end
    end
    offspring
end
