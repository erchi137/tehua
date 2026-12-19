# Model declarations and physical-domain checks can fail on trial inputs.
# Unexpected implementation failures are allowed to reach the caller.
is_physical_input_error(err) = err isa Union{ArgumentError,DimensionMismatch,DomainError,SemanticAssemblyError}

const VALID_SHAPES = Set([:scalar, :vector, :tensor, :cells, :faces, :edges])

struct TypeSpec
    unit::String
    shape::Symbol
    physical::TypedPhysicalType
end

function _declared_field_shape(shape::Symbol; component_extents=(), space="", location=nothing,
                               spatial_extents=())
    if shape == :scalar
        isempty(component_extents) || throw(ArgumentError("scalar type cannot declare component_extents"))
        return FieldShape(; space="", location=:global, spatial=())
    elseif shape == :vector || shape == :tensor
        components = Tuple(Int.(component_extents))
        shape == :vector && length(components) != 1 && throw(ArgumentError("vector type requires one component extent"))
        shape == :tensor && length(components) < 2 && throw(ArgumentError("tensor type requires at least two component extents"))
        return FieldShape(; components, space, location=Symbol(something(location, :global)),
                          spatial=Tuple(Int.(spatial_extents)))
    elseif shape in (:cells, :faces, :edges)
        return FieldShape(; space=isempty(space) ? "legacy" : String(space), location=shape,
                          spatial=Tuple(Int.(spatial_extents)))
    end
    throw(ArgumentError("unsupported physical shape '$shape'"))
end

function TypeSpec(unit::String, shape::Symbol; component_extents=(), space="", location=nothing,
                  spatial_extents=())
    physical_shape = _declared_field_shape(shape; component_extents, space, location, spatial_extents)
    physical_unit = parse_si_unit(unit)
    TypeSpec(unit, shape, TypedPhysicalType(physical_unit, physical_shape))
end

mutable struct PortSpec
    type::TypeSpec
    value::Any
end

mutable struct ASTNode
    op::Symbol
    args::Vector{String}
    unit::String
    shape::Symbol
    factor::Float64
    exponent::Int
    data::Union{Nothing,Symbol,NamedTuple{(:xs,:ys,:x_unit,:y_unit),Tuple{Vector{Float64},Vector{Float64},String,String}}}
end
ASTNode(op,args,unit,shape,factor,exponent) =
    ASTNode(op,args,unit,shape,factor,exponent,nothing)
ASTNode(op::Symbol, args::Vector{String}, unit::String, shape::Symbol, factor::Float64) =
    ASTNode(op, args, unit, shape, factor, 1)

struct HyperOperator
    id::String
    layer::String
    kind::Symbol
    inputs::Dict{String,TypeSpec}
    outputs::Dict{String,PortSpec}
    ast::Dict{String,ASTNode}
    root::String
    metadata::Dict{String,Any}
end
HyperOperator(id::String, layer::String, kind::Symbol, inputs::Dict{String,TypeSpec},
              outputs::Dict{String,PortSpec}, ast::Dict{String,ASTNode}, root::String) =
    HyperOperator(id, layer, kind, inputs, outputs, ast, root, Dict{String,Any}())

struct PortRef
    operator::String
    port::String
end

struct Connection
    source::PortRef
    target::PortRef
end

struct Candidate
    id::String
    name::String
    format_version::Int
    operators::Dict{String,HyperOperator}
    connections::Vector{Connection}
    parent_id::Union{Nothing,String}
    edit_description::String
end

function _card_expression_identity(ast,root)
    key(ref)=startswith(ref,"\$") ? ref : begin
        n=ast[ref]
        args=key.(n.args)
        n.op in (:add,:multiply,:minimum,:maximum) && sort!(args;by=repr)
        signature=(n.op,parse_si_unit(n.unit),n.shape,n.factor,n.exponent,args)
        n.data===nothing ? signature : (signature,_ast_data_key(n.data))
    end
    key(root)
end
Candidate(id::String, name::String, format_version::Int,
          operators::Dict{String,HyperOperator}, connections::Vector{Connection}) =
    Candidate(id, name, format_version, operators, connections, nothing, "")

Base.@kwdef struct EvaluationSettings
    rtol::Float64 = 1e-3
    residual_target::Float64 = 1e-3
    max_iterations::Int = 20
end

struct ConstraintMargin
    name::String
    value::Float64
    threshold::Float64
    margin::Float64
    unit::String
end

Base.@kwdef struct Evaluation
    candidate_id::String
    candidate_name::String
    state_index::Any
    y::Vector{Float64}
    ydot::Vector{Float64}
    time::Float64
    residual::Vector{Float64}
    residual_by_equation::Dict{String,Any}
    equation_traces::Dict{String,Dict{String,Any}}
    operator_traces::Dict{String,Dict{String,Any}} = Dict{String,Dict{String,Any}}()
    state_roundoff::Union{Nothing,Vector{Float64}} = nothing
end

Evaluation(id,name,index,y,ydot,time,residual,by_equation,traces,operators) =
    Evaluation(id,name,index,y,ydot,time,residual,by_equation,traces,operators,nothing)

mutable struct SearchState
    generation::Int
    candidate_ids::Vector{String}
    evaluations::Dict{String,Evaluation}
end
SearchState() = SearchState(0, String[], Dict{String,Evaluation}())

record!(state::SearchState, candidate::Candidate, result::Evaluation) = begin
    state.generation = max(state.generation, 1)
    push!(state.candidate_ids, candidate.id)
    state.evaluations[candidate.id] = result
    state
end

function parse_port_type(raw)
    unit = String(raw["unit"])
    shape = Symbol(raw["shape"])
    shape in VALID_SHAPES || throw(ArgumentError("unknown shape '$shape'"))
    if shape in (:cells,:faces,:edges) && !isempty(get(raw,"component_extents",Int[]))
        components=Tuple(Int.(raw["component_extents"]))
        space=String(get(raw,"space",""))
        location=Symbol(get(raw,"location",shape))
        spatial=Tuple(Int.(get(raw,"spatial_extents",Int[])))
        physical_shape=FieldShape(;components,space,location,spatial)
        return TypeSpec(unit,shape,TypedPhysicalType(parse_si_unit(unit),physical_shape))
    end
    TypeSpec(unit, shape;
             component_extents=get(raw, "component_extents", ()),
             space=String(get(raw, "space", "")),
             location=haskey(raw, "location") ? Symbol(raw["location"]) : nothing,
             spatial_extents=get(raw, "spatial_extents", ()))
end

function _portref(raw::AbstractString)
    parts = split(raw, '.'; limit=2)
    length(parts) == 2 || throw(ArgumentError("port reference '$raw' must be OPERATOR.PORT"))
    PortRef(parts[1], parts[2])
end

function _ast(raw)
    ast = Dict{String,ASTNode}()
    for (id, entry) in raw
        factor = Float64(get(entry, "factor", 1.0))
        args = String.(get(entry, "args", String[]))
        exponent = Int(get(entry, "exponent", 1))
        op=Symbol(entry["op"])
        data=if op==:pwlinear_1d
            arrays=map(("xs","ys")) do k
                a=get(entry,k,nothing)
                a isa AbstractVector && all(x->x isa Real && !(x isa Bool),a) ||
                    throw(ArgumentError("pwlinear_1d requires a static numeric $k array"))
                Float64.(a)
            end
            (xs=arrays[1],ys=arrays[2],x_unit=String(entry["x_unit"]),y_unit=String(entry["y_unit"]))
        elseif op==:boundary_cell
            Symbol(get(entry,"edge",""))
        else
            nothing
        end
        ast[String(id)] = ASTNode(op, args, String(entry["unit"]),
                                  Symbol(entry["shape"]), factor, exponent,data)
    end
    ast
end

_ast_data_key(d::Symbol)=d
_ast_data_key(d::NamedTuple)=(Tuple(d.xs),Tuple(d.ys),parse_si_unit(d.x_unit),parse_si_unit(d.y_unit))
function _ast_dict(ast)
    Dict(id=>begin
        row=Dict{String,Any}("op"=>String(n.op),"args"=>n.args,"factor"=>n.factor,
            "unit"=>n.unit,"shape"=>String(n.shape),"exponent"=>n.exponent)
        if n.data isa NamedTuple
            for (k,v) in pairs(n.data)
                row[String(k)]=v
            end
        elseif n.data isa Symbol
            row["edge"]=String(n.data)
        end
        row
    end for (id,n) in ast)
end

_card_scalar_cells(shape)=shape.location==:cells &&
    isempty(shape.component_extents) && length(shape.spatial_extents)<=1

function _pwlinear_segment(xs,x)
    isfinite(x) && first(xs)<=x<=last(xs) || throw(DomainError(x,"pwlinear_1d interpolation domain exceeded"))
    min(searchsortedlast(xs,x),length(xs)-1)
end

function _pwlinear_value(table,x::Real)
    i=_pwlinear_segment(table.xs,x)
    a,b=table.xs[i],table.xs[i+1]
    c,d=table.ys[i],table.ys[i+1]
    x==a && return c
    x==b && return d
    t=(x-a)/(b-a)
    muladd(t,d-c,c)
end

function _flatten_numeric(value)
    value isa AbstractArray || return [Float64(value)]
    reduce(vcat, (_flatten_numeric(item) for item in value); init=Float64[])
end

function normalize_port_value(value, type::TypeSpec)
    shape = type.physical.shape
    expected = shape_data_extents(shape)
    isempty(shape.spatial_extents) && length(shape.component_extents) < 2 && return value
    value isa AbstractArray || throw(ArgumentError("tensor value must be an array"))
    size(value) == expected && eltype(value) <: Real && return Float64.(value)
    flat = _flatten_numeric(value)
    length(flat) == prod(expected) ||
        throw(DimensionMismatch("tensor value has $(length(flat)) entries; declared extents are $expected"))
    reversed = reshape(flat, reverse(expected)...)
    Float64.(permutedims(reversed, reverse(1:length(expected))))
end

load_candidate(path::AbstractString)::Candidate = candidate_from_dict(TOML.parsefile(path))

"""Read the same typed candidate representation from an existing result."""
function candidate_from_dict(raw::AbstractDict)::Candidate
    meta = raw["candidate"]
    graph = raw["hypergraph"]
    operators = Dict{String,HyperOperator}()
    for (id_raw, entry) in graph["operators"]
        id = String(id_raw)
        inputs = Dict{String,TypeSpec}(String(name) => parse_port_type(port)
            for (name, port) in get(entry, "inputs", Dict{String,Any}()))
        outputs = Dict{String,PortSpec}()
        for (name_raw, port) in get(entry, "outputs", Dict{String,Any}())
            name = String(name_raw)
            type = parse_port_type(port)
            value = haskey(port, "value") ? normalize_port_value(port["value"], type) : nothing
            outputs[name] = PortSpec(type, value)
        end
        operators[id] = HyperOperator(
            id,
            String(entry["layer"]),
            Symbol(entry["kind"]),
            inputs,
            outputs,
            _ast(get(entry, "ast", Dict{String,Any}())),
            String(get(entry, "root", "")),
            Dict{String,Any}(String(k) => v for (k, v) in get(entry, "metadata", Dict{String,Any}())),
        )
        _semantic_normalize_legacy_reaction_id!(operators[id])
    end
    connections = Connection[]
    for entry in get(graph, "connections", Any[])
        push!(connections, Connection(_portref(String(entry["source"])),
                                     _portref(String(entry["target"]))))
    end
    parent_id = haskey(meta, "parent_id") ? String(meta["parent_id"]) : nothing
    edit_description = String(get(meta, "edit_description", ""))
    Candidate(String(meta["id"]), String(meta["name"]), Int(meta["format_version"]),
              operators, connections, parent_id, edit_description)
end

function _compatible(a::TypeSpec, b::TypeSpec)
    unit_compatible(a.physical.unit, b.physical.unit) || return false
    sa, sb = a.physical.shape, b.physical.shape
    sa.component_extents == sb.component_extents && sa.space == sb.space && sa.location == sb.location &&
        (isempty(sa.spatial_extents) || isempty(sb.spatial_extents) || sa.spatial_extents == sb.spatial_extents)
end

function _runtime_physical_type(type::TypeSpec, value)
    shape = type.physical.shape
    if value isa AbstractArray && shape.location != :global && isempty(shape.spatial_extents)
        nc = length(shape.component_extents)
        ndims(value) >= nc || throw(DimensionMismatch("value rank $(ndims(value)) is less than component rank $nc for $(shape_label(shape))"))
        size(value)[1:nc] == shape.component_extents ||
            throw(DimensionMismatch("component extents $(size(value)[1:nc]) do not match $(shape.component_extents) for $(shape_label(shape))"))
        spatial = Tuple(size(value)[nc+1:end])
        return TypedPhysicalType(type.physical.unit,
            FieldShape(; components=shape.component_extents, space=shape.space,
                       location=shape.location, spatial))
    end
    type.physical
end

function _broadcast_shape(a::Symbol, b::Symbol)
    a == b && return a
    a == :scalar && return b
    b == :scalar && return a
    throw(ArgumentError("incompatible AST shapes '$a' and '$b'"))
end

function _infer_ast_type(op::HyperOperator, node_id::String, visiting::Set{String},
                         memo::Dict{String,TypeSpec})::TypeSpec
    haskey(memo, node_id) && return memo[node_id]
    haskey(op.ast, node_id) || throw(ArgumentError("AST reference '$node_id' does not exist in $(op.id)"))
    node_id in visiting && throw(ArgumentError("local AST cycle at $(op.id).$node_id; use an explicit state port for feedback"))
    push!(visiting, node_id)
    node = op.ast[node_id]
    args = TypeSpec[]
    for arg in node.args
        if startswith(arg, "\$")
            port = arg[2:end]
            haskey(op.inputs, port) || throw(ArgumentError("AST reference '$arg' does not match an input port of $(op.id)"))
            push!(args, op.inputs[port])
        else
            push!(args, _infer_ast_type(op, arg, visiting, memo))
        end
    end
    inferred = if node.op == :constant
        isempty(args) && node.shape==:scalar && isfinite(node.factor) ||
            throw(ArgumentError("AST constant $(op.id).$node_id requires a finite scalar and no operands"))
        TypeSpec(node.unit,:scalar)
    elseif node.op in (:pwlinear_1d,:boundary_cell)
        length(args)==1 && node.factor==1 && node.exponent==1 ||
            throw(ArgumentError("$(node.op) requires one operand without factor or exponent"))
        input=only(args).physical
        unit=parse_si_unit(node.unit)
        if node.op==:pwlinear_1d
            table=node.data
            table isa NamedTuple && length(table.xs)==length(table.ys)>=2 &&
                all(isfinite,table.xs) && all(isfinite,table.ys) &&
                all(x->isfinite(x) && x>0,diff(table.xs)) && all(isfinite,diff(table.ys)) ||
                throw(ArgumentError("pwlinear_1d needs finite ordinates and strictly increasing finite knot spacing"))
            xunit,yunit=parse_si_unit(table.x_unit),parse_si_unit(table.y_unit)
            xunit.scale==1 && yunit.scale==1 && input.unit==xunit && unit==yunit ||
                throw(DimensionMismatch("pwlinear_1d input and output must match the coherent SI table units"))
            ((is_global_scalar(input.shape) && node.shape==:scalar) ||
                (_card_scalar_cells(input.shape) && node.shape==:cells)) ||
                throw(DimensionMismatch("pwlinear_1d preserves scalar or one-dimensional cell shape"))
            TypeSpec(node.unit,node.shape,TypedPhysicalType(unit,input.shape))
        else
            node.data in (:inner,:outer) && _card_scalar_cells(input.shape) && input.shape.space=="radial" && node.shape==:scalar ||
                throw(DimensionMismatch("boundary_cell requires a 1D radial cell field and an inner or outer edge"))
            input.unit==unit && unit.scale==1 ||
                throw(DimensionMismatch("boundary_cell must preserve coherent SI units"))
            TypeSpec(node.unit,:scalar)
        end
    elseif node.op == :gradient_1d
        length(args) == 4 || throw(ArgumentError("gradient_1d requires cell values, edge positions, left gradient, and right boundary value"))
        temp_shape, edge_shape = args[1].physical.shape, args[2].physical.shape
        temp_shape.location == :cells || throw(DimensionMismatch("$(op.id).$node_id first input must be a cell field"))
        edge_shape.location == :edges || throw(DimensionMismatch("$(op.id).$node_id second input must be edge positions"))
        isempty(temp_shape.component_extents) && isempty(edge_shape.component_extents) ||
            throw(DimensionMismatch("$(op.id).$node_id currently requires scalar values at cells and edges"))
        is_global_scalar(args[3].physical.shape) && is_global_scalar(args[4].physical.shape) ||
            throw(DimensionMismatch("$(op.id).$node_id boundary gradient and value must be global scalars"))
        node.shape == :faces || throw(DimensionMismatch("AST node $(op.id).$node_id must declare faces output"))
        temp_shape.space == edge_shape.space || throw(DimensionMismatch("$(op.id).$node_id cell and edge inputs belong to different spaces"))
        length(temp_shape.spatial_extents) == 1 && length(edge_shape.spatial_extents) == 1 ||
            throw(DimensionMismatch("$(op.id).$node_id currently requires one-dimensional cells and edges"))
        edge_shape.spatial_extents[1] == temp_shape.spatial_extents[1] + 1 ||
            throw(DimensionMismatch("$(op.id).$node_id needs one more edge than cell"))
        unit_compatible(args[1].physical.unit, args[4].physical.unit) ||
            throw(ArgumentError("$(op.id).$node_id right boundary value unit does not match cell field"))
        expected_gradient = unit_divide(args[1].physical.unit, args[2].physical.unit)
        unit_compatible(expected_gradient, args[3].physical.unit) ||
            throw(ArgumentError("$(op.id).$node_id left boundary gradient unit does not match value/position"))
        face_shape = FieldShape(; space=temp_shape.space, location=:faces,
                                spatial=edge_shape.spatial_extents)
        declared_unit = parse_si_unit(node.unit)
        unit_compatible(expected_gradient, declared_unit) ||
            throw(ArgumentError("AST node $(op.id).$node_id declares incompatible gradient unit $(node.unit)"))
        TypeSpec(node.unit, node.shape, TypedPhysicalType(declared_unit, face_shape))
    elseif node.op == :uniform_face_average_1d
        length(args) == 3 || throw(ArgumentError("uniform_face_average_1d requires cells and two boundary values"))
        cells = args[1].physical.shape
        cells.location == :cells && length(cells.spatial_extents) == 1 &&
            isempty(cells.component_extents) && node.shape == :faces ||
            throw(DimensionMismatch("uniform_face_average_1d requires scalar cells and faces in one dimension"))
        unit = parse_si_unit(node.unit)
        unit_compatible(args[1].physical.unit, unit) &&
            all(a -> is_global_scalar(a.physical.shape) && unit_compatible(a.physical.unit, unit), args[2:3]) ||
            throw(ArgumentError("uniform_face_average_1d boundary values and cells need compatible units"))
        faces = FieldShape(; space=cells.space, location=:faces, spatial=(only(cells.spatial_extents) + 1,))
        TypeSpec(node.unit, node.shape, TypedPhysicalType(unit, faces))
    elseif node.op == :face_difference
        length(args) == 1 || throw(ArgumentError("face_difference requires one oriented face field"))
        face_shape = args[1].physical.shape
        face_shape.location == :faces || throw(DimensionMismatch("$(op.id).$node_id input must be located on faces"))
        node.shape == :cells || throw(DimensionMismatch("AST node $(op.id).$node_id must declare cells output"))
        length(face_shape.spatial_extents) <= 1 ||
            throw(DimensionMismatch("$(op.id).$node_id currently supports one-dimensional face ordering"))
        cell_extents = isempty(face_shape.spatial_extents) ? () :
                       (face_shape.spatial_extents[1] - 1,)
        !isempty(cell_extents) && only(cell_extents) <= 0 &&
            throw(DimensionMismatch("$(op.id).$node_id needs at least two faces"))
        cell_shape = FieldShape(; components=face_shape.component_extents,
                                space=face_shape.space, location=:cells,
                                spatial=cell_extents)
        declared_unit = parse_si_unit(node.unit)
        unit_compatible(args[1].physical.unit, declared_unit) ||
            throw(ArgumentError("AST node $(op.id).$node_id changes unit across face difference"))
        TypeSpec(node.unit, node.shape, TypedPhysicalType(declared_unit, cell_shape))
    elseif node.op == :model_error_apply
        length(args) in (1,2) || throw(ArgumentError("model error application requires an output and optional scalar input"))
        length(args)==2 && !is_global_scalar(args[2].physical.shape) && throw(DimensionMismatch("model error dependence must be scalar"))
        unit_compatible(args[1].physical.unit,parse_si_unit(node.unit)) || throw(DimensionMismatch("model error changes output unit"))
        inferred_class=args[1].physical.shape.location==:global ? component_kind(args[1].physical.shape) : args[1].physical.shape.location
        node.shape==inferred_class || throw(DimensionMismatch("model error changes output shape"))
        TypeSpec(node.unit,node.shape,TypedPhysicalType(parse_si_unit(node.unit),args[1].physical.shape))
    elseif _is_spatial_ast(node.op)
        _spatial_declared_type(op, node_id, node, args)
    elseif _is_coupled_ast(node.op)
        _coupled_declared_type(op, node_id, node, args)
    elseif node.op in (:add, :subtract, :minimum, :maximum, :multiply, :divide, :scale, :negate, :absolute,
                       :power, :dimensionless_power, :exp, :log, :matvec, :component, :sum_components, :dot, :inner, :outer, :cell_integral,
                       :translate_vertices, :broadcast_to_vertices)
        inferred_type = infer_primitive_type(node.op, TypedPhysicalType[a.physical for a in args];
                                             factor=node.factor, exponent=node.exponent,
                                             context="$(op.id).$node_id")
        declared_unit = parse_si_unit(node.unit)
        unit_compatible(inferred_type.unit, declared_unit) ||
            throw(ArgumentError("AST node $(op.id).$node_id declares unit $(node.unit) with dimension $(declared_unit.dimension), inferred $(inferred_type.unit.dimension)"))
        inferred_class = inferred_type.shape.location == :global ? component_kind(inferred_type.shape) : inferred_type.shape.location
        node.shape == inferred_class ||
            throw(DimensionMismatch("AST node $(op.id).$node_id declares shape $(node.shape), inferred $inferred_class ($(shape_label(inferred_type.shape)))"))
        TypeSpec(node.unit, node.shape, TypedPhysicalType(declared_unit, inferred_type.shape))
    else
        throw(ArgumentError("unsupported AST operator '$(node.op)'"))
    end
    pop!(visiting, node_id)
    memo[node_id] = inferred
    inferred
end

function _check_port_value(op::HyperOperator, port_name::String, port::PortSpec)
    port.value === nothing && throw(ArgumentError("input data $(op.id).$port_name has no value"))
    TypedPhysicalValue(port.value, _runtime_physical_type(port.type, port.value);
                       context="$(op.id).$port_name")
end

function validate_candidate!(candidate::Candidate)
    candidate.format_version == 1 || throw(ArgumentError("unsupported candidate format version $(candidate.format_version)"))
    incoming = Dict{Tuple{String,String},Int}()
    for (id, op) in candidate.operators
        id == op.id || throw(ArgumentError("operator key/id mismatch at '$id'"))
        op.layer in ("G1", "G2", "G3") || throw(ArgumentError("invalid genome layer '$(op.layer)' on $id"))
        if op.kind in (:input_data, :state)
            op.kind == :input_data && !isempty(op.inputs) && throw(ArgumentError("input_data operator $id cannot have input ports"))
            for (port_name, port) in op.outputs
                if op.kind == :state && port_name == "rate" && port.value === nothing
                    continue
                end
                _check_port_value(op, port_name, port)
            end
            if op.kind == :state
                haskey(op.outputs, "value") || throw(ArgumentError("state operator $id must declare a `value` output"))
                role = String(get(op.metadata, "state_role", ""))
                role in ("differential", "algebraic") ||
                    throw(ArgumentError("state $id must declare metadata.state_role as differential or algebraic"))
                if role == "differential"
                    haskey(op.outputs, "rate") || throw(ArgumentError("differential state $id is missing its `rate` output"))
                    if _law_conserved_rate_state(op)
                        expected = unit_divide(op.outputs["value"].type.physical.unit, parse_si_unit("s"))
                        rate = op.outputs["rate"].type.physical.unit
                        unit_compatible(rate, expected) && rate.scale == expected.scale ||
                            throw(ArgumentError("conserved state $id rate unit must match the inventory unit per second"))
                    end
                elseif haskey(op.outputs, "rate")
                    throw(ArgumentError("algebraic state $id cannot declare a time-derivative output"))
                end
                scale = get(op.metadata, "reference_scale", nothing)
                scale === nothing && throw(ArgumentError("state $id is missing metadata.reference_scale"))
                scale_values = scale isa AbstractVector ? scale : [scale]
                component_count = op.outputs["value"].value isa Number ? 1 : length(vec(op.outputs["value"].value))
                length(scale_values) in (1, component_count) ||
                    throw(DimensionMismatch("state $id reference_scale must be scalar or match its value component count"))
                all(x -> x isa Real && isfinite(x) && x > 0, scale_values) ||
                    throw(ArgumentError("state $id reference_scale entries must be finite and positive"))
                domain = String(get(op.metadata, "physical_domain", "signed"))
                domain in ("signed", "positive", "nonnegative") ||
                    throw(ArgumentError("state $id physical_domain must be signed, positive, or nonnegative"))
                values = op.outputs["value"].value isa Number ? [op.outputs["value"].value] : vec(op.outputs["value"].value)
                domain == "positive" && any(x -> x <= 0, values) &&
                    throw(ArgumentError("state $id requires positive initial values"))
                domain == "nonnegative" && any(x -> x < 0, values) &&
                    throw(ArgumentError("state $id requires nonnegative initial values"))
            end
        end
    end
    for connection in candidate.connections
        src, dst = connection.source, connection.target
        haskey(candidate.operators, src.operator) || throw(ArgumentError("connection source operator '$(src.operator)' does not exist"))
        haskey(candidate.operators[src.operator].outputs, src.port) || throw(ArgumentError("connection source reference '$(src.operator).$(src.port)' does not exist"))
        haskey(candidate.operators, dst.operator) || throw(ArgumentError("connection target operator '$(dst.operator)' does not exist"))
        haskey(candidate.operators[dst.operator].inputs, dst.port) || throw(ArgumentError("connection target reference '$(dst.operator).$(dst.port)' does not exist"))
        source_type = candidate.operators[src.operator].outputs[src.port].type
        target_type = candidate.operators[dst.operator].inputs[dst.port]
        if !_compatible(source_type, target_type)
            require_type_compatible(source_type.physical, target_type.physical;
                                    context="connection $(src.operator).$(src.port) → $(dst.operator).$(dst.port)")
        end
        key = (dst.operator, dst.port)
        incoming[key] = get(incoming, key, 0) + 1
    end
    for (id, op) in candidate.operators, port in keys(op.inputs)
        count = get(incoming, (id, port), 0)
        count == 1 || throw(ArgumentError("input port $id.$port must have exactly one connection, found $count"))
    end
    for op in values(candidate.operators)
        if op.kind in (:ast, :equation)
            haskey(op.ast, op.root) || throw(ArgumentError("AST root '$(op.root)' does not exist in $(op.id)"))
            length(op.outputs) == 1 || throw(ArgumentError("AST/equation operator $(op.id) must declare exactly one output"))
            all(node -> isfinite(node.factor), values(op.ast)) || throw(ArgumentError("AST factors in $(op.id) must be finite"))
            inferred = Dict{String,TypeSpec}()
            for node_id in keys(op.ast)
                _infer_ast_type(op, node_id, Set{String}(), inferred)
            end
            result_type = inferred[op.root]
            output_type = first(values(op.outputs)).type
            _compatible(result_type, output_type) || throw(ArgumentError("AST root type does not match output port of $(op.id)"))
        end
    end
    # The hypergraph itself is not required to be acyclic. A `state` operator
    # carries a typed current value and a connected next-state input, so a
    # discrete-time feedback loop can be represented without making local ASTs
    # cyclic. Only a local arithmetic AST must be a DAG.
    _validate_unbound_conserved_rates(candidate)
    true
end

function _runtime_type(unit::String, shape::Symbol)
    TypeSpec(unit, shape)
end

function _gradient_1d(values, edges, left_gradient, right_value)
    n = length(values)
    n >= 1 || throw(ArgumentError("gradient_1d requires at least one cell value"))
    length(edges) == n + 1 || throw(DimensionMismatch("gradient_1d requires one more edge than cell"))
    all(isfinite, values) && all(isfinite, edges) && isfinite(left_gradient) && isfinite(right_value) ||
        throw(ArgumentError("gradient_1d inputs must be finite"))
    all(diff(edges) .> 0) || throw(ArgumentError("gradient_1d edges must be strictly increasing"))
    centers = (edges[1:end-1] .+ edges[2:end]) ./ 2
    gradient = zeros(Float64, n + 1)
    gradient[1] = Float64(left_gradient)
    for face in 2:n
        gradient[face] = (values[face] - values[face - 1]) / (centers[face] - centers[face - 1])
    end
    gradient[end] = (right_value - values[end]) / (edges[end] - centers[end])
    gradient
end

const _AST_PLAN_CACHE_OPERATOR_LIMIT = 128

function _ast_plan_cache()
    get!(task_local_storage(),:fusionconcept_ast_plans) do
        (plans=IdDict{HyperOperator,Dict{String,Tuple{String,Vector{String}}}}(),
            compiled=Ref(0),reused=Ref(0))
    end
end

function _ast_plan_signature(op::HyperOperator, root::String)
    steps = String[]
    visited = Set{String}()
    function visit(id)
        id in visited && return
        haskey(op.ast, id) || throw(ArgumentError("AST reference '$id' does not exist in $(op.id)"))
        push!(visited, id)
        node = op.ast[id]
        for arg in node.args
            startswith(arg, "\$") || visit(arg)
        end
        push!(steps, id)
    end
    visit(root)
    shape = [(id, String(op.ast[id].op), Tuple(op.ast[id].args)) for id in steps]
    (steps, repr((root, shape)))
end

function _ast_plan!(op::HyperOperator, root::String)
    steps, signature = _ast_plan_signature(op, root)
    cache=_ast_plan_cache()
    if !haskey(cache.plans,op) && length(cache.plans) >= _AST_PLAN_CACHE_OPERATOR_LIMIT
        delete!(cache.plans,first(keys(cache.plans)))
    end
    plans = get!(cache.plans,op) do
        Dict{String,Tuple{String,Vector{String}}}()
    end
    if haskey(plans, root) && plans[root][1] == signature
        cache.reused[] += 1
        return plans[root][2]
    end
    cache.compiled[] += 1
    plans[root] = (signature, steps)
    steps
end

function ast_plan_stats()
    cache=_ast_plan_cache()
    (compiled=cache.compiled[],reused=cache.reused[],cached_roots=sum(length,values(cache.plans);init=0))
end

const _SemanticInputCondition=@NamedTuple{name::String,unit::SIUnit,factor::Float64,
    comparison::String,threshold::Float64,description::AbstractDict}

function _compile_semantic_condition(condition, input_unit)
    name=String(condition["input"])
    unit=parse_si_unit(String(condition["unit"]))
    _SemanticInputCondition((name,unit,unit_conversion_factor(input_unit,unit),
        String(condition["comparison"]),Float64(condition["value"]),condition))
end

function _value_ast(op::HyperOperator, root::String, inputs::Dict{String,Any};
                    trace::Bool=false, compiled_plan=nothing, execution_plan=nothing,
                    residual_trial::Bool=false,observe_builtin_domains::Bool=false,scratch=nothing)
    if haskey(op.metadata,"fixed_cell_volume")
        isequal(inputs["volume"],op.metadata["fixed_cell_volume"]) ||
            throw(ArgumentError("$(op.id) shell flux volume differs from its fixed inventory measure"))
    end
    if haskey(op.metadata,"positive_width_port")
        width=inputs[String(op.metadata["positive_width_port"])]
        width isa Real && isfinite(width) && width>0 || throw(ArgumentError("$(op.id) requires positive finite cell width"))
    end
    error_domain=if compiled_plan!==nothing && hasproperty(compiled_plan,:error_domain)
        compiled_plan.error_domain
    else
        (_compile_semantic_condition(c,op.inputs[c["input"]].physical.unit)
            for c in get(op.metadata,"semantic_model_error_domain",()))
    end
    for condition in error_domain
        name=condition.name
        _sem_condition_matches_all(condition,inputs[name]) ||
            throw(SemanticAssemblyError("model_error_domain_exit",String(get(op.metadata,"semantic_id",op.id)),
                "model error is outside its declared input domain",Dict{String,Any}("input"=>name,"condition"=>condition.description)))
    end
    inferred = if compiled_plan === nothing
        result = Dict{String,TypeSpec}()
        for node_id in keys(op.ast)
            _infer_ast_type(op, node_id, Set{String}(), result)
        end
        result
    else
        compiled_plan.inferred
    end
    node_order = compiled_plan === nothing ? _ast_plan!(op, root) : compiled_plan.nodes
    values = scratch===nothing ? Dict{String,TypedPhysicalValue}() : empty!(scratch.values)
    args = scratch===nothing ? TypedPhysicalValue[] : scratch.args
    equation_diagnostics = trace ? Dict{String,Any}() : nothing
    for id in node_order
        node = op.ast[id]
        empty!(args)
        for arg in node.args
            if startswith(arg, "\$")
                name = arg[2:end]
                value = inputs[name]
                type = op.inputs[name]
                push!(args, TypedPhysicalValue(value, _runtime_physical_type(type, value);
                                               context="$(op.id).$id input $name"))
            else
                push!(args, values[arg])
            end
        end
        semantic_contract_applicability = semantic_graph_runtime_contract_check(op,node,args)
        builtin_observation = trace && observe_builtin_domains && semantic_contract_applicability===nothing ?
            semantic_graph_observe_builtin_domain(op,node,args) : nothing
        result = if node.op == :constant
            TypedPhysicalValue(node.factor,inferred[id].physical;context="$(op.id).$id constant")
        elseif node.op in (:pwlinear_1d,:boundary_cell)
            input=only(args)
            raw=if node.op==:boundary_cell
                node.data==:inner ? first(input.value) : last(input.value)
            else
                _pwlinear_value.(Ref(node.data),input.value)
            end
            shape=node.op==:pwlinear_1d ? input.type.shape : inferred[id].physical.shape
            TypedPhysicalValue(raw,TypedPhysicalType(inferred[id].physical.unit,shape);context="$(op.id).$id")
        elseif node.op == :gradient_1d
            temperature_unit = args[1].type.unit
            edge_unit = args[2].type.unit
            gradient_unit = unit_divide(temperature_unit, edge_unit)
            left_gradient = unit_conversion_factor(args[3].type.unit, gradient_unit) * Float64(args[3].value)
            right_value = unit_conversion_factor(args[4].type.unit, temperature_unit) * Float64(args[4].value)
            raw = _gradient_1d(Float64.(args[1].value), Float64.(args[2].value), left_gradient, right_value)
            computed = TypedPhysicalValue(raw,
                TypedPhysicalType(gradient_unit, inferred[id].physical.shape);
                context="$(op.id).$id computed gradient")
            convert_physical_value(computed, inferred[id].physical; context="$(op.id).$id declaration")
        elseif node.op == :uniform_face_average_1d
            unit = inferred[id].physical.unit
            cells = args[1].value .* unit_conversion_factor(args[1].type.unit, unit)
            left = args[2].value * unit_conversion_factor(args[2].type.unit, unit)
            right = args[3].value * unit_conversion_factor(args[3].type.unit, unit)
            faces = [left; (cells[1:end-1] .+ cells[2:end]) ./ 2; right]
            TypedPhysicalValue(faces, inferred[id].physical; context="$(op.id).$id uniform face average")
        elseif node.op == :face_difference
            if get(op.metadata,"closed_flux_node","")==id
                flux=args[1].value
                flux isa AbstractVector && length(flux)>=2 && iszero(first(flux)) && iszero(last(flux)) ||
                    throw(ArgumentError("$(op.id) closed spatial flux requires explicitly zero endpoint fluxes"))
            end
            raw = diff(args[1].value; dims=ndims(args[1].value))
            computed = TypedPhysicalValue(raw,
                TypedPhysicalType(args[1].type.unit, inferred[id].physical.shape);
                context="$(op.id).$id face difference")
            convert_physical_value(computed, inferred[id].physical; context="$(op.id).$id declaration")
        elseif node.op == :model_error_apply
            contract=get(op.metadata,"semantic_model_error",nothing)
            contract isa AbstractDict || throw(ArgumentError("model error AST lacks its declared contract"))
            typed=convert_physical_value(args[1],inferred[id].physical;context="$(op.id).$id base output")
            magnitude=node.factor
            if get(contract,"input_dependence","")=="proportional_to_input"
                length(args)==2 || throw(ArgumentError("model error dependence input is missing"))
                magnitude*=Float64(args[2].value)*unit_conversion_factor(args[2].type.unit,parse_si_unit(String(contract["reference_unit"])))/Float64(contract["reference_value"])
            end
            raw=if get(contract,"effect","")=="relative_output"
                typed.value .* (1.0+magnitude)
            elseif get(contract,"effect","")=="additive_output"
                offset=magnitude*Float64(contract["amplitude"])*unit_conversion_factor(parse_si_unit(String(contract["unit"])),inferred[id].physical.unit)
                typed.value .+ offset
            else
                throw(ArgumentError("unsupported model error effect"))
            end
            TypedPhysicalValue(raw,inferred[id].physical;context="$(op.id).$id propagated output")
        elseif _is_spatial_ast(node.op)
            raw, diagnostics = _evaluate_spatial_ast(op, node, args; execution_plan)
            if trace
                for (key, value) in diagnostics
                    equation_diagnostics["$(id).$(key)"] = value
                end
            end
            computed = TypedPhysicalValue(raw, inferred[id].physical;
                                           context="$(op.id).$id spatial operator")
            convert_physical_value(computed, inferred[id].physical;
                                   context="$(op.id).$id declaration")
        elseif _is_coupled_ast(node.op)
            field_started_ns = execution_plan !== nothing &&
                node.op in (:em_field_biot_savart, :em_flux_linkage, :em_electric_field) ? time_ns() : 0
            raw, diagnostics = _evaluate_coupled_ast(op, node, args; execution_plan,residual_trial,trace)
            if field_started_ns != 0
                execution_plan.stats["field_operator_calls"] += 1
                execution_plan.stats["field_operator_seconds"] +=
                    (time_ns() - field_started_ns) / 1e9
            end
            if trace
                for (key, value) in diagnostics
                    equation_diagnostics["$(id).$(key)"] = value
                end
            end
            computed = TypedPhysicalValue(raw, inferred[id].physical;
                                           context="$(op.id).$id coupled operator")
            convert_physical_value(computed, inferred[id].physical;
                                   context="$(op.id).$id declaration")
        else
            typed_result = typed_primitive(node.op, args; factor=node.factor,
                                           exponent=node.exponent,
                                           context="$(op.id).$id")
            declared = inferred[id].physical
            # Legacy cells/faces/edges omit mesh extents; preserve the runtime
            # extent while still checking its declared location and components.
            target_shape = isempty(declared.shape.spatial_extents) &&
                           typed_result.type.shape.location != :global ?
                TypedPhysicalType(declared.unit, typed_result.type.shape) : declared
            convert_physical_value(typed_result, target_shape; context="$(op.id).$id declaration")
        end
        values[id] = result
        if trace && semantic_contract_applicability !== nothing
            semantic_contract_applicability["state_dependent_conditions_status"] =
                "executable_domains_checked_descriptive_assumptions_unknown"
            semantic_contract_applicability["formula_kernel_domain_status"] = "kernel_returned_without_domain_error"
            equation_diagnostics["$(id).semantic_contract_applicability"] =
                semantic_contract_applicability
        end
        if trace && builtin_observation !== nothing
            builtin_observation["formula_kernel_domain_status"]="kernel_returned_without_domain_error"
            equation_diagnostics["$(id).builtin_domain_observation"]=builtin_observation
        end
    end
    if haskey(op.metadata,"passive_thermal_ports")
        donor,receiver=op.metadata["passive_thermal_ports"]
        kelvin=parse_si_unit("K")
        hot=inputs[donor].*unit_conversion_factor(op.inputs[donor].physical.unit,kelvin)
        cold=inputs[receiver].*unit_conversion_factor(op.inputs[receiver].physical.unit,kelvin)
        all(>(0),hot) && all(>(0),cold) ||
            throw(DomainError((hot,cold),"passive heat exchange requires positive absolute temperatures"))
        heat=values[root].value
        all(>=(0),heat.*(hot.-cold)) ||
            throw(DomainError(heat,"passive heat exchange produces negative entropy"))
    end
    if trace && haskey(op.metadata,"semantic_model_error")
        error=op.metadata["semantic_model_error"]
        if get(error,"status","")=="bounded" && !haskey(error,"sample")
            equation_diagnostics["model_output_uncertainty"]=_model_output_interval(error,values[root].value,
                values[root].type.unit,inputs,Dict(name=>type.physical.unit for (name,type) in op.inputs))
        end
    end
    trace ? (value=values[root].value,
             nodes=merge(Dict(id => value.value for (id, value) in values), equation_diagnostics)) : values[root].value
end

function _split_inputs(candidate::Candidate)
    incoming = Dict{Tuple{String,String},PortRef}()
    for connection in candidate.connections
        incoming[(connection.target.operator, connection.target.port)] = connection.source
    end
    incoming
end

function _execute(op::HyperOperator, inputs::Dict{String,Any})
    if op.kind in (:ast, :equation)
        return Dict(only(keys(op.outputs)) => _value_ast(op, op.root, inputs))
    else
        throw(ArgumentError("operator kind '$(op.kind)' has no registered mathematical primitive"))
    end
end

function _check_runtime_shape(type::TypeSpec, value, context::String)
    TypedPhysicalValue(value, _runtime_physical_type(type, value); context)
    true
end

# Every public evaluation now uses the graph-declared residual protocol.
evaluate(candidate::Candidate) = begin
    index = state_index(candidate)
    assemble_residual(candidate, zeros(index.differential_count), initial_state(candidate), 0.0)
end

evaluate(candidate::Candidate, ydot::AbstractVector{<:Real}, y::AbstractVector{<:Real}, t::Real) =
    assemble_residual(candidate, ydot, y, t)
function _type_dict(type::TypeSpec)
    result = Dict{String,Any}("unit" => type.unit, "shape" => String(type.shape))
    shape = type.physical.shape
    isempty(shape.component_extents) || (result["component_extents"] = collect(shape.component_extents))
    shape.location == :global || begin
        result["space"] = shape.space
        result["location"] = String(shape.location)
        isempty(shape.spatial_extents) || (result["spatial_extents"] = collect(shape.spatial_extents))
    end
    result
end

function _toml_array(value::AbstractArray, indices::Tuple=())
    dimension = length(indices) + 1
    dimension > ndims(value) && return value[indices...]
    [_toml_array(value, (indices..., i)) for i in axes(value, dimension)]
end

function _port_dict(ports::Dict{String,PortSpec})
    result = Dict{String,Any}()
    for (name, port) in ports
        item = _type_dict(port.type)
        port.value === nothing || (item["value"] = port.value isa AbstractArray ? _toml_array(port.value) : port.value)
        result[name] = item
    end
    result
end

function candidate_dict(candidate::Candidate)
    operators = Dict{String,Any}()
    for (id, op) in candidate.operators
        item = Dict{String,Any}(
            "layer" => op.layer,
            "kind" => String(op.kind),
            "inputs" => Dict(name => _type_dict(type) for (name, type) in op.inputs),
            "outputs" => _port_dict(op.outputs),
        )
        metadata=filter(kv->first(kv)!="_compiled_semantic_balance",op.metadata)
        isempty(metadata) || (item["metadata"] = metadata)
        if !isempty(op.ast)
            item["root"] = op.root
            item["ast"] = _ast_dict(op.ast)
        end
        operators[id] = item
    end
    connections = [Dict("source" => "$(c.source.operator).$(c.source.port)",
                        "target" => "$(c.target.operator).$(c.target.port)") for c in candidate.connections]
    meta = Dict{String,Any}("id" => candidate.id, "name" => candidate.name,
                            "format_version" => candidate.format_version)
    candidate.parent_id === nothing || (meta["parent_id"] = candidate.parent_id)
    isempty(candidate.edit_description) || (meta["edit_description"] = candidate.edit_description)
    Dict("candidate" => meta,
         "hypergraph" => Dict("operators" => operators, "connections" => connections))
end

function save_candidate(candidate::Candidate, path::AbstractString)
    validate_candidate!(candidate)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        TOML.print(io, candidate_dict(candidate))
    end
    path
end
