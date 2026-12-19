"""Seven SI base dimensions, ordered `(kg, m, s, A, K, mol, cd)`."""
struct SIDimension
    exponents::NTuple{7,Rational{Int}}
end
Base.:(==)(a::SIDimension, b::SIDimension) = a.exponents == b.exponents

function _si_exponent(x::Real)::Rational{Int}
    isfinite(x) || throw(ArgumentError("SI dimension exponents must be finite"))
    if x isa Integer
        return Int(x) // 1
    elseif x isa Rational
        return Int(numerator(x)) // Int(denominator(x))
    end
    return rationalize(Int, Float64(x); tol=1e-12)
end

function SIDimension(values::Tuple)
    length(values) == 7 || throw(ArgumentError("an SI dimension needs seven exponents in kg,m,s,A,K,mol,cd order"))
    all(x -> x isa Real, values) || throw(ArgumentError("SI dimension exponents must be real numbers"))
    SIDimension(ntuple(i -> _si_exponent(values[i]), 7))
end
SIDimension(values::AbstractVector{<:Real}) = SIDimension(Tuple(values))

const SI_DIMENSIONLESS = SIDimension(ntuple(_ -> 0 // 1, 7))
const SI_BASE_DIMENSIONS = (
    kg = SIDimension((1, 0, 0, 0, 0, 0, 0)),
    m  = SIDimension((0, 1, 0, 0, 0, 0, 0)),
    s  = SIDimension((0, 0, 1, 0, 0, 0, 0)),
    A  = SIDimension((0, 0, 0, 1, 0, 0, 0)),
    K  = SIDimension((0, 0, 0, 0, 1, 0, 0)),
    mol = SIDimension((0, 0, 0, 0, 0, 1, 0)),
    cd = SIDimension((0, 0, 0, 0, 0, 0, 1)),
)

Base.:*(a::SIDimension, b::SIDimension) =
    SIDimension(ntuple(i -> a.exponents[i] + b.exponents[i], 7))
Base.:/(a::SIDimension, b::SIDimension) =
    SIDimension(ntuple(i -> a.exponents[i] - b.exponents[i], 7))
Base.:^(a::SIDimension, p::Integer) =
    SIDimension(ntuple(i -> a.exponents[i] * p, 7))
Base.:^(a::SIDimension, p::Rational) =
    SIDimension(ntuple(i -> a.exponents[i] * _si_exponent(p), 7))

function _dimension_label(dim::SIDimension)
    names = ("kg", "m", "s", "A", "K", "mol", "cd")
    parts = String[]
    for i in 1:7
        exponent = dim.exponents[i]
        iszero(exponent) && continue
        power = denominator(exponent) == 1 ? string(numerator(exponent)) : "$(numerator(exponent))/$(denominator(exponent))"
        push!(parts, isone(exponent) ? names[i] : "$(names[i])^$power")
    end
    isempty(parts) ? "1" : join(parts, " ")
end
Base.show(io::IO, dim::SIDimension) = print(io, _dimension_label(dim))

"""A unit is an SI dimension and a positive scale converting values to SI."""
struct SIUnit
    dimension::SIDimension
    scale::Float64
    symbol::String
    function SIUnit(dimension::SIDimension, scale::Real, symbol::AbstractString="")
        s = Float64(scale)
        isfinite(s) && s > 0 || throw(ArgumentError("SI unit scale must be finite and positive"))
        new(dimension, s, String(symbol))
    end
end
SIUnit(dimension::SIDimension; scale::Real=1.0, symbol::AbstractString="") =
    SIUnit(dimension, scale, symbol)

const SI_UNITY = SIUnit(SI_DIMENSIONLESS; symbol="1")
const SI_BASE_UNITS = (
    kg = SIUnit(SI_BASE_DIMENSIONS.kg; symbol="kg"),
    m  = SIUnit(SI_BASE_DIMENSIONS.m; symbol="m"),
    s  = SIUnit(SI_BASE_DIMENSIONS.s; symbol="s"),
    A  = SIUnit(SI_BASE_DIMENSIONS.A; symbol="A"),
    K  = SIUnit(SI_BASE_DIMENSIONS.K; symbol="K"),
    mol = SIUnit(SI_BASE_DIMENSIONS.mol; symbol="mol"),
    cd = SIUnit(SI_BASE_DIMENSIONS.cd; symbol="cd"),
)

unit_compatible(a::SIUnit, b::SIUnit) = a.dimension == b.dimension
Base.:(==)(a::SIUnit, b::SIUnit) = a.dimension == b.dimension && a.scale == b.scale
unit_conversion_factor(from::SIUnit, to::SIUnit) = begin
    unit_compatible(from, to) || throw(ArgumentError("cannot convert $(from.dimension) to $(to.dimension): SI dimensions differ"))
    from.scale / to.scale
end
unit_multiply(a::SIUnit, b::SIUnit) = SIUnit(a.dimension * b.dimension, a.scale * b.scale)
unit_divide(a::SIUnit, b::SIUnit) = SIUnit(a.dimension / b.dimension, a.scale / b.scale)
function unit_power(a::SIUnit, p::Real)
    exponent = _si_exponent(p)
    SIUnit(a.dimension ^ exponent, a.scale ^ Float64(exponent))
end
Base.show(io::IO, unit::SIUnit) = print(io, isempty(unit.symbol) ? "$(unit.scale)×$(unit.dimension)" : unit.symbol)

# Atomic symbols are SI base and named derived units. Composite expressions are
# parsed algebraically; they are not restricted to this set of complete units.
const _SI_ATOMIC_UNITS = let
    kg, m, s, A, K, mol, cd = SI_BASE_UNITS
    N = unit_divide(unit_multiply(kg, m), unit_power(s, 2))
    J = unit_multiply(N, m)
    W = unit_divide(J, s)
    C = unit_multiply(A, s)
    V = unit_divide(W, A)
    F = unit_divide(C, V)
    S = unit_divide(A, V)
    Wb = unit_multiply(V, s)
    T = unit_divide(Wb, unit_power(m, 2))
    H = unit_divide(Wb, A)
    Dict{String,SIUnit}(
        "1" => SI_UNITY, "kg" => kg, "m" => m, "s" => s, "A" => A,
        "K" => K, "mol" => mol, "cd" => cd,
        "Hz" => unit_power(s, -1), "N" => N,
        "Pa" => unit_divide(N, unit_power(m, 2)), "J" => J, "W" => W,
        # The electronvolt is an exact SI-derived energy unit; SI prefixes such as keV
        # are resolved by the ordinary prefix path below.
        "eV" => SIUnit(J.dimension, SI_ELEMENTARY_CHARGE_C, "eV"),
        "C" => C, "V" => V, "F" => F, "S" => S, "Wb" => Wb,
        "T" => T, "H" => H,
        "Ohm" => unit_divide(V, A), "lm" => cd,
        "lx" => unit_divide(cd, unit_power(m, 2)),
        "Bq" => unit_power(s, -1), "Gy" => unit_divide(unit_power(m, 2), unit_power(s, 2)),
        "Sv" => unit_divide(unit_power(m, 2), unit_power(s, 2)),
        "kat" => unit_divide(mol, s),
        "g" => SIUnit(kg.dimension, 1e-3, "g"),
        "min" => SIUnit(s.dimension, 60.0, "min"),
        "h" => SIUnit(s.dimension, 3600.0, "h"),
    )
end

const _SI_PREFIXES = Dict{String,Float64}(
    "Y" => 1e24, "Z" => 1e21, "E" => 1e18, "P" => 1e15, "T" => 1e12,
    "G" => 1e9, "M" => 1e6, "k" => 1e3, "h" => 1e2, "da" => 1e1,
    "d" => 1e-1, "c" => 1e-2, "m" => 1e-3, "u" => 1e-6,
    "n" => 1e-9, "p" => 1e-12, "f" => 1e-15, "a" => 1e-18,
    "z" => 1e-21, "y" => 1e-24,
)

function _parse_atomic_unit(token::String)
    haskey(_SI_ATOMIC_UNITS, token) && return _SI_ATOMIC_UNITS[token]
    for prefix in sort!(collect(keys(_SI_PREFIXES)); by=length, rev=true)
        startswith(token, prefix) || continue
        length(token) > length(prefix) || continue
        base_name = token[nextind(token, firstindex(token), length(prefix)):end]
        haskey(_SI_ATOMIC_UNITS, base_name) || continue
        base = _SI_ATOMIC_UNITS[base_name]
        return SIUnit(base.dimension, _SI_PREFIXES[prefix] * base.scale, token)
    end
    throw(ArgumentError("unknown SI unit symbol '$token'"))
end

function _unit_tokens(text::AbstractString)
    tokens = String[]
    cursor = firstindex(text)
    for match in eachmatch(r"\s+|[A-Za-z]+|[*/^()]|[+-]?\d+", text)
        if match.offset != cursor
            throw(ArgumentError("invalid unit expression near '$(text[cursor:prevind(text, match.offset)])'"))
        end
        push!(tokens, String(match.match))
        cursor = nextind(text, match.offset + ncodeunits(match.match) - 1)
    end
    cursor > lastindex(text) || throw(ArgumentError("invalid unit expression near '$(text[cursor:end])'"))
    tokens
end

_skip_unit_space!(tokens, pos) = begin
    had_space = false
    while pos[] <= length(tokens) && all(isspace, tokens[pos[]])
        had_space = true
        pos[] += 1
    end
    had_space
end
_peek_unit(tokens, pos) = pos[] <= length(tokens) ? tokens[pos[]] : ""

function _parse_unit_factor(tokens, pos)
    _skip_unit_space!(tokens, pos)
    token = _peek_unit(tokens, pos)
    isempty(token) && throw(ArgumentError("unit expression ended where a unit was required"))
    value = if token == "("
        pos[] += 1
        nested = _parse_unit_product(tokens, pos)
        _skip_unit_space!(tokens, pos)
        _peek_unit(tokens, pos) == ")" || throw(ArgumentError("unit expression has an unmatched '('") )
        pos[] += 1
        nested
    else
        pos[] += 1
        base = _parse_atomic_unit(token)
        SIUnit(base.dimension, base.scale, token)
    end
    before_optional_power = pos[]
    _skip_unit_space!(tokens, pos)
    if _peek_unit(tokens, pos) == "^"
        pos[] += 1
        _skip_unit_space!(tokens, pos)
        exponent_token = _peek_unit(tokens, pos)
        exponent = tryparse(Int, exponent_token)
        exponent === nothing && throw(ArgumentError("unit power must be an integer, got '$exponent_token'"))
        pos[] += 1
        value = unit_power(value, exponent)
    else
        # Leave separating whitespace for the product parser, where it means
        # implicit multiplication (for example, `W/(m K)`).
        pos[] = before_optional_power
    end
    value
end

function _parse_unit_product(tokens, pos)
    value = _parse_unit_factor(tokens, pos)
    while true
        had_space = _skip_unit_space!(tokens, pos)
        token = _peek_unit(tokens, pos)
        (isempty(token) || token == ")") && return value
        if token == "*" || token == "/"
            pos[] += 1
            right = _parse_unit_factor(tokens, pos)
            value = token == "*" ? unit_multiply(value, right) : unit_divide(value, right)
        elseif had_space
            right = _parse_unit_factor(tokens, pos)
            value = unit_multiply(value, right)
        else
            throw(ArgumentError("unexpected token '$token' in SI unit expression"))
        end
    end
end

"""Parse SI unit expressions such as `W/(m K)`, `kg*m^2/s^3`, or `V/s`."""
function parse_si_unit(text::AbstractString)::SIUnit
    stripped = strip(String(text))
    isempty(stripped) && throw(ArgumentError("unit expression cannot be empty"))
    tokens = _unit_tokens(stripped)
    pos = Ref(1)
    result = _parse_unit_product(tokens, pos)
    _skip_unit_space!(tokens, pos)
    pos[] > length(tokens) || throw(ArgumentError("unexpected token '$(_peek_unit(tokens, pos))' after SI unit expression"))
    SIUnit(result.dimension, result.scale, stripped)
end

"""
Shape of one quantity. `components=()` is scalar, `(n,)` is a vector, and two or
more component extents describe a tensor. For fields, `space` and `location`
identify where samples live, and `spatial` gives their extents. Runtime arrays
store component axes first, then spatial axes. A global scalar has no component
or spatial axes. Multiplication additionally admits a scalar field and a
component field on the exact same spatial domain and location.
"""
struct FieldShape
    component_extents::Tuple{Vararg{Int}}
    space::String
    location::Symbol
    spatial_extents::Tuple{Vararg{Int}}
    function FieldShape(components::Tuple, space::AbstractString, location::Symbol, spatial::Tuple)
        c = Tuple(Int(x) for x in components)
        s = Tuple(Int(x) for x in spatial)
        all(>(0), c) || throw(ArgumentError("component extents must be positive"))
        all(>(0), s) || throw(ArgumentError("spatial extents must be positive"))
        if location == :global
            isempty(space) || throw(ArgumentError("global values cannot name a spatial domain"))
            isempty(s) || throw(ArgumentError("global values cannot declare spatial extents"))
        else
            isempty(space) && throw(ArgumentError("spatial location '$location' must name its space/domain"))
        end
        new(c, String(space), location, s)
    end
end
Base.:(==)(a::FieldShape, b::FieldShape) =
    a.component_extents == b.component_extents && a.space == b.space &&
    a.location == b.location && a.spatial_extents == b.spatial_extents

_shape_extents(x::Integer) = (Int(x),)
_shape_extents(x) = Tuple(x)
FieldShape(; components=(), space="", location=:global, spatial=()) =
    FieldShape(_shape_extents(components), String(space), Symbol(location), _shape_extents(spatial))
FieldShape(components::Tuple; kwargs...) = FieldShape(; components, kwargs...)
FieldShape(components::Integer; kwargs...) = FieldShape(; components=(components,), kwargs...)

component_rank(shape::FieldShape) = length(shape.component_extents)
component_kind(shape::FieldShape) = component_rank(shape) == 0 ? :scalar :
    component_rank(shape) == 1 ? :vector : :tensor
shape_data_extents(shape::FieldShape) = (shape.component_extents..., shape.spatial_extents...)
is_global_scalar(shape::FieldShape) = isempty(shape.component_extents) && shape.location == :global

function shape_label(shape::FieldShape)
    kind = component_kind(shape)
    comps = isempty(shape.component_extents) ? "" : "$(shape.component_extents)"
    shape.location == :global && return "$kind$comps (global)"
    "$kind$comps at $(shape.space).$(shape.location)$(shape.spatial_extents)"
end

struct TypedPhysicalType
    unit::SIUnit
    shape::FieldShape
end
Base.:(==)(a::TypedPhysicalType, b::TypedPhysicalType) = a.unit == b.unit && a.shape == b.shape

struct TypedPhysicalValue
    value::Any
    type::TypedPhysicalType
    function TypedPhysicalValue(value, type::TypedPhysicalType; context="typed value")
        _check_physical_value_shape(value, type.shape, String(context))
        new(value, type)
    end
end

function _check_physical_value_shape(value, shape::FieldShape, context::String)
    expected = shape_data_extents(shape)
    if isempty(expected)
        value isa Real || throw(ArgumentError("$context expects a real scalar for $(shape_label(shape)); got $(typeof(value))"))
        isfinite(value) || throw(ArgumentError("$context contains a non-finite scalar"))
    else
        value isa AbstractArray || throw(ArgumentError("$context expects array extents $expected for $(shape_label(shape)); got $(typeof(value))"))
        size(value) == expected || throw(DimensionMismatch("$context has data shape $(size(value)); expected $expected for $(shape_label(shape))"))
        all(x -> x isa Real && isfinite(x), value) || throw(ArgumentError("$context must contain only finite real values"))
    end
    nothing
end

function require_shape_compatible(actual::FieldShape, expected::FieldShape; context="typed connection")
    actual == expected || throw(DimensionMismatch("$context shape mismatch: source $(shape_label(actual)), target $(shape_label(expected))"))
    true
end

function require_type_compatible(actual::TypedPhysicalType, expected::TypedPhysicalType; context="typed connection")
    unit_compatible(actual.unit, expected.unit) ||
        throw(ArgumentError("$context unit mismatch: source dimension $(actual.unit.dimension), target dimension $(expected.unit.dimension)"))
    require_shape_compatible(actual.shape, expected.shape; context)
    true
end

function _broadcast_result_shape(a::FieldShape, b::FieldShape; context::String)
    a == b && return a
    is_global_scalar(a) && return b
    is_global_scalar(b) && return a
    throw(DimensionMismatch("$context shape mismatch: $(shape_label(a)) versus $(shape_label(b)); only a global scalar may broadcast"))
end

function _require_spatial_match(a::FieldShape, b::FieldShape; context::String)
    (a.space, a.location, a.spatial_extents) == (b.space, b.location, b.spatial_extents) ||
        throw(DimensionMismatch("$context spatial mismatch: $(shape_label(a)) versus $(shape_label(b))"))
end

function _multiply_result_shape(a::FieldShape, b::FieldShape; context::String)
    if a.location != :global && b.location != :global &&
       xor(isempty(a.component_extents), isempty(b.component_extents))
        _require_spatial_match(a, b; context)
        return isempty(a.component_extents) ? b : a
    end
    _broadcast_result_shape(a, b; context)
end

function infer_primitive_type(op::Symbol, args::AbstractVector{<:TypedPhysicalType};
                              exponent=1, factor::Real=1.0, context="expression")
    expected_count = op == :translate_vertices ? 3 :
                     op in (:scale, :negate, :absolute, :power, :dimensionless_power, :exp, :log, :component, :sum_components) ? 1 : 2
    length(args) == expected_count || throw(ArgumentError("$context operator '$op' expects $expected_count operand(s), got $(length(args))"))
    a = args[1]
    if op == :broadcast_to_vertices
        field, coordinates = args
        xshape = coordinates.shape
        xshape.location == :vertices && length(xshape.component_extents) == 1 ||
            throw(DimensionMismatch("$context broadcast_to_vertices requires vector vertex coordinates"))
        field.shape.location == :global && field.shape.component_extents == xshape.component_extents ||
            throw(DimensionMismatch("$context global vector must match the vertex coordinate dimension"))
        return TypedPhysicalType(field.unit, xshape)
    end
    if op == :translate_vertices
        coordinates, time, velocity = args
        xshape = coordinates.shape
        xshape.location == :vertices && length(xshape.component_extents) == 1 ||
            throw(DimensionMismatch("$context translate_vertices requires vector coordinates at vertices"))
        is_global_scalar(time.shape) ||
            throw(DimensionMismatch("$context translate_vertices time must be a global scalar"))
        velocity.shape.location == :global && velocity.shape.component_extents == xshape.component_extents ||
            throw(DimensionMismatch("$context translate_vertices velocity must be a global vector matching the coordinate dimension"))
        unit_compatible(unit_multiply(time.unit, velocity.unit), coordinates.unit) ||
            throw(ArgumentError("$context translation velocity × time must have coordinate units"))
        return coordinates
    end
    if op in (:scale, :negate, :absolute)
        return a
    elseif op == :power
        return TypedPhysicalType(unit_power(a.unit, exponent), a.shape)
    elseif op == :dimensionless_power
        unit_compatible(a.unit,SI_UNITY) && isfinite(factor) ||
            throw(ArgumentError("$context needs a dimensionless base and a finite exponent"))
        return TypedPhysicalType(SI_UNITY,a.shape)
    elseif op in (:exp,:log)
        unit_compatible(a.unit,SI_UNITY) && a.unit.scale==1 && factor==1 ||
            throw(ArgumentError("$context $op requires coherent dimensionless input and no implicit factor"))
        return TypedPhysicalType(SI_UNITY,a.shape)
    elseif op == :component
        length(a.shape.component_extents) == 1 ||
            throw(DimensionMismatch("$context component requires a vector; got $(shape_label(a.shape))"))
        isinteger(factor) && 1 <= factor <= a.shape.component_extents[1] ||
            throw(ArgumentError("$context component index must be an integer from 1 to $(a.shape.component_extents[1]); got $factor"))
        return TypedPhysicalType(a.unit,
            FieldShape(; space=a.shape.space, location=a.shape.location, spatial=a.shape.spatial_extents))
    elseif op == :sum_components
        length(a.shape.component_extents) == 1 ||
            throw(DimensionMismatch("$context sum_components requires a vector; got $(shape_label(a.shape))"))
        return TypedPhysicalType(a.unit,
            FieldShape(; space=a.shape.space, location=a.shape.location, spatial=a.shape.spatial_extents))
    end
    b = args[2]
    if op == :cell_integral
        factor==1 || throw(ArgumentError("$context cell_integral does not accept an implicit factor"))
        a.shape.location==:cells && isempty(a.shape.component_extents) && a.shape==b.shape ||
            throw(DimensionMismatch("$context cell_integral requires matching scalar cell fields and explicit cell volumes"))
        unit_compatible(b.unit,parse_si_unit("m^3")) || throw(DimensionMismatch("$context cell_integral requires volume units"))
        return TypedPhysicalType(unit_multiply(a.unit,b.unit),FieldShape())
    elseif op in (:add, :subtract, :minimum, :maximum)
        unit_compatible(a.unit, b.unit) || throw(ArgumentError("$context $op unit mismatch: $(a.unit.dimension) versus $(b.unit.dimension)"))
        return TypedPhysicalType(a.unit, _broadcast_result_shape(a.shape, b.shape; context=String(context)))
    elseif op == :multiply || op == :divide
        shape = op == :multiply ? _multiply_result_shape(a.shape, b.shape; context=String(context)) :
                                 _broadcast_result_shape(a.shape, b.shape; context=String(context))
        return TypedPhysicalType(op == :multiply ? unit_multiply(a.unit, b.unit) : unit_divide(a.unit, b.unit), shape)
    elseif op in (:dot, :inner)
        length(a.shape.component_extents) == 1 && a.shape.component_extents == b.shape.component_extents ||
            throw(DimensionMismatch("$context dot requires vectors with the same component extent; got $(shape_label(a.shape)) and $(shape_label(b.shape))"))
        _require_spatial_match(a.shape, b.shape; context=String(context))
        return TypedPhysicalType(unit_multiply(a.unit, b.unit),
                                 FieldShape(; space=a.shape.space, location=a.shape.location, spatial=a.shape.spatial_extents))
    elseif op == :outer
        length(a.shape.component_extents) == 1 && length(b.shape.component_extents) == 1 ||
            throw(DimensionMismatch("$context outer requires two vector operands"))
        _require_spatial_match(a.shape, b.shape; context=String(context))
        return TypedPhysicalType(unit_multiply(a.unit, b.unit),
            FieldShape((a.shape.component_extents[1], b.shape.component_extents[1]);
                       space=a.shape.space, location=a.shape.location, spatial=a.shape.spatial_extents))
    elseif op == :matvec
        length(a.shape.component_extents) == 2 && length(b.shape.component_extents) == 1 ||
            throw(DimensionMismatch("$context matvec requires a rank-2 tensor and a vector; got $(shape_label(a.shape)) and $(shape_label(b.shape))"))
        a.shape.component_extents[2] == b.shape.component_extents[1] ||
            throw(DimensionMismatch("$context matvec inner extents differ: tensor $(a.shape.component_extents), vector $(b.shape.component_extents)"))
        _require_spatial_match(a.shape, b.shape; context=String(context))
        return TypedPhysicalType(unit_multiply(a.unit, b.unit),
            FieldShape((a.shape.component_extents[1],); space=a.shape.space,
                       location=a.shape.location, spatial=a.shape.spatial_extents))
    end
    throw(ArgumentError("$context uses unsupported typed primitive '$op'"))
end

function _scaled_payload(value, factor::Real)
    factor == 1 && return value
    value isa Real ? factor * value : factor .* value
end

function _dot_payload(a, b, shape::FieldShape)
    product = a .* b
    isempty(shape.spatial_extents) && return sum(product)
    dropdims(sum(product; dims=1); dims=1)
end

function _outer_payload(a, b, shape_a::FieldShape, shape_b::FieldShape)
    n, m = shape_a.component_extents[1], shape_b.component_extents[1]
    spatial = shape_a.spatial_extents
    left = reshape(a, (n, 1, spatial...))
    right = reshape(b, (1, m, spatial...))
    left .* right
end

function _component_payload(value, index::Int, shape::FieldShape)
    isempty(shape.spatial_extents) && return value[index]
    dropdims(selectdim(value, 1, index); dims=1)
end

function _sum_components_payload(value, shape::FieldShape)
    isempty(shape.spatial_extents) && return sum(value)
    dropdims(sum(value; dims=1); dims=1)
end

function _matvec_payload(matrix, vector, matrix_shape::FieldShape, vector_shape::FieldShape)
    m, n = matrix_shape.component_extents
    spatial = matrix_shape.spatial_extents
    expanded_vector = reshape(vector, (1, n, spatial...))
    product = matrix .* expanded_vector
    isempty(spatial) && return dropdims(sum(product; dims=2); dims=2)
    dropdims(sum(product; dims=2); dims=2)
end

"""
Evaluate one typed local AST primitive. Supported operations are `:add`,
`:subtract`, `:multiply` and `:divide` (pointwise, with global-scalar
broadcast); multiplication also supports a scalar field times a component
field at identical spatial locations. Also `:scale`, `:negate`, `:power`, `:dot`/`:inner`, `:outer`,
`:matvec`, `:component`, `:sum_components`, and explicit positive-volume
`:cell_integral`. For `:component`, `factor` is
the one-based vector component index; for `:scale` and `:multiply`, it is a
dimensionless numerical factor. `exponent` is used by `:power`.
"""
_positive_cell_measure(x::Real)=isfinite(x) && x>0

function _bounded_exp(x::Real)
    -50<=x<=50 || throw(DomainError(x,"exp input must lie in [-50, 50]"))
    exp(x)
end

function _positive_log(x::Real)
    isfinite(x) && x>0 || throw(DomainError(x,"log input must be finite and strictly positive"))
    log(x)
end

function typed_primitive(op::Symbol, args::AbstractVector{<:TypedPhysicalValue};
                         factor::Real=1.0, exponent=1, context="expression")
    isfinite(factor) || throw(ArgumentError("$context factor must be finite"))
    types = TypedPhysicalType[arg.type for arg in args]
    result_type = infer_primitive_type(op, types; exponent, factor, context)
    result = if op == :broadcast_to_vertices
        field, coordinates = args
        dim = coordinates.type.shape.component_extents[1]
        size(coordinates.value, 1) == dim || throw(DimensionMismatch("$context invalid vertex coordinates"))
        repeat(reshape(Float64.(vec(field.value)),dim,1),1,size(coordinates.value,2))
    elseif op == :translate_vertices
        coordinates, time, velocity = args
        dim = coordinates.type.shape.component_extents[1]
        size(coordinates.value, 1) == dim ||
            throw(DimensionMismatch("$context coordinate leading extent does not match its vector type"))
        delta_unit = unit_multiply(time.type.unit, velocity.type.unit)
        conversion = unit_conversion_factor(delta_unit, coordinates.type.unit)
        delta = reshape(Float64.(vec(velocity.value)), dim, 1) .*
                (Float64(time.value) * conversion)
        coordinates.value .+ delta
    elseif op == :scale
        _scaled_payload(args[1].value, factor)
    elseif op == :negate
        _scaled_payload(args[1].value, -1.0)
    elseif op == :absolute
        abs.(args[1].value)
    elseif op == :dimensionless_power
        v = args[1].value .* unit_conversion_factor(args[1].type.unit,SI_UNITY)
        v .^ factor
    elseif op == :exp
        _bounded_exp.(args[1].value)
    elseif op == :log
        _positive_log.(args[1].value)
    elseif op == :power
        p = Float64(_si_exponent(exponent))
        v = args[1].value
        v .^ p
    elseif op == :component
        isinteger(factor) || throw(ArgumentError("$context component index must be an integer; got $factor"))
        _component_payload(args[1].value, Int(factor), args[1].type.shape)
    elseif op == :sum_components
        _sum_components_payload(args[1].value, args[1].type.shape)
    elseif op == :cell_integral
        a,b=args
        all(_positive_cell_measure,b.value) || throw(ArgumentError("$context requires finite positive cell volumes"))
        sum(a.value .* b.value)
    elseif op in (:add, :subtract, :minimum, :maximum)
        a, b = args
        conversion = unit_conversion_factor(b.type.unit, a.type.unit)
        b_value = _scaled_payload(b.value, conversion)
        op == :add ? a.value .+ b_value : op == :subtract ? a.value .- b_value :
            op == :minimum ? min.(a.value, b_value) : max.(a.value, b_value)
    elseif op == :multiply || op == :divide
        a, b = args
        av, bv = a.value, b.value
        ashape, bshape = a.type.shape, b.type.shape
        if op == :multiply && ashape.location != :global && bshape.location != :global &&
           xor(isempty(ashape.component_extents), isempty(bshape.component_extents))
            if isempty(ashape.component_extents)
                av = reshape(av, (ntuple(_ -> 1, length(bshape.component_extents))..., ashape.spatial_extents...))
            else
                bv = reshape(bv, (ntuple(_ -> 1, length(ashape.component_extents))..., bshape.spatial_extents...))
            end
        end
        value = op == :multiply ? av .* bv : av ./ bv
        _scaled_payload(value, factor)
    elseif op in (:dot, :inner)
        _dot_payload(args[1].value, args[2].value, args[1].type.shape)
    elseif op == :outer
        _outer_payload(args[1].value, args[2].value, args[1].type.shape, args[2].type.shape)
    elseif op == :matvec
        _matvec_payload(args[1].value, args[2].value, args[1].type.shape, args[2].type.shape)
    else
        throw(ArgumentError("$context uses unsupported typed primitive '$op'"))
    end
    TypedPhysicalValue(result, result_type; context="$context result")
end

typed_primitive(op::Symbol, args::TypedPhysicalValue...; kwargs...) =
    typed_primitive(op, collect(args); kwargs...)

function convert_physical_value(value::TypedPhysicalValue, target::TypedPhysicalType; context="typed conversion")
    require_shape_compatible(value.type.shape, target.shape; context)
    unit_compatible(value.type.unit, target.unit) ||
        throw(ArgumentError("$context unit mismatch: source dimension $(value.type.unit.dimension), target dimension $(target.unit.dimension)"))
    converted = _scaled_payload(value.value, unit_conversion_factor(value.type.unit, target.unit))
    TypedPhysicalValue(converted, target; context)
end
