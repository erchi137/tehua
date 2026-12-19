# Coefficients, manufactured polygon, and certified geometry bounds.
struct Winding
    vertices::Matrix{Float64}
    current::Float64
    wire_radius::Float64

    function Winding(vertices::AbstractMatrix, current::Real, wire_radius::Real)
        size(vertices, 1) == 3 && size(vertices, 2) >= 3 ||
            throw(ArgumentError("expected a 3 × M closed path without a repeated endpoint"))
        all(isfinite, vertices) && isfinite(current) && isfinite(wire_radius) && wire_radius > 0 ||
            throw(ArgumentError("winding geometry and current must be finite, with positive wire radius"))
        new(Matrix{Float64}(vertices), Float64(current), Float64(wire_radius))
    end
end

struct FourierLayout
    order::Int
    segments::Int
    coil_count::Int
    coefficient_count::Int
    basis::Matrix{Float64}
    derivative_basis::NTuple{3,Matrix{Float64}}
end

function FourierLayout(order::Integer, segments::Integer, coil_count::Integer)
    order >= 3 && segments >= 2order + 1 && coil_count > 0 ||
        throw(ArgumentError("need order ≥ 3, at least 2order + 1 segments, and at least one winding"))
    count = 2order + 1
    basis = [geom_fourier_term(i, 2π * (j - 1) / segments, 0) for i in 1:count, j in 1:segments]
    samples = max(32, 4segments)
    derivatives = ntuple(3) do derivative
        [geom_fourier_term(i, 2π * (j - 0.5) / samples, derivative) for i in 1:count, j in 1:samples]
    end
    FourierLayout(order, segments, coil_count, count, basis, derivatives)
end

function geom_fourier_term(index, t, derivative)
    index == 1 && return derivative == 0 ? 1.0 : 0.0
    harmonic = index ÷ 2
    phase = harmonic * t + derivative * (π / 2)
    harmonic^derivative * (iseven(index) ? cos(phase) : sin(phase))
end

geom_block(layout::FourierLayout) = 3layout.coefficient_count + 2
geom_indices(layout::FourierLayout, c) = ((c - 1) * geom_block(layout) + 1):(c * geom_block(layout))

"""Pack XYZ coefficients ordered a₀, cos(t), sin(t), cos(2t), sin(2t), …, followed by I and rᵥ for each winding."""
function pack(layout::FourierLayout, coefficients::AbstractArray{<:Real,3},
        currents::AbstractVector, wire_radii::AbstractVector)
    size(coefficients) == (3, layout.coefficient_count, layout.coil_count) &&
        length(currents) == length(wire_radii) == layout.coil_count ||
        throw(DimensionMismatch("winding parameters do not match the Fourier layout"))
    parameters = Vector{Float64}(undef, layout.coil_count * geom_block(layout))
    for c in 1:layout.coil_count
        ids = geom_indices(layout, c)
        parameters[ids[1:end-2]] .= vec(@view coefficients[:, :, c])
        parameters[ids[end-1]] = currents[c]
        parameters[ids[end]] = wire_radii[c]
    end
    parameters
end

function geom_coefficients(layout, parameters, c)
    ids = geom_indices(layout, c)
    reshape(view(parameters, ids[1:end-2]), 3, layout.coefficient_count)
end

function windings(layout::FourierLayout, parameters::AbstractVector)
    length(parameters) == layout.coil_count * geom_block(layout) ||
        throw(DimensionMismatch("parameter vector does not match the Fourier layout"))
    map(1:layout.coil_count) do c
        ids = geom_indices(layout, c)
        coefficients = geom_coefficients(layout, parameters, c)
        Winding(coefficients * layout.basis, parameters[ids[end-1]], parameters[ids[end]])
    end
end

function winding_pullback(layout::FourierLayout, bar_vertices, bar_currents, bar_radii)
    length(bar_vertices) == length(bar_currents) == length(bar_radii) == layout.coil_count ||
        throw(DimensionMismatch("winding adjoints do not match the Fourier layout"))
    coefficients = cat((bar * transpose(layout.basis) for bar in bar_vertices)...; dims=3)
    pack(layout, coefficients, bar_currents, bar_radii)
end

@inline geom_add(a::Vec3, b::Vec3) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
@inline geom_sub(a::Vec3, b::Vec3) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
@inline geom_scale(a::Vec3, s) = (s * a[1], s * a[2], s * a[3])
@inline geom_dot(a::Vec3, b::Vec3) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
@inline geom_norm2(a::Vec3) = geom_dot(a, a)
@inline geom_norm(a::Vec3) = sqrt(geom_norm2(a))
@inline geom_cross(a::Vec3, b::Vec3) = (a[2]*b[3] - a[3]*b[2], a[3]*b[1] - a[1]*b[3], a[1]*b[2] - a[2]*b[1])
@inline geom_col(matrix, j)::Vec3 = (matrix[1, j], matrix[2, j], matrix[3, j])
@inline geom_zero() = (0.0, 0.0, 0.0)
@inline geom_point(a, b, u) = geom_add(a, geom_scale(geom_sub(b, a), u))
@inline function geom_increment!(matrix, j, bar::Vec3, weight)
    for k in 1:3
        matrix[k, j] += weight * bar[k]
    end
    nothing
end

abstract type ConfinementRegion end

struct CylinderRegion <: ConfinementRegion
    radius::Float64
    half_length::Float64

    function CylinderRegion(radius::Real, half_length::Real)
        all(isfinite, (radius, half_length)) && min(radius, half_length) > 0 ||
            throw(ArgumentError("cylinder radius and half length must be finite and positive"))
        new(radius, half_length)
    end
end

struct TorusRegion <: ConfinementRegion
    major_radius::Float64
    minor_radius::Float64

    function TorusRegion(major_radius::Real, minor_radius::Real)
        all(isfinite, (major_radius, minor_radius)) && major_radius > minor_radius > 0 ||
            throw(ArgumentError("torus needs finite radii with major radius greater than minor radius"))
        new(major_radius, minor_radius)
    end
end

"""Euclidean signed distance, negative inside the protected volume."""
@inline function signed_distance(region::CylinderRegion, p::Vec3)
    dr = hypot(p[1], p[2]) - region.radius
    dz = abs(p[3]) - region.half_length
    hypot(max(dr, 0.0), max(dz, 0.0)) + min(max(dr, dz), 0.0)
end

@inline function distance_gradient(region::CylinderRegion, p::Vec3)
    r = hypot(p[1], p[2])
    dr = r - region.radius
    dz = abs(p[3]) - region.half_length
    radial = r > 0 ? (p[1] / r, p[2] / r, 0.0) : geom_zero()
    vertical = (0.0, 0.0, sign(p[3]))
    if dr > 0 && dz > 0
        d = hypot(dr, dz)
        return geom_add(geom_scale(radial, dr / d), geom_scale(vertical, dz / d))
    end
    dr >= dz ? radial : vertical
end

@inline signed_distance(region::TorusRegion, p::Vec3) =
    hypot(hypot(p[1], p[2]) - region.major_radius, p[3]) - region.minor_radius

@inline function distance_gradient(region::TorusRegion, p::Vec3)
    r = hypot(p[1], p[2])
    dr = r - region.major_radius
    d = hypot(dr, p[3])
    d == 0 && return geom_zero()
    radial = r == 0 ? 0.0 : dr / (d * r)
    (radial * p[1], radial * p[2], p[3] / d)
end

function geom_segment_wall(region::CylinderRegion, a::Vec3, b::Vec3)
    # Signed distance to a convex body is convex. Minimize over the entire segment.
    lo, hi = 0.0, 1.0
    ratio = (sqrt(5.0) - 1) / 2
    left, right = hi - ratio, lo + ratio
    fleft = signed_distance(region, geom_point(a, b, left))
    fright = signed_distance(region, geom_point(a, b, right))
    for _ in 1:48
        if fleft <= fright
            hi, right, fright = right, left, fleft
            left = hi - ratio * (hi - lo)
            fleft = signed_distance(region, geom_point(a, b, left))
        else
            lo, left, fleft = left, right, fright
            right = lo + ratio * (hi - lo)
            fright = signed_distance(region, geom_point(a, b, right))
        end
    end
    u, distance = fleft <= fright ? (left, fleft) : (right, fright)
    for endpoint in (0.0, 1.0)
        d = signed_distance(region, geom_point(a, b, endpoint))
        d < distance && ((u, distance) = (endpoint, d))
    end
    # A 1-Lipschitz distance and the final bracket give an inward roundoff guard.
    delta = geom_sub(b, a)
    length_m = geom_norm(delta)
    scale = (hi - lo) + 16eps(Float64)
    grad = distance_gradient(region, geom_point(a, b, u))
    guard = length_m > 0 ? geom_scale(delta, scale / length_m) : geom_zero()
    distance - scale * length_m, geom_add(geom_scale(grad, 1 - u), guard),
        geom_sub(geom_scale(grad, u), guard)
end

@inline function geom_polynomial(coefficients, t)
    value = last(coefficients)
    for i in (length(coefficients)-1):-1:1
        value = muladd(value, t, coefficients[i])
    end
    value
end

# Isolate roots on monotonic intervals separated by roots of the derivative.
# Include stationary points within roundoff of zero to capture even roots.
function geom_unit_roots(coefficients::NTuple{N,Float64}) where {N}
    N == 1 && return Float64[]
    iszero(last(coefficients)) && return geom_unit_roots(Base.front(coefficients))
    if N == 2
        root = -first(coefficients) / last(coefficients)
        return 0 < root < 1 ? [root] : Float64[]
    end
    critical = geom_unit_roots(ntuple(i -> i * coefficients[i+1], N - 1))
    roots = Float64[]
    roundoff = 64eps(Float64) * sum(abs, coefficients)
    lo, fl = 0.0, first(coefficients)
    for hi in (critical..., 1.0)
        fh = geom_polynomial(coefficients, hi)
        abs(fh) <= roundoff && hi < 1 && push!(roots, hi)
        if !iszero(fl) && !iszero(fh) && signbit(fl) != signbit(fh)
            a, b = lo, hi
            for _ in 1:48
                mid = (a + b) / 2
                fm = geom_polynomial(coefficients, mid)
                if iszero(fm)
                    a = b = mid
                    break
                elseif signbit(fm) == signbit(fl)
                    a = mid
                else
                    b = mid
                end
            end
            push!(roots, (a + b) / 2)
        end
        lo, fl = hi, fh
    end
    sort!(roots)
end

function geom_segment_wall(region::TorusRegion, a::Vec3, b::Vec3)
    d = geom_sub(b, a)
    hh = d[1]^2 + d[2]^2
    hp = a[1]*d[1] + a[2]*d[2]
    pp = a[1]^2 + a[2]^2
    l0, l1 = geom_dot(a, d), geom_norm2(d)
    # The stationary equation is (a+u*d)⋅d = R*(hp+u*hh)/ρ(u).
    # Squaring gives a quartic. Evaluating extra stationary candidates is harmless.
    l00, l01, l11 = l0^2, 2l0*l1, l1^2
    r2 = region.major_radius^2
    polynomial = (pp*l00 - r2*hp^2, pp*l01 + 2hp*l00 - 2r2*hp*hh,
        pp*l11 + 2hp*l01 + hh*l00 - r2*hh^2, 2hp*l11 + hh*l01, hh*l11)
    axis_closest = iszero(hh) ? (iszero(l1) ? 0.0 : clamp(-l0/l1, 0.0, 1.0)) : clamp(-hp/hh, 0.0, 1.0)
    distance, best_u = signed_distance(region, a), 0.0
    for u in (1.0, axis_closest, geom_unit_roots(polynomial)...)
        candidate = signed_distance(region, geom_point(a, b, u))
        candidate < distance && ((distance, best_u) = (candidate, u))
    end
    grad = distance_gradient(region, geom_point(a, b, best_u))
    distance, geom_scale(grad, 1 - best_u), geom_scale(grad, best_u)
end

function geom_segment_wall(region, a::Vec3, b::Vec3)
    # Custom regions supply signed_distance and distance_gradient for a 1-Lipschitz
    # signed distance. Every point on the segment lies within half a sample spacing.
    intervals = 32
    u, distance = 0.0, signed_distance(region, a)
    for j in 1:intervals
        candidate = signed_distance(region, geom_point(a, b, j / intervals))
        candidate < distance && ((u, distance) = (j / intervals, candidate))
    end
    delta = geom_sub(b, a)
    length_m = geom_norm(delta)
    scale = inv(2intervals)
    grad = distance_gradient(region, geom_point(a, b, u))
    guard = length_m > 0 ? geom_scale(delta, scale / length_m) : geom_zero()
    distance - scale * length_m, geom_add(geom_scale(grad, 1 - u), guard),
        geom_sub(geom_scale(grad, u), guard)
end

function geom_segment_pair(a::Vec3, b::Vec3, c::Vec3, d::Vec3)
    leg, other, offset = geom_sub(b, a), geom_sub(d, c), geom_sub(a, c)
    len2, other2 = geom_norm2(leg), geom_norm2(other)
    project(p, edge, length2) = iszero(length2) ? 0.0 : clamp(geom_dot(p, edge) / length2, 0.0, 1.0)
    candidates = ((0.0, project(offset, other, other2)),
        (1.0, project(geom_add(offset, leg), other, other2)),
        (project(geom_scale(offset, -1.0), leg, len2), 0.0),
        (project(geom_sub(other, offset), leg, len2), 1.0))
    normal = geom_cross(leg, other)
    det = geom_norm2(normal)
    if det > 0
        u = geom_dot(geom_cross(other, offset), normal) / det
        v = geom_dot(geom_cross(leg, offset), normal) / det
        if 0 < u < 1 && 0 < v < 1
            best = geom_sub(geom_add(offset, geom_scale(leg, u)), geom_scale(other, v))
            return geom_norm2(best), u, v, best
        end
    end
    best2, best_u, best_v, best = Inf, 0.0, 0.0, geom_zero()
    for (u, v) in candidates
        separation = geom_sub(geom_add(offset, geom_scale(leg, u)), geom_scale(other, v))
        distance2 = geom_norm2(separation)
        distance2 < best2 && ((best2, best_u, best_v, best) = (distance2, u, v, separation))
    end
    best2, best_u, best_v, best
end

struct GeometryLimits{Region}
    region::Region
    clearance::Float64
    min_gap::Float64
    min_bend_radius::Float64
    max_total_length::Float64
    max_energy::Float64
    max_force::Float64
    max_peak_field_T::Float64
    max_stress_Pa::Float64
    support_section_m2::Union{Nothing,Float64}
end

"""Reusable subdivisions for certifying the continuous Fourier winding and its physical chords.

Each virtual grid subdivides the original Fourier sectors. The grids affect
clearance and separation certification only. Field and magnetic loads keep
the original discretization.
"""
struct GeometryCertificate
    order::Int
    segments::Int
    wall_basis::Matrix{Float64}
    pair_basis::Matrix{Float64}

    function GeometryCertificate(layout::FourierLayout; wall_subdivisions::Int=4, pair_subdivisions::Int=4)
        min(wall_subdivisions, pair_subdivisions) > 0 ||
            throw(ArgumentError("certificate subdivisions must be positive"))
        wall_basis = geom_certificate_basis(layout, wall_subdivisions)
        pair_basis = wall_subdivisions == pair_subdivisions ? wall_basis :
            geom_certificate_basis(layout, pair_subdivisions)
        new(layout.order, layout.segments, wall_basis, pair_basis)
    end
end

function geom_certificate_basis(layout, subdivisions)
    subdivisions == 1 && return layout.basis
    segments = Base.checked_mul(layout.segments, subdivisions)
    [geom_fourier_term(i, 2π * (j - 1) / segments, 0)
        for i in 1:layout.coefficient_count, j in 1:segments]
end

function GeometryLimits(region; clearance, min_gap, min_bend_radius, max_total_length, max_energy, max_force,
        max_peak_field_T=Inf, max_stress_Pa=Inf, support_section_m2=nothing)
    limits = (clearance, min_gap, min_bend_radius, max_total_length, max_energy, max_force)
    all(isfinite, limits) && min(clearance, min_gap) >= 0 &&
        min(min_bend_radius, max_total_length, max_energy, max_force) > 0 ||
        throw(ArgumentError("manufacturing limits must be finite and the maximum budgets and bend radius positive"))
    min(max_peak_field_T, max_stress_Pa) > 0 ||
        throw(ArgumentError("local peak field and stress limits must be positive"))
    support = support_section_m2 === nothing ? nothing : Float64(support_section_m2)
    if support !== nothing
        isfinite(support) && support > 0 || throw(ArgumentError("support section must be finite and positive"))
    elseif isfinite(max_stress_Pa)
        throw(ArgumentError("a finite winding stress limit requires a declared support section in square metres"))
    end
    GeometryLimits(region, Float64.(limits)..., Float64(max_peak_field_T), Float64(max_stress_Pa), support)
end

GeometryLimits(region, clearance, min_gap, min_bend_radius, max_total_length, max_energy, max_force) =
    GeometryLimits(region; clearance, min_gap, min_bend_radius, max_total_length, max_energy, max_force)

# Smooth upper bound on the norm keeps the derivatives well-defined for an absent harmonic.
@inline geom_upper_norm(p) = sqrt(geom_norm2(p) + 1e-24)
function geom_harmonic_bound(coefficients, derivative)
    sum(i -> (i ÷ 2)^derivative * geom_upper_norm(geom_col(coefficients, i)), 2:size(coefficients, 2))
end

function geom_harmonic_pullback!(bar_coefficients, coefficients, derivative, bar_bound)
    for i in 2:size(coefficients, 2)
        p = geom_col(coefficients, i)
        geom_increment!(bar_coefficients, i, p, bar_bound * (i ÷ 2)^derivative / geom_upper_norm(p))
    end
    nothing
end

@inline function geom_curve_sample(v, a, j, jerk_bound, snap_bound, h)
    nv, na, nj = geom_upper_norm(v), geom_upper_norm(a), geom_upper_norm(j)
    va = geom_dot(v, a)
    nva = sqrt(va^2 + 1e-24)
    vcap = nv + h * na + h^2/2 * jerk_bound
    acap = na + h * nj + h^2/2 * snap_bound
    jcap = nj + h * snap_bound
    speed_quad = acap^2 + vcap * jcap
    speed_floor2 = geom_norm2(v) - 2h*nva - h^2*speed_quad
    speed_mean2 = geom_norm2(v) + h^2/3*speed_quad
    bend0, bend1 = geom_cross(v, a), geom_cross(v, j)
    bend_cap = geom_upper_norm(bend0) + h*geom_upper_norm(bend1) +
        h^2/2*(acap*jcap + vcap*snap_bound)
    length_cap = 2h*sqrt(speed_mean2)
    curvature_cap = speed_floor2 > 0 ? bend_cap / (speed_floor2 * sqrt(speed_floor2)) : Inf
    (; nv, na, nj, va, nva, vcap, acap, jcap, speed_floor2, speed_mean2, bend0, bend1, bend_cap,
       length_cap, curvature_cap)
end

@inline function geom_curve_sample_gradient(v, a, j, snap_bound, h, sample, length_bar, curvature_bar)
    speed_mean2_bar = length_bar * h / sqrt(sample.speed_mean2)
    bend_bar = iszero(curvature_bar) ? 0.0 : curvature_bar / sample.speed_floor2^1.5
    speed_floor2_bar = iszero(curvature_bar) ? 0.0 :
        -1.5 * bend_bar * sample.bend_cap / sample.speed_floor2
    speed_quad_bar = h^2 * (speed_mean2_bar/3 - speed_floor2_bar)
    vcap_bar = speed_quad_bar * sample.jcap + bend_bar * h^2/2 * snap_bound
    acap_bar = 2speed_quad_bar * sample.acap + bend_bar * h^2/2 * sample.jcap
    jcap_bar = speed_quad_bar * sample.vcap + bend_bar * h^2/2 * sample.acap
    va_bar = -2h * speed_floor2_bar * sample.va / sample.nva
    bend0_bar = geom_scale(sample.bend0, bend_bar / geom_upper_norm(sample.bend0))
    bend1_bar = geom_scale(sample.bend1, h * bend_bar / geom_upper_norm(sample.bend1))
    v_bar = geom_add(geom_scale(v, 2(speed_mean2_bar + speed_floor2_bar) + vcap_bar/sample.nv),
        geom_add(geom_scale(a, va_bar), geom_add(geom_cross(a, bend0_bar), geom_cross(j, bend1_bar))))
    a_bar = geom_add(geom_scale(a, (acap_bar + h*vcap_bar) / sample.na),
        geom_add(geom_scale(v, va_bar), geom_cross(bend0_bar, v)))
    j_bar = geom_add(geom_scale(j, (jcap_bar + h*acap_bar) / sample.nj), geom_cross(bend1_bar, v))
    jerk_bar = h^2/2 * vcap_bar
    snap_bar = h * jcap_bar + h^2/2 * (acap_bar + bend_bar*sample.vcap)
    v_bar, a_bar, j_bar, jerk_bar, snap_bar
end

function geom_accumulate_curve_sample!(bar_coefficients, coefficients, derivative_basis, i, derivative)
    for k in axes(coefficients, 2)
        for order in 1:3
            geom_increment!(bar_coefficients, k, derivative[order], derivative_basis[order][k, i])
        end
    end
    nothing
end

function geom_curve_bounds(layout, parameters, gradients)
    # Taylor bounds on v′′ and (v×v′)′′ certify curvature between samples.
    # The same speed bound integrated over each symmetric interval gives an
    # upper bound on full Fourier arc length by Cauchy–Schwarz.
    basis = layout.derivative_basis
    sample_count = size(first(basis), 2)
    h = π / sample_count
    length_gradient = gradients ? zeros(length(parameters)) : nothing
    curvature_gradient = gradients ? zeros(length(parameters)) : nothing
    sagittas = zeros(layout.coil_count)
    total_length, max_curvature = 0.0, -Inf
    for c in 1:layout.coil_count
        coefficients = geom_coefficients(layout, parameters, c)
        positions = map(matrix -> coefficients * matrix, basis)
        jerk_bound = geom_harmonic_bound(coefficients, 3)
        snap_bound = geom_harmonic_bound(coefficients, 4)
        # Linear interpolation error is bounded by h_segment² max ||r″|| / 8.
        sagittas[c] = (π / layout.segments)^2/2 * geom_harmonic_bound(coefficients, 2)
        coil_curvature, best_i = -Inf, 0
        ids = geom_indices(layout, c)[1:end-2]
        length_coefficients = gradients ? reshape(view(length_gradient, ids), 3, layout.coefficient_count) : nothing
        jerk_bar, snap_bar = 0.0, 0.0
        for i in 1:sample_count
            v, a, j = map(matrix -> geom_col(matrix, i), positions)
            sample = geom_curve_sample(v, a, j, jerk_bound, snap_bound, h)
            total_length += sample.length_cap
            sample.curvature_cap > coil_curvature && ((coil_curvature, best_i) = (sample.curvature_cap, i))
            if gradients
                derivative = geom_curve_sample_gradient(v, a, j, snap_bound, h, sample, 1.0, 0.0)
                geom_accumulate_curve_sample!(length_coefficients, coefficients, basis, i, derivative)
                jerk_bar += derivative[4]
                snap_bar += derivative[5]
            end
        end
        if gradients
            geom_harmonic_pullback!(length_coefficients, coefficients, 3, jerk_bar)
            geom_harmonic_pullback!(length_coefficients, coefficients, 4, snap_bar)
        end
        if coil_curvature > max_curvature
            max_curvature = coil_curvature
            if gradients
                fill!(curvature_gradient, 0.0)
                if isfinite(max_curvature)
                    curvature_coefficients = reshape(view(curvature_gradient, ids), 3, layout.coefficient_count)
                    v, a, j = map(matrix -> geom_col(matrix, best_i), positions)
                    sample = geom_curve_sample(v, a, j, jerk_bound, snap_bound, h)
                    derivative = geom_curve_sample_gradient(v, a, j, snap_bound, h, sample, 0.0, 1.0)
                    geom_accumulate_curve_sample!(curvature_coefficients, coefficients, basis, best_i, derivative)
                    geom_harmonic_pullback!(curvature_coefficients, coefficients, 3, derivative[4])
                    geom_harmonic_pullback!(curvature_coefficients, coefficients, 4, derivative[5])
                end
            end
        end
    end
    (; total_length, max_curvature, sagittas, length_gradient, curvature_gradient)
end

function geom_tube_bounds(coils, region, sagittas)
    wall_clearance, winding_separation = Inf, Inf
    wall = (0, 0, 0, geom_zero(), geom_zero())
    pair = (0, 0, 0, 0, 0, 0, 0.0, 0.0, geom_zero())
    for i in eachindex(coils)
        winding = coils[i]
        vertices = winding.vertices
        size_i = size(vertices, 2)
        tube_i = winding.wire_radius + sagittas[i]
        for k in 1:size_i
            knext = mod1(k + 1, size_i)
            a, b = geom_col(vertices, k), geom_col(vertices, knext)
            distance, bar_a, bar_b = geom_segment_wall(region, a, b)
            clearance = distance - tube_i
            if clearance < wall_clearance
                wall_clearance = clearance
                wall = (i, k, knext, bar_a, bar_b)
            end
            for j in i:lastindex(coils)
                other = coils[j]
                size_j = size(other.vertices, 2)
                tube_j = other.wire_radius + sagittas[j]
                for l in (j == i ? k + 2 : 1):size_j
                    lnext = mod1(l + 1, size_j)
                    i == j && lnext == k && continue
                    c, d = geom_col(other.vertices, l), geom_col(other.vertices, lnext)
                    separation2, u, v, offset = geom_segment_pair(a, b, c, d)
                    separation = sqrt(separation2) - tube_i - tube_j
                    if separation < winding_separation
                        winding_separation = separation
                        direction = separation2 > 0 ? geom_scale(offset, inv(sqrt(separation2))) : geom_zero()
                        pair = (i, k, knext, j, l, lnext, u, v, direction)
                    end
                end
            end
        end
    end
    (; wall_clearance, winding_separation, wall, pair)
end

function geom_add_sagitta!(parameter_gradient, layout, parameters, i, segments=layout.segments)
    ids = geom_indices(layout, i)[1:end-2]
    coefficients = geom_coefficients(layout, parameters, i)
    bar_coefficients = reshape(view(parameter_gradient, ids), 3, layout.coefficient_count)
    geom_harmonic_pullback!(bar_coefficients, coefficients, 2, -(π / segments)^2/2)
end

function geom_tube_pullback(layout, parameters, coils, tube)
    bar_vertices = [zeros(size(w.vertices)) for w in coils]
    bar_currents = zeros(layout.coil_count)
    bar_radii = zeros(layout.coil_count)
    i, k, knext, bar_a, bar_b = tube.wall
    geom_increment!(bar_vertices[i], k, bar_a, 1.0)
    geom_increment!(bar_vertices[i], knext, bar_b, 1.0)
    bar_radii[i] -= 1.0
    wall_gradient = winding_pullback(layout, bar_vertices, bar_currents, bar_radii)
    geom_add_sagitta!(wall_gradient, layout, parameters, i)
    foreach(bar -> fill!(bar, 0.0), bar_vertices)
    fill!(bar_radii, 0.0)
    i, k, knext, j, l, lnext, u, v, direction = tube.pair
    geom_increment!(bar_vertices[i], k, direction, 1 - u)
    geom_increment!(bar_vertices[i], knext, direction, u)
    geom_increment!(bar_vertices[j], l, direction, -(1 - v))
    geom_increment!(bar_vertices[j], lnext, direction, -v)
    bar_radii[i] -= 1.0
    bar_radii[j] -= 1.0
    separation_gradient = winding_pullback(layout, bar_vertices, bar_currents, bar_radii)
    geom_add_sagitta!(separation_gradient, layout, parameters, i)
    geom_add_sagitta!(separation_gradient, layout, parameters, j)
    wall_gradient, separation_gradient
end

const GEOM_CERTIFICATE_ROUNDOFF_M = 1e-12

function geom_certified_wall_row(layout, parameters, positions, basis, radii, region, sagitta; gradients)
    segments = size(basis, 2)
    lower_m = Inf
    witness = nothing
    for c in eachindex(positions)
        error = sagitta === nothing ? 0.0 : sagitta[c]
        for edge in 1:segments
            next = mod1(edge + 1, segments)
            a, b = geom_col(positions[c], edge), geom_col(positions[c], next)
            distance, bar_a, bar_b = geom_segment_wall(region, a, b)
            clearance = distance - radii[c] - error - GEOM_CERTIFICATE_ROUNDOFF_M
            if clearance < lower_m
                lower_m = clearance
                witness = (; c, edge, next, bar_a, bar_b, sagitta=error, distance)
            end
        end
    end
    gradient = nothing
    if gradients
        gradient = zeros(length(parameters))
        if witness !== nothing
            (; c, edge, next, bar_a, bar_b) = witness
            block = geom_coefficients(layout, gradient, c)
            for i in axes(basis, 1)
                geom_increment!(block, i, bar_a, basis[i, edge])
                geom_increment!(block, i, bar_b, basis[i, next])
            end
            gradient[last(geom_indices(layout, c))] = -1.0
            sagitta === nothing || geom_add_sagitta!(gradient, layout, parameters, c, segments)
        end
    end
    (; lower_m, gradient, witness)
end

@inline function geom_pair_witness(first, second, i, j, a, ahead, b, bhead)
    value, p, q, offset = geom_segment_pair(geom_col(first, a), geom_col(first, ahead),
        geom_col(second, b), geom_col(second, bhead))
    (; i, j, a, ahead, b, bhead, p, q, offset, distance=sqrt(value))
end

function geom_certified_pair_gradient(layout, parameters, basis, witness, continuous)
    g = zeros(length(parameters))
    witness === nothing && return g
    (; i, j, a, ahead, b, bhead, p, q, offset, distance) = witness
    direction = distance > 0 ? geom_scale(offset, inv(distance)) : geom_zero()
    first_gradient = geom_coefficients(layout, g, i)
    second_gradient = geom_coefficients(layout, g, j)
    for k in axes(basis, 1)
        geom_increment!(first_gradient, k, direction, (1 - p)*basis[k, a] + p*basis[k, ahead])
        geom_increment!(second_gradient, k, direction, -((1 - q)*basis[k, b] + q*basis[k, bhead]))
    end
    g[last(geom_indices(layout, i))] -= 1.0
    g[last(geom_indices(layout, j))] -= 1.0
    if continuous
        geom_add_sagitta!(g, layout, parameters, i, size(basis, 2))
        geom_add_sagitta!(g, layout, parameters, j, size(basis, 2))
    end
    g
end

function geom_certified_pairs(layout, parameters, coarse, fine, fine_basis, radii, sigma; gradients)
    segments = layout.segments
    fine_segments = size(fine_basis, 2)
    stride = fine_segments ÷ segments
    eta = sigma ./ stride^2
    best_chord, best_curve = Inf, Inf
    chord_witness, fine_witness = nothing, nothing
    pruned, searched = 0, 0
    for i in eachindex(coarse), j in i:lastindex(coarse), a in 1:segments
        ahead = mod1(a + 1, segments)
        for b in (i == j ? a + 2 : 1):segments
            bhead = mod1(b + 1, segments)
            # Suppress shared endpoint sectors. The same original sector pairs
            # are tested at every virtual resolution, including self separation.
            i == j && bhead == a && continue
            radius = radii[i] + radii[j]
            chord = geom_pair_witness(coarse[i], coarse[j], i, j, a, ahead, b, bhead)
            gap = chord.distance - radius - GEOM_CERTIFICATE_ROUNDOFF_M
            if gap < best_chord
                best_chord, chord_witness = gap, chord
            end
            # A coarse interpolation bound already certifies that this pair
            # cannot lower the global certificate established so far.
            if gap - sigma[i] - sigma[j] >= best_curve
                pruned += 1
                continue
            end
            searched += 1
            for a_fine in stride*(a - 1)+1:stride*a, b_fine in stride*(b - 1)+1:stride*b
                a_next = mod1(a_fine + 1, fine_segments)
                b_next = mod1(b_fine + 1, fine_segments)
                curve = geom_pair_witness(fine[i], fine[j], i, j, a_fine, a_next, b_fine, b_next)
                lower = curve.distance - radius - eta[i] - eta[j] - GEOM_CERTIFICATE_ROUNDOFF_M
                if lower < best_curve
                    best_curve, fine_witness = lower, curve
                end
            end
        end
    end
    chord_active = best_chord <= best_curve
    active = chord_active ? :chords : :continuous
    gradient = gradients ? geom_certified_pair_gradient(layout, parameters,
        chord_active ? layout.basis : fine_basis, chord_active ? chord_witness : fine_witness, !chord_active) : nothing
    (; lower_m=min(best_chord, best_curve), best_chord, best_curve, active, gradient,
        chord_witness, fine_witness, pruned, searched)
end

function geom_certified_tube(layout, parameters, coils, region, sagittas, certificate; gradients)
    coarse = [w.vertices for w in coils]
    radii = [w.wire_radius for w in coils]
    wall_basis, pair_basis = certificate.wall_basis, certificate.pair_basis
    wall_fine = wall_basis === layout.basis ? coarse :
        [geom_coefficients(layout, parameters, c)*wall_basis for c in eachindex(coils)]
    pair_fine = pair_basis === wall_basis ? wall_fine : pair_basis === layout.basis ? coarse :
        [geom_coefficients(layout, parameters, c)*pair_basis for c in eachindex(coils)]
    wall_stride = size(wall_basis, 2) ÷ layout.segments
    chord = geom_certified_wall_row(layout, parameters, coarse, layout.basis, radii, region, nothing; gradients)
    smooth = geom_certified_wall_row(layout, parameters, wall_fine, wall_basis, radii, region,
        sagittas ./ wall_stride^2; gradients)
    active = chord.lower_m <= smooth.lower_m ? chord : smooth
    wall = (; active.lower_m, active.gradient, chord, smooth)
    pair = geom_certified_pairs(layout, parameters, coarse, pair_fine, pair_basis, radii, sagittas; gradients)
    (; wall, pair)
end

"""Manufacturing margins and analytic Jacobian (margin rows, packed parameter columns).

Clearance and pair separation include conductor radius and a Fourier-to-chord
interpolation bound. The curvature and length metrics are upper bounds. At
equal active distances or maxima the Jacobian follows a selected active branch.
An optional `GeometryCertificate` evaluates both the physical chords and
the continuous Fourier path with independently refined clearance and separation
grids. It also returns their active bounds and witnesses.
"""
function manufacture(layout::FourierLayout, parameters, limits::GeometryLimits; gradients=true,
        certificate::Union{Nothing,GeometryCertificate}=nothing)
    if certificate !== nothing
        (certificate.order, certificate.segments) == (layout.order, layout.segments) ||
            throw(ArgumentError("geometry certificate must match the Fourier order and physical segment count"))
    end
    coils = windings(layout, parameters)
    curve = geom_curve_bounds(layout, parameters, gradients)
    proof = certificate === nothing ? nothing :
        geom_certified_tube(layout, parameters, coils, limits.region, curve.sagittas, certificate; gradients)
    tube = proof === nothing ? geom_tube_bounds(coils, limits.region, curve.sagittas) :
        (; wall_clearance=proof.wall.lower_m, winding_separation=proof.pair.lower_m)
    magnetic = geom_magnetic(coils; gradients)
    wall_scale = max(0.1, limits.clearance)
    gap_scale = max(0.1, limits.min_gap)
    names = ["wall_clearance", "winding_separation", "curvature", "length", "energy", "force"]
    margins = [(tube.wall_clearance - limits.clearance) / wall_scale,
        (tube.winding_separation - limits.min_gap) / gap_scale,
        1 - curve.max_curvature * limits.min_bend_radius, 1 - curve.total_length / limits.max_total_length,
        1 - magnetic.energy / limits.max_energy, 1 - magnetic.force / limits.max_force]
    jacobian = nothing
    if gradients
        wall_gradient, separation_gradient = proof === nothing ? geom_tube_pullback(layout, parameters, coils, tube) :
            (proof.wall.gradient, proof.pair.gradient)
        energy_gradient = winding_pullback(layout, magnetic.energy_vertices, magnetic.energy_currents, magnetic.energy_radii)
        force_gradient = winding_pullback(layout, magnetic.force_vertices, magnetic.force_currents, magnetic.force_radii)
        jacobian = permutedims(hcat(wall_gradient / wall_scale, separation_gradient / gap_scale,
            -limits.min_bend_radius * curve.curvature_gradient, -curve.length_gradient / limits.max_total_length,
            -energy_gradient / limits.max_energy, -force_gradient / limits.max_force))
    end
    metrics = (; tube.wall_clearance, tube.winding_separation, curve.max_curvature, curve.total_length,
        magnetic.energy, magnetic.force, magnetic.forces, curve.sagittas)
    field_limited = isfinite(limits.max_peak_field_T)
    stress_limited = isfinite(limits.max_stress_Pa)
    if field_limited || stress_limited
        loads = geom_winding_loads(coils; support_section_m2=stress_limited ? limits.support_section_m2 : nothing,
            peak_gradient=gradients && field_limited, stress_gradient=gradients && stress_limited)
        metrics = (; metrics..., loads.peak_winding_field_T)
        if field_limited
            push!(names, "peak_winding_field")
            push!(margins, 1 - loads.peak_winding_field_T / limits.max_peak_field_T)
            if gradients
                bar = loads.field_bar
                pullback = winding_pullback(layout, bar.vertices, bar.currents, bar.radii)
                jacobian = vcat(jacobian, permutedims(-pullback / limits.max_peak_field_T))
            end
        end
        if stress_limited
            push!(names, "winding_stress")
            push!(margins, 1 - loads.winding_stress_Pa / limits.max_stress_Pa)
            metrics = (; metrics..., loads.winding_stress_Pa)
            if gradients
                bar = loads.stress_bar
                pullback = winding_pullback(layout, bar.vertices, bar.currents, bar.radii)
                jacobian = vcat(jacobian, permutedims(-pullback / limits.max_stress_Pa))
            end
        end
    end
    feasible = all(isfinite, margins) && margins[1] > 0 && margins[2] > 0 && all(>=(0), @view margins[3:end])
    result = (; names, margins, jacobian, metrics, feasible)
    proof === nothing ? result : (; result..., certificate=proof)
end

const GEOM_ENERGY_MU0_OVER_4PI = 1.0e-7

@inline geom_energy_mul(k::Float64, a::Vec3) = geom_scale(a, k)

struct GeomEnergySegment
    coil::Int
    first::Int
    last::Int
    start::Vec3
    displacement::Vec3
    length::Float64
    direction::Vec3
end

function geom_energy_segments(windings::Vector{Winding})
    segments = GeomEnergySegment[]
    sizehint!(segments, sum(winding -> size(winding.vertices, 2), windings))
    for (coil, winding) in enumerate(windings)
        vertices = winding.vertices
        for first in axes(vertices, 2)
            last = mod1(first + 1, size(vertices, 2))
            start = (vertices[1,first], vertices[2,first], vertices[3,first])
            finish = (vertices[1,last], vertices[2,last], vertices[3,last])
            displacement = geom_sub(finish, start)
            length = geom_norm(displacement)
            length > 0 || throw(DomainError(length, "winding energy requires nondegenerate segments"))
            direction = geom_energy_mul(inv(length), displacement)
            push!(segments, GeomEnergySegment(coil, first, last, start, displacement, length, direction))
        end
    end
    segments
end

@inline function geom_energy_add_endpoints!(vertices, segment::GeomEnergySegment,
        start_bar::Vec3, displacement_bar::Vec3, scale::Float64)
    gradient = vertices[segment.coil]
    @inbounds for component in 1:3
        gradient[component, segment.first] += scale*(start_bar[component] - displacement_bar[component])
        gradient[component, segment.last] += scale*displacement_bar[component]
    end
end

@inline function geom_energy_accumulate_pair!(gradient, first, second, windings, pair)
    left, right = windings[first.coil], windings[second.coil]
    scale = GEOM_ENERGY_MU0_OVER_4PI*left.current*right.current
    geom_energy_add_endpoints!(gradient.vertices, first, pair.start_first, pair.disp_first, scale)
    geom_energy_add_endpoints!(gradient.vertices, second, geom_energy_mul(-1.0, pair.start_first),
        pair.disp_second, scale)
    gradient.currents[first.coil] += GEOM_ENERGY_MU0_OVER_4PI*right.current*pair.value
    gradient.currents[second.coil] += GEOM_ENERGY_MU0_OVER_4PI*left.current*pair.value
    gradient.radii[first.coil] += scale*2left.wire_radius*pair.core2_bar
    gradient.radii[second.coil] += scale*2right.wire_radius*pair.core2_bar
end

function geom_energy_new_gradient(windings)
    (; vertices=[zeros(size(winding.vertices)) for winding in windings],
        currents=zeros(length(windings)), radii=zeros(length(windings)))
end

"""
Regularized Neumann energy and maximum net Lorentz load on a winding.

The reciprocal smoothing length for a pair is √(rw₁²+rw₂²). Off-diagonal
segment integrals use closed-form parallelogram flux and solid angle, with
analytic endpoint moments for parallel segments.
At fixed currents, the load is the rigid translation derivative of this same
coenergy. Internal segment forces cancel in that derivative, so this metric
measures net winding load. Local stresses require the engineering audit.
"""
function geom_magnetic(windings::Vector{Winding}; gradients::Bool=true)
    segments = geom_energy_segments(windings)
    energy_gradient = gradients ? geom_energy_new_gradient(windings) : nothing
    force_gradient = gradients ? geom_energy_new_gradient(windings) : nothing
    forces = fill(geom_zero(), length(windings))
    energy = 0.0
    for (index, first) in enumerate(segments)
        left = windings[first.coil]
        core = sqrt(2.0)*left.wire_radius
        distance = hypot(first.length, core)
        axial_integral = asinh(first.length/core)
        # The one-half diagonal factor is included in this closed form.
        self = first.length*axial_integral - first.length^2/(distance + core)
        energy += GEOM_ENERGY_MU0_OVER_4PI*left.current^2*self
        if gradients
            scale = GEOM_ENERGY_MU0_OVER_4PI*left.current^2
            geom_energy_add_endpoints!(energy_gradient.vertices, first, geom_zero(),
                geom_energy_mul(axial_integral, first.direction), scale)
            energy_gradient.currents[first.coil] += 2GEOM_ENERGY_MU0_OVER_4PI*left.current*self
            energy_gradient.radii[first.coil] -= scale*first.length^2/(left.wire_radius*(distance + core))
        end
        for other in index+1:length(segments)
            second = segments[other]
            right = windings[second.coil]
            core2 = left.wire_radius^2 + right.wire_radius^2
            between_coils = first.coil != second.coil
            coefficient = GEOM_ENERGY_MU0_OVER_4PI*left.current*right.current
            relative = geom_sub(first.start, second.start)
            pair_value, spatial = ExactMutual.exact_value_force(relative,
                first.displacement, second.displacement, core2)
            energy += coefficient*pair_value
            if between_coils
                load = geom_energy_mul(coefficient, spatial)
                forces[first.coil] = geom_add(forces[first.coil], load)
                forces[second.coil] = geom_sub(forces[second.coil], load)
            end
            if gradients
                pair = ExactMutual.exact_pair(relative, first.displacement, second.displacement,
                    core2, 1.0, geom_zero())
                geom_energy_accumulate_pair!(energy_gradient, first, second, windings, pair)
            end
        end
    end
    force, active = findmax(geom_norm, forces)
    if gradients && force > 0
        direction = geom_energy_mul(inv(force), forces[active])
        for (index, first) in enumerate(segments)
            for other in index+1:length(segments)
                second = segments[other]
                first.coil == second.coil && continue
                (first.coil == active || second.coil == active) || continue
                core2 = windings[first.coil].wire_radius^2 + windings[second.coil].wire_radius^2
                beta = first.coil == active ? direction : geom_energy_mul(-1.0, direction)
                pair = ExactMutual.exact_pair(geom_sub(first.start, second.start), first.displacement,
                    second.displacement, core2, 0.0, beta)
                geom_energy_accumulate_pair!(force_gradient, first, second, windings, pair)
            end
        end
    end
    (; energy, force, forces,
        energy_vertices=gradients ? energy_gradient.vertices : nothing,
        energy_currents=gradients ? energy_gradient.currents : nothing,
        energy_radii=gradients ? energy_gradient.radii : nothing,
        force_vertices=gradients ? force_gradient.vertices : nothing,
        force_currents=gradients ? force_gradient.currents : nothing,
        force_radii=gradients ? force_gradient.radii : nothing)
end
