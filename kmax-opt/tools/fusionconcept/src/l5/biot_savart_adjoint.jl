# Current multiplies the softened free-space Green function used by the shared
# electromagnetic kernel. Each column in a spatial Jacobian is ∂B/∂xⱼ.
const BIOT_MU0 = FusionConceptStage01.Types.SI_VACUUM_PERMEABILITY_H_M
const BIOT_ZERO = (0.0, 0.0, 0.0)
const BIOT_AXES = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))

@inline biot_add(a, b) = (a[1]+b[1], a[2]+b[2], a[3]+b[3])
@inline biot_sub(a, b) = (a[1]-b[1], a[2]-b[2], a[3]-b[3])
@inline biot_scale(k, a) = (k*a[1], k*a[2], k*a[3])
@inline biot_dot(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
@inline biot_cross(a, b) = (a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])
@inline biot_column(X, j) = (X[1,j], X[2,j], X[3,j])

struct FieldSegment
    origin::Vec3
    axis::Vec3
    length::Float64
    radius::Float64
    radius_squared::Float64
    factor::Float64
    winding::Int
    start::Int
    stop::Int
end

struct PreparedField
    segments::Vector{FieldSegment}
    vertex_counts::Vector{Int}
    mu0::Float64
end

"""
Prepare closed piecewise-linear windings for repeated field queries. Each path
is a 3×N matrix or a sequence of N coordinate triples. A repeated terminal
vertex is an optional closure marker and has no independent cotangent.
"""
function prepare_field(paths::AbstractVector, currents, radii; mu0::Real=BIOT_MU0)
    length(paths) == length(currents) == length(radii) > 0 ||
        throw(DimensionMismatch("each winding needs a path, current and soft-core radius"))
    isfinite(mu0) && mu0 > 0 || throw(ArgumentError("permeability must be finite and positive"))
    segments = FieldSegment[]
    vertex_counts = Int[]
    for (winding, (path, current, radius)) in enumerate(zip(paths, currents, radii))
        X = path isa AbstractMatrix ? path : stack(path)
        size(X, 1) == 3 && size(X, 2) >= 3 ||
            throw(DimensionMismatch("paths need at least three 3D vertices"))
        all(isfinite, X) && isfinite(current) && isfinite(radius) && radius > 0 ||
            throw(ArgumentError("path and current must be finite and soft-core radius positive"))
        count = size(X, 2)
        biot_column(X, 1) == biot_column(X, count) && (count -= 1)
        count >= 3 || throw(ArgumentError("closed paths need at least three vertices"))
        push!(vertex_counts, size(X, 2))
        for start in 1:count
            stop = mod1(start+1, count)
            origin = biot_column(X, start)
            delta = biot_sub(biot_column(X, stop), origin)
            length_m = norm(delta)
            length_m > 0 || throw(ArgumentError("adjacent vertices must be distinct"))
            axis = delta ./ length_m
            push!(segments, FieldSegment(origin, axis, length_m, radius, radius^2,
                mu0*current/(4π), winding, start, stop))
        end
    end
    PreparedField(segments, vertex_counts, mu0)
end

prepare_field(windings; kwargs...) = prepare_field(getproperty.(windings, :vertices),
    getproperty.(windings, :current), getproperty.(windings, :wire_radius); kwargs...)

@inline function segment_coordinates(segment, point)
    relative = biot_sub(point, segment.origin)
    transverse = biot_cross(segment.axis, relative)
    p0 = biot_dot(segment.axis, relative)
    p1 = p0-segment.length
    s = biot_dot(transverse, transverse) + segment.radius_squared
    R0, R1 = sqrt(p0*p0+s), sqrt(p1*p1+s)
    (; relative, transverse, p0, p1, s, R0, R1)
end

# The same-sign formula avoids subtracting distant axial endpoint ratios.
@inline function segment_curl(p0, p1, s, R0, R1, length_m)
    p0*p1 <= 0 && return (p0/R0-p1/R1)/s
    product = R0*R1
    length_m*(R0+R1)/(product*(product+p0*p1+s))
end

@inline function segment_line(p0, p1, rho, radius_sum, length_m)
    ratio = length_m/radius_sum
    ratio < 0.5 ? 2atanh(ratio) : asinh(p0/rho)-asinh(p1/rho)
end

"""Evaluate B in tesla without computing the potential or derivatives."""
function magnetic_field(field::PreparedField, point::Vec3)
    bx=by=bz=0.0
    @inbounds @simd for index in eachindex(field.segments)
        segment=field.segments[index]
        relative=biot_sub(point,segment.origin)
        tx,ty,tz=biot_cross(segment.axis,relative)
        p0=biot_dot(segment.axis,relative)
        p1=p0-segment.length
        s=tx*tx+ty*ty+tz*tz+segment.radius_squared
        R0=@fastmath sqrt(p0*p0+s)
        R1=@fastmath sqrt(p1*p1+s)
        # Both forms are real on the softened segment. The same-sign
        # expression avoids loss of precision from distant endpoints.
        product=R0*R1
        curl=ifelse(p0*p1<=0,(p0/R0-p1/R1)/s,
            segment.length*(R0+R1)/(product*(product+p0*p1+s)))
        weight=segment.factor*curl
        bx+=weight*tx
        by+=weight*ty
        bz+=weight*tz
    end
    (bx,by,bz)
end

"""Evaluate the soft-core segment field B and vector potential A."""
function field_values(field::PreparedField, point::Vec3)
    B = A = BIOT_ZERO
    @inbounds for segment in field.segments
        # Use the reference evaluation order for the public B and A comparison.
        relative = biot_sub(point, segment.origin)
        transverse = biot_cross(segment.axis, relative)
        p0 = dot(segment.axis, relative)
        p1 = p0-segment.length
        rho = hypot(norm(transverse), segment.radius)
        R0, R1 = hypot(p0, rho), hypot(p1, rho)
        C = segment_curl(p0, p1, rho^2, R0, R1, segment.length)
        D = segment_line(p0, p1, rho, R0+R1, segment.length)
        B = biot_add(B, biot_scale(segment.factor*C, transverse))
        A = biot_add(A, biot_scale(segment.factor*D, segment.axis))
    end
    (; B, A)
end

function field_values(field::PreparedField, points::AbstractMatrix)
    size(points, 1) == 3 && all(isfinite, points) ||
        throw(ArgumentError("field queries need finite 3D points as columns"))
    B, A = zeros(3, size(points, 2)), zeros(3, size(points, 2))
    for j in axes(points, 2)
        point = Float64.(biot_column(points, j))
        values = field_values(field, point)
        B[:,j] .= values.B
        A[:,j] .= values.A
    end
    (; B, A)
end

# C(p,s,L) = ∫(z²+s)^(-3/2) dz with bounds p-L and p. These partials
# hold the other scalar arguments fixed. When the segment straddles the
# evaluation plane, the recurrence for I₅ = ∫(z²+s)^(-5/2) dz never subtracts
# two positive terms. Outside that span we differentiate the factored C.
@inline function curl_first(state, length_m, C)
    (; p0, p1, s, R0, R1) = state
    inv0, inv1 = inv(R0), inv(R1)
    product = R0*R1
    inverse_difference = length_m*(length_m-2p0)/(product*(R0+R1))
    inv0_squared, inv1_squared = inv0^2, inv1^2
    Cp = inverse_difference*(inv0_squared+inv0*inv1+inv1_squared)
    CL = inv1_squared*inv1
    if p0*p1 <= 0
        Cs = -(p0*inv0_squared*inv0-p1*CL+2C)/(2s)
    else
        d = product+p0*p1+s
        product_s = (inv0*R1+inv1*R0)/2
        log_s = (0.5-product_s)/product-(product_s+1)/d
        Cs = C*log_s
    end
    (; Cp, Cs, CL, inv0, inv1, inverse_difference)
end

@inline function curl_second(state, length_m, C, first)
    (; p0, p1, s, R0, R1) = state
    (; Cs, inv0, inv1, inverse_difference) = first
    inv0_squared, inv1_squared = inv0^2, inv1^2
    inv0_five, inv1_five = inv0_squared^2*inv0, inv1_squared^2*inv1
    inverse_five_difference = inverse_difference*(inv0_squared^2+inv1_squared^2+
        inv0_squared*inv1_squared+(inv0*inv1)*(inv0_squared+inv1_squared))
    Cpp = -3*(p0*inverse_five_difference+length_m*inv1_five)
    CpL = -3*p1*inv1_five
    Cps = -1.5*inverse_five_difference
    CsL = -1.5*inv1_five
    if p0*p1 <= 0
        Css = (3/(4s))*(p0*inv0_five-p1*inv1_five-(8/3)*Cs)
    else
        product = R0*R1
        d = product+p0*p1+s
        product_s = (inv0*R1+inv1*R0)/2
        product_ss = -(length_m*(p0+p1))^2/(4product^3)
        log_s = (0.5-product_s)/product-(product_s+1)/d
        log_ss = -product_s/(2product^2)-product_ss/product+(product_s/product)^2-
            product_ss/d+((product_s+1)/d)^2
        Css = C*(log_s^2+log_ss)
    end
    (; Cpp, CpL, Cps, CsL, Css)
end

@inline function curl_spatial_gradient(axis, transverse, Cp, Cs)
    s_gradient = biot_scale(2, biot_cross(transverse, axis))
    biot_add(biot_scale(Cp, axis), biot_scale(Cs, s_gradient))
end

"""Evaluate the field and its analytic spatial Jacobian, stored column-wise."""
function field_derivatives(field::PreparedField, point::Vec3)
    B = BIOT_ZERO
    J = (BIOT_ZERO, BIOT_ZERO, BIOT_ZERO)
    @inbounds for segment in field.segments
        state = segment_coordinates(segment, point)
        C = segment_curl(state.p0, state.p1, state.s, state.R0, state.R1, segment.length)
        first = curl_first(state, segment.length, C)
        transverse = state.transverse
        axis, factor = segment.axis, segment.factor
        gradient = curl_spatial_gradient(axis, transverse, first.Cp, first.Cs)
        B = biot_add(B, biot_scale(factor*C, transverse))
        previous = J
        J = ntuple(j -> biot_add(previous[j], biot_scale(factor,
            biot_add(biot_scale(C, biot_cross(axis, BIOT_AXES[j])),
                     biot_scale(gradient[j], transverse)))), Val(3))
    end
    (; B, J)
end

"""Allocate winding cotangents for repeated analytic field pullbacks."""
field_gradient_buffer(field::PreparedField) = (
    vertices=[zeros(3, count) for count in field.vertex_counts],
    currents=zeros(length(field.vertex_counts)),
    radii=zeros(length(field.vertex_counts)))

@inline function segment_pullback(segment, point, Bbar, Jbar, Abar)
    state = segment_coordinates(segment, point)
    (; relative, transverse, p0, p1, s, R0, R1) = state
    axis, factor, length_m = segment.axis, segment.factor, segment.length
    C = segment_curl(p0, p1, s, R0, R1, length_m)
    first = curl_first(state, length_m, C)
    (; Cp, Cs, CL, inv1, inverse_difference) = first
    projection = biot_dot(Bbar, transverse)
    factor_bar = C*projection
    Cbar = factor*projection
    tbar = biot_scale(factor*C, Bbar)
    axis_bar = BIOT_ZERO
    pbar = Lbar = sbar = 0.0

    if Jbar !== nothing
        # Jⱼ = factor(C (u × eⱼ) + T ∂ⱼC)
        gradient = curl_spatial_gradient(axis, transverse, Cp, Cs)
        gradient_bar = ntuple(j -> factor*biot_dot(Jbar[j], transverse), Val(3))
        for j in 1:3
            cross_column = biot_cross(axis, BIOT_AXES[j])
            cross_bar = biot_dot(Jbar[j], cross_column)
            factor_bar += C*cross_bar+gradient[j]*biot_dot(Jbar[j], transverse)
            Cbar += factor*cross_bar
            axis_bar = biot_add(axis_bar, biot_scale(factor*C, biot_cross(BIOT_AXES[j], Jbar[j])))
            tbar = biot_add(tbar, biot_scale(factor*gradient[j], Jbar[j]))
        end
        # ∇C = Cₚ u + 2 Cₛ(T × u)
        Cp_bar = biot_dot(gradient_bar, axis)
        Cs_bar = 2biot_dot(gradient_bar, biot_cross(transverse, axis))
        axis_bar = biot_add(axis_bar, biot_add(biot_scale(Cp, gradient_bar),
            biot_scale(2Cs, biot_cross(gradient_bar, transverse))))
        tbar = biot_add(tbar, biot_scale(2Cs, biot_cross(axis, gradient_bar)))
        second = curl_second(state, length_m, C, first)
        pbar = Cp_bar*second.Cpp + Cs_bar*second.Cps
        Lbar = Cp_bar*second.CpL + Cs_bar*second.CsL
        sbar = Cp_bar*second.Cps + Cs_bar*second.Css
    end

    if Abar !== nothing
        line = segment_line(p0, p1, sqrt(s), R0+R1, length_m)
        # A = factor D u, ∂ₛD = -C/2.
        projection = biot_dot(Abar, axis)
        factor_bar += line*projection
        line_bar = factor*projection
        axis_bar = biot_add(axis_bar, biot_scale(factor*line, Abar))
        pbar += line_bar*inverse_difference
        Lbar += line_bar*inv1
        sbar -= line_bar*C/2
    end

    pbar += Cbar*Cp
    Lbar += Cbar*CL
    sbar += Cbar*Cs
    tbar = biot_add(tbar, biot_scale(2sbar, transverse))
    rbar = biot_add(biot_scale(pbar, axis), biot_cross(tbar, axis))
    axis_bar = biot_add(axis_bar, biot_add(biot_scale(pbar, relative), biot_cross(relative, tbar)))
    # Project through normalization of the oriented segment displacement.
    delta_bar = biot_add(biot_scale(inv(length_m), biot_sub(axis_bar,
        biot_scale(biot_dot(axis, axis_bar), axis))), biot_scale(Lbar, axis))
    (; rbar, delta_bar, factor_bar, radius_bar=2segment.radius*sbar)
end

"""
Accumulate the VJP of the field outputs into winding coordinates, current and
radius. Return the point cotangent. Pass nothing for the winding buffer to
request only the point cotangent; omitted outputs have zero cotangents.
"""
function field_vjp!(buffer, field::PreparedField, point::Vec3, Bbar::Vec3;
        Jbar::Union{Nothing,NTuple{3,Vec3}}=nothing, Abar::Union{Nothing,Vec3}=nothing)
    point_bar = BIOT_ZERO
    @inbounds for segment in field.segments
        pullback = segment_pullback(segment, point, Bbar, Jbar, Abar)
        point_bar = biot_add(point_bar, pullback.rbar)
        if buffer !== nothing
            coil = segment.winding
            for k in 1:3
                buffer.vertices[coil][k,segment.start] -= pullback.rbar[k]+pullback.delta_bar[k]
                buffer.vertices[coil][k,segment.stop] += pullback.delta_bar[k]
            end
            buffer.currents[coil] += field.mu0*pullback.factor_bar/(4π)
            buffer.radii[coil] += pullback.radius_bar
        end
    end
    point_bar
end

field_vjp!(buffer, field::PreparedField, point::Vec3, Bbar::Vec3, Jbar) =
    field_vjp!(buffer, field, point, Bbar; Jbar)
