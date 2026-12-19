module ExactMutual

# A fixed-size differential evaluates the explicit endpoint formulas. For a
# force pullback it differentiates the closed-form translation derivative,
# yielding the mixed partials with respect to winding shape and softness.
struct Jet{T,N}
    value::T
    partial::NTuple{N,T}
end

@inline function jet(value::T, coordinate, ::Val{N}) where {T,N}
    z = zero(value)
    Jet{T,N}(value, ntuple(i -> i == coordinate ? one(value) : z, Val(N)))
end

@inline function Base.:+(a::Jet{T,N}, b::Jet{T,N}) where {T,N}
    p = ntuple(i -> a.partial[i] + b.partial[i], Val(N))
    Jet{T,N}(a.value + b.value, p)
end

@inline function Base.:-(a::Jet{T,N}) where {T,N}
    p = ntuple(i -> -a.partial[i], Val(N))
    Jet{T,N}(-a.value, p)
end

@inline Base.:-(a::Jet, b::Jet) = a + (-b)

@inline function Base.:*(a::Jet{T,N}, b::Jet{T,N}) where {T,N}
    x, y = a.value, b.value
    p = ntuple(i -> y * a.partial[i] + x * b.partial[i], Val(N))
    Jet{T,N}(x*y, p)
end

@inline Base.:+(a::Jet{T,N}, b::Real) where {T,N} = Jet{T,N}(a.value + convert(T,b), a.partial)
@inline Base.:+(a::Real, b::Jet) = b + a
@inline Base.:-(a::Jet, b::Real) = a + (-b)
@inline Base.:-(a::Real, b::Jet) = (-b) + a
@inline Base.:*(a::Jet, b::Real) = jetlift(a.value * b, b, a)
@inline Base.:*(a::Real, b::Jet) = b * a

@inline function jetlift(value, first, a::Jet{T,N}) where {T,N}
    p = ntuple(i -> first * a.partial[i], Val(N))
    Jet{T,N}(value, p)
end

@inline function Base.inv(a::Jet)
    v = inv(a.value)
    jetlift(v, -(v*v), a)
end

@inline Base.:/(a::Jet, b::Jet) = a * inv(b)
@inline Base.:/(a::Jet, b::Real) = a * inv(convert(typeof(a.value), b))
@inline Base.:/(a::Real, b::Jet) = a * inv(b)

@inline function Base.sqrt(a::Jet)
    v = sqrt(a.value)
    jetlift(v, inv(2v), a)
end

@inline function Base.asinh(a::Jet)
    x = a.value
    jetlift(asinh(x), inv(sqrt(1 + x*x)), a)
end

@inline function Base.atanh(a::Jet)
    x = a.value
    jetlift(atanh(x), inv(1 - x*x), a)
end

@inline function Base.atan(y::Jet{T,N}, x::Jet{T,N}) where {T,N}
    ay, ax = y.value, x.value
    radius2 = ax*ax + ay*ay
    inverse = inv(radius2)
    gy, gx = ax*inverse, -ay*inverse
    p = ntuple(i -> gy*y.partial[i] + gx*x.partial[i], Val(N))
    Jet{T,N}(atan(ay,ax), p)
end

@inline val(x::Real) = x
@inline val(x::Jet) = x.value
@inline vdot(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
@inline vnorm(a) = sqrt(vdot(a,a))
@inline vadd(a,b) = (a[1]+b[1], a[2]+b[2], a[3]+b[3])
@inline vsub(a,b) = (a[1]-b[1], a[2]-b[2], a[3]-b[3])
@inline vmul(a,b) = (a[1]*b, a[2]*b, a[3]*b)
@inline vcross(a,b) = (a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])

@inline function edge_integral(start, direction, length, first_radius, last_radius)
    ratio = length / (first_radius + last_radius)
    if val(ratio) < 0.85
        return 2atanh(ratio)
    end
    axial = vdot(start,direction)
    crosswise = vnorm(vcross(start,direction))
    asinh((axial + length)/crosswise) - asinh(axial/crosswise)
end

@inline function solid_angle(a, b, c, ra, rb, rc, determinant)
    denominator = ra*rb*rc + vdot(a,b)*rc + vdot(a,c)*rb + vdot(b,c)*ra
    2atan(determinant, denominator)
end

@inline function edge_data(start, axis, length, normal, first_radius, last_radius)
    direction = vmul(axis, inv(length))
    outward = vcross(direction, normal)
    integral = edge_integral(start, direction, length, first_radius, last_radius)
    (outward, integral)
end

function skew_integral(relative, u, v, core2, ::Val{F}=Val(false)) where {F}
    # The domain r + s*u - t*v is a parallelogram of area |u×v|. Replace
    # its signed height q with h = √(q² + core²) to absorb the soft core.
    # In the plane, div(ρ/R) = 1/R + h²/R³. Thus the area integral of 1/R
    # is the sum of four edge fluxes minus h times the solid angle Ω.
    reverse = vmul(v, -1)
    oriented_area = vcross(u, reverse)
    area = vnorm(oriented_area)
    normal = vmul(oriented_area, inv(area))
    signed_height = vdot(relative, normal)
    height = sqrt(signed_height*signed_height + core2)
    a = vadd(relative, vmul(normal, height-signed_height))
    b = vadd(a, u)
    d = vadd(a, reverse)
    c = vadd(b, reverse)
    r_a, r_b, r_c, r_d = vnorm(a), vnorm(b), vnorm(c), vnorm(d)
    length_u, length_v = vnorm(u), vnorm(v)
    m_a, ell_a = edge_data(a,u,length_u,normal,r_a,r_b)
    m_b, ell_b = edge_data(b,reverse,length_v,normal,r_b,r_c)
    m_c, ell_c = edge_data(c,vmul(u,-1),length_u,normal,r_c,r_d)
    m_d, ell_d = edge_data(d,v,length_v,normal,r_d,r_a)
    boundary = vdot(a,m_a)*ell_a + vdot(b,m_b)*ell_b + vdot(c,m_c)*ell_c + vdot(d,m_d)*ell_d
    determinant = area * height
    omega = solid_angle(a,b,c,r_a,r_b,r_c,determinant) +
        solid_angle(a,c,d,r_a,r_c,r_d,determinant)
    value = (boundary - height*omega)/area
    if F
        # In-plane translation is the boundary integral of the kernel times
        # the outgoing normal. The height derivative is -Ω and dh/dq = q/h.
        tangential = vadd(vadd(vmul(m_a,ell_a),vmul(m_b,ell_b)),vadd(vmul(m_c,ell_c),vmul(m_d,ell_d)))
        return value, vmul(vsub(tangential,vmul(normal,(signed_height/height)*omega)),inv(area))
    end
    value
end

@inline function primitive_pair(y, h, k, alpha, axial_rate, core2_rate, ::Val{F}) where {F}
    hyperbolic = asinh(y/h)
    square = y*y
    radius = sqrt(square + k)
    weighted = y * radius
    twice = y * hyperbolic - radius
    third = (square/2 - k/4)*hyperbolic - 3weighted/4
    if F
        # The fundamental theorem gives the y derivatives. The two core2
        # derivatives are -R/(2k) and -(asinh(y/h)+yR/k)/4.
        return (alpha*twice + axial_rate*hyperbolic - (core2_rate*radius)/(2k),
            alpha*third + axial_rate*twice - core2_rate*(hyperbolic + weighted/k)/4)
    end
    (alpha*twice, alpha*third)
end

function parallel_moments(relative, u, v, core2, alpha, beta, order)
    # For parallel axes, the two endpoint primitives give the weighted
    # integrals of 1/R needed for unrestricted displacement derivatives.
    # Integrands have weights 1, s and t over the two unit parameters.
    su = vnorm(u)
    direction = vmul(u, inv(su))
    sv = -vdot(v,direction)
    p = vdot(relative,direction)
    perpendicular = vsub(relative, vmul(direction,p))
    k = vdot(perpendicular,perpendicular) + core2
    h = sqrt(k)
    axial_rate = vdot(direction,beta)
    core2_rate = 2vdot(perpendicular,beta)
    pp = primitive_pair(p + su + sv,h,k,alpha,axial_rate,core2_rate,order)
    p0 = primitive_pair(p + su,h,k,alpha,axial_rate,core2_rate,order)
    p1 = primitive_pair(p + sv,h,k,alpha,axial_rate,core2_rate,order)
    pm = primitive_pair(p,h,k,alpha,axial_rate,core2_rate,order)
    den = su * sv
    unweighted = (pp[1]-p0[1]-p1[1]+pm[1])/den
    third = (pp[2]-p0[2]-p1[2]+pm[2])/den
    mean_s = (pp[1]-p0[1]-third*sv)/den
    mean_t = (pp[1]-p1[1]-third*su)/den
    unweighted, mean_s, mean_t
end

@inline function edge_moment(a, tangent, length, radius_a, radius_b)
    axis = vmul(tangent, inv(length))
    zeroth = edge_integral(a, axis, length, radius_a, radius_b)
    projected = vdot(a, axis)
    first = (2projected + length) / (radius_a + radius_b) - projected * zeroth / length
    (zeroth, first)
end

function plane_gradients(relative, u, v, core2)
    reverse = vmul(v, -1)
    area_vector = vcross(u, reverse)
    area = vnorm(area_vector)
    inverse_area = inv(area)
    normal = vmul(area_vector, inverse_area)
    signed_height = vdot(relative, normal)
    height = sqrt(signed_height*signed_height + core2)
    a = vadd(relative, vmul(normal, height-signed_height))
    b = vadd(a, u)
    d = vadd(a, reverse)
    c = vadd(b, reverse)
    ra, rb, rc, rd = vnorm(a), vnorm(b), vnorm(c), vnorm(d)
    lu, lv = vnorm(u), vnorm(v)
    ma, mb = vcross(vmul(u, inv(lu)), normal), vcross(vmul(reverse, inv(lv)), normal)
    i_a, i_a_s = edge_moment(a,u,lu,ra,rb)
    i_b, i_b_t = edge_moment(b,reverse,lv,rb,rc)
    i_c, i_c_rev_s = edge_moment(c,vmul(u,-1),lu,rc,rd)
    i_d, i_d_rev_t = edge_moment(d,v,lv,rd,ra)
    edge_flux = vdot(a,ma)*i_a + vdot(b,mb)*i_b - vdot(c,ma)*i_c - vdot(d,mb)*i_d
    det = area * height
    omega = solid_angle(a,b,c,ra,rb,rc,det) + solid_angle(a,c,d,ra,rc,rd,det)
    integral = edge_flux - height * omega

    # Weighted tangential gradients integrate by parts against the affine
    # coordinates s and t on the plane. Weighted solid angles follow from
    # the first planar moment of h/R³, which is minus h times edge_normal.
    edge_normal = vadd(vmul(ma,i_a-i_c),vmul(mb,i_b-i_d))
    grad_s = vmul(mb,lv*inverse_area)
    grad_t = vmul(ma,-lu*inverse_area)
    edge_normal_s = vadd(vmul(ma,i_a_s - i_c + i_c_rev_s),vmul(mb,i_b))
    edge_normal_t = vadd(vmul(ma,-i_c),vmul(mb,i_b_t-i_d+i_d_rev_t))
    omega_s = -vdot(grad_s,a)*omega - height*vdot(grad_s,edge_normal)
    omega_t = -vdot(grad_t,a)*omega - height*vdot(grad_t,edge_normal)
    height_factor = signed_height/height
    gr = vsub(edge_normal,vmul(normal,height_factor*omega))
    gu = vsub(vsub(edge_normal_s,vmul(grad_s,integral)),vmul(normal,height_factor*omega_s))
    gv = vsub(vsub(edge_normal_t,vmul(grad_t,integral)),vmul(normal,height_factor*omega_t))
    gk = -(omega/(2height))*inverse_area
    (integral*inverse_area,vmul(gr,inverse_area),vmul(gu,inverse_area),vmul(gv,-inverse_area),gk)
end

@inline combine(x, alpha) = alpha*x
@inline combine(x::Jet{T,1}, alpha) where {T} = alpha*x.value + only(x.partial)

function skew_pullback(relative,u,v,core2,alpha,beta,higher::Val{H}) where {H}
    relative_directional = H ? ntuple(i -> Jet(relative[i],(beta[i],)),Val(3)) : relative
    integral, dr, du, dv, dk = plane_gradients(relative_directional,u,v,core2)
    value = combine(integral,alpha)
    dot_uv = vdot(u,v)
    f(x) = dot_uv*combine(x,alpha)
    (; value=Float64(dot_uv*value),
        start_first=map(x -> Float64(f(x)),dr),
        disp_first=ntuple(i -> Float64(f(du[i])+v[i]*value),Val(3)),
        disp_second=ntuple(i -> Float64(f(dv[i])+u[i]*value),Val(3)),
        core2_bar=Float64(f(dk)))
end

function parallel_pullback(relative::NTuple{3,T}, u::NTuple{3,T}, v::NTuple{3,T},
        core2::T, alpha::T, beta::NTuple{3,T}, higher::Val{H}) where {T,H}
    rj = ntuple(i -> jet(relative[i],i,Val(4)),Val(3))
    kj = jet(core2,4,Val(4))
    all, first, second = parallel_moments(rj,u,v,kj,alpha,beta,higher)
    amp = all.value
    tangent_dot = vdot(u,v)
    (; value=Float64(tangent_dot*amp),
        start_first=ntuple(i -> Float64(tangent_dot*all.partial[i]),Val(3)),
        disp_first=ntuple(i -> Float64(v[i]*amp + tangent_dot*first.partial[i]),Val(3)),
        disp_second=ntuple(i -> Float64(u[i]*amp - tangent_dot*second.partial[i]),Val(3)),
        core2_bar=Float64(tangent_dot*all.partial[4]))
end

# The plane formula subtracts edge/solid-angle terms before dividing by area.
# Raise working precision only when the cross product, path length ratio, or
# distance-to-width ratio substantially amplifies roundoff.
@inline function working_precision(relative, u, v, a2)
    area = vnorm(vcross(u,v))
    lu, lv = vnorm(u), vnorm(v)
    radius = vnorm(relative) + sqrt(a2) + lu + lv
    height = area / max(lu,lv)
    parallel = height <= 8eps(Float64)*min(lu,lv,sqrt(a2))
    ratio = parallel ? radius/min(lu,lv) : radius/height
    bits = ratio > 200 ? ceil(Int, 88 + 4log2(ratio)) : 0
    (; parallel, high=bits > 0, bits)
end

const precision_lock = ReentrantLock()

function with_extended_precision(f, bits, relative, u, v, a2)
    lock(precision_lock) do
        setprecision(BigFloat,bits) do
            f(map(BigFloat,relative),map(BigFloat,u),map(BigFloat,v),BigFloat(a2))
        end
    end
end

function exact_pair(relative, u, v, core2, alpha, beta)
    method = working_precision(relative,u,v,core2)
    order = all(iszero,beta) ? Val(false) : Val(true)
    f = method.parallel ? parallel_pullback : skew_pullback
    if method.high
        return with_extended_precision(method.bits,relative,u,v,core2) do rr, uu, vv, a
            f(rr,uu,vv,a,BigFloat(alpha),map(BigFloat,beta),order)
        end
    end
    f(relative,u,v,core2,alpha,beta,order)
end

function parallel_value_force(relative::NTuple{3,T}, u, v, core2) where {T}
    rj = ntuple(i -> jet(relative[i],i,Val(3)),Val(3))
    moment, _, _ = parallel_moments(rj,u,v,core2,one(T),ntuple(_ -> zero(T),Val(3)),Val(false))
    dot_uv = vdot(u,v)
    (Float64(dot_uv * moment.value), map(x -> Float64(dot_uv*x),moment.partial))
end

function skew_value_force(relative,u,v,core2)
    value, spatial = skew_integral(relative,u,v,core2,Val(true))
    dot_uv = vdot(u,v)
    (Float64(dot_uv*value), map(x -> Float64(dot_uv*x),spatial))
end

function exact_value_force(relative,u,v,core2)
    method = working_precision(relative,u,v,core2)
    f = method.parallel ? parallel_value_force : skew_value_force
    method.high ? with_extended_precision(f,method.bits,relative,u,v,core2) : f(relative,u,v,core2)
end

end
