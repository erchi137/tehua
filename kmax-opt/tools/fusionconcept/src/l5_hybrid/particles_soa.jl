"""A fixed species with continuous particle coordinates, velocities and marker weights.

Weight is the number of physical particles represented by a marker. A `UInt8`
vector lets independent threads write the state of neighboring markers.
"""
struct Particles
    species::Orbits.ParticleSpecies
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
    vx::Vector{Float64}
    vy::Vector{Float64}
    vz::Vector{Float64}
    weight::Vector{Float64}
    active::Vector{UInt8}
end

function Particles(species, launches, weights)
    length(launches) == length(weights) || throw(DimensionMismatch("one weight per marker"))
    all(w -> isfinite(w) && w > 0, weights) || throw(ArgumentError("weights must be positive and finite"))
    all(p -> all(isfinite,p.position) && all(isfinite,p.velocity),launches) ||
        throw(ArgumentError("launch coordinates and velocities must be finite"))
    xyz = ntuple(d -> Float64[p.position[d] for p in launches], Val(3))
    velocities = ntuple(d -> Float64[p.velocity[d] for p in launches], Val(3))
    Particles(species, xyz..., velocities..., Float64.(weights), ones(UInt8,length(launches)))
end

Base.length(p::Particles) = length(p.weight)
particle_arrays(p::Particles) = (p.x,p.y,p.z,p.vx,p.vy,p.vz,p.weight,p.active)
Base.copy(p::Particles) = Particles(p.species,map(copy,particle_arrays(p))...)

function copy_particles!(dest, src)
    foreach(copyto!,particle_arrays(dest),particle_arrays(src))
    dest
end

@inline position(p,i) = (p.x[i],p.y[i],p.z[i])
@inline velocity(p,i) = (p.vx[i],p.vy[i],p.vz[i])
@inline angular_z(x,v) = x[1]*v[2]-x[2]*v[1]

@inline function store_particle!(p,i,x,v,weight)
    p.x[i],p.y[i],p.z[i] = x
    p.vx[i],p.vy[i],p.vz[i] = v
    p.weight[i] = weight
    p.active[i] = !iszero(weight)
    nothing
end

@inline function inventory_at(x,v,m)
    (m,m*v[3],m*angular_z(x,v),0.5*m*boris_dot(v,v))
end

function particle_inventory(p)
    total = (0.0,0.0,0.0,0.0)
    scale = total
    @inbounds for i in eachindex(p.weight)
        iszero(p.active[i]) && continue
        value = inventory_at(position(p,i),velocity(p,i),p.weight[i]*p.species.mass_kg)
        total = map(+,total,value)
        scale = map(+,scale,map(abs,value))
    end
    (;total,scale)
end

# Centered quadratic TSC convolved with a unit-integral box of width 1/2
# cell. The box average raises continuity to C². Its half-width is 1/4,
# so at most four neighboring centers contribute in each coordinate.
@inline function tsc_integral_near(t)
    0.5+t*(0.75-t*t/3)
end

@inline function smoothed_tsc(t)
    a = abs(t)
    lo,hi = a-0.25,a+0.25
    if hi <= 0.5
        return 0.75-a*a-1/48
    elseif lo < 0.5
        return 2*(1-(1.5-hi)^3/6-tsc_integral_near(lo))
    elseif lo < 1.5
        return ((1.5-lo)^3-max(0.0,1.5-hi)^3)/3
    end
    zero(t)
end

@inline function smoothstep5(x)
    t = clamp(x,0.0,1.0)
    t^3*(10+t*(-15+6t))
end

@inline function stencil_axis(x,n,periodic)
    first = floor(Int,x)-1
    bins = ntuple(Val(4)) do d
        i = first+d-1
        periodic ? mod1(i,n) : clamp(i,1,n)
    end
    weights = ntuple(d -> smoothed_tsc(x-(first+d-1)),Val(4))
    bins,weights
end

struct Stencil{T}
    r::NTuple{4,Int}
    z::NTuple{4,Int}
    φ::NTuple{4,Int}
    wr::NTuple{4,T}
    wz::NTuple{4,T}
    wφ::NTuple{4,T}
    near_axis::T
end

@inline function stencil(g,x)
    R = hypot(x[1],x[2])
    angle = iszero(R) ? zero(R) : atan(x[2],x[1])
    nr,nz,nφ = g.cells
    axis = zero(R)
    if iszero(g.rf[1]) && R < g.r[1]
        t = R/g.r[1]
        axis = 1-smoothstep5(t)
        # Suppress the radial cusp in Cartesian coordinates at R=0.
        R = g.r[1]*t^3*(6+t*(-8+3t))
    end
    # Constant continuation outside a nonperiodic domain is implicit in
    # folding all out-of-domain centers onto the nearest physical cell.
    ir,wr = stencil_axis(1+(R-g.r[1])/g.dr,nr,false)
    iz,wz = stencil_axis(1+(x[3]-g.z[1])/g.dz,nz,g.periodic_z)
    ip,wp = stencil_axis(0.5+angle/g.dφ,nφ,true)
    Stencil(ir,iz,ip,wr,wz,wp,axis)
end

# Traverse the same coefficients for interpolation and deposition. At the
# cylindrical axis all azimuths share weight, with a C² radial transition.
@inline function foreach_weight(f,s::Stencil,nφ)
    @inbounds for c in 1:4, b in 1:4, a in 1:4
        w = (1-s.near_axis)*s.wr[a]*s.wz[b]*s.wφ[c]
        iszero(w) || f(s.r[a],s.z[b],s.φ[c],w)
    end
    if !iszero(s.near_axis)
        @inbounds for k in 1:nφ, b in 1:4, a in 1:4
            w = (s.near_axis/nφ)*s.wr[a]*s.wz[b]
            iszero(w) || f(s.r[a],s.z[b],k,w)
        end
    end
    nothing
end

@inline function gather_cells(arrays::NTuple{N},g,s) where {N}
    value = ntuple(_ -> zero(s.near_axis),Val(N))
    @inbounds for c in 1:4, b in 1:4, a in 1:4
        w = (1-s.near_axis)*s.wr[a]*s.wz[b]*s.wφ[c]
        iszero(w) && continue
        prev = value
        value = ntuple(d -> prev[d]+w*arrays[d][s.r[a],s.z[b],s.φ[c]],Val(N))
    end
    if !iszero(s.near_axis)
        @inbounds for k in 1:g.cells[3], b in 1:4, a in 1:4
            w = s.near_axis/g.cells[3]*s.wr[a]*s.wz[b]
            iszero(w) && continue
            prev = value
            value = ntuple(d -> prev[d]+w*arrays[d][s.r[a],s.z[b],k],Val(N))
        end
    end
    value
end

@inline function scatter_cells!(arrays::NTuple{N},g,s,amount::NTuple{N}) where {N}
    foreach_weight(s,g.cells[3]) do i,j,k,w
        scale = w/g.volume[i]
        @inbounds for d in 1:N
            arrays[d][i,j,k] += scale*amount[d]
        end
    end
end

struct HardWall end

"""Survival envelope for differentiable runs, specified by width (m) and rate (s⁻¹)."""
struct SoftWall
    width::Float64
    rate::Float64
    function SoftWall(width,rate)
        isfinite(width) && width > 0 && isfinite(rate) && rate >= 0 ||
            throw(ArgumentError("invalid soft wall width or attenuation rate"))
        new(width,rate)
    end
end

@inline function wrap_z(g,x)
    g.periodic_z || return x
    (x[1],x[2],g.zf[1]+mod(x[3]-g.zf[1],g.zf[end]-g.zf[1]))
end

@inline function outside(g,x)
    r = hypot(x[1],x[2])
    r >= g.rf[end] || (g.rf[1] > 0 && r <= g.rf[1]) ||
        (!g.periodic_z && (x[3] <= g.zf[1] || x[3] >= g.zf[end]))
end

"""First hitting time along a straight drift, including an inner-cylinder crossing."""
@inline function first_hit(g,x,v,h)
    outside(g,x) && return 0.0
    a = v[1]^2+v[2]^2
    b = x[1]*v[1]+x[2]*v[2]
    r² = x[1]^2+x[2]^2
    hit = Inf
    if a > 0
        c = r²-g.rf[end]^2
        d = sqrt(max(0.0,b*b-a*c))
        hit = b > 0 ? -c/(d+b) : (d-b)/a
        if g.rf[1] > 0 && b < 0
            c_inner = r²-g.rf[1]^2
            d_inner = b*b-a*c_inner
            d_inner >= 0 && (hit = min(hit,c_inner/(-b+sqrt(d_inner))))
        end
    end
    if !g.periodic_z && !iszero(v[3])
        endcap = v[3] > 0 ? g.zf[end] : g.zf[1]
        hit = min(hit,(endcap-x[3])/v[3])
    end
    hit <= h ? hit : Inf
end

@inline function wall_loss_fraction(w::SoftWall,g,x,dt)
    r = hypot(x[1],x[2])
    outer = smoothstep5(1-(g.rf[end]-r)/w.width)
    inner = g.rf[1] > 0 ? smoothstep5(1-(r-g.rf[1])/w.width) : 0.0
    ends = g.periodic_z ? 0.0 : smoothstep5(1-(x[3]-g.zf[1])/w.width)+
        smoothstep5(1-(g.zf[end]-x[3])/w.width)
    -expm1(-w.rate*dt*(outer+inner+ends))
end
