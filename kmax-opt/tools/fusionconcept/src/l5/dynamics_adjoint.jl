@inline _dyn_add(a::NTuple{N,Float64}, b::NTuple{N,Float64}) where {N} =
    ntuple(i -> a[i] + b[i], Val(N))
@inline _dyn_scale(s, a::NTuple{N,Float64}) where {N} = ntuple(i -> s * a[i], Val(N))
@inline _dyn_mix(a::NTuple{N,Float64}, s, b::NTuple{N,Float64}) where {N} =
    ntuple(i -> a[i] + s * b[i], Val(N))
@inline _dyn_dot(a::Vec3,b::Vec3) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
@inline _dyn_cross(a::Vec3,b::Vec3) =
    (a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])
@inline _dyn_norm(a::Vec3) = sqrt(_dyn_dot(a,a))
@inline _dyn_position(state) = (state[1],state[2],state[3])
const GuidingCenterState = NTuple{4,Float64}

struct GuidingCenterParticle
    mass_kg::Float64
    charge_C::Float64
    magnetic_moment_J_T::Float64

    function GuidingCenterParticle(mass, charge, moment)
        all(isfinite,(mass,charge,moment)) && mass > 0 && charge != 0 && moment >= 0 ||
            throw(ArgumentError("guiding-center mass must be positive, charge nonzero, and moment nonnegative"))
        new(mass,charge,moment)
    end
end

@inline function _unit_field(B)
    magnitude = _dyn_norm(B)
    isfinite(magnitude) && magnitude > 0 || throw(DomainError(magnitude,"magnetic field is zero or nonfinite"))
    _dyn_scale(inv(magnitude),B), magnitude
end

@inline function _fieldline_rhs(field, x)
    b, magnitude = _unit_field(magnetic_field(field,x))
    b, (; x,b,magnitude)
end

@inline function _fieldline_rhs_pullback!(grad,field,tape,bbar)
    (; x,b,magnitude) = tape
    Bbar = _dyn_scale(inv(magnitude),_dyn_mix(bbar,-_dyn_dot(b,bbar),b))
    field_vjp!(grad,field,x,Bbar), 0.0
end

"""
Static first-order Hamiltonian guiding-center equations. The effective field
`B* = B + (m v_parallel/q) curl(b)` supplies curvature drift and the corresponding
parallel correction. `μ ∇|B| - q E` supplies mirror acceleration and grad-B / E×B
drift. The continuous equations conserve `m v_parallel²/2 + μ|B| + qΦ`.

The optional prescribed electrostatic callback returns `(; E, J, potential)`
with `E = -∇Φ` and the three spatial derivative columns of `E` in `J`.
"""
@inline function _guiding_center_rhs(field,state,particle,electric)
    x = _dyn_position(state)
    v = state[4]
    m,q,μ = particle.mass_kg,particle.charge_C,particle.magnetic_moment_J_T
    (; B,J) = field_derivatives(field,x)
    b, magnitude = _unit_field(B)
    G = ntuple(j -> _dyn_dot(b,J[j]),3)
    Db = ntuple(j -> _dyn_scale(inv(magnitude),_dyn_mix(J[j],-G[j],b)),3)
    curl_b = (Db[2][3]-Db[3][2], Db[3][1]-Db[1][3], Db[1][2]-Db[2][1])
    Bstar = _dyn_mix(B,m*v/q,curl_b)
    denominator = _dyn_dot(b,Bstar)
    isfinite(denominator) && denominator > sqrt(eps(Float64))*magnitude ||
        throw(DomainError(denominator,"guiding-center parallel effective field is singular or reversed"))
    electric_sample = electric === nothing ? nothing : electric(x)
    force = _dyn_scale(μ,G)
    if electric_sample !== nothing
        force = _dyn_mix(force,-q,electric_sample.E)
    end
    velocity = _dyn_scale(inv(denominator),
        _dyn_mix(_dyn_scale(v,Bstar),inv(q),_dyn_cross(b,force)))
    acceleration = -_dyn_dot(Bstar,force)/(m*denominator)
    (velocity...,acceleration),
        (; x,v,magnitude,b,J,G,Db,curl_b,Bstar,denominator,force,velocity,acceleration,electric_sample)
end

@inline function _guiding_center_rhs_pullback!(grad,field,tape,particle,cotangent)
    (; x,v,magnitude,b,J,G,Db,curl_b,Bstar,denominator,force,velocity,acceleration,electric_sample) = tape
    m,q,μ = particle.mass_kg,particle.charge_C,particle.magnetic_moment_J_T
    p, λ = _dyn_position(cotangent), cotangent[4]
    numerator_bar = _dyn_scale(inv(denominator),p)
    denominator_bar = -(_dyn_dot(p,velocity) + λ*acceleration)/denominator
    parallel_bar = -λ/(m*denominator)
    Bstar_bar = _dyn_mix(_dyn_mix(_dyn_scale(parallel_bar,force),denominator_bar,b),v,numerator_bar)
    force_bar = _dyn_mix(_dyn_scale(parallel_bar,Bstar),inv(q),_dyn_cross(numerator_bar,b))
    bbar = _dyn_mix(_dyn_scale(denominator_bar,Bstar),inv(q),_dyn_cross(force,numerator_bar))
    vbar = _dyn_dot(numerator_bar,Bstar) + (m/q)*_dyn_dot(Bstar_bar,curl_b)
    moment_bar = _dyn_dot(force_bar,G)

    u,w,z = _dyn_scale(m*v/q,Bstar_bar)
    Dbbar = ((0.0,z,-w),(-z,0.0,u),(w,-u,0.0))
    magnitude_bar = -(_dyn_dot(Dbbar[1],Db[1]) + _dyn_dot(Dbbar[2],Db[2]) +
        _dyn_dot(Dbbar[3],Db[3]))/magnitude
    projected_bar = ntuple(j -> _dyn_scale(inv(magnitude),Dbbar[j]),3)
    Gbar = ntuple(j -> μ*force_bar[j] - _dyn_dot(projected_bar[j],b),3)
    Jbar = ntuple(j -> _dyn_mix(projected_bar[j],Gbar[j],b),3)
    for j in 1:3
        bbar = _dyn_mix(_dyn_mix(bbar,-G[j],projected_bar[j]),Gbar[j],J[j])
    end
    Bbar = _dyn_add(_dyn_mix(Bstar_bar,magnitude_bar,b),
        _dyn_scale(inv(magnitude),_dyn_mix(bbar,-_dyn_dot(bbar,b),b)))
    xbar = field_vjp!(grad,field,x,Bbar;Jbar)
    if electric_sample !== nothing
        xbar = _dyn_mix(xbar,-q,ntuple(j -> _dyn_dot(force_bar,electric_sample.J[j]),3))
    end
    (xbar...,vbar), moment_bar
end

@inline function _dynamics_step(rhs,state,h)
    k1,t1 = rhs(state)
    k2,t2 = rhs(_dyn_mix(state,h/2,k1))
    k3,t3 = rhs(_dyn_mix(state,h/2,k2))
    k4,t4 = rhs(_dyn_mix(state,h,k3))
    weighted = _dyn_mix(_dyn_add(k1,k4),2,_dyn_add(k2,k3))
    _dyn_mix(state,h/6,weighted), (t1,t2,t3,t4)
end

@inline function _dynamics_step_pullback(pullback,tapes,h,bar)
    base = _dyn_scale(h/6,bar)
    stage4,p4 = pullback(tapes[4],base)
    stage3,p3 = pullback(tapes[3],_dyn_mix(_dyn_scale(2,base),h,stage4))
    stage2,p2 = pullback(tapes[2],_dyn_mix(_dyn_scale(2,base),h/2,stage3))
    stage1,p1 = pullback(tapes[1],_dyn_mix(base,h/2,stage2))
    _dyn_add(bar,_dyn_add(_dyn_add(stage1,stage2),_dyn_add(stage3,stage4))), p1+p2+p3+p4
end

function _check_integration_span(h,steps)
    isfinite(h) && h != 0 && steps >= 0 ||
        throw(ArgumentError("RK4 requires a finite nonzero step and a nonnegative step count"))
end

function _trace_trajectory(rhs,initial,h,steps)
    _check_integration_span(h,steps)
    trajectory = Vector{typeof(initial)}(undef,steps+1)
    trajectory[1] = initial
    for k in 1:steps
        trajectory[k+1] = first(_dynamics_step(rhs,trajectory[k],h))
    end
    trajectory
end

function _trajectory_adjoint(rhs,pullback,initial,h,steps,cost)
    _check_integration_span(h,steps)
    if steps == 0
        loss,initial_gradient = cost(0,initial)
        return (; loss,initial_gradient,trajectory=[initial],moment_gradient=0.0)
    end

    first_state,first_tape = _dynamics_step(rhs,initial,h)
    trajectory = Vector{typeof(initial)}(undef,steps+1)
    tapes = Vector{typeof(first_tape)}(undef,steps)
    trajectory[1] = initial
    trajectory[2] = first_state
    tapes[1] = first_tape
    for k in 2:steps
        trajectory[k+1],tapes[k] = _dynamics_step(rhs,trajectory[k],h)
    end

    loss,bar = cost(steps,last(trajectory))
    moment_gradient = 0.0
    for k in steps:-1:1
        bar,param_bar = _dynamics_step_pullback(pullback,tapes[k],h,bar)
        local_loss,local_bar = cost(k-1,trajectory[k])
        loss += local_loss
        moment_gradient += param_bar
        bar = _dyn_add(bar,local_bar)
    end
    (; loss,initial_gradient=bar,trajectory,moment_gradient)
end

"""RK4 field line with signed arclength step `h`, including its launch point."""
trace_fieldline(field,x0::Vec3,h,steps::Integer) =
    _trace_trajectory(x -> _fieldline_rhs(field,x),x0,h,steps)

"""Accumulate the field-line RK4 VJP for `cost(k,x) = (value,x̄)`, with `k = 0:steps`."""
function fieldline_adjoint!(grad,field,x0::Vec3,h,steps::Integer,cost)
    rhs(x) = _fieldline_rhs(field,x)
    pullback(tape,bar) = _fieldline_rhs_pullback!(grad,field,tape,bar)
    (; loss,initial_gradient,trajectory) = _trajectory_adjoint(rhs,pullback,x0,h,steps,cost)
    (; loss,initial_gradient,trajectory)
end

"""RK4 guiding-center orbit in `(x,y,z,v_parallel)` with a signed time step in seconds."""
function trace_guiding_center(field,state0::GuidingCenterState,particle::GuidingCenterParticle,h,steps::Integer;
                             electric=nothing)
    _trace_trajectory(state -> _guiding_center_rhs(field,state,particle,electric),state0,h,steps)
end

"""Accumulate the guiding-center RK4 VJP for a pointwise `cost(k,state) = (value,statē)`."""
function guiding_center_adjoint!(grad,field,state0::GuidingCenterState,particle::GuidingCenterParticle,
                                h,steps::Integer,cost;electric=nothing)
    rhs(state) = _guiding_center_rhs(field,state,particle,electric)
    pullback(tape,bar) = _guiding_center_rhs_pullback!(grad,field,tape,particle,bar)
    _trajectory_adjoint(rhs,pullback,state0,h,steps,cost)
end

"""Prepare a monoenergetic launch with `pitch = v_parallel/|v|` and fixed spatial location."""
function guiding_center_initial(field,x::Vec3,kinetic_energy_J,pitch,mass_kg,charge_C)
    isfinite(kinetic_energy_J) && kinetic_energy_J > 0 && isfinite(mass_kg) && mass_kg > 0 &&
        -1 <= pitch <= 1 || throw(ArgumentError("launch requires positive kinetic energy and mass and a pitch in [-1,1]"))
    b,magnitude = _unit_field(magnetic_field(field,x))
    speed = sqrt(2*kinetic_energy_J/mass_kg)
    moment = (kinetic_energy_J/magnitude)*(1-pitch^2)
    state = (x...,Float64(speed*pitch))
    particle = GuidingCenterParticle(mass_kg,charge_C,moment)
    (; state,particle,b,magnitude)
end

"""Accumulate the total VJP when field strength at a fixed-energy, fixed-pitch launch sets `μ`."""
function kinetic_guiding_center_adjoint!(grad,field,x::Vec3,kinetic_energy_J,pitch,mass_kg,charge_C,
                                        h,steps::Integer,cost;electric=nothing)
    (; state,particle,b,magnitude) = guiding_center_initial(field,x,kinetic_energy_J,pitch,mass_kg,charge_C)
    result = guiding_center_adjoint!(grad,field,state,particle,h,steps,cost;electric)
    magnitude_bar = -result.moment_gradient*particle.magnetic_moment_J_T/magnitude
    launch_bar = field_vjp!(grad,field,x,_dyn_scale(magnitude_bar,b))
    (; result..., launch_gradient=_dyn_add(_dyn_position(result.initial_gradient),launch_bar))
end

"""Energy of the static guiding-center system at a trajectory sample."""
function guiding_center_energy(field,state::GuidingCenterState,particle::GuidingCenterParticle;electric=nothing)
    x = _dyn_position(state)
    potential = electric === nothing ? 0.0 : electric(x).potential
    particle.mass_kg*state[4]^2/2 + particle.magnetic_moment_J_T*_dyn_norm(magnetic_field(field,x)) +
        particle.charge_C*potential
end

"""Smooth, normalized exterior-distance penalty for either RK4 state type."""
function confinement_cost(region,steps; smoothing_m=0.01,scale_m=1.0)
    steps >= 0 && isfinite(smoothing_m) && smoothing_m > 0 && isfinite(scale_m) && scale_m > 0 ||
        throw(ArgumentError("confinement loss needs a nonnegative step count and positive length scales"))
    weight = inv((steps+1)*scale_m^2)
    function cost(_,state)
        x = _dyn_position(state)
        u = signed_distance(region,x)/smoothing_m
        e = exp(-abs(u))
        soft_distance = smoothing_m*(max(u,0.0) + log1p(e))
        slope = (u >= 0 ? inv(1+e) : e/(1+e))
        bar = _dyn_scale(2*weight*soft_distance*slope,distance_gradient(region,x))
        weight*soft_distance^2, ntuple(i -> i <= 3 ? bar[i] : 0.0,length(state))
    end
end

"""Report retained path, minimum clearance, endpoint return error, and path field ripple."""
function fieldline_diagnostics(field,trajectory,region;return_point=first(trajectory))
    maximum_distance = maximum(x -> signed_distance(region,x),trajectory)
    low,high = extrema(x -> _dyn_norm(magnetic_field(field,x)),trajectory)
    (; retained=maximum_distance <= 0, minimum_clearance_m=-maximum_distance,
        return_error_m=_dyn_norm(_dyn_mix(last(trajectory),-1,return_point)),
        field_ripple=(high-low)/(high+low), field_min_T=low, field_max_T=high)
end

"""Sum launched and retained one-sided flux over an oriented launch-section quadrature."""
function fieldline_retained_flux(field,launches,normals,area_weights_m2,region,h,steps::Integer)
    length(launches) == length(normals) == length(area_weights_m2) ||
        throw(DimensionMismatch("each launch requires a section normal and area weight"))
    launched = retained = 0.0
    for (x,normal,area) in zip(launches,normals,area_weights_m2)
        isfinite(area) && area >= 0 && isapprox(_dyn_norm(normal),1.0;rtol=1e-8) ||
            throw(ArgumentError("flux quadrature requires nonnegative areas and unit section normals"))
        flux = max(0.0,sign(h)*_dyn_dot(magnetic_field(field,x),normal))*area
        launched += flux
        if flux > 0 && all(y -> signed_distance(region,y) <= 0,trace_fieldline(field,x,h,steps))
            retained += flux
        end
    end
    (; launched_flux_Wb=launched,retained_flux_Wb=retained,
        retained_fraction=launched > 0 ? retained/launched : missing)
end

"""Guiding-center energy drift and boundary-distance excursion over the sampled orbit."""
function guiding_center_diagnostics(field,trajectory,particle,region;electric=nothing)
    energy0 = guiding_center_energy(field,first(trajectory),particle;electric)
    energy_excursion = maximum(state -> abs(guiding_center_energy(field,state,particle;electric)-energy0),trajectory)
    distances = map(state -> signed_distance(region,_dyn_position(state)),trajectory)
    maximum_distance = maximum(distances)
    mean_distance = sum(distances)/length(distances)
    (; retained=maximum_distance <= 0, minimum_clearance_m=-maximum_distance,
        maximum_energy_excursion_J=energy_excursion,
        maximum_relative_energy_drift=energy0 == 0 ? missing : energy_excursion/abs(energy0),
        radial_distance_variance_m2=sum(d -> (d-mean_distance)^2,distances)/length(distances))
end
