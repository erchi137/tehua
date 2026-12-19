const BORIS_ELEMENTARY_CHARGE_C = 1.602176634e-19

struct ParticleSpecies
    mass_kg::Float64
    charge_C::Float64
    energy_eV::Float64

    function ParticleSpecies(mass_kg, charge_C, energy_eV)
        all(isfinite, (mass_kg, charge_C, energy_eV)) && mass_kg > 0 && energy_eV > 0 ||
            throw(ArgumentError("particle needs positive mass and launch energy and finite charge"))
        new(mass_kg, charge_C, energy_eV)
    end
end

const ALPHA_3P5MEV = ParticleSpecies(6.6446573357e-27, 2BORIS_ELEMENTARY_CHARGE_C, 3.5e6)
const DEUTERON_15KEV = ParticleSpecies(3.3435837724e-27, BORIS_ELEMENTARY_CHARGE_C, 15e3)

struct ParticleState
    position::NTuple{3,Float64}
    velocity::NTuple{3,Float64}
end

particle_speed(species::ParticleSpecies) = sqrt(2species.energy_eV * BORIS_ELEMENTARY_CHARGE_C / species.mass_kg)

@inline boris_dot(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
@inline boris_cross(a, b) = (a[2]*b[3] - a[3]*b[2], a[3]*b[1] - a[1]*b[3], a[1]*b[2] - a[2]*b[1])
@inline boris_add_scaled(a, h, b) = (a[1]+h*b[1], a[2]+h*b[2], a[3]+h*b[3])
@inline boris_scaled(h, a) = (h*a[1], h*a[2], h*a[3])

"""Evaluate the independent orbit field with the read-only mainline segment kernel."""
function boris_field(windings)
    isempty(windings) && throw(ArgumentError("Boris winding field requires at least one winding"))
    physics = FusionConceptStage01.Physics
    coils = [physics.CurveCoil(w.vertices; current_A=w.current, radius_m=w.wire_radius) for w in windings]
    segments = physics.prepare_coil_point_field(coils)
    x -> FusionConceptStage01.Physics.coil_point_magnetic_field(segments, x)
end

function boris_sample_position(rng, region::CylinderRegion)
    r = region.radius * sqrt(rand(rng))
    s, c = sincos(2π*rand(rng))
    (r*c, r*s, region.half_length*(2rand(rng)-1))
end

function boris_sample_position(rng, region::TorusRegion)
    while true
        r = region.minor_radius * sqrt(rand(rng))
        s, c = sincos(2π*rand(rng))
        R = region.major_radius + r*c
        # The toroidal volume element is R times the area element of the poloidal disk.
        rand(rng)*(region.major_radius+region.minor_radius) < R || continue
        S, C = sincos(2π*rand(rng))
        return (R*C, R*S, r*s)
    end
end

boris_sample_position(rng, sampler::Function) = sampler(rng)

function boris_direction(pitch, gyrophase)
    sin_phase, cos_phase = sincos(gyrophase)
    perpendicular = sqrt((1-pitch)*(1+pitch))
    (perpendicular*cos_phase, perpendicular*sin_phase, pitch)
end

"""Draw volume-uniform launch positions and independent isotropic velocities."""
function sample_particles(rng::AbstractRNG, species::ParticleSpecies, launch_region, count::Integer)
    count > 0 || throw(ArgumentError("particle sample must be nonempty"))
    speed = particle_speed(species)
    [ParticleState(boris_sample_position(rng, launch_region),
        boris_scaled(speed, boris_direction(2rand(rng)-1, 2π*rand(rng)))) for _ in 1:count]
end

sample_particles(seed::Integer, species::ParticleSpecies, launch_region, count::Integer) =
    sample_particles(MersenneTwister(seed), species, launch_region, count)

@inline boris_distance(region, x) = signed_distance(region, x)
@inline boris_distance(distance::Function, x) = distance(x)

@inline function boris_kick(field, electric_field, x_mid, v, charge_step)
    magnetic = field(x_mid)
    t = boris_scaled(charge_step, magnetic)
    t2 = boris_dot(t, t)
    s = boris_scaled(2/(1+t2), t)
    if electric_field === nothing
        v_prime = boris_add_scaled(v, 1.0, boris_cross(v, t))
        return boris_add_scaled(v, 1.0, boris_cross(v_prime, s)), 2sqrt(t2)
    end
    electric = electric_field(x_mid)
    v_minus = boris_add_scaled(v, charge_step, electric)
    v_prime = boris_add_scaled(v_minus, 1.0, boris_cross(v_minus, t))
    v_plus = boris_add_scaled(v_minus, 1.0, boris_cross(v_prime, s))
    boris_add_scaled(v_plus, charge_step, electric), 2sqrt(t2)
end

const BORIS_CLEAR = UInt8(0)
const BORIS_LOST = UInt8(1)
const BORIS_UNRESOLVED = UInt8(2)

function boris_wall_segment(region, a, b, da, db, segment_length, tolerance)
    (!isfinite(da) || !isfinite(db)) && return BORIS_UNRESOLVED
    (da >= 0 || db >= 0) && return BORIS_LOST
    # A signed distance is 1-Lipschitz. Either endpoint can certify part of
    # this straight drift, including drifts through a nonconvex region.
    da+db < -segment_length && return BORIS_CLEAR
    segment_length <= tolerance && return BORIS_UNRESOLVED
    mid = ((a[1]+b[1])/2, (a[2]+b[2])/2, (a[3]+b[3])/2)
    dm = boris_distance(region, mid)
    left = boris_wall_segment(region, a, mid, da, dm, segment_length/2, tolerance)
    left == BORIS_LOST && return BORIS_LOST
    right = boris_wall_segment(region, mid, b, dm, db, segment_length/2, tolerance)
    right == BORIS_LOST && return BORIS_LOST
    max(left, right)
end

# The cached clearance is a lower bound at a, reduced by each actual drift.
# Certify both endpoints and the segment before omitting either query.
@inline function boris_checked_drift(region,a,b,da,clearance,half_length,tolerance,trace)
    if trace && clearance>half_length+tolerance && all(isfinite,b)
        delta=(b[1]-a[1],b[2]-a[2],b[3]-a[3])
        scale=max(abs(a[1]),abs(a[2]),abs(a[3]),abs(b[1]),abs(b[2]),abs(b[3]),clearance)
        travelled=max(half_length,sqrt(boris_dot(delta,delta)))+8eps(scale)
        clearance>travelled+tolerance && return (BORIS_CLEAR,NaN,clearance-travelled)
    end
    da=isnan(da) ? boris_distance(region,a) : da
    db=boris_distance(region,b)
    boris_wall_segment(region,a,b,da,db,half_length,tolerance),db,-db
end

"""Full orbit with a centered field kick between two exact drifts.

The magnetic kick is the nonrelativistic Boris rotation. A `region` is a
geometry object or a 1-Lipschitz signed distance with negative interior.
Enable `sphere_tracing` for a static signed-distance region. Skips use the
measured lengths of both drifts, including changes in speed from electric work.
`max_energy_drift` measures the maximum relative kinetic-energy change.
It is a conservation diagnostic only when the electric field is absent.
"""
function boris_orbit(field::F, species::ParticleSpecies, particle::ParticleState, region;
                     dt::Real, steps::Integer, electric_field=nothing, wall_tolerance_m=1e-9,
                     sphere_tracing::Bool=false) where F
    half_step = Float64(dt)/2
    isfinite(half_step) && half_step > 0 && steps > 0 && isfinite(wall_tolerance_m) && wall_tolerance_m > 0 ||
        throw(ArgumentError("Boris integration needs positive finite time and wall resolution"))
    x, v = particle.position, particle.velocity
    v02 = boris_dot(v, v)
    all(isfinite, x) && isfinite(v02) && v02 > 0 ||
        throw(ArgumentError("Boris orbit needs a finite launch position and nonzero velocity"))
    charge_step = half_step*species.charge_C/species.mass_kg
    max_energy_drift = max_gyro_step = 0.0
    completed_steps = 0
    d = boris_distance(region, x)
    status = isfinite(d) ? (d >= 0 ? BORIS_LOST : BORIS_CLEAR) : BORIS_UNRESOLVED
    half_length = half_step*sqrt(v02)
    clearance = -d
    for k in 1:steps
        status == BORIS_CLEAR || break
        mid = boris_add_scaled(x, half_step, v)
        status, dm, clearance = boris_checked_drift(region,x,mid,d,clearance,half_length,
            wall_tolerance_m,sphere_tracing)
        if status != BORIS_CLEAR
            x = mid
            break
        end
        v, gyro_step = boris_kick(field, electric_field, mid, v, charge_step)
        v2 = boris_dot(v, v)
        if !isfinite(v2) || !isfinite(gyro_step)
            status = BORIS_UNRESOLVED
            x = mid
            break
        end
        max_energy_drift = max(max_energy_drift, abs(v2/v02-1))
        max_gyro_step = max(max_gyro_step, gyro_step)
        x = boris_add_scaled(mid, half_step, v)
        half_length = half_step*sqrt(v2)
        status, d, clearance = boris_checked_drift(region,mid,x,dm,clearance,half_length,
            wall_tolerance_m,sphere_tracing)
        completed_steps = k
    end
    (;lost=status==BORIS_LOST, unresolved=status==BORIS_UNRESOLVED, max_energy_drift,
      max_gyro_step, state=ParticleState(x, v), completed_steps)
end

function boris_wilson(successes::Integer, count::Integer)
    p = successes/count
    z = 1.959963984540054
    divisor = 1 + z*z/count
    center = (p + z*z/(2count))/divisor
    half_width = z*sqrt(p*(1-p)/count + z*z/(4count*count))/divisor
    (max(0.0, center-half_width), min(1.0, center+half_width))
end

function boris_ensemble(field, species, particles, region; dt, steps, wall_tolerance_m)
    n = length(particles)
    n > 0 || throw(ArgumentError("Boris ensemble must be nonempty"))
    outcomes = Vector{UInt8}(undef, n)
    energy_drifts = Vector{Float64}(undef, n)
    gyro_steps = Vector{Float64}(undef, n)
    Threads.@threads for i in 1:n
        result = boris_orbit(field, species, particles[i], region; dt, steps, wall_tolerance_m)
        outcomes[i] = result.lost ? BORIS_LOST : result.unresolved ? BORIS_UNRESOLVED : BORIS_CLEAR
        energy_drifts[i] = result.max_energy_drift
        gyro_steps[i] = result.max_gyro_step
    end
    lost = count(==(BORIS_LOST), outcomes)
    unresolved = count(==(BORIS_UNRESOLVED), outcomes)
    retained = n-lost-unresolved
    wilson95 = (first(boris_wilson(lost, n)), last(boris_wilson(lost+unresolved, n)))
    (;n, lost, retained, unresolved, retention=retained/n, loss=lost/n, wilson95,
      max_energy_drift=maximum(energy_drifts), max_gyro_step=maximum(gyro_steps),
      dt=Float64(dt), steps, duration_s=dt*steps, outcomes)
end

"""Holdout full-orbit verification at two resolutions on the same initial states."""
function validate_boris(field, species, particles, region; dt, steps, wall_tolerance_m=1e-9)
    coarse = boris_ensemble(field, species, particles, region; dt, steps, wall_tolerance_m)
    fine = boris_ensemble(field, species, particles, region; dt=dt/2, steps=2steps, wall_tolerance_m)
    absolute_difference = abs(coarse.retention-fine.retention)
    relative_difference = iszero(absolute_difference) ? 0.0 : absolute_difference/fine.retention
    paired_disagreements = count(i -> coarse.outcomes[i] != fine.outcomes[i], eachindex(particles))
    (;coarse, fine, relative_difference, absolute_difference, paired_disagreements,
      scheme="time-centered drift-Boris-rotation-drift with continuous drift wall checks")
end

function boris_mirror_pass(field, species, radius, half_length, speed, pitches, dt, steps)
    count = length(pitches)
    classifications = fill(:unresolved, count)
    energy_drifts = zeros(count)
    charge_step = (dt/2)*species.charge_C/species.mass_kg
    Threads.@threads for i in eachindex(pitches)
        pitch = pitches[i]
        v = boris_scaled(speed, boris_direction(pitch, 2π*mod(i*((sqrt(5.0)-1)/2), 1.0)))
        v02 = boris_dot(v, v)
        x = (0.0, 0.0, 0.0)
        side = sign(pitch)
        for _ in 1:steps
            mid = boris_add_scaled(x, dt/2, v)
            v, _ = boris_kick(field, nothing, mid, v, charge_step)
            energy_drifts[i] = max(energy_drifts[i], abs(boris_dot(v, v)/v02-1))
            x = boris_add_scaled(mid, dt/2, v)
            if max(abs(mid[3]), abs(x[3])) >= half_length
                classifications[i] = :escaped
                break
            end
            hypot(x[1], x[2]) < radius || break
            if min(side*mid[3], side*x[3]) < 0
                classifications[i] = :reflected
                break
            end
        end
    end
    classifications, maximum(energy_drifts)
end

"""Compare full-orbit first passage to the axisymmetric vacuum mirror loss cone.

The near-axis test field is curl-free and divergence-free. Launches cover the
whole signed pitch interval. The gyroradius ordering makes the classical
adiabatic loss cone the quantitative reference, which is evaluated independently
of the integrated escape-versus-midplane-return classification.
"""
function mirror_loss_cone_benchmark(; samples=512)
    samples > 0 && iseven(samples) || throw(ArgumentError("use a positive even pitch sample count"))
    mirror_ratio = 2.0
    center_field = 5.0
    max_normalized_larmor_radius = 0.005
    species = ALPHA_3P5MEV
    speed = particle_speed(species)
    gyro = abs(species.charge_C)*center_field/species.mass_kg
    half_length = speed/(gyro*max_normalized_larmor_radius)
    mirror_strength = (mirror_ratio-1)/(half_length*half_length)
    field(p) = (-center_field*mirror_strength*p[1]*p[3],
                -center_field*mirror_strength*p[2]*p[3],
                center_field*(1+mirror_strength*(p[3]^2-(p[1]^2+p[2]^2)/2)))
    pitches = [-1+(2i-1)/samples for i in 1:samples]
    threshold = sqrt(1-1/mirror_ratio)
    expected = [abs(pitch) > threshold ? :escaped : :reflected for pitch in pitches]
    coarse_dt = 0.04/(gyro*mirror_ratio)
    coarse_steps = ceil(Int, 5half_length/(speed*coarse_dt))
    count_matches(rows) = count(i -> rows[i] == expected[i], eachindex(expected))
    coarse, max_coarse_drift = boris_mirror_pass(field, species, half_length/8,
        half_length, speed, pitches, coarse_dt, coarse_steps)
    fine, max_fine_drift = boris_mirror_pass(field, species, half_length/8,
        half_length, speed, pitches, coarse_dt/2, 2coarse_steps)
    escaped = count(==(:escaped), fine)
    reflected = count(==(:reflected), fine)
    classified = escaped+reflected
    (;n=samples, classified, escaped, reflected, unresolved=samples-classified,
      accuracy=count_matches(fine)/samples, coarse_accuracy=count_matches(coarse)/samples,
      expected_escaped=count(==(:escaped), expected), expected_reflected=count(==(:reflected), expected),
      max_energy_drift=max(max_coarse_drift, max_fine_drift), mirror_ratio,
      dt=coarse_dt/2, steps=2coarse_steps, coarse_dt, coarse_steps, max_normalized_larmor_radius,
      center_field_T=center_field, half_length_m=half_length,
      sample_design="midpoint-stratified signed pitches with irrationally rotated gyrophases, no pitch exclusions")
end
