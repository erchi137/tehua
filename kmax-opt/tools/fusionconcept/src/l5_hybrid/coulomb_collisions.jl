Base.@kwdef struct Collisions
    slowing::Bool = true
    scattering::Bool = true
    fuel::MHD.FuelSpec = MHD.DT_FUEL
end
Collisions(slowing::Bool,scattering::Bool)=Collisions(slowing,scattering,MHD.DT_FUEL)
const fuel_applicability=MHD.fuel_applicability

const QUARTER_PI_EPSILON = inv(4π*SI.SI_VACUUM_PERMITTIVITY_F_M)
const ELECTRON_MASS = SI.SI_ELECTRON_MASS_KG

"""Stix coefficients for a singly charged, effective D–T ion background.

The test ion is assumed slower than thermal electrons. Ion drag tends to the
cold-ion Stix limit for fast ions. The finite ion temperature regularizes it
at low relative speed. Energy diffusion and ash assimilation are outside this
test-particle operator.
"""
@inline function stix_coefficients(species,ne,Te,logΛ,fuel=MHD.DT_FUEL)
    electrostatic = (QUARTER_PI_EPSILON*species.charge_C*MHD.e_charge)^2
    common = 4π*ne*electrostatic*logΛ/species.mass_kg
    kTe = MHD.k_B*Te
    electron = (sqrt(2ELECTRON_MASS/π)/3)*common/(kTe*sqrt(kTe))
    electron, common/fuel.effective_mass_kg, common/species.mass_kg
end

@inline function maxwellian_drag(x)
    # [erf(x) - 2x exp(-x²)/√π]/x³ with its removable limit at zero.
    if x < 0.125
        x² = x*x
        return (4/sqrt(π))*(1/3+x²*(-1/5+x²*(1/14+x²*(-1/54+x²/264))))
    end
    erf_x = collision_erf(x)
    (erf_x-2x*exp(-x*x)/sqrt(π))/(x*x*x)
end

@inline collision_erf(x::Float64) = ccall((:erf,Base.Math.libm),Float64,(Float64,),x)

@inline function ion_kernel(speed,Ti,fuel=MHD.DT_FUEL)
    thermal = sqrt(2MHD.k_B*Ti/fuel.effective_mass_kg)
    x = speed/thermal
    x >= 6 && return inv(speed^3)
    maxwellian_drag(x)/thermal^3
end

@inline function collision_rates(species,ne,Te,Ti,speed,logΛ,fuel=MHD.DT_FUEL)
    electron,ion,scatter = stix_coefficients(species,ne,Te,logΛ,fuel)
    kernel = ion_kernel(speed,Ti,fuel)
    electron,ion*kernel,scatter*kernel
end

"""Isotropic tangent-plane rotation with exact discrete l=1 decay.

The azimuth is uniform and fixed by a counter keyed to the step and marker.
The higher angular harmonics converge as the step is refined.
"""
@inline function pitch_rotate(u,cosine,sine,reference)
    speed² = boris_dot(u,u)
    (iszero(sine) || iszero(speed²)) && return u
    direction = boris_scaled(inv(sqrt(speed²)),u)
    tangent = boris_cross(direction,reference)
    if iszero(boris_dot(tangent,tangent))
        axis = abs(direction[3]) < 0.75 ? (0.0,0.0,1.0) : (1.0,0.0,0.0)
        tangent = boris_cross(direction,axis)
    end
    tangent = boris_scaled(inv(sqrt(boris_dot(tangent,tangent))),tangent)
    boris_add_scaled(boris_scaled(cosine,u),sine*sqrt(speed²),tangent)
end

@inline function scatter_pitch(u,depth,reference)
    cosine = exp(-depth)
    sine = sqrt(-expm1(-2depth))
    pitch_rotate(u,cosine,sine,reference)
end

@inline function collide(v,bulk,ne,Te,Ti,species,logΛ,settings,h,reference)
    u = boris_add_scaled(v,-1.0,bulk)
    speed = sqrt(boris_dot(u,u))
    νe,νi,νs = collision_rates(species,ne,Te,Ti,speed,logΛ,settings.fuel)
    if settings.slowing
        # The exponential midpoint update freezes the coefficients at a
        # predicted half step. The multiplier stays in [0,1] for any step.
        midpoint = speed*exp(-0.5h*(νe+νi))
        νe,νi,νs = collision_rates(species,ne,Te,Ti,midpoint,logΛ,settings.fuel)
    end
    drag = settings.slowing ? exp(-h*(νe+νi)) : 1.0
    slowed = boris_scaled(drag,u)
    scattered = settings.scattering ? scatter_pitch(slowed,h*νs,reference) : slowed
    ion_fraction = settings.slowing ? νi/(νe+νi) : zero(νi)
    boris_add_scaled(bulk,1.0,scattered),ion_fraction
end

# SplitMix64, used as a counter permutation, gives the same common random
# numbers for serial, threaded and replayed trajectories.
@inline function counter_uniform(x)
    x = (x ⊻ (x >> 30))*0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27))*0x94d049bb133111eb
    x = x ⊻ (x >> 31)
    Float64(x >> 11)*0x1p-53
end

@inline function scattering_reference(seed,step,marker)
    counter = (seed ⊻ UInt64(step)*0xd1b54a32d192ed03 ⊻ UInt64(marker))*0x9e3779b97f4a7c15
    pitch = 2counter_uniform(counter)-1
    azimuth = 2π*counter_uniform(counter+0x9e3779b97f4a7c15)
    Orbits.boris_direction(pitch,azimuth)
end
