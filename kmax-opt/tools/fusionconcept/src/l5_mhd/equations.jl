const γ = 5.0/3.0
const γ_minus_one = γ - 1
const kelvins_per_eV = e_charge/k_B

"""Cell-averaged SI conserved densities and staggered magnetic face fluxes.

Electron internal energy is the residual after subtracting kinetic, magnetic
and ion internal energy from the evolved total energy. The ideal RK stages
use the sixth slot for the partial mass ρ*f_e and convert at the split boundaries.
"""
struct MHDState{T}
    mass::Array{T,3}
    radial_momentum::Array{T,3}
    axial_momentum::Array{T,3}
    angular_momentum::Array{T,3}
    energy::Array{T,3}
    ion_energy::Array{T,3}
    field::FaceFluxes{T}
end

function MHDState(g::CylindricalGrid, ::Type{T}=Float64) where {T}
    MHDState(ntuple(_ -> zeros(T, g.cells), 6)..., FaceFluxes(g, T))
end

@inline fluid_arrays(s::MHDState) =
    (s.mass, s.radial_momentum, s.axial_momentum, s.angular_momentum, s.energy, s.ion_energy)
@inline state_arrays(s::MHDState) = (fluid_arrays(s)..., face_arrays(s.field)...)

Base.@kwdef struct MHDPhysics
    # Resistivity (Ω m), kinematic viscosity (m²/s), and conductivity (W/m/K).
    η_min::Float64 = 1e-9
    η_max::Float64 = 1e-3
    coulomb_log::Float64 = 15.0
    η_multiplier::Float64 = 1.0
    viscosity::Float64 = 0.0
    conductivity_e::Float64 = 0.0
    conductivity_i::Float64 = 0.0
    exchange::Bool = true
    bremsstrahlung::Bool = true
    fusion_diagnostic::Bool = false
    # Positive regularization speed for the smooth Rusanov estimate.
    speed_epsilon::Float64 = 1e-3
    fuel::FuelSpec = DT_FUEL
end

function with_fuel(p::MHDPhysics,fuel::FuelSpec)
    values=NamedTuple{fieldnames(MHDPhysics)}(ntuple(i->getfield(p,i),fieldcount(MHDPhysics)))
    MHDPhysics(;merge(values,(;fuel))...)
end

function validate_physics(p::MHDPhysics)
    values = (p.η_min, p.η_max, p.coulomb_log, p.η_multiplier, p.viscosity,
              p.conductivity_e, p.conductivity_i, p.speed_epsilon)
    all(isfinite, values) && all(>=(0), values) && p.η_min <= p.η_max &&
        p.coulomb_log > 0 && p.speed_epsilon > 0 ||
        throw(ArgumentError("invalid MHD transport or Rusanov coefficients"))
    nothing
end

@inline function spitzer_resistivity(p, Te)
    raw = 1.03e-4 * p.coulomb_log * (kelvins_per_eV/Te)^1.5
    span = p.η_max - p.η_min
    p.η_multiplier * (p.η_min + span*(raw/(span + raw)))
end

@inline function thermal_sources(p, n, Te, Ti, η)
    # Electron collision frequency inferred from electrical momentum drag.
    # Multiplying by m_e/m_i cancels m_e in the electron-ion energy transfer.
    exchange_to_ions = p.exchange ? 3*(n*k_B)*(n*η*e_charge^2/p.fuel.effective_mass_kg)*(Te - Ti) : zero(Te)
    radiation = p.bremsstrahlung ? 1.69e-38*n^2*sqrt(Te/kelvins_per_eV) : zero(Te)
    exchange_to_ions, radiation
end

function dt_power_density(n, Ti,fuel::FuelSpec=DT_FUEL)
    # The public mainline API takes kelvins and owns the fit's strict domain.
    200 <= Ti/kelvins_per_eV < 100000 ||
        throw(DomainError(Ti,"ion temperature is outside the Bosch–Hale diagnostic domain (K)"))
    d=fuel.deuterium_fraction
    event_rate = (n*d)*(n*(1-d)) * FusionConceptStage01.dt_bosch_hale_reactivity_m3_s(Ti)
    event_rate * FusionConceptStage01.DT_RELEASE_ENERGY_J
end

struct Primitive{T}
    ρ::T
    v::NTuple{3,T}
    b::NTuple{3,T}
    ee::T
    ei::T
end

@inline norm2(v) = v[1]^2 + v[2]^2 + v[3]^2
@inline dot3(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
@inline pressure(q) = γ_minus_one*(q.ee + q.ei)
@inline total_pressure(q) = pressure(q) + norm2(q.b)/(2μ₀)
@inline temperature(ρ, e,fuel::FuelSpec=DT_FUEL) = γ_minus_one*(fuel.effective_mass_kg/k_B)*(e/ρ)

@inline electron_fraction(q) = q.ee/(q.ee+q.ei)

@inline primitive_at(s,g,i,j,k) = primitive_at(s,g,i,j,k,Val(false))

@inline function primitive_at(s,g,i,j,k,::Val{F}) where {F}
    ρ = s.mass[i,j,k]
    v = (s.radial_momentum[i,j,k]/ρ, s.axial_momentum[i,j,k]/ρ,
         s.angular_momentum[i,j,k]/(g.r[i]*ρ))
    b = cell_field(s.field, g, i, j, k)
    thermal = s.energy[i,j,k] - ρ*norm2(v)/2 - magnetic_energy_density(s.field,g,i,j,k)
    component = s.ion_energy[i,j,k]
    if F
        fraction = component/ρ
        return Primitive(ρ,v,b,thermal*fraction,thermal*(1-fraction))
    end
    Primitive(ρ,v,b,thermal-component,component)
end

struct PrimitiveView{F,M,Q}
    field::F
    mass::M
    primitives::Q
end

primitive_storage(g,::Type{T}) where {T} = ntuple(_ -> zeros(T,g.cells),Val(9))

@inline primitive_values(q) = (q.ρ,q.v...,q.b...,q.ee,q.ei)
@inline function primitive_at(s::PrimitiveView,g,i,j,k)
    v = ntuple(a -> s.primitives[a][i,j,k],Val(9))
    Primitive(v[1],(v[2],v[3],v[4]),(v[5],v[6],v[7]),v[8],v[9])
end

function cache_primitives!(cache,s,g,fraction_state=Val(false))
    @inbounds for idx in CartesianIndices(g.cells)
        values = primitive_values(primitive_at(s,g,Tuple(idx)...,fraction_state))
        for j in 1:9
            cache[j][idx] = values[j]
        end
    end
    PrimitiveView(s.field,s.mass,cache)
end

@inline function thermal_component(s,g,i,j,k,::Val{false})
    q = primitive_at(s,g,i,j,k)
    q.ρ*electron_fraction(q)
end

@inline thermal_component(s,g,i,j,k,::Val{true}) = primitive_at(s,g,i,j,k,Val(true)).ei

function convert_thermal_component!(dst,s,g,mode)
    dst === s || copy_state!(dst,s)
    @inbounds for idx in CartesianIndices(g.cells)
        dst.ion_energy[idx] = thermal_component(s,g,Tuple(idx)...,mode)
    end
    dst
end

function check_state(s::MHDState,g::CylindricalGrid,stage=:state,mode=Val(false))
    nr, nz, nφ = g.cells
    @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
        q = primitive_at(s,g,i,j,k,mode)
        if !(isfinite(q.ρ) && q.ρ > 0 && isfinite(q.ee) && q.ee > 0 &&
             isfinite(q.ei) && q.ei > 0 && all(isfinite, q.b) && all(isfinite, q.v))
            throw(DomainError((;stage,cell=(i,j,k), density=q.ρ, electron_energy=q.ee, ion_energy=q.ei),
                "MHD stage left the positive state domain"))
        end
    end
    nothing
end

"""Initialize fluid densities from a callable returning (ρ, v, Te, Ti).

The caller supplies the staggered field separately, so assigning fluid
temperatures does not reconstruct or modify the initial magnetic divergence.
"""
function initialize_fluid!(s::MHDState, g::CylindricalGrid, profile;fuel=DT_FUEL)
    nr, nz, nφ = g.cells
    for k in 1:nφ, j in 1:nz, i in 1:nr
        ρ, v, Te, Ti = profile(g.r[i], g.z[j], (k-0.5)*g.dφ)
        ee = ρ*(k_B/fuel.effective_mass_kg)/γ_minus_one * Te
        ei = ρ*(k_B/fuel.effective_mass_kg)/γ_minus_one * Ti
        s.mass[i,j,k] = ρ
        s.radial_momentum[i,j,k] = ρ*v[1]
        s.axial_momentum[i,j,k] = ρ*v[2]
        s.angular_momentum[i,j,k] = g.r[i]*ρ*v[3]
        s.energy[i,j,k] = ee + ei + ρ*norm2(v)/2 + magnetic_energy_density(s.field, g, i, j, k)
        s.ion_energy[i,j,k] = ei
    end
    check_state(s, g)
    s
end

@inline replace_component(v, value, direction) = ntuple(i -> i == direction ? value : v[i], 3)

@inline function with_normal_field(q, normal, direction)
    Primitive(q.ρ, q.v, replace_component(q.b, normal, direction), q.ee, q.ei)
end

@inline function conservative_tuple(q, radius)
    ρ, v = q.ρ, q.v
    energy = q.ee + q.ei + ρ*norm2(v)/2
    (ρ, ρ*v[1], ρ*v[2], radius*ρ*v[3], energy, q.ei)
end

@inline function physical_flux(q, radius, direction)
    ρ, v, b = q.ρ, q.v, q.b
    vn, bn = v[direction], b[direction]
    pt = total_pressure(q)
    advected = conservative_tuple(q, radius)
    stress = ntuple(a -> ρ*v[a]*vn - b[a]*bn/μ₀ + (a == direction ? pt : zero(pt)), 3)
    (ρ*vn, stress[1], stress[2], radius*stress[3],
     (advected[5] + pressure(q))*vn, q.ei*vn)
end

@inline function wave_bound(q, direction, epsilon)
    hypot(q.v[direction], epsilon) +
        sqrt((γ*pressure(q) + norm2(q.b)/μ₀)/q.ρ + epsilon^2)
end

@inline function smooth_signal_speed(left, right, direction, p)
    a = wave_bound(left, direction, p.speed_epsilon)
    b = wave_bound(right, direction, p.speed_epsilon)
    (a + b + hypot(a - b, p.speed_epsilon))/2
end

@inline function rusanov_flux(left,right,normal,radius,direction,p,f_left,f_right)
    l = with_normal_field(left, normal, direction)
    r = with_normal_field(right, normal, direction)
    u_l, u_r = conservative_tuple(l, radius), conservative_tuple(r, radius)
    f_l, f_r = physical_flux(l, radius, direction), physical_flux(r, radius, direction)
    speed = smooth_signal_speed(l, r, direction, p)
    # Use one mass flux for both equations. With the outgoing mass CFL
    # bound, an Euler update of ρ*f_e is a convex mixing of cell fractions.
    bulk = ntuple(a -> (f_l[a]+f_r[a]-speed*(u_r[a]-u_l[a]))/2,Val(5))
    mass_flux = bulk[1]
    # The net face flux determines the donor. The stress/energy Riemann
    # solver must not introduce a separate diffusive flux of species fraction.
    outgoing = max(mass_flux,zero(mass_flux))
    fraction_flux = outgoing*f_left+(mass_flux-outgoing)*f_right
    flux = (bulk...,fraction_flux)
    # LLF-UCT transverse induction uses the Alfvén characteristic
    # normal to this face. The fluid Riemann flux retains its fast-wave bound.
    ε = p.speed_epsilon
    a = hypot(l.v[direction],ε)+sqrt(normal^2/(μ₀*l.ρ)+ε^2)
    b = hypot(r.v[direction],ε)+sqrt(normal^2/(μ₀*r.ρ)+ε^2)
    flux,(a+b+hypot(a-b,ε))/2
end

@inline function solid_wall_flux(q, normal, radius, direction)
    wall = with_normal_field(q, normal, direction)
    pressure_wall = total_pressure(wall)
    stress = ntuple(a -> -wall.b[a]*normal/μ₀ +
        (a == direction ? pressure_wall : zero(pressure_wall)), 3)
    (zero(q.ρ), stress[1], stress[2], radius*stress[3], zero(q.ρ), zero(q.ρ))
end

@inline function ideal_electric(q)
    v, b = q.v, q.b
    (v[2]*b[3] - v[3]*b[2], v[3]*b[1] - v[1]*b[3], v[1]*b[2] - v[2]*b[1])
end

# Squaring the positive part makes the limiter C¹ at vanishing products.
@inline function limited_slope(left, center, right)
    a, b = center-left, right-center
    ratio = 2max(a*b,zero(a))/(a^2+b^2+1e-60)
    ((a+b)/2)*ratio^2
end

@inline reconstruct(a, b, c, side) = b + (side/2)*limited_slope(a,b,c)

@inline function cell_neighbors(g, i, j, k, direction)
    nr, nz, nφ = g.cells
    if direction == 1
        return (max(1,i-1),j,k), (min(nr,i+1),j,k)
    elseif direction == 2
        left = g.periodic_z ? prev_periodic(j,nz) : max(1,j-1)
        right = g.periodic_z ? next_periodic(j,nz) : min(nz,j+1)
        return (i,left,k), (i,right,k)
    end
    (i,j,prev_periodic(k,nφ)), (i,j,next_periodic(k,nφ))
end

@inline function reconstructed_primitive(s, g, i, j, k, direction, side)
    l, r = cell_neighbors(g,i,j,k,direction)
    a, b, c = primitive_at(s,g,l...), primitive_at(s,g,i,j,k), primitive_at(s,g,r...)
    ρ = reconstruct(a.ρ,b.ρ,c.ρ,side)
    v = ntuple(d -> reconstruct(a.v[d],b.v[d],c.v[d],side), 3)
    field = ntuple(d -> reconstruct(a.b[d],b.b[d],c.b[d],side), 3)
    ee = reconstruct(a.ee,b.ee,c.ee,side)
    ei = reconstruct(a.ei,b.ei,c.ei,side)
    Primitive(ρ,v,field,ee,ei)
end

@inline function reconstructed_field_jump(field, f, g, l, r, direction)
    ll = first(cell_neighbors(g,l...,direction))
    rr = last(cell_neighbors(g,r...,direction))
    a, b = field(f,g,l...), field(f,g,r...)
    slope_l = limited_slope(field(f,g,ll...),a,b)
    slope_r = limited_slope(a,b,field(f,g,rr...))
    (b-a) - (slope_l+slope_r)/2
end
