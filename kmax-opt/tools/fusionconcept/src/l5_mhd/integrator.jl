"""Wall temperature and effective heat transfer coefficients (W/m²/K).

Radial and finite axial walls are impenetrable with free tangential slip. The
electromagnetic drive specifies the tangential outer radial electric field.
"""
Base.@kwdef struct ThermalWall
    temperature::Float64 = 0.0
    electron_transfer::Float64 = 0.0
    ion_transfer::Float64 = 0.0
end

struct ZeroDrive end
@inline (::ZeroDrive)(z, φ, t) = (0.0, 0.0)

struct MHDWorkspace{T}
    flux::NTuple{6,FaceFluxes{T}}
    speed::FaceFluxes{T}
    emf::EdgeVoltages{T}
    poynting::FaceFluxes{T}
    wall_heat::FaceFluxes{T}
    primitives::NTuple{9,Array{T,3}}
    slope::MHDState{T}
    first::MHDState{T}
    second::MHDState{T}
    diffusion_origin::MHDState{T}
    diffusion_slope::MHDState{T}
    diffusion_first::MHDState{T}
    diffusion_second::MHDState{T}
    split_state::MHDState{T}
    accepted_state::MHDState{T}
    hyper_origin::MHDState{T}
    hyper_endpoint::MHDState{T}
    hyper_checkpoints::NTuple{7,MHDState{T}}
    hyper_cotangents::NTuple{2,MHDState{T}}
end

function MHDWorkspace(g, ::Type{T}=Float64) where {T}
    MHDWorkspace(ntuple(_ -> FaceFluxes(g, T), 6),
        FaceFluxes(g,T),EdgeVoltages(g,T),
        FaceFluxes(g, T), FaceFluxes(g, T),
        primitive_storage(g,T),ntuple(_ -> MHDState(g,T),11)...,
        ntuple(_ -> MHDState(g,T),Val(7)),ntuple(_ -> MHDState(g,T),Val(2)))
end

"""Signed wall exchanges into the domain and positive integrated losses."""
struct MHDLedger{T}
    mass::T
    axial_momentum::T
    angular_momentum::T
    fluid_energy::T
    poynting::T
    wall_heat::T
    radiation::T
    ohmic::T
    ohmic_quadrature::T
    fusion_diagnostic::T
    drive_input::T
    numerical_floor_injection_J::T
end

@inline function MHDLedger(::Type{T}=Float64) where {T}
    z = zero(T)
    MHDLedger(z,z,z,z,z,z,z,z,z,z,z,z)
end
@inline ledger_values(x::MHDLedger) = (x.mass, x.axial_momentum, x.angular_momentum, x.fluid_energy,
    x.poynting, x.wall_heat, x.radiation, x.ohmic, x.ohmic_quadrature, x.fusion_diagnostic, x.drive_input,
    x.numerical_floor_injection_J)
@inline Base.:+(x::MHDLedger, y::MHDLedger) = MHDLedger(map(+, ledger_values(x), ledger_values(y))...)
@inline Base.:*(a::Real, x::MHDLedger) = MHDLedger(map(v -> a*v, ledger_values(x))...)

@inline function write_face!(w, direction, i, j, k, flux,area,speed)
    @inbounds for f in 1:6
        face_arrays(w.flux[f])[direction][i,j,k] = area*flux[f]
    end
    @inbounds face_arrays(w.speed)[direction][i,j,k] = speed
    nothing
end

@inline function axial_neighbors(j, nz, periodic)
    jm = j == 1 ? nz : j-1
    jp = j == nz+1 ? 1 : j
    if periodic
        return jm, jp
    end
    max(1, j-1), min(nz, j)
end

@inline face_area(g, i, ::Val{1}) = g.area_r[i]
@inline face_area(g, i, ::Val{2}) = g.area_z[i]
@inline face_area(g, i, ::Val{3}) = g.area_φ

@inline function wall_primitive(boundary,interior)
    # A one-sided trace accounts for the magnetic-pressure gradient in the
    # driven layer. The thermal extrapolant has the same linear limit and
    # stays positive for arbitrarily steep gradients.
    b = ntuple(d -> (3boundary.b[d]-interior.b[d])/2,Val(3))
    ee = 2boundary.ee*(boundary.ee/(boundary.ee+interior.ee))
    ei = 2boundary.ei*(boundary.ei/(boundary.ei+interior.ei))
    Primitive(boundary.ρ,boundary.v,b,ee,ei)
end

@inline function ideal_face(s,g,p,i,j,k,::Val{1})
    nr = g.cells[1]
    normal, radius = radial_field(s.field,g,i,j,k), g.rf[i]
    if i == 1 || i == nr+1
        boundary = i == 1 ? 1 : nr
        interior = i == 1 ? min(2,nr) : max(1,nr-1)
        q = wall_primitive(primitive_at(s,g,boundary,j,k),primitive_at(s,g,interior,j,k))
        return solid_wall_flux(q,normal,radius,1),zero(normal)
    end
    left = reconstructed_primitive(s,g,i-1,j,k,1,1)
    right = reconstructed_primitive(s,g,i,j,k,1,-1)
    rusanov_flux(left,right,normal,radius,1,p,
        electron_fraction(primitive_at(s,g,i-1,j,k)),electron_fraction(primitive_at(s,g,i,j,k)))
end

@inline function ideal_face(s,g,p,i,j,k,::Val{2})
    nz = g.cells[2]
    normal, radius = axial_field(s.field,g,i,j,k), g.r[i]
    jm, jp = axial_neighbors(j,nz,g.periodic_z)
    if !g.periodic_z && (j == 1 || j == nz+1)
        interior = j == 1 ? min(2,nz) : max(1,nz-1)
        q = wall_primitive(primitive_at(s,g,i,jm,k),primitive_at(s,g,i,interior,k))
        return solid_wall_flux(q,normal,radius,2),zero(normal)
    end
    left = reconstructed_primitive(s,g,i,jm,k,2,1)
    right = reconstructed_primitive(s,g,i,jp,k,2,-1)
    rusanov_flux(left,right,normal,radius,2,p,
        electron_fraction(primitive_at(s,g,i,jm,k)),electron_fraction(primitive_at(s,g,i,jp,k)))
end

@inline function ideal_face(s,g,p,i,j,k,::Val{3})
    km = prev_periodic(k,g.cells[3])
    normal = azimuthal_field(s.field,g,i,j,k)
    left = reconstructed_primitive(s,g,i,j,km,3,1)
    right = reconstructed_primitive(s,g,i,j,k,3,-1)
    rusanov_flux(left,right,normal,g.r[i],3,p,
        electron_fraction(primitive_at(s,g,i,j,km)),electron_fraction(primitive_at(s,g,i,j,k)))
end

function ideal_direction!(w,s,g,p,direction::Val{D}) where {D}
    @inbounds for idx in CartesianIndices(face_arrays(w.speed)[D])
        i,j,k = Tuple(idx)
        flux,speed = ideal_face(s,g,p,i,j,k,direction)
        write_face!(w,D,i,j,k,flux,face_area(g,i,direction),speed)
    end
    nothing
end

function ideal_faces!(w,s,g,p)
    ideal_direction!(w,s,g,p,Val(1))
    ideal_direction!(w,s,g,p,Val(2))
    g.cells[3] > 1 && ideal_direction!(w,s,g,p,Val(3))
    nothing
end

@inline electric_component(s, g, component, i, j, k) =
    ideal_electric(primitive_at(s, g, i,j,k))[component]

@inline edge_arrays(e::EdgeVoltages) = (e.r,e.z,e.φ)

"""Local Lax–Friedrichs UCT edge electric field with transverse Alfvén/contact bounds."""
@inline function ideal_edge(s,a,g,i,j,k,::Val{1})
    nz,nφ = g.cells[2],g.cells[3]
    !g.periodic_z && (j == 1 || j == nz+1) && return zero(eltype(s.mass))
    km = prev_periodic(k,nφ)
    jm,jp = axial_neighbors(j,nz,g.periodic_z)
    if nφ == 1
        centered = (electric_component(s,g,1,i,jm,k)+electric_component(s,g,1,i,jp,k))/2
        jump = reconstructed_field_jump(azimuthal_field,s.field,g,(i,jm,k),(i,jp,k),2)
        return g.dr*(centered-a.z[i,j,k]*jump/2)
    end
    centered = (electric_component(s,g,1,i,jm,km) + electric_component(s,g,1,i,jm,k) +
        electric_component(s,g,1,i,jp,km) + electric_component(s,g,1,i,jp,k))/4
    f = s.field
    axial_jump = reconstructed_field_jump(azimuthal_field,f,g,(i,jm,k),(i,jp,k),2)
    azimuthal_jump = reconstructed_field_jump(axial_field,f,g,(i,j,km),(i,j,k),3)
    g.dr*(centered - (a.z[i,j,km]+a.z[i,j,k])*axial_jump/4 +
        (a.φ[i,jm,k]+a.φ[i,jp,k])*azimuthal_jump/4)
end

@inline function ideal_edge(s,a,g,i,j,k,::Val{2})
    nr,nφ = g.cells[1],g.cells[3]
    (i == 1 || i == nr+1) && return zero(eltype(s.mass))
    km = prev_periodic(k,nφ)
    if nφ == 1
        centered = (electric_component(s,g,2,i-1,j,k)+electric_component(s,g,2,i,j,k))/2
        jump = reconstructed_field_jump(azimuthal_field,s.field,g,(i-1,j,k),(i,j,k),1)
        return g.dz*(centered+a.r[i,j,k]*jump/2)
    end
    centered = (electric_component(s,g,2,i-1,j,km) + electric_component(s,g,2,i,j,km) +
        electric_component(s,g,2,i-1,j,k) + electric_component(s,g,2,i,j,k))/4
    f = s.field
    radial_jump = reconstructed_field_jump(azimuthal_field,f,g,(i-1,j,k),(i,j,k),1)
    azimuthal_jump = reconstructed_field_jump(radial_field,f,g,(i,j,km),(i,j,k),3)
    g.dz*(centered + (a.r[i,j,k]+a.r[i,j,km])*radial_jump/4 -
        (a.φ[i-1,j,k]+a.φ[i,j,k])*azimuthal_jump/4)
end

@inline function ideal_edge(s,a,g,i,j,k,::Val{3})
    nr,nz,nφ = g.cells
    (i == 1 || i == nr+1 || (!g.periodic_z && (j == 1 || j == nz+1))) &&
        return zero(eltype(s.mass))
    jm,jp = axial_neighbors(j,nz,g.periodic_z)
    centered = (electric_component(s,g,3,i-1,jm,k) + electric_component(s,g,3,i,jm,k) +
        electric_component(s,g,3,i-1,jp,k) + electric_component(s,g,3,i,jp,k))/4
    f = s.field
    radial_jump = reconstructed_field_jump(axial_field,f,g,(i-1,j,k),(i,j,k),1)
    axial_jump = reconstructed_field_jump(radial_field,f,g,(i,jm,k),(i,jp,k),2)
    g.length_φ[i]*(centered - (a.r[i,jm,k]+a.r[i,jp,k])*radial_jump/4 +
        (a.z[i-1,j,k]+a.z[i,j,k])*axial_jump/4)
end

function ideal_edge_direction!(out,s,speed,g,direction::Val{D}) where {D}
    @inbounds for idx in CartesianIndices(out)
        i,j,k = Tuple(idx)
        out[idx] = ideal_edge(s,speed,g,i,j,k,direction)
    end
    nothing
end

function ideal_edges!(w,s,g)
    ideal_edge_direction!(w.emf.r,s,w.speed,g,Val(1))
    ideal_edge_direction!(w.emf.z,s,w.speed,g,Val(2))
    ideal_edge_direction!(w.emf.φ,s,w.speed,g,Val(3))
    nothing
end

@inline function outward_difference(f, g, i, j, k)
    kp = next_periodic(k, g.cells[3])
    (f.r[i+1,j,k] - f.r[i,j,k]) + (f.z[i,j+1,k] - f.z[i,j,k]) +
        (f.φ[i,j,kp] - f.φ[i,j,k])
end

function boundary_inflow(f, g)
    nr, nz, nφ = g.cells
    total = zero(eltype(f.r))
    @inbounds for k in 1:nφ
        for j in 1:nz
            total += f.r[1,j,k] - f.r[nr+1,j,k]
        end
        if !g.periodic_z
            for i in 1:nr
                total += f.z[i,1,k] - f.z[i,nz+1,k]
            end
        end
    end
    total
end

function hyperbolic_rhs!(w, s, g, p)
    cached = cache_primitives!(w.primitives,s,g,Val(true))
    ideal_faces!(w,cached,g,p)
    ideal_edges!(w,cached,g)
    # CT and total-energy transport use the same discrete electric field.
    # The Rusanov energy face flux carries the fluid enthalpy and kinetic term.
    poynting_faces!(w.poynting,s.field,w.emf,g)
    slope = w.slope
    faraday!(slope.field, w.emf, g)
    nr, nz, nφ = g.cells
    rhs = fluid_arrays(slope)
    @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
        inv_volume = inv(g.volume[i])
        for a in 1:6
            rhs[a][i,j,k] = -outward_difference(w.flux[a], g, i,j,k)*inv_volume
        end
        rhs[5][i,j,k] -= outward_difference(w.poynting,g,i,j,k)*inv_volume
        rhs[2][i,j,k] += hyperbolic_radial_source(cached,g,i,j,k)
    end
    z = zero(eltype(s.mass))
    MHDLedger(boundary_inflow(w.flux[1],g), boundary_inflow(w.flux[3],g),
        boundary_inflow(w.flux[4],g),boundary_inflow(w.flux[5],g),
        boundary_inflow(w.poynting,g),z,z,z,z,z,z,z)
end

@inline function hyperbolic_radial_source(s,g,i,j,k)
    q = primitive_at(s,g,i,j,k)
    # Cylindrical radial component of divergence of the momentum tensor.
    hoop = total_pressure(q) + q.ρ*q.v[3]^2 - q.b[3]^2/μ₀
    hoop*(g.area_r[i+1]-g.area_r[i])/g.volume[i]
end

function copy_state!(dst, src)
    targets, sources = state_arrays(dst), state_arrays(src)
    for a in eachindex(targets)
        copyto!(targets[a], sources[a])
    end
    dst
end

function update_state!(dst, base, h, rhs)
    targets, states, rates = state_arrays(dst), state_arrays(base), state_arrays(rhs)
    for a in eachindex(targets)
        target, state, rate = targets[a], states[a], rates[a]
        @inbounds for index in eachindex(target)
            target[index] = state[index] + h*rate[index]
        end
    end
    dst
end

function hyperbolic_stages!(w,s,g,p,dt)
    initial = convert_thermal_component!(w.hyper_origin,s,g,Val(false))
    a = hyperbolic_rhs!(w,initial,g,p)
    update_state!(w.first,initial,dt,w.slope)
    check_state(w.first,g,:ssprk2_euler,Val(true))
    b = hyperbolic_rhs!(w, w.first, g, p)
    update_state!(w.second, w.first, dt, w.slope)
    targets, states, trial = state_arrays(w.hyper_endpoint),state_arrays(initial),state_arrays(w.second)
    for i in eachindex(targets)
        a_out, a_in, a_trial = targets[i], states[i], trial[i]
        @inbounds for index in eachindex(a_out)
            # Increment form avoids scaling away the original CT constraint.
            a_out[index] = a_in[index] + (a_trial[index]-a_in[index])/2
        end
    end
    check_state(w.hyper_endpoint,g,:ssprk2_accepted,Val(true))
    (dt/2)*(a+b)
end

function hyperbolic_subdivision(s,g,p,dt)
    # The LLF outgoing-mass CFL gives an admissible forward-Euler mixture.
    # Reserve the SSP stage margin in the rarefied, strongly driven layer.
    @inbounds for idx in CartesianIndices(g.cells)
        i,j,k = Tuple(idx)
        q = primitive_at(s,g,i,j,k)
        rate = wave_bound(q,1,p.speed_epsilon)/g.dr + wave_bound(q,2,p.speed_epsilon)/g.dz
        if g.cells[3] > 1
            rate += wave_bound(q,3,p.speed_epsilon)/(g.r[i]*g.dφ)
        end
        dt*rate > 0.5 && return true
    end
    false
end

function trial_hyperbolic_stages!(w,s,g,p,dt)
    try
        hyperbolic_stages!(w,s,g,p,dt)
    catch err
        err isa DomainError || rethrow()
        nothing
    end
end

function prepare_hyperbolic!(w,s,g,p,dt)
    first_count = hyperbolic_subdivision(s,g,p,dt) ? 2 : 1
    for count in (1,2,4,8)
        count < first_count && continue
        local_state = s
        ledger = MHDLedger(eltype(s.mass))
        completed = true
        for j in 1:count
            trial = trial_hyperbolic_stages!(w,local_state,g,p,dt/count)
            if trial === nothing
                completed = false
                break
            end
            ledger += trial
            if j < count
                local_state = convert_thermal_component!(w.hyper_checkpoints[j],
                    w.hyper_endpoint,g,Val(true))
            end
        end
        completed && return ledger,count
    end
    # Replay the exhausted subdivision to preserve the physical cell/stage
    # in the error. No state is accepted from a failed forward update.
    local_state = s
    for j in 1:8
        hyperbolic_stages!(w,local_state,g,p,dt/8)
        if j < 8
            local_state = convert_thermal_component!(w.hyper_checkpoints[j],
                w.hyper_endpoint,g,Val(true))
        end
    end
    error("inconsistent ideal-step acceptance on replay")
end

function hyperbolic_step!(dst,s,w,g,p,dt)
    ledger,_ = prepare_hyperbolic!(w,s,g,p,dt)
    # The ideal split shares numerical shock heating in the advected
    # species proportions. Explicit viscous heating goes to ions.
    convert_thermal_component!(dst,w.hyper_endpoint,g,Val(true))
    ledger
end

@inline electron_temperature(q,fuel::FuelSpec=DT_FUEL) = temperature(q.ρ,q.ee,fuel)
@inline ion_temperature(q,fuel::FuelSpec=DT_FUEL) = temperature(q.ρ,q.ei,fuel)
@inline cell_resistivity(s, g, p, i, j, k) =
    spitzer_resistivity(p, electron_temperature(primitive_at(s,g,i,j,k),p.fuel))

"""Magnetic current is the dual circulation of B/μ₀ around a primal edge."""
@inline function resistive_edge(s,g,p,drive,time,i,j,k,::Val{1})
    nz,nφ = g.cells[2],g.cells[3]
    z = zero(eltype(s.mass))
    !g.periodic_z && (j == 1 || j == nz+1) && return z,z
    jm,jp = axial_neighbors(j,nz,g.periodic_z)
    km,f = prev_periodic(k,nφ),s.field
    current = ((axial_field(f,g,i,j,k)-axial_field(f,g,i,j,km))/(g.r[i]*g.dφ) -
        (azimuthal_field(f,g,i,jp,k)-azimuthal_field(f,g,i,jm,k))/g.dz)/μ₀
    η = (cell_resistivity(s,g,p,i,jm,k)+cell_resistivity(s,g,p,i,jp,k) +
        cell_resistivity(s,g,p,i,jm,km)+cell_resistivity(s,g,p,i,jp,km))/4
    g.dr*η*current, j <= nz ? η*current^2*g.volume[i] : z
end

@inline function axis_resistive_edge(s,g,p,j)
    nφ = g.cells[3]
    tangential, resistivity = zero(eltype(s.mass)), zero(eltype(s.mass))
    @inbounds for k in 1:nφ
        tangential += azimuthal_field(s.field,g,1,j,k)
        resistivity += cell_resistivity(s,g,p,1,j,k)
    end
    current = 2tangential/(μ₀*g.r[1]*nφ)
    η = resistivity/nφ
    g.dz*η*current, η*current^2*(π*g.r[1]^2*g.dz)
end

@inline function outer_wall_resistivity(s,g,p,j,k,::Val{2})
    nr,_,nφ = g.cells
    km = prev_periodic(k,nφ)
    (cell_resistivity(s,g,p,nr,j,km) + cell_resistivity(s,g,p,nr,j,k))/2
end

@inline function outer_wall_resistivity(s,g,p,j,k,::Val{3})
    nr,nz,_ = g.cells
    jm,jp = axial_neighbors(j,nz,g.periodic_z)
    (cell_resistivity(s,g,p,nr,jm,k) + cell_resistivity(s,g,p,nr,jp,k))/2
end

@inline function tangential_current(f,g,i,j,k,::Val{2})
    km = prev_periodic(k,g.cells[3])
    ((g.r[i]*azimuthal_field(f,g,i,j,k)-g.r[i-1]*azimuthal_field(f,g,i-1,j,k))/
        (g.rf[i]*g.dr) -
        (radial_field(f,g,i,j,k)-radial_field(f,g,i,j,km))/(g.rf[i]*g.dφ))/μ₀
end

@inline function tangential_current(f,g,i,j,k,::Val{3})
    jm,jp = axial_neighbors(j,g.cells[2],g.periodic_z)
    ((radial_field(f,g,i,jp,k)-radial_field(f,g,i,jm,k))/g.dz -
        (axial_field(f,g,i,j,k)-axial_field(f,g,i-1,j,k))/g.dr)/μ₀
end

@inline function outer_wall_joule(s,g,p,j,k,direction)
    nr = g.cells[1]
    # With one radial cell there is no resolved interior tangential current.
    nr == 1 && return zero(eltype(s.mass))
    current = tangential_current(s.field,g,nr,j,k,direction)
    η = outer_wall_resistivity(s,g,p,j,k,direction)
    η*current^2*g.area_r[end]*(g.dr/2)
end

@inline function resistive_edge(s,g,p,drive,time,i,j,k,::Val{2})
    nr,nφ = g.cells[1],g.cells[3]
    z = zero(eltype(s.mass))
    if i == 1
        g.rf[1] > 0 && return z,z
        emf,power = axis_resistive_edge(s,g,p,j)
        return emf, k == 1 ? power : z
    elseif i == nr+1
        electric = drive(g.z[j],(k-1)*g.dφ,time)[1]
        return g.dz*electric,outer_wall_joule(s,g,p,j,k,Val(2))
    end
    km = prev_periodic(k,nφ)
    current = tangential_current(s.field,g,i,j,k,Val(2))
    η = (cell_resistivity(s,g,p,i,j,k)+cell_resistivity(s,g,p,i-1,j,k) +
        cell_resistivity(s,g,p,i,j,km)+cell_resistivity(s,g,p,i-1,j,km))/4
    g.dz*η*current, η*current^2*g.area_r[i]*g.dr
end

@inline function resistive_edge(s,g,p,drive,time,i,j,k,::Val{3})
    nr,nz = g.cells[1],g.cells[2]
    z = zero(eltype(s.mass))
    (i == 1 || (!g.periodic_z && (j == 1 || j == nz+1))) && return z,z
    if i == nr+1
        electric = drive(g.zf[j],(k-0.5)*g.dφ,time)[2]
        power = j <= nz ? outer_wall_joule(s,g,p,j,k,Val(3)) : z
        return g.length_φ[i]*electric,power
    end
    jm,jp = axial_neighbors(j,nz,g.periodic_z)
    current = tangential_current(s.field,g,i,j,k,Val(3))
    η = (cell_resistivity(s,g,p,i-1,jm,k)+cell_resistivity(s,g,p,i,jm,k) +
        cell_resistivity(s,g,p,i-1,jp,k)+cell_resistivity(s,g,p,i,jp,k))/4
    g.length_φ[i]*η*current, j <= nz ? η*current^2*g.area_r[i]*g.dr : z
end

function resistive_edge_direction!(out,s,g,p,drive::D,time,direction) where {D}
    ohmic = zero(eltype(s.mass))
    @inbounds for idx in CartesianIndices(out)
        i,j,k = Tuple(idx)
        voltage,power = resistive_edge(s,g,p,drive,time,i,j,k,direction)
        out[idx] = voltage
        ohmic += power
    end
    ohmic
end

function resistive_edges!(w,s,g,p,drive::D,time) where {D}
    a = resistive_edge_direction!(w.emf.r,s,g,p,drive,time,Val(1))
    b = resistive_edge_direction!(w.emf.z,s,g,p,drive,time,Val(2))
    c = resistive_edge_direction!(w.emf.φ,s,g,p,drive,time,Val(3))
    a+b+c
end

@inline function outer_wall_tangential(f,g,j,k,::Val{3})
    nr = g.cells[1]
    outer = axial_field(f,g,nr,j,k)
    nr == 1 && return outer
    inner = axial_field(f,g,nr-1,j,k)
    (3outer-inner)/2
end

@inline function outer_wall_tangential(f,g,j,k,::Val{2})
    nr = g.cells[1]
    outer = g.r[nr]*azimuthal_field(f,g,nr,j,k)
    nr == 1 && return outer
    inner = g.r[nr-1]*azimuthal_field(f,g,nr-1,j,k)
    (3outer-inner)/2
end

@inline function outer_wall_poynting(f,g,j,k,ez_l,ez_r,eφ_l,eφ_r)
    kp = next_periodic(k,g.cells[3])
    bzl = outer_wall_tangential(f,g,j,k,Val(3))
    bzr = outer_wall_tangential(f,g,j+1,k,Val(3))
    rbφl = outer_wall_tangential(f,g,j,k,Val(2))
    rbφr = outer_wall_tangential(f,g,j,kp,Val(2))
    (g.dz*(eφ_l*bzl+eφ_r*bzr) - g.dφ*(ez_l*rbφl+ez_r*rbφr))/(2μ₀)
end

"""Oriented Poynting power from the same edge voltages used by CT.

The outer trace is linear in the two adjacent magnetic states. The
resistive half-cell loss is evaluated separately from the interior curl.
"""
@inline function poynting_face(f,e,g,i,j,k,::Val{1})
    g.rf[i] == 0 && return zero(eltype(f.r))
    kp = next_periodic(k,g.cells[3])
    if i == g.cells[1]+1
        return outer_wall_poynting(f,g,j,k,e.z[i,j,k],e.z[i,j,kp],e.φ[i,j,k],e.φ[i,j+1,k])
    end
    l,r = max(1,i-1),min(g.cells[1],i)
    bzl = (axial_field(f,g,l,j,k)+axial_field(f,g,r,j,k))/2
    bzr = (axial_field(f,g,l,j+1,k)+axial_field(f,g,r,j+1,k))/2
    φ_l = (g.r[l]*azimuthal_field(f,g,l,j,k)+g.r[r]*azimuthal_field(f,g,r,j,k))/2
    φ_r = (g.r[l]*azimuthal_field(f,g,l,j,kp)+g.r[r]*azimuthal_field(f,g,r,j,kp))/2
    (g.dz*(e.φ[i,j,k]*bzl + e.φ[i,j+1,k]*bzr) -
        g.dφ*(e.z[i,j,k]*φ_l + e.z[i,j,kp]*φ_r))/(2μ₀)
end

@inline function poynting_face(f,e,g,i,j,k,::Val{2})
    kp = next_periodic(k,g.cells[3])
    l,r = axial_neighbors(j,g.cells[2],g.periodic_z)
    bφl = (azimuthal_field(f,g,i,l,k)+azimuthal_field(f,g,i,r,k))/2
    bφr = (azimuthal_field(f,g,i,l,kp)+azimuthal_field(f,g,i,r,kp))/2
    brl = (radial_field(f,g,i,l,k)+radial_field(f,g,i,r,k))/2
    brr = (radial_field(f,g,i+1,l,k)+radial_field(f,g,i+1,r,k))/2
    (g.r[i]*g.dφ*(e.r[i,j,k]*bφl+e.r[i,j,kp]*bφr) -
        g.dr*(e.φ[i,j,k]*brl+e.φ[i+1,j,k]*brr))/(2μ₀)
end

@inline function poynting_face(f,e,g,i,j,k,::Val{3})
    km = prev_periodic(k,g.cells[3])
    brl = (radial_field(f,g,i,j,km)+radial_field(f,g,i,j,k))/2
    brr = (radial_field(f,g,i+1,j,km)+radial_field(f,g,i+1,j,k))/2
    bzl = (axial_field(f,g,i,j,km)+axial_field(f,g,i,j,k))/2
    bzr = (axial_field(f,g,i,j+1,km)+axial_field(f,g,i,j+1,k))/2
    (g.dr*(e.z[i,j,k]*brl+e.z[i+1,j,k]*brr) -
        g.dz*(e.r[i,j,k]*bzl+e.r[i,j+1,k]*bzr))/(2μ₀)
end

function poynting_direction!(out,f,e,g,direction)
    @inbounds for idx in CartesianIndices(out)
        i,j,k = Tuple(idx)
        out[idx] = poynting_face(f,e,g,i,j,k,direction)
    end
    nothing
end

function poynting_faces!(out,f,e,g)
    poynting_direction!(out.r,f,e,g,Val(1))
    poynting_direction!(out.z,f,e,g,Val(2))
    poynting_direction!(out.φ,f,e,g,Val(3))
    nothing
end

@inline function driven_wall_power_face(f,g,drive,time,j,k)
    _,nz,nφ = g.cells
    kp = next_periodic(k,nφ)
    z = g.z[j]
    φ_mid = (k-0.5)*g.dφ
    ez_l = g.dz*drive(z,(k-1)*g.dφ,time)[1]
    ez_r = g.dz*drive(z,(kp-1)*g.dφ,time)[1]
    eφ_l = !g.periodic_z && j == 1 ? 0.0 : g.length_φ[end]*drive(g.zf[j],φ_mid,time)[2]
    eφ_r = !g.periodic_z && j == nz ? 0.0 : g.length_φ[end]*drive(g.zf[j+1],φ_mid,time)[2]
    -outer_wall_poynting(f,g,j,k,ez_l,ez_r,eφ_l,eφ_r)
end

function driven_wall_power(f,g,drive::D,time) where {D}
    _,nz,nφ = g.cells
    power = zero(eltype(f.r))
    @inbounds for k in 1:nφ, j in 1:nz
        power += driven_wall_power_face(f,g,drive,time,j,k)
    end
    power
end

@inline function velocity_derivative(s, g, i, j, k, direction)
    l, r = cell_neighbors(g,i,j,k,direction)
    spacing = if direction == 1
        max(1,r[1]-l[1])*g.dr
    elseif direction == 2
        g.periodic_z ? 2g.dz : max(1,r[2]-l[2])*g.dz
    else
        2g.r[i]*g.dφ
    end
    v_l, v_r = primitive_at(s,g,l...).v, primitive_at(s,g,r...).v
    ntuple(a -> (v_r[a]-v_l[a])/spacing, 3)
end

@inline function viscous_stress(s, g, p, l, r, ql, qr, radius, direction)
    # Symmetric trace-free Newtonian stress in an orthonormal cylindrical basis.
    v = ntuple(a -> (ql.v[a]+qr.v[a])/2, 3)
    gradients = ntuple(3) do d
        if d == direction
            distance = d == 1 ? g.dr : d == 2 ? g.dz : radius*g.dφ
            return ntuple(a -> (qr.v[a]-ql.v[a])/distance, 3)
        end
        a = velocity_derivative(s,g,l...,d)
        b = velocity_derivative(s,g,r...,d)
        ntuple(i -> (a[i]+b[i])/2, 3)
    end
    azimuthal = gradients[3]
    covariant = (gradients[1], gradients[2],
        (azimuthal[1]-v[3]/radius, azimuthal[2], azimuthal[3]+v[1]/radius))
    trace = (covariant[1][1] + covariant[2][2] + covariant[3][3])/3
    μ = p.viscosity*(ql.ρ+qr.ρ)/2
    stress = ntuple(a -> μ*(covariant[direction][a]+covariant[a][direction] -
        (a == direction ? 2trace : zero(trace))), 3)
    stress, v
end

@inline function transport_face(s,g,p,wall,l,r,radius,direction,side)
    ql, qr = primitive_at(s,g,l...), primitive_at(s,g,r...)
    Te_l, Ti_l = electron_temperature(ql,p.fuel), ion_temperature(ql,p.fuel)
    Te_r, Ti_r = electron_temperature(qr,p.fuel), ion_temperature(qr,p.fuel)
    if side == 0
        distance = direction == 1 ? g.dr : direction == 2 ? g.dz : radius*g.dφ
        qe = -p.conductivity_e*(Te_r-Te_l)/distance
        qi = -p.conductivity_i*(Ti_r-Ti_l)/distance
    else
        qe = side*wall.electron_transfer*(Te_l-wall.temperature)
        qi = side*wall.ion_transfer*(Ti_l-wall.temperature)
    end
    if side == 0 && p.viscosity != 0
        stress, v = viscous_stress(s,g,p,l,r,ql,qr,radius,direction)
        work = -dot3(v, stress)
    else
        z = zero(ql.ρ)
        stress, work = (z,z,z), z
    end
    flux = (zero(qe), -stress[1], -stress[2], -radius*stress[3], qe+qi+work, qi)
    flux, qe+qi
end

@inline function transport_face(s,g,p,wall,i,j,k,::Val{1})
    nr = g.cells[1]
    side = i == 1 ? -1 : i == nr+1 ? 1 : 0
    l, r = (max(1,i-1),j,k), (min(nr,i),j,k)
    transport_face(s,g,p,wall,l,r,g.rf[i],1,side)
end

@inline function transport_face(s,g,p,wall,i,j,k,::Val{2})
    nz = g.cells[2]
    side = g.periodic_z ? 0 : j == 1 ? -1 : j == nz+1 ? 1 : 0
    jm, jp = axial_neighbors(j,nz,g.periodic_z)
    transport_face(s,g,p,wall,(i,jm,k),(i,jp,k),g.r[i],2,side)
end

@inline function transport_face(s,g,p,wall,i,j,k,::Val{3})
    km = prev_periodic(k,g.cells[3])
    transport_face(s,g,p,wall,(i,j,km),(i,j,k),g.r[i],3,0)
end

function diffusion_direction!(w,s,g,p,wall,direction::Val{D}) where {D}
    heat = face_arrays(w.wall_heat)[D]
    @inbounds for idx in CartesianIndices(heat)
        i,j,k = Tuple(idx)
        flux, thermal = transport_face(s,g,p,wall,i,j,k,direction)
        area = face_area(g,i,direction)
        z = zero(thermal)
        write_face!(w,D,i,j,k,flux,area,z)
        heat[idx] = area*thermal
    end
    nothing
end

function diffusion_faces!(w, s, g, p, wall)
    diffusion_direction!(w,s,g,p,wall,Val(1))
    diffusion_direction!(w,s,g,p,wall,Val(2))
    diffusion_direction!(w,s,g,p,wall,Val(3))
    nothing
end

function diffusion_rhs!(slope, w, s, g, p, wall, drive::D, time) where {D}
    cached = cache_primitives!(w.primitives,s,g)
    joule = resistive_edges!(w,cached,g,p,drive,time)
    poynting_faces!(w.poynting,s.field,w.emf,g)
    diffusion_faces!(w,cached,g,p,wall)
    faraday!(slope.field,w.emf,g)
    nr, nz, nφ = g.cells
    radiation, fusion = zero(eltype(s.mass)), zero(eltype(s.mass))
    rhs = fluid_arrays(slope)
    @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
        inv_volume = inv(g.volume[i])
        for a in 1:6
            rhs[a][i,j,k] = -outward_difference(w.flux[a],g,i,j,k)*inv_volume
        end
        base = ntuple(a -> rhs[a][i,j,k],6)
        heat = outward_difference(w.wall_heat,g,i,j,k)*inv_volume
        sources, brem, release = diffusion_sources(cached,g,p,i,j,k,base,heat)
        rhs[2][i,j,k] += sources[1]
        rhs[5][i,j,k] -= outward_difference(w.poynting,g,i,j,k)*inv_volume + brem
        rhs[6][i,j,k] += sources[2]
        radiation += brem*g.volume[i]
        fusion += release*g.volume[i]
    end
    magnetic_power = boundary_inflow(w.poynting,g)
    z = zero(magnetic_power)
    MHDLedger(z,boundary_inflow(w.flux[3],g),boundary_inflow(w.flux[4],g),z,magnetic_power,
        -boundary_inflow(w.wall_heat,g),radiation,z,joule,fusion,z,z)
end

@inline function diffusion_sources(s,g,p,i,j,k,base,heat_divergence)
    q = primitive_at(s,g,i,j,k)
    radial_source, viscous_heating = zero(q.ρ), zero(q.ρ)
    if p.viscosity != 0
        radial = velocity_derivative(s,g,i,j,k,1)[1]
        axial = velocity_derivative(s,g,i,j,k,2)[2]
        azimuthal = velocity_derivative(s,g,i,j,k,3)[3] + q.v[1]/g.r[i]
        hoop = 2q.ρ*p.viscosity*(azimuthal - (radial+axial+azimuthal)/3)
        radial_source = -(g.area_r[i+1]-g.area_r[i])*hoop/g.volume[i]
        kinetic_rate = q.v[1]*(base[2]+radial_source) + q.v[2]*base[3] + (q.v[3]/g.r[i])*base[4]
        viscous_heating = base[5] + heat_divergence - kinetic_rate
    end
    Te, Ti = electron_temperature(q,p.fuel), ion_temperature(q,p.fuel)
    density=q.ρ/p.fuel.effective_mass_kg
    transfer, brem = thermal_sources(p,density,Te,Ti,spitzer_resistivity(p,Te))
    release = p.fusion_diagnostic ? dt_power_density(density,Ti,p.fuel) : zero(q.ρ)
    (radial_source, viscous_heating+transfer), brem, release
end

# Runge–Kutta–Legendre recurrence, Vaidya et al. (2017), Appendix A.
@inline legendre_weight(j) = j < 2 ? 1/3 : (j^2+j-2)/(2j*(j+1))

function rkl_stage!(dst, previous, older, initial, slope, initial_slope, μ, ν, h, h0)
    arrays = (state_arrays(dst), state_arrays(previous), state_arrays(older),
        state_arrays(initial), state_arrays(slope), state_arrays(initial_slope))
    for a in eachindex(arrays[1])
        out, old, older_value, start, rate, start_rate = map(x -> x[a], arrays)
        @inbounds for i in eachindex(out)
            u0 = start[i]
            out[i] = u0 + μ*(old[i]-u0) + ν*(older_value[i]-u0) + h*rate[i] + h0*start_rate[i]
        end
    end
    dst
end

function diffusion_step!(dst, s, w, g, p, wall, drive::D, midpoint, dt, stages) where {D}
    stages >= 2 || throw(ArgumentError("RKL2 needs at least two stages"))
    copy_state!(w.diffusion_origin,s)
    initial = w.diffusion_origin
    rate0 = diffusion_rhs!(w.diffusion_slope,w,initial,g,p,wall,drive,midpoint)
    ω = 4/(stages^2+stages-2)
    first_weight = ω*legendre_weight(1)
    old, previous, current = initial, w.diffusion_first, w.diffusion_second
    update_state!(previous,initial,dt*first_weight,w.diffusion_slope)
    check_state(previous,g,(:rkl2,1))
    old_ledger, previous_ledger = MHDLedger(eltype(s.mass)), (dt*first_weight)*rate0
    for stage in 2:stages
        rate = diffusion_rhs!(w.slope,w,previous,g,p,wall,drive,midpoint)
        b, b1, b2 = legendre_weight(stage), legendre_weight(stage-1), legendre_weight(stage-2)
        μ = ((2stage-1)/stage)*(b/b1)
        ν = (-(stage-1)/stage)*(b/b2)
        h = dt*ω*μ
        h0 = -(1-b1)*h
        rkl_stage!(current,previous,old,initial,w.slope,w.diffusion_slope,μ,ν,h,h0)
        check_state(current,g,(:rkl2,stage))
        ledger = μ*previous_ledger + ν*old_ledger + h*rate + h0*rate0
        old_ledger, previous_ledger = previous_ledger, ledger
        old = previous
        previous, current = current, previous
    end
    mag_change = magnetic_energy_change(initial.field,previous.field,g)
    # RKL2 quadrature includes signed stage weights. The gross external input
    # uses nonnegative endpoint weights on the positive part of the wall power.
    arriving_power = driven_wall_power(previous.field,g,drive,midpoint)
    drive_input = (dt/2)*(max(0.0,rate0.poynting)+max(0.0,arriving_power))
    copy_state!(dst,previous)
    l = previous_ledger
    # Exact work of the time-discrete CT update. The electron inventory
    # receives this magnetic loss automatically through the conservative total
    # energy. The stage integral of η|J|² provides a separate physical check.
    ohmic = l.poynting - mag_change
    MHDLedger(l.mass,l.axial_momentum,l.angular_momentum,l.fluid_energy,l.poynting,l.wall_heat,
        l.radiation,ohmic,l.ohmic_quadrature,l.fusion_diagnostic,drive_input,
        l.numerical_floor_injection_J)
end

function magnetic_energy_change(initial, final, g)
    nr, nz, nφ = g.cells
    change = zero(eltype(initial.r))
    @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
        change += (magnetic_energy_density(final,g,i,j,k) -
            magnetic_energy_density(initial,g,i,j,k))*g.volume[i]
    end
    change
end

"""Advance one fixed Strang-split SSP-RK2/RKL2 step. Reject invalid states."""
function step!(s, w, g, p, wall, drive::D, time, dt; stages=3) where {D}
    isfinite(dt) && dt > 0 || throw(ArgumentError("the MHD time step must be positive"))
    a = diffusion_step!(w.split_state,s,w,g,p,wall,drive,time+dt/4,dt/2,stages)
    b = hyperbolic_step!(w.split_state,w.split_state,w,g,p,dt)
    c = diffusion_step!(w.accepted_state,w.split_state,w,g,p,wall,drive,time+3dt/4,dt/2,stages)
    copy_state!(s,w.accepted_state)
    a + b + c
end

function inventory(s, g)
    nr, nz, nφ = g.cells
    arrays = (s.mass,s.axial_momentum,s.angular_momentum,s.energy)
    total, scale = (0.0,0.0,0.0,0.0), (0.0,0.0,0.0,0.0)
    @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
        cell = ntuple(a -> arrays[a][i,j,k]*g.volume[i], 4)
        total = map(+,total,cell)
        scale = map(+,scale,map(abs,cell))
    end
    (; total, scale)
end

function balance_defects(initial, final, ledger)
    supplied = (ledger.mass,ledger.axial_momentum,ledger.angular_momentum,
                ledger.fluid_energy+ledger.poynting-ledger.wall_heat-ledger.radiation)
    defects = map((a,b,d) -> b-a-d,initial.total,final.total,supplied)
    scales = map((a,b,d) -> max(a,b,abs(d)),initial.scale,final.scale,supplied)
    map((d,s) -> s == 0 ? abs(d) : abs(d)/s, defects, scales)
end
