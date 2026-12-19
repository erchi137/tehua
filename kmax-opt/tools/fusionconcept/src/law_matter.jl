"""Conservative matter closures for the shared simplex-mesh residual.

These routines are numerical kernels, not a standalone time integrator. Fields
are SI-valued at this boundary: number density [m⁻³], energy density [J m⁻³],
momentum density [kg m⁻² s⁻¹], velocity [m s⁻¹], and source densities per
volume. Geometry, ALE storage, face fluxes, and boundary exchange are delegated
to `spatial_balance` so the matter and field equations share the same mesh.
"""

const LAW_MATTER_KB = SI_BOLTZMANN_J_K # exact SI Boltzmann constant [J K⁻¹]

function _matter_finite(name::AbstractString, x)
    all(isfinite, x) || throw(ArgumentError("$name must contain only finite values"))
    nothing
end

function _matter_positive(name::AbstractString, x)
    _matter_finite(name, x)
    all(>(0), x) || throw(ArgumentError("$name must be strictly positive in the declared ideal-gas closure"))
    nothing
end

function _matter_cell_vector(name::AbstractString, value, ncell::Int)
    v = Float64.(vec(value))
    length(v) == ncell || throw(DimensionMismatch("$name needs one value per cell ($ncell)"))
    _matter_finite(name, v)
    v
end

function _matter_cell_matrix(name::AbstractString, value, nrow::Int, ncell::Int)
    A = Matrix{Float64}(value)
    size(A) == (nrow, ncell) ||
        throw(DimensionMismatch("$name must have shape ($nrow, $ncell), got $(size(A))"))
    _matter_finite(name, A)
    A
end

"""Convert species number densities to mixture mass density.

`number_density` has shape species × cell and `particle_masses` is in kg.
The result is one mixture mass density [kg m⁻³] per cell. Every species is
required to have positive density; reactions and species creation are outside
this Part and must enter as explicit sources in the balance equation.
"""
function matter_mass_density(number_density::AbstractMatrix{<:Real},
                             particle_masses::AbstractVector{<:Real})
    n = Matrix{Float64}(number_density)
    m = Float64.(vec(particle_masses))
    size(n, 1) == length(m) || throw(DimensionMismatch("one particle mass is required per species"))
    size(n, 2) > 0 || throw(ArgumentError("number-density field has no cells"))
    _matter_positive("species number density", n)
    _matter_positive("particle masses", m)
    rho = vec(transpose(m) * n)
    _matter_positive("mixture mass density", rho)
    rho
end

"""Assemble number-conserving species transport and its mass-weighted audit.

The flux closure is the shared first-order ALE upwind/diffusion operator.
Inputs `number_density`, its rate, source and boundary trace are species ×
cell/face arrays. `velocity` is dimension × cell and `mesh_velocity` is
dimension × vertex. The returned residual has number-rate units integrated
over each cell; internal and periodic face transfers cancel pairwise.
"""
function matter_species_balance(mesh::SimplexMeshGeometry,
                                number_density, number_density_rate,
                                particle_masses::AbstractVector{<:Real},
                                velocity, mesh_velocity, diffusivity,
                                particle_source, boundary_density;
                                boundary_kinds=fill(:wall, length(mesh.face_owner)),
                                periodic_pairs=NamedTuple[])
    nc = length(mesh.cell_measures)
    ns = length(particle_masses)
    n = _matter_cell_matrix("species number density", number_density, ns, nc)
    ndot = _matter_cell_matrix("species number-density rate", number_density_rate, ns, nc)
    source = _matter_cell_matrix("species source", particle_source, ns, nc)
    masses = Float64.(vec(particle_masses))
    rho = matter_mass_density(n, masses)
    all(isfinite, ndot) && all(isfinite, source) ||
        throw(ArgumentError("species rates and sources must be finite"))
    number_residual, diagnostics = spatial_balance(
        mesh, n, ndot, velocity, mesh_velocity, diffusivity, source,
        boundary_density; boundary_kinds, periodic_pairs)
    mass_residual = vec(transpose(masses) * number_residual)
    open_species = diagnostics["open_boundary_flux_total"]
    periodic_species = diagnostics["periodic_seam_flux"]
    diagnostics["species_number_residual"] = number_residual
    diagnostics["mixture_mass_density_kg_m3"] = rho
    diagnostics["mixture_mass_residual_kg_s"] = mass_residual
    diagnostics["open_mass_flux_kg_s"] = dot(masses, vec(open_species))
    diagnostics["periodic_mass_transfer_kg_s"] = dot(masses, vec(periodic_species))
    (residual=number_residual, mass_residual=mass_residual, diagnostics=diagnostics)
end

"""Ideal-gas two-temperature closure and conservative e-i exchange.

`n_e`, `n_i` are strictly positive number densities; `energy_e/i` are strictly
positive internal-energy densities. Both species use `p_s=(γ-1)e_s` and
`T_s=p_s/(n_s k_B)`, with the monatomic default γ=5/3.
`exchange_coefficient` is an explicitly supplied
nonnegative volumetric conductance [W m⁻³ K⁻¹]; `Q_ei=K_ei (T_i-T_e)` is added
to electrons and subtracted from ions, so the internal exchange sums to zero.
This assumes classical, nonrelativistic, nondegenerate, fully ionized,
single-charge-state monatomic species; it is not a kinetic or reaction model.
"""
function matter_two_temperature_closure(n_e, n_i, energy_e, energy_i;
                                        exchange_coefficient,
                                        gamma::Real=5/3)
    ne = Float64.(vec(n_e)); ni = Float64.(vec(n_i))
    ee = Float64.(vec(energy_e)); ei = Float64.(vec(energy_i))
    length(ne) == length(ni) == length(ee) == length(ei) ||
        throw(DimensionMismatch("electron/ion density and energy fields must have equal cell counts"))
    _matter_positive("electron number density", ne)
    _matter_positive("ion number density", ni)
    _matter_positive("electron internal-energy density", ee)
    _matter_positive("ion internal-energy density", ei)
    isfinite(gamma) && gamma > 1 || throw(ArgumentError("adiabatic index must be finite and greater than one"))
    k = Float64.(vec(exchange_coefficient isa Number ? fill(exchange_coefficient, length(ne)) : exchange_coefficient))
    length(k) == length(ne) || throw(DimensionMismatch("exchange coefficient needs one value per cell"))
    _matter_finite("electron-ion exchange coefficient", k)
    all(>=(0), k) || throw(ArgumentError("electron-ion exchange coefficient must be nonnegative"))
    pe = (gamma - 1) .* ee
    pi = (gamma - 1) .* ei
    te = pe ./ (ne .* LAW_MATTER_KB)
    ti = pi ./ (ni .* LAW_MATTER_KB)
    all(isfinite, te) && all(isfinite, ti) && all(>(0), te) && all(>(0), ti) ||
        throw(ArgumentError("two-temperature state lies outside the positive finite ideal-gas domain"))
    qei = k .* (ti .- te)
    (temperature_e_K=te, temperature_i_K=ti,
     pressure_e_Pa=pe, pressure_i_Pa=pi,
     pressure_total_Pa=pe .+ pi,
     exchange_to_electron_W_m3=qei,
     exchange_to_ion_W_m3=-qei,
     exchange_cancellation_W_m3=qei .- qei)
end

"""Evaluate resistive MHD force and compatible electromagnetic power transfer.

All vector fields are 3 × cell arrays in SI. Ohm's law residual is
`J - σ(E + u×B)`. The electron/ion internal-heating channel is
`J·(E+u×B)` (equal to `J²/σ` when Ohm's law is satisfied); bulk mechanical
power is `u·(J×B)`. Their sum equals field-to-matter power `J·E`, with the
sign convention `dW_field/dt = -∫J·E dV`. This is a nonrelativistic,
quasistatic closure; displacement current and radiation are omitted. A
nonlinear residual may disable the passivity guard for off-solution Newton
trials; accepted evaluations must still check the solved state.
"""
function matter_electromagnetic_exchange(current_density, electric_field,
                                         magnetic_field, velocity,
                                         conductivity;
                                         require_passive::Bool=true)
    J = Matrix{Float64}(current_density)
    E = Matrix{Float64}(electric_field)
    B = Matrix{Float64}(magnetic_field)
    u = Matrix{Float64}(velocity)
    size(J, 1) == 3 || throw(DimensionMismatch("electromagnetic current must have 3 vector components"))
    size(E) == size(J) == size(B) == size(u) ||
        throw(DimensionMismatch("J, E, B and velocity must have matching 3 × cell shapes"))
    _matter_finite("current density", J); _matter_finite("electric field", E)
    _matter_finite("magnetic field", B); _matter_finite("flow velocity", u)
    sigma = Float64.(vec(conductivity isa Number ? fill(conductivity, size(J, 2)) : conductivity))
    length(sigma) == size(J, 2) || throw(DimensionMismatch("conductivity needs one value per cell"))
    _matter_positive("electrical conductivity", sigma)
    force = zeros(Float64, size(J))
    motional_electric = zeros(Float64, size(J))
    ohmic_heat = zeros(Float64, size(J, 2))
    mechanical_power = zeros(Float64, size(J, 2))
    electromagnetic_power = zeros(Float64, size(J, 2))
    ohm_residual = zeros(Float64, size(J))
    for c in axes(J, 2)
        j, e, b, v = view(J, :, c), view(E, :, c), view(B, :, c), view(u, :, c)
        force[:, c] .= cross(j, b)
        motional_electric[:, c] .= e .+ cross(v, b)
        ohm_residual[:, c] .= j .- sigma[c] .* motional_electric[:, c]
        ohmic_heat[c] = dot(j, motional_electric[:, c])
        mechanical_power[c] = dot(v, view(force, :, c))
        electromagnetic_power[c] = dot(j, e)
    end
    scale = max(maximum(abs, ohmic_heat; init=0.0), 1.0)
    (!require_passive || minimum(ohmic_heat; init=0.0) >= -256eps(scale)) ||
        throw(ArgumentError("Ohmic heating is negative; electric/current fields violate the passive resistive closure"))
    identity_defect = electromagnetic_power .- ohmic_heat .- mechanical_power
    all(isfinite, force) && all(isfinite, ohm_residual) &&
        all(isfinite, electromagnetic_power) && all(isfinite, identity_defect) ||
        throw(ArgumentError("electromagnetic exchange produced non-finite values"))
    (current_density_A_m2=J, electric_field_V_m=E,
     magnetic_field_T=B, lorentz_force_density_N_m3=force,
     ohm_residual_A_m2=ohm_residual,
     joule_heating_W_m3=ohmic_heat,
     mechanical_power_W_m3=mechanical_power,
     field_to_matter_power_W_m3=electromagnetic_power,
     power_identity_defect_W_m3=identity_defect)
end

"""Conservative vector momentum balance with pressure and Lorentz force.

`momentum_density` is advected with the supplied fluid velocity and ALE mesh
velocity. For a resolved 3-D simplex mesh the pressure contribution is
`-∇p`; `lorentz_force_density` is `J×B`. Diffusion is the explicit isotropic
kinematic closure already used by `spatial_balance`. The result is the
integrated cell residual and its boundary/storage ledger.
"""
function matter_momentum_balance(mesh::SimplexMeshGeometry,
                                 momentum_density, momentum_rate,
                                 velocity, mesh_velocity,
                                 diffusivity, nonpressure_force_density,
                                 pressure, boundary_momentum;
                                 pressure_boundary_values=nothing,
                                 boundary_kinds=fill(:wall, length(mesh.face_owner)),
                                 periodic_pairs=NamedTuple[])
    mesh.dimension == 3 || throw(ArgumentError("vector MHD momentum closure requires a 3-D spatial mesh"))
    nc = length(mesh.cell_measures)
    mom = _matter_cell_matrix("momentum density", momentum_density, 3, nc)
    momdot = _matter_cell_matrix("momentum-density rate", momentum_rate, 3, nc)
    force = _matter_cell_matrix("nonpressure force density", nonpressure_force_density, 3, nc)
    p = _matter_cell_vector("pressure", pressure, nc)
    _matter_finite("pressure", p)
    all(>=(0), p) || throw(ArgumentError("pressure must be nonnegative"))
    gradp = spatial_gradient(mesh, p; boundary_values=pressure_boundary_values)
    size(gradp) == (3, nc) || throw(DimensionMismatch("pressure gradient must be 3 × cell"))
    total_source = force .- gradp
    residual, diagnostics = spatial_balance(
        mesh, mom, momdot, velocity, mesh_velocity, diffusivity,
        total_source, boundary_momentum; boundary_kinds, periodic_pairs)
    diagnostics["pressure_gradient_Pa_m"] = gradp
    diagnostics["lorentz_and_other_force_density_N_m3"] = force
    diagnostics["integrated_pressure_force_N"] = -vec(sum(gradp .* reshape(mesh.cell_measures, 1, :); dims=2))
    diagnostics["integrated_force_power_W"] = [dot(view(force, :, c), view(Matrix{Float64}(velocity), :, c)) * mesh.cell_measures[c] for c in 1:nc]
    (residual=residual, source_density=total_source, diagnostics=diagnostics)
end

"""Assemble the two internal-energy equations with conservative exchange.

The caller supplies all source and boundary terms. Resistive heating is split
between species by the explicit fraction `electron_joule_fraction`; e-i
exchange is equal and opposite. The returned diagnostics keep Joule input,
species exchange cancellation, open-boundary losses, and ALE storage visible.
Pressure work remains an explicit boundary/interior term and is not silently
folded into the heat source.
"""
function matter_two_temperature_balance(mesh::SimplexMeshGeometry,
                                        n_e, n_i, energy_e, energy_e_rate,
                                        energy_i, energy_i_rate,
                                        exchange_coefficient,
                                        velocity, mesh_velocity,
                                        diffusivity_e, diffusivity_i,
                                        source_e, source_i,
                                        boundary_energy_e, boundary_energy_i;
                                        electromagnetic=nothing,
                                        electron_joule_fraction::Real=1.0,
                                        boundary_kinds=fill(:wall, length(mesh.face_owner)),
                                        periodic_pairs=NamedTuple[])
    nc = length(mesh.cell_measures)
    ee = _matter_cell_vector("electron energy density", energy_e, nc)
    ee_rate = _matter_cell_vector("electron energy rate", energy_e_rate, nc)
    ei = _matter_cell_vector("ion energy density", energy_i, nc)
    ei_rate = _matter_cell_vector("ion energy rate", energy_i_rate, nc)
    se = _matter_cell_vector("electron energy source", source_e, nc)
    si = _matter_cell_vector("ion energy source", source_i, nc)
    n_e_v = _matter_cell_vector("electron number density", n_e, nc)
    n_i_v = _matter_cell_vector("ion number density", n_i, nc)
    closure = matter_two_temperature_closure(n_e_v, n_i_v, ee, ei;
                                            exchange_coefficient)
    fraction = Float64(electron_joule_fraction)
    isfinite(fraction) && 0 <= fraction <= 1 ||
        throw(ArgumentError("electron Joule fraction must lie in [0,1]"))
    joule = electromagnetic === nothing ? zeros(Float64, nc) :
            _matter_cell_vector("electromagnetic Joule heating",
                                electromagnetic.joule_heating_W_m3, nc)
    total_e = se .+ fraction .* joule .+ closure.exchange_to_electron_W_m3
    total_i = si .+ (1 - fraction) .* joule .+ closure.exchange_to_ion_W_m3
    re, de = spatial_balance(mesh, ee, ee_rate, velocity, mesh_velocity,
                             diffusivity_e, total_e, boundary_energy_e;
                             boundary_kinds, periodic_pairs)
    ri, di = spatial_balance(mesh, ei, ei_rate, velocity, mesh_velocity,
                             diffusivity_i, total_i, boundary_energy_i;
                             boundary_kinds, periodic_pairs)
    exchange_inventory = sum((closure.exchange_to_electron_W_m3 .+
                              closure.exchange_to_ion_W_m3) .*
                             mesh.cell_measures)
    diagnostics = Dict{String,Any}(
        "temperature_e_K" => closure.temperature_e_K,
        "temperature_i_K" => closure.temperature_i_K,
        "pressure_e_Pa" => closure.pressure_e_Pa,
        "pressure_i_Pa" => closure.pressure_i_Pa,
        "exchange_to_electron_W_m3" => closure.exchange_to_electron_W_m3,
        "exchange_to_ion_W_m3" => closure.exchange_to_ion_W_m3,
        "integrated_internal_exchange_W" => exchange_inventory,
        "joule_heating_W_m3" => joule,
        "electron_energy_ledger" => de,
        "ion_energy_ledger" => di,
        "combined_integrated_residual_W" => sum(re) + sum(ri),
    )
    (electron_residual=re, ion_residual=ri, closure=closure,
     diagnostics=diagnostics)
end
