const GK_ELEMENTARY_CHARGE = FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C

"""Local Maxwellian parameters. Gradients are signed outward log derivatives."""
struct NeoclassicalSpecies
    mass_kg::Float64
    charge_number::Int
    density_m3::Float64
    temperature_J::Float64
    density_gradient_m_inv::Float64
    temperature_gradient_m_inv::Float64
    thermal_scattering_s_inv::Float64

    function NeoclassicalSpecies(mass, charge, density, temperature, dn, dT, ν)
        all(isfinite, (mass, density, temperature, dn, dT, ν)) &&
            min(mass, density, temperature, ν) > 0 && charge isa Integer && charge != 0 ||
            throw(ArgumentError("invalid charged Maxwellian species or collision frequency"))
        new(mass, charge, density, temperature, dn, dT, ν)
    end
end

# Bounce-integrated unit-speed radial drift and Lorentz conductance. Panel
# quadrature uses q = sqrt(1-λB) so the turning-point 1/q cancels analytically.
# The drift ordinate excludes the signed factor m*v^2/(Z*e).
function bounce_panel(B, curvature, gradB, radial_metric, ds, j, λ)
    t0, t1 = zero(λ), one(λ)
    x0, x1 = 1 - λ * B[j], 1 - λ * B[j+1]
    if real(x0) <= 0
        t0 = x0 / (x0 - x1)
        x0 = zero(x0)
    elseif real(x1) <= 0
        t1 = x0 / (x0 - x1)
        x1 = zero(x1)
    end
    q0, q1 = sqrt(x0), sqrt(x1)
    bounce_weight = 2ds * (t1 - t0) / (q0 + q1)
    drift, lorentz = zero(λ), zero(λ)
    for u in ((1 - inv(sqrt(3))) / 2, (1 + inv(sqrt(3))) / 2)
        q = (1 - u) * q0 + u * q1
        t = t0 + u * (q0 + q) / (q0 + q1) * (t1 - t0)
        b = (1 - t) * B[j] + t * B[j+1]
        κ = (1 - t) * curvature[j] + t * curvature[j+1]
        g = (1 - t) * gradB[j] + t * gradB[j+1]
        ∇r = sqrt((1 - t) * radial_metric[j] + t * radial_metric[j+1])
        drift -= (q^2 * κ + (1 - q^2) * g / 2) * ∇r / b
        lorentz += 2λ * q^2 / b
    end
    (bounce_weight * drift / 2, bounce_weight * lorentz / 2)
end

struct BounceCell{T}
    first::Int
    last::Int
    source::T
    conductance::T
end

function bounce_cells(B, curvature, gradB, radial_metric, ds, λ, Δλ)
    result = BounceCell{typeof(λ)}[]
    first = 0
    for j in eachindex(B)
        if real(λ * B[j]) < 1
            iszero(first) && (first = j)
        elseif first > 0
            if first > 1
                drift, lorentz = zero(λ), zero(λ)
                for k in first-1:j-1
                    a, b = bounce_panel(B, curvature, gradB, radial_metric, ds, k, λ)
                    drift += a
                    lorentz += b
                end
                push!(result, BounceCell(first, j-1, drift * Δλ, lorentz / Δλ))
            end
            first = 0
        end
    end
    result
end

# Split the pitch mesh at all changes of connectivity. The cell-centred
# collision flux on a merged branch is the sum of all incoming child fluxes.
# Deeply trapped tips have zero flux. An open orbit terminates the trapped
# branch in the passing reservoir (zero leading-order passing correction).
function pitch_diffusion(arc, B, curvature, gradB, radial_metric, pitch_cells)
    pitch_cells >= 4 || throw(ArgumentError("need at least four pitch cells"))
    extrema = [1; [j for j in 2:length(B)-1
        if (real(B[j]) - real(B[j-1])) * (real(B[j+1]) - real(B[j])) <= 0];
        length(B)]
    breaks = unique(sort(inv.(B[extrema]); by=real))
    N = typeof(first(breaks))
    diffusion = zero(N)
    closed_cells = 0
    previous = BounceCell{N}[]
    incoming = N[]
    ds = arc[2] - arc[1]
    span = real(last(breaks) - first(breaks))
    for n in length(breaks):-1:2
        high, low = breaks[n], breaks[n-1]
        real(high) > real(low) || continue
        cells = max(2, ceil(Int, pitch_cells * real(high - low) / span))
        Δλ = (high - low) / cells
        for k in 1:cells
            λ = high - (k - 0.5) * Δλ
            current = bounce_cells(B, curvature, gradB, radial_metric, ds, λ, Δλ)
            outgoing = zeros(N, length(current))
            for (i, orbit) in pairs(current)
                flux = sum((incoming[j] for (j, child) in pairs(previous)
                    if orbit.first <= child.first <= orbit.last); init=zero(N))
                center_flux = flux + orbit.source / 2
                diffusion += center_flux^2 / orbit.conductance
                outgoing[i] = flux + orbit.source
            end
            closed_cells += length(current)
            previous, incoming = current, outgoing
        end
    end
    # Both signs of v_parallel are included in the bounce measure. The
    # isotropic pitch average adds 1/2 to the λ integral along one leg.
    volume_m_T_inv = ds * (sum(inv, B) - (inv(first(B)) + inv(last(B))) / 2)
    (; coefficient=diffusion / (2volume_m_T_inv), closed_cells)
end

function monoenergetic_transport(tube::FluxTubeGeometry; pitch_cells=64, reference_radius_m)
    isfinite(reference_radius_m) && reference_radius_m > 0 ||
        throw(ArgumentError("the ripple normalization radius must be positive"))
    B = tube.strength_T
    result = pitch_diffusion(tube.arc_m, B, tube.geodesic_curvature_m_inv,
        tube.binormal_log_strength_m_inv, view(tube.contravariant_metric, 1, :), pitch_cells)
    reference_B = sum(B) / length(B)
    # Convention: D_11(v) = 2*sqrt(2)/(9π) * ε_eff^(3/2) *
    # (v ρ / Rref)^2/ν, calibrated to the classical ripple normalization.
    normalization = 9π / (2sqrt(2)) * (reference_B * reference_radius_m)^2
    (; result..., ripple_3_2=normalization * result.coefficient,
        reference_field_T=reference_B, reference_radius_m=Float64(reference_radius_m))
end

"""
Differentiate the smooth, discrete pitch solve along the coil tangent.
Seed or pitch topology changes are nonsmooth and require one-sided checks.
"""
function monoenergetic_direction(trace; pitch_cells=64, reference_radius_m)
    tube = trace.geometry
    h = 1e-26
    vary(x, j) = complex.(x, h .* view(trace.samples, j, :))
    B = vary(tube.strength_T, 1)
    result = pitch_diffusion(tube.arc_m, B, vary(tube.geodesic_curvature_m_inv, 4),
        vary(tube.binormal_log_strength_m_inv, 6),
        vary(view(tube.contravariant_metric, 1, :), 7), pitch_cells)
    normalization = 9π / (2sqrt(2)) * (sum(B) / length(B) * reference_radius_m)^2
    (; coefficient=imag(result.coefficient) / h,
        ripple_3_2=imag(normalization * result.coefficient) / h)
end

# With constant ν, the Maxwellian moments of v^4 are Γ(7/2+k)/Γ(3/2)
# for x^k, x=m v²/(2T). Coulomb test-particle scaling ν(v)∝v⁻³ raises
# the gamma argument by 3/2. Callers choose the collision law explicitly.
function thermal_moments(species, coefficient, coulomb_speed_scaling)
    (; mass_kg, charge_number, temperature_J, thermal_scattering_s_inv) = species
    base = coefficient * (2temperature_J / (charge_number * GK_ELEMENTARY_CHARGE))^2 /
        thermal_scattering_s_inv
    shift = coulomb_speed_scaling ? 5.0 : 3.5
    moment = base * (coulomb_speed_scaling ? 48 / sqrt(π) : 15 / 4)
    moment, shift * moment, shift * (shift + 1) * moment
end

"""Solve the affine ambipolar flux equation within the leading 1/ν ordering."""
function ambipolar_transport(species, coefficient; coulomb_speed_scaling=true)
    length(species) >= 2 && any(s -> s.charge_number < 0, species) &&
        any(s -> s.charge_number > 0, species) ||
        throw(ArgumentError("ambipolar transport requires positive and negative species"))
    isfinite(coefficient) && coefficient > 0 ||
        throw(DomainError(coefficient, "zero or invalid radial diffusion leaves the ambipolar root undetermined"))
    moments = [thermal_moments(s, coefficient, coulomb_speed_scaling) for s in species]
    forces = [s.density_gradient_m_inv - 1.5s.temperature_gradient_m_inv for s in species]
    charges = [s.charge_number for s in species]
    offsets = [-s.density_m3 * (m[1] * force + m[2] * s.temperature_gradient_m_inv)
        for (s, m, force) in zip(species, moments, forces)]
    slopes = [s.density_m3 * m[1] * s.charge_number * GK_ELEMENTARY_CHARGE / s.temperature_J
        for (s, m) in zip(species, moments)]
    Er = -dot(charges, offsets) / dot(charges, slopes)
    particle_flux = offsets + Er * slopes
    heat_flux = [-s.density_m3 * s.temperature_J *
        (m[2] * (force - s.charge_number * GK_ELEMENTARY_CHARGE * Er / s.temperature_J) +
         m[3] * s.temperature_gradient_m_inv)
        for (s, m, force) in zip(species, moments, forces)]
    conductive_chi = [m[3] - m[2]^2 / m[1] for m in moments]
    charge_flux = charges .* particle_flux
    (; electric_field_V_m=Er, particle_flux_m2_s=particle_flux, energy_flux_W_m2=heat_flux,
        heat_diffusivity_m2_s=conductive_chi, particle_diffusivity_m2_s=first.(moments),
        ambipolar_residual=abs(sum(charge_flux)) / max(maximum(abs, charge_flux), eps()),
        bootstrap_current_A_m2=missing)
end

"""
Local monoenergetic parallel response with the charge of the field species
held in a prescribed background. Use a compatible periodic trace; the odd
pitch moment is lost if only the bounce-averaged trapped equation is solved.
"""
function monoenergetic_parallel_response(tube, species, energy_ratio, electric_field,
        pitch_count; coulomb_speed_scaling)
    s_count = length(tube.arc_m) - 1
    n = s_count * pitch_count
    ds = tube.arc_m[2] - tube.arc_m[1]
    B = tube.strength_T
    metric = view(tube.contravariant_metric, 1, :)
    v = sqrt(2species.temperature_J * energy_ratio / species.mass_kg)
    ν = species.thermal_scattering_s_inv / (coulomb_speed_scaling ? energy_ratio^1.5 : 1.0)
    q = species.charge_number * GK_ELEMENTARY_CHARGE
    force = species.density_gradient_m_inv +
        (energy_ratio - 1.5) * species.temperature_gradient_m_inv - q * electric_field / species.temperature_J
    Δξ = 2 / pitch_count
    ξ = range(-1 + Δξ / 2; step=Δξ, length=pitch_count)
    weights = repeat(inv.(B[1:s_count]), pitch_count)
    argument(j, k) = j + (k - 1) * s_count
    face = [(inv(B[j]) + inv(B[mod1(j+1, s_count)])) / 2 for j in 1:s_count]
    row, col, values = Int[], Int[], Float64[]
    function entry(a, b, coefficient)
        push!(row, a)
        push!(col, b)
        push!(values, coefficient)
    end
    function centered_flux(a, b, coefficient)
        entry(a, a, coefficient / 2)
        entry(a, b, coefficient / 2)
        entry(b, a, -coefficient / 2)
        entry(b, b, -coefficient / 2)
    end
    function diffusion_flux(a, b, coefficient)
        entry(a, a, coefficient)
        entry(b, b, coefficient)
        entry(a, b, -coefficient)
        entry(b, a, -coefficient)
    end
    source = zeros(n + 1)
    for k in 1:pitch_count, j in 1:s_count
        a = argument(j, k)
        jnext = mod1(j + 1, s_count)
        stream = v * ξ[k] * face[j] / ds
        centered_flux(a, argument(jnext, k), stream)
        diffusion_flux(a, argument(jnext, k), abs(stream) / 2)
        if k < pitch_count
            b = argument(j, k+1)
            pitch_face = -1 + k * Δξ
            width = (1 - pitch_face^2) / 2
            centered_flux(a, b, width * v * (face[j] - face[mod1(j-1, s_count)]) / (ds * Δξ))
            scatter = weights[a] * ν * width / Δξ^2
            diffusion_flux(a, b, scatter)
        end
        curvature = tube.geodesic_curvature_m_inv[j]
        gradB = tube.binormal_log_strength_m_inv[j]
        drift = -(ξ[k]^2 * curvature + (1 - ξ[k]^2) * gradB / 2) *
            sqrt(metric[j]) / B[j] * (species.mass_kg * v^2 / q)
        source[a] = -weights[a] * drift * force
        entry(a, n + 1, weights[a])
        entry(n + 1, a, weights[a])
    end
    operator = sparse(row, col, values, n + 1, n + 1)
    solution = operator \ source
    current = q * species.density_m3 * v *
        dot(weights .* repeat(ξ; inner=s_count), view(solution, 1:n)) / sum(weights)
    (; current, source_projection=last(solution),
        residual=norm(operator * solution - source) / max(norm(source), floatmin(Float64)))
end

function bootstrap_response(tube, species, electric_field; pitch_cells=24, energy_cells=32,
        coulomb_speed_scaling=true)
    pitch_cells >= 8 && energy_cells >= 8 && isfinite(electric_field) ||
        throw(ArgumentError("invalid bootstrap response quadrature"))
    spacing = tube.arc_m[2] - tube.arc_m[1]
    discrepancy = maximum(abs, tube.position_m[:, end] - tube.position_m[:, 1])
    magnetic_seam = abs(tube.strength_T[end] - tube.strength_T[1]) / tube.strength_T[1]
    discrepancy <= spacing && magnetic_seam <= 0.02 ||
        throw(ArgumentError("the bootstrap response needs a closed parallel trace with matching end fields"))
    energies = range(16 / energy_cells; step=32 / energy_cells, length=energy_cells)
    thermal_weight = sqrt.(energies) .* exp.(-energies)
    thermal_weight ./= sum(thermal_weight)
    currents = zeros(length(species))
    residual = 0.0
    max_source_projection = 0.0
    for (p, s) in pairs(species), (k, energy) in pairs(energies)
        response = monoenergetic_parallel_response(tube, s, energy, electric_field,
            pitch_cells; coulomb_speed_scaling)
        currents[p] += thermal_weight[k] * response.current
        residual = max(residual, response.residual)
        max_source_projection = max(max_source_projection, abs(response.source_projection))
    end
    (; current_A_m2=sum(currents), species_current_A_m2=currents,
        linear_residual=residual, source_projection_s_inv=max_source_projection,
        model="local test-particle Lorentz response on a closed trace")
end
