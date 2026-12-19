function plasma_dispersion(z)
    # Real-axis quadrature and the Landau contour residue. The reference
    # benchmark root is well separated from the real integration axis.
    step = 0.005
    integral = sum(-2000:2000) do j
        x = j * step
        weight = abs(j) == 2000 ? 1 : isodd(j) ? 4 : 2
        weight * exp(-x^2) / (x - z)
    end
    integral *= step / (3sqrt(π))
    imag(z) < 0 ? integral + 2im * sqrt(π) * exp(-z^2) : integral
end

function maxwellian_landau_root(k)
    ζ = complex(2.0, -0.2)
    for _ in 1:24
        Z = plasma_dispersion(ζ)
        residual = k^2 + 1 + ζ * Z
        abs(residual) < 1e-13 && return sqrt(2) * k * ζ
        ζ -= residual / (Z - 2ζ * (1 + ζ * Z))
    end
    throw(ErrorException("plasma dispersion root failed to converge"))
end

"""
Slab limit of the streaming and field update, in electron plasma units.
The phase-space response is evolved before finite-velocity-grid recurrence.
"""
function landau_damping(; velocity_cells=256, dt=0.025)
    k = 0.5
    v = range(-8 + 8 / velocity_cells, 8 - 8 / velocity_cells; length=velocity_cells)
    weight = exp.(-v .^ 2 ./ 2)
    weight ./= sum(weight)
    u = sqrt.(weight)
    landau_rank_one(v,u,k,k^2,dt,maxwellian_landau_root(k))
end

function landau_rank_one(v,u,k,polarization,dt,reference)
    z = complex.(u)
    stream = -im .* k .* v
    # Sherman–Morrison solve for the implicit midpoint streaming update
    # with the same rank-one field closure as the flux-tube operator.
    inverse_stream = inv.(1 .- (dt / 2) .* stream)
    correction = (dt / (2polarization)) .* inverse_stream .* stream .* u
    denominator = 1 - dot(u, correction)
    fields = Float64[real(dot(u, z)) / polarization]
    for _ in 1:ceil(Int, 30 / dt)
        middle = inverse_stream .* z
        middle .+= correction .* (dot(u, middle) / denominator)
        z .= 2middle .- z
        push!(fields, real(dot(u, z)) / polarization)
    end

    peaks = [j for j in 2:length(fields)-1 if 8 < (j - 1) * dt < 27 &&
        abs(fields[j - 1]) < abs(fields[j]) && abs(fields[j]) > abs(fields[j + 1])]
    peak_times, peak_values = Float64[], Float64[]
    for j in peaks
        a, b, c = abs.(fields[j-1:j+1])
        offset = (a - c) / (2(a - 2b + c))
        push!(peak_times, (j - 1 + offset) * dt)
        push!(peak_values, b - (a - c) * offset / 4)
    end
    fit = hcat(ones(length(peaks)), peak_times) \ log.(peak_values)
    damping = fit[2]
    frequency = π * (length(peaks) - 1) / (last(peak_times) - first(peak_times))
    (; damping, frequency, reference_damping=imag(reference), reference_frequency=real(reference),
        damping_error=abs(damping / imag(reference) - 1),
        frequency_error=abs(frequency / real(reference) - 1), peak_count=length(peaks))
end

function slab_geometry(; nodes=5, half_length=0.3, normal_curvature=0.0)
    s = collect(range(-half_length, half_length; length=nodes))
    z = zeros(nodes)
    κ = fill(normal_curvature, nodes)
    FluxTubeGeometry(s, vcat(z', z', s'), ones(nodes), z, κ, z, κ, z,
        repeat([1.0, 0.0, 1.0], 1, nodes), z, MirrorWell[])
end

function itg_gradient_scan(gradients)
    scale = GKScales(1.0, 0.1, 1e-17, 1e5, 1e19)
    geometry = slab_geometry(normal_curvature=-0.2)
    map(gradients) do gradient
        species = [GKSpecies(1.0, 1.0, 1.0, 1.0, 0.0, -gradient, 0.02),
            GKSpecies(0.2, -1.0, 1.0, 1.0, 0.0, 0.0, 0.02)]
        kinetics = GKKinetics(gk_phase_grid(geometry, scale, species;
            parallel_cells=6, magnetic_moment_cells=3), species)
        spectrum = gyrokinetic_spectrum(kinetics, 0.0, 0.3)
        (; gradient, growth=first(spectrum.growth), frequency=first(spectrum.angular_frequency))
    end
end

function benchmark_g_start(; seed=29517)
    rng = MersenneTwister(seed)
    region = Coils.TorusRegion(4.8, 0.42)
    layout = Coils.FourierLayout(3, 24, 12)
    coefficients = zeros(3, layout.coefficient_count, layout.coil_count)
    currents = 2.45e6 .* (0.94 .+ 0.12rand(rng, layout.coil_count))
    for k in 1:layout.coil_count
        angle = 2π * (k - 1) / layout.coil_count + 0.017randn(rng)
        radial = [cos(angle), sin(angle), 0.0]
        coefficients[:, 1, k] .= region.major_radius .* radial .+ 0.018 .* randn(rng, 3)
        coefficients[:, 2, k] .= 1.77 .* radial .+ 0.018 .* randn(rng, 3)
        coefficients[:, 3, k] .= [0.0, 0.0, 1.77] .+ 0.018 .* randn(rng, 3)
        coefficients[:, 4:end, k] .= 0.016 .* randn(rng, 3, layout.coefficient_count - 3)
    end
    parameters = Coils.pack(layout, coefficients, currents, fill(0.075, layout.coil_count))
    limits = Coils.GeometryLimits(region; clearance=1.1, min_gap=0.12, min_bend_radius=0.4,
        max_total_length=180.0, max_energy=4e8, max_force=3e8)
    certificate = Coils.GeometryCertificate(layout)
    seed_position = (region.major_radius + 0.13, 0.0, 0.07)
    radial_direction = (1.0, 0.0, 0.0)
    half_length_m = π * region.major_radius
    (; seed, region, layout, parameters, limits, certificate, seed_position, radial_direction, half_length_m)
end

# The kinetic parallel mesh samples an accurately integrated field line. An RK
# step across several winding periods aliases the metric, even at the seed.
function benchmark_g_tube(case, parameters, points)
    winding = Coils.prepare_field(Coils.windings(case.layout, parameters))
    intervals = points - 1
    subdivisions = cld(96, intervals)
    dense = trace_flux_tube(winding, case.seed_position, case.radial_direction;
        case.half_length_m, points=intervals * subdivisions + 1)
    sample_tube(dense, subdivisions)
end

function sample_tube(t, stride)
    stride == 1 && return t
    sample_tube(t,1:stride:length(t.arc_m))
end

function sample_tube(t,i::AbstractRange{Int})
    FluxTubeGeometry(t.arc_m[i], t.position_m[:,i], t.strength_T[i],
        t.parallel_gradient_T_m[i], t.normal_curvature_m_inv[i], t.geodesic_curvature_m_inv[i],
        t.radial_log_strength_m_inv[i], t.binormal_log_strength_m_inv[i],
        t.contravariant_metric[:,i], t.shear_m_inv[i], mirror_wells(t.strength_T[i]),t.seam_rotation_rad)
end

function benchmark_g_kinetics(tube, scales; fine)
    species = benchmark_g_species(scales)
    phase = gk_phase_grid(tube, scales, species;
        parallel_cells=fine ? 10 : 6, magnetic_moment_cells=fine ? 4 : 3)
    GKKinetics(phase, species)
end

# Local thermal test surface. The angular collision rates and the global
# transport scale both use the same SI mass, density and temperature.
function benchmark_g_species(scales)
    SI = FusionConceptStage01.Types
    mi = 3.3436e-27
    electron_ratio = SI.SI_ELECTRON_MASS_KG / mi
    ρ = scales.gyroradius_m
    R = 4.8
    Ti = scales.energy_J/SI.SI_BOLTZMANN_J_K
    ν = FusionConceptStage01.Physics.thermal_ion_pitch_frequency(Ti,scales.density_m3,mi,1) *
        ρ/scales.speed_m_s
    [GKSpecies(1,1,1,1,-2ρ/R,-8ρ/R,ν),
        GKSpecies(electron_ratio,-1,1,0.8,-2ρ/R,-3.5ρ/R,ν*sqrt(2/electron_ratio)/0.8^1.5)]
end

function benchmark_g_scales(start)
    tube = benchmark_g_tube(start, start.parameters, 33)
    B = tube.strength_T[(length(tube.arc_m) + 1) ÷ 2]
    T = 400GK_ELEMENTARY_CHARGE
    mass = 3.3436e-27
    speed = sqrt(T / mass)
    GKScales(B, mass * speed / (GK_ELEMENTARY_CHARGE * B), T, speed, 1e20)
end

"""Eigenmode diagnostics for electron-gradient and finite-beta branch scans.

The trapped electron drive and Ampère response are measured on each right
eigenvector. A positive growth rate alone cannot identify a TEM or KBM.
"""
function gk_branch_scan(tube, scales, kys; electromagnetic=(0.0,0.025))
    base = benchmark_g_kinetics(tube,scales;fine=false)
    phase = base.phase
    s = base.species
    rows = NamedTuple[]
    for beta in electromagnetic, ion_drive in (false,true), ky in kys
        ions = GKSpecies(s[1].mass,1,1,1,ion_drive ? s[1].density_gradient : 0.0,
            ion_drive ? s[1].temperature_gradient : 0.0,s[1].collision_frequency)
        electrons = GKSpecies(s[2].mass,-1,1,s[2].temperature,
            s[2].density_gradient,3s[2].temperature_gradient,s[2].collision_frequency)
        kin = GKKinetics(phase,[ions,electrons];electromagnetic=beta)
        mode = leading_gk_mode(kin,0.0,ky)
        term = gk_linear_terms(mode.right,kin,mode.mode)
        ion = electron = trapped = 0.0
        for I in CartesianIndices(phase.shape)
            j,k,m,p = Tuple(I)
            work = real(conj(term.fields.h[I])*term.drive[I])
            if p == 1
                ion += work
            else
                electron += work
                phase.μ[m,p]*maximum(phase.B) > kin.energy[I] && (trapped += work)
            end
        end
        push!(rows,(;ky,beta,ion_drive,growth=real(mode.value),frequency=-imag(mode.value),
            ion_gradient_work=ion,electron_gradient_work=electron,trapped_electron_work=trapped,
            parallel_vector_potential_norm=norm(term.fields.A)))
    end
    rows
end

function benchmark_g_linear(kinetics, kys)
    rows = map(kys) do ky
        solution = gyrokinetic_spectrum(kinetics, 0.0, ky)
        (; ky, growth=first(solution.growth), frequency=first(solution.angular_frequency))
    end
    (; maximum_mixing_length=maximum(row -> row.growth / row.ky^2, rows), rows)
end

# Compare identical ky*rho_i bands as windings change. For a uniform change
# in B, the complete normalized linear generator scales as rho_i. Using the
# seed field as gauge leaves the eigenvectors invariant; gamma/k_perp^2 in
# SI then carries the explicit inverse-square field factor.
function g_field_gauge(t,scales)
    mid = (length(t.strength_T)+1)÷2
    b = t.strength_T[mid]/scales.field_T
    gauged = FluxTubeGeometry(t.arc_m,t.position_m,t.strength_T./b,t.parallel_gradient_T_m./b,
        t.normal_curvature_m_inv,t.geodesic_curvature_m_inv,t.radial_log_strength_m_inv,
        t.binormal_log_strength_m_inv,t.contravariant_metric,t.shear_m_inv,t.wells)
    (;tube=gauged,b)
end

function g_field_gauge_direction(trace,scales)
    t = trace.geometry
    gauge = g_field_gauge(t,scales)
    mid = (length(t.strength_T)+1)÷2
    dlog = trace.samples[1,mid]/t.strength_T[mid]
    samples = copy(trace.samples)
    samples[1,:] .= (samples[1,:] .- dlog .* t.strength_T)./gauge.b
    samples[2,:] .= (samples[2,:] .- dlog .* t.parallel_gradient_T_m)./gauge.b
    (;geometry=gauge.tube,samples,dlog)
end

function benchmark_g_screen(case, parameters, scales)
    geometry = Coils.manufacture(case.layout, parameters, case.limits;
        gradients=false, case.certificate)
    geometry.feasible || return nothing
    tube = benchmark_g_tube(case, parameters, 97)
    all(j -> Coils.signed_distance(case.region, Tuple(tube.position_m[:, j])) < 0,
        eachindex(tube.arc_m)) || return nothing
    neo = monoenergetic_transport(tube; pitch_cells=60, reference_radius_m=case.region.major_radius)
    neo.closed_cells > 0 || return nothing
    gauge = g_field_gauge(sample_tube(tube,12),scales)
    linear = benchmark_g_linear(benchmark_g_kinetics(gauge.tube,scales;fine=false),(0.40,0.65))
    mixing_length = linear.maximum_mixing_length*scales.speed_m_s*scales.gyroradius_m/gauge.b^2
    (;ripple=neo.ripple_3_2,mixing_length,linear=linear.rows,manufacturing_margins=geometry.margins)
end

function benchmark_g_directions(case, count)
    rng = MersenneTwister(case.seed + 1)
    weights = fill(0.3, length(case.parameters))
    for j in 1:case.layout.coil_count
        ids = Coils.geom_indices(case.layout, j)
        weights[ids[1:3]] .= 0.08
        weights[ids[end-1]] = 0.10abs(case.parameters[ids[end-1]])
        weights[ids[end]] = 0.0
    end
    directions = Matrix(qr(randn(rng, length(weights), count)).Q)[:, 1:count]
    directions .*= weights
    # Total ampere-turns can vary independently of relative coil currents.
    # This degree of freedom carries its native magnetic-energy/quench cost.
    for j in 1:case.layout.coil_count
        k = Coils.geom_indices(case.layout,j)[end-1]
        directions[k,end] += 0.32case.parameters[k]
    end
    directions
end

function optimize_benchmark_g(case, scales, baseline, directions, weight, start; iterations)
    project(x) = clamp.(x, -1.0, 1.0)
    function objective(measure)
        weight * log(measure.ripple / baseline.ripple) +
            (1 - weight) * (measure.mixing_length - baseline.mixing_length) /
            max(abs(baseline.mixing_length), 1e-8)
    end
    parameters(x) = case.parameters + directions * x
    function evaluate(x, gradient, measurement=nothing)
        point = parameters(x)
        value = measurement === nothing ? benchmark_g_screen(case, point, scales) : measurement
        value === nothing && return nothing
        gradient || return (;value=objective(value), measurement=value)
        coarse = benchmark_g_tube(case, point, 9)
        gauge = g_field_gauge(coarse,scales)
        kinetics = benchmark_g_kinetics(gauge.tube, scales; fine=false)
        ky = argmax(row -> row.growth / row.ky^2, value.linear).ky
        dominant = leading_gk_mode(kinetics, 0.0, ky)
        g = map(axes(directions, 2)) do i
            direction = view(directions, :, i)
            tangent = flux_tube_direction(case.layout, point, direction, case.seed_position,
                case.radial_direction; case.half_length_m, points=97)
            δr = monoenergetic_direction(tangent;
                pitch_cells=60, reference_radius_m=case.region.major_radius).ripple_3_2
            mode_trace = g_field_gauge_direction((;geometry=sample_tube(tangent.geometry,12),
                samples=tangent.samples[:,1:12:end]),scales)
            δt = real(gk_eigenvalue_direction(kinetics,scales,dominant,mode_trace)) *
                scales.speed_m_s*scales.gyroradius_m/(gauge.b*ky)^2 -
                2mode_trace.dlog*value.mixing_length
            weight * δr / value.ripple + (1 - weight) * δt / max(abs(baseline.mixing_length), 1e-8)
        end
        (;value=objective(value), gradient=g, measurement=value)
    end
    origin = evaluate(start, false) === nothing ? zeros(length(start)) : start
    result = MHD3D.shared_projected_search(origin, project, evaluate, iterations)
    (; parameters=parameters(result.coefficients), weight, result.trace,
        screen=result.measurement)
end

# Match the toroidal angle of the two ends before imposing a periodic
# parallel-response boundary. The bootstrap solver also checks the spatial
# and magnetic mismatch of this local one-turn approximation.
function one_turn_tube(case, parameters, points)
    field = Coils.prepare_field(Coils.windings(case.layout,parameters))
    half = case.half_length_m
    for _ in 1:12
        t = trace_flux_tube(field,case.seed_position,case.radial_direction;half_length_m=half,points)
        angles = atan.(t.position_m[2,:],t.position_m[1,:])
        wind = abs(sum(atan(sin(b-a),cos(b-a)) for (a,b) in zip(angles,angles[2:end])))
        abs(wind-2π) < 1e-7 && return t
        wind > π || throw(DomainError(wind,"tube does not transit toroidally"))
        half *= 2π/wind
    end
    throw(ErrorException("toroidal section return did not converge"))
end

function benchmark_g_neoclassical(case, parameters, scales, coefficient; fine)
    physical = map(benchmark_g_species(scales)) do p
        NeoclassicalSpecies(p.mass*3.3436e-27,Int(p.charge),p.density*scales.density_m3,
            p.temperature*scales.energy_J,p.density_gradient/scales.gyroradius_m,
            p.temperature_gradient/scales.gyroradius_m,p.collision_frequency*scales.speed_m_s/scales.gyroradius_m)
    end
    radial = ambipolar_transport(physical,coefficient)
    tube = one_turn_tube(case,parameters,fine ? 97 : 65)
    parallel = bootstrap_response(tube,physical,radial.electric_field_V_m;
        pitch_cells=fine ? 16 : 12, energy_cells=fine ? 16 : 12)
    (; radial.electric_field_V_m, radial.ambipolar_residual, radial.heat_diffusivity_m2_s,
        radial.particle_diffusivity_m2_s, parallel.current_A_m2, parallel.linear_residual, parallel.quadrature,
        seam_distance_m=norm(tube.position_m[:,end]-tube.position_m[:,1]))
end

function benchmark_g_measure(case, parameters, scales; fine, duration, amplitude)
    tube = benchmark_g_tube(case, parameters, fine ? 193 : 97)
    seed_field = tube.strength_T[(length(tube.arc_m)+1)÷2]
    scales = GKScales(seed_field,scales.gyroradius_m*(scales.field_T/seed_field),
        scales.energy_J,scales.speed_m_s,scales.density_m3)
    neo = monoenergetic_transport(tube;
        pitch_cells=fine ? 120 : 60, reference_radius_m=case.region.major_radius)
    neoclassical = benchmark_g_neoclassical(case,parameters,scales,neo.coefficient;fine)
    kinetic_tube = benchmark_g_tube(case, parameters, fine ? 17 : 9)
    kinetics = benchmark_g_kinetics(kinetic_tube, scales; fine)
    modes = PerpendicularModes(fine ? 2 : 1, 0.55, 0.65)
    began = time_ns()
    transit = case.region.major_radius/scales.gyroradius_m
    run = evolve_gyrokinetic(kinetics, scales, modes; duration=duration*transit,
        maximum_step=(fine ? 0.004 : 0.008)*transit, amplitude=amplitude/transit,
        maximum_delta_f=0.3, extend_until_stationary=true)
    (; neoclassical, density_m3=scales.density_m3, temperature_J=scales.energy_J,
        field_T=scales.field_T, ripple_3_2=neo.ripple_3_2, pitch_wells=length(tube.wells), orbit_cells=neo.closed_cells,
        ion_heat_W_m2=run.heat_W_m2[1, 2], electron_heat_W_m2=run.heat_W_m2[2, 2],
        ion_particles_m2_s=run.particle_m2_s[1, 2], electron_particles_m2_s=run.particle_m2_s[2, 2],
        run.flux_window_change, run.energy_window_change, run.quasi_stationary, run.measurement_windows,
        run.averaging_window_duration, run.gradient_drive_J, run.collision_loss_J,
        heat_diffusivity_m2_s=run.heat_diffusivity_m2_s,
        run.normalized_duration, run.entropy_weighted_delta_f,
        independent_balance=run.balance.relative_defect, run.numerical_floor_injection_J,
        run.free_energy_J, run.accepted, run.rejected, elapsed_seconds=(time_ns() - began) * 1e-9)
end

function g_metric_gap(a, b)
    names = (:ripple_3_2, :ion_heat_W_m2, :electron_heat_W_m2, :ion_particles_m2_s, :electron_particles_m2_s)
    NamedTuple{names}(map(k -> abs(getproperty(a, k) - getproperty(b, k)), names))
end

function benchmark_g_qualify(case, parameters, scales, screen; duration, amplitude)
    wires = Coils.windings(case.layout, parameters)
    magnet = Coils.engineering_audit(wires, case.region)
    coarse = benchmark_g_measure(case, parameters, scales; fine=false, duration, amplitude)
    refined = benchmark_g_measure(case, parameters, scales; fine=true, duration, amplitude)
    margin = magnet["worst_normalized_engineering_margin"]
    error_band = g_metric_gap(coarse, refined)
    relative(a, b, diff) = diff / max(abs(a), abs(b), eps(Float64))
    refinement = max(relative(coarse.ripple_3_2, refined.ripple_3_2, error_band.ripple_3_2),
        relative(coarse.ion_heat_W_m2, refined.ion_heat_W_m2, error_band.ion_heat_W_m2))
    score = margin isa Real && isfinite(margin) ?
        [refined.ripple_3_2, refined.ion_heat_W_m2, screen.mixing_length, margin, refinement] : nothing
    computed = row -> row.quasi_stationary && row.ion_heat_W_m2 > 0 &&
        row.neoclassical.ambipolar_residual < 1e-8 && row.neoclassical.linear_residual < 1e-8 &&
        row.independent_balance < 1e-6 && row.numerical_floor_injection_J == 0
    accepted = score !== nothing && margin >= 0 && isempty(magnet["engineering_violations"]) &&
        all(computed, (coarse, refined))
    (; parameters, screen, coarse, refined, magnet, error_band, score, accepted)
end

function benchmark_g(; seed=29517, duration=100.0, amplitude=1.0, iterations=3)
    case = benchmark_g_start(; seed)
    scales = benchmark_g_scales(case)
    initial = benchmark_g_screen(case, case.parameters, scales)
    initial === nothing && throw(ErrorException("Benchmark G initial coil trace failed screening"))
    directions = benchmark_g_directions(case, 4)
    weights = (0.20, 0.70, 0.95)
    starts = ([0.0, 0.0, 0.0, 0.0], [0.10, 0.13, -0.12, 0.08],
        [-0.14, 0.12, 0.11, 0.07])
    # Index-owned slots keep optimizer, IC and reductions independent of scheduling.
    results = Vector{NamedTuple}(undef,length(weights)+1)
    Threads.@threads for k in eachindex(results)
        if k == 1
            results[k] = benchmark_g_qualify(case,case.parameters,scales,initial;duration,amplitude)
        else
            i = k-1
            d = optimize_benchmark_g(case,scales,initial,directions,weights[i],starts[i];iterations)
            results[k] = merge(d,benchmark_g_qualify(case,d.parameters,scales,d.screen;duration,amplitude))
        end
    end
    baseline, rows = first(results), results[2:end]
    qualified = unique(i -> rows[i].parameters, findall(row -> row.accepted, rows))
    pareto = qualified[MHD3D.M.pareto_indices([rows[i].score for i in qualified], [-1,-1,-1,1,-1])]
    improvement = findall(rows) do row
        row.accepted && row.refined.ripple_3_2 < 0.90baseline.refined.ripple_3_2 &&
            row.refined.ion_heat_W_m2 < 0.90baseline.refined.ion_heat_W_m2
    end
    passed = baseline.accepted && length(pareto) >= 2 && !isempty(intersect(improvement, pareto))
    (; seed, duration, amplitude, initial=baseline, rows, pareto, improvement, passed,
        full_physics_verified_net_gain=false)
end
