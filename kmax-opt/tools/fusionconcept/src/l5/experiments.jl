# The two workloads specify the physical region and launch ensemble. The
# currents and every XYZ Fourier coefficient are independent design variables.
function circular_seed!(coefficients, coil, center, u, v, radius, rng;
        normal_perturbation=0.0, planar_perturbation=0.015)
    coefficients[:, 1, coil] .= center
    coefficients[:, 2, coil] .= radius .* u
    coefficients[:, 3, coil] .= radius .* v
    n = cross3(u, v)
    for k in 4:size(coefficients, 2)
        coefficients[:, k, coil] .= (planar_perturbation*randn(rng) .* u .+ planar_perturbation*randn(rng) .* v .+
            normal_perturbation * randn(rng) .* n) ./ (k ÷ 2)^2
    end
end

add3(x, y) = (x[1] + y[1], x[2] + y[2], x[3] + y[3])
scale3(x, a) = (a * x[1], a * x[2], a * x[3])
cross3(x, y) = (x[2] * y[3] - x[3] * y[2], x[3] * y[1] - x[1] * y[3],
    x[1] * y[2] - x[2] * y[1])
point3(x) = (x[1], x[2], x[3])

function benchmark_case(kind::Symbol; seed::Int=113, budget::Float64=1.0,
        workload::Symbol=kind === :open ? :axial_well : :circulation, handedness::Int=1,
        coil_count::Union{Nothing,Int}=nothing, wire_radius::Union{Nothing,Float64}=nothing,
        planar_scatter::Float64=workload === :phase_resolved ? 1.0 : 0.0)
    rng = MersenneTwister(seed)
    open = kind === :open
    (open || kind === :closed) || throw(ArgumentError("choose :open or :closed"))
    workload in (open ? (:axial_well,) : (:circulation, :clearance, :phase_resolved)) && handedness in (-1, 1) ||
        throw(ArgumentError("choose an objective for the physical region and a signed handedness"))
    production_torus = !open && (workload === :phase_resolved || coil_count !== nothing)
    ncoils = something(coil_count, open ? 7 : production_torus ? 12 : 9)
    radius = something(wire_radius, production_torus ? 0.14 : 0.05)
    if production_torus
        ncoils in 12:16 && 0.12 <= radius <= 0.18 && 0.0 <= planar_scatter <= 1.0 ||
            throw(ArgumentError("certified toroidal trials use 12–16 windings, a 0.12–0.18 m winding radius and bounded planar scatter"))
    else
        coil_count === nothing && wire_radius === nothing && planar_scatter == 0.0 ||
            throw(ArgumentError("available only for certified toroidal trials"))
    end
    segments = 16
    layout = FourierLayout(3, segments, ncoils)
    coefficients = zeros(3, 7, ncoils)
    minor = open ? 1.22 : 1.10
    axial = open ? 8.2 : 5.6
    coil_radius = open ? 2.81 : production_torus ? 3.05 : 2.88
    # Keep the order of total initial ampere-turns comparable as the number
    # of independent windings changes. The optimizer may redistribute them.
    center_current = open ? 3.25e6 : 45.0e6 / ncoils
    for c in 1:ncoils
        winding_scatter = production_torus ? 0.012 + 0.023planar_scatter : 0.005
        winding_size = coil_radius * (1 + winding_scatter * randn(rng))
        if open
            z = 2axial * (c - 1) / (ncoils - 1) - axial
            circular_seed!(coefficients, c, (0.0, 0.0, z), (1.0, 0.0, 0.0),
                (0.0, 1.0, 0.0), winding_size, rng; normal_perturbation=0.01)
        else
            reflection_plane = c == 1 || (iseven(ncoils) && c == ncoils ÷ 2 + 1)
            jitter = production_torus && !reflection_plane ? (0.12 + 0.08planar_scatter) * (2rand(rng) - 1) : 0.0
            angle_over_pi = 2 * (c - 1 + jitter) / ncoils
            s, k = sinpi(angle_over_pi), cospi(angle_over_pi)
            center_offset = production_torus ? (0.025 + 0.135planar_scatter)*randn(rng) : 0.0
            vertical_offset = production_torus ? (0.025 + 0.095planar_scatter)*randn(rng) : 0.0
            R = axial + center_offset
            circular_seed!(coefficients, c, (R*k, R*s, vertical_offset), (k, s, 0.0),
                (0.0, 0.0, -1.0), winding_size, rng; planar_perturbation=0.015 + 0.055planar_scatter)
        end
    end
    current_scatter = production_torus ? 0.025 + 0.095planar_scatter : 0.012
    currents = center_current .* (1 .+ current_scatter .* randn(rng, ncoils))
    if !open
        # Reflect the planar half-array so the initial Poincaré return is
        # neutral. The optimizer immediately releases this symmetry.
        for c in (ncoils ÷ 2 + 2):ncoils
            partner = ncoils + 2 - c
            coefficients[:, :, c] .= coefficients[:, :, partner]
            coefficients[2, :, c] .*= -1
            currents[c] = currents[partner]
        end
    end
    radii = fill(radius, ncoils)
    x0 = pack(layout, coefficients, currents, radii)
    coefficient_travel = production_torus ? 1.48 : 1.30
    lower = pack(layout, coefficients .- coefficient_travel, fill(0.6e6, ncoils), radii)
    upper = pack(layout, coefficients .+ coefficient_travel,
        fill(open ? 17.0e6 : production_torus ? 1.20e8/ncoils : 13.0e6, ncoils), radii)
    current_scale = production_torus ? 1.08e7 / ncoils : 1.20e6
    scale = pack(layout, fill(open ? 0.11 : 0.14, size(coefficients)), fill(current_scale, ncoils), ones(ncoils))
    region = open ? CylinderRegion(minor, axial) : TorusRegion(axial, minor)
    launch_region = open ? CylinderRegion(0.72minor, 0.16axial) : TorusRegion(axial, 0.78minor)
    line_region = open ? CylinderRegion(0.9minor, 0.16axial) : TorusRegion(axial, 0.92minor)
    physical_reserve_m = production_torus ? 0.010 : 0.0
    # Keep the 1.10 m L5 build allowance and the 0.08 m port-to-port
    # conductor gap. The reserve applies to the certified chord and curve.
    limits = GeometryLimits(region; clearance=1.10 + physical_reserve_m, min_gap=0.08 + physical_reserve_m,
        min_bend_radius=0.45,
        max_total_length=1.35ncoils*2π*coil_radius, max_energy=budget * (open ? 3.8e9 : 5.4e9),
        max_force=5.0e8, max_peak_field_T=32.0, max_stress_Pa=4.0e8, support_section_m2=1.35)
    certificate = production_torus ? GeometryCertificate(layout) : nothing
    return (;kind, seed, budget, workload, handedness, planar_scatter, layout, x0, lower, upper, scale, region, launch_region,
        line_region, limits, certificate, physical_reserve_m, minor, axial)
end

function benchmark_manufacture(case, design; gradients=true)
    manufacture(case.layout, design, case.limits; gradients, certificate=case.certificate)
end

function log_field_cost!(adjoints, field, position, weight)
    B = magnetic_field(field, position)
    B2 = dot(B, B)
    pullback = field_vjp!(adjoints, field, position, scale3(B, weight/B2))
    return (0.5weight * log(B2), pullback)
end

function wall_penalty(region, position; offset=0.0, scale=1.0)
    distance = signed_distance(region, position)
    excess = max(0.0, (distance + offset)/scale)
    iszero(excess) && return (0.0, (0.0, 0.0, 0.0))
    return (excess^2, scale3(distance_gradient(region, position), 2excess/scale))
end

function open_line_loss!(adjoints, field, case, launch, direction)
    nsteps = 18
    h = direction * 0.98case.axial/nsteps
    function loss(k, p)
        cost, grad = wall_penalty(case.region, p; offset=0.06case.minor, scale=case.minor)
        cost /= 2nsteps
        grad = scale3(grad, 1/(2nsteps))
        # Conservation of magnetic moment gives the escape barrier B_end/B_launch
        # along either outgoing branch. Average the last few samples to avoid a
        # single-point barrier.
        weight = k == 0 ? 0.425 : k >= nsteps - 2 ? -0.425 / 3 : 0.0
        if !iszero(weight)
            value, direct = log_field_cost!(adjoints, field, p, weight)
            cost += value
            grad = add3(grad, direct)
        end
        return cost, grad
    end
    return fieldline_adjoint!(adjoints, field, launch, h, nsteps, loss).loss
end

function torus_coordinates(position, major)
    x, y, z = position
    R = hypot(x, y)
    return R - major, z, (x/R, y/R, 0.0)
end

function toroidal_adjoint_rhs(field, state)
    R, Z, phi = state
    s, c = sincos(phi)
    x = (R*c, R*s, Z)
    B = magnetic_field(field, x)
    radial = (c, s, 0.0)
    toroidal = (-s, c, 0.0)
    Br, Bphi = dot(B, radial), dot(B, toroidal)
    R > 0.0 && Bphi > 1e-7 || throw(DomainError(Bphi, "toroidal section is not transverse"))
    fR, fZ = R*Br/Bphi, R*B[3]/Bphi
    return (fR, fZ, 1.0), (;x, B, Br, Bphi, radial, toroidal, fR, fZ, R)
end

function toroidal_adjoint_pullback!(adjoints, field, tape, bar)
    (;x, B, Br, Bphi, radial, toroidal, fR, fZ, R) = tape
    barR, barZ, _ = bar
    denominator = -(barR*fR + barZ*fZ)/Bphi
    Bbar = add3(scale3(add3(scale3(radial, barR), (0.0, 0.0, barZ)), R/Bphi),
        scale3(toroidal, denominator))
    xbar = field_vjp!(adjoints, field, x, Bbar)
    Rbar = dot(xbar, radial) + (barR*Br + barZ*B[3])/Bphi
    phibar = R*dot(xbar, toroidal) + barR*R - denominator*Br
    return (Rbar, xbar[3], phibar), 0.0
end

function closed_line_loss!(adjoints, field, case, launch, direction)
    steps_per_turn = 60
    circulation_workload = case.workload === :circulation
    nsteps = circulation_workload ? steps_per_turn : 2steps_per_turn
    h = direction * 2π/steps_per_turn
    R = hypot(launch[1], launch[2])
    state = (R, launch[3], atan(launch[2], launch[1]))
    u0, v0 = R - case.axial, launch[3]
    r0sq = u0^2 + v0^2
    function loss(k, p)
        u, v = p[1] - case.axial, p[2]
        r = hypot(u, v)
        if circulation_workload
            # First sweep emphasizes rotational transform and near-core
            # trajectories. The second sweep below emphasizes tube clearance.
            excess = max(0.0, (r - 0.83case.minor)/case.minor)
            error = (r^2 - r0sq)/case.minor^2
            weight = k == nsteps ? 0.21 : 1/(2nsteps)
            cost = weight * (1.8error^2 + 8excess^2)
            radial = weight * (7.2error/case.minor^2 + 16excess/(case.minor*max(r, eps())))
            bar = (radial*u, radial*v, 0.0)
            if k == nsteps && r0sq > 0.04case.minor^2
                phase_weight = -0.33case.handedness*direction/r0sq
                cost += phase_weight*(u0*v-v0*u)
                bar = add3(bar, (-phase_weight*v0, phase_weight*u0, 0.0))
            end
            return cost, bar
        end
        # Allow surfaces to breathe between sections while penalizing their
        # approach to the physical wall and turn-to-turn radial excursions.
        excess = max(0.0, (r - 0.83case.minor)/case.minor)
        error = (r^2 - r0sq)/case.minor^2
        at_return = k > 0 && k % steps_per_turn == 0
        radial_weight = at_return ? 0.72 : 0.12/nsteps
        wall_weight = 48.0 / nsteps
        cost = radial_weight * error^2 + wall_weight * excess^2
        derivative = 4radial_weight*error/case.minor^2 + 2wall_weight*excess/(case.minor*max(r, eps()))
        bar = (derivative*u, derivative*v, 0.0)
        if k == steps_per_turn && r0sq > 0.04case.minor^2
            # Penalize a low signed poloidal return phase. Normalizing by
            # both radial distances avoids treating outward translation as
            # rotation. The preference applies to fields alone.
            r0 = sqrt(r0sq)
            terminal_radius = hypot(r, 0.015case.minor)
            signed_weight = case.handedness * direction
            angular_numerator = signed_weight * (u0*v - v0*u)
            phase = angular_numerator/(r0*terminal_radius)
            shortfall = max(0.0, sin(2π*0.060) - phase)
            phase_weight = 1.45
            cost += phase_weight * shortfall^2
            pullback = -2phase_weight*shortfall/(r0*terminal_radius)
            bar = add3(bar, (pullback*(-signed_weight*v0 - angular_numerator*u/terminal_radius^2),
                pullback*(signed_weight*u0 - angular_numerator*v/terminal_radius^2), 0.0))
        end
        return cost, bar
    end
    result = _trajectory_adjoint(x -> toroidal_adjoint_rhs(field, x),
        (tape, bar) -> toroidal_adjoint_pullback!(adjoints, field, tape, bar), state, h, nsteps, loss)
    return result.loss
end
function orbit_loss!(adjoints, field, case, species, launch, pitch)
    closed = case.kind === :closed
    clearance_workload = case.workload === :clearance
    nsteps = !closed ? 20 : clearance_workload ? 60 : 40
    path_length = !closed ? 2.2case.axial : (clearance_workload ? 2.60π : 1.85π)*case.axial
    h = path_length/nsteps/particle_speed(species)
    initial_B = magnetic_field(field, launch)
    initial_strength = norm(initial_B)
    gyroradius_factor = sqrt(2species.mass_kg * species.energy_eV * BORIS_ELEMENTARY_CHARGE_C * (1 - pitch^2)) /
        (abs(species.charge_C) * sqrt(initial_strength))
    launch_strength_gradient = Ref(0.0)
    function loss(k, state)
        p = point3(state)
        value, bar = wall_penalty(case.region, p; offset=0.14case.minor, scale=case.minor)
        if clearance_workload
            B = magnetic_field(field, p)
            magnitude = norm(B)
            rho = gyroradius_factor / sqrt(magnitude)
            distance = signed_distance(case.region, p)
            excess = max(0.0, (distance + rho + 0.04case.minor)/case.minor)
            value = excess^2
            rho_bar = 2excess/case.minor
            bar = scale3(distance_gradient(case.region, p), rho_bar)
            if !iszero(rho_bar)
                magnitude_bar = -rho_bar*rho/(2magnitude)
                field_bar = field_vjp!(adjoints, field, p, scale3(B, magnitude_bar/(nsteps*magnitude)))
                bar = add3(bar, scale3(field_bar, nsteps))
                launch_strength_gradient[] -= rho_bar*rho/(2nsteps*initial_strength)
            end
        end
        if closed
            u, v, radial = torus_coordinates(p, case.axial)
            u0, v0, _ = torus_coordinates(launch, case.axial)
            # Compare distances on each local cross section, so streaming
            # around the device is not itself penalized.
            delta = (u^2 + v^2 - u0^2 - v0^2)/case.minor^2
            weight = clearance_workload ? 0.045 : 0.10
            value += weight*delta^2
            bar = add3(bar, scale3(add3(scale3(radial, u), (0.0, 0.0, v)),
                4weight*delta/case.minor^2))
        end
        return value/nsteps, (bar[1]/nsteps, bar[2]/nsteps, bar[3]/nsteps, 0.0)
    end
    result = kinetic_guiding_center_adjoint!(adjoints, field, launch, species.energy_eV * BORIS_ELEMENTARY_CHARGE_C,
        pitch, species.mass_kg, species.charge_C, h, nsteps, loss)
    if !iszero(launch_strength_gradient[])
        field_vjp!(adjoints, field, launch, scale3(initial_B, launch_strength_gradient[]/initial_strength))
    end
    return result.loss
end

function training_launches(case)
    if case.kind === :open
        rad = case.minor
        return [(0.0, 0.0, 0.0), (0.44rad, 0.0, 0.0), (-0.27rad, 0.38rad, 0.0),
            (-0.21rad, -0.40rad, 0.0)]
    end
    launches = Vec3[(case.axial, 0.0, 0.0)]
    launch_sections = case.workload === :circulation ? ((0.0, 0.64), (π/3, 0.84)) :
        ((0.0, 0.42), (0.57π, 0.72), (1.31π, 0.86))
    for (angle, fraction) in launch_sections, poloidal in (π/4, 3π/4, 5π/4, 7π/4)
        s, c = sincos(angle)
        sp, cp = sincos(poloidal)
        R = case.axial + fraction * case.minor * cp
        push!(launches, (R*c, R*s, fraction * case.minor*sp))
    end
    return launches
end

function boundary_leakage!(adjoints, field, case)
    leakage = 0.0
    weight = 9.0/(24*12)
    for section in 0:23, poloidal in 0:11
        s, c = sincos(2π*(section + 0.37)/24)
        p, q = sincos(2π*poloidal/12)
        R = case.axial + case.minor*q
        point = (R*c, R*s, case.minor*p)
        normal = (c*q, s*q, p)
        B = magnetic_field(field, point)
        strength2 = dot(B, B)
        normal_field = dot(B, normal)
        # Relative squared normal field integrated with the torus area weight.
        normalized_area = weight * R/case.axial
        leakage += normalized_area*normal_field^2/strength2
        Bbar = scale3(add3(normal, scale3(B, -normal_field/strength2)),
            2normalized_area*normal_field/strength2)
        field_vjp!(adjoints, field, point, Bbar)
    end
    return leakage
end

function benchmark_objective(case, design)
    field = prepare_field(windings(case.layout, design))
    launches = training_launches(case)
    n = length(launches)
    partial = Vector{Tuple{Float64,Vector{Float64}}}(undef, n)
    Threads.@threads for j in eachindex(launches)
        p = launches[j]
        local grad = field_gradient_buffer(field)
        cost = 0.0
        strength = norm(magnetic_field(field, p))
        field_floor = case.kind === :open ? 1.26 : 0.90
        floor_weight = case.kind === :open ? 8.0 : 1.0
        if strength < field_floor
            B = magnetic_field(field, p)
            shortfall = (field_floor - strength)/field_floor
            field_vjp!(grad, field, p, scale3(B, -2.0floor_weight*shortfall / (strength * field_floor)))
            cost += floor_weight*shortfall^2
        end
        try
            for direction in (-1.0, 1.0)
                if case.kind === :open
                    cost += open_line_loss!(grad, field, case, p, direction)
                else
                    cost += closed_line_loss!(grad, field, case, p, direction)
                end
            end
        catch err
            err isa DomainError || rethrow()
            cost = Inf
        end
        partial_gradient = winding_pullback(case.layout, grad.vertices, grad.currents, grad.radii)
        partial[j] = (cost, partial_gradient)
    end
    orbit_results = Vector{Tuple{Float64,Vector{Float64}}}(undef, n)
    Threads.@threads for j in eachindex(launches)
        local grad = field_gradient_buffer(field)
        pitch = if case.workload !== :clearance
            (iseven(j) ? 1.0 : -1.0) * (0.48 + 0.11mod(j, 4))
        else
            (iseven(j) ? 1.0 : -1.0) * (0.20, 0.47, 0.72, 0.92)[mod1(j, 4)]
        end
        species = (case.workload !== :clearance ? j <= n ÷ 2 : mod(j, 3) != 0) ? ALPHA_3P5MEV : DEUTERON_15KEV
        loss = try
            orbit_loss!(grad, field, case, species, launches[j], pitch)
        catch err
            err isa DomainError || rethrow()
            Inf
        end
        orbit_results[j] = (loss, winding_pullback(case.layout, grad.vertices, grad.currents, grad.radii))
    end
    orbit_weight = case.kind === :open ? 0.25 : case.workload === :circulation ? 1.55 : 1.30
    value = sum(first, partial)/n + orbit_weight * sum(first, orbit_results)/n
    gradient = (sum(last, partial) + orbit_weight .* sum(last, orbit_results))/n
    if case.workload === :clearance
        wall_adjoint = field_gradient_buffer(field)
        value += boundary_leakage!(wall_adjoint, field, case)
        gradient .+= winding_pullback(case.layout, wall_adjoint.vertices, wall_adjoint.currents, wall_adjoint.radii)
    end
    return (;value, gradient)
end

const CLOSED_PHASE_ITERATIONS = (100, 135, 90, 65, 56, 22, 18)

function optimize_benchmark(case; iterations=case.workload === :phase_resolved ? CLOSED_PHASE_ITERATIONS : 22,
        outer_iterations::Int=1)
    if case.workload === :phase_resolved
        iterations isa Tuple{Vararg{Int}} ||
            throw(ArgumentError("phase-resolved search needs integer iteration budgets by phase"))
        return optimize_phase_resolved_closed(case; iterations)
    end
    iterations isa Int || throw(ArgumentError("this workload needs one iteration budget"))
    geometry(x, gradients=true) = benchmark_manufacture(case, x; gradients)
    return optimize(x -> benchmark_objective(case, x), geometry, case.x0;
        lower=case.lower, upper=case.upper, scale=case.scale,
        options=OptimizerOptions(;iterations, outer_iterations))
end


# Holdout lines have a separate field evaluator and integration grid. The
# closed test measures rotation about a numerically located periodic magnetic
# axis on fixed toroidal sections, rather than about the design-region center.
@inline function replay_rk4(rhs, state, t, h)
    k1 = rhs(state, t)
    k2 = rhs(add3(state, scale3(k1, h/2)), t + h/2)
    k3 = rhs(add3(state, scale3(k2, h/2)), t + h/2)
    k4 = rhs(add3(state, scale3(k3, h)), t + h)
    return add3(state, scale3(add3(add3(k1, k4), scale3(add3(k2, k3), 2.0)), h/6))
end

@inline function toroidal_rhs(field, state, phi, orientation=1.0)
    R, Z, _ = state
    s, c = sincos(phi)
    Bx, By, Bz = field((R*c, R*s, Z))
    Bphi = -s*Bx + c*By
    if !(R > 0.0 && isfinite(Bphi) && orientation*Bphi > 1e-7)
        return (NaN, NaN, 0.0)
    end
    return (R*(c*Bx + s*By)/Bphi, R*Bz/Bphi, 0.0)
end

function toroidal_return!(path, field, start, steps, case; enforce_wall=true)
    all(isfinite, start) && start[1] > 0 || return nothing
    inside(point) = hypot(point[1] - case.axial, point[2]) < case.minor
    enforce_wall && !inside(start) && return nothing
    Bphi = field((start[1], 0.0, start[2]))[2]
    isfinite(Bphi) && abs(Bphi) > 1e-7 || return nothing
    orientation = sign(Bphi)
    rhs(x, phi) = toroidal_rhs(field, x, phi, orientation)
    h = 2π / steps
    previous = start
    for k in 1:steps
        current = replay_rk4(rhs, previous, (k - 1)*h, h)
        all(isfinite, current) && current[1] > 0 || return nothing
        if enforce_wall && !(inside(current) && inside(scale3(add3(previous, current), 0.5)))
            return nothing
        end
        path === nothing || (path[k] = current)
        previous = current
    end
    closing_Bphi = field((previous[1], 0.0, previous[2]))[2]
    isfinite(closing_Bphi) && orientation*closing_Bphi > 1e-7 ? previous : nothing
end

function periodic_axis_residual(field, point, steps, case)
    result = toroidal_return!(nothing, field, point, steps, case)
    result === nothing ? nothing : (result[1] - point[1], result[2] - point[2])
end

function damped_periodic_axis(field, initial, steps, case)
    point = initial
    residual(p) = periodic_axis_residual(field, p, steps, case)
    δ = 1e-5case.minor
    shifts = ((δ, 0.0, 0.0), (0.0, δ, 0.0))
    for _ in 1:12
        value = residual(point)
        value === nothing && return nothing
        norm(value) < 1e-9case.minor && return point
        jacobian = zeros(2, 2)
        for d in 1:2
            right = residual(add3(point, shifts[d]))
            left = residual(add3(point, scale3(shifts[d], -1.0)))
            (right === nothing || left === nothing) && return nothing
            jacobian[:, d] .= (right .- left) ./ (2δ)
        end
        abs(det(jacobian)) > 1e-10 || return nothing
        step = jacobian \ collect(value)
        factor = min(1.0, 0.25case.minor/norm(step))
        accepted = false
        for _ in 1:8
            moved = (point[1] - factor*step[1], point[2] - factor*step[2], 0.0)
            target = residual(moved)
            if target !== nothing && norm(target) < norm(value)
                point = moved
                accepted = true
                break
            end
            factor /= 2
        end
        accepted || return nothing
    end
    nothing
end

function periodic_axis_solution(field, case, steps)
    # Try the nominal center first, then a small deterministic coarse disk.
    # The trial region check still applies to every return-map evaluation.
    starts = [(case.axial, 0.0, 0.0)]
    for fraction in (0.4, 0.72), j in 0:7
        s, c = sincos(j*π/4)
        radius = fraction*case.minor
        push!(starts, (case.axial + radius*c, radius*s, 0.0))
    end
    for initial in starts
        coarse = damped_periodic_axis(field, initial, steps, case)
        coarse === nothing && continue
        fine = damped_periodic_axis(field, coarse, 2steps, case)
        fine === nothing && continue
        closure = periodic_axis_residual(field, fine, 4steps, case)
        closure === nothing && continue
        closure_error = norm(closure)
        axis_gap = norm(fine .- coarse)
        closure_error < 1e-7case.minor && axis_gap < 1e-5case.minor || continue
        return (; coarse, fine, closure_error_m=closure_error, axis_gap_m=axis_gap)
    end
    nothing
end

function periodic_axis(field, case, steps)
    solution = periodic_axis_solution(field, case, steps)
    solution === nothing && return nothing
    path = Vector{Vec3}(undef, steps)
    toroidal_return!(path, field, solution.coarse, steps, case) === nothing ? nothing : path
end

function closed_holdout_line(field, case, point, axis, steps, turns)
    trace = Vector{Vec3}(undef, steps)
    previous = point
    poloidal_rotation = 0.0
    previous_angle = axis === nothing ? 0.0 : atan(point[2] - axis[end][2], point[1] - axis[end][1])
    valid_phase = axis !== nothing
    min_axis_distance = Inf
    for _ in 1:turns
        result = toroidal_return!(trace, field, previous, steps, case)
        result === nothing && return (false, NaN)
        if valid_phase
            for (p, center) in zip(trace, axis)
                r, z = p[1] - center[1], p[2] - center[2]
                min_axis_distance = min(min_axis_distance, hypot(r, z))
                θ = atan(z, r)
                delta = θ - previous_angle
                poloidal_rotation += atan(sin(delta), cos(delta))
                previous_angle = θ
            end
        end
        previous = result
    end
    iota = valid_phase && min_axis_distance > 0.025case.minor ? poloidal_rotation / (2π * turns) : NaN
    return (true, iota)
end

function open_holdout_line(field, case, point, steps)
    for direction in (-1.0, 1.0)
        h = direction * 0.80case.axial / steps
        current = point
        tangent(x, _) = begin
            B = field(x)
            scale3(B, inv(norm(B)))
        end
        for k in 1:steps
            next = replay_rk4(tangent, current, (k-1)*h, h)
            mid = scale3(add3(current, next), 0.5)
            all(isfinite, next) && signed_distance(case.region, next) < 0 &&
                signed_distance(case.region, mid) < 0 || return false
            current = next
        end
    end
    return true
end

function holdout_fieldlines(field, case; lines=80, steps=256, turns=4, seed=396937)
    rng = MersenneTwister(seed)
    positions = [boris_sample_position(rng, case.line_region) for _ in 1:lines]
    if case.kind === :open
        outcomes = Vector{Bool}(undef, lines)
        Threads.@threads for i in eachindex(positions)
            outcomes[i] = open_holdout_line(field, case, positions[i], steps)
        end
        return (; retention=count(outcomes)/lines, outcomes, rows=lines, steps, toroidal_turns=0,
            axis="not_applicable", rotation_rows=0)
    end
    axis = periodic_axis(field, case, steps)
    outcomes = Vector{Bool}(undef, lines)
    estimates = Vector{Float64}(undef, lines)
    Threads.@threads for i in eachindex(positions)
        x, y, z = positions[i]
        outcomes[i], estimates[i] = closed_holdout_line(field, case, (hypot(x,y), z, 0.0), axis, steps, turns)
    end
    finite_estimates = filter(isfinite, estimates)
    n = length(finite_estimates)
    fieldline_result = (;retention=count(outcomes)/lines, outcomes, rows=lines, steps,
        toroidal_turns=turns, axis=axis === nothing ? "unresolved" : "resolved", rotation_rows=n)
    if n == 0
        return fieldline_result
    end
    mean_iota = sum(finite_estimates)/n
    same_sign = count(x -> sign(x) == sign(mean_iota), finite_estimates)/n
    return (;fieldline_result..., mean_iota, same_sign, iota_range=collect(extrema(finite_estimates)),
            iota_sample=finite_estimates)
end

function axial_profile(field, case)
    z = collect(range(-0.96case.axial, 0.96case.axial; length=33))
    values = map(z) do point
        # Cross-section mean; a large field peak on one isolated axis sample
        # does not establish a two-ended barrier.
        samples = [(0.0, 0.0, point)]
        for a in range(0.0, 2π; length=9)[1:8]
            push!(samples, (0.48case.minor*cos(a), 0.48case.minor*sin(a), point))
        end
        sum(position -> norm(field(position)), samples)/length(samples)
    end
    middle = sum(values[15:19])/5
    left_idx = argmax(view(values, 1:7))
    right_idx = 26 + argmax(view(values, 27:33))
    return (; z_m=z, B_T=values, center_B_T=middle,
        left_throat_ratio=values[left_idx]/middle, right_throat_ratio=values[right_idx]/middle,
        left_throat_z_m=z[left_idx], right_throat_z_m=z[right_idx])
end

function nonplanarity(wires)
    return maximum(wires) do wire
        vertices = wire.vertices
        centroid = sum(vertices; dims=2) ./ size(vertices, 2)
        minimum(svdvals(vertices .- centroid)) / sqrt(size(vertices, 2))
    end
end

function field_efficiency(field, case, energy)
    rng = MersenneTwister(552019)
    samples = [boris_sample_position(rng, case.region) for _ in 1:160]
    average_B2 = sum(p -> sum(abs2, field(p)), samples)/length(samples)
    volume = case.kind === :open ? 2π*case.axial*case.minor^2 : 2π^2*case.axial*case.minor^2
    return average_B2*volume/energy
end

function independent_benchmark(case, design; particles::Int=80, ion_particles::Int=56,
        lines::Int=80, line_steps::Int=256, turns::Int=4, scouting::Bool=false)
    coils = windings(case.layout, design)
    field = boris_field(coils)
    seed_offset = case.kind === :open ? 0 : 1
    alpha_seed = (scouting ? 835421 : 791923) + seed_offset
    ion_seed = (scouting ? 395229 : 953191) + seed_offset
    line_seed = scouting ? 602933 : 396937
    alpha = sample_particles(alpha_seed, ALPHA_3P5MEV, case.launch_region, particles)
    ions = sample_particles(ion_seed, DEUTERON_15KEV, case.launch_region, ion_particles)
    # Both members of a comparison see the same positions, velocities, and
    # physical time window. Optimization sees neither these particles nor
    # the full Lorentz dynamics.
    alpha_length = case.kind === :open ? 5.5case.axial : 2.7π*case.axial
    ion_length = case.kind === :open ? 5.5case.axial : 4π*case.axial
    dt = 1.15e-9
    alpha_run = validate_boris(field, ALPHA_3P5MEV, alpha, case.region;
        dt, steps=ceil(Int, alpha_length/particle_speed(ALPHA_3P5MEV)/dt))
    ion_run = validate_boris(field, DEUTERON_15KEV, ions, case.region;
        dt, steps=ceil(Int, ion_length/particle_speed(DEUTERON_15KEV)/dt))
    coarse_lines = holdout_fieldlines(field, case; lines, steps=line_steps, turns, seed=line_seed)
    fieldlines = holdout_fieldlines(field, case; lines, steps=2line_steps, turns, seed=line_seed)
    geometry = benchmark_manufacture(case, design; gradients=false)
    profile = case.kind === :open ? axial_profile(field, case) : (;)
    efficiency = field_efficiency(field, case, geometry.metrics.energy)
    certification = case.certificate === nothing ? (; kind="coarse_all_sector_error_bound") :
        (; kind="separate_chord_and_fourier_bounds",
            wall_chord_lower_m=geometry.certificate.wall.chord.lower_m,
            wall_fourier_lower_m=geometry.certificate.wall.smooth.lower_m,
            gap_chord_lower_m=geometry.certificate.pair.best_chord,
            gap_fourier_lower_m=geometry.certificate.pair.best_curve,
            wall_reserve_m=geometry.metrics.wall_clearance - (case.limits.clearance - case.physical_reserve_m),
            gap_reserve_m=geometry.metrics.winding_separation - (case.limits.min_gap - case.physical_reserve_m))
    return (; alpha_seed, ion_seed, line_seed, alpha=alpha_run, ions=ion_run, coarse_lines, fieldlines,
        geometry=(;geometry.names, geometry.margins, geometry.metrics, geometry.feasible), profile,
        certification,
        energy_efficiency=efficiency, nonplanarity_m=nonplanarity(coils))
end

function paired_gain(before, after, retained)
    improved = count(i -> !retained(before[i]) && retained(after[i]), eachindex(before))
    degraded = count(i -> retained(before[i]) && !retained(after[i]), eachindex(before))
    discordant = improved + degraded
    # One-sided exact McNemar test on the independently sampled paired launches.
    p = iszero(discordant) ? 1.0 : sum(Float64(binomial(big(discordant), k)) for k in improved:discordant) / 2.0^discordant
    return (;improved, degraded, gain=(improved-degraded)/length(before), exact_p=p)
end

function resolved_boris(row)
    return row.relative_difference < 0.03 &&
        row.paired_disagreements/row.coarse.n < 0.03 &&
        max(row.coarse.max_energy_drift, row.fine.max_energy_drift) < 1e-10 &&
        max(row.coarse.unresolved, row.fine.unresolved) == 0 && row.coarse.max_gyro_step < 0.35
end

function benchmark_gates(case, initial, final)
    alpha = paired_gain(initial.alpha.fine.outcomes, final.alpha.fine.outcomes, iszero)
    fieldlines = paired_gain(initial.fieldlines.outcomes, final.fieldlines.outcomes, identity)
    shared = Dict(
        "real_alpha_gain" => alpha.gain >= 0.15 && alpha.exact_p < 0.05,
        "both_species_step_halving_and_energy" => all(resolved_boris,
            (initial.alpha, initial.ions, final.alpha, final.ions)),
        "manufacture" => initial.geometry.feasible && final.geometry.feasible)
    if case.kind === :open
        initial_throat = min(initial.profile.left_throat_ratio, initial.profile.right_throat_ratio)
        final_throat = min(final.profile.left_throat_ratio, final.profile.right_throat_ratio)
        shared["flat_to_bilateral_field_well"] = initial_throat <= 1.05 && final_throat >= 1.30
        shared["absolute_alpha_retention"] = initial.alpha.fine.retention < 0.15 && final.alpha.fine.retention >= 0.60
    else
        shared["planarity_changed"] = initial.nonplanarity_m < 1e-12 && final.nonplanarity_m >= 1e-3
        shared["full_toroidal_fieldline_gain"] = fieldlines.gain >= 0.05 && fieldlines.exact_p < 0.05
        initial_iota = get(initial.fieldlines, :mean_iota, NaN)
        iota = get(final.fieldlines, :mean_iota, NaN)
        coarse_iota = get(final.coarse_lines, :mean_iota, NaN)
        shared["resolved_nonzero_rotation"] = abs(initial_iota) < 0.005 && abs(iota) >= 0.04 &&
            abs(iota - coarse_iota) < 0.005 && get(final.fieldlines, :same_sign, 0.0) >= 0.75 &&
            final.fieldlines.rotation_rows >= ceil(Int, final.fieldlines.rows*0.50)
    end
    return (; passed=all(values(shared)), gates=shared, alpha_gain=alpha, fieldline_gain=fieldlines)
end

experiment_data(data::NamedTuple) = Dict(string(k) => experiment_data(v) for (k,v) in pairs(data))
experiment_data(data::AbstractDict) = Dict(string(k) => experiment_data(v) for (k,v) in pairs(data))
experiment_data(data::AbstractArray) = map(experiment_data, data)
experiment_data(data::Tuple) = [experiment_data(value) for value in data]
experiment_data(data::Symbol) = string(data)
experiment_data(data::UInt8) = Int(data)
experiment_data(data::AbstractFloat) = isfinite(data) ? data : "undefined"
experiment_data(data) = data

function record_experiment(path, report)
    open(path, "w") do io
        TOML.print(io, experiment_data(report); sorted=true)
    end
    return basename(path)
end

function native_build_reserve(case, audit)
    case.physical_reserve_m == 0.0 && return true
    engineering = audit["engineering"]
    radial = get(engineering["screens"], "radial_build", Dict())
    clearance = get(radial, "clearance_m", -Inf)
    get(radial, "status", "unknown") == "met" && clearance isa Real && clearance >= case.physical_reserve_m
end

function evaluate_experiment(case, output_dir; iterations, particles, ion_particles, lines, line_steps)
    id = case.kind === :open ? "axial" : "toroidal"
    id *= "-" * string(case.seed)
    started = time_ns()
    result = optimize_benchmark(case; iterations)
    initial = independent_benchmark(case, case.x0; particles, ion_particles, lines, line_steps)
    final = independent_benchmark(case, result.x; particles, ion_particles, lines, line_steps)
    comparison = benchmark_gates(case, initial, final)
    coils = windings(case.layout, result.x)
    audit = engineering_audit(coils, case.region)
    if case.physical_reserve_m > 0.0
        margin_met = native_build_reserve(case, audit)
        comparison.gates["physical_native_radial_build_reserve"] = margin_met
        comparison = merge(comparison, (; passed=comparison.passed && margin_met))
    end
    margin = audit["worst_normalized_engineering_margin"]
    scores = (;alpha_boris_retention=final.alpha.fine.retention,
        deuteron_boris_retention=final.ions.fine.retention,
        fieldline_retention=final.fieldlines.retention, magnetic_energy_efficiency=final.energy_efficiency,
        mainline_worst_normalized_engineering_margin=margin)
    elapsed = (time_ns() - started)/1e9
    artifact = id * "-experiment.toml"
    caps = (; case.limits.clearance, case.limits.min_gap, case.physical_reserve_m,
        case.limits.max_total_length, case.limits.max_energy, case.limits.max_force,
        case.limits.max_peak_field_T, case.limits.max_stress_Pa, case.limits.support_section_m2)
    record_experiment(joinpath(output_dir, artifact), (;id, kind=case.kind, seed=case.seed, case.budget,
        case.workload, case.handedness, case.planar_scatter, case.layout.coil_count, wire_radius_m=first(coils).wire_radius,
        iteration_budget=iterations, geometry_caps=caps,
        elapsed_s=elapsed, region=bridge_region(case.region), launch_region=bridge_region(case.launch_region),
        initial, final, comparison, engineering=audit, scores, optimization=result, initial_design=case.x0))
    println(id, ": alpha ", initial.alpha.fine.retention, " -> ", final.alpha.fine.retention,
        ", field line ", initial.fieldlines.retention, " -> ", final.fieldlines.retention,
        ", rediscovery ", comparison.passed ? "pass" : "fail", " (", artifact, ")")
    flush(stdout)
    eligible = final.geometry.feasible && native_build_reserve(case, audit) &&
        resolved_boris(final.alpha) && resolved_boris(final.ions) &&
        margin isa Real && isfinite(margin)
    return (; id, case, eligible, scores, comparison, alpha=final.alpha, alpha_seed=final.alpha_seed, coils, artifact)
end

function archive_representative(row, output_dir; concept_time_limit_s)
    audit = mainline_audit(row.coils, row.case.region; time_limit_s=concept_time_limit_s)
    seed = row.id * "-paths.toml"
    export_seed(joinpath(output_dir, seed), row.coils, audit; boris=row.alpha)
    seed_data = TOML.parsefile(joinpath(output_dir, seed))
    truth = row.id * "-alpha-loss.toml"
    export_alpha_truth(joinpath(output_dir, truth), row.coils, row.case.region, row.case.launch_region,
        row.alpha; seed=row.alpha_seed)
    truth_sample = replay_alpha_truth(joinpath(output_dir, seed), joinpath(output_dir, truth))
    concept = audit["concept"]
    geometry = audit["engineering"]
    screens = geometry["screens"]
    native_core = row.case.kind !== :closed || get(get(audit, "closed_core", Dict()), "status", "unknown") == "met"
    fully_audited = seed_data["native_paths_m_exact"] && audit["field"]["status"] == "met" &&
        get(get(geometry, "magnet", Dict()), "status", "unknown") == "computed" &&
        all(name -> get(get(screens, name, Dict()), "status", "unknown") == "met",
            ("radial_build", "winding_pack_intersection")) &&
        native_build_reserve(row.case, audit) && native_core &&
        get(concept, "conservation_status", "unknown") == "met" && concept["full_physics_verified_net_gain"] === false
    truth_valid = truth_sample["status"] == "computed" && resolved_boris(row.alpha)
    println(row.id, ": native conservation ", get(concept, "conservation_status", "unknown"),
        ", alpha loss table ", truth_valid ? "resolved" : "unresolved", " (", seed, ")")
    flush(stdout)
    return Dict{String,Any}("id" => row.id, "kind" => string(row.case.kind), "seed_file" => seed,
        "alpha_truth_file" => truth, "alpha_truth_verified" => truth_valid, "fully_audited" => fully_audited,
        "rediscovered" => row.eligible && row.comparison.passed,
        "audit" => audit)
end

"""
Run two trial budgets from independently perturbed seeds in each physical region.
Archive only comparable candidates with resolved holdout dynamics in the Pareto
set, and retain all trial evidence including incomplete and rejected candidates.
"""
function run_experiments(output_dir; quick::Bool=false, iterations::Int=quick ? 3 : 44,
        phase_iterations::Tuple{Vararg{Int}}=quick ? ntuple(_ -> 2, length(CLOSED_PHASE_ITERATIONS)) : CLOSED_PHASE_ITERATIONS,
        concept_time_limit_s::Float64=130.0)
    mkpath(output_dir)
    cases = [benchmark_case(:open; seed=113),
        benchmark_case(:closed; seed=113, workload=:phase_resolved)]
    if !quick
        push!(cases, benchmark_case(:open; seed=208, budget=0.85),
            benchmark_case(:closed; seed=208, budget=0.85, workload=:clearance, handedness=-1,
                coil_count=14, wire_radius=0.16, planar_scatter=1.0))
    end
    settings = quick ? (;particles=24, ion_particles=16, lines=24, line_steps=64) :
        (;particles=96, ion_particles=64, lines=80, line_steps=256)
    rows = map(cases) do case
        trial_iterations = case.workload === :phase_resolved ? phase_iterations : iterations
        evaluate_experiment(case, output_dir; iterations=trial_iterations, settings...)
    end
    complete = filter(row -> row.eligible, rows)
    scores = [Tuple(row.scores) for row in complete]
    # Open and closed runs have different physical walls and observation
    # windows. Compute the nondominated set within each physical task.
    frontier = Int[]
    for kind in (:open, :closed)
        peers = findall(row -> row.case.kind === kind, complete)
        append!(frontier, peers[pareto_indices(scores[peers])])
    end
    selected = complete[frontier]
    frontier_rows = [Dict("id" => row.id, "kind" => string(row.case.kind),
        "metrics" => experiment_data(row.scores), "experiment" => row.artifact) for row in selected]
    representatives = Dict{String,Any}[]
    if !quick
        for kind in (:open, :closed)
            regional_frontier = filter(row -> row.case.kind === kind, selected)
            preferred_ids = Set(row.id for row in regional_frontier)
            others = filter(row -> row.case.kind === kind && !(row.id in preferred_ids), rows)
            candidates = vcat(regional_frontier, others)
            qualifiers = filter(row -> row.eligible && row.comparison.passed, candidates)
            audit_rows = isempty(qualifiers) ? candidates[1:1] : qualifiers
            for row in audit_rows
                audited = archive_representative(row, output_dir; concept_time_limit_s)
                push!(representatives, audited)
                audited["fully_audited"] && audited["alpha_truth_verified"] && break
            end
        end
    end
    audited_kinds = Set(row["kind"] for row in representatives if row["rediscovered"] && row["fully_audited"])
    criteria = Dict("axial_rediscovery" => any(row -> row.case.kind === :open && row.eligible && row.comparison.passed, rows),
        "closed_rediscovery" => any(row -> row.case.kind === :closed && row.eligible && row.comparison.passed, rows),
        "two_task_frontier" => length(Set(row.case.kind for row in selected)) == 2,
        "both_mainline_conservation_audits" => audited_kinds == Set(["open", "closed"]),
        "independent_alpha_loss_truth" => any(row -> row["rediscovered"] && row["fully_audited"] &&
            row["alpha_truth_verified"], representatives))
    report = Dict{String,Any}("schema" => "fusionconcept_l5_experiment_v1", "mode" => quick ? "smoke" : "validation",
        "passed" => !quick && all(values(criteria)), "gates" => criteria, "pareto_axes" => collect(PARETO_AXES),
        "pareto_frontiers_by_physical_task" => frontier_rows,
        "trials" => [Dict("id" => row.id, "artifact" => row.artifact, "kind" => string(row.case.kind),
            "scores" => experiment_data(row.scores), "eligible_for_frontier" => row.eligible,
            "benchmark" => experiment_data(row.comparison)) for row in rows],
        "mainline_representatives" => representatives, "report_file" => "experiments.toml")
    record_experiment(joinpath(output_dir, report["report_file"]), report)
    return report
end
