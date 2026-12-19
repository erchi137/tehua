# Physics training objectives for the closed-field benchmark. Full-orbit Boris
# replay and native engineering certification remain in the benchmark runner.
const CLOSED_ZERO_VEC = (0.0,0.0,0.0)

function closed_line_tape(field, initial, h, steps)
    rhs(state) = toroidal_adjoint_rhs(field, state)
    next, tape = _dynamics_step(rhs, initial, h)
    path = Vector{Vec3}(undef, steps + 1)
    tapes = Vector{typeof(tape)}(undef, steps)
    path[1], path[2], tapes[1] = initial, next, tape
    for k in 2:steps
        path[k+1], tapes[k] = _dynamics_step(rhs, path[k], h)
    end
    path, tapes
end

function closed_line_pullback!(adjoint, field, bars, tapes, h)
    function pullback(tape, seed)
        toroidal_adjoint_pullback!(adjoint, field, tape, seed)
    end
    carry = last(bars)
    for k in length(tapes):-1:1
        prior, _ = _dynamics_step_pullback(pullback, tapes[k], h, carry)
        carry = add3(prior, bars[k])
    end
    carry
end

closed_axis_offset(p, q) = (p[1]-q[1], p[2]-q[2], 0.0)

function edge_contact_penalty!(bars, path, case, weight; wall_m=case.minor,
        reserve_m=0.006, transition_m=0.035wall_m)
    center = (case.axial, 0.0, 0.0)
    offsets = [closed_axis_offset(point, center) for point in path]
    radii = [sqrt(sum(abs2, offset) + 1e-16) for offset in offsets]
    distances = radii .- wall_m
    peak = maximum(distances)
    temperature_m = 0.002
    contacts = [exp((distance - peak)/temperature_m) for distance in distances]
    partition = sum(contacts)
    # The unnormalized log-sum-exp is an upper bound on the sampled peak.
    # A brief contact must still contribute on a long trajectory.
    smooth_maximum = peak + temperature_m*log(partition)
    score = (smooth_maximum + reserve_m)/transition_m
    tail = exp(-abs(score))
    probability = score >= 0.0 ? inv(1 + tail) : tail/(1 + tail)
    positive_distance = transition_m*(max(score,0.0) + log1p(tail))
    derivative = weight*(tail/((1 + tail)^2 * transition_m) + 2probability/wall_m)
    for k in eachindex(bars)
        coefficient = derivative*contacts[k]/(partition*radii[k])
        bars[k] = add3(bars[k], scale3(offsets[k], coefficient))
    end
    weight*(probability + 2positive_distance/wall_m)
end

function outer_recurrence_penalty!(bars, path, case, steps, turns, weights)
    center = (case.axial, 0.0, 0.0)
    launch_offset = closed_axis_offset(first(path), center)
    launch_radius = norm(launch_offset)
    allowable_radius = launch_radius + weights.outer_excursion_allowance_m
    sustained_weight = weights.outer_excursion / (length(path)-1)
    return_weight = weights.outer_recurrence / turns
    loss = 0.0
    launch_gradient = 0.0
    for k in 2:length(path)
        offset = closed_axis_offset(path[k], center)
        radius = norm(offset)
        excess = max(0.0, (radius-allowable_radius)/case.minor)
        excess > 0.0 || continue
        # Penalize genuine sustained outward excursion without prescribing
        # a poloidal angular phase or suppressing harmless inward motion.
        weight = sustained_weight + ((k-1) % steps == 0 ? return_weight : 0.0)
        loss += weight*excess^2
        slope = 2weight*excess/case.minor
        bars[k] = add3(bars[k], scale3(offset, slope/radius))
        launch_gradient -= slope
    end
    bars[1] = add3(bars[1], scale3(launch_offset, launch_gradient/launch_radius))
    loss
end

function closed_line_terms!(line_bar, axis_bar, path, axis, line, case, steps, weights)
    (; index, turns, core) = line
    axis_center = axis[index]
    initial_offset = closed_axis_offset(first(path), axis_center)
    r0sq = sum(abs2, initial_offset)
    r0 = sqrt(r0sq)
    intermediate = core && r0 > 0.62case.minor
    breathing_tolerance = intermediate ? 0.11 : weights.breathing_tolerance
    wall = if weights.pooled_wall
        # These are physically different envelopes. Core certification
        # uses the first wall, and field-line scoring uses the design box.
        wall_m = core ? weights.native_wall_m : case.minor
        contact = core ? weights.core_contact : weights.edge_contact
        edge_contact_penalty!(line_bar, path, case, contact; wall_m, transition_m=0.012)
    else
        0.0
    end
    radial = 0.0
    for k in eachindex(path)
        if !weights.pooled_wall
            excursion = closed_axis_offset(path[k], (case.axial, 0.0, 0.0))
            r = norm(excursion) / case.minor
            excess = max(0.0, r - (core ? 0.83 : 0.94))
            if excess > 0
                w = weights.wall*(core ? 1.0 : 2.0) / length(path)
                wall += w*(excess^2 + 12excess^4)
                line_bar[k] = scale3(excursion, w*(2excess + 48excess^3)/(r*case.minor^2))
            end
        end
        if core && k > 1
            section = mod1(index + k - 1, steps)
            offset = closed_axis_offset(path[k], axis[section])
            rho = sqrt(sum(abs2, offset) + 1e-16)
            difference = rho - r0
            width = breathing_tolerance * r0
            distortion = max(0.0, abs(difference) - width)
            if distortion > 0
                breathing = intermediate ? weights.mid_breathing : weights.breathing
                w = breathing / (length(path)*case.minor^2)
                radial += w * distortion^2
                local_bar = scale3(offset, 2w*distortion*sign(difference)/rho)
                reference_bar = scale3(initial_offset,
                    -2w*distortion*(sign(difference) + breathing_tolerance)/r0)
                line_bar[k] = add3(line_bar[k], local_bar)
                line_bar[1] = add3(line_bar[1], reference_bar)
                axis_bar[section] = add3(axis_bar[section], scale3(local_bar, -1.0))
                axis_bar[index] = add3(axis_bar[index], scale3(reference_bar, -1.0))
            end
        end
    end

    phase = 0.0
    if !core
        if !weights.pooled_wall && weights.edge_contact > 0.0
            wall += edge_contact_penalty!(line_bar, path, case, weights.edge_contact)
        end
        if weights.outer_excursion > 0.0
            radial += outer_recurrence_penalty!(line_bar, path, case, steps, turns, weights)
        end
        return (; phase, radial, wall)
    end
    iota_target = intermediate ? weights.mid_iota : weights.iota_target
    phase_weight = intermediate ? weights.mid_phase : weights.phase
    floor_weight = intermediate ? 0.0 : weights.phase_floor
    return_weight = intermediate ? weights.mid_return : weights.radial
    for turn in 1:turns
        first_k, last_k = (turn-1)*steps+1, turn*steps+1
        start = closed_axis_offset(path[first_k], axis_center)
        stop = closed_axis_offset(path[last_k], axis_center)
        start2, stop2 = sum(abs2, start), sum(abs2, stop)
        min(start2, stop2) > (0.005case.minor)^2 || throw(DomainError(stop2,"training line approaches the fitted magnetic axis"))
        angular_distance = atan(start[1]*stop[2]-start[2]*stop[1], dot(start,stop))
        shortfall = max(0.0, 2π*iota_target - weights.sign*angular_distance)
        # Emphasize the worst under-rotating rays without selecting a single
        # phase or declaring a magnetic surface known at a trial point.
        phase += phase_weight*(shortfall^2 + 0.30shortfall^4)/turns
        angle_bar = -phase_weight*weights.sign*(2shortfall + 1.20shortfall^3)/turns
        pierce_shortfall = max(0.0, 2π*weights.iota_floor - weights.sign*angular_distance)
        phase += floor_weight * pierce_shortfall^2/turns
        angle_bar -= 2floor_weight*weights.sign*pierce_shortfall/turns
        initial_bar = scale3((-start[2],start[1],0.0),-angle_bar/start2)
        terminal_bar = scale3((-stop[2],stop[1],0.0),angle_bar/stop2)

        error = (stop2-r0sq)/case.minor^2
        radial += return_weight*error^2/turns
        radial_bar = 4return_weight*error/(turns*case.minor^2)
        launch_bar = scale3(initial_offset,-radial_bar)
        terminal_bar = add3(terminal_bar, scale3(stop,radial_bar))
        line_bar[1] = add3(line_bar[1], launch_bar)
        line_bar[first_k] = add3(line_bar[first_k], initial_bar)
        line_bar[last_k] = add3(line_bar[last_k], terminal_bar)
        axis_bar[index] = add3(axis_bar[index], scale3(add3(add3(initial_bar, terminal_bar), launch_bar),-1.0))
    end
    (;phase,radial,wall)
end

function closed_training_rings(case, weights)
    steps = weights.steps
    if weights.pooled_wall
        # Candidate-centered boundary rays cover one full poloidal transit
        # and a separate outer set spans the design-volume launch annulus.
        core_fraction = weights.native_core_m/case.minor
        golden_section = 1 + floor(Int, steps*(sqrt(5)-1)/2)
        sections = (1, golden_section, 1+round(Int,steps*0.28125), 1+round(Int,steps*0.71875))
        rings = [(core_fraction, 2π*(k + (j <= 2 ? 0.0 : 0.5))/8, section, true)
            for (j,section) in enumerate(sections) for k in 0:7]
        if weights.dense_outer_annulus
            append!(rings, [(fraction, 2π*(k+0.29j)/12, 1, false)
                for (j,fraction) in enumerate((0.55,0.68,0.79,0.875,0.92)) for k in 0:11])
            append!(rings, [(fraction, 2π*(k+0.31j)/8, 1+round(Int,steps*section), false)
                for (j,(fraction,section)) in enumerate(((0.80,0.25), (0.87,0.57), (0.91,0.83)))
                for k in 0:7])
            return rings
        end
        append!(rings, [(fraction, 2π*(k+0.29j)/6,
            k < 4 ? 1 : 1+round(Int,steps*(0.16+0.23mod(k+j,3))), false)
            for (j,fraction) in enumerate((0.55,0.73,0.86,0.92)) for k in 0:5])
        # Populate more near-wall phases, including starts in the scoring
        # section, without consulting individual held-out trajectories.
        append!(rings, [(fraction, 2π*(k+0.5+0.13j)/4, section, false)
            for (j,(fraction,section)) in enumerate(((0.89,1+round(Int,steps*0.37)), (0.916,1)))
            for k in 0:3])
        return rings
    end
    # Follow multiple interior radii about the fitted axis. These are
    # independent training launches, outside the acceptance holdout.
    rings = [(fraction, 2π*(k+0.23j)/weights.ring_points, 1, true)
        for (j,fraction) in enumerate((0.12, 0.25, 0.42, 0.59))
        for k in 0:weights.ring_points-1]
    append!(rings, [(fraction, 2π*(k+0.19j)/3, 1+round(Int,steps*0.41), true)
        for (j,fraction) in enumerate((0.18, 0.46, 0.58)) for k in 0:2])
    if weights.phase_floor > 0.0
        # An inner hypothesis at half the physical minor radius is the
        # smallest core that can enter the native audit. Train several of
        # its shell-center and near-edge phases at the fitted axis itself.
        append!(rings, [(fraction, angle, 1, true)
            for fraction in (0.063, 0.188, 0.313, 0.438, 0.486)
            for angle in (0.0, π/2, π, 3π/2)])
    end
    if weights.mid_phase > 0.0
        # Couple the inner and near-wall objectives through the actual
        # intermediate shells, including an off-plane launch section.
        append!(rings, [(fraction, 2π*(k+0.17j)/6, 1, true)
            for (j,fraction) in enumerate((0.66, 0.75, 0.84)) for k in 0:5])
        append!(rings, [(fraction, 2π*(k+0.19j)/5, 1+round(Int,steps*0.53), true)
            for (j,fraction) in enumerate((0.71, 0.81)) for k in 0:4])
    end
    # Edge launches always use the fixed physical containment region, not
    # the shifted or smaller interior core.
    append!(rings, [(0.91, 2π*(k+0.17j)/6, 1+round(Int,steps*section), false)
        for (j,section) in enumerate((0.27,0.73)) for k in 0:5])
    if weights.edge_contact > 0.0
        append!(rings, [(fraction, 2π*(k+0.21j)/8, index, false)
            for (j,(fraction,index)) in enumerate(((0.84,1), (0.91,1), (0.93,1+round(Int,steps*0.48))))
            for k in 0:7])
    end
    rings
end

function closed_line_ensemble(case, field, design, weights)
    n = length(case.x0)
    steps = weights.steps
    h = 2π/steps
    center = (design[n+1],design[n+2],0.0)
    axis, axis_tapes = closed_line_tape(field,center,h,steps)
    rings = closed_training_rings(case, weights)
    core_count = count(last, rings)
    edge_count = length(rings) - core_count
    lines = map(rings) do (fraction,angle,index,core)
        r = case.minor*fraction
        origin = core ? axis[index] : (case.axial,0.0,0.0)
        initial = (origin[1] + r*cos(angle), origin[2] + r*sin(angle), (index-1)*h)
        weight = weights.pooled_wall ? 0.5/(core ? core_count : edge_count) : 1/length(rings)
        line_steps = core || !weights.pooled_wall ? steps : weights.outer_steps
        (; initial, index, core, weight, steps=line_steps, turns=core ? weights.core_turns : weights.edge_turns)
    end
    line_rows = Vector{NamedTuple}(undef,length(lines))
    Threads.@threads for k in eachindex(lines)
        line = lines[k]
        line_step = 2π/line.steps
        path, tapes = closed_line_tape(field,line.initial,line_step,line.steps*line.turns)
        line_bar = fill(CLOSED_ZERO_VEC,length(path))
        local_axis_bar = fill(CLOSED_ZERO_VEC,length(axis))
        terms = closed_line_terms!(line_bar,local_axis_bar,path,axis,line,case,line.steps,weights)
        local_gradient = field_gradient_buffer(field)
        launch_bar = closed_line_pullback!(local_gradient,field,line_bar,tapes,line_step)
        if line.core
            # A core launch moves with its section of the candidate axis.
            local_axis_bar[line.index] = add3(local_axis_bar[line.index],
                (launch_bar[1], launch_bar[2], 0.0))
        end
        line_rows[k] = (;terms, line.weight, axis_bar=local_axis_bar, gradient=winding_pullback(case.layout,
            local_gradient.vertices,local_gradient.currents,local_gradient.radii))
    end

    if weights.pooled_wall
        total_phase = sum(row -> row.weight*row.terms.phase,line_rows)
        total_radial = sum(row -> row.weight*row.terms.radial,line_rows)
        total_wall = sum(row -> row.weight*row.terms.wall,line_rows)
        axis_bar = [reduce(add3,(scale3(row.axis_bar[k],row.weight) for row in line_rows)) for k in eachindex(axis)]
        coil_gradient = sum(row -> row.weight .* row.gradient,line_rows)
    else
        total_phase = sum(row -> row.terms.phase,line_rows)/length(lines)
        total_radial = sum(row -> row.terms.radial,line_rows)/length(lines)
        total_wall = sum(row -> row.terms.wall,line_rows)/length(lines)
        axis_bar = [scale3(reduce(add3,(row.axis_bar[k] for row in line_rows)),1/length(lines)) for k in eachindex(axis)]
        coil_gradient = sum(row -> row.gradient,line_rows)/length(lines)
    end
    residual = closed_axis_offset(last(axis),center)
    total_axis = weights.periodic*sum(abs2,residual)/case.minor^2
    residual_bar = scale3(residual,2weights.periodic/case.minor^2)
    axis_bar[1] = add3(axis_bar[1],scale3(residual_bar,-1.0))
    axis_bar[end] = add3(axis_bar[end],residual_bar)
    for k in eachindex(axis)
        offset = closed_axis_offset(axis[k],(case.axial,0.0,0.0))
        w = weights.centering/(length(axis)*case.minor^2)
        total_axis += w*sum(abs2,offset)
        axis_bar[k] = add3(axis_bar[k],scale3(offset,2w))
        center_distance = norm(offset)
        excess = max(0.0,center_distance-0.16case.minor)
        if excess > 0
            edge_weight = 65/(length(axis)*case.minor^2)
            total_axis += edge_weight*excess^2
            axis_bar[k] = add3(axis_bar[k],scale3(offset,2edge_weight*excess/center_distance))
        end
    end
    axis_gradient = field_gradient_buffer(field)
    center_bar = closed_line_pullback!(axis_gradient,field,axis_bar,axis_tapes,h)
    coil_gradient .+= winding_pullback(case.layout,axis_gradient.vertices,axis_gradient.currents,axis_gradient.radii)

    value = total_phase + total_radial + total_wall + total_axis
    gradient = [coil_gradient; center_bar[1]; center_bar[2]]
    (; value, gradient)
end

function stratified_orbit_births(case, species, seed, radii_bins, toroidal_bins)
    rng = MersenneTwister(seed)
    cloud = NamedTuple[]
    pitch_bins = 8
    speed = particle_speed(species)
    for ir in 1:radii_bins, it in 1:toroidal_bins, ip in 1:pitch_bins
        # Uniform poloidal disk area, toroidal angle and isotropic cosine pitch.
        # Multiply by R later for the exact toroidal volume measure.
        r = case.launch_region.minor_radius * sqrt((ir - rand(rng)) / radii_bins)
        φ = 2π * (it - rand(rng)) / toroidal_bins
        θ, γ = 2π * rand(rng), 2π * rand(rng)
        pitch = 2(ip - rand(rng)) / pitch_bins - 1
        R = case.axial + r * cos(θ)
        eR = (cos(φ), sin(φ), 0.0)
        eφ = (-sin(φ), cos(φ), 0.0)
        vperp = speed * sqrt(1 - pitch^2)
        velocity = add3(scale3(eφ, speed * pitch),
            scale3((cos(γ)*eR[1], cos(γ)*eR[2], sin(γ)), vperp))
        position = (R*eR[1], R*eR[2], r*sin(θ))
        push!(cloud, (; position, velocity, volume_weight=R/case.axial))
    end
    cloud
end

function phase_resolved_launch(field, birth, species)
    (; position, velocity) = birth
    m, q = species.mass_kg, species.charge_C
    b0, M0 = _unit_field(magnetic_field(field, position))
    factor = m / (q * M0)
    shift = scale3(cross3(velocity, b0), factor)
    center = add3(position, shift)
    b, M = _unit_field(magnetic_field(field, center))
    vparallel = dot(velocity, b0)
    # Evaluate the perpendicular energy as a squared cross product to avoid
    # subtracting nearly equal energies for predominantly passing launches.
    moment = (0.5m/M) * sum(abs2, cross3(velocity, b0))
    particle = GuidingCenterParticle(m, q, moment)
    (; state=(center..., vparallel), particle, center, b, M, b0, M0, shift, factor)
end

function phase_resolved_launch_pullback!(adj, field, birth, launch, state_bar, moment_bar)
    (; state, particle, center, b, M, b0, M0, shift, factor) = launch
    velocity = birth.velocity
    parallel = state[4]
    center_bar = add3(point3(state_bar),
        field_vjp!(adj, field, center, scale3(b, -moment_bar*particle.magnetic_moment_J_T/M)))
    parallel_bar = state_bar[4] - moment_bar*particle.mass_kg*parallel/M
    b0_bar = add3(scale3(cross3(center_bar, velocity), factor),
        scale3(velocity, parallel_bar))
    M0_bar = -dot(center_bar, shift)/M0
    B0_bar = add3(scale3(b0, M0_bar),
        scale3(add3(b0_bar, scale3(b0, -dot(b0_bar,b0))), inv(M0)))
    field_vjp!(adj, field, birth.position, B0_bar)
    nothing
end

function phase_resolved_orbit_tape(field, launch, h, steps)
    rhs(s) = _guiding_center_rhs(field, s, launch.particle, nothing)
    next, first_tape = _dynamics_step(rhs, launch.state, h)
    states = Vector{NTuple{4,Float64}}(undef, steps + 1)
    tapes = Vector{typeof(first_tape)}(undef, steps)
    states[1], states[2], tapes[1] = launch.state, next, first_tape
    for k in 2:steps
        states[k+1], tapes[k] = _dynamics_step(rhs, states[k], h)
    end
    states, tapes
end

function orbit_wall_sample(field, state, particle, region)
    x, y, z = point3(state)
    pos = (x,y,z)
    R = hypot(x, y)
    R > 0 || throw(DomainError(R, "orbit reached toroidal coordinate singularity"))
    eR, eφ = (x/R,y/R,0.0), (-y/R,x/R,0.0)
    u = R - region.major_radius
    r = sqrt(u^2 + z^2 + 1e-10)
    n = (u/r * eR[1], u/r * eR[2], z/r)
    b, M = _unit_field(magnetic_field(field,pos))
    c = dot(b,n)
    P = sqrt(1.0 - c*c + 1e-10)
    K = 2particle.mass_kg / particle.charge_C^2
    rho = sqrt(K * particle.magnetic_moment_J_T / M + 1e-24)
    excursion = r - region.minor_radius + rho*P
    (; excursion, pos, R, eR, eφ, u, r, n, b, M, c, P, K, rho)
end

function orbit_wall_pullback!(adj, field, sample, particle, weight)
    (; pos, R, eR, eφ, u, r, n, b, M, c, P, K, rho) = sample
    moment_bar = weight * P * K / (2rho*M)
    M_bar = -moment_bar * particle.magnetic_moment_J_T/M
    projection_bar = -weight * rho * c/P
    n_bar = scale3(b, projection_bar)
    b_bar = scale3(n, projection_bar)
    projected = add3(b_bar, scale3(b, -dot(b_bar,b)))
    B_bar = add3(scale3(projected, inv(M)), scale3(b, M_bar))
    point_bar = field_vjp!(adj, field, pos, B_bar)
    # Jacobian of the regularized torus wall normal, a symmetric Hessian.
    in_plane = add3(scale3(eR,dot(eR,n_bar)), (0.0,0.0,n_bar[3]))
    n_action = scale3(add3(in_plane,scale3(n,-dot(n,n_bar))), inv(r))
    toroidal = scale3(eφ, u/(r*R) * dot(eφ,n_bar))
    x_bar = add3(add3(scale3(n,weight),point_bar), add3(n_action,toroidal))
    (x_bar..., 0.0), moment_bar
end

function orbit_first_passage_loss!(adj, field, birth, species, case, steps, distance_weight)
    launch = phase_resolved_launch(field,birth,species)
    period_length = (species === ALPHA_3P5MEV ? 2.7π : 4π) * case.axial
    h = period_length / particle_speed(species) / steps
    states, tapes = phase_resolved_orbit_tape(field, launch, h, steps)
    samples = [orbit_wall_sample(field,s,launch.particle,case.region) for s in states]
    peak = maximum(s -> s.excursion,samples)
    τ = 0.016case.minor
    weights = [exp((s.excursion-peak)/τ) for s in samples]
    partition = sum(weights)
    # Normalize by the number of samples; compensating bias positions the
    # smooth loss around physical grazing. Acceptance uses no such proxy.
    smooth_peak = peak + τ*log(partition/length(samples))
    width = 0.058case.minor
    logit = (smooth_peak+0.028case.minor)/width
    tail = exp(-abs(logit))
    probability = logit >= 0 ? inv(1+tail) : tail/(1+tail)
    # A smooth linear penalty on positive distance can still move deeply
    # escaping trajectories after the probability term nearly saturates.
    equivalent_distance = (width/case.minor)*(max(logit,0) + log1p(tail))
    score = probability + distance_weight*equivalent_distance
    slope = tail / ((1+tail)^2 * width) + distance_weight*probability/case.minor
    moment_bar = 0.0
    carry = (0.0,0.0,0.0,0.0)
    pullback(tape, bar) = _guiding_center_rhs_pullback!(adj, field, tape, launch.particle, bar)
    for k in length(states):-1:1
        bar, local_moment = orbit_wall_pullback!(adj,field,samples[k],launch.particle,
            slope*weights[k]/partition)
        carry = _dyn_add(carry,bar)
        moment_bar += local_moment
        if k > 1
            carry, stage_moment = _dynamics_step_pullback(pullback,tapes[k-1],h,carry)
            moment_bar += stage_moment
        end
    end
    phase_resolved_launch_pullback!(adj,field,birth,launch,carry,moment_bar)
    score
end

function orbit_ensemble_loss(case, field, births, species, steps, distance_weight)
    total_weight = sum(b -> b.volume_weight,births)
    rows = Vector{Tuple{Float64,Vector{Float64}}}(undef,length(births))
    Threads.@threads for j in eachindex(births)
        adj = field_gradient_buffer(field)
        score = orbit_first_passage_loss!(adj,field,births[j],species,case,steps,distance_weight)
        weight = births[j].volume_weight / total_weight
        grad = winding_pullback(case.layout,adj.vertices,adj.currents,adj.radii)
        rows[j] = (weight*score, weight .* grad)
    end
    (; value=sum(first,rows), gradient=sum(last,rows))
end


function phase_resolved_closed_objective(case, stage, births_alpha, births_ions, design)
    n = length(case.x0)
    field = prepare_field(windings(case.layout, view(design,1:n)))
    alpha = orbit_ensemble_loss(case, field, births_alpha, ALPHA_3P5MEV,
        stage.steps_alpha, stage.distance_alpha)
    ions = orbit_ensemble_loss(case, field, births_ions, DEUTERON_15KEV, stage.steps_ion, 0.0)
    line = closed_line_ensemble(case, field, design, stage.lines)
    value = line.value + stage.weight_alpha*alpha.value + stage.weight_ions*ions.value
    gradient = line.gradient +
        [stage.weight_alpha .* alpha.gradient + stage.weight_ions .* ions.gradient; 0.0; 0.0]
    (; value, gradient)
end

function phase_resolved_training_objective(case, stage)
    births_alpha = stratified_orbit_births(case, ALPHA_3P5MEV, 708198,
        stage.alpha_radial_bins, stage.alpha_toroidal_bins)
    births_ions = stratified_orbit_births(case, DEUTERON_15KEV, 708232,
        stage.ion_radial_bins, stage.ion_toroidal_bins)
    design -> phase_resolved_closed_objective(case, stage, births_alpha, births_ions, design)
end

function phase_resolved_constraints(case, stage, design; gradients=true)
    n = length(case.x0)
    row = benchmark_manufacture(case, view(design,1:n); gradients)
    # Preserve physical room to refine the field after the global search.
    # This reserve is additional to the independent manufacture gate.
    margins = copy(row.margins)
    margins[1] -= stage.headroom_m / max(0.1, case.limits.clearance)
    margins[2] -= stage.headroom_m / max(0.1, case.limits.min_gap)
    (; row..., margins, jacobian=gradients ? hcat(row.jacobian,zeros(length(margins),2)) : nothing)
end

function phase_resolved_closed_stage(case, stage, design; iterations)
    n = length(case.x0)
    training_objective = phase_resolved_training_objective(case, stage)
    evaluations = Ref(0)
    evaluation_limit_reached = Ref(false)
    invalid_path(err) = err isa DomainError ||
        (err isa CompositeException && all(invalid_path,err.exceptions)) ||
        (err isa TaskFailedException && all(e -> invalid_path(e.exception),Base.current_exceptions(err.task)))
    function objective(x)
        if stage.max_evaluations > 0 && evaluations[] >= stage.max_evaluations
            evaluation_limit_reached[] = true
            return (value=Inf, gradient=zeros(length(x)))
        end
        evaluations[] += 1
        try
            training_objective(x)
        catch err
            invalid_path(err) || rethrow()
            (value=Inf, gradient=zeros(length(x)))
        end
    end
    constraints(x, gradients=true) = phase_resolved_constraints(case, stage, x; gradients)
    result = optimize(objective, constraints, design;
        lower=[case.lower;case.axial-0.45case.minor;-0.45case.minor],
        upper=[case.upper;case.axial+0.45case.minor;0.45case.minor],
        scale=[case.scale;0.13;0.13],
        options=OptimizerOptions(; iterations, outer_iterations=1, feasibility_tol=1e-6,
            max_line_search=stage.lines.pooled_wall ? 8 : 22, restoration_steps=3,
            max_step_norm=stage.lines.pooled_wall ? 0.40 : 0.70))
    status = evaluation_limit_reached[] ? :evaluation_limit : result.status
    geometry = benchmark_manufacture(case, view(result.x,1:n); gradients=false)
    wall_headroom_m = geometry.metrics.wall_clearance - case.limits.clearance
    gap_headroom_m = geometry.metrics.winding_separation - case.limits.min_gap
    (; result..., status, margins=geometry.margins, stage_margins=result.margins,
        objective_evaluations=evaluations[], wall_headroom_m, gap_headroom_m)
end

function phase_resolved_training_stages(case)
    line = (steps=max(48, 4case.layout.coil_count), core_turns=2, edge_turns=2, ring_points=4,
        phase=6.0, radial=0.82, breathing=8.0, breathing_tolerance=0.20, wall=680.0, edge_contact=0.0,
        phase_floor=0.0, iota_floor=0.0, mid_phase=0.0, mid_iota=0.0, mid_breathing=0.0, mid_return=0.0,
        periodic=250.0, centering=8.0, iota_target=0.145, sign=Float64(case.handedness),
        pooled_wall=false, native_core_m=0.0, native_wall_m=0.0, core_contact=0.0, outer_steps=0,
        dense_outer_annulus=false, outer_excursion=0.0, outer_recurrence=0.0, outer_excursion_allowance_m=0.0)
    confinement = (steps_alpha=100, steps_ion=128, weight_alpha=2.5, weight_ions=1.0,
        distance_alpha=0.0, alpha_radial_bins=3, alpha_toroidal_bins=4,
        ion_radial_bins=2, ion_toroidal_bins=2, max_evaluations=0, headroom_m=0.025, lines=line)
    rotation = (steps_alpha=80, steps_ion=108, weight_alpha=5.5, weight_ions=1.2,
        distance_alpha=0.35, alpha_radial_bins=4, alpha_toroidal_bins=6,
        ion_radial_bins=2, ion_toroidal_bins=3, max_evaluations=0, headroom_m=0.025,
        lines=merge(line,(core_turns=3, edge_turns=3, wall=1080.0, phase=23.0,
            periodic=390.0, centering=10.0, breathing=16.0, iota_target=0.155)))
    restoration = merge(rotation, (; weight_alpha=4.5, weight_ions=1.6,
        lines=merge(rotation.lines, (; edge_turns=4, wall=1600.0, edge_contact=11.0, phase=34.0))))
    balance = merge(restoration, (; weight_alpha=4.2,
        lines=merge(restoration.lines, (; wall=2200.0, edge_contact=15.0,
            phase_floor=300.0, iota_floor=0.12, breathing=20.0))))
    profile = merge(balance, (; weight_alpha=3.6,
        lines=merge(balance.lines, (; edge_contact=23.0, phase_floor=850.0, mid_phase=100.0,
            mid_iota=0.10, mid_breathing=45.0, mid_return=25.0))))
    native = bridge_closed_core_context(case.region, default_bridge_reference())
    long_window = merge(profile, (; steps_alpha=88, steps_ion=104, weight_alpha=4.5, weight_ions=1.5,
        alpha_radial_bins=3, alpha_toroidal_bins=2, ion_radial_bins=1, ion_toroidal_bins=2,
        max_evaluations=60, headroom_m=0.010,
        lines=merge(profile.lines, (; pooled_wall=true, steps=max(192,24case.layout.coil_count), outer_steps=96,
            core_turns=10, edge_turns=4,
            native_core_m=native.minimum_radius_m, native_wall_m=native.first_wall_radius_m,
            phase=28.0, phase_floor=500.0, iota_target=0.125, iota_floor=0.115, radial=16.0,
            core_contact=24.0, edge_contact=38.0, breathing_tolerance=0.16))))
    outer_confinement = merge(long_window, (; max_evaluations=42,
        lines=merge(long_window.lines, (; dense_outer_annulus=true,
            core_contact=36.0, edge_contact=75.0,
            outer_excursion=30.0, outer_recurrence=16.0, outer_excursion_allowance_m=0.035))))
    (; confinement, rotation, restoration, balance, profile, long_window, outer_confinement)
end

"""Optimize a planar closed-field benchmark with jointly trained physical confinement windows."""
function optimize_phase_resolved_closed(case; iterations=CLOSED_PHASE_ITERATIONS)
    case.kind === :closed || throw(ArgumentError("phase-resolved benchmark needs a closed torus"))
    stages = pairs(phase_resolved_training_stages(case))
    2 <= length(iterations) <= length(stages) && all(>(0), iterations) ||
        throw(ArgumentError("phase-resolved search requires positive iteration budgets for the requested stages"))
    n = length(case.x0)
    x = [case.x0; case.axial; 0.0]
    receipts = NamedTuple[]
    result = nothing
    for ((name, stage), budget) in zip(stages, iterations)
        println("toroidal-", case.seed, ": phase-resolved ", name, ", ", budget, " iterations")
        flush(stdout)
        started = time_ns()
        result = phase_resolved_closed_stage(case, stage, x; iterations=budget)
        x = result.x
        receipt = (; phase=name, result.status, result.history, result.objective_evaluations,
            iteration_budget=budget, elapsed_s=(time_ns()-started)/1e9,
            minimum_search_headroom_m=stage.headroom_m, result.wall_headroom_m, result.gap_headroom_m,
            result.stage_margins)
        if stage.lines.pooled_wall
            rings = closed_training_rings(case, stage.lines)
            core_rays = count(last, rings)
            core_sections = sort!(unique([(index-1)*2π/stage.lines.steps for (_,_,index,core) in rings if core]))
            outer_radii = sort!(unique([fraction for (fraction,_,_,core) in rings if !core]))
            receipt = (; receipt..., stage.max_evaluations, steps_per_turn=stage.lines.steps,
                core_rays, core_sections_rad=core_sections, core_turns=stage.lines.core_turns,
                core_radius_m=stage.lines.native_core_m,
                native_wall_m=stage.lines.native_wall_m, outer_turns=stage.lines.edge_turns,
                outer_rays=length(rings)-core_rays, outer_radii_fractions=outer_radii,
                outer_steps_per_turn=stage.lines.outer_steps, outer_wall_m=case.minor,
                stage.lines.outer_excursion_allowance_m, stage.lines.outer_excursion, stage.lines.outer_recurrence)
        end
        push!(receipts, receipt)
    end
    (; result..., x=x[1:n], axis_launch=x[n+1:end], phase_receipts=receipts)
end
