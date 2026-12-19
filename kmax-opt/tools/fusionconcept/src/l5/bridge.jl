const L5_MAINLINE = FusionConceptStage01
const L5_REFERENCE = "models/baseline/inductive_engineering_seed.toml"
const L5_BUILD_LAYERS = ("sol_m", "first_wall_m", "blanket_m", "shield_m", "vessel_and_gap_m", "support_m")
const L5_MAGNET_LIMITS = ("magnet_structural_stress", "magnet_critical_surface", "magnet_quench_protection")
const L5_MINIMUM_CORE_FRACTION = 0.50
const L5_CORE_TRANSFORM_MESH_TOLERANCE = 0.005
const L5_CONTOUR_TURNS_PER_EPOCH = 48
const L5_CONTOUR_MAX_PHASE_GAP = π/3
const L5_CONTOUR_RELATIVE_SPREAD = 0.04

bridge_finite(x) = x isa Real && !(x isa Bool) && isfinite(x)
bridge_elapsed(started) = (time_ns()-started)/1e9

function bridge_check_deadline(started, time_limit_s)
    bridge_elapsed(started) < time_limit_s || throw(L5_MAINLINE.ConceptDeadlineExceeded())
    nothing
end

function bridge_write(path, data)
    serialized = sprint(io -> TOML.print(io, data; sorted=true))
    # A file's destination is local. The portable payload must not refer to it or
    # to the original checkout, even in diagnostic messages.
    contains(serialized, r"(?i)(?:\b[A-Z]:[\\/]|(?:^|[\s\x22\x27])/(?:home|mnt|tmp|var|Users)/|file:///)") &&
        throw(ArgumentError("bridge payload contains a host-absolute path"))
    mkpath(dirname(path))
    mktemp(dirname(path)) do temporary, io
        write(io, serialized)
        close(io)
        mv(temporary, path; force=true)
    end
    path
end

function bridge_message(message)
    replace(message, r"(?i)\b[A-Z]:[\\/][^\r\n]+" => "<local path>",
        r"(?<![:/\w])/(?:home|mnt|tmp|var|Users)/[^\r\n]+" => "<local path>")
end
bridge_reason(err) = bridge_message(sprint(showerror, err))

function winding_payload(windings)
    isempty(windings) && throw(ArgumentError("a portable seed needs at least one winding"))
    Dict{String,Any}(
        "paths_m" => [[collect(point) for point in eachcol(w.vertices)] for w in windings],
        "currents_A" => [w.current for w in windings],
        "wire_radii_m" => [w.wire_radius for w in windings],
    )
end

winding_sha256(payload::AbstractDict) = bytes2hex(SHA.sha256(sprint(io -> TOML.print(io, payload; sorted=true))))
winding_sha256(windings) = winding_sha256(winding_payload(windings))

function native_paths(payload)
    radii, currents = payload["wire_radii_m"], payload["currents_A"]
    reasons = String[]
    allequal(radii) || push!(reasons, "the mainline paths_m reader accepts one common wire radius")
    all(!iszero, currents) || push!(reasons, "the mainline paths_m reader requires every path to carry nonzero current")
    isempty(reasons) || return (; design=nothing, reasons)
    # A 1 A reference makes the dimensionless ratios exactly reconstruct every
    # declared SI current, even for paths with independently variable currents.
    design = Dict{String,Any}("paths_m" => payload["paths_m"], "wire_radius_m" => first(radii),
        "current_A" => 1.0, "path_relative_currents" => copy(currents))
    (; design, reasons)
end

bridge_curve_coils(windings) = [L5_MAINLINE.CurveCoil(w.vertices;
    current_A=w.current, radius_m=w.wire_radius) for w in windings]

bridge_region(r::CylinderRegion) = Dict{String,Any}("metric" => "cylindrical",
    "radius_m" => r.radius, "half_length_m" => r.half_length)
bridge_region(r::TorusRegion) = Dict{String,Any}("metric" => "toroidal",
    "major_radius_m" => r.major_radius, "minor_radius_m" => r.minor_radius)

function bridge_shell_geometry(r::CylinderRegion, shells)
    L5_MAINLINE.cylindrical_shell_geometry(range(0.0, r.radius; length=shells + 1);
        length_m=2r.half_length)
end

function bridge_shell_geometry(r::TorusRegion, shells)
    L5_MAINLINE.toroidal_shell_geometry(range(0.0, r.minor_radius; length=shells + 1);
        major_radius_m=r.major_radius, elongation=1.0, triangularity=0.0)
end

function bind_bridge_region!(g, r::CylinderRegion)
    for key in ("major_radius_m", "elongation", "triangularity", "toroidal_equilibrium")
        delete!(g, key)
    end
    merge!(g, Dict("metric" => "cylindrical", "radius_m" => r.radius, "length_m" => 2r.half_length))
end

function bind_bridge_region!(g, r::TorusRegion)
    merge!(g, Dict("metric" => "toroidal", "radius_m" => r.minor_radius,
        "major_radius_m" => r.major_radius, "elongation" => 1.0, "triangularity" => 0.0,
        "plasma_current_A" => 0.0))
    eq = get(g, "toroidal_equilibrium", Dict())
    for key in ("vacuum_flux_surfaces", "vacuum_axis_seed_RZ_m", "vacuum_launch_angle_rad")
        delete!(eq, key)
    end
end

function default_bridge_reference()
    TOML.parsefile(joinpath(dirname(dirname(@__DIR__)), L5_REFERENCE))
end

function bridge_config_geometry(windings, region, reference)
    g = deepcopy(reference["geometry"])
    bind_bridge_region!(g, region)
    for key in ("closed_radius_m", "first_wall_radius_m", "axial_exhaust_radius_m", "reversed_topology",
            "paraxial_open_line", "q95")
        delete!(g, key)
    end
    build = g["radial_build"]
    total_layers = sum(build[k] for k in L5_BUILD_LAYERS)
    total_layers >= 1.0 || throw(ArgumentError("L5 audit requires at least one metre of declared radial build"))
    native = native_paths(winding_payload(windings))
    if native.design !== nothing
        g["curve_coils"] = native.design
        # Force the mainline pack overlap check and preserve the exact coil core
        # unless the supplied engineering declaration already has a thicker pack.
        get!(g["magnet_engineering"], "winding_pack_radius_m", native.design["wire_radius_m"])
    end
    g, native, total_layers
end

function bridge_closed_core_context(region::TorusRegion, reference)
    wall = region.minor_radius + reference["geometry"]["radial_build"]["sol_m"]
    limiter = get(get(reference, "target", Dict()), "open_field_surface", nothing)
    tracing_wall = if limiter === nothing
        wall
    else
        limiter isa AbstractDict && haskey(limiter, "minor_radius_m") &&
            bridge_finite(limiter["minor_radius_m"]) && limiter["minor_radius_m"] > 0 ||
            throw(ArgumentError("native vacuum SOL limiter needs a positive minor_radius_m"))
        min(wall, limiter["minor_radius_m"])
    end
    (;major_radius_m=region.major_radius, design_minor_radius_m=region.minor_radius,
        minimum_radius_m=L5_MINIMUM_CORE_FRACTION*region.minor_radius,
        first_wall_radius_m=wall, tracing_wall_radius_m=tracing_wall,
        shell_count=reference["run"]["shells"])
end

function bridge_bind_closed_core!(g, windings, region::TorusRegion, core; reference=default_bridge_reference())
    context = bridge_closed_core_context(region, reference)
    radius = get(core, "core_radius_m", nothing)
    axis_seed = get(core, "axis_seed_RZ_m", nothing)
    wall = context.first_wall_radius_m
    get(core, "status", nothing) == "met" && get(core, "winding_sha256", nothing) == winding_sha256(windings) &&
        all(get(core, string(key), nothing) == value for (key,value) in pairs(context)) &&
        g["major_radius_m"] == context.major_radius_m && g["radius_m"] == context.design_minor_radius_m &&
        g["elongation"] == 1.0 && iszero(g["triangularity"]) && g["radius_m"] + g["radial_build"]["sol_m"] == wall &&
        bridge_finite(radius) && context.minimum_radius_m <= radius <= region.minor_radius &&
        axis_seed isa AbstractVector && length(axis_seed) == 2 && all(bridge_finite, axis_seed) ||
        throw(ArgumentError("closed-core evidence does not match the winding, wall, limiter, or shell grid"))
    g["radius_m"] = radius
    g["radial_build"]["sol_m"] = wall - radius
    g["first_wall_radius_m"] = wall
    eq = g["toroidal_equilibrium"]
    eq["conducting_wall_radius_m"] = wall
    eq["vacuum_axis_seed_RZ_m"] = copy(axis_seed)
    L5_MAINLINE.vacuum_first_wall_radius(g) == wall ||
        throw(ArgumentError("closed-core mapping changed the physical first wall"))
    nothing
end

function bridge_core_profile(segments, axis, major, radius, shells)
    geometry = L5_MAINLINE.toroidal_shell_geometry(range(0.0, radius; length=shells+1);
        major_radius_m=major, elongation=1.0, triangularity=0.0)
    radii = [geometry.centers; 0.97radius; sqrt(0.95)*radius]
    iota = map(radii) do r
        line = L5_MAINLINE.Physics.trace_vacuum_toroidal_surface(r, axis, 1.0, radius, 0.0; segments)
        inv(line.q)
    end
    all(x -> isfinite(x) && sign(x) == sign(first(iota)), iota) ||
        throw(DomainError(iota, "vacuum transform changes sign across the measured core"))
    (;radii, iota)
end

function bridge_core_rays(segments, axis, radius, clearance, native_steps)
    steps = length(axis)
    h = 2π/steps
    ratio = steps ÷ native_steps
    golden_index = 1 + floor(Int, native_steps*(sqrt(5)-1)/2)
    native_sections = (1, 1+ratio*(golden_index-1))
    extra_sections = (1+steps÷4, 1+3steps÷4)
    margins = map((native_sections..., extra_sections...)) do index
        φ = (index-1)*h
        R, Z = axis[index]
        minimum(0:7) do j
            point = (R+radius*cospi(j/4), Z+radius*sinpi(j/4))
            try
                track = L5_MAINLINE.Physics.trace_vacuum_wall_line(segments, clearance, point, φ, h, Inf; closed=true)
                track.minimum_clearance
            catch err
                err isa DomainError || rethrow()
                throw(DomainError(err.val, "closed boundary ray at toroidal phase $φ rad, poloidal index $j, $steps steps: $(err.msg)"))
            end
        end
    end
    (;native_minimum=min(margins[1],margins[2]), extra_minimum=min(margins[3],margins[4]),
        phases_rad=collect((native_sections..., extra_sections...) .- 1).*h)
end

bridge_poincare_sections(steps) = (1, 1+steps÷4, 1+steps÷2, 1+3steps÷4)

function bridge_poincare_visits(field, axis, origins, label, clearance;
        turns_per_epoch::Int=L5_CONTOUR_TURNS_PER_EPOCH)
    turns_per_epoch>0 || throw(ArgumentError("Poincaré epochs need positive turn counts"))
    steps = length(axis)
    h = 2π/steps
    sections = bridge_poincare_sections(steps)
    visits = [Tuple{Float64,Float64}[] for _ in sections, _ in 1:2]
    R, Z = first(axis)
    # Each label follows one field line from the same outboard ray.
    # Rotating the launch on a circle can change its magnetic surface.
    point = (R+label, Z)
    minimum_clearance = Inf
    for epoch in 1:2, _ in 1:turns_per_epoch, index in 1:steps
        φ = (index-1)*h
        margin = clearance(point, φ)
        isfinite(margin) && margin > 0 ||
            throw(DomainError(margin, "a sampled Poincaré trajectory reaches the physical wall"))
        minimum_clearance = min(minimum_clearance, margin)
        cut = findfirst(==(index), sections)
        if cut !== nothing
            center = origins[cut]
            u, v = point[1]-center[1], point[2]-center[2]
            r = hypot(u,v)
            isfinite(r) && r > 0 || throw(DomainError(r, "a contour sample meets the magnetic axis"))
            push!(visits[cut,epoch], (mod2pi(atan(v,u)), r))
        end
        point = L5_MAINLINE.Physics.vacuum_toroidal_step(field, point, φ, h).next
    end
    margin = clearance(point, 0.0)
    isfinite(margin) && margin > 0 ||
        throw(DomainError(margin, "a sampled Poincaré trajectory reaches the physical wall"))
    (;phases=collect(sections .- 1).*h, visits, minimum_clearance=min(minimum_clearance, margin))
end

function bridge_poincare_contour(visits)
    ordered = sort(visits; by=first)
    angles = Float64[]
    lower = Float64[]
    upper = Float64[]
    for (θ,r) in ordered
        if !isempty(angles) && θ-last(angles) <= 1e-10
            lower[end] = min(last(lower), r)
            upper[end] = max(last(upper), r)
        else
            push!(angles, θ)
            push!(lower, r)
            push!(upper, r)
        end
    end
    if length(angles) > 1 && first(angles)+2π-last(angles) <= 1e-10
        lower[1] = min(first(lower), pop!(lower))
        upper[1] = max(first(upper), pop!(upper))
        pop!(angles)
    end
    gaps = diff([angles; first(angles)+2π])
    gap = maximum(gaps)
    gap <= L5_CONTOUR_MAX_PHASE_GAP ||
        throw(DomainError(gap, "a sampled Poincaré contour lacks full poloidal-angle coverage"))
    # Each chord stays at least min(r₁,r₂) cos(Δθ/2) from the axis.
    chord_floor = minimum(min(lower[i],lower[mod1(i+1,length(lower))])*cos(gaps[i]/2)
        for i in eachindex(lower))
    (;angles, lower, upper, gap, chord_floor)
end

function bridge_contour_interval(contour, angle)
    angles = contour.angles
    θ = angle < first(angles) ? angle+2π : angle
    left = searchsortedlast(angles, θ)
    right = mod1(left+1, length(angles))
    next_angle = right == 1 ? first(angles)+2π : angles[right]
    a, b = θ-angles[left], next_angle-θ
    # Radius of the intersection between this angle's ray and a polygon chord.
    chord(r, s) = r*s*sin(a+b)/(s*sin(b)+r*sin(a))
    (chord(contour.lower[left], contour.lower[right]), chord(contour.upper[left], contour.upper[right]))
end

function bridge_contour_layers(field, axes, origins, label, clearance)
    coarse, refined = (bridge_poincare_visits(field, axis, origins, label, clearance) for axis in axes)
    contours = [bridge_poincare_contour(mesh.visits[cut,epoch])
        for cut in eachindex(coarse.phases), epoch in 1:2, mesh in (coarse,refined)]
    (;phases_rad=coarse.phases, contours, minimum_clearance=min(coarse.minimum_clearance, refined.minimum_clearance))
end

@inline function bridge_chord_difference_bounds(inner, outer, phase_cosine)
    r0, r1 = inner
    s0, s1 = outer
    d0, d1 = s0-r0, s1-r1
    # Inverse chord radii use the same two sine weights between common knots.
    # After normalizing those weights, the radius difference is a weighted
    # mean of endpoint differences times a positive factor in
    # [phase_cosine * min(1, ratio), max(1, ratio)].
    ratio = ((sqrt(r0*s0)+sqrt(r1*s1))/(sqrt(r0*s1)+sqrt(r1*s0)))^2
    minimum_scale = phase_cosine * min(1.0, ratio)
    maximum_scale = max(1.0, ratio)
    least = min(d0, d1)
    lower = least * (least >= 0 ? minimum_scale : maximum_scale)
    upper = max(0.0, d0, d1) * maximum_scale
    roundoff = 64eps(max(r0, r1, s0, s1, abs(lower), upper))
    lower-roundoff, upper+roundoff
end

function bridge_contour_order(layers)
    gap = maximum(c.gap for layer in layers for c in layer.contours)
    margins = fill(Inf, length(first(layers).phases_rad))
    agreement = 0.0
    for cut in eachindex(margins)
        groups = [vec(layer.contours[cut,:,:]) for layer in layers]
        # Between consecutive union knots every envelope edge is one chord.
        # Compare every pair of candidate edges, including the closing interval.
        angles = sort!(unique!(reduce(vcat, (c.angles for group in groups for c in group))))
        previous = [map(c -> bridge_contour_interval(c, last(angles)), group) for group in groups]
        current = similar.(previous)
        previous_angle = last(angles)-2π
        for θ in angles
            phase_cosine = cos((θ-previous_angle)/2)
            for level in eachindex(groups)
                for index in eachindex(groups[level])
                    current[level][index] = bridge_contour_interval(groups[level][index], θ)
                end
                before, after = previous[level], current[level]
                for inner in eachindex(before), outer in eachindex(before)
                    _, upper = bridge_chord_difference_bounds((before[inner][1], after[inner][1]),
                        (before[outer][2], after[outer][2]), phase_cosine)
                    agreement = max(agreement, upper)
                end
                if level == 1
                    for index in eachindex(before)
                        margins[cut] = min(margins[cut], phase_cosine*min(before[index][1], after[index][1]))
                    end
                else
                    inner_before, inner_after = previous[level-1], current[level-1]
                    for inner in eachindex(inner_before), outer in eachindex(before)
                        lower, _ = bridge_chord_difference_bounds((inner_before[inner][2], inner_after[inner][2]),
                            (before[outer][1], after[outer][1]), phase_cosine)
                        margins[cut] = min(margins[cut], lower)
                    end
                end
            end
            previous, current = current, previous
            previous_angle = θ
        end
    end
    chord_floor = minimum(c.chord_floor for c in last(layers).contours)
    (;gap, margins, agreement, chord_floor)
end

function bridge_nested_sections(field, axes, radius, clearance)
    # Two consecutive time epochs on each mesh test matched-angle repeatability.
    coarse, refined = axes
    origins = map(i -> coarse[i], bridge_poincare_sections(length(coarse)))
    refined_centers = map(i -> refined[i], bridge_poincare_sections(length(refined)))
    origin_offset = maximum(norm(a .- b) for (a,b) in zip(origins, refined_centers))
    labels = radius .* [0.24, 0.50, 0.76]
    inner = [bridge_contour_layers(field, axes, origins, label, clearance) for label in labels]
    inner_order = bridge_contour_order(inner)
    minimum(inner_order.margins) > 0 ||
        throw(DomainError(inner_order.margins, "sampled inner Poincaré contours are not radially ordered"))
    inner_order.agreement <= L5_CONTOUR_RELATIVE_SPREAD*radius ||
        throw(DomainError(inner_order.agreement, "sampled inner Poincaré contours disagree between meshes or epochs"))
    failures = String[]
    for outer_factor in (1.08, 1.20, 1.35, 1.50)
        label = outer_factor*radius
        try
            outer = bridge_contour_layers(field, axes, origins, label, clearance)
            measurement = bridge_contour_order([inner; outer])
            minimum(measurement.margins) > 0 ||
                throw(DomainError(measurement.margins, "sampled outer Poincaré contour crosses an inner contour"))
            measurement.agreement <= L5_CONTOUR_RELATIVE_SPREAD*radius ||
                throw(DomainError(measurement.agreement, "sampled Poincaré contours disagree between meshes or epochs"))
            # The common-origin enclosure must also contain the circular core
            # about the refined magnetic-axis center at each cut.
            inscribed = measurement.chord_floor - measurement.agreement - origin_offset
            inscribed >= radius ||
                throw(DomainError(inscribed, "sampled outer Poincaré contour does not enclose the proposed circular core"))
            return (;labels_m=[labels;label], section_phase_rad=outer.phases_rad,
                sampled_turns=2L5_CONTOUR_TURNS_PER_EPOCH, worst_phase_gap_rad=measurement.gap,
                radial_order_margin_m=measurement.margins, maximum_epoch_or_mesh_spread_m=measurement.agreement,
                maximum_axis_origin_offset_m=origin_offset,
                minimum_outer_chord_radius_m=measurement.chord_floor, sampled_inscribed_radius_m=inscribed,
                minimum_sampled_wall_clearance_m=min(outer.minimum_clearance, minimum(x->x.minimum_clearance, inner)))
        catch err
            err isa DomainError || rethrow()
            push!(failures, "outboard label $label m: $(bridge_reason(err))")
        end
    end
    throw(DomainError(radius, join(failures, "\n")))
end
function bridge_check_core_radius(segments, axes, major, radius, shells, clearance, steps; check_deadline=()->nothing)
    row = Dict{String,Any}("radius_m" => radius)
    check = "native_transform_profiles"
    try
        check_deadline()
        nominal = bridge_core_profile(segments, axes[1], major, radius, shells)
        check_deadline()
        refined = bridge_core_profile(segments, axes[2], major, radius, shells)
        variation = maximum(abs.(nominal.iota .- refined.iota))
        row["profile_radii_m"] = nominal.radii
        row["native_iota"] = nominal.iota
        row["refined_iota"] = refined.iota
        row["maximum_iota_mesh_difference"] = variation
        variation < L5_CORE_TRANSFORM_MESH_TOLERANCE ||
            throw(DomainError(variation, "toroidal transform is not stable under step halving"))
        check = "native_and_additional_closed_rays"
        check_deadline()
        rays = bridge_core_rays(segments, axes[1], radius, clearance, steps)
        check_deadline()
        refined_rays = bridge_core_rays(segments, axes[2], radius, clearance, steps)
        row["native_boundary_ray_count"] = 16
        row["additional_boundary_ray_count"] = 16
        row["wall_launch_phases_rad"] = rays.phases_rad
        row["native_ray_clearance_m"] = min(rays.native_minimum, refined_rays.native_minimum)
        row["additional_ray_clearance_m"] = min(rays.extra_minimum, refined_rays.extra_minimum)
        check = "sampled_nested_poincare_contours"
        check_deadline()
        contours = bridge_nested_sections(segments, axes, radius, clearance)
        check_deadline()
        row["nesting_scope"] = "finite same-label Poincaré samples and polygon contours with nodal wall clearance"
        row["poincare_contours"] = Dict(string(key)=>value for (key,value) in pairs(contours))
        row["status"] = "met"
    catch err
        err isa Union{DomainError,L5_MAINLINE.ConceptDeadlineExceeded} || rethrow()
        status = err isa L5_MAINLINE.ConceptDeadlineExceeded ? "candidate_timeout" : "not_met"
        merge!(row, Dict("status" => status, "check" => check, "reason" => bridge_reason(err)))
    end
    row
end

"""Measure the largest tested core with sampled nesting on two meshes and the fixed first wall."""
function bridge_closed_core(windings, region::TorusRegion; reference=default_bridge_reference(), time_limit_s=Inf)
    started = time_ns()
    major, minor = region.major_radius, region.minor_radius
    context = bridge_closed_core_context(region, reference)
    wall, tracing_wall = context.first_wall_radius_m, context.tracing_wall_radius_m
    trials = Dict{String,Any}[]
    row = Dict{String,Any}(string(key)=>value for (key,value) in pairs(context))
    merge!(row, Dict("status" => "not_met", "winding_sha256" => winding_sha256(windings), "trials" => trials))
    physics = L5_MAINLINE.Physics
    check_deadline() = bridge_check_deadline(started, time_limit_s)
    try
        check_deadline()
        coils = bridge_curve_coils(windings)
        planar = all(coils) do coil
            phase = atan.(coil.vertices_m[2,:], coil.vertices_m[1,:])
            maximum(abs.(sin.(phase .- first(phase)))) < 1e-10
        end
        if length(coils) < 2 || planar
            row["reason"] = "vacuum core requires a nonplanar winding set"
            return row
        end
        segments = physics.prepare_coil_point_field(coils)
        steps = max(192, 24length(coils))
        row["toroidal_steps"] = [steps, 2steps]
        row["toroidal_turns"] = 10
        clearance = L5_MAINLINE.vacuum_wall_clearance(major, 1.0, 0.0, tracing_wall)
        field_calls=0
        function field(point)
            field_calls+=1
            iszero(field_calls%256) && check_deadline()
            physics.coil_point_magnetic_field(segments, point)
        end
        check_deadline()
        hint = periodic_axis_solution(field, (;axial=major, minor), 256)
        initial = hint === nothing ? (major, 0.0) : (hint.fine[1], hint.fine[2])
        check_deadline()
        axis = physics.trace_vacuum_toroidal_axis(field, major, minor; steps, initial, search_radius=wall)
        check_deadline()
        refined = physics.trace_vacuum_toroidal_axis(field, major, minor; steps=2steps,
            initial=first(axis), search_radius=wall)
        check_deadline()
        axis_gap = maximum(norm(a .- b) for (a,b) in zip(axis, @view refined[1:2:end]))
        row["axis_mesh_difference_m"] = axis_gap
        axis_gap < 1e-5minor ||
            throw(DomainError(axis_gap, "periodic axis is not stable under step halving"))
        for (path, n) in ((axis, steps), (refined, 2steps))
            all(j -> clearance(path[j], (j-1)*2π/n) > 0, eachindex(path)) ||
                throw(DomainError(tracing_wall, "periodic axis reaches the physical wall"))
        end
        row["axis_seed_RZ_m"] = collect(first(axis))
        # Search physical radii independently of SOL or plant outcomes. The
        # first passing radius is the largest on this declared refinement grid.
        for fraction in range(1.0, L5_MINIMUM_CORE_FRACTION; length=9)
            radius = fraction * minor
            trial = bridge_check_core_radius(field, (axis, refined), major, radius, context.shell_count,
                clearance, steps; check_deadline)
            push!(trials, trial)
            trial["status"] == "candidate_timeout" && throw(L5_MAINLINE.ConceptDeadlineExceeded())
            check_deadline()
            if trial["status"] == "met"
                row["status"] = "met"
                row["core_radius_m"] = radius
                return row
            end
        end
        row["reason"] = "no sampled nested core qualifies at or above half the design minor radius"
    catch err
        err isa Union{ArgumentError,DomainError,L5_MAINLINE.ConceptDeadlineExceeded} || rethrow()
        err isa L5_MAINLINE.ConceptDeadlineExceeded && (row["status"] = "candidate_timeout")
        row["reason"] = bridge_reason(err)
    end
    row
end

# Capture the native semantic observations, including the adiabatic quench AST,
# and execute that AST with the mainline's own typed operator evaluator.
function magnet_observations(g, magnet)
    values = Dict{String,Float64}()
    types = Dict{String,L5_MAINLINE.TypeSpec}()
    observed = Dict{String,Any}()
    function parameter(id, unit, value)
        key = "parameter:" * id
        values[key] = value
        types[key] = L5_MAINLINE.TypeSpec(unit, :scalar)
        key
    end
    function compute(id, bindings, rows...; card_category="")
        expression = Dict("root" => "out", "nodes" => Dict(rows))
        ast, root = L5_MAINLINE.IR._sem_process_expression(id, expression)
        type = L5_MAINLINE.TypeSpec(expression["nodes"][root]["unit"], :scalar)
        ins = Dict(port => types[source] for (port, source) in bindings)
        op = L5_MAINLINE.HyperOperator(id, "G1", :ast, ins, Dict("value" => L5_MAINLINE.PortSpec(type, nothing)), ast, root)
        L5_MAINLINE.IR._infer_ast_type(op, root, Set{String}(), Dict{String,L5_MAINLINE.TypeSpec}())
        key = "process:" * id
        values[key] = L5_MAINLINE.IR._value_ast(op, root, Dict{String,Any}(port => values[source] for (port, source) in bindings))
        types[key] = type
        key
    end
    function observe(id, key, source; unit="1", relative=(0.0, 0.0))
        nominal = values[key]
        lo, hi = extrema((nominal * (1 + first(relative)), nominal * (1 + last(relative))))
        observed[id] = (; nominal, lo, hi, source, unit)
    end
    L5_MAINLINE.bind_winding_observations!(g, magnet, parameter, compute, observe)
    observed
end

function bridge_margin(value, threshold, lower_margin)
    lower_margin / max(abs(value), abs(threshold), eps(Float64))
end

function bridge_observation_limit(obs, id)
    model = L5_MAINLINE.Accounting.physical_constraint_registry()[id]
    required = collect(keys(model.inputs))
    missing = sort!(setdiff(required, collect(keys(obs))))
    isempty(missing) || return Dict("status" => "unknown", "missing" => missing)
    nominal = Dict(key => obs[key].nominal for key in required)
    box = Dict(key => L5_MAINLINE.ModelInterval(obs[key].lo, obs[key].hi) for key in required)
    upper = startswith(model.comparison, "<")
    compare(value, threshold) = upper ? threshold - value : value - threshold
    violates(margin) = margin < 0 || (iszero(margin) && model.comparison in ("<", ">"))
    rating(x) = model.threshold isa String ? x[model.threshold] : model.threshold
    for (key, (lo, hi)) in model.domain
        lo <= nominal[key] <= hi || return Dict("status" => "outside_applicability",
            "reason" => "$key outside the registered mainline model domain", "value" => nominal[key])
    end
    value, threshold = model.evaluate(nominal), rating(nominal)
    nominal_margin = compare(value, threshold)
    row = Dict{String,Any}("status" => violates(nominal_margin) ? "not_met" : "unknown",
        "value" => value, "threshold" => threshold, "nominal_margin" => nominal_margin,
        "unit" => model.unit, "source" => model.source)
    if model.output_factor === nothing ||
            !all(lo <= box[key].lo <= box[key].hi <= hi for (key, (lo, hi)) in model.domain)
        row["reason"] = "mainline uncertainty is unavailable or outside the registered model domain"
        violates(nominal_margin) && (row["normalized_margin"] = bridge_margin(value, threshold, nominal_margin))
        return row
    end
    enclosure = model.evaluate(box) * model.output_factor
    worst_margin = min(nominal_margin, compare(enclosure, rating(box)).lo)
    row["worst_bound_margin"] = worst_margin
    row["normalized_margin"] = bridge_margin(value, threshold, worst_margin)
    if !violates(nominal_margin)
        row["status"] = violates(worst_margin) ? "unknown" : "met"
    end
    row
end

function bridge_violations(rows)
    sort!([name for (name, row) in rows if row["status"] != "met"])
end

function bridge_engineering_score(rows)
    isempty(rows) && return "unknown"
    # Preserve a measured violation even when a hard gate prevents later
    # diagnostics. An inconclusive screen cannot yield a positive score.
    margins = [row["normalized_margin"] for row in values(rows) if haskey(row, "normalized_margin")]
    isempty(margins) && return "unknown"
    worst = minimum(margins)
    worst < 0 || all(row["status"] == "met" for row in values(rows)) ? worst : "unknown"
end

"""Apply the unchanged mainline radial stack and native winding models to the actual polygon."""
function engineering_audit(windings, region; reference=default_bridge_reference(), closed_core=nothing)
    g, native, total_layers = bridge_config_geometry(windings, region, reference)
    original_stack = total_layers
    audit_region = region
    if region isa TorusRegion && closed_core !== nothing && closed_core["status"] == "met"
        bridge_bind_closed_core!(g, windings, region, closed_core; reference)
        audit_region = TorusRegion(region.major_radius, g["radius_m"])
        total_layers = sum(g["radial_build"][name] for name in L5_BUILD_LAYERS)
    end
    coils = bridge_curve_coils(windings)
    geom = bridge_shell_geometry(audit_region, reference["run"]["shells"])
    screens = Dict{String,Any}()
    row = Dict{String,Any}("source" => "FusionConceptStage01",
        "reference" => L5_REFERENCE, "radial_build_total_m" => total_layers,
        "radial_build_layers_m" => Dict(k => g["radial_build"][k] for k in L5_BUILD_LAYERS),
        "native_paths_m_exact" => native.design !== nothing, "screens" => screens)
    if region isa TorusRegion
        row["plasma_shell_radius_m"] = g["radius_m"]
        row["physical_first_wall_radius_m"] = g["radius_m"] + g["radial_build"]["sol_m"]
        row["original_radial_stack_including_sol_m"] = original_stack
        row["non_sol_hardware_thickness_m"] = sum(g["radial_build"][k] for k in L5_BUILD_LAYERS[2:end])
        row["radial_layer_outer_radii_m"] = Dict(name => row["physical_first_wall_radius_m"] +
            sum(g["radial_build"][k] for k in L5_BUILD_LAYERS[2:i]; init=0.0) for (i,name) in pairs(L5_BUILD_LAYERS))
        row["physical_outer_radius_m"] = row["radial_layer_outer_radii_m"][last(L5_BUILD_LAYERS)]
    end
    try
        radial = L5_MAINLINE.shell_radial_build(g, geom, coils)
        screens["radial_build"] = Dict{String,Any}("status" => "met", "clearance_m" => radial.clearance,
            "normalized_margin" => radial.clearance / original_stack)
        if region isa TorusRegion && hasproperty(radial, :first_wall_radius) && hasproperty(radial, :outer_radius)
            row["native_first_wall_radius_m"] = radial.first_wall_radius
            row["native_build_outer_radius_m"] = radial.outer_radius
            wall, outer = row["physical_first_wall_radius_m"], row["physical_outer_radius_m"]
            isapprox(radial.first_wall_radius, wall; atol=8eps(wall), rtol=0.0) &&
                isapprox(radial.outer_radius, outer; atol=8eps(outer), rtol=0.0) ||
                throw(ArgumentError("native radial build changed the physical wall or outer hardware radius"))
        end
    catch err
        err isa DomainError || err isa ArgumentError || rethrow()
        reason = bridge_reason(err)
        denied = Dict{String,Any}("status" => "not_met", "reason" => reason)
        if err isa DomainError && bridge_finite(err.val)
            if occursin("intersects the radial build", reason) && err.val < 0
                denied["clearance_m"] = err.val
                denied["normalized_margin"] = err.val / original_stack
            elseif occursin("closes the central bore", reason)
                bore = g["radial_build"]["minimum_bore_radius_m"]
                denied["bore_radius_m"] = err.val
                denied["normalized_margin"] = bridge_margin(err.val, bore, err.val - bore)
            end
        end
        screens["radial_build"] = denied
    end
    if native.design === nothing
        row["magnet"] = Dict("status" => "unrepresentable", "reasons" => native.reasons)
    else
        try
            L5_MAINLINE.shell_winding_pack_coils(g, coils)
            screens["winding_pack_intersection"] = Dict("status" => "met")
            magnet = L5_MAINLINE.shell_magnet_engineering(g, geom)
            screens["radial_build"]["clearance_m"] = magnet.build.clearance
            screens["radial_build"]["normalized_margin"] = magnet.build.clearance / original_stack
            obs = magnet_observations(g, magnet)
            for id in L5_MAGNET_LIMITS
                screens[id] = bridge_observation_limit(obs, id)
            end
            row["magnet"] = Dict{String,Any}("status" => "computed",
                "material" => g["magnet_engineering"]["material"]["family"],
                "peak_field_T" => magnet.loads.max_field, "stored_magnetic_energy_J" => magnet.loads.total_energy,
                "stress_Pa" => magnet.loads.max_stress, "hoop_stress_Pa" => magnet.loads.max_hoop,
                "operating_current_density_A_m2" => magnet.current_density,
                "critical_current_rating_A_m2" => magnet.critical_current_rating,
                "cold_static_W" => magnet.cold_static_W, "lead_electric_W" => get(magnet,:lead_electric_W,0.),
                "refrigeration_ratio" => magnet.refrigeration_ratio)
            if haskey(obs, "winding_quench_hotspot_index")
                row["magnet"]["quench_hotspot_index"] = obs["winding_quench_hotspot_index"].nominal
                row["magnet"]["dump_time_s"] = obs["winding_dump_time"].nominal
            end
        catch err
            err isa DomainError || err isa ArgumentError || rethrow()
            reason = bridge_reason(err)
            row["magnet"] = Dict("status" => "not_met", "reason" => reason)
            if occursin("distinct winding pack envelopes intersect", reason)
                screens["winding_pack_intersection"] = copy(row["magnet"])
            elseif occursin("intersects the radial build", reason) && !haskey(screens["radial_build"], "reason")
                screens["radial_build"] = merge(copy(row["magnet"]), Dict(
                    "clearance_m" => err.val, "normalized_margin" => err.val / original_stack))
            end
        end
    end
    for limit in L5_MAGNET_LIMITS
        get!(screens, limit, Dict("status" => "unknown", "reason" => "no valid native winding observation"))
    end
    Dict{String,Any}("engineering" => row, "winding_sha256" => winding_sha256(windings),
        "worst_normalized_engineering_margin" => bridge_engineering_score(screens),
        "engineering_violations" => bridge_violations(screens))
end

function bridge_probes(r::CylinderRegion)
    [(ρ * cospi(φ), ρ * sinpi(φ), z * r.half_length)
        for z in (-0.73, 0.0, 0.63) for (ρ, φ) in ((0.0, 0.0), (0.31r.radius, 0.32), (0.76r.radius, 0.84))]
end

function bridge_probes(r::TorusRegion)
    [((r.major_radius + ρ * cospi(θ)) * cospi(φ),
        (r.major_radius + ρ * cospi(θ)) * sinpi(φ), ρ * sinpi(θ))
        for φ in (0.04, 0.72, 1.34) for (ρ, θ) in ((0.0, 0.0), (0.27r.minor_radius, 0.37), (0.74r.minor_radius, 0.83))]
end

function bridge_field_audit(windings, region; probes=bridge_probes(region))
    points = reduce(hcat, collect.(probes))
    original = bridge_curve_coils(windings)
    payload = winding_payload(windings)
    native = native_paths(payload)
    oracle = L5_MAINLINE.Physics.curve_coil_field(points, original)
    local_field = prepare_field(windings)
    actual = field_values.(Ref(local_field), probes)
    relative(a, b) = norm(a .- b) / max(norm(b), floatmin(Float64))
    field_error = maximum(relative(a.B, b) for (a, b) in zip(actual, eachcol(oracle.magnetic_field_T)))
    potential_error = maximum(relative(a.A, b) for (a, b) in zip(actual, eachcol(oracle.vector_potential_T_m)))
    exact = false
    if native.design !== nothing
        parsed = TOML.parse(sprint(io -> TOML.print(io, Dict("curve_coils" => native.design); sorted=true)))
        reconstructed = L5_MAINLINE.shell_curve_coils(parsed)
        exact = all(c.vertices_m == w.vertices_m && c.radius_m == w.radius_m && c.current_A == w.current_A
            for (c,w) in zip(reconstructed, original))
    end
    Dict{String,Any}("status" => field_error < 1e-12 && potential_error < 1e-12 ? "met" : "not_met",
        "native_roundtrip_exact" => exact, "probe_count" => length(probes),
        "maximum_B_relative_error" => field_error, "maximum_A_relative_error" => potential_error)
end

function bridge_configure_transport!(cfg, g, region::CylinderRegion, coils)
    for section in ("current_drive", "critical_gradient", "current_free_transport", "synchrotron")
        delete!(cfg, section)
    end
    delete!(g, "plasma_current_A")
    cfg["transport"] = Dict{String,Any}("bulk" => "gas_dynamic", "outer" => "conducting_reservoir",
        "radial_model" => "local_gyro_bohm", "end_loss_closure" => "pitch_angle_scattering",
        "electron_end_energy_kTe" => 2.5, "ion_end_energy_kTi" => 2.5)
    # The native cylindrical transport traces open field lines. Estimate the
    # aperture declaration from the actual on-axis expansion of this winding.
    probes = [0.0 0.0 0.0; 0.0 0.0 0.0; -region.half_length 0.0 region.half_length]
    b = vec(sqrt.(sum(abs2, L5_MAINLINE.Physics.curve_coil_field(probes, coils).magnetic_field_T; dims=1)))
    all(>(0), b) || throw(DomainError(b, "the open bridge axis has a magnetic null"))
    ratio = max(1.0, min(b[1], b[3]) / b[2])
    g["mirror_ratio"] = ratio
    g["external_field_T"] = b[2]
    g["neutron_transport"]["end_aperture_radius_m"] = region.radius / sqrt(ratio)
end

function bridge_configure_transport!(cfg, g, region::TorusRegion, coils)
    for section in ("current_drive", "critical_gradient")
        delete!(cfg, section)
    end
    cfg["transport"] = Dict{String,Any}("bulk" => "closed_field_core", "outer" => "conducting_reservoir",
        "radial_model" => "local_gyro_bohm")
    delete!(cfg["sol_two_zone"], "vacuum_open_connection")
    if !haskey(cfg["target"], "open_field_surface")
        # The native trace already measures the projected flux-tube area at
        # the first-wall collector. No additional collector has been modeled.
        cfg["target"]["flux_expansion"] = 1.0
    end
    reference_probes = reshape([region.major_radius, 0.0, 0.0], 3, 1)
    g["external_field_T"] = norm(L5_MAINLINE.Physics.curve_coil_field(reference_probes, coils).magnetic_field_T)
end

function bridge_toroidal_core_volume(geometry)
    shell = L5_MAINLINE.toroidal_shell_geometry([0.0, geometry["radius_m"]];
        major_radius_m=geometry["major_radius_m"], elongation=geometry["elongation"],
        triangularity=geometry["triangularity"])
    only(shell.volumes_m3)
end

function bridge_concept_config(windings, region, reference; closed_core=nothing)
    g, native, _ = bridge_config_geometry(windings, region, reference)
    native.design === nothing && throw(ArgumentError(join(native.reasons, "; ")))
    cfg = deepcopy(reference)
    cfg["geometry"] = g
    cfg["case"]["id"] = "l5_vacuum_" * g["metric"]
    cfg["case"]["name"] = "L5 explicit vacuum winding concept"
    delete!(cfg["run"], "shell_edges_m")
    bridge_configure_transport!(cfg, g, region, bridge_curve_coils(windings))
    if region isa TorusRegion
        core = closed_core === nothing ? bridge_closed_core(windings, region; reference) : closed_core
        core["status"] == "met" || throw(DomainError(core["minimum_radius_m"], core["reason"]))
        bridge_bind_closed_core!(g, windings, region, core; reference)
        # Transfer the reference volumetric sources to the represented core.
        # Keeping whole-device source totals would change the operating regime.
        volume_ratio = bridge_toroidal_core_volume(g) / bridge_toroidal_core_volume(reference["geometry"])
        cfg["rf"]["power_W"] *= volume_ratio
        if haskey(cfg, "dt_fuel")
            cfg["dt_fuel"]["particles_per_species_s"] *= volume_ratio
        end
    end
    cfg["rf"]["footprint_m"] = 0.55g["radius_m"]
    cfg
end

function bridge_native_closed_receipt(g, traced)
    connection = traced.connection
    row = Dict{String,Any}("core_clearance_m" => traced.core_clearance,
        "q95" => traced.q95, "shell_q" => [p.q for p in traced.profile],
        "first_wall_radius_m" => L5_MAINLINE.vacuum_first_wall_radius(g))
    if connection !== nothing
        row["sol"] = Dict{String,Any}("upstream_area_m2" => connection.area,
            "parallel_target_area_m2" => connection.parallel_target_area,
            "connection_length_m" => connection.length_m, "connected_count" => connection.connected_count,
            "launch_count" => connection.launch_count, "length_range_m" => collect(connection.length_range))
    end
    row
end

function concept_audit(windings, region; reference=default_bridge_reference(),
        task=L5_MAINLINE.ConceptTask(require_engineering_bounds=true), time_limit_s=90.0, closed_core=nothing)
    task.require_engineering_bounds || throw(ArgumentError("L5 requires the mainline engineering bounds"))
    row = Dict{String,Any}("status" => "unknown", "full_physics_verified_net_gain" => false,
        "conservation_limit" => 1e-6)
    started = time_ns()
    phase = "core_measurement"
    try
        if region isa TorusRegion
            core = closed_core === nothing ? bridge_closed_core(windings, region; reference, time_limit_s) : closed_core
            row["closed_core"] = core
            if core["status"] != "met"
                row["status"] = core["status"] == "candidate_timeout" ? core["status"] : "outside_applicability"
                row["reason"] = core["reason"]
                row["conservation_status"] = "unknown"
                row["seconds"] = bridge_elapsed(started)
                return row
            end
            row["vacuum_axis_seed_RZ_m"] = core["axis_seed_RZ_m"]
            closed_core = core
        end
        phase = "concept_configuration"
        bridge_check_deadline(started, time_limit_s)
        cfg = bridge_concept_config(windings, region, reference; closed_core)
        if region isa TorusRegion
            row["rf_footprint_m"] = cfg["rf"]["footprint_m"]
            row["rf_power_W"] = cfg["rf"]["power_W"]
            row["nominal_core_volume_m3"] = bridge_toroidal_core_volume(cfg["geometry"])
            row["additional_collector_flux_expansion"] = cfg["target"]["flux_expansion"]
            if haskey(cfg, "dt_fuel")
                row["fuel_particles_per_species_s"] = cfg["dt_fuel"]["particles_per_species_s"]
            end
        end
        phase = "native_assembly"
        bridge_check_deadline(started, time_limit_s)
        prepared = L5_MAINLINE.plasma_concept(cfg, task)
        bridge_check_deadline(started, time_limit_s)
        if region isa TorusRegion
            row["native_vacuum_topology"] = bridge_native_closed_receipt(cfg["geometry"], prepared.prepared_geometry.traced)
        end
        phase = "native_assessment"
        bridge_check_deadline(started, time_limit_s)
        remaining = time_limit_s - bridge_elapsed(started)
        result = L5_MAINLINE.assess_plasma_concept(prepared, task; time_limit_s=remaining)
        supports = result["support"]
        defects = [s["relative_conservation_defect"] for s in supports
            if s["status"] == "computed" && bridge_finite(s["relative_conservation_defect"])]
        complete = !isempty(supports) && length(defects) == length(result["support_plan"])
        diagnostics = ("iterations", "scaled_residual", "steady_scaled_residual", "cold_status", "warm_steps", "warm_attempts")
        merge!(row, Dict("bucket" => result["bucket"], "hard_reasons" => bridge_message.(result["hard_reasons"]),
            "status" => complete ? "computed" : "support_incomplete",
            "computed_supports" => length(defects), "planned_supports" => length(result["support_plan"]),
            "support_plan" => result["support_plan"],
            "support" => [merge(Dict{String,Any}("status" => s["status"],
                "defect" => get(s, "relative_conservation_defect", "unknown"),
                "conservation" => get(s, "conservation", Dict{String,Any}()),
                "reason" => bridge_message(get(s, "reason", ""))),
                Dict(key => s[key] for key in diagnostics if haskey(s, key))) for s in supports],
            "conservation_status" => complete ? (maximum(defects) < 1e-6 ? "met" : "not_met") : "unknown",
            "maximum_relative_conservation_defect" => isempty(defects) ? "unknown" : maximum(defects),
            "constraints" => Dict(id => Dict("status" => c["status"],
                "margin_lower" => get(c, "margin_lower", "unknown"),
                "unit" => get(c, "unit", "1")) for (id, c) in result["constraints"]),
            "full_physics_verified_net_gain" => result["full_physics_verified_net_gain"]))
        row["full_physics_verified_net_gain"] === false || error("unexpected full-physics net-gain flag")
    catch err
        err isa Union{ArgumentError,DomainError,L5_MAINLINE.SemanticAssemblyError,L5_MAINLINE.ConceptDeadlineExceeded,
            L5_MAINLINE.ConceptStepBudgetExceeded} || rethrow()
        classification = L5_MAINLINE.classify_concept_error(err)
        merge!(row, Dict("status" => classification.status, "reason" => bridge_reason(err),
            "conservation_status" => "unknown"))
        err isa L5_MAINLINE.ConceptDeadlineExceeded && (row["timed_out_phase"] = phase)
    end
    row["seconds"] = bridge_elapsed(started)
    row
end

"""Run field equivalence, native engineering, and the applicable mainline concept audit."""
function mainline_audit(windings, region; evaluate_concept=true, reference=default_bridge_reference(),
        task=L5_MAINLINE.ConceptTask(require_engineering_bounds=true), time_limit_s=90.0)
    started = time_ns()
    core = region isa TorusRegion && evaluate_concept ? bridge_closed_core(windings, region; reference, time_limit_s) : nothing
    row = engineering_audit(windings, region; reference, closed_core=core)
    row["region"] = bridge_region(region)
    row["field"] = bridge_field_audit(windings, region)
    core === nothing || (row["closed_core"] = core)
    remaining = region isa TorusRegion ? time_limit_s-bridge_elapsed(started) : time_limit_s
    row["concept"] = evaluate_concept ? concept_audit(windings, region; reference, task, time_limit_s=remaining, closed_core=core) :
        Dict("status" => "not_requested", "full_physics_verified_net_gain" => false)
    row
end

function boris_receipt(result)
    result_row(e) = Dict{String,Any}("retention_fraction" => e.retention, "loss_fraction" => e.loss,
        "loss_wilson_95" => collect(e.wilson95), "maximum_relative_energy_drift" => e.max_energy_drift,
        "maximum_gyro_step" => e.max_gyro_step,
        "particle_count" => e.n, "lost_count" => e.lost, "retained_count" => e.retained,
        "unresolved_count" => e.unresolved, "timestep_s" => e.dt, "steps" => e.steps)
    Dict{String,Any}("scheme" => string(result.scheme), "coarse" => result_row(result.coarse),
        "fine" => result_row(result.fine), "absolute_retention_difference" => result.absolute_difference,
        "paired_classification_disagreements" => result.paired_disagreements,
        "paired_classification_disagreement_fraction" => result.paired_disagreements / result.fine.n,
        "relative_retention_difference" => bridge_finite(result.relative_difference) ?
            result.relative_difference : "undefined")
end

"""Write exact winding geometry and the native paths_m adapter with independent evidence."""
function export_seed(path, windings, audit; boris=nothing)
    payload = winding_payload(windings)
    checksum = winding_sha256(payload)
    get(audit, "winding_sha256", nothing) == checksum ||
        throw(ArgumentError("audit evidence belongs to a different winding"))
    native = native_paths(payload)
    seed = Dict{String,Any}("schema" => "fusionconcept_l5_paths_v1", "exact_windings" => payload,
        "winding_sha256" => checksum, "native_paths_m_exact" => native.design !== nothing, "mainline_audit" => audit)
    if native.design !== nothing
        seed["curve_coils"] = native.design
    else
        seed["native_paths_m_unavailable"] = native.reasons
    end
    boris === nothing || (seed["independent_boris"] = boris_receipt(boris))
    bridge_write(path, seed)
end

function import_seed(path)
    data = TOML.parsefile(path)
    data["schema"] == "fusionconcept_l5_paths_v1" || throw(ArgumentError("unsupported L5 seed schema"))
    payload = data["exact_windings"]
    winding_sha256(payload) == data["winding_sha256"] || throw(ArgumentError("winding checksum mismatch"))
    native = native_paths(payload)
    get(data, "curve_coils", nothing) == native.design ||
        throw(ArgumentError("mainline paths and checksummed winding geometry disagree"))
    paths, currents, radii = payload["paths_m"], payload["currents_A"], payload["wire_radii_m"]
    length(paths) == length(currents) == length(radii) || throw(ArgumentError("incomplete winding seed"))
    [Winding(reduce(hcat, points), Float64(current), Float64(radius)) for (points, current, radius) in zip(paths, currents, radii)]
end

function alpha_truth_sample(windings, region, launch_region, result, seed)
    species = ALPHA_3P5MEV
    bridge_seed_valid(seed) || throw(ArgumentError("phase-space seed must be a nonnegative integer"))
    bridge_launch_inside(launch_region, region) || throw(ArgumentError("launch region must lie inside the declared wall"))
    result.coarse.n == result.fine.n > 0 && result.coarse.dt == 2result.fine.dt &&
        2result.coarse.steps == result.fine.steps ||
        throw(ArgumentError("alpha truth requires paired equal-window Boris runs"))
    receipt = boris_receipt(result)
    gates = Dict("no_unresolved_orbits" => result.fine.unresolved == result.coarse.unresolved == 0,
        "energy_drift_below_1e-10" => max(result.fine.max_energy_drift, result.coarse.max_energy_drift) < 1e-10,
        "relative_retention_difference_below_3_percent" => result.relative_difference < 0.03,
        "paired_classification_disagreement_below_3_percent" =>
            receipt["paired_classification_disagreement_fraction"] < 0.03,
        "coarse_gyro_step_below_0p35" => result.coarse.max_gyro_step < 0.35)
    Dict{String,Any}(
        "inputs" => Dict("winding_sha256" => winding_sha256(windings), "wall" => bridge_region(region),
            "launch_region" => bridge_region(launch_region), "phase_space_seed" => Int(seed),
            "sample_count" => result.fine.n,
            "species_mass_kg" => species.mass_kg, "species_charge_C" => species.charge_C,
            "species_energy_eV" => species.energy_eV,
            "observation_window_s" => result.fine.dt * result.fine.steps),
        "expected" => result.fine.loss, "loss_wilson_95" => collect(result.fine.wilson95),
        "status" => all(values(gates)) ? "computed" : "needs_step_or_wall_review",
        "quality_gates" => gates, "paired_boris" => receipt)
end

boris_source_sha256() = bytes2hex(SHA.sha256(replace(
    read(joinpath(@__DIR__, "boris.jl"), String), "\r\n" => "\n")))

"""Write one finite-window full-orbit alpha loss truth record and its paired step-convergence evidence."""
function export_alpha_truth(path, windings, region, launch_region, result; seed::Integer)
    sample = alpha_truth_sample(windings, region, launch_region, result, seed)
    data = Dict{String,Any}("schema" => "fusionconcept_l5_alpha_orbit_truth_v1",
        "target" => "fast_alpha_finite_window_loss_fraction", "output_unit" => "1",
        "julia_version" => string(VERSION), "phase_space_rng" => "Random.MersenneTwister",
        "boris_source_sha256" => boris_source_sha256(),
        "sampling_basis" => "uniform launch-region volume and isotropic launch velocities at specified energy",
        "samples" => [sample])
    bridge_write(path, data)
end

function parse_bridge_region(data::AbstractDict)
    kind = data["metric"]
    kind == "cylindrical" && return CylinderRegion(data["radius_m"], data["half_length_m"])
    kind == "toroidal" && return TorusRegion(data["major_radius_m"], data["minor_radius_m"])
    throw(ArgumentError("unsupported bridge region metric"))
end

bridge_launch_inside(launch, wall) = false
bridge_launch_inside(launch::CylinderRegion, wall::CylinderRegion) =
    launch.radius <= wall.radius && launch.half_length <= wall.half_length
bridge_launch_inside(launch::TorusRegion, wall::TorusRegion) =
    abs(launch.major_radius - wall.major_radius) + launch.minor_radius <= wall.minor_radius
bridge_seed_valid(seed) = seed isa Integer && !(seed isa Bool) && 0 <= seed <= typemax(Int)

function alpha_truth_orbits(windings, request)
    wall = parse_bridge_region(request["wall"])
    launch = parse_bridge_region(request["launch_region"])
    bridge_launch_inside(launch, wall) || throw(ArgumentError("launch region must lie inside the declared wall"))
    seed = request["seed"]
    count = request["particles"]
    steps = request["steps"]
    bridge_seed_valid(seed) ||
        throw(ArgumentError("phase-space seed must be a nonnegative integer"))
    all(n -> n isa Integer && !(n isa Bool) && 0 < n <= typemax(Int)÷2, (count, steps)) ||
        throw(ArgumentError("particles and steps must be positive integers within the supported range"))
    raw_dt = request["dt_s"]
    bridge_finite(raw_dt) || throw(ArgumentError("dt_s must be a finite real number"))
    dt = Float64(raw_dt)
    isfinite(dt * steps) && dt/4 > 0 || throw(ArgumentError("dt_s and the observation window must be positive and finite"))
    particles = sample_particles(Int(seed), ALPHA_3P5MEV, launch, Int(count))
    result = validate_boris(boris_field(windings), ALPHA_3P5MEV, particles, wall; dt, steps=Int(steps))
    (; wall, launch, seed, result)
end

"""Replay a checksummed seed with a TOML request containing wall, launch_region, seed, particles, dt_s, and steps."""
function run_alpha_truth(path, seed_path::AbstractString, request::AbstractDict)
    windings = import_seed(seed_path)
    (; wall, launch, seed, result) = alpha_truth_orbits(windings, request)
    export_alpha_truth(path, windings, wall, launch, result; seed)
    result
end

"""Read an exported truth table and independently rerun its original paired ensemble."""
function replay_alpha_truth(seed_path::AbstractString, truth_path::AbstractString)
    truth = TOML.parsefile(truth_path)
    truth["schema"] == "fusionconcept_l5_alpha_orbit_truth_v1" &&
        truth["target"] == "fast_alpha_finite_window_loss_fraction" &&
        truth["output_unit"] == "1" && truth["phase_space_rng"] == "Random.MersenneTwister" &&
        truth["julia_version"] == string(VERSION) && truth["boris_source_sha256"] == boris_source_sha256() ||
        throw(ArgumentError("alpha truth table does not match this replay contract"))
    windings = import_seed(seed_path)
    sample = only(truth["samples"])
    inputs = sample["inputs"]
    inputs["winding_sha256"] == winding_sha256(windings) ||
        throw(ArgumentError("alpha truth winding checksum differs from the seed"))
    coarse = sample["paired_boris"]["coarse"]
    request = Dict("wall" => inputs["wall"], "launch_region" => inputs["launch_region"],
        "seed" => inputs["phase_space_seed"], "particles" => inputs["sample_count"],
        "dt_s" => coarse["timestep_s"], "steps" => coarse["steps"])
    (; wall, launch, seed, result) = alpha_truth_orbits(windings, request)
    replay = alpha_truth_sample(windings, wall, launch, result, seed)
    replay == sample || throw(ArgumentError("alpha truth table failed exact paired replay"))
    replay
end
