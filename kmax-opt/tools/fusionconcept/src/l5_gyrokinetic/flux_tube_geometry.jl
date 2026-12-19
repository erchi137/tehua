"""Local minima bracketed by two magnetic maxima on the sampled field line."""
struct MirrorWell
    left_peak::Int
    minimum::Int
    right_peak::Int
end

struct FluxTubeGeometry
    arc_m::Vector{Float64}
    position_m::Matrix{Float64}
    strength_T::Vector{Float64}
    parallel_gradient_T_m::Vector{Float64}
    normal_curvature_m_inv::Vector{Float64}
    geodesic_curvature_m_inv::Vector{Float64}
    radial_log_strength_m_inv::Vector{Float64}
    binormal_log_strength_m_inv::Vector{Float64}
    contravariant_metric::Matrix{Float64}
    shear_m_inv::Vector{Float64}
    wells::Vector{MirrorWell}
    seam_rotation_rad::Float64
end
FluxTubeGeometry(args::Vararg{Any,11})=FluxTubeGeometry(args...,0.)

function seam_distance(left,right,rotation)
    s,c=sincos(rotation)
    max(abs(c*left[1]-s*left[2]-right[1]),abs(s*left[1]+c*left[2]-right[2]),abs(left[3]-right[3]))
end

function mirror_wells(strength)
    peaks = [j for j in 2:length(strength)-1
        if strength[j-1] < strength[j] && strength[j] > strength[j+1]]
    wells = MirrorWell[]
    for (left, right) in zip(peaks, Iterators.drop(peaks, 1))
        minimum_index = argmin(view(strength, left+1:right-1)) + left
        push!(wells, MirrorWell(left, minimum_index, right))
    end
    wells
end

function field_sample(field::Coils.PreparedField, position)
    sample = Coils.field_derivatives(field, Tuple(position))
    collect(sample.B), stack(sample.J)
end

"""Use a sampled equilibrium whose callback returns B and its Cartesian Jacobian."""
field_sample(field, position) = field(Tuple(position))
magnetic_field_only(field,position)=Tuple(first(field_sample(field,position)))
magnetic_field_only(field::Coils.PreparedField,position)=Coils.magnetic_field(field,Tuple(position))

"""Combine analytic coil derivatives with an accepted frozen finite-β field."""
struct FrozenFluxField
    vacuum::Coils.PreparedField
    perturbation::MHD3D.FrozenPerturbation3D
end

function frozen_flux_field(run)
    FrozenFluxField(Coils.prepare_field(run.wires),
        MHD3D.FrozenPerturbation3D(run.model.grid, run.final.field))
end

function magnetic_field_only(field::FrozenFluxField,position)
    vacuum=magnetic_field_only(field.vacuum,position)
    perturbation=field.perturbation(Tuple(position))
    ntuple(i->vacuum[i]+perturbation[i],Val(3))
end

function field_sample(field::FrozenFluxField, position;need_jacobian::Bool=true)
    need_jacobian || return (magnetic_field_only(field,position),nothing)
    B, J = field_sample(field.vacuum, position)
    f = field.perturbation
    g = f.grid
    x, y, z = position
    r = hypot(x, y)
    if iszero(r)
        iszero(g.rf[1]) || throw(DomainError(position,"axis is outside the frozen cylindrical grid"))
        step=min(g.dr,g.dz)*cbrt(eps(Float64))
        axesB=ntuple(Val(3)) do i
            lo=magnetic_field_only(field,ntuple(j->position[j]-(i==j ? step : 0.0),Val(3)))
            hi=magnetic_field_only(field,ntuple(j->position[j]+(i==j ? step : 0.0),Val(3)))
            ntuple(j->(hi[j]-lo[j])/(2step),Val(3))
        end
        return (collect(magnetic_field_only(field,position)),stack(axesB))
    end
    angle_index = mod(atan(y, x), 2π) / g.dφ + 0.5
    ka = floor(Int, angle_index)
    k, kp = mod1(ka, g.cells[3]), mod1(ka + 1, g.cells[3])
    v = angle_index - ka
    zi, ri = 1 + (z - g.z[1]) / g.dz, 1 + (r - g.r[1]) / g.dr
    j, jp, u = MHD3D.interpolation_segment(zi, g.cells[2])
    i, ip, t = MHD3D.interpolation_segment(ri, g.cells[1])
    near_axis = r < g.r[1] && iszero(g.rf[1])
    dr = near_axis ? inv(g.r[1]) : 1 <= ri < g.cells[1] ? inv(g.dr) : 0.0
    dz = 1 <= zi < g.cells[2] ? inv(g.dz) : 0.0
    near_axis && (t = r / g.r[1])
    interp(a, b, w) = (1 - w) * a + w * b
    for d in 1:3
        cells = f.cartesian[d]
        value(a, b) = interp(cells[a, b, k], cells[a, b, kp], v)
        slope(a, b) = cells[a, b, kp] - cells[a, b, k]
        a, b = near_axis ? (f.axis[j][d], f.axis[jp][d]) : (value(i, j), value(i, jp))
        c, e = near_axis ? (value(i, j), value(i, jp)) : (value(ip, j), value(ip, jp))
        lower, upper = interp(a, c, t), interp(b, e, t)
        radial = interp(c - a, e - b, u) * dr
        azimuthal = near_axis ? t * interp(slope(i, j), slope(i, jp), u) :
            interp(interp(slope(i, j), slope(ip, j), t), interp(slope(i, jp), slope(ip, jp), t), u)
        azimuthal /= r^2 * g.dφ
        B[d] += interp(lower, upper, u)
        J[d, 1] += radial * x / r - azimuthal * y
        J[d, 2] += radial * y / r + azimuthal * x
        J[d, 3] += (upper - lower) * dz
    end
    B, J
end

function field_sample(field::Coils.PreparedField, position, direction, winding_direction)
    point, dx = Tuple(position), Tuple(direction)
    B = dB = Coils.BIOT_ZERO
    J = dJ = (B, B, B)
    for segment in field.segments
        i = segment.winding
        vertices = winding_direction.vertices[i]
        da = Coils.biot_column(vertices, segment.start)
        dl = Coils.biot_sub(Coils.biot_column(vertices, segment.stop), da)
        u, L = segment.axis, segment.length
        dL = Coils.biot_dot(u, dl)
        du = (dl .- dL .* u) ./ L
        s = Coils.segment_coordinates(segment, point)
        C = Coils.segment_curl(s.p0, s.p1, s.s, s.R0, s.R1, L)
        f = Coils.curl_first(s, L, C)
        h = Coils.curl_second(s, L, C, f)
        rel = dx .- da
        t = s.transverse
        dt = Coils.biot_cross(du, s.relative) .+ Coils.biot_cross(u, rel)
        dp = Coils.biot_dot(du, s.relative) + Coils.biot_dot(u, rel)
        ds = 2(Coils.biot_dot(t, dt) + segment.radius * winding_direction.radii[i])
        dC = f.Cp * dp + f.Cs * ds + f.CL * dL
        dCp = h.Cpp * dp + h.Cps * ds + h.CpL * dL
        dCs = h.Cps * dp + h.Css * ds + h.CsL * dL
        grad = Coils.curl_spatial_gradient(u, t, f.Cp, f.Cs)
        dgrad = dCp .* u .+ f.Cp .* du .+ (2dCs) .* Coils.biot_cross(t, u) .+
            (2f.Cs) .* (Coils.biot_cross(dt, u) .+ Coils.biot_cross(t, du))
        a = segment.factor
        da_current = field.mu0 * winding_direction.currents[i] / (4π)
        B = B .+ (a*C) .* t
        dB = dB .+ (da_current*C + a*dC) .* t .+ (a*C) .* dt
        columns = ntuple(j -> Coils.biot_cross(u, Coils.BIOT_AXES[j]), Val(3))
        previous, tangent_previous = J, dJ
        J = ntuple(j -> previous[j] .+ a .* (C .* columns[j] .+ grad[j] .* t), Val(3))
        dJ = ntuple(j -> tangent_previous[j] .+ (da_current*C + a*dC) .* columns[j] .+
            (a*C) .* Coils.biot_cross(du, Coils.BIOT_AXES[j]) .+
            (da_current*grad[j] + a*dgrad[j]) .* t .+ (a*grad[j]) .* dt, Val(3))
    end
    collect(B), stack(J), collect(dB), stack(dJ)
end

function field_frame(B, J)
    strength = norm(B)
    isfinite(strength) && strength > 0 || throw(DomainError(strength, "field line encountered a magnetic null"))
    tangent = B / strength
    gradient = transpose(J) * tangent
    tangent_gradient = (J - tangent * transpose(gradient)) / strength
    (; strength, tangent, gradient, tangent_gradient)
end

function trace_seed(field, seed, radial)
    B, J = field_sample(field, seed)
    frame = field_frame(B, J)
    normal = radial - dot(radial, frame.tangent) * frame.tangent
    norm(normal) > sqrt(eps(Float64)) * norm(radial) ||
        throw(ArgumentError("seed radial vector must have a nonzero transverse component"))
    normal /= norm(normal)
    hcat(seed, normal, cross(frame.tangent, normal))
end

function trace_seed(field, seed, radial, winding_direction)
    state = trace_seed(field, seed, radial)
    B, J, dB, _ = field_sample(field, seed, zeros(3), winding_direction)
    frame = field_frame(B, J)
    b = frame.tangent
    db = (dB - dot(b, dB) * b) / frame.strength
    normal = state[:, 2]
    dnormal = -dot(radial, db) * b - dot(radial, b) * db
    dnormal = (dnormal - dot(normal, dnormal) * normal) /
        norm(radial - dot(radial, b) * b)
    hcat(state, zeros(3), dnormal, cross(db, normal) + cross(b, dnormal))
end

function line_rate(field, state)
    frame = field_frame(field_sample(field, state[:, 1])...)
    hcat(frame.tangent, frame.tangent_gradient * state[:, 2:3])
end

function frame_tangent(frame, J, dB, dJ)
    (; strength, tangent, gradient, tangent_gradient) = frame
    dstrength = dot(tangent, dB)
    dtangent = (dB - tangent * dstrength) / strength
    dgradient = transpose(dJ) * tangent + transpose(J) * dtangent
    dmap = (dJ - dtangent * transpose(gradient) - tangent * transpose(dgradient) -
        tangent_gradient * dstrength) / strength
    (; strength=dstrength, tangent=dtangent, gradient=dgradient, tangent_gradient=dmap)
end

function line_rate(field, state, winding_direction)
    B, J, dB, dJ = field_sample(field, state[:, 1], state[:, 4], winding_direction)
    frame = field_frame(B, J)
    delta = frame_tangent(frame, J, dB, dJ)
    map = frame.tangent_gradient
    hcat(frame.tangent, map * state[:, 2:3], delta.tangent,
        delta.tangent_gradient * state[:, 2:3] + map * state[:, 5:6])
end

function arc_step(rate, state, ds)
    k1 = rate(state)
    k2 = rate(state + (ds / 2) * k1)
    k3 = rate(state + (ds / 2) * k2)
    k4 = rate(state + ds * k3)
    state + (ds / 6) * (k1 + 2k2 + 2k3 + k4)
end

function local_metric(frame, state)
    b = frame.tangent
    transverse = state[:, 2:3]
    projected = transverse - b * (transpose(b) * transverse)
    metric = inv(transpose(projected) * projected)
    normal = projected * metric[:, 1] / sqrt(metric[1, 1])
    binormal = cross(b, normal)
    curvature = frame.tangent_gradient * b
    log_strength_gradient = frame.gradient / frame.strength
    (; projected, metric, normal, binormal, curvature, log_strength_gradient)
end

function local_row(frame, local_geometry)
    (; metric, normal, binormal, curvature, log_strength_gradient) = local_geometry
    [frame.strength, dot(frame.tangent, frame.gradient), dot(normal, curvature),
        dot(binormal, curvature), dot(normal, log_strength_gradient),
        dot(binormal, log_strength_gradient), metric[1, 1], metric[1, 2], metric[2, 2]]
end

function geometry_row(field, state)
    frame = field_frame(field_sample(field, state[:, 1])...)
    local_row(frame, local_metric(frame, state))
end

function geometry_row(field, state, winding_direction)
    B, J, dB, dJ = field_sample(field, state[:, 1], state[:, 4], winding_direction)
    frame = field_frame(B, J)
    delta = frame_tangent(frame, J, dB, dJ)
    geom = local_metric(frame, state)
    b, db = frame.tangent, delta.tangent
    transverse, dtransverse = state[:, 2:3], state[:, 5:6]
    dprojected = dtransverse - db * (transpose(b) * transverse) -
        b * (transpose(db) * transverse + transpose(b) * dtransverse)
    metric = geom.metric
    dmetric = -metric * (transpose(dprojected) * geom.projected +
        transpose(geom.projected) * dprojected) * metric
    n = geom.normal
    dnormal = dprojected * metric[:, 1] + geom.projected * dmetric[:, 1]
    dn = (dnormal - n * dot(n, dnormal)) / sqrt(metric[1, 1])
    dg = cross(db, n) + cross(b, dn)
    dcurvature = delta.tangent_gradient * b + frame.tangent_gradient * db
    dlogB = (delta.gradient - geom.log_strength_gradient * delta.strength) / frame.strength
    derivative = [delta.strength, dot(db, frame.gradient) + dot(b, delta.gradient),
        dot(dn, geom.curvature) + dot(n, dcurvature),
        dot(dg, geom.curvature) + dot(geom.binormal, dcurvature),
        dot(dn, geom.log_strength_gradient) + dot(n, dlogB),
        dot(dg, geom.log_strength_gradient) + dot(geom.binormal, dlogB),
        dmetric[1, 1], dmetric[1, 2], dmetric[2, 2]]
    local_row(frame, geom), derivative
end

function arc_samples(rate, initial, half_length, points;anchor_offset=0)
    isfinite(half_length) && half_length > 0 && isodd(points) && points >= 5 ||
        throw(ArgumentError("arc half-length must be positive and the grid odd with at least five points"))
    arc = collect(range(-Float64(half_length), Float64(half_length); length=points))
    middle = (points + 1) ÷ 2
    ds = arc[middle+1]
    middle+=anchor_offset
    1<middle<points || throw(ArgumentError("launch must lie inside the parallel domain"))
    iszero(anchor_offset) || (arc=ds.*collect((1-middle):(points-middle)))
    states = fill(initial, points)
    for k in middle+1:points
        states[k]=arc_step(rate,states[k-1],ds)
    end
    for k in middle-1:-1:1
        states[k]=arc_step(rate,states[k+1],-ds)
    end
    arc, states
end

function sampled_derivative(values, step)
    derivative = similar(values)
    derivative[1] = (-3values[1] + 4values[2] - values[3]) / (2step)
    derivative[end] = (3values[end] - 4values[end-1] + values[end-2]) / (2step)
    derivative[2:end-1] .= (values[3:end] .- values[1:end-2]) ./ (2step)
    derivative
end

function assemble_tube(arc, positions, samples)
    shear = sampled_derivative(samples[8, :] ./ samples[7, :], arc[2] - arc[1])
    FluxTubeGeometry(arc, positions, (samples[j, :] for j in 1:6)...,
        samples[7:9, :], shear, mirror_wells(samples[1, :]))
end

"""Trace a true arc-length line and transport the two seed-coordinate derivatives."""
function trace_flux_tube(field, seed, radial; half_length_m, points=129,anchor_offset=0)
    initial = trace_seed(field, collect(Float64, seed), collect(Float64, radial))
    arc, states = arc_samples(state -> line_rate(field, state), initial, half_length_m, points;anchor_offset)
    assemble_tube(arc, stack(state[:, 1] for state in states),
        stack(geometry_row(field, state) for state in states))
end

"""
Directional derivative of the discrete trace, including the seed basis and
the spatial Jacobian of B. Mirror peak indices are discrete diagnostics.
"""
function flux_tube_direction(layout, parameters, direction, seed, radial; half_length_m, points=129)
    field = Coils.prepare_field(Coils.windings(layout, parameters))
    delta_vertices = Matrix{Float64}[]
    delta_currents = Float64[]
    delta_radii = Float64[]
    for coil in 1:layout.coil_count
        ids = Coils.geom_indices(layout, coil)
        push!(delta_vertices, Coils.geom_coefficients(layout, direction, coil) * layout.basis)
        push!(delta_currents, direction[ids[end-1]])
        push!(delta_radii, direction[ids[end]])
    end
    winding_direction = (; vertices=delta_vertices, currents=delta_currents, radii=delta_radii)
    initial = trace_seed(field, collect(Float64, seed), collect(Float64, radial), winding_direction)
    arc, states = arc_samples(state -> line_rate(field, state, winding_direction), initial, half_length_m, points)
    rows = [geometry_row(field, state, winding_direction) for state in states]
    samples = stack(first(row) for row in rows)
    derivatives = stack(last(row) for row in rows)
    shear_ratio_delta = (derivatives[8, :] .- (samples[8, :] ./ samples[7, :]) .*
        derivatives[7, :]) ./ samples[7, :]
    geometry = assemble_tube(arc, stack(state[:, 1] for state in states), samples)
    (; geometry, samples=derivatives, position_m=stack(state[:, 4] for state in states),
        shear_m_inv=sampled_derivative(shear_ratio_delta, arc[2] - arc[1]))
end
