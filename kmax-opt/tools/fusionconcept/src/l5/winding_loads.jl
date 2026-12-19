@inline geom_load_center(segment) = geom_add(segment.origin,
    geom_scale(segment.axis, segment.length / 2))

@inline function geom_load_frame(axis)
    # Use the same two well-conditioned frame charts as the native sampler.
    reference = abs(axis[3]) < 0.8 ? BIOT_AXES[3] : BIOT_AXES[2]
    cross_axis = geom_cross(axis, reference)
    cross_length = geom_norm(cross_axis)
    normal = geom_scale(cross_axis, inv(cross_length))
    (; reference, cross_length, normal, binormal=geom_cross(axis, normal))
end

@inline function geom_load_directions(frame)
    (frame.normal, frame.binormal, geom_scale(frame.normal, -1.0), geom_scale(frame.binormal, -1.0))
end

@inline function geom_load_segment_pullback!(buffer, segment, midpoint_bar, displacement_bar)
    coil = segment.winding
    geom_increment!(buffer.vertices[coil], segment.start, midpoint_bar, 0.5)
    geom_increment!(buffer.vertices[coil], segment.stop, midpoint_bar, 0.5)
    geom_increment!(buffer.vertices[coil], segment.start, displacement_bar, -1.0)
    geom_increment!(buffer.vertices[coil], segment.stop, displacement_bar, 1.0)
    nothing
end

function geom_load_peak_pullback!(buffer, field, scan, Bbar)
    segment = field.segments[scan.segment_index]
    midpoint = geom_load_center(segment)
    if iszero(scan.probe)
        midpoint_bar = field_vjp!(buffer, field, midpoint, Bbar)
        geom_load_segment_pullback!(buffer, segment, midpoint_bar, geom_zero())
        return nothing
    end

    frame = geom_load_frame(segment.axis)
    direction = geom_load_directions(frame)[scan.probe]
    point = geom_add(midpoint, geom_scale(direction, segment.radius))
    midpoint_bar = field_vjp!(buffer, field, point, Bbar)
    buffer.radii[segment.winding] += geom_dot(midpoint_bar, direction)
    direction_bar = geom_scale(midpoint_bar, (scan.probe <= 2 ? 1 : -1) * segment.radius)
    if iseven(scan.probe)
        axis_bar = geom_cross(frame.normal, direction_bar)
        normal_bar = geom_cross(direction_bar, segment.axis)
    else
        axis_bar = geom_zero()
        normal_bar = direction_bar
    end
    cross_bar = geom_scale(geom_sub(normal_bar,
        geom_scale(frame.normal, geom_dot(normal_bar, frame.normal))), inv(frame.cross_length))
    axis_bar = geom_add(axis_bar, geom_cross(frame.reference, cross_bar))
    displacement_bar = geom_scale(geom_sub(axis_bar,
        geom_scale(segment.axis, geom_dot(axis_bar, segment.axis))), inv(segment.length))
    geom_load_segment_pullback!(buffer, segment, midpoint_bar, displacement_bar)
    nothing
end

function geom_load_hoop_pullback!(buffer, coils, field, center_fields, coil, weight)
    current = coils[coil].current
    for (index, segment) in enumerate(field.segments)
        segment.winding == coil || continue
        midpoint = geom_load_center(segment)
        B = center_fields[index]
        displacement = geom_sub(geom_col(coils[coil].vertices, segment.stop),
            geom_col(coils[coil].vertices, segment.start))
        force = geom_cross(displacement, B)
        magnitude = geom_norm(force)
        buffer.currents[coil] += weight * sign(current) * magnitude
        magnitude > 0 && !iszero(current) || continue
        force_bar = geom_scale(force, weight * abs(current) / magnitude)
        midpoint_bar = field_vjp!(buffer, field, midpoint, geom_cross(force_bar, displacement))
        geom_load_segment_pullback!(buffer, segment, midpoint_bar, geom_cross(B, force_bar))
    end
    nothing
end

"""Sample the nominal winding peak field and combined stress used for the inner bounds.

At every polygon-segment midpoint, sample the field at the conductor center and
four surface offsets. For each winding, use the absolute sum of midpoint Lorentz
loads `|I| ∑‖Δℓ × B‖` to estimate hoop stress on the declared support section.
The combined stress is `√(hoop² + hoop ⋅ pressure + pressure²)` with magnetic
pressure `max|B|² / (2μ₀)`. These sampled proxies do not replace the native audit.
The derivative follows the active sample and frame chart, with a zero
subgradient at zero field, current or load norm.
"""
function geom_winding_loads(coils; support_section_m2=nothing, peak_gradient=false, stress_gradient=false)
    field = prepare_field(coils)
    count = length(coils)
    peak_samples = fill((segment_index=0, probe=0, B=geom_zero(), squared=-Inf), count)
    force_sums = zeros(count)
    center_fields = stress_gradient ? Vector{Vec3}(undef, length(field.segments)) : Vec3[]
    for (index, segment) in enumerate(field.segments)
        coil = segment.winding
        midpoint = geom_load_center(segment)
        center_field = magnetic_field(field, midpoint)
        if support_section_m2 !== nothing
            displacement = geom_sub(geom_col(coils[coil].vertices, segment.stop),
                geom_col(coils[coil].vertices, segment.start))
            force_sums[coil] += geom_norm(geom_cross(displacement, center_field))
        end
        stress_gradient && (center_fields[index] = center_field)
        best = peak_samples[coil]
        center_squared = geom_norm2(center_field)
        center_squared > best.squared &&
            (best = (segment_index=index, probe=0, B=center_field, squared=center_squared))
        for (probe, direction) in enumerate(geom_load_directions(geom_load_frame(segment.axis)))
            point = geom_add(midpoint, geom_scale(direction, segment.radius))
            B = magnetic_field(field, point)
            squared = geom_norm2(B)
            squared > best.squared && (best = (segment_index=index, probe, B, squared))
        end
        peak_samples[coil] = best
    end

    peak_squared, peak_coil = findmax(sample -> sample.squared, peak_samples)
    peak_winding_field_T = sqrt(peak_squared)
    field_bar = peak_gradient ? field_gradient_buffer(field) : nothing
    if peak_gradient && peak_winding_field_T > 0
        active = peak_samples[peak_coil]
        geom_load_peak_pullback!(field_bar, field, active, geom_scale(active.B, inv(peak_winding_field_T)))
    end

    winding_stress_Pa = nothing
    stress_bar = stress_gradient ? field_gradient_buffer(field) : nothing
    if support_section_m2 !== nothing
        hoop_scale = inv(2π * support_section_m2)
        hoop = force_sums .* abs.(getproperty.(coils, :current)) .* hoop_scale
        pressure = [sample.squared / (2BIOT_MU0) for sample in peak_samples]
        winding_stress_Pa, stress_coil = findmax(sqrt.(hoop.^2 .+ hoop .* pressure .+ pressure.^2))
        if stress_gradient && winding_stress_Pa > 0
            h, p = hoop[stress_coil], pressure[stress_coil]
            hoop_bar = (2h + p) / (2winding_stress_Pa)
            pressure_bar = (h + 2p) / (2winding_stress_Pa)
            active = peak_samples[stress_coil]
            geom_load_peak_pullback!(stress_bar, field, active, geom_scale(active.B, pressure_bar / BIOT_MU0))
            geom_load_hoop_pullback!(stress_bar, coils, field, center_fields, stress_coil, hoop_bar * hoop_scale)
        end
    end
    (; peak_winding_field_T, winding_stress_Pa, field_bar, stress_bar)
end
