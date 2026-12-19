function tangent_coil_direction(case,start,scale,x,direction,project)
    parameters = start.parameters+scale.*x
    geometry = L5Alpha.manufacture(start.layout,parameters,case.limits;gradients=true,certificate=start.certificate)
    normals = geometry.jacobian .* transpose(scale)
    trial = project(x+direction)-x
    for _ in 1:3
        for i in eachindex(geometry.margins)
            margin = geometry.margins[i]
            margin <= 0.04 || continue
            normal = @view normals[i,:]
            slope = dot(normal,trial)
            # Leave a small outward derivative for curvature of the active
            # constraint. Actual manufacture and native screens still decide
            # acceptance of every candidate.
            desired = 0.04norm(normal)*norm(trial)-0.3margin
            deficit = desired-slope
            if deficit > 0
                trial .+= (deficit/max(sum(abs2,normal),eps())) .* normal
            end
        end
        trial = project(x+trial)-x
    end
    trial
end

function planar_seed(layout,rng,case)
    coefficients = zeros(3,layout.coefficient_count,layout.coil_count)
    currents = zeros(layout.coil_count)
    radii = fill(0.15case.radius,layout.coil_count)
    for coil in 1:layout.coil_count
        outward = normalize(randn(rng,3))
        center = (2.55+0.35rand(rng))*case.radius*outward
        normal = normalize(outward+0.40randn(rng,3))
        tangent = normalize(cross(normal,randn(rng,3)))
        bitangent = cross(normal,tangent)
        scale = (0.85+0.2rand(rng))*case.radius
        coefficients[:,1,coil] .= center
        coefficients[:,2,coil] .= scale*tangent
        coefficients[:,3,coil] .= scale*bitangent
        for mode in 4:layout.coefficient_count
            coefficients[:,mode,coil] .= 0.013scale .* (randn(rng)*tangent+randn(rng)*bitangent)
        end
        currents[coil] = rand(rng,Bool) ? 1e6 : -1e6
    end
    L5Alpha.pack(layout,coefficients,currents,radii)
end
