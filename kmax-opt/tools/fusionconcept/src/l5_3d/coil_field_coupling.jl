const EDGE_GAUSS = (-sqrt(3/5), 0.0, sqrt(3/5))
const EDGE_WEIGHTS = (5/9, 8/9, 5/9)

@inline function edge_path(g, i, j, k, q, ::Val{1})
    sine, cosine = sincos((k-1)*g.dφ)
    r = g.r[i] + q*g.dr/2
    (r*cosine, r*sine, g.zf[j]), (g.dr/2*cosine, g.dr/2*sine, 0.0)
end

@inline function edge_path(g, i, j, k, q, ::Val{2})
    sine, cosine = sincos((k-1)*g.dφ)
    r = g.rf[i]
    (r*cosine, r*sine, g.z[j]+q*g.dz/2), (0.0, 0.0, g.dz/2)
end

@inline function edge_path(g, i, j, k, q, ::Val{3})
    sine, cosine = sincos((k-0.5+q/2)*g.dφ)
    r = g.rf[i]
    arc = g.length_φ[i]/2
    (r*cosine, r*sine, g.zf[j]), (-arc*sine, arc*cosine, 0.0)
end

# Faraday applies the negative curl, so store the negative potential integral.
function potential_edges!(out, potential_at, g, direction;threaded=false)
    function integrate!(index)
        i, j, k = Tuple(index)
        integral = 0.0
        for q in eachindex(EDGE_GAUSS)
            point, tangent = edge_path(g,i,j,k,EDGE_GAUSS[q],direction)
            A = potential_at(point)
            integral -= EDGE_WEIGHTS[q]*biot_dot(A,tangent)
        end
        @inbounds out[index] = integral
    end
    indices=CartesianIndices(out)
    if threaded && Threads.nthreads()>1
        Threads.@threads for index in indices
            integrate!(index)
        end
    else
        foreach(integrate!,indices)
    end
    nothing
end

function project_potential!(out, potential, potential_at, g;threaded=false)
    potential_edges!(potential.r,potential_at,g,Val(1);threaded)
    potential_edges!(potential.z,potential_at,g,Val(2);threaded)
    potential_edges!(potential.φ,potential_at,g,Val(3);threaded)
    faraday!(out,potential,g)
end

function project_background!(out, potential, field::L5Alpha.PreparedField, g;threaded=false)
    project_potential!(out,potential,point -> L5Alpha.field_values(field,point).A,g;threaded)
end

function project_background(field::L5Alpha.PreparedField, g;threaded=false)
    project_background!(FaceFluxes(g),EdgeVoltages(g),field,g;threaded)
end

struct PeriodicCoilField3D
    winding::L5Alpha.PreparedField
    zmin::Float64
    period::Float64
    image_pairs::Int
end

function PeriodicCoilField3D(wires,g;image_pairs=10)
    g.periodic_z && image_pairs > 0 || throw(ArgumentError("periodic coil field needs a periodic axial grid"))
    PeriodicCoilField3D(L5Alpha.prepare_field(wires),g.zf[1],g.zf[end]-g.zf[1],image_pairs)
end

@inline function periodic_coil_image(f,point,index)
    z = point[3]
    u = (z-f.zmin)/f.period
    blend = u^3*(10+u*(-15+6u))
    # Blend two translated truncations of the same image lattice. Only
    # their end images differ, and the value and slope match at the seam.
    weight = index == -f.image_pairs-1 ? blend : index == f.image_pairs ? 1-blend : 1.0
    (point[1],point[2],z+index*f.period),weight
end

function periodic_coil_potential(f,point)
    potential = L5Alpha.BIOT_ZERO
    for index in (-f.image_pairs-1):f.image_pairs
        image,weight = periodic_coil_image(f,point,index)
        iszero(weight) && continue
        potential = biot_add(potential,biot_scale(weight,L5Alpha.field_values(f.winding,image).A))
    end
    potential
end

function project_background(field::PeriodicCoilField3D,g)
    out,edges = FaceFluxes(g),EdgeVoltages(g)
    potential_at = point -> periodic_coil_potential(field,point)
    potential_edges!(edges.r,potential_at,g,Val(1))
    potential_edges!(edges.z,potential_at,g,Val(2))
    potential_edges!(edges.φ,potential_at,g,Val(3))
    close_periodic_edges!(edges,g)
    faraday!(out,edges,g)
end

@inline function potential_field_vjp!(buffer,field,point,Abar)
    L5Alpha.field_vjp!(buffer,field,point,L5Alpha.BIOT_ZERO; Abar)
end

function potential_field_vjp!(buffer,field::PeriodicCoilField3D,point,Abar)
    for index in (-field.image_pairs-1):field.image_pairs
        image,weight = periodic_coil_image(field,point,index)
        iszero(weight) && continue
        L5Alpha.field_vjp!(buffer,field.winding,image,L5Alpha.BIOT_ZERO; Abar=biot_scale(weight,Abar))
    end
    nothing
end

function potential_edges_vjp!(buffer, bars, field, g, direction)
    @inbounds for index in CartesianIndices(bars)
        weight = bars[index]
        iszero(weight) && continue
        i, j, k = Tuple(index)
        for q in eachindex(EDGE_GAUSS)
            point, tangent = edge_path(g,i,j,k,EDGE_GAUSS[q],direction)
            Abar = biot_scale(-EDGE_WEIGHTS[q]*weight,tangent)
            potential_field_vjp!(buffer,field,point,Abar)
        end
    end
    nothing
end

"""Cotangents of the background face fluxes with respect to paths, currents and soft-core radii."""
coil_gradient_buffer(field) = L5Alpha.field_gradient_buffer(field)
coil_gradient_buffer(field::PeriodicCoilField3D) = L5Alpha.field_gradient_buffer(field.winding)

function background_vjp(field, g, flux_bar)
    voltage_bar = EdgeVoltages(g)
    faraday_transpose!(voltage_bar,flux_bar,g)
    field isa PeriodicCoilField3D && fold_periodic_cotangent!(voltage_bar,g)
    buffer = coil_gradient_buffer(field)
    potential_edges_vjp!(buffer,voltage_bar.r,field,g,Val(1))
    potential_edges_vjp!(buffer,voltage_bar.z,field,g,Val(2))
    potential_edges_vjp!(buffer,voltage_bar.φ,field,g,Val(3))
    buffer
end

function background_vjp(layout::L5Alpha.FourierLayout, field, g, flux_bar)
    bars = background_vjp(field,g,flux_bar)
    L5Alpha.winding_pullback(layout,bars.vertices,bars.currents,bars.radii)
end
