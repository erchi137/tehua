"""Transport coefficients and switches for the split-field two-fluid equations."""
struct TwoFluidPhysics
    transport::MHDPhysics
    hall::Float64
    electron_pressure::Float64

    function TwoFluidPhysics(transport=MHDPhysics(); hall=1.0, electron_pressure=1.0)
        L5MHD.validate_physics(transport)
        all(x -> isfinite(x) && x >= 0, (hall,electron_pressure)) ||
            throw(ArgumentError("Ohm-law multipliers must be finite and nonnegative"))
        new(transport,hall,electron_pressure)
    end
end

@inline cross_cyl(a,b) = (a[3]*b[2]-a[2]*b[3], a[1]*b[3]-a[3]*b[1], a[2]*b[1]-a[1]*b[2])
@inline radial_left_weight(g,i) = 0.5-g.dr/(8g.r[i])

# The Hodge weights are the derivative of the baseline face-dual magnetic
# energy. With C the Faraday map, the edge dual-current integral is -C' H Φ₁.
function magnetic_covector!(out, f, g)
    nr,nz,nφ = g.cells
    @inbounds for k in 1:nφ
        for j in 1:nz, i in 1:nr+1
            half = (i == 1 || i == nr+1) ? 0.5 : 1.0
            out.r[i,j,k] = (half*g.dr/μ₀)*L5MHD.radial_field(f,g,i,j,k)
        end
        for j in 1:nz+1, i in 1:nr
            half = (j == 1 || j == nz+1) ? 0.5 : 1.0
            out.z[i,j,k] = (half*g.dz/(μ₀*g.area_z[i]))*f.z[i,j,k]
        end
        for j in 1:nz, i in 1:nr
            out.φ[i,j,k] = (g.r[i]*g.dφ/(μ₀*g.area_φ))*f.φ[i,j,k]
        end
    end
    out
end

@inline function clear_edges!(e)
    fill!(e.r,0)
    fill!(e.z,0)
    fill!(e.φ,0)
    nothing
end

@inline upper_axial_edge(g,j) = g.periodic_z && j == g.cells[2] ? 1 : j+1

@inline function current_integral!(current, covector, field, g)
    magnetic_covector!(covector,field,g)
    clear_edges!(current)
    faraday_transpose!(current,covector,g)
    @inbounds for a in edge_arrays(current), index in eachindex(a)
        a[index] = -a[index]
    end
    if g.periodic_z
        @inbounds for a in (current.r,current.φ), k in axes(a,3), i in axes(a,1)
            a[i,1,k] += a[i,end,k]
            a[i,end,k] = 0
        end
    end
    if iszero(g.rf[1])
        @inbounds for j in axes(current.z,2)
            integral = sum(@view current.z[1,j,:])
            for k in axes(current.z,3)
                current.z[1,j,k] = integral/size(current.z,3)
            end
        end
    end
    nothing
end

@inline function active_edge(g,i,j,::Val{1})
    g.periodic_z ? j <= g.cells[2] : 1 < j <= g.cells[2]
end
@inline active_edge(g,i,j,::Val{2}) = (i > 1 || iszero(g.rf[1])) && i <= g.cells[1]
@inline active_edge(g,i,j,::Val{3}) = i > 1 && i <= g.cells[1] && active_edge(g,i,j,Val(1))

@inline edge_length(g,i,::Val{1}) = g.dr
@inline edge_length(g,i,::Val{2}) = g.dz
@inline edge_length(g,i,::Val{3}) = g.length_φ[i]

# The interpolation J_e → J_c and its volume-weighted transpose use the
# same four edge weights. Each weight is a share of the cell's dual volume.
@inline function cell_edges(g,i,j,k,::Val{1})
    jp, kp = upper_axial_edge(g,j),next_periodic(k,g.cells[3])
    (((i,j,k),(i,j,kp),(i,jp,k),(i,jp,kp)),(0.25,0.25,0.25,0.25))
end

@inline function cell_edges(g,i,j,k,::Val{2})
    kp = next_periodic(k,g.cells[3])
    left = radial_left_weight(g,i)/2
    (((i,j,k),(i,j,kp),(i+1,j,k),(i+1,j,kp)),(left,left,0.5-left,0.5-left))
end

@inline function cell_edges(g,i,j,k,::Val{3})
    jp = upper_axial_edge(g,j)
    left = radial_left_weight(g,i)/2
    (((i,j,k),(i,jp,k),(i+1,j,k),(i+1,jp,k)),(left,left,0.5-left,0.5-left))
end

@inline function project_to_edges!(arr, x, g, i,j,k, direction)
    edges, weights = cell_edges(g,i,j,k,direction)
    @inbounds for a in 1:4
        arr[edges[a]...] += weights[a]*x
    end
    nothing
end

@inline function reconstruct_current(arr,g,i,j,k,direction)
    edges, weights = cell_edges(g,i,j,k,direction)
    @inbounds return weights[1]*arr[edges[1]...] + weights[2]*arr[edges[2]...] +
        weights[3]*arr[edges[3]...] + weights[4]*arr[edges[4]...]
end

@inline function cell_current(e,g,i,j,k)
    (reconstruct_current(e.r,g,i,j,k,Val(1)),reconstruct_current(e.z,g,i,j,k,Val(2)),
        reconstruct_current(e.φ,g,i,j,k,Val(3)))
end

function dual_volumes(g)
    e = EdgeVoltages(g)
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        project_to_edges!(e.r,g.volume[i],g,i,j,k,Val(1))
        project_to_edges!(e.z,g.volume[i],g,i,j,k,Val(2))
        project_to_edges!(e.φ,g.volume[i],g,i,j,k,Val(3))
    end
    e
end

function normalize_current!(j, volume, g, direction)
    @inbounds for index in CartesianIndices(j)
        i,a,k = Tuple(index)
        j[index] = active_edge(g,i,a,direction) ? j[index]*edge_length(g,i,direction)/volume[index] : 0.0
    end
    nothing
end

function perturbation_current!(current, covector, field, volumes, g)
    current_integral!(current,covector,field,g)
    normalize_current!(current.r,volumes.r,g,Val(1))
    normalize_current!(current.z,volumes.z,g,Val(2))
    normalize_current!(current.φ,volumes.φ,g,Val(3))
    nothing
end

@inline function electron_pressure_gradient(cached,g,i,j,k)
    p = cached.primitives[8]
    l,r = L5MHD.cell_neighbors(g,i,j,k,1)
    y,z = L5MHD.cell_neighbors(g,i,j,k,2)
    a,b = L5MHD.cell_neighbors(g,i,j,k,3)
    dz = g.periodic_z ? 2g.dz : max(1,z[2]-y[2])*g.dz
    (γ_minus_one*(p[r...]-p[l...])/(max(1,r[1]-l[1])*g.dr),
     γ_minus_one*(p[z...]-p[y...])/dz,
     γ_minus_one*(p[b...]-p[a...])/(2g.r[i]*g.dφ))
end

@inline function electric_nonideal(q,current,background,pressure_gradient,p)
    inverse_charge_density = p.transport.fuel.effective_mass_kg/(e_charge*q.ρ)
    b = biot_add(q.b,background)
    hall = biot_scale(p.hall*inverse_charge_density,cross_cyl(current,b))
    pressure = biot_scale(-p.electron_pressure*inverse_charge_density,pressure_gradient)
    hall,pressure
end
