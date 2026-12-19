@inline has_axis_3d(g) = iszero(g.rf[1]) && g.cells[3] >= 3
@inline near_axis(g,i) = i == 1 && has_axis_3d(g)
@inline arc_average(g) = sin(g.dφ/2)/(g.dφ/2)

# The zero-area radial face has no magnetic observation. Radial weights
# are the same area fractions as in the cell's diagonal magnetic Hodge.
# Undo angular averaging for a regular Cartesian transverse point trace.
# Use the same reconstruction on both sides of an axis-adjacent interface.
# The face-dual magnetic inventory is unchanged.
@inline function cell_field_3d(f,g,i,j,k)
    has_axis_3d(g) || return L5MHD.cell_field(f,g,i,j,k)
    kp = next_periodic(k,g.cells[3])
    rl = L5MHD.radial_field(f,g,i,j,k)
    rr = L5MHD.radial_field(f,g,i+1,j,k)
    br = (g.rf[i]*rl+g.rf[i+1]*rr)/(2g.r[i]*arc_average(g))
    bz = (L5MHD.axial_field(f,g,i,j,k)+L5MHD.axial_field(f,g,i,j+1,k))/2
    bφ = (L5MHD.azimuthal_field(f,g,i,j,k)+L5MHD.azimuthal_field(f,g,i,j,kp))/(2cos(g.dφ/2))
    br,bz,bφ
end

@inline function primitive_3d(s,g,i,j,k,mode)
    q = L5MHD.primitive_at(s,g,i,j,k,mode)
    has_axis_3d(g) ? L5MHD.Primitive(q.ρ,q.v,cell_field_3d(s.field,g,i,j,k),q.ee,q.ei) : q
end

function cache_3d!(cache,s,g,mode=Val(false))
    @inbounds for index in CartesianIndices(g.cells)
        values = L5MHD.primitive_values(primitive_3d(s,g,Tuple(index)...,mode))
        for j in 1:9
            cache[j][index] = values[j]
        end
    end
    L5MHD.PrimitiveView(s.field,s.mass,cache)
end

@inline function rotate_local(a,δ)
    s,c = sincos(δ)
    (c*a[1]-s*a[3],a[2],s*a[1]+c*a[3])
end

@inline function rotate_primitive(q,δ)
    L5MHD.Primitive(q.ρ,rotate_local(q.v,δ),rotate_local(q.b,δ),q.ee,q.ei)
end

@inline function radial_trace(q,g)
    v = L5MHD.replace_component(q.v,arc_average(g)*q.v[1],1)
    L5MHD.Primitive(q.ρ,v,q.b,q.ee,q.ei)
end

# The two states of each face use the same basis and the same face-normal
# magnetic flux. Limit the axis stencil to cell averages, with a common
# Rusanov mass flux for the total and electron-fraction densities.
@inline function ideal_face_3d(s,g,p,i,j,k,direction::Val{1})
    has_axis_3d(g) && i == 2 && i <= g.cells[1] || return L5MHD.ideal_face(s,g,p,i,j,k,direction)
    l = L5MHD.primitive_at(s,g,1,j,k)
    r = L5MHD.primitive_at(s,g,2,j,k)
    L5MHD.rusanov_flux(radial_trace(l,g),radial_trace(r,g),L5MHD.radial_field(s.field,g,i,j,k),
        g.rf[i],1,p,L5MHD.electron_fraction(l),L5MHD.electron_fraction(r))
end

@inline function ideal_face_3d(s,g,p,i,j,k,direction::Val{2})
    nz = g.cells[2]
    if !near_axis(g,i) || (!g.periodic_z && (j == 1 || j == nz+1))
        return L5MHD.ideal_face(s,g,p,i,j,k,direction)
    end
    jm,jp = L5MHD.axial_neighbors(j,nz,g.periodic_z)
    l = L5MHD.primitive_at(s,g,i,jm,k)
    r = L5MHD.primitive_at(s,g,i,jp,k)
    L5MHD.rusanov_flux(l,r,L5MHD.axial_field(s.field,g,i,j,k),g.r[i],2,p,
        L5MHD.electron_fraction(l),L5MHD.electron_fraction(r))
end

@inline function ideal_face_3d(s,g,p,i,j,k,direction::Val{3})
    near_axis(g,i) || return L5MHD.ideal_face(s,g,p,i,j,k,direction)
    km = prev_periodic(k,g.cells[3])
    l = rotate_primitive(L5MHD.primitive_at(s,g,i,j,km),-g.dφ/2)
    r = rotate_primitive(L5MHD.primitive_at(s,g,i,j,k),g.dφ/2)
    L5MHD.rusanov_flux(l,r,L5MHD.azimuthal_field(s.field,g,i,j,k),g.r[i],3,p,
        L5MHD.electron_fraction(l),L5MHD.electron_fraction(r))
end

function ideal_faces_3d!(w,s,g,p)
    for direction in (Val(1),Val(2),Val(3))
        ideal_face_direction_3d!(w,s,g,p,direction)
    end
    nothing
end

function ideal_face_direction_3d!(w,s,g,p,direction::Val{D}) where {D}
    D == 3 && g.cells[3] == 1 && return nothing
    @inbounds for index in CartesianIndices(face_arrays(w.speed)[D])
        i,j,k = Tuple(index)
        flux,speed = ideal_face_3d(s,g,p,i,j,k,direction)
        L5MHD.write_face!(w,D,i,j,k,flux,L5MHD.face_area(g,i,direction),speed)
    end
    nothing
end

@inline function axis_voltage(s,g,j)
    voltage = zero(eltype(s.mass))
    @inbounds for k in 1:g.cells[3]
        voltage += L5MHD.electric_component(s,g,2,1,j,k)
    end
    g.dz*voltage/g.cells[3]
end

@inline ideal_edge_3d(s,a,g,i,j,k,direction) = L5MHD.ideal_edge(s,a,g,i,j,k,direction)

@inline function ideal_edge_3d(s,a,g,i,j,k,direction::Val{2})
    nr,_,nφ = g.cells
    if !has_axis_3d(g) || i != 2 || i == nr+1
        return L5MHD.ideal_edge(s,a,g,i,j,k,direction)
    end
    km = prev_periodic(k,nφ)
    δ = g.dφ/2
    a0 = rotate_primitive(L5MHD.primitive_at(s,g,1,j,km),-δ)
    a1 = rotate_primitive(L5MHD.primitive_at(s,g,1,j,k),δ)
    b0 = rotate_primitive(L5MHD.primitive_at(s,g,2,j,km),-δ)
    b1 = rotate_primitive(L5MHD.primitive_at(s,g,2,j,k),δ)
    centered = sum(q -> L5MHD.ideal_electric(q)[2],(a0,a1,b0,b1))/4
    radial_jump = (b0.b[3]+b1.b[3]-a0.b[3]-a1.b[3])/2
    azimuthal_jump = (a1.b[1]+b1.b[1]-a0.b[1]-b0.b[1])/2
    g.dz*(centered + (a.r[i,j,k]+a.r[i,j,km])*radial_jump/4 -
        (a.φ[1,j,k]+a.φ[2,j,k])*azimuthal_jump/4)
end

function ideal_edges_3d!(w,s,g)
    for direction in (Val(1),Val(2),Val(3))
        ideal_edge_direction_3d!(w,s,g,direction)
    end
    if has_axis_3d(g)
        @inbounds for j in 1:g.cells[2]
            voltage = axis_voltage(s,g,j)
            for k in 1:g.cells[3]
                w.emf.z[1,j,k] = voltage
            end
        end
    end
    nothing
end

function ideal_edge_direction_3d!(w,s,g,direction::Val{D}) where {D}
    out = edge_arrays(w.emf)[D]
    @inbounds for index in CartesianIndices(out)
        out[index] = ideal_edge_3d(s,w.speed,g,Tuple(index)...,direction)
    end
    nothing
end

@inline function radial_geometry_3d(w,cached,g,i,j,k)
    near_axis(g,i) || return L5MHD.hyperbolic_radial_source(cached,g,i,j,k)
    kp = next_periodic(k,g.cells[3])
    f,L = w.flux[2],w.flux[4]
    δ = g.dφ/2
    # Project transverse momentum fluxes from the two meridians to the
    # wedge-center frame. Angular momentum itself still uses one shared flux.
    correction = (1-arc_average(g))*(f.r[i+1,j,k]-f.r[i,j,k]) +
        (1-cos(δ))*(f.φ[i,j,kp]-f.φ[i,j,k]) +
        sin(δ)*(L.φ[i,j,kp]+L.φ[i,j,k])/g.r[i]
    correction/g.volume[i]
end

# Poynting uses the unaveraged face-flux degrees of freedom of the magnetic
# Hodge, not the reconstructed point field. At the axis the Br contribution
# is absent. The outer radii and the two axial traces retain their half
# dual widths, as in magnetic_energy_density and magnetic_covector!.
@inline poynting_face_3d(f,e,g,i,j,k,direction) = L5MHD.poynting_face(f,e,g,i,j,k,direction)

@inline function poynting_face_3d(f,e,g,i,j,k,direction::Val{2})
    near_axis(g,i) || return L5MHD.poynting_face(f,e,g,i,j,k,direction)
    kp = next_periodic(k,g.cells[3])
    l,r = L5MHD.axial_neighbors(j,g.cells[2],g.periodic_z)
    bφ0 = L5MHD.azimuthal_field(f,g,i,l,k)+L5MHD.azimuthal_field(f,g,i,r,k)
    bφ1 = L5MHD.azimuthal_field(f,g,i,l,kp)+L5MHD.azimuthal_field(f,g,i,r,kp)
    br = L5MHD.radial_field(f,g,2,l,k)+L5MHD.radial_field(f,g,2,r,k)
    (g.r[i]*g.dφ*(e.r[i,j,k]*bφ0+e.r[i,j,kp]*bφ1)-g.dr*e.φ[2,j,k]*br)/(4μ₀)
end

@inline function poynting_face_3d(f,e,g,i,j,k,direction::Val{3})
    near_axis(g,i) || return L5MHD.poynting_face(f,e,g,i,j,k,direction)
    km = prev_periodic(k,g.cells[3])
    br = L5MHD.radial_field(f,g,2,j,km)+L5MHD.radial_field(f,g,2,j,k)
    bz0 = L5MHD.axial_field(f,g,i,j,km)+L5MHD.axial_field(f,g,i,j,k)
    bz1 = L5MHD.axial_field(f,g,i,j+1,km)+L5MHD.axial_field(f,g,i,j+1,k)
    (g.dr*e.z[2,j,k]*br-g.dz*(e.r[i,j,k]*bz0+e.r[i,j+1,k]*bz1))/(4μ₀)
end

function poynting_faces_3d!(out,f,e,g)
    poynting_direction_3d!(out.r,f,e,g,Val(1))
    poynting_direction_3d!(out.z,f,e,g,Val(2))
    poynting_direction_3d!(out.φ,f,e,g,Val(3))
    nothing
end

function poynting_direction_3d!(out,f,e,g,direction)
    @inbounds for index in CartesianIndices(out)
        out[index] = poynting_face_3d(f,e,g,Tuple(index)...,direction)
    end
    nothing
end
