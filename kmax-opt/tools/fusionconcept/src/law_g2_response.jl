"""Compute all basis field, induced-field and reciprocal magnetic-energy coefficients.

Each coefficient uses the existing free-space finite-wire Green kernels; the
inductance matrix is assembled from the same regularized energy kernel.  No
external inductance, plasma mutual coupling or conductive structure is implied.
"""
function surface_source_response(d::AbstractSurfaceDesign,mesh::SimplexMeshGeometry;
                                 meridian_subdivisions::Integer,azimuth_segments::Integer)
    rings=surface_source_rings(d;meridian_subdivisions,azimuth_segments)
    m=surface_mode_count(d);nc=length(mesh.cell_measures)
    B=zeros(3,nc,m);E=zeros(3,nc,m);flux=zeros(length(mesh.face_owner),m)
    points=Vector{Vector{Float64}}(); elements=Vector{Vector{Float64}}();weights=Vector{Vector{Float64}}()
    for ring in rings
        field=magnetoquasistatic_field(mesh,ring.segments,1.;coil_current_rate=1.,wire_radius=d.wire_radius)
        for j in 1:m
            B[:,:,j] .+= ring.weights[j].*field.coil_magnetic_field_per_amp
            E[:,:,j] .+= ring.weights[j].*field.coil_inductive_electric_field
            flux[:,j] .+= ring.weights[j].*field.magnetic_face_flux_Wb
        end
        wire=em_segments(ring.segments)
        for s in axes(wire,2), (xi,w) in zip(LAW_EM_GAUSS_T,LAW_EM_GAUSS_W)
            x0=wire[1:3,s];dl=wire[4:6,s]-x0
            push!(points,x0.+xi.*dl);push!(elements,w.*dl);push!(weights,ring.weights)
        end
    end
    L=zeros(m,m)
    for i in eachindex(points), j in eachindex(points)
        K,_=em_field_energy_kernel(points[i].-points[j],d.wire_radius,d.wire_radius,LAW_EM_MU0)
        value=dot(elements[i],K*elements[j]);L .+= value.*(weights[i]*transpose(weights[j]))
    end
    all(isfinite,L) && all(isfinite,B) && all(isfinite,E) || throw(ArgumentError("nonfinite source response"))
    (field_per_A=B,inductive_field_per_A_s=E,face_flux_per_A=flux,inductance_H=L,
     rings=rings,assumptions="piecewise-linear surface potential; finite-core free-space kernels; fixed geometry; unresolved error unknown")
end
revolved_surface_response(d::RevolvedSurfaceDesign,mesh::SimplexMeshGeometry;kwargs...)=
    surface_source_response(d,mesh;kwargs...)

"""Derive a conforming tetrahedral box discretization from physical bounds."""
