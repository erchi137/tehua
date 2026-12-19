"""Low-frequency electromagnetic and RL-circuit kernels for the common residual.

The vector potential is computed from the magnetostatic Green function of
oriented finite wire segments and cell-current sources. Its edge
line integrals define face fluxes through the actual tetrahedral connectivity;
the cell-centered magnetic vector is reconstructed from those fluxes. This
discrete curl enforces finite-volume div(B)=0 to roundoff. The plasma current
uses one centroid per cell and an equivalent-sphere core radius. A periodic
material seam can request a symmetric finite sum of translated source images.
Displacement current, radiation, skin-depth resolution, and finite external
magnetic boundaries are omitted.
"""

const LAW_EM_MU0 = SI_VACUUM_PERMEABILITY_H_M
const LAW_EM_GAUSS_T = (0.06943184420297371, 0.33000947820757187,
                        0.6699905217924281, 0.9305681557970262)
const LAW_EM_GAUSS_W = (0.1739274225687269, 0.3260725774312731,
                        0.3260725774312731, 0.1739274225687269)

"""Sample the finite-core Biot–Savart field and potential of any closed paths.

The line integrals are analytic along each segment. The piecewise-linear path
converges to the declared curve as its sampling is refined. The same softened
Green function is used by the simplex field and circuit operators.
"""
function curve_coil_field(points::AbstractMatrix, coils; mu0::Real=LAW_EM_MU0)
    size(points,1)==3 && all(isfinite,points) || throw(ArgumentError("field points must be finite 3D coordinates"))
    isfinite(mu0) && mu0>0 || throw(ArgumentError("mu0 must be finite and positive"))
    A=zeros(3,size(points,2)); B=similar(A); fill!(B,0)
    for coil in coils
        X=coil.vertices_m; factor=mu0*coil.current_A/(4π); core=coil.radius_m
        for i in axes(X,2)
            next=mod1(i+1,size(X,2))
            origin=(X[1,i],X[2,i],X[3,i])
            delta=(X[1,next],X[2,next],X[3,next]).-origin
            ell=norm(delta)
            direction=delta./ell
            for j in axes(points,2)
                x,y,z=(points[1,j],points[2,j],points[3,j]).-origin
                a,b,c=direction
                transverse=(b*z-c*y,c*x-a*z,a*y-b*x)
                t0=dot(direction,(x,y,z))
                t1=t0-ell
                ρ=hypot(norm(transverse),core)
                R0,R1=hypot(t0,ρ),hypot(t1,ρ)
                ratio=ell/(R0+R1)
                line=ratio<0.5 ? 2atanh(ratio) : asinh(t0/ρ)-asinh(t1/ρ)
                curl=_coil_segment_curl(t0,t1,ρ^2,R0,R1,ell)
                for k in 1:3
                    A[k,j]+=factor*line*direction[k]
                    B[k,j]+=factor*curl*transverse[k]
                end
            end
        end
    end
    (vector_potential_T_m=A, magnetic_field_T=B)
end

_coil_segment_curl(t0,t1,rho2,R0,R1,ell)=t0*t1<=0 ? (t0/R0-t1/R1)/rho2 :
    ell*(R0+R1)/(R0*R1*(R0*R1+t0*t1+rho2))

function prepare_coil_point_field(coils)
    segments=map(coils) do coil
        X=coil.vertices_m
        map(axes(X,2)) do i
            origin=Tuple(X[:,i])
            delta=X[:,mod1(i+1,size(X,2))]-X[:,i]
            length_m=norm(delta)
            (;origin,axis=Tuple(delta/length_m),length_m,
                radius2=coil.radius_m^2,factor=LAW_EM_MU0*coil.current_A/(4π))
        end
    end
    reduce(vcat,segments)
end

function coil_point_magnetic_field(segments,point)
    Bx=By=Bz=0.0
    @inbounds for segment in segments
        x,y,z=segment.origin
        a,b,c=segment.axis
        rx,ry,rz=point[1]-x,point[2]-y,point[3]-z
        tx,ty,tz=b*rz-c*ry,c*rx-a*rz,a*ry-b*rx
        t0=a*rx+b*ry+c*rz
        t1=t0-segment.length_m
        rho2=tx^2+ty^2+tz^2+segment.radius2
        R0,R1=sqrt(t0^2+rho2),sqrt(t1^2+rho2)
        factor=segment.factor*_coil_segment_curl(t0,t1,rho2,R0,R1,segment.length_m)
        Bx+=factor*tx
        By+=factor*ty
        Bz+=factor*tz
    end
    [Bx,By,Bz]
end

curve_coil_field(points::AbstractMatrix, coil::CurveCoil; kwargs...) = curve_coil_field(points,(coil,);kwargs...)

function _em_periodic_offsets(periodic_shifts, image_layers::Integer)
    image_layers >= 0 || throw(ArgumentError("periodic image layers must be nonnegative"))
    shifts = periodic_shifts === nothing ? Any[] : collect(periodic_shifts)
    # `image_layers == 0` is an explicit free-space electromagnetic boundary.
    # A mesh may still use periodic material/transport faces; that topology does
    # not silently force the field Green function to use periodic source images.
    (isempty(shifts) || image_layers == 0) && return ([zeros(Float64, 3)], 0)
    image_layers > 0 || throw(ArgumentError("periodic field sources require at least one image layer"))
    unique_shifts = Vector{Vector{Float64}}()
    for raw in shifts
        shift = Float64.(vec(raw))
        length(shift) == 3 && all(isfinite, shift) ||
            throw(DimensionMismatch("periodic electromagnetic image shifts must be finite 3-D vectors"))
        norm(shift) > 0 || throw(ArgumentError("periodic electromagnetic image shift cannot be zero"))
        first_nonzero = findfirst(x -> abs(x) > 64eps(maximum(abs, shift)), shift)
        first_nonzero === nothing && throw(ArgumentError("periodic electromagnetic image shift cannot be zero"))
        shift[first_nonzero] < 0 && (shift .*= -1)
        any(norm(shift .- prior) <= 1e-8 * max(norm(shift), norm(prior)) for prior in unique_shifts) ||
            push!(unique_shifts, shift)
    end
    length(unique_shifts) == 1 ||
        throw(ArgumentError("the low-order periodic Green kernel supports one independent translation direction"))
    shift = only(unique_shifts)
    ([Float64(k) .* shift for k in -image_layers:image_layers], Int(image_layers))
end

function _em_vector_field(value, ncell::Int, label::AbstractString)
    size(value) == (3, ncell) || throw(DimensionMismatch("$label must have size (3, $ncell)"))
    field = Matrix{Float64}(value)
    _em_require_finite(label, field)
    field
end

"""Guard the fixed-geometry sheet response against changed physical inputs."""
function phase07_sheet_runtime_response(mesh::SimplexMeshGeometry, segments,
                                         radius::Real, image_layers::Integer, metadata)
    info=get(metadata,"phase07_sheet_source",nothing)
    info===nothing && return nothing
    rows(x)=permutedims(reduce(hcat,[Float64.(r) for r in x]))
    expected_coords=rows(info["coordinates"])
    expected_cells=round.(Int,rows(info["connectivity"]))
    expected_segments=rows(info["segments"])
    valid=size(mesh.coordinates)==size(expected_coords) &&
          maximum(abs,mesh.coordinates.-expected_coords;init=0.0)<=1e-12 &&
          mesh.cells==expected_cells && size(segments)==size(expected_segments) &&
          maximum(abs,segments.-expected_segments;init=0.0)<=1e-12 &&
          abs(Float64(radius)-Float64(info["wire_radius_m"]))<=1e-12 && image_layers==0
    valid || throw(SemanticAssemblyError("not_computable","phase07_sheet_source",
        "not_computable: sheet source geometry, connectivity, segment source, core or free-space boundary changed",
        Dict{String,Any}("closure"=>"symmetric_eight_loop_v1","condition"=>"fixed declared geometry and source")))
    (edge=Float64.(info["edge_A_per_amp"]),center=rows(info["center_A_per_amp"]),
     energy=rows(info["energy_A_per_amp"]))
end

function _em_coil_potential_per_amp(mesh::SimplexMeshGeometry,
                                    wire::AbstractMatrix{<:Real}, wire_radius::Real,
                                    mu0::Real;
                                    periodic_shifts=Vector{Vector{Float64}}(),
                                    image_layers::Integer=0)
    _em_validate_closed_wire(wire)
    offsets, _ = _em_periodic_offsets(periodic_shifts, image_layers)
    em_coil_potential_at_points(mesh.cell_centers, wire, wire_radius, mu0, offsets)
end

function em_coil_potential_at_points(points::AbstractMatrix{<:Real},
                                     wire::AbstractMatrix{<:Real},
                                     wire_radius::Real, mu0::Real,
                                     periodic_offsets)
    size(points, 1) == 3 || throw(DimensionMismatch("potential sample points must be 3-D"))
    A = zeros(Float64, 3, size(points, 2))
    prefactor = Float64(mu0) / (4π)
    radius = Float64(wire_radius)
    for p in axes(points, 2)
        x = view(points, :, p)
        for shift in periodic_offsets, s in axes(wire, 2)
            x0 = view(wire, 1:3, s) .+ shift; dl = view(wire, 4:6, s) .- view(wire, 1:3, s)
            for (ξ, w) in zip(LAW_EM_GAUSS_T, LAW_EM_GAUSS_W)
                r = x .- (x0 .+ ξ .* dl)
                A[:, p] .+= (prefactor * w) .* dl ./ sqrt(dot(r, r) + radius^2)
            end
        end
    end
    A
end

function _em_plasma_potential_at_points(points::AbstractMatrix{<:Real},
                                        mesh::SimplexMeshGeometry,
                                        current_density::AbstractMatrix{<:Real},
                                        mu0::Real,
                                        periodic_offsets)
    size(points, 1) == 3 || throw(DimensionMismatch("potential sample points must be 3-D"))
    J = _em_vector_field(current_density, length(mesh.cell_measures), "plasma current density")
    A = zeros(Float64, 3, size(points, 2))
    prefactor = Float64(mu0) / (4π)
    source_core = em_plasma_source_core_radius(mesh)
    for p in axes(points, 2), c in eachindex(mesh.cell_measures), shift in periodic_offsets
        j = view(J, :, c)
        all(iszero, j) && continue
        r = view(points, :, p) .- (view(mesh.cell_centers, :, c) .+ shift)
        A[:, p] .+= prefactor .* (j .* mesh.cell_measures[c]) ./
                    sqrt(dot(r, r) + source_core^2)
    end
    A
end

"""One reciprocal regularization radius for every plasma-current source.

The geometric-mean cell volume makes the centroid Green matrix symmetric for
arbitrary positive cell measures. For equal-volume meshes this is exactly the
previous equivalent-sphere radius. A source-specific radius would make the
pair kernel non-reciprocal whenever cell volumes differ, invalidating the
Green-source energy and its independent backward-Euler remainder.
"""
function em_plasma_source_core_radius(mesh::SimplexMeshGeometry)
    volumes = Float64.(mesh.cell_measures)
    !isempty(volumes) && all(isfinite, volumes) && all(>(0.0), volumes) ||
        throw(ArgumentError("plasma Green source core requires finite positive cell measures"))
    if all(==(first(volumes)), volumes)
        return 0.5 * cbrt(3 * first(volumes) / (4π))
    end
    geometric_mean_volume = exp(sum(log, volumes) / length(volumes))
    0.5 * cbrt(3 * geometric_mean_volume / (4π))
end

"""Mutual energy kernel of two softened Green vector-potential sources.

This is the all-space inner product of the analytic curls of
`1/sqrt(|x-x_i|^2+a_i^2)` and `1/sqrt(|x-x_j|^2+a_j^2)`, divided by μ₀.
The one-dimensional Feynman-parameter integral is evaluated using
Gauss-Chebyshev quadrature of the second kind. It is reciprocal, finite for
positive cores, and supplies both magnetic source energy and inductive EMF.
"""
function em_field_energy_kernel(d::AbstractVector{<:Real}, ai::Real, aj::Real,
                                 mu0::Real=LAW_EM_MU0;
                                 d_dot=zeros(3), ai_dot::Real=0.0,
                                 aj_dot::Real=0.0, quadrature_order::Int=48)
    r=Float64.(vec(d)); rd=Float64.(vec(d_dot))
    length(r)==length(rd)==3 || throw(DimensionMismatch("energy-kernel separation must be 3-D"))
    a,b,ad,bd=Float64.((ai,aj,ai_dot,aj_dot))
    all(isfinite,(a,b,ad,bd)) && a>0 && b>0 ||
        throw(ArgumentError("field-energy core radii must be finite and positive"))
    quadrature_order>0 || throw(ArgumentError("energy quadrature order must be positive"))
    r2=dot(r,r); rrd=dot(r,rd)
    A=0.0; B=0.0; Ad=0.0; Bd=0.0
    for k in 1:quadrature_order
        theta=k*π/(quadrature_order+1)
        u=(1+cos(theta))/2
        t=u*(1-u)
        weight=π/(4*(quadrature_order+1))*sin(theta)^2
        m2=u*a*a+(1-u)*b*b+t*r2
        m=sqrt(m2)
        md=(u*a*ad+(1-u)*b*bd+t*rrd)/m
        A+=weight/m; B+=weight*t/(m^3)
        Ad-=weight*md/(m^2); Bd-=3*weight*t*md/(m^4)
    end
    A*=2π; B*=2π; Ad*=2π; Bd*=2π
    factor=Float64(mu0)/(16π^2)
    ident=Matrix{Float64}(I,3,3)
    kernel=factor.*((2A-B*r2).*ident .+ B.*(r*transpose(r)))
    rate=factor.*((2Ad-Bd*r2-2B*rrd).*ident .+
                  Bd.*(r*transpose(r)) .+ B.*(rd*transpose(r)+r*transpose(rd)))
    kernel,rate
end

"Apply the variational all-space self-field energy kernel to cell currents."
function _law_cached_green_kernel!(builder::Function,
                                   plan::Union{Nothing,LawExecutionPlan}, key)
    plan === nothing && return builder()
    if haskey(plan.green_kernel_cache, key)
        plan.stats["green_kernel_hits"] += 1
        return plan.green_kernel_cache[key]
    end
    started = time_ns()
    kernel = builder()
    plan.stats["green_kernel_seconds"] += (time_ns() - started) / 1e9
    plan.stats["green_kernel_builds"] += 1
    plan.stats["green_kernel_bytes"] += Base.summarysize(kernel)
    # Keep only a small geometry working set; a changed mesh naturally misses
    # because its rebuilt SimplexMeshGeometry has a different identity.
    if length(plan.green_kernel_cache) >= 8
        empty!(plan.green_kernel_cache)
    end
    plan.green_kernel_cache[key] = kernel
    kernel
end

function _em_plasma_energy_potential(mesh::SimplexMeshGeometry,
                                     current_density::AbstractMatrix{<:Real},
                                     mu0::Real, periodic_offsets;
                                     execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    nc=length(mesh.cell_measures)
    J=_em_vector_field(current_density,nc,"plasma current density")
    core=em_plasma_source_core_radius(mesh)
    shifts=Tuple(Tuple(Float64.(shift)) for shift in periodic_offsets)
    key=(:plasma_green_energy,objectid(mesh),Float64(mu0),shifts,core)
    kernels=_law_cached_green_kernel!(execution_plan,key) do
        result=Array{Float64}(undef,3,3,nc,nc)
        for i in 1:nc, j in 1:nc
            value=zeros(Float64,3,3)
            for shift in periodic_offsets
                d=view(mesh.cell_centers,:,i).-view(mesh.cell_centers,:,j).-shift
                K,_=em_field_energy_kernel(d,core,core,mu0)
                value .+= K
            end
            result[:,:,i,j] .= value
        end
        result
    end
    A=zeros(Float64,3,nc)
    for i in 1:nc, j in 1:nc
        A[:,i] .+= view(kernels,:,:,i,j) * view(J,:,j) .* mesh.cell_measures[j]
    end
    A
end

"Reciprocal coil/cell coupling from the same analytic all-space field inner product."
function em_coil_energy_potential_per_amp(mesh::SimplexMeshGeometry,
                                          wire::AbstractMatrix{<:Real},
                                          wire_radius::Real,mu0::Real,
                                          periodic_offsets;
                                          execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    _em_validate_closed_wire(wire)
    nc=length(mesh.cell_measures); A=zeros(Float64,3,nc)
    core=em_plasma_source_core_radius(mesh)
    shifts=Tuple(Tuple(Float64.(shift)) for shift in periodic_offsets)
    wire_signature=Tuple(vec(Float64.(wire)))
    key=(:coil_green_energy,objectid(mesh),wire_signature,Float64(wire_radius),
         Float64(mu0),shifts,core)
    cached=_law_cached_green_kernel!(execution_plan,key) do
        result=zeros(Float64,3,nc)
        for i in 1:nc, shift in periodic_offsets, s in axes(wire,2)
            x0=view(wire,1:3,s).+shift
            dl=view(wire,4:6,s).-view(wire,1:3,s)
            for (ξ,w) in zip(LAW_EM_GAUSS_T,LAW_EM_GAUSS_W)
                d=view(mesh.cell_centers,:,i).-(x0.+ξ.*dl)
                K,_=em_field_energy_kernel(d,core,wire_radius,mu0)
                result[:,i] .+= w.*(K*dl)
            end
        end
        result
    end
    cached
end

"""Return the finite-core free-space self-inductance of one closed wire path.

The quadrature reuses the same softened reciprocal Green kernel and Gauss rule
as coil/plasma coupling. `segments` uses the common 3×(2N) endpoint layout.
This value is a geometric contribution only; circuit resistance and any
unresolved external inductance remain explicit candidate inputs.
"""
function em_coil_self_inductance(segments::AbstractMatrix{<:Real}, wire_radius::Real;
                                 mu0::Real=LAW_EM_MU0)
    wire = em_segments(segments)
    _em_validate_closed_wire(wire)
    radius, permeability = Float64(wire_radius), Float64(mu0)
    all(isfinite, (radius, permeability)) && radius > 0 && permeability > 0 ||
        throw(ArgumentError("wire radius and mu0 must be finite and positive"))
    points = Vector{Vector{Float64}}()
    current_elements = Vector{Vector{Float64}}()
    for segment in axes(wire, 2)
        x0 = view(wire, 1:3, segment)
        dl = view(wire, 4:6, segment) .- x0
        for (ξ, weight) in zip(LAW_EM_GAUSS_T, LAW_EM_GAUSS_W)
            push!(points, Float64.(x0 .+ ξ .* dl))
            push!(current_elements, Float64.(weight .* dl))
        end
    end
    inductance = 0.0
    for i in eachindex(points), j in eachindex(points)
        kernel, _ = em_field_energy_kernel(points[i] .- points[j], radius,
                                             radius, permeability)
        inductance += dot(current_elements[i], kernel * current_elements[j])
    end
    isfinite(inductance) && inductance > 0 ||
        throw(ArgumentError("wire geometry produced a nonpositive Green self-inductance"))
    inductance
end

"""Kinematics of a moving tetrahedral Green-source quadrature.

Vertex velocities are averaged to the source centroids. The oriented face
sweep gives the exact instantaneous cell-volume rate. The shared reciprocal
core follows the geometric mean of the positive cell measures.
"""
function _em_source_geometry_rates(mesh::SimplexMeshGeometry,
                                   vertex_velocity::AbstractMatrix{<:Real})
    W = Matrix{Float64}(vertex_velocity)
    size(W) == size(mesh.coordinates) || throw(DimensionMismatch(
        "Green-source vertex velocity must match mesh coordinates"))
    _em_require_finite("Green-source vertex velocity", W)
    nc = length(mesh.cell_measures)
    cell_velocity = zeros(Float64, 3, nc)
    for c in 1:nc
        cell_velocity[:, c] .= vec(sum(W[:, mesh.cells[:, c]]; dims=2)) ./ size(mesh.cells, 1)
    end
    volume_rate = zeros(Float64, nc)
    for f in eachindex(mesh.face_owner)
        vertices = mesh.face_vertices[:, f]
        wf = vec(sum(W[:, vertices]; dims=2)) ./ length(vertices)
        swept = dot(wf, mesh.face_area_vectors[:, f])
        a, b = mesh.face_owner[f], mesh.face_neighbor[f]
        volume_rate[a] += swept
        b == 0 || (volume_rate[b] -= swept)
    end
    core = em_plasma_source_core_radius(mesh)
    core_rate = core * sum(volume_rate ./ mesh.cell_measures) / (3 * nc)
    (cell_velocity=cell_velocity, volume_rate=volume_rate,
     core_radius=core, core_rate=core_rate)
end

"""Geometry contribution to the energy-dual Green-source induction.

The source velocity is attached to the declared mesh vertices. Both the
cell-volume rate and the changing smoothed-field energy kernel are included.
The external geometry work is independently differentiated from the same
all-space field-energy inner product; it is not a residual-balancing term.
"""
function em_plasma_geometry_terms(mesh::SimplexMeshGeometry,
                                  current_density::AbstractMatrix{<:Real},
                                  current_rate::AbstractMatrix{<:Real},
                                  vertex_velocity::AbstractMatrix{<:Real};
                                  mu0::Real=LAW_EM_MU0,
                                  periodic_offsets=[zeros(Float64,3)])
    nc=length(mesh.cell_measures)
    J=_em_vector_field(current_density,nc,"plasma current density")
    Jdot=_em_vector_field(current_rate,nc,"plasma current-density rate")
    g=_em_source_geometry_rates(mesh,vertex_velocity)
    V=mesh.cell_measures; W=g.cell_velocity
    q=J .* reshape(V,1,:)
    qdot=Jdot .* reshape(V,1,:) .+ J .* reshape(g.volume_rate,1,:)
    Egeometry=zeros(Float64,3,nc); kernel_rate=0.0
    for i in 1:nc, j in 1:nc, shift in periodic_offsets
        d=view(mesh.cell_centers,:,i).-view(mesh.cell_centers,:,j).-shift
        K,Kdot=em_field_energy_kernel(d,g.core_radius,g.core_radius,mu0;
            d_dot=view(W,:,i).-view(W,:,j), ai_dot=g.core_rate,aj_dot=g.core_rate)
        _,Kdot_source=em_field_energy_kernel(d,g.core_radius,g.core_radius,mu0;
            d_dot=-view(W,:,j),ai_dot=0.0,aj_dot=g.core_rate)
        Egeometry[:,i] .-= K*(view(J,:,j).*g.volume_rate[j]) .+ Kdot_source*view(q,:,j)
        kernel_rate += 0.5*dot(view(q,:,i),Kdot*view(q,:,j))
    end
    A=_em_plasma_energy_potential(mesh,J,mu0,periodic_offsets)
    Erate=-_em_plasma_energy_potential(mesh,Jdot,mu0,periodic_offsets)
    storage_rate=sum(qdot .* A)+kernel_rate
    geometry_power=storage_rate+sum(q .* (Erate .+ Egeometry))
    _em_require_finite("Green-source geometry electric field",Egeometry)
    all(isfinite,(storage_rate,geometry_power,kernel_rate)) || throw(ArgumentError(
        "nonfinite Green-source geometry work"))
    (geometry_electric_field=Egeometry,geometry_power_W=geometry_power,
     storage_rate_W=storage_rate,kernel_energy_rate_W=kernel_rate,
     cell_velocity=g.cell_velocity,volume_rate=g.volume_rate,
     core_radius=g.core_radius,core_rate=g.core_rate)
end

"""Energy-dual induction from rigid translation of the Green plasma source.

This uses the source-position derivative of the same all-space curl-field
inner product used for self-inductance. Without vertex velocities this entry
accepts only one uniform source velocity; the vertex-velocity entry handles
deformation, including volume and core-rate terms.
"""
function em_plasma_translation_inductive_field(mesh::SimplexMeshGeometry,
                                              current_density::AbstractMatrix{<:Real},
                                              cell_velocity::AbstractMatrix{<:Real};
                                              mu0::Real=LAW_EM_MU0,
                                              periodic_shifts=Vector{Vector{Float64}}(),
                                              image_layers::Integer=0)
    J = _em_vector_field(current_density, length(mesh.cell_measures), "plasma current density")
    W = _em_vector_field(cell_velocity, length(mesh.cell_measures), "plasma source translation velocity")
    μ = Float64(mu0)
    isfinite(μ) && μ > 0 || throw(ArgumentError("mu0 must be finite and positive"))
    wref = view(W, :, 1)
    velocity_scale = max(norm(wref), 1.0)
    maximum(abs.(W .- reshape(wref, 3, 1)); init=0.0) <= 1e-12 * velocity_scale ||
        throw(ArgumentError("Green-source geometry induction currently requires rigid translation with one cell velocity"))
    offsets, _ = _em_periodic_offsets(periodic_shifts, image_layers)
    vertex_velocity = repeat(reshape(Float64.(wref),3,1),1,size(mesh.coordinates,2))
    E = em_plasma_geometry_terms(mesh, J, zeros(size(J)), vertex_velocity;
        mu0=μ, periodic_offsets=offsets).geometry_electric_field
    _em_require_finite("plasma translation-inductive electric field", E)
    E
end

"""Apply the simplicial discrete curl of edge-integrated vector potential.

Each face flux is a signed sum of its oriented edge integrals. The incidence
identity (boundary of a boundary is zero) therefore gives zero finite-volume
magnetic divergence in every tetrahedral cell, up to roundoff. A least-squares
cell vector is reconstructed from the four face-normal fluxes for use in the
cell-centered momentum and Ohm operators.
"""
function em_curl_edge_potential(mesh::SimplexMeshGeometry,
                                 coil_edge_integral::AbstractVector{<:Real},
                                 plasma_edge_integral::AbstractVector{<:Real})
    ne, nf, nc = size(mesh.edge_vertices, 2), length(mesh.face_owner), length(mesh.cell_measures)
    length(coil_edge_integral) == length(plasma_edge_integral) == ne ||
        throw(DimensionMismatch("edge potential integrals must have one value per mesh edge"))
    edge_lookup = Dict(Tuple(sort!(Int.(view(mesh.edge_vertices, :, e)))) => e for e in 1:ne)
    coil_face_flux = zeros(Float64, nf)
    plasma_face_flux = zeros(Float64, nf)
    for f in 1:nf
        vertices = Int.(view(mesh.face_vertices, :, f))
        v1, v2, v3 = vertices
        triangle_normal = cross(view(mesh.coordinates, :, v2) .- view(mesh.coordinates, :, v1),
                                view(mesh.coordinates, :, v3) .- view(mesh.coordinates, :, v1))
        orientation = dot(triangle_normal, view(mesh.face_area_vectors, :, f)) >= 0 ? 1.0 : -1.0
        for (a, b) in ((v1, v2), (v2, v3), (v3, v1))
            key = (min(a, b), max(a, b))
            haskey(edge_lookup, key) || throw(ArgumentError("face $f references missing edge $key"))
            e = edge_lookup[key]
            direction = a < b ? 1.0 : -1.0
            coil_face_flux[f] += orientation * direction * coil_edge_integral[e]
            plasma_face_flux[f] += orientation * direction * plasma_edge_integral[e]
        end
    end

    function reconstruct_cell_field(face_flux)
        B = zeros(Float64, 3, nc)
        div = zeros(Float64, nc)
        for c in 1:nc
            faces = [f for f in 1:nf if mesh.face_owner[f] == c || mesh.face_neighbor[f] == c]
            length(faces) == 4 || throw(DimensionMismatch("3-D tetrahedral cell $c must have four faces"))
            normals = Matrix{Float64}(undef, 3, length(faces))
            local_flux = Vector{Float64}(undef, length(faces))
            for (k, f) in enumerate(faces)
                sign = mesh.face_owner[f] == c ? 1.0 : -1.0
                normals[:, k] .= sign .* view(mesh.face_area_vectors, :, f)
                local_flux[k] = sign * face_flux[f]
            end
            div[c] = sum(local_flux) / mesh.cell_measures[c]
            B[:, c] .= transpose(normals) \ local_flux
            defect = transpose(normals) * view(B, :, c) .- local_flux
            scale = max(maximum(abs, local_flux; init=0.0), floatmin(Float64))
            maximum(abs, defect; init=0.0) <= 1e-9 * scale ||
                throw(ArgumentError("edge curl is incompatible with tetrahedral face fluxes in cell $c"))
        end
        B, div
    end

    coil_field_per_amp, coil_divergence_per_amp = reconstruct_cell_field(coil_face_flux)
    plasma_field, plasma_divergence = reconstruct_cell_field(plasma_face_flux)
    (coil_field_per_amp=coil_field_per_amp, plasma_field=plasma_field,
     coil_face_flux_per_amp=coil_face_flux, plasma_face_flux=plasma_face_flux,
     coil_discrete_divergence_per_amp=coil_divergence_per_amp,
     plasma_discrete_divergence=plasma_divergence)
end

"""Reconstruct cell magnetic vectors from owner-oriented face fluxes.

The input face fluxes are a discrete 2-form. Their cell divergence is computed
from the signed finite-volume boundary sum; each tetrahedral cell vector is
then reconstructed from its four actual face-normal fluxes.
"""
function em_reconstruct_face_flux_field(mesh::SimplexMeshGeometry,
                                        face_flux_Wb::AbstractVector{<:Real})
    mesh.dimension == 3 || throw(ArgumentError("face-flux field reconstruction requires a 3-D tetrahedral mesh"))
    nf, nc = length(mesh.face_owner), length(mesh.cell_measures)
    flux = Float64.(vec(face_flux_Wb))
    length(flux) == nf || throw(DimensionMismatch("face magnetic flux needs $nf entries"))
    _em_require_finite("face magnetic flux", flux)
    B = zeros(Float64, 3, nc)
    divergence = zeros(Float64, nc)
    reconstruction_defect = zeros(Float64, nc)
    for c in 1:nc
        faces = [f for f in 1:nf if mesh.face_owner[f] == c || mesh.face_neighbor[f] == c]
        length(faces) == 4 || throw(DimensionMismatch("3-D tetrahedral cell $c must have four faces"))
        normals = Matrix{Float64}(undef, 3, 4)
        local_flux = Vector{Float64}(undef, 4)
        for (k, f) in enumerate(faces)
            sign = mesh.face_owner[f] == c ? 1.0 : -1.0
            normals[:, k] .= sign .* view(mesh.face_area_vectors, :, f)
            local_flux[k] = sign * flux[f]
        end
        divergence[c] = sum(local_flux) / mesh.cell_measures[c]
        B[:, c] .= transpose(normals) \ local_flux
        reconstruction_defect[c] = maximum(abs, transpose(normals) * view(B, :, c) .- local_flux; init=0.0)
    end
    all(isfinite, B) && all(isfinite, divergence) && all(isfinite, reconstruction_defect) ||
        throw(ArgumentError("face-flux field reconstruction produced nonfinite values"))
    (magnetic_field_T=B, discrete_divergence_T_m=divergence,
     face_flux_Wb=flux, reconstruction_defect_Wb=reconstruction_defect)
end

"""Faraday rate for face fluxes from one shared cell electric field.

Cell E is averaged over the cells incident to each actual mesh edge, integrated
along the canonically oriented edge, and curled around each oriented triangle.
Thus the face-flux rate is an exact discrete curl and its cell divergence
vanishes by boundary-of-boundary incidence.
"""
function em_faraday_face_flux_rate(mesh::SimplexMeshGeometry,
                                   electric_field_V_m::AbstractMatrix{<:Real})
    mesh.dimension == 3 || throw(ArgumentError("Faraday face-flux evolution requires a 3-D tetrahedral mesh"))
    E = _em_vector_field(electric_field_V_m, length(mesh.cell_measures), "Faraday electric field")
    ne, nf = size(mesh.edge_vertices, 2), length(mesh.face_owner)
    edge_emf = zeros(Float64, ne)
    for e in 1:ne
        cells = mesh.edge_cells[e]
        isempty(cells) && throw(ArgumentError("mesh edge $e has no incident cells"))
        edge_E = vec(sum(E[:, cells]; dims=2)) ./ length(cells)
        edge_emf[e] = dot(edge_E, view(mesh.edge_vectors, :, e))
    end
    edge_lookup = Dict(Tuple(sort!(Int.(view(mesh.edge_vertices, :, e)))) => e for e in 1:ne)
    face_rate = zeros(Float64, nf)
    for f in 1:nf
        vertices = Int.(view(mesh.face_vertices, :, f))
        v1, v2, v3 = vertices
        triangle_normal = cross(view(mesh.coordinates, :, v2) .- view(mesh.coordinates, :, v1),
                                view(mesh.coordinates, :, v3) .- view(mesh.coordinates, :, v1))
        orientation = dot(triangle_normal, view(mesh.face_area_vectors, :, f)) >= 0 ? 1.0 : -1.0
        circulation = 0.0
        for (a, b) in ((v1, v2), (v2, v3), (v3, v1))
            key = (min(a, b), max(a, b))
            e = get(edge_lookup, key, 0)
            e != 0 || throw(ArgumentError("face $f references missing edge $key"))
            direction = a < b ? 1.0 : -1.0
            circulation += orientation * direction * edge_emf[e]
        end
        face_rate[f] = -circulation
    end
    divergence_rate = zeros(Float64, length(mesh.cell_measures))
    for f in 1:nf
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        divergence_rate[owner] += face_rate[f]
        neighbor == 0 || (divergence_rate[neighbor] -= face_rate[f])
    end
    all(isfinite, face_rate) && all(isfinite, edge_emf) && all(isfinite, divergence_rate) ||
        throw(ArgumentError("Faraday rate calculation produced nonfinite values"))
    (face_flux_rate_Wb_s=face_rate, edge_emf_V=edge_emf,
     discrete_divergence_rate_Wb_s=divergence_rate)
end

"""Return the energy-dual coil inductive field in V/m on the current DOFs."""
function coil_inductive_electric_field(mesh::SimplexMeshGeometry,
                                       segments::AbstractMatrix{<:Real},
                                       coil_current_rate::Real;
                                       wire_radius::Real,
                                       mu0::Real=LAW_EM_MU0,
                                       periodic_shifts=Vector{Vector{Float64}}(),
                                       image_layers::Integer=0,
                                       source_energy_potential=nothing,
                                       execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    mesh.dimension == 3 || throw(ArgumentError("coil inductive electric field requires a 3-D simplex mesh"))
    I_rate, a, μ = Float64(coil_current_rate), Float64(wire_radius), Float64(mu0)
    all(isfinite, (I_rate, a, μ)) || throw(ArgumentError("current rate, wire radius, and mu0 must be finite"))
    a > 0 || throw(ArgumentError("wire_radius must be positive"))
    μ > 0 || throw(ArgumentError("mu0 must be positive"))
    wire = em_segments(segments)
    _em_require_finite("coil segments", wire)
    offsets, _ = _em_periodic_offsets(periodic_shifts, image_layers)
    potential=source_energy_potential===nothing ?
        em_coil_energy_potential_per_amp(mesh, wire, a, μ, offsets; execution_plan) :
        _em_vector_field(source_energy_potential,length(mesh.cell_measures),"sheet energy-dual potential")
    -I_rate .* potential
end

"""Plasma-current contribution to the coil's energy-dual flux linkage.

This reciprocity integral uses the same finite-wire and cell-current quadrature
as the field residual. Its value changes when plasma current, cell measures,
mesh coordinates, or coil geometry changes, so a candidate can declare it as
an algebraic flux state and feed its time rate into `rl_circuit_balance`.
"""
function plasma_flux_linkage(mesh::SimplexMeshGeometry,
                             segments::AbstractMatrix{<:Real},
                             plasma_current_density::AbstractMatrix{<:Real};
                             wire_radius::Real,
                             mu0::Real=LAW_EM_MU0,
                             periodic_shifts=Vector{Vector{Float64}}(),
                             image_layers::Integer=0,
                             source_energy_potential=nothing,
                             execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    mesh.dimension == 3 || throw(ArgumentError("mutual flux linkage requires a 3-D simplex mesh"))
    a, μ = Float64(wire_radius), Float64(mu0)
    all(isfinite, (a, μ)) || throw(ArgumentError("wire radius and mu0 must be finite"))
    a > 0 || throw(ArgumentError("wire_radius must be positive"))
    μ > 0 || throw(ArgumentError("mu0 must be positive"))
    wire = em_segments(segments)
    _em_require_finite("coil segments", wire)
    J = _em_vector_field(plasma_current_density, length(mesh.cell_measures), "plasma current density")
    offsets, _ = _em_periodic_offsets(periodic_shifts, image_layers)
    A_per_amp = source_energy_potential===nothing ?
        em_coil_energy_potential_per_amp(mesh,wire,a,μ,offsets;execution_plan) :
        _em_vector_field(source_energy_potential,length(mesh.cell_measures),"sheet energy-dual potential")
    cell_contribution = [dot(view(A_per_amp, :, c), view(J, :, c)) * mesh.cell_measures[c]
                         for c in eachindex(mesh.cell_measures)]
    (flux_linkage_Wb=sum(cell_contribution),
     cell_contributions_Wb=cell_contribution,
     coil_vector_potential_per_amp=A_per_amp,
     approximation="reciprocal all-space curl-field energy kernel for the regularized wire and cell sources, with declared finite image truncation")
end

"""Construct E from the circuit's induced field and scalar electric potential.

Uses `E = −dI/dt A_coil_per_amp − grad(phi)`. Optional boundary potential
traces are passed to the shared geometric gradient reconstruction.
"""
function em_electric_field(mesh::SimplexMeshGeometry,
                           segments::AbstractMatrix{<:Real},
                           coil_current_rate::Real,
                           electric_potential::AbstractVector{<:Real};
                           wire_radius::Real,
                           potential_boundary_values=nothing,
                           boundary_kinds=fill(:open, length(mesh.face_owner)),
                           periodic_pairs=NamedTuple[],
                           plasma_current_density_rate=nothing,
                           plasma_current_density=nothing,
                           magnetic_field=nothing,
                           mesh_velocity=nothing,
                           mesh_velocity_vertices=nothing,
                           mu0::Real=LAW_EM_MU0,
                           periodic_shifts=Vector{Vector{Float64}}(),
                           image_layers::Integer=0,
                           source_energy_potential=nothing,
                           execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    phi = Float64.(vec(electric_potential))
    length(phi) == length(mesh.cell_measures) ||
        throw(DimensionMismatch("electric potential needs one cell value per mesh cell"))
    _em_require_finite("electric potential", phi)
    Ecoil = coil_inductive_electric_field(mesh, segments, coil_current_rate;
                                          wire_radius, mu0, periodic_shifts, image_layers,
                                          source_energy_potential,
                                          execution_plan)
    Eplasma = zeros(Float64, 3, length(mesh.cell_measures))
    if plasma_current_density_rate !== nothing
        Jdot = _em_vector_field(plasma_current_density_rate, length(mesh.cell_measures),
                                "plasma current-density rate")
        offsets, _ = _em_periodic_offsets(periodic_shifts, image_layers)
        # The vector potential is linear in J. Its time derivative uses the
        # same Green kernel and current quadrature as the field solve.
        Eplasma .= -_em_plasma_energy_potential(mesh, Jdot, mu0, offsets)
    end
    Eplasma_translation = zeros(Float64, 3, length(mesh.cell_measures))
    source_geometry_power_W = 0.0
    if mesh_velocity !== nothing
        plasma_current_density === nothing &&
            throw(ArgumentError("moving Green sources require plasma_current_density for the translation-inductive field"))
        if mesh_velocity_vertices === nothing
            Eplasma_translation .= em_plasma_translation_inductive_field(mesh,
                plasma_current_density, mesh_velocity; mu0, periodic_shifts, image_layers)
        else
            image_layers == 0 || throw(ArgumentError(
                "deforming Green sources currently require the declared free-space field boundary"))
            plasma_current_density_rate === nothing && throw(ArgumentError(
                "deforming Green sources require the current-density rate"))
            geometry = em_plasma_geometry_terms(mesh, plasma_current_density,
                plasma_current_density_rate, mesh_velocity_vertices; mu0)
            W = _em_vector_field(mesh_velocity, length(mesh.cell_measures), "mesh velocity")
            velocity_scale = max(maximum(abs, W; init=0.0),
                                 maximum(abs, geometry.cell_velocity; init=0.0), 1.0)
            maximum(abs.(W .- geometry.cell_velocity); init=0.0) <= 1e-10 * velocity_scale ||
                throw(ArgumentError("cell and vertex mesh velocities are inconsistent"))
            Eplasma_translation .= geometry.geometry_electric_field
            source_geometry_power_W = geometry.geometry_power_W
        end
    elseif mesh_velocity_vertices !== nothing
        throw(ArgumentError("vertex mesh velocity requires a moving-surface mesh velocity"))
    end
    Eplasma .+= Eplasma_translation
    gradphi = em_current_adjoint_potential_gradient(mesh, phi;
        boundary_kinds, periodic_pairs, potential_boundary_values)
    E_lab = Ecoil .+ Eplasma .- gradphi
    E_motional = zeros(Float64, 3, length(mesh.cell_measures))
    (magnetic_field === nothing) == (mesh_velocity === nothing) ||
        throw(ArgumentError("moving-surface emf requires both magnetic field and mesh velocity"))
    if magnetic_field !== nothing
        B = _em_vector_field(magnetic_field, length(mesh.cell_measures), "magnetic field")
        W = _em_vector_field(mesh_velocity, length(mesh.cell_measures), "mesh velocity")
        for c in eachindex(mesh.cell_measures)
            E_motional[:, c] .= cross(view(W, :, c), view(B, :, c))
        end
    end
    E = E_lab .+ E_motional
    _em_require_finite("electric field", E)
    (electric_field=E, coil_inductive_electric_field=Ecoil,
     plasma_self_inductive_electric_field=Eplasma,
     plasma_translation_inductive_electric_field=Eplasma_translation,
     source_geometry_power_W=source_geometry_power_W,
     physical_electric_field=E_lab,
     motional_electric_field=E_motional,
     potential_gradient_V_m=gradphi,
     approximation=magnetic_field === nothing ?
        "energy-dual magnetoquasistatic E on current degrees of freedom, from coil and plasma flux rates and electrostatic potential" :
        "energy-dual moving-surface emf E + w×B from the low-frequency field and declared mesh velocity")
end

"""Cell gradient dual to `em_current_continuity`'s finite-volume divergence.

For cell-current DOFs and integrated face divergence `D`, this constructs
`grad(phi) = -M⁻¹Dᵀphi`, where `M` is the cell-volume inner product. Therefore
`sum(V*J·(-grad(phi))) == phi⋅(D*J)` for the internal and periodic face fluxes.
Prescribed boundary flux is an affine contribution `b` to continuity. Its
outward electrical work is `phi⋅b`, so the identity uses `D*J + b` on the
right and subtracts that boundary work.
"""
function em_current_adjoint_potential_gradient(mesh::SimplexMeshGeometry,
                                               potential::AbstractVector{<:Real};
                                               boundary_kinds=fill(:open, length(mesh.face_owner)),
                                               periodic_pairs=NamedTuple[],
                                               potential_boundary_values=nothing)
    nc, nf = length(mesh.cell_measures), length(mesh.face_owner)
    phi = Float64.(vec(potential))
    length(phi) == nc || throw(DimensionMismatch("electric potential needs one value per cell"))
    _em_require_finite("electric potential", phi)
    length(boundary_kinds) == nf || throw(DimensionMismatch("boundary_kinds must have one entry per face"))
    if potential_boundary_values !== nothing
        boundary_values = Float64.(vec(potential_boundary_values))
        all(isfinite, boundary_values) || throw(ArgumentError("potential boundary values must be finite"))
        all(iszero, boundary_values) || throw(ArgumentError(
            "the prescribed-current closure uses the owner-cell voltage trace and does not prescribe an independent Dirichlet voltage"))
    end
    adjoint = zeros(Float64, 3, nc)
    processed = falses(nf)
    for pair in periodic_pairs
        fa, fb = Int(pair.face_a), Int(pair.face_b)
        1 <= fa <= nf && 1 <= fb <= nf && fa != fb ||
            throw(ArgumentError("invalid periodic face pair ($fa, $fb)"))
        mesh.face_neighbor[fa] == 0 && mesh.face_neighbor[fb] == 0 ||
            throw(ArgumentError("periodic potential pair must use two boundary faces"))
        boundary_kinds[fa] == :periodic && boundary_kinds[fb] == :periodic ||
            throw(ArgumentError("periodic potential pair faces must both be tagged periodic"))
        (processed[fa] || processed[fb]) &&
            throw(ArgumentError("periodic potential face appears more than once"))
        a, b = mesh.face_owner[fa], mesh.face_owner[fb]
        half_jump_area = ((phi[a] - phi[b]) / 2) .* view(mesh.face_area_vectors, :, fa)
        adjoint[:, a] .+= half_jump_area
        adjoint[:, b] .+= half_jump_area
        processed[fa] = true
        processed[fb] = true
    end
    for f in 1:nf
        processed[f] && continue
        a, b = mesh.face_owner[f], mesh.face_neighbor[f]
        if b != 0
            boundary_kinds[f] == :periodic && throw(ArgumentError(
                "internal face $f cannot be tagged as a periodic boundary"))
            half_jump_area = ((phi[a] - phi[b]) / 2) .* view(mesh.face_area_vectors, :, f)
            adjoint[:, a] .+= half_jump_area
            adjoint[:, b] .+= half_jump_area
        else
            kind = boundary_kinds[f]
            kind in (:open, :wall, :periodic) ||
                throw(ArgumentError("unsupported current boundary kind $kind at face $f"))
            kind == :periodic && throw(ArgumentError("periodic potential face $f has no paired face"))
        end
    end
    gradphi = -adjoint ./ reshape(Float64.(mesh.cell_measures), 1, :)
    _em_require_finite("adjoint-compatible electric-potential gradient", gradphi)
    gradphi
end

"""First-order control-volume Poynting flux for total cell B and lab-frame E.

Every exterior mesh face is integrated, including faces that are periodic for
material transport. The EM Green field uses a free-space boundary, so these
faces are control-volume cuts, not EM-periodic identifications. Cell-center E/B
are extrapolated constantly from the face owner. For a moving boundary, subtract
the magnetic-energy transport `u_B w⋅n` from lab-frame `S⋅n`.
"""
function em_boundary_poynting_power(mesh::SimplexMeshGeometry,
                                    electric_field_lab::AbstractMatrix{<:Real},
                                    magnetic_field::AbstractMatrix{<:Real};
                                    mesh_velocity_vertices=zeros(size(mesh.coordinates)),
                                    mu0::Real=LAW_EM_MU0)
    nc = length(mesh.cell_measures)
    E = _em_vector_field(electric_field_lab, nc, "lab-frame electric field")
    B = _em_vector_field(magnetic_field, nc, "magnetic field")
    Wv = Matrix{Float64}(mesh_velocity_vertices)
    size(Wv) == size(mesh.coordinates) ||
        throw(DimensionMismatch("mesh velocity must match vertex coordinates"))
    all(isfinite, Wv) || throw(ArgumentError("mesh velocity contains nonfinite values"))
    μ = Float64(mu0)
    isfinite(μ) && μ > 0 || throw(ArgumentError("mu0 must be finite and positive"))
    face_power = zeros(Float64, length(mesh.face_owner))
    face_poynting = zeros(Float64, length(mesh.face_owner))
    face_boundary_transport = zeros(Float64, length(mesh.face_owner))
    for f in eachindex(mesh.face_owner)
        mesh.face_neighbor[f] == 0 || continue
        owner = mesh.face_owner[f]
        area_vector = view(mesh.face_area_vectors, :, f)
        vertices = view(mesh.face_vertices, :, f)
        wf = vec(sum(Wv[:, vertices]; dims=2)) ./ length(vertices)
        S = cross(view(E, :, owner), view(B, :, owner)) ./ μ
        uB = dot(view(B, :, owner), view(B, :, owner)) / (2μ)
        face_poynting[f] = dot(S, area_vector)
        face_boundary_transport[f] = uB * dot(wf, area_vector)
        face_power[f] = face_poynting[f] - face_boundary_transport[f]
    end
    all(isfinite, face_power) || throw(ArgumentError("boundary electromagnetic power is nonfinite"))
    (outward_power_W=sum(face_power),
     outward_poynting_W=sum(face_poynting),
     outward_moving_boundary_magnetic_transport_W=sum(face_boundary_transport),
     face_power_W=face_power,
     face_poynting_W=face_poynting,
     face_magnetic_transport_W=face_boundary_transport,
     boundary_face_ids=findall(==(0), mesh.face_neighbor),
     field_sampling="first-order face-owner extrapolation from cell-center E_lab and total B",
     mu0_H_m=μ)
end

"""Current-continuity residual with periodic links and a scalar-potential gauge.

Internal face currents use one owner-oriented flux with equal/opposite cell
signs. `boundary_outward_current_A` prescribes integrated current on `:open`
and `:wall` faces (negative for injection). It defaults to insulation.
Periodic seams are connected and counted once. With zero net boundary current
the sum of the steady continuity rows is dependent, so `gauge_cell` replaces one row with
`phi[gauge_cell]=0`. `scaled_residual` is dimensionless because it contains
integrated-current rows and one voltage gauge row, scaled by the supplied
reference magnitudes.
"""
function em_current_continuity(mesh::SimplexMeshGeometry,
                               current_density::AbstractMatrix{<:Real},
                               electric_potential::AbstractVector{<:Real};
                               boundary_kinds=fill(:open, length(mesh.face_owner)),
                               boundary_outward_current_A=nothing,
                               periodic_pairs=NamedTuple[], gauge_cell::Integer=1,
                               current_scale::Real=1.0, potential_scale::Real=1.0)
    mesh.dimension == 3 || throw(ArgumentError("current continuity requires a 3-D simplex mesh"))
    nc, nf = length(mesh.cell_measures), length(mesh.face_owner)
    J = _em_vector_field(current_density, nc, "current density")
    phi = Float64.(vec(electric_potential))
    length(phi) == nc || throw(DimensionMismatch("electric potential needs one cell value per mesh cell"))
    _em_require_finite("electric potential", phi)
    1 <= gauge_cell <= nc || throw(ArgumentError("gauge_cell must identify a mesh cell"))
    Iscale, Vscale = Float64(current_scale), Float64(potential_scale)
    all(isfinite, (Iscale, Vscale)) && Iscale > 0 && Vscale > 0 ||
        throw(ArgumentError("current_scale and potential_scale must be finite and positive"))
    length(boundary_kinds) == nf || throw(DimensionMismatch("boundary_kinds must have one entry per mesh face"))
    boundary = zeros(Float64,nc)
    prescribed = boundary_outward_current_A === nothing ? zeros(nf) : Float64.(boundary_outward_current_A)
    prescribed isa AbstractVector && length(prescribed) == nf ||
        throw(DimensionMismatch("prescribed currents must have one entry per mesh face"))
    _em_require_finite("prescribed outward currents",prescribed)
    for f in 1:nf
        iszero(prescribed[f]) && continue
        mesh.face_neighbor[f] == 0 && boundary_kinds[f] in (:wall,:open) ||
            throw(ArgumentError("prescribed current at face $f requires an external open or wall face"))
        boundary[mesh.face_owner[f]] += prescribed[f]
    end
    net = sum(prescribed)
    current_magnitude=sum(abs,prescribed)
    isfinite(current_magnitude) && abs(net) <= 16eps(Float64)*current_magnitude || throw(ArgumentError(
        "steady current continuity requires balanced injection and extraction; net outward current is $net A"))
    residual = zeros(Float64, nc)
    face_flux = zeros(Float64, nf)
    wall_normal = zeros(Float64, nf)
    processed = falses(nf)
    for pair in periodic_pairs
        fa, fb = Int(pair.face_a), Int(pair.face_b)
        1 <= fa <= nf && 1 <= fb <= nf && fa != fb ||
            throw(ArgumentError("invalid periodic face pair ($fa, $fb)"))
        mesh.face_neighbor[fa] == 0 && mesh.face_neighbor[fb] == 0 ||
            throw(ArgumentError("periodic current pair must use two boundary faces"))
        boundary_kinds[fa] == :periodic && boundary_kinds[fb] == :periodic ||
            throw(ArgumentError("periodic current pair faces must both be tagged periodic"))
        (processed[fa] || processed[fb]) &&
            throw(ArgumentError("periodic current face appears more than once"))
        a, b = mesh.face_owner[fa], mesh.face_owner[fb]
        flux = dot((view(J, :, a) .+ view(J, :, b)) ./ 2, view(mesh.face_area_vectors, :, fa))
        residual[a] += flux; residual[b] -= flux
        face_flux[fa] = flux; face_flux[fb] = -flux
        processed[fa] = true; processed[fb] = true
    end
    for f in 1:nf
        processed[f] && continue
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        if neighbor != 0
            flux = dot((view(J, :, owner) .+ view(J, :, neighbor)) ./ 2,
                       view(mesh.face_area_vectors, :, f))
            residual[owner] += flux; residual[neighbor] -= flux
            face_flux[f] = flux
        else
            kind = boundary_kinds[f]
            kind in (:open, :wall, :periodic) || throw(ArgumentError("unsupported current boundary kind $kind at face $f"))
            kind == :periodic && throw(ArgumentError("periodic current face $f has no paired face"))
            raw_flux = dot(view(J, :, owner), view(mesh.face_area_vectors, :, f))
            wall_normal[f] = raw_flux / mesh.face_measures[f]
            face_flux[f] = prescribed[f]
        end
    end
    _em_require_finite("current continuity residual", residual)
    raw = residual + boundary
    scaled = raw ./ Iscale
    scaled[gauge_cell] = phi[gauge_cell] / Vscale
    (scaled_residual=scaled,
     raw_cell_divergence_integral_A=raw,
     divergence_A_m3=raw ./ mesh.cell_measures,
     gauge_condition_V=phi[gauge_cell],
     gauge_cell=Int(gauge_cell),
     face_current_integrals_A=face_flux,
     boundary_cell_current_A=boundary,
     outward_electrical_power_W=dot(phi,boundary),
     wall_normal_current_density_A_m2=wall_normal,
     global_boundary_current_A=net,
     internal_periodic_cancellation_A=sum(residual))
end

function magnetoquasistatic_field(mesh::SimplexMeshGeometry,
                                 segments::AbstractMatrix{<:Real}, coil_current::Real;
                                 coil_current_rate::Real=0.0,
                                 plasma_current_density=zeros(3, length(mesh.cell_measures)),
                                 wire_radius::Real,
                                 mu0::Real=LAW_EM_MU0,
                                 periodic_shifts=Vector{Vector{Float64}}(),
                                  image_layers::Integer=0,
                                  source_response=nothing,
                                  execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    mesh.dimension == 3 || throw(ArgumentError("magnetoquasistatic vector field requires a 3-D simplex mesh"))
    I = Float64(coil_current); I_rate = Float64(coil_current_rate)
    a = Float64(wire_radius); μ = Float64(mu0)
    all(isfinite, (I, I_rate, a, μ)) || throw(ArgumentError("coil current/rate, wire radius, and mu0 must be finite"))
    a > 0 || throw(ArgumentError("wire_radius must be positive to define the finite-core wire model"))
    μ > 0 || throw(ArgumentError("mu0 must be positive"))
    wire = em_segments(segments)
    _em_require_finite("coil segments", wire)
    Jp = _em_vector_field(plasma_current_density, length(mesh.cell_measures), "plasma current density")
    nc = length(mesh.cell_measures)
    periodic_offsets, used_image_layers = _em_periodic_offsets(periodic_shifts, image_layers)
    Acoil_per_amp = source_response===nothing ?
        em_coil_potential_at_points(mesh.cell_centers,wire,a,μ,periodic_offsets) :
        _em_vector_field(source_response.center,length(mesh.cell_measures),"sheet point potential")
    Aplasma = _em_plasma_potential_at_points(mesh.cell_centers, mesh, Jp, μ,
                                             periodic_offsets)

    # Integrate A along actual mesh edges, then take its simplicial discrete curl.
    # This makes the finite-volume div(B)=0 identity exact independently of the
    # coarse cell-center gradient reconstruction used for other diagnostics.
    ne = size(mesh.edge_vertices, 2)
    coil_edge_integral = source_response===nothing ? zeros(Float64, ne) : Float64.(source_response.edge)
    length(coil_edge_integral)==ne || throw(DimensionMismatch("sheet edge response mismatch"))
    plasma_edge_integral = zeros(Float64, ne)
    for e in 1:ne
        v0, v1 = mesh.edge_vertices[:, e]
        x0 = view(mesh.coordinates, :, v0)
        dl = view(mesh.coordinates, :, v1) .- x0
        for (ξ, w) in zip(LAW_EM_GAUSS_T, LAW_EM_GAUSS_W)
            x = x0 .+ ξ .* dl
            point = reshape(x, 3, 1)
            Aplasma_edge = _em_plasma_potential_at_points(point, mesh, Jp, μ,
                                                          periodic_offsets)
            if source_response===nothing
                Acoil = em_coil_potential_at_points(point,wire,a,μ,periodic_offsets)
                coil_edge_integral[e] += w * dot(view(Acoil, :, 1), dl)
            end
            plasma_edge_integral[e] += w * dot(view(Aplasma_edge, :, 1), dl)
        end
    end
    discrete_curl = em_curl_edge_potential(mesh, coil_edge_integral,
                                            plasma_edge_integral)
    Bcoil_per_amp = discrete_curl.coil_field_per_amp
    Bplasma = discrete_curl.plasma_field
    A = I .* Acoil_per_amp .+ Aplasma
    B = I .* Bcoil_per_amp .+ Bplasma
    energy_plasma_potential = _em_plasma_energy_potential(mesh, Jp, μ, periodic_offsets;
                                                          execution_plan)
    energy_coil_per_amp = source_response===nothing ?
        em_coil_energy_potential_per_amp(mesh,wire,a,μ,periodic_offsets;execution_plan) :
        _em_vector_field(source_response.energy,nc,"sheet energy-dual potential")
    plasma_self_energy_green = 0.5 * sum(
        dot(view(energy_plasma_potential, :, c), view(Jp, :, c)) * mesh.cell_measures[c]
        for c in eachindex(mesh.cell_measures))
    plasma_coil_flux_linkage = sum(
        dot(view(energy_coil_per_amp, :, c), view(Jp, :, c)) * mesh.cell_measures[c]
        for c in eachindex(mesh.cell_measures))
    mutual_energy_green = I * plasma_coil_flux_linkage
    Ecoil = -I_rate .* energy_coil_per_amp
    _em_require_finite("magnetic vector potential", A)
    _em_require_finite("magnetic field", B)
    (vector_potential=A, magnetic_field=B,
     coil_vector_potential_per_amp=Acoil_per_amp,
     coil_magnetic_field_per_amp=Bcoil_per_amp,
     plasma_vector_potential=Aplasma, plasma_magnetic_field=Bplasma,
      plasma_self_energy_green_all_space_J=plasma_self_energy_green,
      plasma_coil_flux_linkage_Wb=plasma_coil_flux_linkage,
      coil_plasma_mutual_energy_green_all_space_J=mutual_energy_green,
      plasma_source_core_radius_m=em_plasma_source_core_radius(mesh),
     coil_inductive_electric_field=Ecoil,
     coil_current_A=I, wire_radius_m=a,
     periodic_image_layers=used_image_layers,
     periodic_image_count=length(periodic_offsets),
     magnetic_face_flux_Wb=I .* discrete_curl.coil_face_flux_per_amp .+
                           discrete_curl.plasma_face_flux,
     discrete_divergence_T_m=I .* discrete_curl.coil_discrete_divergence_per_amp .+
                             discrete_curl.plasma_discrete_divergence,
     cell_measures_m3=copy(mesh.cell_measures),
     field_energy_density_J_m3=vec(sum(abs2, B; dims=1)) ./ (2μ),
     energy_domain="mesh cell volume; excludes field energy outside the mesh",
     domain_magnetic_energy_J=sum(vec(sum(abs2, B; dims=1)) .*
                                 mesh.cell_measures) / (2μ),
      green_energy_definition="reciprocal all-space analytic curl-field inner product of the same softened Green sources; self and coil-plasma mutual terms use the energy-dual kernel",
     boundary_model=used_image_layers == 0 ? "free space; field decays at infinity" :
         "periodic source images truncated symmetrically at ±$used_image_layers cells",
      field_approximation="finite wire and plasma-current Green potentials integrated on mesh edges; simplicial discrete curl; shared reciprocal equivalent-sphere plasma core from geometric-mean cell volume; periodic image truncation when declared")
end

"""Algebraic material response `J=σ(E+u×B)` and compatible power exchange."""
function em_material_response(magnetic_field::AbstractMatrix{<:Real},
                              electric_field::AbstractMatrix{<:Real},
                              flow_velocity::AbstractMatrix{<:Real},
                              conductivity::AbstractVector{<:Real})
    nc = size(magnetic_field, 2)
    B = _em_vector_field(magnetic_field, nc, "magnetic field")
    E = _em_vector_field(electric_field, nc, "electric field")
    u = _em_vector_field(flow_velocity, nc, "flow velocity")
    σ = Float64.(vec(conductivity))
    length(σ) == nc || throw(DimensionMismatch("conductivity needs one value per cell"))
    _em_require_finite("conductivity", σ)
    all(>=(0), σ) || throw(ArgumentError("conductivity must be nonnegative"))
    J = zeros(Float64, 3, nc)
    force = zeros(Float64, 3, nc)
    joule = zeros(Float64, nc)
    mechanical = zeros(Float64, nc)
    em_work = zeros(Float64, nc)
    for c in 1:nc
        motional = cross(view(u, :, c), view(B, :, c))
        drive = view(E, :, c) .+ motional
        J[:, c] .= σ[c] .* drive
        force[:, c] .= cross(view(J, :, c), view(B, :, c))
        mechanical[c] = dot(view(u, :, c), view(force, :, c))
        em_work[c] = dot(view(J, :, c), view(E, :, c))
        joule[c] = σ[c] * dot(drive, drive)
    end
    defect = em_work .- joule .- mechanical
    _em_require_finite("material current density", J)
    (current_density_A_m2=J,
     lorentz_force_density_N_m3=force,
     joule_heating_W_m3=joule,
     mechanical_power_density_W_m3=mechanical,
     electromagnetic_work_density_W_m3=em_work,
     energy_identity_defect_W_m3=defect)
end

"""Residuals and Lorentz/energy diagnostics for algebraic B and J state blocks.

The field block enforces the Biot–Savart solution of the declared source and
material current. The material block enforces `J = σ(E + u×B)`. `electric_field`
is the cell electric field from the circuit/inductive closure supplied by the
caller; `flow_velocity` and B are cell-centered vectors. Conductivity may be
zero for an insulating cell, in which case the constitutive current is zero.
"""
function magnetoquasistatic_residual(mesh::SimplexMeshGeometry,
                                    magnetic_field::AbstractMatrix{<:Real},
                                    current_density::AbstractMatrix{<:Real};
                                    segments::AbstractMatrix{<:Real}, coil_current::Real,
                                    wire_radius::Real,
                                    conductivity::AbstractVector{<:Real},
                                    electric_field::AbstractMatrix{<:Real}=zeros(3, length(mesh.cell_measures)),
                                    coil_current_rate::Real=0.0,
                                    flow_velocity::AbstractMatrix{<:Real},
                                    mu0::Real=LAW_EM_MU0)
    nc = length(mesh.cell_measures)
    B = _em_vector_field(magnetic_field, nc, "magnetic field state")
    J = _em_vector_field(current_density, nc, "current density state")
    Einput = _em_vector_field(electric_field, nc, "electric field")
    u = _em_vector_field(flow_velocity, nc, "flow velocity")
    σ = Float64.(vec(conductivity))
    length(σ) == nc || throw(DimensionMismatch("conductivity needs one value per cell"))
    _em_require_finite("conductivity", σ)
    all(>=(0), σ) || throw(ArgumentError("conductivity must be nonnegative"))

    field = magnetoquasistatic_field(mesh, segments, coil_current;
        coil_current_rate, plasma_current_density=J, wire_radius, mu0)
    E = Einput .+ field.coil_inductive_electric_field
    constitutive_current = zeros(Float64, 3, nc)
    lorentz = zeros(Float64, 3, nc)
    joule = zeros(Float64, nc)
    mechanical = zeros(Float64, nc)
    em_work = zeros(Float64, nc)
    for c in 1:nc
        motional = cross(view(u, :, c), view(B, :, c))
        constitutive_current[:, c] .= σ[c] .* (view(E, :, c) .+ motional)
        lorentz[:, c] .= cross(view(J, :, c), view(B, :, c))
        mechanical[c] = dot(view(u, :, c), view(lorentz, :, c))
        em_work[c] = dot(view(J, :, c), view(E, :, c))
        joule[c] = σ[c] == 0 ? 0.0 : dot(view(J, :, c), view(J, :, c)) / σ[c]
    end
    field_residual = B .- field.magnetic_field
    ohm_residual = J .- constitutive_current
    computed_divergence_B = spatial_divergence(mesh, field.magnetic_field)
    identity_defect = em_work .- joule .- mechanical
    _em_require_finite("magnetic field residual", field_residual)
    _em_require_finite("Ohm-law residual", ohm_residual)
    (field_residual=field_residual,
     current_residual=ohm_residual,
     coil_inductive_electric_field=field.coil_inductive_electric_field,
     effective_electric_field=E,
     computed_vector_potential=field.vector_potential,
     computed_magnetic_field=field.magnetic_field,
     computed_divergence_B_T_m=computed_divergence_B,
     current_density_A_m2=J,
     lorentz_force_density_N_m3=lorentz,
     joule_heating_W_m3=joule,
     mechanical_power_density_W_m3=mechanical,
     electromagnetic_work_density_W_m3=em_work,
     energy_identity_defect_W_m3=identity_defect,
     magnetic_energy_density_J_m3=vec(sum(abs2, B; dims=1)) ./ (2 * Float64(mu0)),
     integrated_magnetic_energy_J=sum(vec(sum(abs2, B; dims=1)) .*
                                      mesh.cell_measures) / (2 * Float64(mu0)),
     integrated_joule_power_W=dot(joule, mesh.cell_measures),
     integrated_mechanical_power_W=dot(mechanical, mesh.cell_measures),
     integrated_electromagnetic_work_W=dot(em_work, mesh.cell_measures),
     approximation=field.field_approximation)
end

"""Inductance of the magnetic field between an axial current sheet and its return."""
function coaxial_inductance(radius,return_radius,scale)
    all(isfinite,(radius,return_radius,scale)) && 0<radius<return_radius && scale>0 ||
        throw(DomainError(radius,"coaxial current radius must lie inside the return conductor"))
    scale*log(return_radius/radius)
end

"""RL coil residual including changing inductance and mutual-flux rate.

For a declared source voltage, `L*dI/dt + I*dL/dt + dΦ_mutual/dt + R*I − V=0`.
`inductance_rate` is computed from the candidate's geometric state/rate; the
caller may pass zero for a fixed geometry. `mutual_flux_rate` is positive when
plasma-linked flux increases coil flux linkage. The returned powers make the
energy terms visible to the shared trajectory accounting.
"""
function rl_circuit_balance(current::Real, current_rate::Real;
                            source_voltage::Real, resistance::Real,
                            inductance::Real, inductance_rate::Real=0.0,
                            mutual_flux_rate::Real=0.0)
    I, Idot, V, R, L, Ldot, Φdot = Float64.((current, current_rate,
        source_voltage, resistance, inductance, inductance_rate, mutual_flux_rate))
    all(isfinite, (I, Idot, V, R, L, Ldot, Φdot)) ||
        throw(ArgumentError("RL circuit values and rates must be finite"))
    R >= 0 || throw(ArgumentError("circuit resistance must be nonnegative"))
    L > 0 || throw(ArgumentError("circuit inductance must be positive"))
    residual = L * Idot + I * Ldot + Φdot + R * I - V
    stored_energy = 0.5 * L * I^2
    stored_energy_rate = L * I * Idot + 0.5 * I^2 * Ldot
    mechanical_power = 0.5 * I^2 * Ldot
    mutual_exchange_power = I * Φdot
    source_power = V * I
    resistive_power = R * I^2
    balance_defect = source_power - resistive_power - stored_energy_rate -
                     mechanical_power - mutual_exchange_power
    (residual_V=residual,
     current_A=I, current_rate_A_s=Idot,
     source_power_W=source_power, resistive_power_W=resistive_power,
     magnetic_storage_J=stored_energy,
     magnetic_storage_rate_W=stored_energy_rate,
     moving_inductance_power_W=mechanical_power,
     mutual_exchange_power_W=mutual_exchange_power,
     energy_balance_defect_W=balance_defect)
end
