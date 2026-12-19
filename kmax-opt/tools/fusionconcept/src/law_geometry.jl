"""Geometric data for a conforming triangular (2D) or tetrahedral (3D) mesh.

Coordinates are stored as `dimension × vertex`; cells as `(dimension+1) × cell`.
Face area vectors point out of `face_owner`; an interior face has one owner and
one neighbor, while a boundary face has neighbor `0`. Edge vertex IDs use the
canonical orientation from the smaller to the larger vertex ID.
"""
struct SimplexMeshGeometry
    dimension::Int
    coordinates::Matrix{Float64}
    cells::Matrix{Int}
    region_ids::Vector{Int}
    cell_centers::Matrix{Float64}
    cell_measures::Vector{Float64}
    face_vertices::Matrix{Int}
    face_centers::Matrix{Float64}
    face_area_vectors::Matrix{Float64}
    face_measures::Vector{Float64}
    face_owner::Vector{Int}
    face_neighbor::Vector{Int}
    boundary_faces::Vector{Int}
    material_interface_faces::Vector{Int}
    cell_neighbors::Vector{Vector{Int}}
    edge_vertices::Matrix{Int}
    edge_vectors::Matrix{Float64}
    edge_cells::Vector{Vector{Int}}
end

"""Intersection of two tetrahedra as a convex polyhedron.

Returns its volume and vertices. It clips the first tetrahedron by the four
oriented half-spaces of the second; no discretization values are interpolated
by this geometric operation. Degenerate contacts have zero volume.
"""
function _law_tetra_intersection(a::AbstractMatrix{<:Real}, b::AbstractMatrix{<:Real};
                                 tolerance::Real)
    size(a)==(3,4) && size(b)==(3,4) || throw(DimensionMismatch("tetrahedra must be 3×4"))
    tol=Float64(tolerance)
    isfinite(tol) && tol>0 || throw(ArgumentError("geometry tolerance must be positive"))
    A=Matrix{Float64}(a);B=Matrix{Float64}(b)
    all(isfinite,A) && all(isfinite,B) || throw(ArgumentError("tetrahedra must be finite"))
    faces=Vector{Vector{Vector{Float64}}}()
    for omit in 1:4
        ids=[i for i in 1:4 if i!=omit]
        push!(faces,[copy(A[:,i]) for i in ids])
    end
    function unique_points(points)
        out=Vector{Vector{Float64}}()
        for p in points
            all(norm(p-q)>tol for q in out) && push!(out,p)
        end
        out
    end
    for omit in 1:4
        ids=[i for i in 1:4 if i!=omit]
        origin=B[:,ids[1]]
        normal=cross(B[:,ids[2]]-origin,B[:,ids[3]]-origin)
        magnitude=norm(normal)
        magnitude>tol^2 || throw(ArgumentError("degenerate clipping face"))
        normal ./= magnitude
        dot(normal,B[:,omit]-origin)>0 && (normal .*= -1)
        distance(p)=dot(normal,p-origin)
        newfaces=Vector{Vector{Vector{Float64}}}()
        cutpoints=Vector{Vector{Float64}}()
        had_outside=false; had_inside=false
        for polygon in faces
            clipped=Vector{Vector{Float64}}()
            for k in eachindex(polygon)
                p=polygon[k];q=polygon[mod1(k+1,length(polygon))]
                dp=distance(p);dq=distance(q)
                inp=dp<=tol;inq=dq<=tol
                had_outside |= dp>tol;had_inside |= dp < -tol
                inp && push!(clipped,p)
                if inp != inq
                    denominator=dp-dq
                    abs(denominator)>eps(Float64) || throw(ArgumentError("unstable clipping intersection"))
                    intersection=p+(dp/denominator)*(q-p)
                    push!(clipped,intersection);push!(cutpoints,intersection)
                end
                abs(dp)<=tol && push!(cutpoints,p)
            end
            clipped=unique_points(clipped)
            length(clipped)>=3 && push!(newfaces,clipped)
        end
        faces=newfaces
        isempty(faces) && return (volume=0.0,vertices=Vector{Vector{Float64}}())
        cap=unique_points(cutpoints)
        if had_outside && had_inside && length(cap)>=3
            center=reduce(+,cap)./length(cap)
            axis=abs(normal[1])<0.8 ? [1.0,0.0,0.0] : [0.0,1.0,0.0]
            u=cross(normal,axis);u./=norm(u);v=cross(normal,u)
            sort!(cap;by=p->atan(dot(p-center,v),dot(p-center,u)))
            push!(faces,cap)
        end
    end
    vertices=unique_points(reduce(vcat,faces;init=Vector{Vector{Float64}}()))
    length(vertices)>=4 || return (volume=0.0,vertices=vertices)
    center=reduce(+,vertices)./length(vertices)
    volume=0.0
    for face in faces
        for k in 2:length(face)-1
            volume+=abs(dot(face[1]-center,cross(face[k]-center,face[k+1]-center)))/6
        end
    end
    (volume=volume,vertices=vertices)
end

"""Intersection area and vertices of two coplanar 3-D triangles."""
function _law_triangle_intersection(a::AbstractMatrix{<:Real},b::AbstractMatrix{<:Real};
                                    tolerance::Real)
    size(a)==(3,3) && size(b)==(3,3) || throw(DimensionMismatch("triangles must be 3×3"))
    tol=Float64(tolerance);tol>0 && isfinite(tol) || throw(ArgumentError("geometry tolerance must be positive"))
    A=Matrix{Float64}(a);B=Matrix{Float64}(b)
    all(isfinite,A) && all(isfinite,B) || throw(ArgumentError("triangles must be finite"))
    u=A[:,2]-A[:,1];length_u=norm(u)
    length_u>tol || throw(ArgumentError("degenerate triangle edge"))
    u./=length_u
    normal=cross(A[:,2]-A[:,1],A[:,3]-A[:,1]);normal_length=norm(normal)
    normal_length>tol^2 || throw(ArgumentError("degenerate triangle"))
    normal./=normal_length
    maximum(abs(dot(normal,B[:,i]-A[:,1])) for i in 1:3)<=tol ||
        return (area=0.0,vertices=Vector{Vector{Float64}}())
    v=cross(normal,u)
    point(x)=[dot(x-A[:,1],u),dot(x-A[:,1],v)]
    polygon=[point(A[:,i]) for i in 1:3]
    clip=[point(B[:,i]) for i in 1:3]
    cross2(x,y)=x[1]*y[2]-x[2]*y[1]
    orientation=cross2(clip[2]-clip[1],clip[3]-clip[1])
    abs(orientation)>tol^2 || throw(ArgumentError("degenerate clipping triangle"))
    orientation<0 && reverse!(clip)
    for k in 1:3
        edge=clip[mod1(k+1,3)]-clip[k]
        edge_length=norm(edge)
        distance(p)=cross2(edge,p-clip[k])/edge_length
        next=Vector{Vector{Float64}}()
        isempty(polygon) && return (area=0.0,vertices=Vector{Vector{Float64}}())
        for i in eachindex(polygon)
            p=polygon[i];q=polygon[mod1(i+1,length(polygon))]
            dp=distance(p);dq=distance(q)
            inp=dp>=-tol;inq=dq>=-tol
            inp && push!(next,p)
            if inp!=inq
                denominator=dp-dq
                abs(denominator)>eps(Float64) || throw(ArgumentError("unstable triangle intersection"))
                push!(next,p+(dp/denominator)*(q-p))
            end
        end
        polygon=next
    end
    length(polygon)>=3 || return (area=0.0,vertices=Vector{Vector{Float64}}())
    area=abs(sum(cross2(polygon[i],polygon[mod1(i+1,length(polygon))]) for i in eachindex(polygon)))/2
    vertices=[A[:,1]+p[1]*u+p[2]*v for p in polygon]
    (area=area,vertices=vertices)
end

_law_triangle_intersection_area(a,b;tolerance) =
    _law_triangle_intersection(a,b;tolerance).area

"""Overlap length of two collinear 2-D edges; zero for different lines."""
function _law_edge_intersection_length(a::AbstractMatrix{<:Real},b::AbstractMatrix{<:Real};
                                       tolerance::Real)
    size(a)==(2,2) && size(b)==(2,2) || throw(DimensionMismatch("edges must be 2×2"))
    A=Matrix{Float64}(a);B=Matrix{Float64}(b);tol=Float64(tolerance)
    all(isfinite,A) && all(isfinite,B) && isfinite(tol) && tol>0 || throw(ArgumentError("invalid edge geometry"))
    delta=A[:,2]-A[:,1];len=norm(delta);len>tol || throw(ArgumentError("degenerate edge"))
    direction=delta./len
    perpendicular=[-direction[2],direction[1]]
    maximum(abs(dot(perpendicular,B[:,i]-A[:,1])) for i in 1:2)<=tol || return 0.0
    first_b=dot(direction,B[:,1]-A[:,1]);second_b=dot(direction,B[:,2]-A[:,1])
    max(0.0,min(len,max(first_b,second_b))-max(0.0,min(first_b,second_b)))
end

"Build checked cell and oriented face geometry from explicit simplex connectivity."
function simplex_geometry(coordinates::AbstractMatrix{<:Real}, cells::AbstractMatrix{<:Integer}; region_ids=ones(Int, size(cells, 2)))
    d, nv = size(coordinates)
    d in (2, 3) || throw(ArgumentError("simplex geometry supports 2D triangles or 3D tetrahedra"))
    size(cells, 1) == d + 1 || throw(DimensionMismatch("dimension $d simplices need $(d+1) vertices per cell"))
    nc = size(cells, 2)
    nc > 0 || throw(ArgumentError("mesh must contain at least one cell"))
    X = Matrix{Float64}(coordinates)
    C = Matrix{Int}(cells)
    regions = Int.(collect(region_ids))
    length(regions) == nc || throw(DimensionMismatch("region_ids needs one entry per cell"))
    all(isfinite, X) || throw(ArgumentError("vertex coordinates must be finite"))
    all(i -> 1 <= i <= nv, C) || throw(ArgumentError("cell connectivity contains an invalid vertex index"))
    for c in 1:nc
        length(unique(view(C, :, c))) == d + 1 || throw(ArgumentError("cell $c repeats a vertex"))
    end

    centers = Matrix{Float64}(undef, d, nc)
    measures = Vector{Float64}(undef, nc)
    extent = maximum(maximum(X; dims=2) .- minimum(X; dims=2))
    extent > 0 || throw(ArgumentError("all mesh vertices are coincident"))
    measure_tol = 128eps(extent^d)
    for c in 1:nc
        points = X[:, C[:, c]]
        centers[:, c] .= vec(sum(points; dims=2)) ./ (d + 1)
        if d == 2
            measures[c] = abs(det(hcat(points[:, 2] - points[:, 1], points[:, 3] - points[:, 1]))) / 2
        else
            measures[c] = abs(det(hcat(points[:, 2] - points[:, 1], points[:, 3] - points[:, 1],
                                       points[:, 4] - points[:, 1]))) / 6
        end
        measures[c] > measure_tol || throw(ArgumentError("cell $c is degenerate or below geometric precision"))
    end

    # Generate facets by sorted vertex keys, retaining the first cell as owner.
    face_lookup = Dict{Tuple{Vararg{Int}},Int}()
    face_vertices = Vector{Vector{Int}}()
    owners = Int[]
    neighbors = Int[]
    for c in 1:nc
        verts = collect(C[:, c])
        for omitted in 1:(d + 1)
            facet = [verts[k] for k in 1:(d + 1) if k != omitted]
            key = Tuple(sort(facet))
            if haskey(face_lookup, key)
                fi = face_lookup[key]
                neighbors[fi] == 0 || throw(ArgumentError("non-manifold facet $(collect(key)) belongs to more than two cells"))
                neighbors[fi] = c
            else
                push!(face_vertices, collect(key))
                push!(owners, c)
                push!(neighbors, 0)
                face_lookup[key] = length(face_vertices)
            end
        end
    end

    nf = length(face_vertices)
    fverts = Matrix{Int}(undef, d, nf)
    fcenters = Matrix{Float64}(undef, d, nf)
    avectors = Matrix{Float64}(undef, d, nf)
    fmeasures = Vector{Float64}(undef, nf)
    cell_neighbors = [Int[] for _ in 1:nc]
    for f in 1:nf
        fv = face_vertices[f]
        fverts[:, f] .= fv
        points = X[:, fv]
        fc = vec(sum(points; dims=2)) ./ d
        fcenters[:, f] .= fc
        if d == 2
            edge = points[:, 2] - points[:, 1]
            area_vector = [edge[2], -edge[1]]
        else
            area_vector = cross(points[:, 2] - points[:, 1], points[:, 3] - points[:, 1]) ./ 2
        end
        owner = owners[f]
        dot(area_vector, fc - centers[:, owner]) < 0 && (area_vector .*= -1)
        area = norm(area_vector)
        area > 128eps(extent^(d - 1)) || throw(ArgumentError("face $f is degenerate or below geometric precision"))
        avectors[:, f] .= area_vector
        fmeasures[f] = area
        neighbor = neighbors[f]
        if neighbor != 0
            dot(area_vector, centers[:, neighbor] - centers[:, owner]) > 0 ||
                throw(ArgumentError("face $f has inconsistent owner/neighbor orientation"))
            push!(cell_neighbors[owner], neighbor)
            push!(cell_neighbors[neighbor], owner)
        end
    end
    for ns in cell_neighbors
        sort!(unique!(ns))
    end
    edge_lookup = Dict{Tuple{Int,Int},Int}()
    edge_vertices_list = Vector{Vector{Int}}()
    edge_cells = Vector{Vector{Int}}()
    for c in 1:nc
        verts = collect(C[:, c])
        for a in 1:d+1, b in a+1:d+1
            key = minmax(verts[a], verts[b])
            if !haskey(edge_lookup, key)
                push!(edge_vertices_list, [key[1], key[2]])
                push!(edge_cells, Int[])
                edge_lookup[key] = length(edge_vertices_list)
            end
            push!(edge_cells[edge_lookup[key]], c)
        end
    end
    for incident in edge_cells
        sort!(unique!(incident))
    end
    edge_vertices = reduce(hcat, edge_vertices_list)
    edge_vectors = X[:, edge_vertices[2, :]] .- X[:, edge_vertices[1, :]]
    boundary_faces = findall(==(0), neighbors)
    material_interface_faces = [f for f in eachindex(neighbors)
        if neighbors[f] != 0 && regions[owners[f]] != regions[neighbors[f]]]
    SimplexMeshGeometry(d, X, C, regions, centers, measures, fverts, fcenters, avectors,
                        fmeasures, owners, neighbors, boundary_faces,
                        material_interface_faces, cell_neighbors, edge_vertices,
                        edge_vectors, edge_cells)
end

"Build a 2D/3D simplex mesh from one vertex-index vector per cell."
function simplex_geometry(coordinates::AbstractMatrix{<:Real}, cells::AbstractVector{<:AbstractVector{<:Integer}}; region_ids=ones(Int, length(cells)))
    isempty(cells) && throw(ArgumentError("mesh must contain at least one cell"))
    widths = length.(cells)
    all(==(first(widths)), widths) || throw(DimensionMismatch("all simplex cells must have the same vertex count"))
    simplex_geometry(coordinates, hcat((Int.(c) for c in cells)...); region_ids)
end

"""Rebuild all affected geometry/connectivity after cell or interface edits.

Call with the edited coordinates and simplex connectivity; face/edge adjacency,
region interfaces, boundary IDs, and geometric measures are regenerated from
those inputs rather than inherited from the previous mesh.
"""
rebuild_spatial_discretization(coordinates, cells::AbstractMatrix; region_ids=ones(Int, size(cells, 2))) =
    simplex_geometry(coordinates, cells; region_ids)
rebuild_spatial_discretization(coordinates, cells::AbstractVector{<:AbstractVector}; region_ids=ones(Int, length(cells))) =
    simplex_geometry(coordinates, cells; region_ids)

"""Least-squares scalar gradient at cells, optionally using boundary trace values.

`boundary_values` may have one value per face or one per boundary face. Interior
stencils use actual neighboring cell centers; boundary traces add their face
centers to the local least-squares stencil.
"""
function spatial_gradient(mesh::SimplexMeshGeometry, values::AbstractVector{<:Real};
                          boundary_values=nothing, periodic_pairs=NamedTuple[])
    nc, d = length(mesh.cell_measures), mesh.dimension
    length(values) == nc || throw(DimensionMismatch("scalar field needs one value per cell"))
    all(isfinite, values) || throw(ArgumentError("scalar field must be finite"))
    bvals = _boundary_trace_values(mesh, boundary_values)
    offsets = [Vector{Float64}[] for _ in 1:nc]
    differences = [Float64[] for _ in 1:nc]
    paired = falses(length(mesh.face_owner))
    for pair in periodic_pairs
        a, b = pair.face_a, pair.face_b
        1 <= a <= length(paired) && 1 <= b <= length(paired) && a != b &&
            mesh.face_neighbor[a] == mesh.face_neighbor[b] == 0 && !paired[a] && !paired[b] ||
            throw(ArgumentError("invalid periodic gradient face pair"))
        p, n = mesh.face_owner[a], mesh.face_owner[b]
        δ = mesh.cell_centers[:,n] + pair.shift - mesh.cell_centers[:,p]
        push!(offsets[p],δ); push!(differences[p],values[n]-values[p])
        push!(offsets[n],-δ); push!(differences[n],values[p]-values[n])
        paired[a] = paired[b] = true
    end
    for f in eachindex(mesh.face_owner)
        c = mesh.face_owner[f]
        if mesh.face_neighbor[f] == 0 && !paired[f] && bvals[f] !== nothing
            push!(offsets[c],mesh.face_centers[:,f]-mesh.cell_centers[:,c])
            push!(differences[c],bvals[f]-values[c])
        end
    end
    gradients = zeros(Float64, d, nc)
    for c in 1:nc
        dx, dq = offsets[c], differences[c]
        for n in mesh.cell_neighbors[c]
            push!(dx, mesh.cell_centers[:, n] - mesh.cell_centers[:, c])
            push!(dq, Float64(values[n] - values[c]))
        end
        if !isempty(dx)
            A = hcat(dx...)
            weights = [inv(max(norm(view(A, :, j)), eps(Float64))) for j in axes(A, 2)]
            gradients[:, c] .= pinv(transpose(A) .* reshape(weights, :, 1)) * (dq .* weights)
        end
    end
    gradients
end

"Conservative finite-volume divergence of a cell-centered vector field."
function spatial_divergence(mesh::SimplexMeshGeometry, vectors::AbstractMatrix{<:Real}; boundary_values=nothing)
    d, nc = mesh.dimension, length(mesh.cell_measures)
    size(vectors) == (d, nc) || throw(DimensionMismatch("vector field must have size ($d, $nc) (components × cells)"))
    all(isfinite, vectors) || throw(ArgumentError("vector field must be finite"))
    bvals = _boundary_vector_traces(mesh, boundary_values)
    # Reconstruct each component with the same coordinate-aware least-squares
    # gradient used by the scalar operator, then trace to the actual face center.
    gradients = Array{Float64}(undef, d, d, nc)
    for component in 1:d
        traces = Union{Nothing,Float64}[nothing for _ in eachindex(mesh.face_owner)]
        for f in eachindex(mesh.face_owner)
            bvals[f] === nothing || (traces[f] = bvals[f][component])
        end
        gradients[component, :, :] .= spatial_gradient(mesh, view(vectors, component, :);
                                                         boundary_values=traces)
    end
    integrated = zeros(Float64, nc)
    for f in eachindex(mesh.face_owner)
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        vf = if neighbor == 0
            bvals[f] === nothing ?
                Float64.(vectors[:, owner]) .+
                [dot(gradients[component, :, owner], mesh.face_centers[:, f] - mesh.cell_centers[:, owner])
                 for component in 1:d] : bvals[f]
        else
            from_owner = Float64.(vectors[:, owner]) .+
                [dot(gradients[component, :, owner], mesh.face_centers[:, f] - mesh.cell_centers[:, owner])
                 for component in 1:d]
            from_neighbor = Float64.(vectors[:, neighbor]) .+
                [dot(gradients[component, :, neighbor], mesh.face_centers[:, f] - mesh.cell_centers[:, neighbor])
                 for component in 1:d]
            (from_owner + from_neighbor) ./ 2
        end
        flux = dot(vf, mesh.face_area_vectors[:, f])
        integrated[owner] += flux
        neighbor == 0 || (integrated[neighbor] -= flux)
    end
    integrated ./ mesh.cell_measures
end

"""Cell-centered curl reconstructed from least-squares component gradients.

Returns a scalar vector for 2D and a `3 × ncell` vector field for 3D.
"""
function spatial_curl(mesh::SimplexMeshGeometry, vectors::AbstractMatrix{<:Real}; boundary_values=nothing)
    d, nc = mesh.dimension, length(mesh.cell_measures)
    size(vectors) == (d, nc) || throw(DimensionMismatch("vector field must have size ($d, $nc) (components × cells)"))
    all(isfinite, vectors) || throw(ArgumentError("vector field must be finite"))
    bvals = _boundary_vector_traces(mesh, boundary_values)
    G = Array{Float64}(undef, d, d, nc) # component × coordinate × cell
    for component in 1:d
        traces = Union{Nothing,Float64}[nothing for _ in eachindex(mesh.face_owner)]
        for f in eachindex(mesh.face_owner)
            bvals[f] === nothing || (traces[f] = bvals[f][component])
        end
        G[component, :, :] .= spatial_gradient(mesh, view(vectors, component, :); boundary_values=traces)
    end
    if d == 2
        return vec(G[2, 1, :] .- G[1, 2, :])
    end
    curl = zeros(Float64, 3, nc)
    curl[1, :] .= G[3, 2, :] .- G[2, 3, :]
    curl[2, :] .= G[1, 3, :] .- G[3, 1, :]
    curl[3, :] .= G[2, 1, :] .- G[1, 2, :]
    curl
end

function _boundary_trace_values(mesh::SimplexMeshGeometry, boundary_values)
    result = Union{Nothing,Float64}[nothing for _ in eachindex(mesh.face_owner)]
    boundary = findall(==(0), mesh.face_neighbor)
    boundary_values === nothing && return result
    vals = collect(boundary_values)
    if length(vals) == length(mesh.face_owner)
        for f in boundary
            vals[f] === nothing || (result[f] = Float64(vals[f]))
        end
    elseif length(vals) == length(boundary)
        for (k, f) in enumerate(boundary)
            vals[k] === nothing || (result[f] = Float64(vals[k]))
        end
    else
        throw(DimensionMismatch("boundary_values must match all faces or boundary faces"))
    end
    all(v -> v === nothing || isfinite(v), result) || throw(ArgumentError("boundary traces must be finite"))
    result
end

function _boundary_vector_traces(mesh::SimplexMeshGeometry, boundary_values)
    result = Union{Nothing,Vector{Float64}}[nothing for _ in eachindex(mesh.face_owner)]
    boundary = findall(==(0), mesh.face_neighbor)
    boundary_values === nothing && return result
    B = Matrix{Float64}(boundary_values)
    size(B, 1) == mesh.dimension || throw(DimensionMismatch("boundary vector traces need $(mesh.dimension) components"))
    if size(B, 2) == length(mesh.face_owner)
        for f in boundary
            result[f] = B[:, f]
        end
    elseif size(B, 2) == length(boundary)
        for (k, f) in enumerate(boundary)
            result[f] = B[:, k]
        end
    else
        throw(DimensionMismatch("boundary vector traces must match all faces or boundary faces"))
    end
    all(v -> v === nothing || all(isfinite, v), result) || throw(ArgumentError("boundary vector traces must be finite"))
    result
end

function _em_require_finite(label::AbstractString, values)
    all(isfinite, values) || throw(ArgumentError("$label must contain only finite values"))
    nothing
end

"""Normalize oriented segment endpoints to one 6-by-N matrix."""
function em_segments(segments::AbstractMatrix{<:Real})
    if size(segments, 1) == 3 && iseven(size(segments, 2)) && size(segments, 2) > 0
        return vcat(Matrix{Float64}(segments[:, 1:2:end]),
                    Matrix{Float64}(segments[:, 2:2:end]))
    elseif size(segments, 1) == 6 && size(segments, 2) > 0
        return Matrix{Float64}(segments)
    end
    throw(DimensionMismatch("coil segments must be 3×(2N) endpoint columns or a 6×N start/end matrix"))
end

function _em_validate_closed_wire(wire::AbstractMatrix{<:Real})
    _em_require_finite("coil segments", wire)
    wire_extent = maximum(maximum(wire[1:3, :]; dims=2) .-
                          minimum(wire[1:3, :]; dims=2))
    wire_extent > 0 || throw(ArgumentError("coil segments have zero spatial extent"))
    closure_tolerance = 1e-8 * wire_extent
    first_segment = first(axes(wire, 2))
    last_segment = last(axes(wire, 2))
    for segment in axes(wire, 2)
        endpoint = view(wire, 4:6, segment)
        if segment == last_segment
            norm(endpoint .- view(wire, 1:3, first_segment)) <= closure_tolerance ||
                throw(ArgumentError("coil segment group $first_segment:$last_segment is not a closed current loop"))
            continue
        end
        next_start = view(wire, 1:3, segment + 1)
        if norm(endpoint .- next_start) <= closure_tolerance
            continue
        elseif norm(endpoint .- view(wire, 1:3, first_segment)) <= closure_tolerance
            first_segment = segment + 1
        else
            throw(ArgumentError("coil segment $segment neither meets the next segment nor closes its current loop"))
        end
    end
    nothing
end
