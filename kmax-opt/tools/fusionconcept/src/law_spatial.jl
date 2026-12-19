"""Spatial operator typing and ALE finite-volume residuals for simplex meshes."""

function _spatial_loc(type::TypeSpec, location::Symbol, context::String)
    shape = type.physical.shape
    shape.location == location || throw(DimensionMismatch("$context must be located at $location; got $(shape_label(shape))"))
    shape
end

function _spatial_same_space(shapes, context::String)
    spaces = unique(shape.space for shape in shapes)
    length(spaces) == 1 || throw(DimensionMismatch("$context inputs belong to different spatial domains: $(join(spaces, ", "))"))
    first(spaces)
end

function _spatial_vector_dim(shape::FieldShape, context::String)
    length(shape.component_extents) == 1 || throw(DimensionMismatch("$context needs a vector field; got $(shape_label(shape))"))
    only(shape.component_extents)
end

function _spatial_args_type(op::Symbol, args::Vector{TypeSpec}; context::String)
    expected = op in (:spatial_kinetic_boundary_power,:spatial_kinetic_mixing_heat) ? 11 : op == :spatial_balance ? 9 : op == :spatial_pressure_flux_divergence ? 8 : op == :spatial_material_diffusion_energy ? 7 : op == :spatial_work ? 4 : op == :spatial_cell_measures ? 2 : 3
    temporal=op in (:spatial_balance,:spatial_kinetic_boundary_power,:spatial_kinetic_mixing_heat,:spatial_relative_measure_rate) && length(args)==expected+1
    (length(args) == expected || temporal) || throw(ArgumentError("$context $op expects $expected input(s), or one actual implicit step for supported moving operators; got $(length(args))"))
    if temporal
        step=last(args)
        is_global_scalar(step.physical.shape) && unit_compatible(step.physical.unit,parse_si_unit("s")) ||
            throw(ArgumentError("$context moving implicit step must be a global time"))
    end
    if op in (:spatial_cell_measures, :spatial_relative_measure_rate)
        coordinates,connectivity=args[1:2]
        x=_spatial_loc(coordinates,:vertices,context);c=_spatial_loc(connectivity,:cells,context)
        dim=_spatial_vector_dim(x,"$context coordinates")
        _spatial_vector_dim(c,"$context connectivity")==dim+1 || throw(DimensionMismatch("$context simplex dimension differs"))
        space=_spatial_same_space([x,c],context)
        unit_compatible(coordinates.physical.unit,parse_si_unit("m")) && unit_compatible(connectivity.physical.unit,SI_UNITY) ||
            throw(ArgumentError("$context coordinates/connectivity units differ"))
        if op == :spatial_relative_measure_rate
            velocity=args[3];w=_spatial_loc(velocity,:vertices,context)
            _spatial_vector_dim(w,"$context mesh velocity")==dim && w.spatial_extents==x.spatial_extents ||
                throw(DimensionMismatch("$context mesh velocity differs from the coordinates"))
            _spatial_same_space([x,c,w],context)
            unit_compatible(velocity.physical.unit,parse_si_unit("m/s")) || throw(ArgumentError("$context mesh velocity unit differs"))
        end
        unit=op == :spatial_cell_measures ? unit_power(parse_si_unit("m"),dim) : parse_si_unit("1/s")
        return TypedPhysicalType(unit,FieldShape(;space,location=:cells,spatial=c.spatial_extents))
    elseif op == :spatial_vertex_to_cell_mean
        field,coordinates,connectivity=args
        vertex_shape=_spatial_loc(field,:vertices,context)
        coordinate_shape=_spatial_loc(coordinates,:vertices,context)
        cell_shape=_spatial_loc(connectivity,:cells,context)
        dim=_spatial_vector_dim(coordinate_shape,"$context coordinates")
        _spatial_vector_dim(cell_shape,"$context connectivity")==dim+1 ||
            throw(DimensionMismatch("$context connectivity has wrong simplex dimension"))
        _spatial_same_space([vertex_shape,coordinate_shape,cell_shape],context)
        vertex_shape.spatial_extents==coordinate_shape.spatial_extents ||
            throw(DimensionMismatch("$context field and coordinate vertex counts differ"))
        return TypedPhysicalType(field.physical.unit,FieldShape(vertex_shape.component_extents;
            space=vertex_shape.space,location=:cells,spatial=cell_shape.spatial_extents))
    elseif op in (:spatial_gradient, :spatial_divergence, :spatial_curl)
        field, coordinates, connectivity = args
        cell_shape = _spatial_loc(op == :spatial_gradient ? field : field, :cells, context)
        coordinate_shape = _spatial_loc(coordinates, :vertices, context)
        connectivity_shape = _spatial_loc(connectivity, :cells, context)
        dim = _spatial_vector_dim(coordinate_shape, "$context coordinates")
        _spatial_vector_dim(connectivity_shape, "$context connectivity") == dim + 1 ||
            throw(DimensionMismatch("$context connectivity must have $(dim + 1) vertices per simplex"))
        _spatial_same_space([cell_shape, coordinate_shape, connectivity_shape], context)
        unit_m = parse_si_unit("m")
        if op == :spatial_gradient
            isempty(cell_shape.component_extents) || throw(DimensionMismatch("$context scalar gradient requires a scalar cell field"))
            return TypedPhysicalType(unit_divide(field.physical.unit, unit_m),
                FieldShape((dim,); space=cell_shape.space, location=:cells,
                           spatial=cell_shape.spatial_extents))
        end
        _spatial_vector_dim(cell_shape, "$context vector field") == dim ||
            throw(DimensionMismatch("$context vector components must match the $dim-D embedding"))
        if op == :spatial_divergence
            return TypedPhysicalType(unit_divide(field.physical.unit, unit_m),
                FieldShape(; space=cell_shape.space, location=:cells,
                           spatial=cell_shape.spatial_extents))
        end
        curl_shape = dim == 2 ?
            FieldShape(; space=cell_shape.space, location=:cells,
                       spatial=cell_shape.spatial_extents) :
            FieldShape((3,); space=cell_shape.space, location=:cells,
                       spatial=cell_shape.spatial_extents)
        return TypedPhysicalType(unit_divide(field.physical.unit, unit_m), curl_shape)
    elseif op == :spatial_material_diffusion_energy
        number,energy,coordinates,connectivity,diffusivity,bnumber,benergy=args
        n=_spatial_loc(number,:cells,context);e=_spatial_loc(energy,:cells,context)
        x=_spatial_loc(coordinates,:vertices,context);c=_spatial_loc(connectivity,:cells,context)
        d=_spatial_loc(diffusivity,:cells,context);bn=_spatial_loc(bnumber,:faces,context);be=_spatial_loc(benergy,:faces,context)
        dim=_spatial_vector_dim(x,"$context coordinates")
        all(s->isempty(s.component_extents),(n,e,d,bn,be)) || throw(DimensionMismatch("$context inputs must be scalar fields"))
        _spatial_vector_dim(c,"$context connectivity")==dim+1 || throw(DimensionMismatch("$context simplex dimension differs"))
        n.spatial_extents==e.spatial_extents==c.spatial_extents==d.spatial_extents && bn.spatial_extents==be.spatial_extents ||
            throw(DimensionMismatch("$context cell or face extents differ"))
        space=_spatial_same_space([n,e,x,c,d,bn,be],context)
        for (t,unit) in ((number,"1/m^3"),(energy,"J/m^3"),(coordinates,"m"),(connectivity,"1"),
                         (diffusivity,"m^2/s"),(bnumber,"1/m^3"),(benergy,"J/m^3"))
            unit_compatible(t.physical.unit,parse_si_unit(unit)) || throw(ArgumentError("$context requires $unit inputs"))
        end
        return TypedPhysicalType(parse_si_unit("W/m^3"),FieldShape(;space,location=:cells,spatial=n.spatial_extents))
    elseif op in (:spatial_kinetic_mixing_heat,:spatial_kinetic_boundary_power)
        number,momentum,coordinates,connectivity,velocity,mesh_velocity,number_diffusion,momentum_diffusion,ionmass=args[1:9]
        n=_spatial_loc(number,:cells,context);p=_spatial_loc(momentum,:cells,context)
        x=_spatial_loc(coordinates,:vertices,context);c=_spatial_loc(connectivity,:cells,context)
        u=_spatial_loc(velocity,:cells,context);w=_spatial_loc(mesh_velocity,:vertices,context)
        dn=_spatial_loc(number_diffusion,:cells,context);dp=_spatial_loc(momentum_diffusion,:cells,context)
        dim=_spatial_vector_dim(x,"$context coordinates")
        isempty(n.component_extents) && isempty(dn.component_extents) && isempty(dp.component_extents) || throw(DimensionMismatch("$context density/diffusivities must be scalar"))
        all(s->_spatial_vector_dim(s,context)==dim,(p,u,w)) || throw(DimensionMismatch("$context vectors do not match the mesh"))
        _spatial_vector_dim(c,"$context connectivity")==dim+1 || throw(DimensionMismatch("$context simplex dimension differs"))
        n.spatial_extents==p.spatial_extents==u.spatial_extents==c.spatial_extents==dn.spatial_extents==dp.spatial_extents ||
            throw(DimensionMismatch("$context cell extents differ"))
        x.spatial_extents==w.spatial_extents || throw(DimensionMismatch("$context vertex extents differ"))
        is_global_scalar(ionmass.physical.shape) || throw(DimensionMismatch("$context effective ion mass must be scalar"))
        space=_spatial_same_space([n,p,x,c,u,w,dn,dp],context)
        for (t,unit) in ((number,"1/m^3"),(momentum,"kg/(m^2 s)"),(coordinates,"m"),(connectivity,"1"),
                         (velocity,"m/s"),(mesh_velocity,"m/s"),(number_diffusion,"m^2/s"),(momentum_diffusion,"m^2/s"),(ionmass,"kg"))
            unit_compatible(t.physical.unit,parse_si_unit(unit)) || throw(ArgumentError("$context requires $unit inputs"))
        end
        bn=_spatial_loc(args[10],:faces,context);bm=_spatial_loc(args[11],:faces,context)
        isempty(bn.component_extents) && _spatial_vector_dim(bm,"$context boundary momentum")==dim && bn.spatial_extents==bm.spatial_extents ||
            throw(DimensionMismatch("$context boundary traces differ"))
        _spatial_same_space([n,bn,bm],context)
        unit_compatible(args[10].physical.unit,parse_si_unit("1/m^3")) &&
            unit_compatible(args[11].physical.unit,parse_si_unit("kg/(m^2 s)")) || throw(ArgumentError("$context boundary units differ"))
        return TypedPhysicalType(parse_si_unit("W/m^3"),FieldShape(;space,location=:cells,spatial=n.spatial_extents))
    elseif op == :spatial_pressure_flux_divergence
        pressure,velocity,coordinates,connectivity,bpressure,bmomentum,bnumber,ionmass=args
        p=_spatial_loc(pressure,:cells,context);u=_spatial_loc(velocity,:cells,context)
        x=_spatial_loc(coordinates,:vertices,context);c=_spatial_loc(connectivity,:cells,context)
        bp=_spatial_loc(bpressure,:faces,context);bm=_spatial_loc(bmomentum,:faces,context)
        bn=_spatial_loc(bnumber,:faces,context)
        dim=_spatial_vector_dim(x,"$context coordinates")
        isempty(p.component_extents) && isempty(bp.component_extents) && isempty(bn.component_extents) || throw(DimensionMismatch("$context pressures and particle density must be scalar"))
        _spatial_vector_dim(u,"$context velocity")==dim && _spatial_vector_dim(bm,"$context boundary momentum")==dim ||
            throw(DimensionMismatch("$context velocity components differ from the mesh"))
        _spatial_vector_dim(c,"$context connectivity")==dim+1 || throw(DimensionMismatch("$context simplex dimension differs"))
        p.spatial_extents==u.spatial_extents==c.spatial_extents && bp.spatial_extents==bm.spatial_extents==bn.spatial_extents ||
            throw(DimensionMismatch("$context pressure/velocity extents differ"))
        is_global_scalar(ionmass.physical.shape) || throw(DimensionMismatch("$context effective ion mass must be scalar"))
        space=_spatial_same_space([p,u,x,c,bp,bm,bn],context)
        for (t,unit) in ((pressure,"Pa"),(velocity,"m/s"),(coordinates,"m"),(connectivity,"1"),
                         (bpressure,"Pa"),(bmomentum,"kg/(m^2 s)"),(bnumber,"1/m^3"),(ionmass,"kg"))
            unit_compatible(t.physical.unit,parse_si_unit(unit)) || throw(ArgumentError("$context requires $unit inputs"))
        end
        return TypedPhysicalType(parse_si_unit("W/m^3"),FieldShape(;space,location=:cells,spatial=p.spatial_extents))
    elseif op == :spatial_balance
        field, rate, coordinates, connectivity, velocity, mesh_velocity,
            diffusivity, source, boundary_values = args[1:9]
        qshape = _spatial_loc(field, :cells, context)
        _spatial_loc(rate, :cells, context)
        xshape = _spatial_loc(coordinates, :vertices, context)
        cshape = _spatial_loc(connectivity, :cells, context)
        ushape = _spatial_loc(velocity, :cells, context)
        wshape = _spatial_loc(mesh_velocity, :vertices, context)
        dshape = _spatial_loc(diffusivity, :cells, context)
        sshape = _spatial_loc(source, :cells, context)
        bshape = _spatial_loc(boundary_values, :faces, context)
        dim = _spatial_vector_dim(xshape, "$context coordinates")
        _spatial_vector_dim(cshape, "$context connectivity") == dim + 1 ||
            throw(DimensionMismatch("$context connectivity must have $(dim + 1) vertices per simplex"))
        _spatial_vector_dim(ushape, "$context flow velocity") == dim ||
            throw(DimensionMismatch("$context flow velocity must have $dim components"))
        _spatial_vector_dim(wshape, "$context mesh velocity") == dim ||
            throw(DimensionMismatch("$context mesh velocity must have $dim components"))
        qshape.component_extents == rate.physical.shape.component_extents ||
            throw(DimensionMismatch("$context field and rate component extents differ"))
        qshape.component_extents == bshape.component_extents ||
            throw(DimensionMismatch("$context field and open-boundary trace component extents differ"))
        isempty(dshape.component_extents) ||
            throw(DimensionMismatch("$context diffusivity must be a scalar cell field"))
        sshape.component_extents == qshape.component_extents ||
            throw(DimensionMismatch("$context source component extents must match the transported field"))
        space = _spatial_same_space([qshape, xshape, cshape, ushape, wshape, dshape,
                                     sshape, bshape], context)
        unit_compatible(rate.physical.unit,
                        unit_divide(field.physical.unit, parse_si_unit("s"))) ||
            throw(ArgumentError("$context rate unit must be field/time"))
        unit_compatible(coordinates.physical.unit, parse_si_unit("m")) ||
            throw(ArgumentError("$context coordinates must have length units"))
        unit_compatible(connectivity.physical.unit, SI_UNITY) ||
            throw(ArgumentError("$context connectivity must be dimensionless vertex indices"))
        unit_compatible(velocity.physical.unit, parse_si_unit("m/s")) ||
            throw(ArgumentError("$context flow velocity must have length/time units"))
        unit_compatible(mesh_velocity.physical.unit, parse_si_unit("m/s")) ||
            throw(ArgumentError("$context mesh velocity must have length/time units"))
        unit_compatible(diffusivity.physical.unit, parse_si_unit("m^2/s")) ||
            throw(ArgumentError("$context diffusivity must have area/time units"))
        unit_compatible(source.physical.unit,
                        unit_divide(field.physical.unit, parse_si_unit("s"))) ||
            throw(ArgumentError("$context source must have field/time units"))
        unit_compatible(boundary_values.physical.unit, field.physical.unit) ||
            throw(ArgumentError("$context boundary trace unit must match the field"))
        out_unit = unit_multiply(field.physical.unit,
                                 unit_divide(unit_power(parse_si_unit("m"), dim), parse_si_unit("s")))
        return TypedPhysicalType(out_unit,
            FieldShape(qshape.component_extents; space, location=:cells,
                       spatial=qshape.spatial_extents))
    else # spatial_work
        pressure, coordinates, connectivity, mesh_velocity = args
        pshape = _spatial_loc(pressure, :cells, context)
        xshape = _spatial_loc(coordinates, :vertices, context)
        cshape = _spatial_loc(connectivity, :cells, context)
        wshape = _spatial_loc(mesh_velocity, :vertices, context)
        dim = _spatial_vector_dim(xshape, "$context coordinates")
        isempty(pshape.component_extents) || throw(DimensionMismatch("$context pressure must be scalar at cells"))
        _spatial_vector_dim(cshape, "$context connectivity") == dim + 1 ||
            throw(DimensionMismatch("$context connectivity must have $(dim + 1) vertices per simplex"))
        _spatial_vector_dim(wshape, "$context mesh velocity") == dim ||
            throw(DimensionMismatch("$context mesh velocity must have $dim components"))
        space = _spatial_same_space([pshape, xshape, cshape, wshape], context)
        unit_compatible(coordinates.physical.unit, parse_si_unit("m")) ||
            throw(ArgumentError("$context coordinates must have length units"))
        unit_compatible(mesh_velocity.physical.unit, parse_si_unit("m/s")) ||
            throw(ArgumentError("$context mesh velocity must have length/time units"))
        unit_compatible(pressure.physical.unit, parse_si_unit("Pa")) ||
            throw(ArgumentError("$context pressure must have pressure units"))
        unit_compatible(connectivity.physical.unit, SI_UNITY) ||
            throw(ArgumentError("$context connectivity must be dimensionless vertex indices"))
        return TypedPhysicalType(unit_multiply(pressure.physical.unit,
                                                unit_divide(unit_power(parse_si_unit("m"), dim), parse_si_unit("s"))),
            FieldShape(; space, location=:cells, spatial=pshape.spatial_extents))
    end
end

_is_spatial_ast(op::Symbol) = op in (:spatial_gradient, :spatial_divergence,
    :spatial_curl, :spatial_balance, :spatial_work, :spatial_vertex_to_cell_mean,
    :spatial_pressure_flux_divergence, :spatial_kinetic_mixing_heat, :spatial_kinetic_boundary_power,
    :spatial_material_diffusion_energy, :spatial_cell_measures, :spatial_relative_measure_rate)

function _spatial_convert(value, from::SIUnit, to::SIUnit)
    factor = unit_conversion_factor(from, to)
    value isa Number ? factor * Float64(value) : factor .* value
end

function _spatial_declared_type(op::HyperOperator, node_id::String, node::ASTNode,
                                args::Vector{TypeSpec})
    inferred = _spatial_args_type(node.op, args; context="$(op.id).$node_id")
    declared_unit = parse_si_unit(node.unit)
    unit_compatible(inferred.unit, declared_unit) ||
        throw(ArgumentError("AST node $(op.id).$node_id declares unit $(node.unit), incompatible with spatial operator output $(inferred.unit)"))
    node.shape == inferred.shape.location ||
        throw(DimensionMismatch("AST node $(op.id).$node_id declares shape $(node.shape), inferred spatial location $(inferred.shape.location)"))
    TypeSpec(node.unit, node.shape, inferred)
end

_face_key(face) = Tuple(sort!(Int.(collect(face))))

_spatial_trace_matrix(raw) = raw isa AbstractMatrix ? Matrix{Float64}(raw) :
    reduce(vcat, (reshape(Float64.(collect(row)), 1, :) for row in raw))

function spatial_boundary_map(mesh::SimplexMeshGeometry, metadata::AbstractDict)
    face_lookup = Dict(_face_key(view(mesh.face_vertices, :, f)) => f for f in eachindex(mesh.face_owner))
    kinds = fill(:wall, length(mesh.face_owner))
    declared = get(metadata, "boundary_faces", Any[])
    kind_names = String.(get(metadata, "boundary_kinds", String[]))
    length(declared) == length(kind_names) ||
        throw(DimensionMismatch("boundary_faces and boundary_kinds must have the same length"))
    seen = Set{Int}()
    for (face, kind) in zip(declared, kind_names)
        key = _face_key(face)
        haskey(face_lookup, key) || throw(ArgumentError("boundary declaration $key is not a mesh facet"))
        f = face_lookup[key]
        mesh.face_neighbor[f] == 0 || throw(ArgumentError("boundary declaration $key names an internal face"))
        kind in ("open", "wall", "periodic") || throw(ArgumentError("unsupported boundary kind '$kind' on $key"))
        kinds[f] = Symbol(kind)
        push!(seen, f)
    end
    actual = Set(findall(==(0), mesh.face_neighbor))
    seen == actual || throw(ArgumentError("boundary declarations cover $(length(seen)) of $(length(actual)) external faces"))
    pairs = NamedTuple{(:face_a,:face_b,:shift),Tuple{Int,Int,Vector{Float64}}}[]
    used = Set{Int}()
    for pair in get(metadata, "periodic_pairs", Any[])
        ka, kb = _face_key(pair["face_a"]), _face_key(pair["face_b"])
        haskey(face_lookup, ka) && haskey(face_lookup, kb) ||
            throw(ArgumentError("periodic pair $ka ↔ $kb references a missing face"))
        fa, fb = face_lookup[ka], face_lookup[kb]
        fa != fb || throw(ArgumentError("periodic pair cannot connect a face to itself"))
        mesh.face_neighbor[fa] == 0 && mesh.face_neighbor[fb] == 0 ||
            throw(ArgumentError("periodic pair must connect two boundary faces"))
        if fa in used || fb in used
            throw(ArgumentError("periodic faces must be paired one-to-one"))
        end
        kinds[fa] == :periodic && kinds[fb] == :periodic ||
            throw(ArgumentError("periodic pair faces must both declare periodic boundary kind"))
        shift = Float64.(get(pair, "image_shift", mesh.face_centers[:, fa] - mesh.face_centers[:, fb]))
        length(shift) == mesh.dimension || throw(DimensionMismatch("periodic image_shift must have $(mesh.dimension) components"))
        norm(mesh.face_centers[:, fb] + shift - mesh.face_centers[:, fa]) <= 1e-8 * max(1, norm(mesh.face_centers[:, fa])) ||
            throw(ArgumentError("periodic image_shift does not align the paired face centers"))
        abs(mesh.face_measures[fa] - mesh.face_measures[fb]) <= 1e-8 * max(1, mesh.face_measures[fa]) ||
            throw(ArgumentError("periodic pair faces have unequal geometric measures"))
        dot(mesh.face_area_vectors[:, fa], mesh.face_area_vectors[:, fb]) < 0 ||
            throw(ArgumentError("periodic pair outward normals must oppose"))
        push!(pairs, (face_a=fa, face_b=fb, shift=shift))
        push!(used, fa); push!(used, fb)
    end
    for f in actual
        kinds[f] == :periodic && !(f in used) && throw(ArgumentError("periodic boundary face $(collect(_face_key(view(mesh.face_vertices, :, f)))) has no partner"))
    end
    kinds, pairs, face_lookup
end

function _spatial_vertex_face_velocity(mesh::SimplexMeshGeometry, velocity::AbstractMatrix, face::Int)
    vec(sum(velocity[:, mesh.face_vertices[:, face]]; dims=2)) ./ mesh.dimension
end

function _spatial_geometry_trace(mesh::SimplexMeshGeometry)
    Dict{String,Any}(
        "cell_regions" => mesh.region_ids,
        "cell_measures" => mesh.cell_measures,
        "face_vertices" => mesh.face_vertices,
        "face_owner" => mesh.face_owner,
        "face_neighbor" => mesh.face_neighbor,
        "face_area_vectors" => mesh.face_area_vectors,
        "boundary_faces" => mesh.boundary_faces,
        "material_interface_faces" => mesh.material_interface_faces,
        "edge_vertices" => mesh.edge_vertices,
        "edge_vectors" => mesh.edge_vectors,
        "edge_cells" => mesh.edge_cells,
    )
end

function _spatial_cell_components(value, components::Tuple, ncell::Int, context::String)
    if isempty(components)
        value isa AbstractVector && length(value) == ncell || throw(DimensionMismatch("$context must have $ncell cell values"))
        return reshape(Float64.(value), 1, ncell)
    end
    length(components) == 1 || throw(DimensionMismatch("$context currently supports scalar or vector fields"))
    size(value) == (only(components), ncell) ||
        throw(DimensionMismatch("$context must have size ($(only(components)), $ncell)"))
    Matrix{Float64}(value)
end

function spatial_boundary_components(value, components::Tuple, nface::Int, context::String)
    if isempty(components)
        value isa AbstractVector && length(value) == nface || throw(DimensionMismatch("$context must have $nface face values"))
        return reshape(Float64.(value), 1, nface)
    end
    length(components) == 1 || throw(DimensionMismatch("$context currently supports scalar or vector fields"))
    size(value) == (only(components), nface) ||
        throw(DimensionMismatch("$context must have size ($(only(components)), $nface)"))
    Matrix{Float64}(value)
end

"Assemble conservative ALE advection/diffusion, storage, source, and boundary exchange." 
function spatial_balance(mesh::SimplexMeshGeometry, field, field_rate, velocity,
                         mesh_velocity, diffusivity, source, boundary_values;
                         boundary_kinds=fill(:wall, length(mesh.face_owner)), periodic_pairs=NamedTuple[],
                         implicit_motion=nothing)
    nc, nf, d = length(mesh.cell_measures), length(mesh.face_owner), mesh.dimension
    q = _spatial_cell_components(field, field isa AbstractVector ? () : (size(field, 1),), nc, "field")
    qdot = _spatial_cell_components(field_rate, field isa AbstractVector ? () : (size(field, 1),), nc, "field rate")
    u = Matrix{Float64}(velocity); wv = Matrix{Float64}(mesh_velocity)
    size(u) == (d, nc) || throw(DimensionMismatch("flow velocity must be dimension × cell"))
    size(wv) == size(mesh.coordinates) || throw(DimensionMismatch("mesh velocity must be dimension × vertex"))
    D = Float64.(vec(diffusivity)); src = _spatial_cell_components(source, field isa AbstractVector ? () : (size(field, 1),), nc, "source")
    bq = spatial_boundary_components(boundary_values, field isa AbstractVector ? () : (size(field, 1),), nf, "boundary values")
    length(D) == nc || throw(DimensionMismatch("diffusivity needs one value per cell"))
    all(isfinite, D) && all(>=(0), D) || throw(ArgumentError("cell diffusivity must be finite and nonnegative"))
    all(isfinite, u) && all(isfinite, wv) || throw(ArgumentError("physical and mesh velocities must be finite"))
    all(isfinite, q) && all(isfinite, qdot) && all(isfinite, src) && all(isfinite, bq) ||
        throw(ArgumentError("field, rate, source, and boundary traces must be finite"))
    length(boundary_kinds) == nf || throw(DimensionMismatch("boundary kind table must match the mesh face count"))
    gradients = if any(>(0), D)
        [spatial_gradient(mesh, view(q,i,:); periodic_pairs,
             boundary_values=[boundary_kinds[f] == :open ? bq[i,f] : nothing for f in 1:nf])
         for i in axes(q,1)]
    else
        Matrix{Float64}[]
    end

    swept_faces=implicit_motion===nothing ?
        [dot(_spatial_vertex_face_velocity(mesh,wv,f),mesh.face_area_vectors[:,f]) for f in 1:nf] :
        Float64.(implicit_motion.face_sweep_rate)
    length(swept_faces)==nf || throw(DimensionMismatch("actual swept-face count differs"))
    volume_rate = zeros(Float64, nc)
    for f in 1:nf
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        volume_rate[owner] += swept_faces[f]
        neighbor == 0 || (volume_rate[neighbor] -= swept_faces[f])
    end
    old_measures=implicit_motion===nothing ? mesh.cell_measures : implicit_motion.old_measures
    if implicit_motion!==nothing
        volume_rate=Float64.(implicit_motion.finite_measure_rate)
    end
    storage = qdot .* reshape(old_measures, 1, :) .+
              q .* reshape(volume_rate, 1, :)
    integrated_source = src .* reshape(mesh.cell_measures, 1, :)
    residual = storage .- integrated_source
    face_flux = zeros(Float64, size(q, 1), nf)
    relative_advection_flux = zeros(Float64, size(q, 1), nf)
    processed = falses(nf)
    open_flux = zeros(Float64, size(q, 1))
    periodic_flux = zeros(Float64, size(q, 1))
    internal_flux = zeros(Float64, size(q, 1))
    internal_cancellation = 0.0
    material_interfaces = 0

    function apply_flux!(owner::Int, neighbor::Int, flux, face::Int; count=:internal)
        face_flux[:, face] .= flux
        residual[:, owner] .+= flux
        if neighbor != 0
            residual[:, neighbor] .-= flux
            # This is the signed global contribution of the owner/neighbor pair.
            internal_cancellation += sum(flux .- flux)
        elseif count == :open
            open_flux .+= flux
        end
        count == :periodic && (periodic_flux .+= flux)
        if count == :internal
            internal_flux .+= flux
        end
        nothing
    end

    function internal_face_flux(face::Int, owner::Int, neighbor::Int, shifted_neighbor_center)
        area_vector = mesh.face_area_vectors[:, face]
        area = norm(area_vector); normal = area_vector ./ area
        displacement = shifted_neighbor_center - mesh.cell_centers[:, owner]
        distance = dot(displacement, normal)
        distance > 128eps(max(1.0, norm(mesh.cell_centers[:, owner]))) ||
            throw(ArgumentError("face $face has nonpositive owner-to-neighbor normal distance"))
        Dp, Dn = D[owner], D[neighbor]
        Df = Dp + Dn == 0 ? 0.0 : 2Dp * Dn / (Dp + Dn)
        uf = (u[:, owner] + u[:, neighbor]) ./ 2
        rel = implicit_motion===nothing ? dot(uf-_spatial_vertex_face_velocity(mesh,wv,face),area_vector) :
                                          dot(uf,area_vector)-swept_faces[face]
        upwind = rel >= 0 ? q[:, owner] : q[:, neighbor]
        advective = upwind .* rel
        qn = (q[:, neighbor] .- q[:, owner]) ./ distance
        if Df > 0
            transverse = normal - displacement/distance
            for (i,g) in enumerate(gradients)
                qn[i] += dot((view(g,:,owner) + view(g,:,neighbor))/2,transverse)
            end
        end
        advective .- Df .* qn .* area, advective
    end

    for pair in periodic_pairs
        fa, fb, shift = pair.face_a, pair.face_b, pair.shift
        owner, neighbor = mesh.face_owner[fa], mesh.face_owner[fb]
        flux, advective = internal_face_flux(fa, owner, neighbor,
                                             mesh.cell_centers[:, neighbor] .+ shift)
        # Periodic geometry and motion must agree at the paired trace.
        norm(mesh.face_area_vectors[:, fa] + mesh.face_area_vectors[:, fb]) <= 1e-7 * max(1, mesh.face_measures[fa]) ||
            throw(ArgumentError("periodic face area vectors do not cancel"))
        wa, wb = _spatial_vertex_face_velocity(mesh, wv, fa), _spatial_vertex_face_velocity(mesh, wv, fb)
        norm(wa - wb) <= 1e-7 * max(1, norm(wa), norm(wb)) ||
            throw(ArgumentError("periodic boundary mesh velocities do not match"))
        if implicit_motion!==nothing
            sweep_defect=abs(swept_faces[fa]+swept_faces[fb])
            sweep_limit=1e-10*max(abs(swept_faces[fa]),abs(swept_faces[fb]),1e-12)
            # Opposite area vectors are independently formed from floating
            # coordinates. Their dot products can leave a near-zero residue
            # even for exactly matching paired velocities. Bound only the
            # arithmetic roundoff using the actual face speeds and areas;
            # the original relative criterion and all geometry/GCL checks stay.
            sweep_roundoff=64eps(Float64)*(norm(wa)*mesh.face_measures[fa]+norm(wb)*mesh.face_measures[fb])
            sweep_defect<=sweep_limit+sweep_roundoff ||
                throw(ArgumentError("periodic moving face sweeps do not cancel: defect=$sweep_defect, relative_limit=$sweep_limit, roundoff_bound=$sweep_roundoff"))
        end
        apply_flux!(owner, neighbor, flux, fa; count=:periodic)
        face_flux[:, fb] .= -flux
        relative_advection_flux[:, fa] .= advective
        relative_advection_flux[:, fb] .= -advective
        processed[fa] = true; processed[fb] = true
    end

    for f in 1:nf
        processed[f] && continue
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        if neighbor != 0
            flux, advective = internal_face_flux(f, owner, neighbor,
                                                 mesh.cell_centers[:, neighbor])
            mesh.region_ids[owner] != mesh.region_ids[neighbor] && (material_interfaces += 1)
            apply_flux!(owner, neighbor, flux, f; count=:internal)
            relative_advection_flux[:, f] .= advective
        elseif boundary_kinds[f] == :open
            area_vector = mesh.face_area_vectors[:, f]; area = norm(area_vector)
            normal = area_vector ./ area
            displacement = mesh.face_centers[:, f] - mesh.cell_centers[:, owner]
            dface = dot(displacement, normal)
            dface > 0 || throw(ArgumentError("boundary face $f lies behind its owner cell"))
            relative = implicit_motion===nothing ? dot(u[:,owner]-_spatial_vertex_face_velocity(mesh,wv,f),area_vector) :
                                                  dot(u[:,owner],area_vector)-swept_faces[f]
            qface = relative >= 0 ? q[:, owner] : bq[:, f]
            Dp = D[owner]
            advective = qface .* relative
            qn = (bq[:, f] .- q[:, owner]) ./ dface
            if Dp > 0
                transverse = normal - displacement/dface
                for (i,g) in enumerate(gradients)
                    qn[i] += dot(view(g,:,owner),transverse)
                end
            end
            flux = advective .- Dp .* qn .* area
            apply_flux!(owner, 0, flux, f; count=:open)
            relative_advection_flux[:, f] .= advective
        elseif boundary_kinds[f] == :wall
            processed[f] = true
        elseif boundary_kinds[f] != :periodic
            throw(ArgumentError("unsupported boundary kind $(boundary_kinds[f]) at face $f"))
        else
            throw(ArgumentError("periodic face $f is not in a declared periodic pair"))
        end
        processed[f] = true
    end

    result = field isa AbstractVector ? vec(residual) : residual
    diagnostics = Dict{String,Any}(
        "cell_measures" => mesh.cell_measures,
        "cell_measure_rate" => volume_rate,
        "face_flux_integrals" => face_flux,
        "relative_advection_flux_integrals" => relative_advection_flux,
        "open_boundary_flux_total" => open_flux,
        "periodic_seam_flux" => periodic_flux,
        "internal_exchange_sum" => internal_cancellation,
        "internal_face_flux_total" => internal_flux,
        "material_interface_count" => material_interfaces,
        "total_open_flux" => sum(open_flux),
        "integrated_source" => vec(sum(integrated_source; dims=2)),
        "global_storage" => vec(sum(storage; dims=2)),
        "global_residual" => vec(sum(residual; dims=2)),
        "external_balance_defect" => vec(sum(residual; dims=2)) .-
            vec(sum(storage; dims=2)) .+ vec(sum(integrated_source; dims=2)) .- open_flux,
        "geometric_conservation_error" => volume_rate .- [
            sum((swept_faces[f]
                 for f in eachindex(mesh.face_owner) if mesh.face_owner[f] == c); init=0.0) -
            sum((swept_faces[f]
                 for f in eachindex(mesh.face_owner) if mesh.face_neighbor[f] == c); init=0.0)
            for c in 1:nc],
    )
    if implicit_motion!==nothing
        diagnostics["previous_cell_measures"]=copy(old_measures)
        diagnostics["implicit_face_sweep_rate"]=copy(swept_faces)
        diagnostics["implicit_motion_step_s"]=Float64(implicit_motion.dt)
    end
    result, diagnostics
end

function spatial_boundary_work(mesh::SimplexMeshGeometry, pressure, mesh_velocity;
                               boundary_kinds=fill(:wall, length(mesh.face_owner)))
    p = Float64.(vec(pressure)); length(p) == length(mesh.cell_measures) ||
        throw(DimensionMismatch("pressure needs one value per cell"))
    size(mesh_velocity) == size(mesh.coordinates) || throw(DimensionMismatch("mesh velocity must be dimension × vertex"))
    work = zeros(Float64, length(mesh.cell_measures))
    for f in eachindex(mesh.face_owner)
        mesh.face_neighbor[f] == 0 || continue
        boundary_kinds[f] == :periodic && continue
        owner = mesh.face_owner[f]
        wf = _spatial_vertex_face_velocity(mesh, mesh_velocity, f)
        # Positive result is pressure work delivered to the field inside the domain.
        work[owner] -= p[owner] * dot(wf, mesh.face_area_vectors[:, f])
    end
    work, Dict{String,Any}("boundary_pressure_work_by_cell" => work,
                            "boundary_pressure_work_total" => sum(work))
end

"""Move a simplex mesh linearly in time and verify the finite-step GCL.

The face sweep uses Simpson integration of the oriented area vector over the
step (exact for linearly moving 2D/3D simplex vertices). The signed sum of face
sweeps for each cell must match its geometric measure change.
"""
function spatial_motion_update(mesh::SimplexMeshGeometry,
                               vertex_velocity::AbstractMatrix{<:Real}, dt::Real)
    size(vertex_velocity) == size(mesh.coordinates) ||
        throw(DimensionMismatch("vertex velocity must match dimension × vertex coordinates"))
    isfinite(dt) && dt > 0 || throw(ArgumentError("motion step must be finite and positive"))
    W = Matrix{Float64}(vertex_velocity)
    all(isfinite, W) || throw(ArgumentError("vertex velocity must be finite"))
    X0 = mesh.coordinates
    Xh = X0 .+ (Float64(dt) / 2) .* W
    X1 = X0 .+ Float64(dt) .* W
    mid = simplex_geometry(Xh, mesh.cells; region_ids=mesh.region_ids)
    next = simplex_geometry(X1, mesh.cells; region_ids=mesh.region_ids)
    face_sweep_rate = zeros(Float64, length(mesh.face_owner))
    swept_by_cell = zeros(Float64, length(mesh.cell_measures))
    for f in eachindex(mesh.face_owner)
        wf = _spatial_vertex_face_velocity(mesh, W, f)
        area_time_average = (mesh.face_area_vectors[:, f] .+
                             4 .* mid.face_area_vectors[:, f] .+
                             next.face_area_vectors[:, f]) ./ 6
        face_sweep_rate[f] = dot(wf, area_time_average)
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        swept_by_cell[owner] += face_sweep_rate[f]
        neighbor == 0 || (swept_by_cell[neighbor] -= face_sweep_rate[f])
    end
    finite_measure_rate = (next.cell_measures .- mesh.cell_measures) ./ Float64(dt)
    error = finite_measure_rate .- swept_by_cell
    scale = max(maximum(abs, finite_measure_rate; init=0.0),
                maximum(abs, swept_by_cell; init=0.0), 1.0)
    # The finite-difference volume rate subtracts two O(V) values. At short
    # time steps its roundoff grows like eps(V)/dt, even when the Simpson face
    # sweep is exact for the linear vertex motion.
    volume_scale = max(maximum(abs, mesh.cell_measures; init=0.0),
                       maximum(abs, next.cell_measures; init=0.0))
    roundoff_budget = 16eps(Float64) * volume_scale / Float64(dt)
    maximum(abs, error; init=0.0) <= max(1e-10 * scale, roundoff_budget) ||
        throw(ArgumentError("finite-step geometric conservation failed: max defect $(maximum(abs, error))"))
    (mesh=next, old_measures=copy(mesh.cell_measures), new_measures=copy(next.cell_measures),
     finite_measure_rate=finite_measure_rate, swept_measure_rate=swept_by_cell,
     face_sweep_rate=face_sweep_rate, gcl_error=error)
end

"""Recover an implicit step's previous mesh and its actual swept faces.

The vertex state rate is the backward-Euler displacement divided by the
declared step; linear interpolation between the two actual endpoints defines
the discrete face sweep. The existing Simpson geometric-conservation check
remains mandatory.
"""
function _spatial_backward_motion(mesh::SimplexMeshGeometry,velocity::AbstractMatrix,dt::Real)
    isfinite(dt) && dt>0 || throw(ArgumentError("moving implicit step must be positive"))
    size(velocity)==size(mesh.coordinates) || throw(DimensionMismatch("moving implicit vertex rate differs from coordinates"))
    previous=simplex_geometry(mesh.coordinates.-Float64(dt).*velocity,mesh.cells;region_ids=mesh.region_ids)
    update=spatial_motion_update(previous,velocity,dt)
    previous.face_owner==mesh.face_owner && previous.face_neighbor==mesh.face_neighbor ||
        throw(ArgumentError("moving implicit topology changed within the step"))
    maximum(abs,update.mesh.coordinates.-mesh.coordinates;init=0.0)<=
        32eps(Float64)*max(maximum(abs,mesh.coordinates;init=0.0),1.0) ||
        throw(ArgumentError("moving implicit endpoints do not reconstruct the current mesh"))
    merge(update,(dt=Float64(dt),))
end

"""Find a vertex-position differential state and report a finite-step mesh update."""
function spatial_motion_update(candidate::Candidate, index::StateIndex,
                               y::AbstractVector{<:Real}, ydot::AbstractVector{<:Real}, dt::Real)
    incoming = _split_inputs(candidate)
    for block in index.blocks
        block.role == :differential || continue
        position_op = candidate.operators[block.operator_id]
        position_type = position_op.outputs["value"].type
        position_shape = position_type.physical.shape
        position_shape.location == :vertices || continue
        unit_compatible(position_type.physical.unit, parse_si_unit("m")) || continue
        block.rate_range === nothing && continue
        coordinates = reshape(Float64.(y[block.value_range]), size(position_op.outputs["value"].value)) .*
                      unit_conversion_factor(position_type.physical.unit, parse_si_unit("m"))
        rate_unit = position_op.outputs["rate"].type.physical.unit
        velocity = reshape(Float64.(ydot[block.rate_range]), size(position_op.outputs["rate"].value === nothing ? coordinates : position_op.outputs["rate"].value)) .*
                   unit_conversion_factor(rate_unit, parse_si_unit("m/s"))
        for equation in values(candidate.operators)
            equation.kind == :equation || continue
            any(node.op in (:spatial_balance, :spatial_gradient, :spatial_divergence,
                            :spatial_curl, :spatial_work) for node in values(equation.ast)) || continue
            coordinate_port = nothing
            connectivity_port = nothing
            for node in values(equation.ast)
                node.op in (:spatial_balance, :spatial_gradient, :spatial_divergence,
                            :spatial_curl, :spatial_work) || continue
                ci = node.op in (:spatial_gradient, :spatial_divergence, :spatial_curl, :spatial_work) ? 2 : 3
                ki = ci + 1
                coordinate_port = strip(node.args[ci], '\$')
                connectivity_port = strip(node.args[ki], '\$')
                break
            end
            coordinate_port === nothing && continue
            coordinate_ref = incoming[(equation.id, coordinate_port)]
            coordinate_ref.operator == block.operator_id || continue
            connectivity_ref = incoming[(equation.id, connectivity_port)]
            conn_value = candidate.operators[connectivity_ref.operator].outputs[connectivity_ref.port].value
            connectivity = round.(Int, Matrix{Float64}(conn_value))
            regions = Int.(get(equation.metadata, "region_ids", ones(Int, size(connectivity, 2))))
            mesh = simplex_geometry(coordinates, connectivity; region_ids=regions)
            return spatial_motion_update(mesh, velocity, dt)
        end
    end
    nothing
end

function _law_geometry_bucket_key(coordinates::AbstractMatrix, connectivity::AbstractMatrix,
                                  regions::AbstractVector)
    h = hash(size(coordinates))
    for value in coordinates; h = hash(Float64(value), h); end
    h = hash(size(connectivity), h)
    for value in connectivity; h = hash(Int(value), h); end
    for value in regions; h = hash(Int(value), h); end
    UInt(h)
end

function _law_execution_mesh!(plan::LawExecutionPlan, coordinates::Matrix{Float64},
                              connectivity::Matrix{Int}, regions::Vector{Int})
    bucket_key = _law_geometry_bucket_key(coordinates, connectivity, regions)
    bucket = get!(plan.geometry_cache, bucket_key, Any[])
    for entry in bucket
        old_coordinates, old_connectivity, old_regions, mesh = entry
        if isequal(coordinates, old_coordinates) &&
           isequal(connectivity, old_connectivity) && isequal(regions, old_regions)
            plan.stats["mesh_cache_hits"] += 1
            return mesh
        end
    end
    plan.stats["mesh_cache_misses"] += 1
    cached = sum(length, values(plan.geometry_cache); init=0)
    if cached >= 16
        empty!(plan.geometry_cache)
        empty!(plan.green_kernel_cache)
        bucket = get!(plan.geometry_cache, bucket_key, Any[])
    end
    mesh = rebuild_spatial_discretization(coordinates, connectivity; region_ids=regions)
    push!(bucket, (copy(coordinates), copy(connectivity), copy(regions), mesh))
    mesh
end

function _spatial_mesh_from_args(coordinate_value::TypedPhysicalValue,
                                 connectivity_value::TypedPhysicalValue,
                                 metadata::AbstractDict;
                                 execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    coordinates = Matrix{Float64}(_spatial_convert(coordinate_value.value,
                                                    coordinate_value.type.unit,
                                                    parse_si_unit("m")))
    raw_connectivity = Matrix{Float64}(_spatial_convert(connectivity_value.value,
                                                         connectivity_value.type.unit,
                                                         SI_UNITY))
    all(isinteger, raw_connectivity) || throw(ArgumentError("simplex connectivity entries must be integer vertex IDs"))
    connectivity = round.(Int, raw_connectivity)
    size(connectivity, 1) == size(coordinates, 1) + 1 ||
        throw(DimensionMismatch("simplex connectivity dimension does not match coordinate dimension"))
    regions = Int.(get(metadata, "region_ids", ones(Int, size(connectivity, 2))))
    mesh = execution_plan === nothing ?
        rebuild_spatial_discretization(coordinates, connectivity; region_ids=regions) :
        _law_execution_mesh!(execution_plan, coordinates, connectivity, regions)
    kinds, pairs, face_lookup = spatial_boundary_map(mesh, metadata)
    mesh, kinds, pairs, face_lookup
end

function _evaluate_spatial_ast(op::HyperOperator, node::ASTNode, args::Vector{TypedPhysicalValue};
                               execution_plan::Union{Nothing,LawExecutionPlan}=nothing)
    metadata = op.metadata
    coordinate_index = node.op in (:spatial_cell_measures, :spatial_relative_measure_rate) ? 1 : node.op in (:spatial_gradient, :spatial_divergence, :spatial_curl,
                                   :spatial_vertex_to_cell_mean) ? 2 :
                       node.op == :spatial_work ? 2 : 3
    connectivity_index = coordinate_index + 1
    mesh, kinds, pairs, _ = _spatial_mesh_from_args(args[coordinate_index],
        args[connectivity_index], metadata; execution_plan)
    if node.op in (:spatial_cell_measures, :spatial_relative_measure_rate)
        diagnostics=_spatial_geometry_trace(mesh)
        if node.op == :spatial_cell_measures
            return copy(mesh.cell_measures),diagnostics
        end
        w=Matrix{Float64}(_spatial_convert(args[3].value,args[3].type.unit,parse_si_unit("m/s")))
        size(w)==size(mesh.coordinates) && all(isfinite,w) || throw(ArgumentError("actual mesh velocity is invalid"))
        if length(args)==4
            dt=Float64(_spatial_convert(args[4].value,args[4].type.unit,parse_si_unit("s")))
            motion=_spatial_backward_motion(mesh,w,dt)
            diagnostics["cell_measure_rate"]=motion.finite_measure_rate
            diagnostics["previous_cell_measures"]=motion.old_measures
            diagnostics["implicit_face_sweep_rate"]=motion.face_sweep_rate
            diagnostics["implicit_motion_step_s"]=dt
            return motion.finite_measure_rate./mesh.cell_measures,diagnostics
        end
        rate=zeros(length(mesh.cell_measures))
        for f in eachindex(mesh.face_owner)
            swept=dot(_spatial_vertex_face_velocity(mesh,w,f),mesh.face_area_vectors[:,f])
            owner,neighbor=mesh.face_owner[f],mesh.face_neighbor[f]
            rate[owner]+=swept
            neighbor==0 || (rate[neighbor]-=swept)
        end
        diagnostics["cell_measure_rate"]=rate
        return rate./mesh.cell_measures,diagnostics
    elseif node.op == :spatial_material_diffusion_energy
        n=Float64.(vec(_spatial_convert(args[1].value,args[1].type.unit,parse_si_unit("1/m^3"))))
        e=Float64.(vec(_spatial_convert(args[2].value,args[2].type.unit,parse_si_unit("J/m^3"))))
        d=Float64.(vec(_spatial_convert(args[5].value,args[5].type.unit,parse_si_unit("m^2/s"))))
        nb=Float64.(vec(_spatial_convert(args[6].value,args[6].type.unit,parse_si_unit("1/m^3"))))
        eb=Float64.(vec(_spatial_convert(args[7].value,args[7].type.unit,parse_si_unit("J/m^3"))))
        nc=length(mesh.cell_measures);nf=length(mesh.face_owner)
        length(n)==length(e)==length(d)==nc && length(nb)==length(eb)==nf || throw(DimensionMismatch("material diffusion fields differ from mesh"))
        all(x->isfinite(x)&&x>0,n) && all(x->isfinite(x)&&x>=0,e) && all(x->isfinite(x)&&x>=0,d) ||
            throw(ArgumentError("material diffusion cell data are outside their physical domain"))
        integrated=zeros(nc);power=zeros(nf);number_flux=zeros(nf);processed=falses(nf)
        function internal(face,a,b,center)
            area=norm(mesh.face_area_vectors[:,face]);normal=mesh.face_area_vectors[:,face]./area
            distance=dot(center-mesh.cell_centers[:,a],normal)
            distance>128eps(max(1.0,norm(mesh.cell_centers[:,a]))) || throw(ArgumentError("material diffusion face distance is invalid"))
            df=d[a]+d[b]==0 ? 0.0 : 2d[a]*d[b]/(d[a]+d[b])
            fn=-df*(n[b]-n[a])*area/distance
            q=fn*(e[a]/n[a]+e[b]/n[b])/2
            number_flux[face]=fn;power[face]=q;integrated[a]-=q;integrated[b]+=q
        end
        for pair in pairs
            a,b=mesh.face_owner[pair.face_a],mesh.face_owner[pair.face_b]
            internal(pair.face_a,a,b,mesh.cell_centers[:,b].+pair.shift)
            number_flux[pair.face_b]=-number_flux[pair.face_a];power[pair.face_b]=-power[pair.face_a]
            processed[pair.face_a]=processed[pair.face_b]=true
        end
        for f in 1:nf
            processed[f] && continue
            a,b=mesh.face_owner[f],mesh.face_neighbor[f]
            if b!=0
                internal(f,a,b,mesh.cell_centers[:,b])
            elseif kinds[f]==:open
                isfinite(nb[f]) && nb[f]>0 && isfinite(eb[f]) && eb[f]>=0 || throw(ArgumentError("open material diffusion boundary data are invalid"))
                area=norm(mesh.face_area_vectors[:,f]);normal=mesh.face_area_vectors[:,f]./area
                distance=dot(mesh.face_centers[:,f]-mesh.cell_centers[:,a],normal)
                distance>0 || throw(ArgumentError("material diffusion boundary distance is invalid"))
                fn=-d[a]*(nb[f]-n[a])*area/distance;q=fn*(e[a]/n[a]+eb[f]/nb[f])/2
                number_flux[f]=fn;power[f]=q;integrated[a]-=q
            elseif kinds[f]!=:wall
                throw(ArgumentError("unpaired material diffusion boundary"))
            end
        end
        diagnostics=_spatial_geometry_trace(mesh)
        diagnostics["face_number_diffusion_per_s"]=number_flux;diagnostics["face_material_diffusion_power_out_W"]=power
        diagnostics["integrated_material_energy_source_W"]=integrated
        diagnostics["periodic_face_pairs"]=[[q.face_a,q.face_b] for q in pairs]
        return integrated./mesh.cell_measures,diagnostics
    elseif node.op in (:spatial_kinetic_mixing_heat,:spatial_kinetic_boundary_power)
        # The particle and momentum equations can use different open/wall
        # conditions on the same faces.  Their actual fluxes must then be
        # reconstructed separately; periodic pairings still describe one mesh.
        number_metadata=copy(metadata)
        number_metadata["boundary_kinds"]=get(metadata,"number_boundary_kinds",get(metadata,"boundary_kinds",String[]))
        momentum_metadata=copy(metadata)
        momentum_metadata["boundary_kinds"]=get(metadata,"momentum_boundary_kinds",get(metadata,"boundary_kinds",String[]))
        number_kinds,number_pairs,_=spatial_boundary_map(mesh,number_metadata)
        momentum_kinds,momentum_pairs,_=spatial_boundary_map(mesh,momentum_metadata)
        number_pairs==pairs && momentum_pairs==pairs || throw(ArgumentError("kinetic periodic face pairs differ"))
        boundary_component=node.op==:spatial_kinetic_boundary_power ?
            String(get(metadata,"kinetic_boundary_component","all")) : "all"
        boundary_component in ("all","mixed","matched") || throw(ArgumentError("kinetic boundary component is invalid"))
        n=Float64.(vec(_spatial_convert(args[1].value,args[1].type.unit,parse_si_unit("1/m^3"))))
        p=Matrix{Float64}(_spatial_convert(args[2].value,args[2].type.unit,parse_si_unit("kg/(m^2 s)")))
        u=Matrix{Float64}(_spatial_convert(args[5].value,args[5].type.unit,parse_si_unit("m/s")))
        w=Matrix{Float64}(_spatial_convert(args[6].value,args[6].type.unit,parse_si_unit("m/s")))
        motion=length(args)==12 ? _spatial_backward_motion(mesh,w,Float64(_spatial_convert(args[12].value,args[12].type.unit,parse_si_unit("s")))) : nothing
        dn=Float64.(vec(_spatial_convert(args[7].value,args[7].type.unit,parse_si_unit("m^2/s"))))
        dp=Float64.(vec(_spatial_convert(args[8].value,args[8].type.unit,parse_si_unit("m^2/s"))))
        mass=Float64(_spatial_convert(args[9].value,args[9].type.unit,parse_si_unit("kg")))
        nc=length(mesh.cell_measures);nf=length(mesh.face_owner);d=mesh.dimension
        length(n)==length(dn)==length(dp)==nc && size(p)==size(u)==(d,nc) && size(w)==size(mesh.coordinates) ||
            throw(DimensionMismatch("kinetic mixing inputs do not match the mesh"))
        all(x->isfinite(x)&&x>0,n) && isfinite(mass) && mass>0 && all(isfinite,p) && all(isfinite,u) && all(isfinite,w) &&
            all(x->isfinite(x)&&x>=0,dn) && all(x->isfinite(x)&&x>=0,dp) || throw(ArgumentError("kinetic mixing inputs are invalid"))
        all(i->isapprox(dn[i],dp[i];rtol=1e-12,atol=0),eachindex(dn)) ||
            throw(ArgumentError("kinetic mixing closure requires the actual equal momentum and number diffusivities"))
        all(c->all(j->isapprox(p[j,c],mass*n[c]*u[j,c];rtol=1e-10,atol=1e-300),1:d),1:nc) ||
            throw(ArgumentError("kinetic mixing requires the actual connected momentum-density velocity"))
        heating=zeros(nc);powers=zeros(nf);number_flux=zeros(nf);momentum_flux=zeros(d,nf);processed=falses(nf)
        boundary_cell=zeros(nc);boundary_power=zeros(nf);boundary_mixing=zeros(nf)
        nb=Float64.(vec(_spatial_convert(args[10].value,args[10].type.unit,parse_si_unit("1/m^3"))))
        pb=Matrix{Float64}(_spatial_convert(args[11].value,args[11].type.unit,parse_si_unit("kg/(m^2 s)")))
        length(nb)==nf && size(pb)==(d,nf) && all(x->isfinite(x)&&x>0,nb) && all(isfinite,pb) ||
            throw(ArgumentError("kinetic boundary traces or densities are invalid"))
        function exchange(face,a,b,shifted_center)
            area_vector=mesh.face_area_vectors[:,face];area=norm(area_vector);normal=area_vector./area
            distance=dot(shifted_center-mesh.cell_centers[:,a],normal)
            distance>128eps(max(1.0,norm(mesh.cell_centers[:,a]))) || throw(ArgumentError("kinetic mixing face distance is invalid"))
            D=dn[a]+dn[b]==0 ? 0.0 : 2dn[a]*dn[b]/(dn[a]+dn[b])
            rel=motion===nothing ? dot((u[:,a]+u[:,b])./2-_spatial_vertex_face_velocity(mesh,w,face),area_vector) :
                                   dot((u[:,a]+u[:,b])./2,area_vector)-motion.face_sweep_rate[face]
            up=rel>=0 ? a : b
            fn=n[up]*rel-D*(n[b]-n[a])*area/distance
            fp=p[:,up].*rel.-D.*(p[:,b].-p[:,a]).*area./distance
            h=dot(u[:,a]-u[:,b],fp)-0.5mass*(dot(u[:,a],u[:,a])-dot(u[:,b],u[:,b]))*fn
            isfinite(h) || throw(ArgumentError("kinetic mixing heat is nonfinite"))
            h>=-1e-10*max(abs(dot(u[:,a]-u[:,b],fp)),abs(0.5mass*(dot(u[:,a],u[:,a])-dot(u[:,b],u[:,b]))*fn),1e-300) ||
                throw(ArgumentError("actual finite-volume flux produces negative mixing heat"))
            heating[a]+=h/2;heating[b]+=h/2;powers[face]=h;number_flux[face]=fn;momentum_flux[:,face].=fp
        end
        for pair in pairs
            a,b=mesh.face_owner[pair.face_a],mesh.face_owner[pair.face_b]
            exchange(pair.face_a,a,b,mesh.cell_centers[:,b].+pair.shift)
            number_flux[pair.face_b]=-number_flux[pair.face_a];momentum_flux[:,pair.face_b].=-momentum_flux[:,pair.face_a]
            processed[pair.face_a]=processed[pair.face_b]=true
        end
        for f in 1:nf
            processed[f] && continue
            a,b=mesh.face_owner[f],mesh.face_neighbor[f]
            if b!=0
                exchange(f,a,b,mesh.cell_centers[:,b])
            elseif number_kinds[f]==:open || momentum_kinds[f]==:open
                area_vector=mesh.face_area_vectors[:,f];area=norm(area_vector);normal=area_vector./area
                distance=dot(mesh.face_centers[:,f]-mesh.cell_centers[:,a],normal)
                distance>0 || throw(ArgumentError("kinetic boundary face distance is invalid"))
                rel=motion===nothing ? dot(u[:,a]-_spatial_vertex_face_velocity(mesh,w,f),area_vector) :
                                       dot(u[:,a],area_vector)-motion.face_sweep_rate[f]
                number_open=number_kinds[f]==:open;momentum_open=momentum_kinds[f]==:open
                fn=number_open ? (rel>=0 ? n[a] : nb[f])*rel-dn[a]*(nb[f]-n[a])*area/distance : 0.0
                fp=momentum_open ? (rel>=0 ? p[:,a] : pb[:,f]).*rel.-dp[a].*(pb[:,f].-p[:,a]).*area./distance : zeros(d)
                kout=dot(u[:,a],fp)-0.5mass*dot(u[:,a],u[:,a])*fn
                h=if number_open && momentum_open
                    ub=pb[:,f]./(mass*nb[f]);speed_delta=u[:,a]-ub
                    0.5mass*((rel<0 ? -nb[f]*rel : 0.0)+dn[a]*nb[f]*area/distance)*dot(speed_delta,speed_delta)
                else
                    # Without a common incoming particle flux the extra wall
                    # dissipation cannot be inferred from these two equations.
                    # Attribute their actual kinetic flux work to the external
                    # mechanical boundary and leave that physical loss unknown.
                    0.0
                end
                isfinite(h) && h>=0 || throw(ArgumentError("boundary kinetic mixing heat is invalid"))
                number_flux[f]=fn;momentum_flux[:,f].=fp;boundary_mixing[f]=h;heating[a]+=h
                selected=boundary_component=="all" || (boundary_component=="mixed" && number_open!=momentum_open) ||
                    (boundary_component=="matched" && number_open==momentum_open)
                if selected
                    boundary_power[f]=kout-h;boundary_cell[a]+=kout-h
                end
            end
        end
        diagnostics=_spatial_geometry_trace(mesh)
        diagnostics["face_mixing_power_W"]=powers;diagnostics["face_number_flux_per_s"]=number_flux
        diagnostics["face_momentum_flux_N"]=momentum_flux;diagnostics["integrated_mixing_heat_W"]=heating
        diagnostics["face_kinetic_power_out_W"]=boundary_power
        diagnostics["face_boundary_mixing_power_W"]=boundary_mixing
        diagnostics["number_boundary_kinds"]=String.(number_kinds)
        diagnostics["momentum_boundary_kinds"]=String.(momentum_kinds)
        diagnostics["mixed_boundary_energy_scope"]="actual kinetic flux work is a boundary exchange; additional mixed-face dissipation is unquantified"
        diagnostics["periodic_face_pairs"]=[[q.face_a,q.face_b] for q in pairs]
        return (node.op==:spatial_kinetic_boundary_power ? boundary_cell : heating)./mesh.cell_measures,diagnostics
    elseif node.op == :spatial_pressure_flux_divergence
        p=Float64.(vec(_spatial_convert(args[1].value,args[1].type.unit,parse_si_unit("Pa"))))
        u=Matrix{Float64}(_spatial_convert(args[2].value,args[2].type.unit,parse_si_unit("m/s")))
        bp=Float64.(vec(_spatial_convert(args[5].value,args[5].type.unit,parse_si_unit("Pa"))))
        bm=Matrix{Float64}(_spatial_convert(args[6].value,args[6].type.unit,parse_si_unit("kg/(m^2 s)")))
        bn=Float64.(vec(_spatial_convert(args[7].value,args[7].type.unit,parse_si_unit("1/m^3"))))
        mass=Float64(_spatial_convert(args[8].value,args[8].type.unit,parse_si_unit("kg")))
        nc=length(mesh.cell_measures);nf=length(mesh.face_owner)
        length(p)==nc && size(u)==(mesh.dimension,nc) && length(bp)==nf && size(bm)==(mesh.dimension,nf) && length(bn)==nf ||
            throw(DimensionMismatch("pressure-work data do not match actual mesh cells and faces"))
        all(isfinite,p) && all(isfinite,u) && all(isfinite,bp) && all(isfinite,bm) && all(x->isfinite(x)&&x>0,bn) && isfinite(mass) && mass>0 ||
            throw(ArgumentError("pressure-work data or boundary mass density are invalid"))
        bu=bm./reshape(mass.*bn,1,:)
        integrated=zeros(nc);facepower=zeros(nf);processed=falses(nf)
        for pair in pairs
            a,b=mesh.face_owner[pair.face_a],mesh.face_owner[pair.face_b]
            power=((p[a]+p[b])/2)*dot((u[:,a]+u[:,b])./2,mesh.face_area_vectors[:,pair.face_a])
            integrated[a]+=power;integrated[b]-=power
            facepower[pair.face_a]=power;facepower[pair.face_b]=-power
            processed[pair.face_a]=processed[pair.face_b]=true
        end
        for f in 1:nf
            processed[f] && continue
            a,b=mesh.face_owner[f],mesh.face_neighbor[f]
            power=if b==0
                bp[f]*dot(bu[:,f],mesh.face_area_vectors[:,f])
            else
                ((p[a]+p[b])/2)*dot((u[:,a]+u[:,b])./2,mesh.face_area_vectors[:,f])
            end
            integrated[a]+=power;b==0 || (integrated[b]-=power);facepower[f]=power
        end
        diagnostics=_spatial_geometry_trace(mesh)
        diagnostics["integrated_divergence"]=integrated
        diagnostics["face_pressure_power_out_W"]=facepower
        diagnostics["periodic_face_pairs"]=[[p.face_a,p.face_b] for p in pairs]
        return integrated./mesh.cell_measures,diagnostics
    elseif node.op == :spatial_vertex_to_cell_mean
        value=args[1].value
        value isa AbstractArray && size(value,ndims(value))==size(mesh.coordinates,2) ||
            throw(DimensionMismatch("vertex field does not match the mesh"))
        source=reshape(Float64.(value),:,size(mesh.coordinates,2))
        result=hcat([vec(sum(source[:,mesh.cells[:,i]];dims=2))./size(mesh.cells,1)
                     for i in axes(mesh.cells,2)]...)
        shape=args[1].type.shape
        dims=(shape.component_extents...,size(mesh.cells,2))
        return reshape(result,dims),_spatial_geometry_trace(mesh)
    elseif node.op == :spatial_gradient
        traces = get(metadata, "gradient_boundary_values", nothing)
        result = spatial_gradient(mesh, vec(args[1].value); boundary_values=traces)
        return result, _spatial_geometry_trace(mesh)
    elseif node.op == :spatial_divergence
        traces = get(metadata, "divergence_boundary_values", nothing)
        result = spatial_divergence(mesh, Matrix{Float64}(args[1].value);
                                    boundary_values=traces === nothing ? nothing : _spatial_trace_matrix(traces))
        diagnostics = _spatial_geometry_trace(mesh)
        diagnostics["integrated_divergence"] = result .* mesh.cell_measures
        return result, diagnostics
    elseif node.op == :spatial_curl
        traces = get(metadata, "curl_boundary_values", nothing)
        result = spatial_curl(mesh, Matrix{Float64}(args[1].value);
                              boundary_values=traces === nothing ? nothing : _spatial_trace_matrix(traces))
        return result, _spatial_geometry_trace(mesh)
    elseif node.op == :spatial_balance
        q, qdot, _, _, velocity, mesh_velocity, diffusivity, source, boundary_values = args[1:9]
        rate_unit = unit_divide(q.type.unit, parse_si_unit("s"))
        w=_spatial_convert(mesh_velocity.value,mesh_velocity.type.unit,parse_si_unit("m/s"))
        motion=length(args)==10 ? _spatial_backward_motion(mesh,Matrix{Float64}(w),
            Float64(_spatial_convert(args[10].value,args[10].type.unit,parse_si_unit("s")))) : nothing
        result, diagnostics = spatial_balance(mesh, q.value,
            _spatial_convert(qdot.value, qdot.type.unit, rate_unit),
            _spatial_convert(velocity.value, velocity.type.unit, parse_si_unit("m/s")),
            w,
            _spatial_convert(diffusivity.value, diffusivity.type.unit, parse_si_unit("m^2/s")),
            _spatial_convert(source.value, source.type.unit, rate_unit),
            _spatial_convert(boundary_values.value, boundary_values.type.unit, q.type.unit);
            boundary_kinds=kinds, periodic_pairs=pairs,implicit_motion=motion)
        diagnostics["periodic_face_pairs"] = [[p.face_a, p.face_b] for p in pairs]
        diagnostics["boundary_face_count"] = count(==(0), mesh.face_neighbor)
        merge!(diagnostics, _spatial_geometry_trace(mesh))
        return result, diagnostics
    else
        pressure, _, _, mesh_velocity = args
        result, diagnostics = spatial_boundary_work(mesh, pressure.value,
                                                     _spatial_convert(mesh_velocity.value,
                                                                      mesh_velocity.type.unit,
                                                                      parse_si_unit("m/s"));
                                                     boundary_kinds=kinds)
        merge!(diagnostics, _spatial_geometry_trace(mesh))
        return result, diagnostics
    end
end

function _part05_spatial_arg_positions(op::HyperOperator, node::ASTNode)
    node.op == :spatial_balance && return (3, 4)
    node.op in (:spatial_gradient, :spatial_divergence, :spatial_curl, :spatial_work,
                :spatial_vertex_to_cell_mean) && return (2, 3)
    node.op == :em_current_continuity && return (3, 4)
    nothing
end

function _part05_mesh_bindings(candidate::Candidate; allow_prescribed_translation::Bool=false)
    bindings = Dict{Tuple{String,String},NamedTuple}()
    for eq in values(candidate.operators)
        eq.kind in (:equation, :ast) || continue
        for node in values(eq.ast)
            positions = _part05_spatial_arg_positions(eq, node)
            positions === nothing && continue
            ci, ki = positions
            length(node.args) >= ki || continue
            startswith(node.args[ci], "\$") && startswith(node.args[ki], "\$") || continue
            cport, kport = node.args[ci][2:end], node.args[ki][2:end]
            cref, kref = _part05_ref(candidate, eq.id, cport), _part05_ref(candidate, eq.id, kport)
            cop = candidate.operators[cref.operator]
            cvalue = cop.outputs[cref.port].value
            cunit = cop.outputs[cref.port].type.physical.unit
            if cvalue === nothing && allow_prescribed_translation && cop.kind==:ast &&
               haskey(cop.ast,cop.root) && cop.ast[cop.root].op==:translate_vertices &&
               cop.ast[cop.root].args==["\$reference_coordinates","\$time","\$translation_velocity"]
                ref = try _part05_ref(candidate,cop.id,"reference_coordinates") catch err; err isa ArgumentError || rethrow(); continue end
                tref = try _part05_ref(candidate,cop.id,"time") catch err; err isa ArgumentError || rethrow(); continue end
                vref = try _part05_ref(candidate,cop.id,"translation_velocity") catch err; err isa ArgumentError || rethrow(); continue end
                rop=candidate.operators[ref.operator]
                rop.kind==:input_data && candidate.operators[tref.operator].kind==:time &&
                    candidate.operators[vref.operator].kind==:input_data || continue
                cvalue=rop.outputs[ref.port].value
                cunit=rop.outputs[ref.port].type.physical.unit
            end
            kvalue = candidate.operators[kref.operator].outputs[kref.port].value
            cvalue === nothing && continue
            kvalue === nothing && continue
            coords = Matrix{Float64}(_spatial_convert(cvalue,cunit,parse_si_unit("m")))
            raw_conn = Matrix{Float64}(_spatial_convert(kvalue,
                candidate.operators[kref.operator].outputs[kref.port].type.physical.unit, SI_UNITY))
            all(isinteger, raw_conn) || continue
            cells = round.(Int, raw_conn)
            regions = Int.(get(eq.metadata, "region_ids", ones(Int, size(cells, 2))))
            mesh = rebuild_spatial_discretization(coords, cells; region_ids=regions)
            key = (kref.operator, kref.port)
            if !haskey(bindings, key)
                bindings[key] = (layer="G2", action=:flip_tetrahedral_face,
                    equation_id=eq.id, coordinates_ref=cref, connectivity_ref=kref,
                    coordinates=coords, cells=cells, region_ids=regions, mesh=mesh,
                    metadata=eq.metadata,
                    evidence=(dimension=mesh.dimension, cell_count=size(cells,2),
                              internal_faces=count(!=(0),mesh.face_neighbor),
                              boundary_faces=length(mesh.boundary_faces)))
            end
        end
    end
    sort!(collect(values(bindings)); by=m -> (m.connectivity_ref.operator,m.connectivity_ref.port))
end
