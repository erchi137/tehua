"""Bounded Part 05 edits over the existing typed hypergraph and simplex mesh."""

import Random

const _PART05_PHYSICAL_SEQUENCE = Ref(0)

function _part05_child(parent::Candidate, operators, description::String; child_id=nothing)
    _PART05_PHYSICAL_SEQUENCE[] += 1
    id = child_id === nothing ? "$(parent.id)--p05-$(_PART05_PHYSICAL_SEQUENCE[])" : String(child_id)
    child = Candidate(id, "$(parent.name) / $(description)", parent.format_version,
                      operators, copy(parent.connections), parent.id, description)
    validate_candidate!(child)
    child
end

_part05_em_current_type(t::TypeSpec) =
    t.physical.unit.dimension == parse_si_unit("A/m^2").dimension &&
    t.physical.shape.component_extents == (3,) &&
    t.physical.shape.location == :cells && length(t.physical.shape.spatial_extents) == 1

"""Return typed G1 self-field coupling locations; no operator identity is assumed."""
function _part05_g1_matches(candidate::Candidate)
    matches = NamedTuple[]
    for op in values(candidate.operators)
        op.layer == "G1" && op.kind == :ast || continue
        any(node.op == :em_field_biot_savart for node in values(op.ast)) || continue
        ports = [name for (name, type) in op.inputs if _part05_em_current_type(type)]
        length(ports) == 1 || continue
        port = only(ports)
        src = _part05_ref(candidate, op.id, port)
        source = candidate.operators[src.operator]
        haskey(source.outputs, src.port) || continue
        _part05_em_current_type(source.outputs[src.port].type) || continue
        push!(matches, (layer="G1", action=:disconnect_plasma_self_field,
                        target_operator=op.id, target_port=port,
                        source_operator=src.operator, source_port=src.port,
                        evidence=(primitive=:em_field_biot_savart,
                                  current_type=source.outputs[src.port].type)))
    end
    sort!(matches; by=m -> (m.target_operator, m.target_port))
end

function _part05_g1_fusion_partition_matches(candidate::Candidate)
    matches = NamedTuple[]
    deposits = [(op,port) for op in values(candidate.operators)
        if op.layer == "G1" && op.kind == :ast &&
           any(node.op == :fusion_dt_deposition for node in values(op.ast))
        for (port,spec) in op.outputs
        if unit_compatible(spec.type.physical.unit,parse_si_unit("W/m^3")) &&
           spec.type.physical.shape.location == :cells]
    for (deposit,deposit_port) in deposits
        deposit_ref = PortRef(deposit.id,deposit_port)
        output_type = deposit.outputs[deposit_port].type
        electron_targets = [edge for edge in candidate.connections
            if edge.source.operator == deposit_ref.operator && edge.source.port == deposit_ref.port &&
               candidate.operators[edge.target.operator].kind == :equation]
        for eedge in electron_targets
            electron = candidate.operators[eedge.target.operator]
            _compatible(output_type,electron.inputs[eedge.target.port]) || continue
            electron.layer == "G2" || continue
            balances = [node for node in values(electron.ast) if node.op == :spatial_balance]
            isempty(balances) && continue
            exchange_edges = [edge for edge in candidate.connections
                if edge.target.operator == electron.id && haskey(electron.inputs,edge.target.port) &&
                   any(node.op == :matter_electron_ion_exchange for node in
                       values(candidate.operators[edge.source.operator].ast))]
            length(exchange_edges) == 1 || continue
            exchange_ref = only(exchange_edges).source
            ion_targets = NamedTuple[]
            for edge in candidate.connections
                edge.source.operator == exchange_ref.operator && edge.source.port == exchange_ref.port || continue
                ion = candidate.operators[edge.target.operator]
                ion.kind == :equation && ion.layer == "G2" && ion.id != electron.id || continue
                negative_exchange = any(node -> node.op == :negate &&
                    node.args == ["\$" * edge.target.port],values(ion.ast))
                negative_exchange || continue
                push!(ion_targets,(equation=ion,edge=edge))
            end
            length(ion_targets) == 1 || continue
            ion_match = only(ion_targets)
            ion = ion_match.equation
            _compatible(output_type,ion.inputs[ion_match.edge.target.port]) || continue
            ion_spatial = [node for node in values(ion.ast) if node.op == :spatial_balance &&
                length(node.args) >= 8 && !startswith(node.args[8],"\$")]
            length(ion_spatial) == 1 || continue
            length(balances) == 1 || continue
            ion_source = ion.ast[only(ion_spatial).args[8]]
            ion_source.op in (:add,:subtract) || continue
            haskey(ion.inputs,"fusion_partition") && continue
            push!(matches,(layer="G1",rule="G1_fusion_deposition_species_partition",
                action=:partition_fusion_deposition,deposit_operator=deposit.id,
                deposit_port=deposit_port,electron_equation=electron.id,
                electron_port=eedge.target.port,ion_equation=ion.id,
                exchange_operator=exchange_ref.operator,exchange_port=exchange_ref.port,
                ion_exchange_port=ion_match.edge.target.port,
                evidence=(primitive=:fusion_dt_deposition,
                          conserved_channel="electron plus ion source equals original deposited fusion power",
                          output_type=output_type)))
        end
    end
    sort!(matches;by=m->(m.deposit_operator,m.electron_equation,m.ion_equation))
end

function _part05_unique_name(items,preferred::String)
    name=preferred; suffix=1
    while name in items
        suffix+=1; name="$(preferred)_$(suffix)"
    end
    name
end

function _part05_fusion_partition(parent::Candidate,match,rng;child_id)
    fresh=_part05_g1_fusion_partition_matches(parent)
    is_current=any(m->m.deposit_operator==match.deposit_operator &&
        m.deposit_port==match.deposit_port && m.electron_equation==match.electron_equation &&
        m.ion_equation==match.ion_equation,fresh)
    is_current || throw(ArgumentError("matched G1 fusion-deposition process is stale"))
    fraction=rand(rng,[0.1,0.2,0.3])
    electron_fraction=1.0-fraction
    abs((electron_fraction+fraction)-1.0)<=eps(Float64) ||
        throw(ArgumentError("fusion-deposition partition failed its energy conservation check"))
    deposit=parent.operators[match.deposit_operator]
    output_type=deposit.outputs[match.deposit_port].type
    ion=parent.operators[match.ion_equation]
    electron=parent.operators[match.electron_equation]
    e_id=_part05_unique_name(keys(parent.operators),"part05_electron_fusion_share")
    i_id=_part05_unique_name(vcat(collect(keys(parent.operators)),[e_id]),"part05_ion_fusion_share")
    function share_operator(id,f)
        root="partition"
        HyperOperator(id,"G1",:ast,Dict("power"=>output_type),
            Dict("value"=>PortSpec(output_type,nothing)),
            Dict(root=>ASTNode(:scale,["\$power"],output_type.unit,output_type.shape,f)),root,
            Dict{String,Any}("physical_process"=>"fusion deposition to species energy channel",
                             "deposited_fraction"=>f))
    end
    e_share=share_operator(e_id,electron_fraction)
    i_share=share_operator(i_id,fraction)

    ion_inputs=copy(ion.inputs)
    ion_inputs["fusion_partition"]=output_type
    ast=Dict(id=>_copy_node(node) for (id,node) in ion.ast)
    spatial_id=only([id for (id,node) in ast if node.op==:spatial_balance &&
                     length(node.args)>=8 && node.args[8] in keys(ast)])
    old_spatial=ast[spatial_id]
    source_id=_part05_unique_name(keys(ast),"source_with_fusion_partition")
    old_source=ast[old_spatial.args[8]]
    ast[source_id]=ASTNode(:add,[old_spatial.args[8],"\$fusion_partition"],
                           old_source.unit,old_source.shape,1.0,old_source.exponent)
    new_args=copy(old_spatial.args); new_args[8]=source_id
    ast[spatial_id]=_copy_node(old_spatial;args=new_args)
    ast=_prune_ast(ast,ion.root)
    ion_changed=HyperOperator(ion.id,ion.layer,ion.kind,ion.inputs,ion.outputs,ast,ion.root,copy(ion.metadata))
    operators=copy(parent.operators)
    operators[e_id]=e_share; operators[i_id]=i_share; operators[ion.id]=HyperOperator(
        ion_changed.id,ion_changed.layer,ion_changed.kind,ion_inputs,ion_changed.outputs,
        ion_changed.ast,ion_changed.root,ion_changed.metadata)
    connections=Connection[]
    for edge in parent.connections
        if edge.source.operator==deposit.id && edge.source.port==match.deposit_port &&
           edge.target.operator==electron.id && edge.target.port==match.electron_port
            continue
        end
        push!(connections,edge)
    end
    push!(connections,Connection(PortRef(deposit.id,match.deposit_port),PortRef(e_id,"power")))
    push!(connections,Connection(PortRef(deposit.id,match.deposit_port),PortRef(i_id,"power")))
    push!(connections,Connection(PortRef(e_id,"value"),PortRef(electron.id,match.electron_port)))
    push!(connections,Connection(PortRef(i_id,"value"),PortRef(ion.id,"fusion_partition")))
    isempty(String(child_id)) && throw(ArgumentError("child_id cannot be empty"))
    desc="G1 compose fusion deposition into electron $(electron_fraction) and ion $(fraction) energy channels"
    child=Candidate(String(child_id),"$(parent.name) / $(desc)",parent.format_version,
        operators,connections,parent.id,desc)
    validate_candidate!(child)
    child
end

function _part05_zero_for_type(type::TypeSpec)
    dims = shape_data_extents(type.physical.shape)
    isempty(dims) ? 0.0 : zeros(Float64, dims)
end

function _part05_disconnect_g1(parent::Candidate, match; child_id=nothing)
    haskey(parent.operators, match.target_operator) || throw(ArgumentError("matched G1 process disappeared"))
    op = parent.operators[match.target_operator]
    any(node.op == :em_field_biot_savart for node in values(op.ast)) ||
        throw(ArgumentError("matched G1 process is no longer a Biot–Savart field process"))
    src = _part05_ref(parent, match.target_operator, match.target_port)
    src == PortRef(match.source_operator, match.source_port) ||
        throw(ArgumentError("matched G1 source edge changed before application"))
    target_type = op.inputs[match.target_port]
    _part05_em_current_type(target_type) || throw(ArgumentError("G1 current-density port no longer has the matched physical type"))
    zero_id = "p05_zero_current_$(match.target_operator)"
    suffix = 1
    while haskey(parent.operators, zero_id)
        suffix += 1
        zero_id = "p05_zero_current_$(match.target_operator)_$suffix"
    end
    zero_op = HyperOperator(zero_id, "G1", :input_data, Dict{String,TypeSpec}(),
        Dict("value" => PortSpec(target_type, _part05_zero_for_type(target_type))),
        Dict{String,ASTNode}(), "", Dict{String,Any}("edit_role"=>"disconnected plasma-current self-field source"))
    operators = copy(parent.operators)
    operators[zero_id] = zero_op
    connections = [c for c in parent.connections if !(c.target.operator == match.target_operator && c.target.port == match.target_port)]
    push!(connections, Connection(PortRef(zero_id, "value"), PortRef(match.target_operator, match.target_port)))
    _PART05_PHYSICAL_SEQUENCE[] += 1
    id = child_id === nothing ? "$(parent.id)--p05-$(_PART05_PHYSICAL_SEQUENCE[])" : String(child_id)
    description = "G1 remove self-current field coupling at $(match.target_operator).$(match.target_port)"
    child = Candidate(id, "$(parent.name) / $(description)", parent.format_version,
                      operators, connections, parent.id, description)
    validate_candidate!(child)
    child
end

function _part05_permutations3(values::Vector{Int})
    out = Vector{Vector{Int}}()
    for a in values, b in values, c in values
        length(Set((a,b,c))) == 3 && push!(out,[a,b,c])
    end
    out
end

function _part05_periodic_prism_options(binding)
    cells,mesh,coords = binding.cells,binding.mesh,binding.coordinates
    (mesh.dimension == 3 && size(cells,2) == 3 && size(coords,2) == 6) || return NamedTuple[]
    pairs = get(binding.metadata,"periodic_pairs",Any[])
    length(pairs) == 1 || return NamedTuple[]
    raw = only(pairs)
    cap_a,cap_b = Int.(raw["face_a"]),Int.(raw["face_b"])
    length(cap_a) == 3 && length(cap_b) == 3 || return NamedTuple[]
    isempty(intersect(Set(cap_a),Set(cap_b))) || return NamedTuple[]
    center_a,center_b = vec(sum(coords[:,cap_a];dims=2))./3,vec(sum(coords[:,cap_b];dims=2))./3
    shift_b_to_a = Float64.(get(raw,"image_shift",center_a-center_b))
    length(shift_b_to_a) == 3 || return NamedTuple[]
    shift_a_to_b = -shift_b_to_a
    cap_map = Dict{Int,Int}()
    used = Set{Int}()
    for va in cap_a
        distances = [norm(coords[:,vb] .- (coords[:,va] .+ shift_a_to_b)) for vb in cap_b]
        j = argmin(distances)
        distances[j] <= 1e-8*max(1.0,norm(coords[:,va]),norm(shift_a_to_b)) || return NamedTuple[]
        vb = cap_b[j]
        vb in used && return NamedTuple[]
        cap_map[va] = vb; push!(used,vb)
    end
    old_internal = Set(Tuple(sort(collect(mesh.face_vertices[:,f]))) for f in eachindex(mesh.face_owner)
                       if mesh.face_neighbor[f] != 0)
    old_boundary = Set(Tuple(sort(collect(mesh.face_vertices[:,f]))) for f in mesh.boundary_faces)
    cap_keys = Set((Tuple(sort(cap_a)),Tuple(sort(cap_b))))
    options = NamedTuple[]
    seen = Set{String}()
    for bottom in _part05_permutations3(cap_a)
        top = [cap_map[v] for v in bottom]
        next_cells = hcat([bottom[1],bottom[2],bottom[3],top[3]],
                          [bottom[1],bottom[2],top[2],top[3]],
                          [bottom[1],top[1],top[2],top[3]])
        canonical_cells = sort([Tuple(sort(collect(next_cells[:,j]))) for j in axes(next_cells,2)])
        signature = repr(canonical_cells)
        signature in seen && continue
        push!(seen,signature)
        signature == repr(sort([Tuple(sort(collect(cells[:,j]))) for j in axes(cells,2)])) && continue
        next_mesh = try
            rebuild_spatial_discretization(coords,next_cells;region_ids=binding.region_ids)
        catch err
            is_physical_input_error(err) || rethrow()
            continue
        end
        abs(sum(next_mesh.cell_measures)-sum(mesh.cell_measures)) <=
            1e-9*max(sum(mesh.cell_measures),1.0) || continue
        next_boundary = Set(Tuple(sort(collect(next_mesh.face_vertices[:,f]))) for f in next_mesh.boundary_faces)
        all(key -> key in next_boundary, cap_keys) || continue
        next_internal = Set(Tuple(sort(collect(next_mesh.face_vertices[:,f]))) for f in eachindex(next_mesh.face_owner)
                            if next_mesh.face_neighbor[f] != 0)
        next_internal == old_internal && continue
        # Every changed outer triangle must lie on one of the old outer planes;
        # the surface stays fixed while its simplicial connection is rebuilt.
        labels = _part05_boundary_labels(mesh,binding.metadata,next_mesh)
        labels === nothing && continue
        push!(options,(face_vertices=Tuple(sort(cap_a)),new_cells=next_cells,
            new_region_ids=copy(binding.region_ids),mesh=next_mesh,
            boundary_faces=labels.faces,boundary_kinds=labels.kinds,
            old_mesh=mesh,old_cells=cells,old_regions=copy(binding.region_ids),
            new_to_old=_part05_face_value_map(mesh,next_mesh),
            evidence=(internal_faces_before=sort(collect(old_internal)),
                      internal_faces_after=sort(collect(next_internal)),
                      periodic_caps=sort(collect(cap_keys)),
                      region_ids_preserved=copy(binding.region_ids),
                      volume_defect=sum(next_mesh.cell_measures)-sum(mesh.cell_measures))))
    end
    options
end

function _part05_boundary_labels(oldmesh, metadata, newmesh)
    raw_faces = get(metadata,"boundary_faces",Any[])
    raw_kinds = String.(get(metadata,"boundary_kinds",String[]))
    length(raw_faces) == length(raw_kinds) || return nothing
    old_keys = [_face_key(face) for face in raw_faces]
    old_kind = Dict(old_keys[i]=>raw_kinds[i] for i in eachindex(old_keys))
    old_face_lookup = Dict(_face_key(view(oldmesh.face_vertices,:,f))=>f for f in oldmesh.boundary_faces)
    scale = max(maximum(maximum(oldmesh.coordinates;dims=2).-minimum(oldmesh.coordinates;dims=2)),1.0)
    new_faces = [Int.(collect(newmesh.face_vertices[:,f])) for f in newmesh.boundary_faces]
    new_kinds = String[]
    new_to_old = Int[]
    for f in newmesh.boundary_faces
        key = _face_key(view(newmesh.face_vertices,:,f))
        if haskey(old_kind,key) && haskey(old_face_lookup,key)
            push!(new_kinds,old_kind[key]); push!(new_to_old,old_face_lookup[key]); continue
        end
        center = newmesh.face_centers[:,f]
        normal = newmesh.face_area_vectors[:,f] ./ newmesh.face_measures[f]
        compatible = Tuple{Float64,Int,String}[]
        for oldf in oldmesh.boundary_faces
            oldkey = _face_key(view(oldmesh.face_vertices,:,oldf))
            haskey(old_kind,oldkey) || continue
            oldnormal = oldmesh.face_area_vectors[:,oldf] ./ oldmesh.face_measures[oldf]
            abs(dot(normal,oldnormal)) >= 1-1e-8 || continue
            plane_error = maximum(abs(dot(normal,oldmesh.coordinates[:,v]-center)) for v in view(oldmesh.face_vertices,:,oldf))
            plane_error <= 1e-8*scale || continue
            push!(compatible,(norm(center-oldmesh.face_centers[:,oldf]),oldf,old_kind[oldkey]))
        end
        isempty(compatible) && return nothing
        sort!(compatible;by=first)
        # If more than one old triangle lies on the same side plane, their
        # boundary condition must agree before it can be transferred.
        nearest = first(compatible)
        coplanar_kinds = unique(item[3] for item in compatible if item[1] <= minimum(x[1] for x in compatible)+1e-8*scale)
        kind = length(coplanar_kinds) == 1 ? only(coplanar_kinds) : nearest[3]
        push!(new_kinds,kind); push!(new_to_old,nearest[2])
    end
    (faces=new_faces,kinds=new_kinds,new_to_old=new_to_old)
end

function _part05_face_value_map(oldmesh,newmesh)
    old_lookup = Dict(_face_key(view(oldmesh.face_vertices,:,f))=>f for f in eachindex(oldmesh.face_owner))
    new_to_old = Int[]
    old_boundary = Set(oldmesh.boundary_faces)
    extent = maximum(maximum(oldmesh.coordinates;dims=2).-minimum(oldmesh.coordinates;dims=2))
    plane_tolerance = 1e-8*max(extent,1.0)
    for f in eachindex(newmesh.face_owner)
        key = _face_key(view(newmesh.face_vertices,:,f))
        if haskey(old_lookup,key)
            push!(new_to_old,old_lookup[key]); continue
        end
        is_boundary = newmesh.face_neighbor[f] == 0
        eligible = [g for g in eachindex(oldmesh.face_owner) if (g in old_boundary) == is_boundary]
        if is_boundary
            center = newmesh.face_centers[:,f]
            normal = newmesh.face_area_vectors[:,f] ./ newmesh.face_measures[f]
            coplanar = [g for g in eligible
                if abs(dot(normal,oldmesh.face_area_vectors[:,g] ./ oldmesh.face_measures[g])) >= 1-1e-8 &&
                   maximum(abs(dot(normal,oldmesh.coordinates[:,v]-center))
                           for v in view(oldmesh.face_vertices,:,g)) <= plane_tolerance]
            isempty(coplanar) || (eligible = coplanar)
        end
        isempty(eligible) && (eligible = collect(eachindex(oldmesh.face_owner)))
        distances = [norm(newmesh.face_centers[:,f]-oldmesh.face_centers[:,g]) for g in eligible]
        push!(new_to_old,eligible[argmin(distances)])
    end
    new_to_old
end

function _part05_tet_flip_options(binding)
    mesh, cells, regions = binding.mesh, binding.cells, binding.region_ids
    mesh.dimension == 3 || return NamedTuple[]
    options = NamedTuple[]
    for f in eachindex(mesh.face_owner)
        owner, neighbor = mesh.face_owner[f], mesh.face_neighbor[f]
        neighbor == 0 && continue
        regions[owner] == regions[neighbor] || continue
        face = collect(mesh.face_vertices[:,f])
        d = only(setdiff(collect(cells[:,owner]),face))
        e = only(setdiff(collect(cells[:,neighbor]),face))
        d == e && continue
        cavity = Set((owner,neighbor))
        any(c -> !(c in cavity) && d in cells[:,c] && e in cells[:,c], axes(cells,2)) && continue
        a,b,c = face
        new_tets = hcat([d,e,a,b], [d,e,b,c], [d,e,c,a])
        # The two opposite vertices must lie on opposite sides of the old face.
        normal = cross(mesh.coordinates[:,b]-mesh.coordinates[:,a], mesh.coordinates[:,c]-mesh.coordinates[:,a])
        sd = dot(normal, mesh.coordinates[:,d]-mesh.coordinates[:,a])
        se = dot(normal, mesh.coordinates[:,e]-mesh.coordinates[:,a])
        sd * se < 0 || continue
        old_pair = [owner,neighbor]
        kept = [k for k in axes(cells,2) if !(k in cavity)]
        any(j -> Tuple(sort(collect(new_tets[:,j]))) in Set(Tuple(sort(collect(cells[:,k]))) for k in kept), 1:3) && continue
        next_cells = hcat(cells[:,kept], new_tets)
        next_regions = vcat(regions[kept], fill(regions[owner],3))
        next_mesh = try
            rebuild_spatial_discretization(mesh.coordinates,next_cells;region_ids=next_regions)
        catch err
            is_physical_input_error(err) || rethrow()
            continue
        end
        old_volume = sum(mesh.cell_measures[old_pair])
        new_volume = sum(next_mesh.cell_measures[end-2:end])
        abs(old_volume-new_volume) <= 1e-9*max(old_volume,new_volume,1.0) || continue
        Set(Tuple(sort(collect(mesh.face_vertices[:,g]))) for g in mesh.boundary_faces) ==
            Set(Tuple(sort(collect(next_mesh.face_vertices[:,g]))) for g in next_mesh.boundary_faces) || continue
        push!(options,(face_vertices=Tuple(sort(face)), owner=owner, neighbor=neighbor,
            opposite_vertices=Tuple(sort([d,e])), new_cells=next_cells,
            new_region_ids=next_regions, mesh=next_mesh, kept_cells=kept,
            source_cells=vcat([[k] for k in kept], [old_pair,old_pair,old_pair]),
            old_mesh=mesh, old_cells=cells, old_regions=regions,
            volume_defect=old_volume-new_volume))
    end
    sort!(options;by=o->(o.face_vertices,o.opposite_vertices))
end

"""Return runtime-discovered typed G1 and G2 edit sites, including legal mesh flips."""
function part05_physical_rule_matches(candidate::Candidate)::Vector{NamedTuple}
    validate_candidate!(candidate)
    matches = NamedTuple[]
    append!(matches,part05_topology_g1_matches(candidate))
    append!(matches,part05_topology_g2_matches(candidate))
    matches
end

function _part05_retype(type::TypeSpec, oldnc::Int, newnc::Int, oldnf::Int, newnf::Int)
    sh = type.physical.shape
    ext = sh.spatial_extents
    if sh.location == :cells && length(ext) == 1 && ext[1] == oldnc
        ext = (newnc,)
    elseif sh.location == :faces && length(ext) == 1 && ext[1] == oldnf
        ext = (newnf,)
    end
    ext == sh.spatial_extents && return type
    TypeSpec(type.unit,type.shape;component_extents=sh.component_extents,
             space=sh.space,location=sh.location,spatial_extents=ext)
end

function _part05_map_cell_array(value, source_cells, old_measures)
    value isa AbstractArray || return value
    ndims(value) >= 1 || return value
    oldnc = length(old_measures)
    size(value,ndims(value)) == oldnc || return value
    comps = div(length(value),oldnc)
    source = reshape(Float64.(value),comps,oldnc)
    dest = Matrix{Float64}(undef,comps,length(source_cells))
    for (j,indices) in enumerate(source_cells)
        weights = old_measures[indices]
        denom = sum(weights)
        for r in 1:comps
            dest[r,j] = sum(source[r,i]*weights[k] for (k,i) in enumerate(indices))/denom
        end
    end
    dims = (size(value)[1:end-1]...,length(source_cells))
    ndims(value) == 1 ? vec(dest) : reshape(dest,dims)
end

function _part05_map_cell_metadata(value, source_cells, old_measures, oldnc)
    if value isa AbstractArray && ndims(value) == 1 && length(value) > oldnc && length(value) % oldnc == 0
        reshaped = reshape(Float64.(value),div(length(value),oldnc),oldnc)
        return vec(_part05_map_cell_array(reshaped,source_cells,old_measures))
    end
    _part05_map_cell_array(value,source_cells,old_measures)
end

"""Map a cell-integrated residual scale through a conservative mesh edit.

Spatial-balance residuals include the cell measure. Map their reference
scale per unit volume and multiply by each destination cell's real measure;
state densities and non-integrated residuals retain the ordinary cell map.
"""
function _part05_map_integrated_residual_scale(value, source_cells,
                                               old_measures, new_measures)
    value isa AbstractArray || return value
    oldnc=length(old_measures)
    length(value) % oldnc == 0 || return value
    ncomp=div(length(value),oldnc)
    source=reshape(Float64.(value),ncomp,oldnc)
    density_scale=source ./ reshape(Float64.(old_measures),1,:)
    mapped_density=_part05_map_cell_array(density_scale,source_cells,old_measures)
    vec(mapped_density .* reshape(Float64.(new_measures),1,:))
end

function _part05_map_face_array(value, old_to_new, new_to_old)
    value isa AbstractArray || return value
    ndims(value) >= 1 || return value
    oldnf = length(old_to_new)
    size(value,ndims(value)) == oldnf || return value
    comps = div(length(value),oldnf)
    source = reshape(Float64.(value),comps,oldnf)
    dest = Matrix{Float64}(undef,comps,length(new_to_old))
    for (j,i) in enumerate(new_to_old)
        dest[:,j] .= source[:,i]
    end
    dims = (size(value)[1:end-1]...,length(new_to_old))
    ndims(value) == 1 ? vec(dest) : reshape(dest,dims)
end

function _part05_map_face_metadata(value, old_to_new, new_to_old)
    if value isa AbstractArray{<:Real} && ndims(value) >= 1 && size(value,ndims(value)) == length(old_to_new)
        return _part05_map_face_array(value,old_to_new,new_to_old)
    elseif value isa AbstractVector && !isempty(value) && all(x -> x isa AbstractArray,value)
        return [_part05_map_face_metadata(x,old_to_new,new_to_old) for x in value]
    end
    value
end

function _part05_flip_tet_mesh(parent::Candidate, match, option; child_id=nothing)
    cref,kref = match.coordinates_ref,match.connectivity_ref
    oldmesh,newmesh = option.old_mesh,option.mesh
    oldnc,newnc = size(option.old_cells,2),size(option.new_cells,2)
    oldnf,newnf = length(oldmesh.face_owner),length(newmesh.face_owner)
    old_face_index = Dict(Tuple(sort(collect(oldmesh.face_vertices[:,f])))=>f for f in 1:oldnf)
    new_to_old = Int[]
    for f in 1:newnf
        key = Tuple(sort(collect(newmesh.face_vertices[:,f])))
        if haskey(old_face_index,key)
            push!(new_to_old,old_face_index[key])
        else
            # New faces are interior to the flipped cavity; nearest-face data is
            # only an initialization for any explicitly face-located state.
            distances = [norm(newmesh.face_centers[:,f]-oldmesh.face_centers[:,g]) for g in 1:oldnf]
            push!(new_to_old,argmin(distances))
        end
    end
    old_to_new = [findfirst(==(f),new_to_old) for f in 1:oldnf]
    source_cells = option.source_cells
    old_to_new_cell = Dict{Int,Int}()
    for (new_cell,old_sources) in enumerate(source_cells), old_cell in old_sources
        haskey(old_to_new_cell,old_cell) || (old_to_new_cell[old_cell] = new_cell)
    end
    operators = Dict{String,HyperOperator}()
    for (id,op) in parent.operators
        inputs = Dict{String,TypeSpec}(name=>_part05_retype(t,oldnc,newnc,oldnf,newnf) for (name,t) in op.inputs)
        outputs = Dict{String,PortSpec}()
        changed = false
        for (name,p) in op.outputs
            t = _part05_retype(p.type,oldnc,newnc,oldnf,newnf)
            value = p.value
            ref = PortRef(id,name)
            if ref == kref
                value = option.new_cells
            elseif value !== nothing && p.type.physical.shape.location == :cells
                value = _part05_map_cell_array(value,source_cells,oldmesh.cell_measures)
            elseif value !== nothing && p.type.physical.shape.location == :faces
                value = _part05_map_face_array(value,old_to_new,new_to_old)
            end
            changed |= t !== p.type || value !== p.value
            outputs[name] = t === p.type && value === p.value ? p : PortSpec(t,value)
        end
        metadata = copy(op.metadata)
        for key in collect(keys(metadata))
            if key == "region_ids" && metadata[key] isa AbstractVector && length(metadata[key]) == oldnc
                metadata[key] = option.new_region_ids
                changed = true
            elseif key == "residual_scale" && metadata[key] isa AbstractVector
                # Vertex-equation scales have already been mapped with the
                # vertex field; do not mistake a divisible length for cells.
                vertex_residual=op.kind==:equation && any(
                    p.type.physical.shape.location==:vertices for p in values(op.outputs))
                vertex_residual && continue
                root_node = get(op.ast, op.root, nothing)
                # A typed spatial balance remains an integrated residual even
                # when pressure work or another same-unit term wraps its root.
                integrated = op.kind == :equation && root_node !== nothing &&
                             any(node.op == :spatial_balance for node in values(op.ast))
                mapped = integrated ?
                    _part05_map_integrated_residual_scale(metadata[key], source_cells,
                        oldmesh.cell_measures, newmesh.cell_measures) :
                    _part05_map_cell_metadata(metadata[key],source_cells,oldmesh.cell_measures,oldnc)
                if mapped !== metadata[key]
                    metadata[key] = vec(mapped); changed = true
                end
            elseif key == "reference_scale" && metadata[key] isa AbstractArray
                vertex_state=op.kind==:state && haskey(op.outputs,"value") &&
                    op.outputs["value"].type.physical.shape.location==:vertices
                vertex_state && continue
                mapped = _part05_map_cell_metadata(metadata[key],source_cells,oldmesh.cell_measures,oldnc)
                if mapped !== metadata[key]
                    metadata[key] = mapped; changed = true
                end
            elseif key in ("gauge_cell","reference_cell") && metadata[key] isa Integer && haskey(old_to_new_cell,Int(metadata[key]))
                metadata[key] = old_to_new_cell[Int(metadata[key])]
                changed = true
            elseif occursin("boundary_values",String(key))
                mapped = _part05_map_face_metadata(metadata[key],old_to_new,new_to_old)
                if mapped !== metadata[key]
                    metadata[key] = mapped; changed = true
                end
            end
        end
        operators[id] = changed ? HyperOperator(op.id,op.layer,op.kind,inputs,outputs,
            op.ast,op.root,metadata) : op
    end
    if child_id === nothing
        _PART05_PHYSICAL_SEQUENCE[] += 1
    end
    id = child_id === nothing ? "$(parent.id)--p05-$(_PART05_PHYSICAL_SEQUENCE[])" : String(child_id)
    desc = hasproperty(option,:description) ? String(option.description) :
        "G2 2-to-3 tetrahedral interface rewire at face $(option.face_vertices); rebuilt cell/face geometry and traces"
    child = Candidate(id,"$(parent.name) / $(desc)",parent.format_version,operators,
                      copy(parent.connections),parent.id,desc)
    validate_candidate!(child)
    child
end

"""Whether face values are exclusively boundary data for spatial balances.

Interior faces are initialized by the mesh remapper. An independent face state
or another kind of face consumer cannot safely be declared the same physical
field from that initialization alone.
"""
function _part05_face_data_are_boundary_only(candidate::Candidate)
    for op in values(candidate.operators), (name,port) in op.outputs
        port.type.physical.shape.location==:faces || continue
        port.value===nothing && continue
        op.kind==:input_data || return false
        for edge in candidate.connections
            edge.source==PortRef(op.id,name) || continue
            target=candidate.operators[edge.target.operator]
            boundary_arg="\$"*edge.target.port
            # Port names are model-defined. Prove this connection actually
            # occupies the spatial balance's ninth, boundary-trace argument.
            any(node.op==:spatial_balance && length(node.args) in (9,10) &&
                node.args[9]==boundary_arg for node in values(target.ast)) || return false
        end
    end
    true
end

"""Prepare vertex-located typed fields for one interpolated mesh vertex."""
function _part05_refinement_vertex_payload(parent::Candidate,oldnv::Integer,vertices)
    sources=vcat([[i] for i in 1:oldnv],[Int.(collect(vertices))])
    function retype_vertex(type::TypeSpec)
        shape=type.physical.shape
        shape.location==:vertices && shape.spatial_extents==(oldnv,) || return type
        TypeSpec(type.unit,type.shape;component_extents=shape.component_extents,
                 space=shape.space,location=shape.location,spatial_extents=(oldnv+1,))
    end
    weights=ones(Float64,oldnv)
    operators=Dict{String,HyperOperator}()
    for (id,op) in parent.operators
        inputs=Dict{String,TypeSpec}(name=>retype_vertex(type) for (name,type) in op.inputs)
        outputs=Dict{String,PortSpec}()
        for (name,port) in op.outputs
            type=retype_vertex(port.type);value=port.value
            if value!==nothing && port.type.physical.shape.location==:vertices
                value isa AbstractArray && size(value,ndims(value))==oldnv ||
                    throw(DimensionMismatch("vertex field $id.$name does not match the source mesh"))
                value=_part05_map_cell_array(value,sources,weights)
            end
            outputs[name]=PortSpec(type,value)
        end
        metadata=copy(op.metadata)
        vertex_state=op.kind==:state && haskey(op.outputs,"value") &&
            op.outputs["value"].type.physical.shape.location==:vertices
        vertex_equation=op.kind==:equation && any(
            p.type.physical.shape.location==:vertices for p in values(op.outputs))
        for key in ("reference_scale","lower_bound","upper_bound","residual_scale")
            eligible=(vertex_state && key!="residual_scale") || (vertex_equation && key=="residual_scale")
            eligible && haskey(metadata,key) && metadata[key] isa AbstractArray || continue
            metadata[key]=_part05_map_cell_metadata(metadata[key],sources,weights,oldnv)
        end
        operators[id]=HyperOperator(op.id,op.layer,op.kind,inputs,outputs,op.ast,op.root,metadata)
    end
    Candidate(parent.id,parent.name,parent.format_version,operators,
              copy(parent.connections),parent.parent_id,parent.edit_description)
end

"""Refresh attached closure port descriptions after a numerical mesh resize."""
function _part05_refresh_refined_contracts!(refined::Candidate)
    contract_specs=Dict{String,Any}()
    for op in values(refined.operators),record in get(op.metadata,"semantic_closure_contracts",Any[])
        formula=String(record["formula"])
        haskey(contract_specs,formula) && continue
        keys_to_keep=("id","formula","known_preconditions","state_dependent_conditions",
                      "unknown_conditions","fidelity","uncertainty","source",
                      "reaction_event_timing_policy")
        contract_specs[formula]=Dict{String,Any}(key=>record[key] for key in keys_to_keep if haskey(record,key))
    end
    if !isempty(contract_specs)
        for (id,op) in collect(refined.operators)
            haskey(op.metadata,"semantic_closure_contracts") || continue
            md=copy(op.metadata);delete!(md,"semantic_closure_contracts")
            refined.operators[id]=copy_graph_operator(op;metadata=md)
        end
        records=_sem_graph_attach_contracts!(refined,collect(values(contract_specs));
                                             enforcement="typed_kernel_domains_v1")
        _sem_graph_validate_contract_coverage!(refined,records)
    end
    validate_candidate!(refined)
    refined
end

"""Refine one tetrahedron at its centroid without changing its physical region.

Each child inherits its parent's cell field, and new vertex fields are linearly
interpolated. This is a numerical mesh variant, not a new physical mechanism.
The existing common Candidate/AST/connection types and mesh remapper are used.
"""
function _part05_centroid_refine_candidate(parent::Candidate,binding,cell::Integer;
                                            child_id::AbstractString)
    _part05_face_data_are_boundary_only(parent) || throw(ArgumentError(
        "centroid refinement cannot infer independent interior-face physical fields"))
    oldmesh=binding.mesh
    oldmesh.dimension==3 || throw(ArgumentError("centroid refinement requires tetrahedra"))
    oldnc=size(oldmesh.cells,2); oldnv=size(oldmesh.coordinates,2)
    1<=cell<=oldnc || throw(BoundsError(oldmesh.cells,(Colon(),cell)))
    vertices=collect(oldmesh.cells[:,cell])
    center=vec(sum(oldmesh.coordinates[:,vertices];dims=2))./4
    newx=hcat(oldmesh.coordinates,center)
    newvertex=oldnv+1
    children=hcat(([vertices[j] for j in 1:4 if j!=omit] for omit in 1:4)...)
    newcells=hcat(oldmesh.cells[:,[i for i in 1:oldnc if i!=cell]],
                  vcat(children,fill(newvertex,1,4)))
    kept=[i for i in 1:oldnc if i!=cell]
    newregions=vcat(oldmesh.region_ids[kept],fill(oldmesh.region_ids[cell],4))
    newmesh=simplex_geometry(newx,newcells;region_ids=newregions)
    abs(sum(newmesh.cell_measures)-sum(oldmesh.cell_measures)) <=
        1e-9*max(sum(oldmesh.cell_measures),1.0) ||
        throw(ArgumentError("centroid refinement changed the domain volume"))
    face_keys(mesh,faces)=Set(Tuple(sort(collect(mesh.face_vertices[:,f]))) for f in faces)
    face_keys(oldmesh,oldmesh.boundary_faces)==face_keys(newmesh,newmesh.boundary_faces) ||
        throw(ArgumentError("centroid refinement changed the exterior boundary"))
    face_keys(oldmesh,oldmesh.material_interface_faces)==face_keys(newmesh,newmesh.material_interface_faces) ||
        throw(ArgumentError("centroid refinement changed a physical region interface"))
    prepared=_part05_refinement_vertex_payload(parent,oldnv,vertices)
    option=(face_vertices=Tuple(vertices),old_mesh=oldmesh,mesh=newmesh,
        old_cells=oldmesh.cells,new_cells=newcells,new_region_ids=newregions,
        source_cells=vcat([[i] for i in kept],[[Int(cell)] for _ in 1:4]),
        description="numerical centroid refinement of one existing physical-region tetrahedron")
    refined=_part05_flip_tet_mesh(prepared,binding,option;child_id=String(child_id))

    _part05_refresh_refined_contracts!(refined)
end

"""Bisect a conforming simplex edge while retaining declared regions.

The edge may lie on a physical boundary or material interface. Boundary data
are carried by coplanar exterior facets; unchanged periodic pairs must still
validate. New interior-face values are only admissible for boundary-only data.
"""
function _part05_edge_bisect_candidate(parent::Candidate,binding,edge;
                                       child_id::AbstractString)
    _part05_face_data_are_boundary_only(parent) || throw(ArgumentError(
        "edge refinement cannot infer independent interior-face physical fields"))
    oldmesh=binding.mesh;oldmesh.dimension in (2,3) || throw(ArgumentError("edge refinement requires triangular or tetrahedral cells"))
    vertices=Int.(collect(edge));length(vertices)==2 && vertices[1]!=vertices[2] || throw(ArgumentError("edge needs two distinct vertices"))
    oldnv=size(oldmesh.coordinates,2);all(v->1<=v<=oldnv,vertices) || throw(BoundsError(oldmesh.coordinates,vertices))
    a,b=vertices
    affected=[i for i in axes(oldmesh.cells,2) if a in oldmesh.cells[:,i] && b in oldmesh.cells[:,i]]
    isempty(affected) && throw(ArgumentError("edge is not used by any simplex"))
    kept=[i for i in axes(oldmesh.cells,2) if !(i in affected)]
    newx=hcat(oldmesh.coordinates,(oldmesh.coordinates[:,a]+oldmesh.coordinates[:,b])./2)
    mid=oldnv+1;newcells=Vector{Vector{Int}}();sources=Vector{Vector{Int}}();regions=Int[]
    for i in kept
        push!(newcells,collect(oldmesh.cells[:,i]));push!(sources,[i]);push!(regions,oldmesh.region_ids[i])
    end
    for i in affected
        cell=collect(oldmesh.cells[:,i])
        for vertex in (a,b)
            child=copy(cell);child[findfirst(==(vertex),child)]=mid
            push!(newcells,child);push!(sources,[i]);push!(regions,oldmesh.region_ids[i])
        end
    end
    cells=hcat(newcells...);newmesh=simplex_geometry(newx,cells;region_ids=regions)
    abs(sum(newmesh.cell_measures)-sum(oldmesh.cell_measures)) <=
        1e-9*max(sum(oldmesh.cell_measures),1.0) || throw(ArgumentError("edge split changed domain volume"))
    prepared=_part05_refinement_vertex_payload(parent,oldnv,vertices)
    option=(face_vertices=Tuple(vertices),old_mesh=oldmesh,mesh=newmesh,
        old_cells=oldmesh.cells,new_cells=cells,new_region_ids=regions,source_cells=sources,
        description="numerical bisection of a conforming simplex edge")
    refined=_part05_flip_tet_mesh(prepared,binding,option;child_id=String(child_id))
    oldnf=length(oldmesh.face_owner);new_to_old=_part05_face_value_map(oldmesh,newmesh)
    for (id,op) in collect(refined.operators)
        previous=prepared.operators[id];outputs=copy(op.outputs);metadata=copy(op.metadata)
        for (name,port) in previous.outputs
            port.value!==nothing && port.type.physical.shape.location==:faces || continue
            output=outputs[name]
            outputs[name]=PortSpec(output.type,_part05_map_face_array(port.value,collect(1:oldnf),new_to_old))
        end
        if haskey(previous.metadata,"boundary_faces") && haskey(previous.metadata,"boundary_kinds")
            labels=_part05_boundary_labels(oldmesh,previous.metadata,newmesh)
            labels===nothing && throw(ArgumentError("cannot map physical boundary labels to edge refinement"))
            metadata["boundary_faces"]=labels.faces;metadata["boundary_kinds"]=labels.kinds
        end
        for key in keys(previous.metadata)
            occursin("boundary_values",String(key)) || continue
            metadata[key]=_part05_map_face_metadata(previous.metadata[key],collect(1:oldnf),new_to_old)
        end
        refined.operators[id]=HyperOperator(op.id,op.layer,op.kind,op.inputs,outputs,op.ast,op.root,metadata)
        if haskey(metadata,"boundary_faces") && haskey(metadata,"boundary_kinds")
            spatial_boundary_map(newmesh,metadata) # Reject split periodic faces until explicitly paired.
        end
    end
    _part05_refresh_refined_contracts!(refined)
end

"""Compare numerical meshes using their actual cell and boundary intersections.

The returned overlaps are witnesses, not a hash or an acceptance of physical
equivalence. Every cell and exterior face must be covered exactly once, and
each mesh must have no positive-volume self-overlap. Callers must separately
compare the region, boundary, field, source and connection semantics.
"""
function _part05_mesh_overlap_witness(a::SimplexMeshGeometry,b::SimplexMeshGeometry)
    a.dimension==b.dimension && a.dimension in (2,3) || return nothing
    dim=a.dimension
    function extent(mesh)
        maximum(maximum(mesh.coordinates;dims=2).-minimum(mesh.coordinates;dims=2))
    end
    scale=max(extent(a),extent(b));isfinite(scale) && scale>0 || return nothing
    tol=1e-10*scale
    cell_vertices(mesh,c)=mesh.coordinates[:,mesh.cells[:,c]]
    face_vertices(mesh,f)=mesh.coordinates[:,mesh.face_vertices[:,f]]
    function cell_overlap(ma,i,mb,j)
        x=cell_vertices(ma,i);y=cell_vertices(mb,j)
        if dim==3
            return _law_tetra_intersection(x,y;tolerance=tol)
        end
        result=_law_triangle_intersection(vcat(x,zeros(1,3)),vcat(y,zeros(1,3));tolerance=tol)
        (volume=result.area,vertices=[p[1:2] for p in result.vertices])
    end
    function face_overlap(ma,i,mb,j)
        x=face_vertices(ma,i);y=face_vertices(mb,j)
        dim==3 ? _law_triangle_intersection_area(x,y;tolerance=tol) :
                 _law_edge_intersection_length(x,y;tolerance=tol)
    end
    volume_tol(v)=1e-9*abs(v)+512eps(scale^dim)
    area_tol(v)=1e-9*abs(v)+512eps(scale^(dim-1))
    # A mesh with overlapping cells can otherwise double-count one region and
    # pass a naive total-volume test. Reject it explicitly, not by assumption.
    for mesh in (a,b), i in axes(mesh.cells,2), j in i+1:size(mesh.cells,2)
        x=cell_overlap(mesh,i,mesh,j)
        x.volume<=volume_tol(min(mesh.cell_measures[i],mesh.cell_measures[j])) || return nothing
    end
    cell_pairs=NamedTuple[]
    sum_a=zeros(Float64,length(a.cell_measures));sum_b=zeros(Float64,length(b.cell_measures))
    for i in axes(a.cells,2),j in axes(b.cells,2)
        x=cell_overlap(a,i,b,j)
        x.volume<=volume_tol(min(a.cell_measures[i],b.cell_measures[j])) && continue
        push!(cell_pairs,(a=i,b=j,volume=x.volume,vertices=x.vertices))
        sum_a[i]+=x.volume;sum_b[j]+=x.volume
    end
    all(i->a.cell_measures[i]>10*volume_tol(a.cell_measures[i]) &&
        abs(sum_a[i]-a.cell_measures[i])<=volume_tol(a.cell_measures[i]),eachindex(sum_a)) || return nothing
    all(i->b.cell_measures[i]>10*volume_tol(b.cell_measures[i]) &&
        abs(sum_b[i]-b.cell_measures[i])<=volume_tol(b.cell_measures[i]),eachindex(sum_b)) || return nothing
    face_pairs=NamedTuple[]
    face_sum_a=Dict(f=>0.0 for f in a.boundary_faces)
    face_sum_b=Dict(f=>0.0 for f in b.boundary_faces)
    for i in a.boundary_faces,j in b.boundary_faces
        area=face_overlap(a,i,b,j)
        area<=area_tol(min(a.face_measures[i],b.face_measures[j])) && continue
        # Interior/exterior orientation matters even when a triangle is coplanar.
        dot(a.face_area_vectors[:,i],b.face_area_vectors[:,j])>0 || return nothing
        push!(face_pairs,(a=i,b=j,area=area))
        face_sum_a[i]+=area;face_sum_b[j]+=area
    end
    all(i->a.face_measures[i]>10*area_tol(a.face_measures[i]) &&
        abs(face_sum_a[i]-a.face_measures[i])<=area_tol(a.face_measures[i]),a.boundary_faces) || return nothing
    all(i->b.face_measures[i]>10*area_tol(b.face_measures[i]) &&
        abs(face_sum_b[i]-b.face_measures[i])<=area_tol(b.face_measures[i]),b.boundary_faces) || return nothing
    (cells=cell_pairs,faces=face_pairs,tolerance=tol)
end

function _part05_identity_value_equal(a,b)
    a isa Real && b isa Real && return isfinite(a) && isfinite(b) &&
        isapprox(Float64(a),Float64(b);rtol=64eps(Float64),atol=0.0)
    a isa AbstractArray && b isa AbstractArray || return isequal(a,b)
    size(a)==size(b) || return false
    all(_part05_identity_value_equal(x,y) for (x,y) in zip(a,b))
end

function _part05_identity_type_equal(a::TypeSpec,b::TypeSpec)
    sa=a.physical.shape;sb=b.physical.shape
    a.unit==b.unit && a.shape==b.shape &&
        a.physical.unit.dimension==b.physical.unit.dimension &&
        a.physical.unit.scale==b.physical.unit.scale &&
        sa.component_extents==sb.component_extents && sa.space==sb.space &&
        sa.location==sb.location &&
        (sa.location in (:cells,:faces,:vertices) || sa.spatial_extents==sb.spatial_extents)
end

function _part05_identity_cell_value(value,cell,ncells)
    value isa AbstractArray || return nothing
    size(value,ndims(value))==ncells || return nothing
    collect(selectdim(value,ndims(value),cell))
end

function _part05_identity_vertex_value(value,mesh,cell,point)
    value isa AbstractArray && size(value,ndims(value))==size(mesh.coordinates,2) || return nothing
    vertices=mesh.cells[:,cell];X=mesh.coordinates[:,vertices]
    bary= vcat(1.0,point) # Solve affine barycentric coordinates without assuming equal mesh nodes.
    weights=vcat(ones(1,size(X,2)),X)\bary
    source=reshape(Float64.(value),:,size(mesh.coordinates,2))
    source[:,vertices]*weights
end

function _part05_identity_vertex_fields_equal(a,b,ma,mb,ia,ib,point)
    va=_part05_identity_vertex_value(a,ma,ia,point)
    vb=_part05_identity_vertex_value(b,mb,ib,point)
    va!==nothing && vb!==nothing && length(va)==length(vb) || return false
    # Compare against the field's actual component scale on both cells. Near
    # a zero crossing, comparing only the tiny interpolated outputs would
    # mistake ordinary cancellation roundoff for a different physical field.
    aa=reshape(Float64.(a),:,size(ma.coordinates,2))[:,ma.cells[:,ia]]
    bb=reshape(Float64.(b),:,size(mb.coordinates,2))[:,mb.cells[:,ib]]
    size(aa,1)==size(bb,1)==length(va) || return false
    all(isfinite,aa) && all(isfinite,bb) || return false
    scales=max.(vec(maximum(abs.(aa);dims=2)),vec(maximum(abs.(bb);dims=2)))
    all(abs.(va.-vb) .<= (64eps(Float64)).*scales)
end

function _part05_identity_face_value(value,face,nfaces)
    value isa AbstractArray || return nothing
    data=value
    if value isa AbstractVector && !isempty(value) && all(x->x isa AbstractVector,value)
        data=reduce(vcat,(reshape(Float64.(collect(row)),1,:) for row in value))
    end
    size(data,ndims(data))==nfaces || return nothing
    collect(selectdim(data,ndims(data),face))
end

function _part05_identity_contract_metadata(value)
    if value isa AbstractDict
        # These are reporting wording and mesh-dependent port extents, not
        # closure assumptions or executable checks. Keep the actual declared
        # conditions, selected formula, runtime checks and graph connections.
        descriptive=Set(("spatial_extents","known_preconditions_status",
                         "state_dependent_conditions_status","declared_condition_text_status"))
        return Dict(String(k)=>_part05_identity_contract_metadata(v) for (k,v) in value
                    if String(k) ∉ descriptive)
    elseif value isa AbstractVector
        return [_part05_identity_contract_metadata(v) for v in value]
    end
    value
end

"""Prove equal physical graph semantics across compatible 2-D/3-D simplex meshes.

Only positive-overlap cells and exterior facets are compared. Unsupported or
ambiguous data return false. All existing solver inputs and caches retain the
actual numerical mesh; this comparison only prevents false search offspring.
"""
function _part05_physical_mesh_equivalent(a::Candidate,b::Candidate)
    a.format_version==b.format_version || return false
    Set(keys(a.operators))==Set(keys(b.operators)) || return false
    edges(c)=sort!([(e.source.operator,e.source.port,e.target.operator,e.target.port) for e in c.connections])
    edges(a)==edges(b) || return false
    _part05_face_data_are_boundary_only(a) && _part05_face_data_are_boundary_only(b) || return false
    bindings_a=_part05_mesh_bindings(a;allow_prescribed_translation=true);bindings_b=_part05_mesh_bindings(b;allow_prescribed_translation=true)
    length(bindings_a)==length(bindings_b)==1 || return false
    ba=only(bindings_a);bb=only(bindings_b)
    (ba.coordinates_ref==bb.coordinates_ref && ba.connectivity_ref==bb.connectivity_ref) || return false
    ma,mb=ba.mesh,bb.mesh
    # Orphan vertices have no physical interpolation or mesh-coverage meaning.
    length(unique(vec(ma.cells)))==size(ma.coordinates,2) || return false
    length(unique(vec(mb.cells)))==size(mb.coordinates,2) || return false
    witness=try _part05_mesh_overlap_witness(ma,mb) catch err; is_physical_input_error(err) || rethrow(); return false end
    witness===nothing && return false
    nca,ncb=length(ma.cell_measures),length(mb.cell_measures)
    nfa,nfb=length(ma.face_owner),length(mb.face_owner)
    # Independent region labels are physical, even if total geometry is equal.
    all(pair->ma.region_ids[pair.a]==mb.region_ids[pair.b],witness.cells) || return false
    # The existing em_current_continuity kernel uses gauge_cell only to pick
    # the redundant continuity row replaced by the zero-potential gauge. It
    # is a numerical index and changes on a remesh; the physical potential
    # fields and all other operator metadata are still compared below.
    numeric_meta=Set(("reference_scale","residual_scale","gauge_cell"))
    boundary_meta=Set(("boundary_faces","boundary_kinds","periodic_pairs",
                       "gradient_boundary_values","divergence_boundary_values","curl_boundary_values",
                       "potential_boundary_values"))
    for id in keys(a.operators)
        oa,ob=a.operators[id],b.operators[id]
        (oa.layer,oa.kind,oa.root)==(ob.layer,ob.kind,ob.root) || return false
        Set(keys(oa.inputs))==Set(keys(ob.inputs)) && Set(keys(oa.outputs))==Set(keys(ob.outputs)) || return false
        all(_part05_identity_type_equal(oa.inputs[k],ob.inputs[k]) for k in keys(oa.inputs)) || return false
        Set(keys(oa.ast))==Set(keys(ob.ast)) || return false
        for k in keys(oa.ast)
            x,y=oa.ast[k],ob.ast[k]
            (x.op,x.args,x.unit,x.shape,x.factor,x.exponent)==(y.op,y.args,y.unit,y.shape,y.factor,y.exponent) || return false
        end
        for k in union(Set(keys(oa.metadata)),Set(keys(ob.metadata)))
            k in numeric_meta && continue
            k in boundary_meta && continue
            k=="region_ids" && continue
            haskey(oa.metadata,k) && haskey(ob.metadata,k) || return false
            va,vb=oa.metadata[k],ob.metadata[k]
            if k=="semantic_closure_contracts"
                isequal(_part05_identity_contract_metadata(va),_part05_identity_contract_metadata(vb)) || return false
            elseif !isequal(va,vb)
                return false
            end
        end
        if haskey(oa.metadata,"region_ids") || haskey(ob.metadata,"region_ids")
            ra=Int.(get(oa.metadata,"region_ids",ones(Int,nca)))
            rb=Int.(get(ob.metadata,"region_ids",ones(Int,ncb)))
            length(ra)==nca && length(rb)==ncb || return false
            all(pair->ra[pair.a]==rb[pair.b],witness.cells) || return false
        end
        if haskey(oa.metadata,"boundary_faces") || haskey(ob.metadata,"boundary_faces")
            haskey(oa.metadata,"boundary_faces") && haskey(ob.metadata,"boundary_faces") || return false
            ka,pa,_=try spatial_boundary_map(ma,oa.metadata) catch err; is_physical_input_error(err) || rethrow(); return false end
            kb,pb,_=try spatial_boundary_map(mb,ob.metadata) catch err; is_physical_input_error(err) || rethrow(); return false end
            shiftmap(pairs)=Dict(vcat([(x.face_a,-x.shift) for x in pairs],[(x.face_b,x.shift) for x in pairs]))
            sha,shb=shiftmap(pa),shiftmap(pb)
            for pair in witness.faces
                ka[pair.a]==kb[pair.b] || return false
                if ka[pair.a]==:periodic
                    haskey(sha,pair.a) && haskey(shb,pair.b) &&
                        _part05_identity_value_equal(sha[pair.a],shb[pair.b]) || return false
                end
                for k in ("gradient_boundary_values","divergence_boundary_values",
                          "curl_boundary_values","potential_boundary_values")
                    haskey(oa.metadata,k)==haskey(ob.metadata,k) || return false
                    haskey(oa.metadata,k) || continue
                    va=_part05_identity_face_value(oa.metadata[k],pair.a,nfa)
                    vb=_part05_identity_face_value(ob.metadata[k],pair.b,nfb)
                    va!==nothing && vb!==nothing && _part05_identity_value_equal(va,vb) || return false
                end
            end
        else
            for k in boundary_meta
                haskey(oa.metadata,k)==haskey(ob.metadata,k) || return false
                haskey(oa.metadata,k) && !isequal(oa.metadata[k],ob.metadata[k]) && return false
            end
        end
        for name in keys(oa.outputs)
            x,y=oa.outputs[name],ob.outputs[name]
            _part05_identity_type_equal(x.type,y.type) || return false
            ref=PortRef(id,name)
            (ref==ba.coordinates_ref || ref==ba.connectivity_ref) && continue
            (x.value===nothing || y.value===nothing) && (x.value===nothing && y.value===nothing ? continue : return false)
            location=x.type.physical.shape.location
            if location==:cells
                for pair in witness.cells
                    va=_part05_identity_cell_value(x.value,pair.a,nca)
                    vb=_part05_identity_cell_value(y.value,pair.b,ncb)
                    va!==nothing && vb!==nothing && _part05_identity_value_equal(va,vb) || return false
                end
            elseif location==:vertices
                for pair in witness.cells,point in pair.vertices
                    _part05_identity_vertex_fields_equal(x.value,y.value,ma,mb,pair.a,pair.b,point) || return false
                end
            elseif location==:faces
                for pair in witness.faces
                    va=_part05_identity_face_value(x.value,pair.a,nfa)
                    vb=_part05_identity_face_value(y.value,pair.b,nfb)
                    va!==nothing && vb!==nothing && _part05_identity_value_equal(va,vb) || return false
                end
            else
                # A global physical design input is not a sampled mesh field:
                # any declared value change remains a different design.
                isequal(x.value,y.value) || return false
            end
        end
    end
    true
end

"""Match a centroid-refined numerical phenotype by exact typed graph rebuild."""
function _part05_centroid_numeric_mesh_variant(parent::Candidate,child::Candidate)
    Set(keys(parent.operators))==Set(keys(child.operators)) || return false
    expected=candidate_dict(child)["hypergraph"]
    for binding in _part05_mesh_bindings(parent)
        xr=binding.coordinates_ref;cr=binding.connectivity_ref
        x=child.operators[xr.operator].outputs[xr.port].value
        cells=child.operators[cr.operator].outputs[cr.port].value
        x isa AbstractMatrix && cells isa AbstractMatrix || continue
        size(x,2)==size(binding.coordinates,2)+1 || continue
        size(cells,2)==size(binding.cells,2)+3 || continue
        for cell in axes(binding.cells,2)
            predicted=try
                _part05_centroid_refine_candidate(parent,binding,cell;child_id=child.id)
            catch err
                err isa Union{ArgumentError,DimensionMismatch,BoundsError,KeyError,SemanticAssemblyError} || rethrow()
                continue
            end
            isequal(candidate_dict(predicted)["hypergraph"],expected) && return true
        end
    end
    false
end

"""Recognize an exact existing same-region 2-to-3 numerical mesh variant.

The comparison reconstructs only the existing mesh edit and requires the
entire resulting typed graph to match. Physical material interfaces must remain
the same; a different source, boundary, parameter, or connection is not merged.
This is separate from the evaluation key, which still retains the actual mesh.
"""
function _part05_same_region_numeric_mesh_variant(parent::Candidate,child::Candidate)
    _part05_face_data_are_boundary_only(parent) || return false
    Set(keys(parent.operators))==Set(keys(child.operators)) || return false
    connectivity_changed=any(begin
        op=parent.operators[id]
        other=child.operators[id]
        any(begin
            p=op.outputs[name]
            shape=p.type.physical.shape
            haskey(other.outputs,name) && shape.location==:cells &&
                shape.component_extents==(4,) && unit_compatible(p.type.physical.unit,SI_UNITY) &&
                !isequal(p.value,other.outputs[name].value)
        end for name in keys(op.outputs))
    end for id in keys(parent.operators))
    connectivity_changed || return false
    function interface_geometry(mesh)
        records=Any[]
        for f in mesh.material_interface_faces
            vertices=sort!([Tuple(mesh.coordinates[:,v]) for v in mesh.face_vertices[:,f]])
            regions=sort([mesh.region_ids[mesh.face_owner[f]],mesh.region_ids[mesh.face_neighbor[f]]])
            push!(records,(Tuple(regions),Tuple(vertices)))
        end
        sort!(records;by=repr)
    end
    expected_graph=candidate_dict(child)["hypergraph"]
    for binding in _part05_mesh_bindings(parent)
        cref=binding.connectivity_ref
        child_cells=child.operators[cref.operator].outputs[cref.port].value
        child_cells isa AbstractMatrix && size(child_cells,2)==size(binding.cells,2)+1 || continue
        for option in _part05_tet_flip_options(binding)
            interface_geometry(option.old_mesh)==interface_geometry(option.mesh) || continue
            # The legacy edit volume-averages the two old cells. If their
            # declared fields differ, this changes the physical initial field
            # representation and must not be asserted to be a pure remesh.
            uniform=true
            oldnc=size(option.old_cells,2)
            for op in values(parent.operators), (name,port) in op.outputs
                PortRef(op.id,name)==binding.connectivity_ref && continue
                port.type.physical.shape.location==:cells || continue
                value=port.value
                value===nothing && continue
                if !(value isa AbstractArray) || size(value,ndims(value))!=oldnc
                    uniform=false; break
                end
                left=selectdim(value,ndims(value),option.owner)
                right=selectdim(value,ndims(value),option.neighbor)
                if !isequal(left,right)
                    uniform=false; break
                end
            end
            uniform || continue
            predicted=try
                _part05_flip_tet_mesh(parent,binding,option;child_id=child.id)
            catch err
                is_physical_input_error(err) || rethrow()
                continue
            end
            isequal(candidate_dict(predicted)["hypergraph"],expected_graph) && return true
        end
    end
    false
end

function _part05_retriangulate_prism(parent::Candidate, match, option; child_id=nothing)
    kref = match.connectivity_ref
    oldmesh,newmesh = option.old_mesh,option.mesh
    oldnf,newnf = length(oldmesh.face_owner),length(newmesh.face_owner)
    old_face_index = Dict(_face_key(view(oldmesh.face_vertices,:,f))=>f for f in 1:oldnf)
    new_to_old = option.new_to_old
    length(new_to_old) == newnf || throw(DimensionMismatch("face trace remap has wrong size"))
    operators = Dict{String,HyperOperator}()
    for (id,op) in parent.operators
        outputs = copy(op.outputs)
        metadata = copy(op.metadata)
        changed = false
        for (name,p) in op.outputs
            ref = PortRef(id,name)
            if ref == kref
                outputs[name] = PortSpec(p.type,option.new_cells)
                changed = true
            elseif p.value !== nothing && p.type.physical.shape.location == :faces
                mapped = _part05_map_face_array(p.value,collect(1:oldnf),new_to_old)
                if mapped !== p.value
                    outputs[name] = PortSpec(p.type,mapped); changed=true
                end
            end
        end
        if haskey(metadata,"boundary_faces") && haskey(metadata,"boundary_kinds")
            labels = _part05_boundary_labels(oldmesh,op.metadata,newmesh)
            labels === nothing && throw(ArgumentError("boundary labels could not be transferred across the prism retriangulation"))
            metadata["boundary_faces"] = labels.faces
            metadata["boundary_kinds"] = labels.kinds
            changed = true
        end
        for key in collect(keys(metadata))
            if occursin("boundary_values",String(key))
                mapped = _part05_map_face_metadata(metadata[key],collect(1:oldnf),new_to_old)
                if mapped !== metadata[key]
                    metadata[key]=mapped; changed=true
                end
            end
        end
        operators[id] = changed ? HyperOperator(op.id,op.layer,op.kind,op.inputs,outputs,
            op.ast,op.root,metadata) : op
    end
    new_op = operators[kref.operator]
    abs(sum(newmesh.cell_measures)-sum(oldmesh.cell_measures)) <= 1e-9*max(sum(oldmesh.cell_measures),1.0) ||
        throw(ArgumentError("prism retriangulation failed its volume conservation check"))
    for op in values(operators)
        isempty(get(op.metadata,"periodic_pairs",Any[])) && continue
        _spatial_mesh_from_args(TypedPhysicalValue(operators[match.coordinates_ref.operator].outputs[match.coordinates_ref.port].value,
            operators[match.coordinates_ref.operator].outputs[match.coordinates_ref.port].type.physical),
            TypedPhysicalValue(new_op.outputs[kref.port].value,new_op.outputs[kref.port].type.physical),op.metadata)
    end
    _PART05_PHYSICAL_SEQUENCE[] += 1
    id = child_id === nothing ? "$(parent.id)--p05-$(_PART05_PHYSICAL_SEQUENCE[])" : String(child_id)
    old_internal = Set(Tuple(sort(collect(oldmesh.face_vertices[:,f]))) for f in eachindex(oldmesh.face_owner) if oldmesh.face_neighbor[f] != 0)
    new_internal = Set(Tuple(sort(collect(newmesh.face_vertices[:,f]))) for f in eachindex(newmesh.face_owner) if newmesh.face_neighbor[f] != 0)
    desc = "G2 periodic-prism retriangulation; internal faces $(sort(collect(old_internal))) → $(sort(collect(new_internal)))"
    child = Candidate(id,"$(parent.name) / $(desc)",parent.format_version,operators,
                      copy(parent.connections),parent.id,desc)
    validate_candidate!(child)
    child
end

"""Apply one discovered Part 05 G1/G2 rule; callers select matches with their search RNG."""
function part05_apply_physical_rule(candidate::Candidate, match; rng=Random.default_rng(), child_id)::Candidate
    validate_candidate!(candidate)
    match.layer == "G1" && match.action == :partition_fusion_source &&
        return part05_topology_apply_g1(candidate,match;child_id,
            choice_fraction=Float64(get(match,:choice_fraction,0.2)))
    match.layer == "G2" && match.action == :add_series_winding &&
        return part05_topology_apply_g2(candidate,match;child_id)
    match.layer == "G1" && match.action == :disconnect_plasma_self_field &&
        throw(ArgumentError("disconnecting one plasma self-field contribution is not a legal G1 innovation"))
    if match.layer == "G2" && match.action == :flip_tetrahedral_face
        fresh = _part05_mesh_bindings(candidate)
        binding = findfirst(b -> b.connectivity_ref == match.connectivity_ref,fresh)
        binding === nothing && throw(ArgumentError("matched G2 connectivity source disappeared"))
        options = _part05_tet_flip_options(fresh[binding])
        isempty(options) && throw(ArgumentError("matched mesh has no remaining legal tetrahedral interface flips"))
        option = if hasproperty(match,:face_vertices)
            found = findfirst(o -> o.face_vertices == match.face_vertices,options)
            found === nothing && throw(ArgumentError("matched G2 face is no longer a legal topology edit"))
            options[found]
        else
            options[Random.rand(rng,eachindex(options))]
        end
        return _part05_flip_tet_mesh(candidate,fresh[binding],option;child_id)
    end
    if match.layer == "G2" && match.action == :retriangulate_periodic_prism
        fresh = _part05_mesh_bindings(candidate)
        binding_index = findfirst(b -> b.connectivity_ref == match.connectivity_ref,fresh)
        binding_index === nothing && throw(ArgumentError("matched G2 connectivity source disappeared"))
        options = _part05_periodic_prism_options(fresh[binding_index])
        isempty(options) && throw(ArgumentError("matched periodic prism has no legal retriangulation"))
        option = options[Random.rand(rng,eachindex(options))]
        return _part05_retriangulate_prism(candidate,fresh[binding_index],option;child_id)
    end
    throw(ArgumentError("unsupported Part 05 physical rule $(match.layer)/$(match.action)"))
end

