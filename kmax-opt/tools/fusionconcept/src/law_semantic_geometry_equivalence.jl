"""Return a mesh-order-independent physical identity for the bounded G2 overlay."""
function _sem_graph_physical_design_identity(candidate::Candidate,g2::AbstractDict,
                                               surface_spec::AbstractDict)
    coordinate_ports=Tuple{String,String,Matrix{Float64}}[]
    metre=parse_si_unit("m")
    for (operator_id,operator) in candidate.operators
        operator.kind in (:input_data,:state) || continue
        for (port_name,port) in operator.outputs
            value=port.value
            value isa AbstractMatrix || continue
            size(value,1)==3 || continue
            port.type.physical.shape.location==:vertices || continue
            port.type.physical.shape.component_extents==(3,) || continue
            unit_compatible(port.type.physical.unit,metre) || continue
            push!(coordinate_ports,(operator_id,port_name,Float64.(value)))
        end
    end
    length(coordinate_ports)==1 || throw(ArgumentError(
        "bounded physical-design identity requires exactly one typed 3-D coordinate matrix in metres; found $(length(coordinate_ports))"))
    coordinate_operator,coordinate_port,coordinates=only(coordinate_ports)
    point(vertex_id::Integer)=begin
        1<=vertex_id<=size(coordinates,2) || throw(ArgumentError(
            "physical-design identity references missing vertex $vertex_id"))
        Float64.(collect(view(coordinates,:,Int(vertex_id))))
    end
    # A cell's region assignment describes a physical material partition, not
    # merely tetrahedron numbering. Retain its actual geometric interfaces;
    # comparing only the vertex cloud can falsely equate different designs.
    region_partitions=Any[]
    physical_vertices=Set{Tuple{Vararg{Float64}}}()
    for op in operators_using_primitive(candidate,:spatial_balance)
        haskey(op.inputs,"coordinates") && haskey(op.inputs,"connectivity") || continue
        xref=connected_source(candidate,PortRef(op.id,"coordinates"))
        cref=connected_source(candidate,PortRef(op.id,"connectivity"))
        coordinate_op=candidate.operators[xref.operator]
        coordinate_value=coordinate_op.outputs[xref.port].value
        if coordinate_value===nothing && coordinate_op.kind==:ast &&
           haskey(coordinate_op.ast,coordinate_op.root) && coordinate_op.ast[coordinate_op.root].op==:translate_vertices
            reference_ref=connected_source(candidate,PortRef(coordinate_op.id,"reference_coordinates"))
            coordinate_value=candidate.operators[reference_ref.operator].outputs[reference_ref.port].value
        end
        coordinate_value isa AbstractMatrix || throw(ArgumentError("physical mesh identity requires explicit reference coordinates"))
        x=Matrix{Float64}(coordinate_value)
        raw_cells=candidate.operators[cref.operator].outputs[cref.port].value
        all(isinteger,raw_cells) || throw(ArgumentError("region interface connectivity must use integer indices"))
        cells=round.(Int,raw_cells)
        regions=Int.(get(op.metadata,"region_ids",ones(Int,size(cells,2))))
        mesh=simplex_geometry(x,cells;region_ids=regions)
        for f in union(mesh.boundary_faces,mesh.material_interface_faces), v in mesh.face_vertices[:,f]
            push!(physical_vertices,Tuple(mesh.coordinates[:,v]))
        end
        interfaces=Any[]
        for f in mesh.material_interface_faces
            vertices=[collect(mesh.coordinates[:,v]) for v in mesh.face_vertices[:,f]]
            sort!(vertices;by=Tuple)
            pair=sort([mesh.region_ids[mesh.face_owner[f]],mesh.region_ids[mesh.face_neighbor[f]]])
            push!(interfaces,Dict("regions"=>pair,"face_vertices_m"=>vertices))
        end
        sort!(interfaces;by=repr)
        push!(region_partitions,Dict("operator"=>op.id,"material_interface_faces"=>interfaces))
    end
    sort!(region_partitions;by=repr)
    isempty(physical_vertices) && throw(ArgumentError("physical geometry has no recorded boundary vertices"))
    point_set=[collect(v) for v in sort!(collect(physical_vertices))]
    cross_section_ids=Int.(get(surface_spec,"cross_section_vertex_ids",Int[]))
    periodic_pairs=Vector{Vector{Vector{Float64}}}()
    for pair in get(surface_spec,"periodic_vertex_pairs",Any[])
        length(pair)==2 || throw(ArgumentError("physical-design periodic vertex pair must have two entries"))
        push!(periodic_pairs,[point(Int(pair[1])),point(Int(pair[2]))])
    end
    sort!(periodic_pairs;by=pair->(Tuple(pair[1]),Tuple(pair[2])))
    cross_section_points=[point(id) for id in cross_section_ids]
    sort!(cross_section_points;by=Tuple)
    typed_connections=sort!(["$(edge.source.operator).$(edge.source.port) -> $(edge.target.operator).$(edge.target.port)"
        for edge in candidate.connections])
    ast_formulas=String[]
    for (operator_id,operator) in candidate.operators
        operator.kind in (:ast,:equation) || continue
        for node_id in sort!(collect(keys(operator.ast)))
            node=operator.ast[node_id]
            push!(ast_formulas,"$operator_id.$node_id=$(node.op)")
        end
    end
    sort!(ast_formulas)
    signature=Dict{String,Any}(
        "physical_geometry_boundary_vertex_set_m"=>point_set,
        "material_interface_facets"=>region_partitions,
        "periodic_cross_section_vertices_m"=>cross_section_points,
        "periodic_vertex_pairs_m"=>periodic_pairs,
        "surface_id"=>String(get(surface_spec,"surface_id","")),
        "periodic_axis_component"=>Int(get(surface_spec,"periodic_axis_component",0)),
        "periodic_length_m"=>Float64(get(surface_spec,"periodic_length_m",NaN)),
        "current_potential_basis"=>String(get(g2,"basis","")),
        "current_potential_gauge"=>String(get(g2,"gauge","")),
        "current_potential_harmonic_number"=>Int(get(surface_spec,"harmonic_number",0)),
        "current_potential_coefficient_A"=>Float64(get(g2,"initial_streamfunction_coefficient_A",NaN)),
        "current_source_operator_semantics"=>String(get(g2,"source_operator","")),
        "typed_connection_semantics"=>typed_connections,
        "typed_ast_formula_graph"=>ast_formulas)
    Dict{String,Any}("method"=>"bounded source, typed connections and mesh-derived interface record; no file hash or candidate-name lookup",
        "identity_completeness"=>"partial: parameters and retriangulated region boundaries require further comparison; inequality can mean different physical partition or discretization",
        "coordinate_source"=>"$coordinate_operator.$coordinate_port",
        "excluded_numerical_phenotype"=>["simplex connectivity and cell/face/edge numbering",
            "mesh refinement or tetrahedralization", "solver and discretization settings",
            "candidate ID, name, and parent metadata"],
        "signature"=>signature)
end

"""Conservatively recognize a vertex renumbering of the same typed graph.

This is a physical-design comparison for the existing search, not an evaluation
cache key. It returns false when it cannot establish equivalence. Cell order,
region assignments, physical parameters, boundaries and all other values must
still match; arbitrary remeshing/refinement is deliberately not inferred.
"""
function semantic_mesh_relabel_equivalent(a::Candidate,b::Candidate)
    function context(candidate)
        records=[op.metadata["semantic_mesh_identity_context"] for op in values(candidate.operators)
                 if haskey(op.metadata,"semantic_mesh_identity_context")]
        length(records)==1 && return only(records)
        isempty(records) || return nothing
        # Existing typed candidates may predate semantic overlays. Infer only a
        # single explicit mesh binding from their real spatial-balance edges;
        # the rest of the graph and all physical values are compared below.
        refs=Tuple{String,String,String,String}[]
        for op in operators_using_primitive(candidate,:spatial_balance)
            haskey(op.inputs,"coordinates") && haskey(op.inputs,"connectivity") || continue
            x=try connected_source(candidate,PortRef(op.id,"coordinates")) catch err; (is_physical_input_error(err) || err isa KeyError) || rethrow(); return nothing end
            c=try connected_source(candidate,PortRef(op.id,"connectivity")) catch err; (is_physical_input_error(err) || err isa KeyError) || rethrow(); return nothing end
            push!(refs,(x.operator,x.port,c.operator,c.port))
        end
        unique!(refs)
        length(refs)==1 || return nothing
        xop,xport,cop,cport=only(refs)
        Dict{String,Any}("coordinate_ref"=>"$xop.$xport",
                         "connectivity_ref"=>"$cop.$cport")
    end
    ca=context(a); cb=context(b)
    (ca===nothing || cb===nothing) && return false
    # A source's quadrature settings are numerical; they are checked against
    # the actual source graph separately, not compared as physical identity.
    plain_context(c)=Dict(k=>v for (k,v) in c if k!="surface_spec")
    isequal(plain_context(ca),plain_context(cb)) || return false
    a.format_version==b.format_version || return false
    Set(keys(a.operators))==Set(keys(b.operators)) || return false
    edges(c)=sort!([(e.source.operator,e.source.port,e.target.operator,e.target.port)
                    for e in c.connections])
    edges(a)==edges(b) || return false
    xref=_sem_graph_ref(String(ca["coordinate_ref"]),"mesh identity coordinate_ref")
    cref=_sem_graph_ref(String(ca["connectivity_ref"]),"mesh identity connectivity_ref")
    xa=a.operators[xref.operator].outputs[xref.port].value
    xb=b.operators[xref.operator].outputs[xref.port].value
    xa isa AbstractMatrix && xb isa AbstractMatrix || return false
    size(xa,1)==size(xb,1)==3 && size(xa,2)==size(xb,2) || return false
    point(x,i)=Tuple(Float64.(x[:,Int(i)]))
    cloud(x)=sort!([point(x,i) for i in axes(x,2)])
    cloud(xa)==cloud(xb) || return false
    length(unique(cloud(xa)))==size(xa,2) || return false
    function cell_geometry(cells,x)
        cells isa AbstractMatrix || return nothing
        all(isinteger,cells) || return nothing
        [Tuple(sort!([point(x,i) for i in cells[:,j]])) for j in axes(cells,2)]
    end
    function metadata_geometry(metadata,x)
        result=copy(metadata)
        pop!(result,"semantic_mesh_identity_context",nothing)
        if haskey(result,"boundary_faces")
            result["boundary_faces"]=[sort!([point(x,i) for i in face])
                                      for face in result["boundary_faces"]]
        end
        if haskey(result,"periodic_pairs")
            result["periodic_pairs"]=[Dict(String(k)=>(String(k) in ("face_a","face_b") ?
                sort!([point(x,i) for i in v]) : v) for (k,v) in pair)
                for pair in result["periodic_pairs"]]
        end
        _semantic_metadata(result)
    end
    for id in keys(a.operators)
        oa=a.operators[id]; ob=b.operators[id]
        (oa.layer,oa.kind,oa.root)==(ob.layer,ob.kind,ob.root) || return false
        Set(keys(oa.inputs))==Set(keys(ob.inputs)) || return false
        all(_type_key(oa.inputs[k])==_type_key(ob.inputs[k]) for k in keys(oa.inputs)) || return false
        Set(keys(oa.outputs))==Set(keys(ob.outputs)) || return false
        Set(keys(oa.ast))==Set(keys(ob.ast)) || return false
        for k in keys(oa.ast)
            na=oa.ast[k]; nb=ob.ast[k]
            (na.op,na.args,na.unit,na.shape,na.factor,na.exponent)==
                (nb.op,nb.args,nb.unit,nb.shape,nb.factor,nb.exponent) || return false
        end
        metadata_geometry(oa.metadata,xa)==metadata_geometry(ob.metadata,xb) || return false
        for k in keys(oa.outputs)
            pa=oa.outputs[k]; pb=ob.outputs[k]
            _type_key(pa.type)==_type_key(pb.type) || return false
            if id==xref.operator && k==xref.port
                continue # the checked vertex cloud is independent of numbering
            elseif id==cref.operator && k==cref.port
                cell_geometry(pa.value,xa)==cell_geometry(pb.value,xb) || return false
            else
                isequal(pa.value,pb.value) || return false
            end
        end
    end
    true
end

"""Require a source candidate's original physical inputs and derived flux to
match its own declared source construction before any normalization can
replace them. This prevents source regeneration from hiding real edits.
"""
function _sem_graph_surface_source_reconstruction_consistent(candidate::Candidate,spec::AbstractDict)
    reconstructed=Candidate(candidate.id,candidate.name,candidate.format_version,
        copy(candidate.operators),copy(candidate.connections),candidate.parent_id,candidate.edit_description)
    _,segment_ref,current_ref,flux_ref=_sem_graph_g2_surface_source!(reconstructed,spec)
    all(ref->isequal(candidate.operators[ref.operator].outputs[ref.port].value,
                     reconstructed.operators[ref.operator].outputs[ref.port].value),
        (segment_ref,current_ref,flux_ref))
end

"""Recognize only a recomputed quadrature of the same declared surface source.

The exact shared source constructor is applied to a graph sharing unchanged
operators. The resulting entire typed graph must match the other candidate;
similar fields, equal hashes, and metadata assertions alone are not sufficient.
"""
function semantic_surface_quadrature_equivalent(a::Candidate,b::Candidate)
    function marker(candidate)
        found=[(op.id,op.metadata["semantic_mesh_identity_context"]) for op in values(candidate.operators)
               if haskey(op.metadata,"semantic_mesh_identity_context")]
        length(found)==1 ? only(found) : nothing
    end
    ma=marker(a); mb=marker(b)
    (ma===nothing || mb===nothing) && return false
    ma[1]==mb[1] || return false
    ca=ma[2];cb=mb[2]
    haskey(ca,"surface_spec") && haskey(cb,"surface_spec") || return false
    isequal(get(ca,"signature",nothing),get(cb,"signature",nothing)) || return false
    sa=ca["surface_spec"];sb=cb["surface_spec"]
    sa isa AbstractDict && sb isa AbstractDict || return false
    physical_spec(s)=Dict(k=>v for (k,v) in s if k!="quadrature_z_fractions")
    isequal(physical_spec(sa),physical_spec(sb)) || return false
    isequal(get(sa,"quadrature_z_fractions",[0.25,0.75]),
            get(sb,"quadrature_z_fractions",[0.25,0.75])) && return false
    Set(keys(a.operators))==Set(keys(b.operators)) || return false
    predicted=Candidate(a.id,a.name,a.format_version,copy(a.operators),
                        copy(a.connections),a.parent_id,a.edit_description)
    try
        _sem_graph_surface_source_reconstruction_consistent(a,sa) || return false
        _,segment_ref,_,_=_sem_graph_g2_surface_source!(predicted,sb)
        segment_ref.operator==mb[1] || return false
        source=predicted.operators[segment_ref.operator]
        md=copy(source.metadata)
        md["semantic_mesh_identity_context"]=deepcopy(cb)
        predicted.operators[source.id]=copy_graph_operator(source;metadata=md)
        isequal(candidate_dict(predicted)["hypergraph"],candidate_dict(b)["hypergraph"])
    catch err
        err isa Union{ArgumentError,DimensionMismatch,BoundsError,KeyError,SemanticAssemblyError} || rethrow()
        false
    end
end

"""Prove a combined surface-quadrature and mesh numerical variant.

Only the declared numerical quadrature may change in the surface specification;
rebuild that source on one candidate, then apply the shared complete physical
mesh comparison. Actual evaluation inputs and cache keys remain untouched.
"""
function _sem_graph_mesh_surface_quadrature_one_direction(a::Candidate,b::Candidate)
    function marker(candidate)
        found=[(op.id,op.metadata["semantic_mesh_identity_context"]) for op in values(candidate.operators)
               if haskey(op.metadata,"semantic_mesh_identity_context")]
        length(found)==1 ? only(found) : nothing
    end
    ma=marker(a);mb=marker(b)
    (ma===nothing || mb===nothing || ma[1]!=mb[1]) && return false
    ca,cb=ma[2],mb[2]
    isequal(get(ca,"signature",nothing),get(cb,"signature",nothing)) || return false
    sa=get(ca,"surface_spec",nothing);sb=get(cb,"surface_spec",nothing)
    sa isa AbstractDict && sb isa AbstractDict || return false
    physical_spec(s)=Dict(k=>v for (k,v) in s if k!="quadrature_z_fractions")
    isequal(physical_spec(sa),physical_spec(sb)) || return false
    isequal(get(sa,"quadrature_z_fractions",[0.25,0.75]),get(sb,"quadrature_z_fractions",[0.25,0.75])) && return false
    predicted=Candidate(a.id,a.name,a.format_version,copy(a.operators),copy(a.connections),a.parent_id,a.edit_description)
    try
        _sem_graph_surface_source_reconstruction_consistent(a,sa) || return false
        _,segment_ref,_,_=_sem_graph_g2_surface_source!(predicted,sb)
        segment_ref.operator==mb[1] || return false
        source=predicted.operators[segment_ref.operator]
        md=copy(source.metadata);md["semantic_mesh_identity_context"]=deepcopy(cb)
        predicted.operators[source.id]=copy_graph_operator(source;metadata=md)
        _part05_physical_mesh_equivalent(predicted,b)
    catch err
        err isa Union{ArgumentError,DimensionMismatch,BoundsError,KeyError,SemanticAssemblyError} || rethrow()
        false
    end
end

# Reconstructing the derived flux after remeshing can give a different
# discretized value. Either direction is sufficient only when the full
# geometric/physical graph comparison passes exactly in that direction.
function semantic_mesh_surface_quadrature_equivalent(a::Candidate,b::Candidate)
    _sem_graph_mesh_surface_quadrature_one_direction(a,b) ||
        _sem_graph_mesh_surface_quadrature_one_direction(b,a)
end
