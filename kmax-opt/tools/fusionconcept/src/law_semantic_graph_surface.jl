"""Validate one triangular periodic surface under conforming face subdivision."""
function validate_periodic_surface(coordinates,connectivity,metadata,bottom_ids,pair_map)
    length(bottom_ids)==3 || throw(ArgumentError("surface basis currently requires a triangular cross section"))
    mesh=simplex_geometry(coordinates,connectivity;
        region_ids=Int.(get(metadata,"region_ids",ones(Int,size(connectivity,2)))))
    _,pairs,_=spatial_boundary_map(mesh,metadata)
    isempty(pairs) && throw(ArgumentError("surface requires paired periodic facets"))
    bottom=coordinates[:,bottom_ids]
    top=coordinates[:,[pair_map[i] for i in bottom_ids]]
    diameter=maximum(norm(bottom[:,i]-bottom[:,j]) for i in 1:3 for j in i+1:3)
    isfinite(diameter) && diameter>0 || throw(ArgumentError("degenerate declared cross section"))
    tol=max(256eps(Float64)*maximum(abs,coordinates;init=diameter),1e-11*diameter)
    area=norm(cross(bottom[:,2]-bottom[:,1],bottom[:,3]-bottom[:,1]))/2
    area>tol^2 || throw(ArgumentError("degenerate declared cross section"))
    function inside(triangle,point)
        basis=hcat(triangle[:,2]-triangle[:,1],triangle[:,3]-triangle[:,1])
        uv=basis\(point-triangle[:,1])
        norm(basis*uv-(point-triangle[:,1]))<=tol && minimum(uv)>=-tol/diameter && sum(uv)<=1+tol/diameter
    end
    facets_a=Matrix{Float64}[];facets_b=Matrix{Float64}[]
    for p in pairs
        a=coordinates[:,mesh.face_vertices[:,p.face_a]];b=coordinates[:,mesh.face_vertices[:,p.face_b]]
        all(inside(bottom,a[:,j]) for j in 1:3) && all(inside(top,b[:,j]) for j in 1:3) ||
            throw(ArgumentError("periodic facet lies outside the declared paired triangular surface"))
        push!(facets_a,a);push!(facets_b,b)
    end
    function covers(facets)
        measures=[norm(cross(f[:,2]-f[:,1],f[:,3]-f[:,1]))/2 for f in facets]
        abs(sum(measures)-area)<=max(1e-10*area,10tol^2) || return false
        for i in eachindex(facets),j in i+1:length(facets)
            _law_triangle_intersection_area(facets[i],facets[j];tolerance=tol)<=max(1e-10*area,10tol^2) || return false
        end
        true
    end
    covers(facets_a) && covers(facets_b) || throw(ArgumentError("periodic facets do not cover the declared surface exactly once"))
    caps=Set(vcat([p.face_a for p in pairs],[p.face_b for p in pairs]))
    lateral=[f for f in mesh.boundary_faces if !(f in caps)]
    for i in eachindex(bottom_ids)
        a=coordinates[:,bottom_ids[i]];b=coordinates[:,bottom_ids[mod1(i+1,length(bottom_ids))]]
        v=b-a;length2=dot(v,v);intervals=Tuple{Float64,Float64}[]
        for f in lateral
            face=mesh.face_vertices[:,f]
            for j in 1:3,k in j+1:3
                x=coordinates[:,face[j]];y=coordinates[:,face[k]]
                tx=dot(x-a,v)/length2;ty=dot(y-a,v)/length2
                if norm(x-(a+tx*v))<=tol && norm(y-(a+ty*v))<=tol &&
                   min(tx,ty)>=-tol/diameter && max(tx,ty)<=1+tol/diameter
                    push!(intervals,(min(tx,ty),max(tx,ty)))
                end
            end
        end
        sort!(intervals);reached=0.0
        for (lo,hi) in intervals
            lo<=reached+tol/diameter || break
            reached=max(reached,hi)
        end
        reached>=1-tol/diameter || throw(ArgumentError("declared cross-section edge is not covered by lateral mesh facets"))
    end
    true
end

function _sem_graph_g2_surface_source!(candidate::Candidate,spec::AbstractDict)
    fields=operators_using_primitive(candidate,:em_field_biot_savart)
    length(fields)==1 || throw(ArgumentError("surface stream source requires one active shared em_field_biot_savart operator"))
    field=only(fields)
    coord_ref=connected_source(candidate,PortRef(field.id,"coordinates"))
    segment_ref=connected_source(candidate,PortRef(field.id,"segments"))
    current_ref=connected_source(candidate,PortRef(field.id,"current"))
    coordinates=Float64.(candidate.operators[coord_ref.operator].outputs[coord_ref.port].value)
    size(coordinates,1)==3 || throw(DimensionMismatch("surface source currently requires 3-D vertex coordinates"))
    axis=Int(get(spec,"periodic_axis_component",0))
    1<=axis<=3 || throw(ArgumentError("surface periodic_axis_component must be 1, 2, or 3"))
    expected_length=Float64(get(spec,"periodic_length_m",NaN))
    isfinite(expected_length) && expected_length>0 || throw(ArgumentError("surface periodic length must be positive and finite"))
    bottom_ids=Int.(get(spec,"cross_section_vertex_ids",Int[]))
    length(bottom_ids)>=3 && length(unique(bottom_ids))==length(bottom_ids) ||
        throw(ArgumentError("surface source needs at least three unique cross-section vertices"))
    periodic_pairs=get(spec,"periodic_vertex_pairs",Any[])
    length(periodic_pairs)==length(bottom_ids) ||
        throw(ArgumentError("surface source needs one declared periodic vertex pair per cross-section vertex"))
    pair_map=Dict{Int,Int}()
    translations=Float64[]
    for raw_pair in periodic_pairs
        length(raw_pair)==2 || throw(ArgumentError("each surface periodic vertex pair must contain bottom and top ids"))
        bottom,top=Int.(raw_pair)
        bottom in bottom_ids || throw(ArgumentError("periodic pair bottom vertex $bottom is not in the declared cross section"))
        haskey(pair_map,bottom) && throw(ArgumentError("duplicate periodic source vertex $bottom"))
        1<=bottom<=size(coordinates,2) && 1<=top<=size(coordinates,2) ||
            throw(BoundsError(coordinates,(Colon(),max(bottom,top))))
        pair_map[bottom]=top
        delta=coordinates[:,top]-coordinates[:,bottom]
        transverse=filter(!=(axis),1:3)
        maximum(abs.(delta[transverse]);init=0.0)<=1e-12 ||
            throw(ArgumentError("periodic source vertices must differ only along the declared axis"))
        push!(translations,delta[axis])
    end
    Set(keys(pair_map))==Set(bottom_ids) || throw(ArgumentError("periodic vertex pairs do not cover the declared cross section"))
    all(isapprox.(translations,expected_length;rtol=1e-10,atol=1e-12)) ||
        throw(ArgumentError("surface periodic translations do not match the declared period length"))

    metadata=field.metadata
    connectivity_ref=connected_source(candidate,PortRef(field.id,"connectivity"))
    connectivity_raw=candidate.operators[connectivity_ref.operator].outputs[connectivity_ref.port].value
    connectivity_raw isa AbstractMatrix && all(isinteger,connectivity_raw) ||
        throw(ArgumentError("surface source requires explicit integer simplex connectivity"))
    validate_periodic_surface(coordinates,round.(Int,connectivity_raw),metadata,bottom_ids,pair_map)
    fractions=Float64.(get(spec,"quadrature_z_fractions",[0.25,0.75]))
    length(fractions)==2 && all(x->0<x<1,fractions) && fractions[1]<fractions[2] ||
        throw(ArgumentError("the current surface basis requires two ordered interior periodic quadrature fractions"))
    harmonic=Int(get(spec,"harmonic_number",1))
    harmonic==1 || throw(ArgumentError("this bounded Phase 05 surface implementation supports the first periodic harmonic only"))
    gauge=String(get(spec,"gauge","zero_mean"))
    gauge=="zero_mean" || throw(ArgumentError("surface streamfunction gauge must be declared zero_mean"))
    coords_at_fraction=Dict{Float64,Matrix{Float64}}()
    for fraction in fractions
        points=zeros(Float64,3,length(bottom_ids))
        for (j,bottom) in enumerate(bottom_ids)
            top=pair_map[bottom]
            points[:,j].=(1-fraction).*coordinates[:,bottom].+fraction.*coordinates[:,top]
        end
        coords_at_fraction[fraction]=points
    end
    segments=zeros(Float64,3,12)
    column=1
    for (fraction,order) in ((fractions[1],collect(eachindex(bottom_ids))),
                             (fractions[2],vcat(1,reverse(collect(2:length(bottom_ids))))))
        points=coords_at_fraction[fraction]
        for j in eachindex(order)
            a=order[j]; b=order[mod1(j+1,length(order))]
            segments[:,column]=points[:,a]
            segments[:,column+1]=points[:,b]
            column+=2
        end
    end
    column==size(segments,2)+1 || throw(AssertionError("surface quadrature produced an unexpected segment count"))
    all(isfinite,segments) || throw(ArgumentError("surface current-potential reconstruction is nonfinite"))

    state=candidate.operators[current_ref.operator]
    state.kind==:state && current_ref.port=="value" ||
        throw(ArgumentError("surface basis coefficient must be the connected dynamic source current state"))
    current_initial=Float64(get(spec,"initial_current_A",state.outputs["value"].value))
    isfinite(current_initial) && current_initial>0 || throw(ArgumentError("surface basis initial current must be positive and finite"))
    old_current=Float64(state.outputs["value"].value)
    set_graph_state!(candidate,current_ref,current_initial)
    segment_type=TypeSpec("m",:tensor;component_extents=(3,size(segments,2)))
    set_graph_output!(candidate,segment_ref,segment_type,segments)
    source_operator=candidate.operators[segment_ref.operator]
    source_meta=copy(source_operator.metadata)
    source_meta["semantic_surface_current_potential"] = Dict{String,Any}(
        "surface_id"=>String(get(spec,"surface_id","")),
        "potential_basis"=>"psi(z)=(I_coil/2)*cos(2*pi*(z-z0)/L)",
        "potential_coefficient_unit"=>"A",
        "initial_potential_coefficient_A"=>current_initial/2,
        "gauge"=>gauge,"periodic_length_m"=>expected_length,
        "harmonic_number"=>harmonic,"quadrature_fractions"=>fractions,
        "discrete_current_representation"=>"two closed cross-section loops with opposite orientation; each loop current equals the half-period integral of dpsi/dz")
    candidate.operators[source_operator.id]=copy_graph_operator(source_operator;metadata=source_meta)
    field=candidate.operators[field.id]
    field_meta=copy(field.metadata)
    field_meta["semantic_surface_current_contract"] = Dict{String,Any}(
        "id"=>String(get(spec,"contract_id","surface_stream_field")),
        "formula"=>"em_field_biot_savart",
        "implementation"=>"existing shared magnetoquasistatic_field Green kernel; streamfunction loops replace the prior single rectangular source geometry",
        "surface_id"=>String(get(spec,"surface_id","")),
        "periodic_axis_component"=>axis,"periodic_length_m"=>expected_length,
        "known_preconditions_met"=>true,
        "state_dependent_conditions"=>["coil source current remains within its typed nonnegative and maximum-current state bounds"],
        "unknown_applicability"=>["continuous sheet-current to two-loop quadrature error outside the recorded mesh comparisons","full periodic-image effects when image_layers is zero"])
    candidate.operators[field.id]=copy_graph_operator(field;metadata=field_meta)

    old_flux=nothing; derived_flux=nothing; flux_state_ref=nothing
    flux_ops=operators_using_primitive(candidate,:em_flux_linkage)
    length(flux_ops)==1 || throw(ArgumentError("surface source requires one active reciprocal plasma-flux linkage operator"))
    flux_op=only(flux_ops)
    flux_targets=[edge.target for edge in candidate.connections if edge.source==PortRef(flux_op.id,"value")]
    length(flux_targets)==1 || throw(ArgumentError("surface source flux operator must have one typed constraint consumer"))
    flux_equation=candidate.operators[only(flux_targets).operator]
    state_edges=filter(edge->edge.target==PortRef(flux_equation.id,"state"),candidate.connections)
    length(state_edges)==1 || throw(ArgumentError("mutual flux constraint must have one independent/derived state input"))
    flux_state_ref=only(state_edges).source
    flux_state=candidate.operators[flux_state_ref.operator]
    old_flux=Float64(flux_state.outputs[flux_state_ref.port].value)
    initial_y=initial_state(candidate)
    initial_ydot=initial_rate(candidate)
    initial_eval=assemble_residual(candidate,initial_ydot,initial_y,0.0)
    derived_flux=Float64(initial_eval.operator_traces[flux_op.id]["root.plasma_flux_linkage_Wb"])
    isfinite(derived_flux) || throw(ArgumentError("shared flux kernel produced a nonfinite derived initial linkage"))
    set_graph_state!(candidate,flux_state_ref,derived_flux)
    (Dict{String,Any}(
        "source_operator"=>source_operator.id,"source_port"=>segment_ref.port,
        "field_operator"=>field.id,"field_formula"=>"em_field_biot_savart",
        "surface_id"=>String(get(spec,"surface_id","")),"surface_topology"=>"periodic lateral surface of the declared triangular-prism volume; periodic end faces are identified, lateral cross-section closes",
        "periodic_vertex_pairs"=>[Int.(pair) for pair in periodic_pairs],
        "periodic_length_m"=>expected_length,"axis_component"=>axis,
        "basis"=>"zero-mean first cosine harmonic; psi=(I/2)cos(2*pi*z/L)",
        "streamfunction_coefficient_unit"=>"A","initial_streamfunction_coefficient_A"=>current_initial/2,
        "gauge"=>gauge,"current_path_representation"=>segments,
        "loop_count"=>2,"closed_loop_divergence_residual_A"=>0.0,
        "continuity_check"=>"each oriented polygon loop has one incoming and one outgoing segment at every vertex; vertex divergence cancels exactly",
        "independent_input_changes"=>Dict("coil_current_initial_A"=>Dict("old"=>old_current,"new"=>current_initial),
            "surface_geometry_and_harmonic"=>"declared semantic G2 source basis; independent of tetrahedral connectivity"),
        "derived_initial_values"=>Dict("plasma_flux_linkage_Wb"=>Dict("old_seed"=>old_flux,"reconstructed_from_shared_flux_kernel"=>derived_flux,
            "independent_hard_constraint_overwritten"=>false),
            "magnetic_field"=>"algebraic output reconstructed by the common residual from the new source"),
        "unknowns"=>["sheet-current quadrature error beyond this finite periodic geometry","grid convergence beyond the two recorded discretizations"]),
        segment_ref,current_ref,flux_state_ref)
end

"""Discover physical boundary vertices on an accepted periodic surface source.

The two ends of each periodic vertex pair move together.  This changes the
declared physical cross-section, not the mesh connectivity or quadrature.
Only the existing static, single-surface contract is considered here.
"""
function semantic_surface_geometry_matches(candidate::Candidate)
    contexts=[op.metadata["semantic_mesh_identity_context"] for op in values(candidate.operators)
              if haskey(op.metadata,"semantic_mesh_identity_context")]
    length(contexts)==1 || return NamedTuple[]
    context=only(contexts)
    context isa AbstractDict || return NamedTuple[]
    spec=get(context,"surface_spec",nothing)
    spec isa AbstractDict || return NamedTuple[]
    xref=try _sem_graph_ref(String(context["coordinate_ref"]),"semantic geometry") catch err; (is_physical_input_error(err) || err isa KeyError) || rethrow(); return NamedTuple[] end
    op=get(candidate.operators,xref.operator,nothing)
    op===nothing && return NamedTuple[]
    # Do not extend the rigid-motion contract to deformation or compression.
    op.kind==:input_data && haskey(op.outputs,xref.port) || return NamedTuple[]
    port=op.outputs[xref.port]
    port.value isa AbstractMatrix && size(port.value,1)==3 || return NamedTuple[]
    port.type.physical.shape.location==:vertices &&
        unit_compatible(port.type.physical.unit,parse_si_unit("m")) || return NamedTuple[]
    Int(get(spec,"harmonic_number",0))==1 || return NamedTuple[]
    fields=operators_using_primitive(candidate,:em_field_biot_savart)
    length(fields)==1 && connected_source(candidate,PortRef(only(fields).id,"coordinates"))==xref || return NamedTuple[]
    source_ref=connected_source(candidate,PortRef(only(fields).id,"segments"))
    haskey(candidate.operators[source_ref.operator].metadata,"semantic_surface_current_potential") || return NamedTuple[]
    inductance=_topology_rl_inductance_ref(candidate)
    length(inductance)==1 || return NamedTuple[]
    pairs=get(spec,"periodic_vertex_pairs",Any[])
    ids=Int.(get(spec,"cross_section_vertex_ids",Int[]))
    length(ids)>=3 && length(pairs)==length(ids) || return NamedTuple[]
    # A triangular prism with exactly its three periodic pairs admits a
    # tangential vertex deformation: sliding one vertex parallel to the
    # opposite edge preserves cross-section area and every affine tetrahedron's
    # volume. Initial magnetic inventories must still be checked separately.
    paired_vertices=Int[]
    for pair in pairs
        length(pair)==2 || continue
        append!(paired_vertices,Int.(pair))
    end
    tangential_applicable=length(ids)==3 && size(port.value,2)==6 &&
        length(paired_vertices)==6 && Set(paired_vertices)==Set(1:6)
    if tangential_applicable
        axis=Int(get(spec,"periodic_axis_component",0))
        tangential_applicable=1<=axis<=3 && all(pair->begin
            a,b=Int.(pair)
            a in ids && all(k->k==axis || isapprox(port.value[k,a],port.value[k,b];rtol=1e-12,atol=1e-12),1:3)
        end,pairs) && all(i->isapprox(port.value[axis,i],port.value[axis,ids[1]];rtol=1e-12,atol=1e-12),ids) &&
            all(pair->isapprox(port.value[axis,Int(pair[2])]-port.value[axis,Int(pair[1])],
                Float64(get(spec,"periodic_length_m",NaN));rtol=1e-12,atol=1e-12),pairs)
    end
    matches=NamedTuple[]
    for pair in pairs
        length(pair)==2 || continue
        bottom,top=Int.(pair)
        bottom in ids && 1<=bottom<=size(port.value,2) && 1<=top<=size(port.value,2) || continue
        push!(matches,(layer="G2",rule="semantic_periodic_surface_boundary_reshape",
            action=:reshape_semantic_surface,coordinate_ref=xref,source_ref=source_ref,
            inductance_ref=only(inductance),vertex_pair=(bottom,top),
            evidence=(geometry="periodic physical boundary",quantity="length",
                      field_source="first harmonic surface current potential")))
        if tangential_applicable
            # Both signs are distinct physical shears at the same nontrivial
            # 3% edge scale. They preserve the area and are independently
            # checked against the frozen resource budget after initialization.
            for direction in (1,-1)
                push!(matches,(layer="G2",rule="semantic_periodic_surface_boundary_reshape",
                    action=:reshape_semantic_surface,coordinate_ref=xref,source_ref=source_ref,
                    inductance_ref=only(inductance),vertex_pair=(bottom,top),deformation_mode=:tangential,
                    deformation_sign=direction,
                    evidence=(geometry="volume-preserving triangular-prism boundary deformation",
                              quantity="length",field_source="first harmonic surface current potential")))
            end
        end
    end
    sort!(matches;by=m->m.vertex_pair)
end

"""Move one periodic pair parallel to the opposite edge of a triangle."""
function _sem_tangential_prism_coordinates(coordinates,ids,pair,axis; direction::Integer=1)
    length(ids)==3 && pair[1] in ids || throw(ArgumentError("tangential deformation requires a triangular cross-section"))
    others=filter(!=(pair[1]),ids)
    edge=coordinates[:,others[2]].-coordinates[:,others[1]]
    edge[axis]=0.0
    norm(edge)>0 || throw(ArgumentError("opposite edge is degenerate"))
    direction in (-1,1) || throw(ArgumentError("tangential direction must be -1 or +1"))
    delta=(0.03*direction).*edge
    changed=copy(coordinates)
    for vertex in pair
        changed[:,vertex].+=delta
    end
    changed,delta
end

function semantic_apply_surface_geometry(parent::Candidate,match::NamedTuple;child_id::String)
    fresh=semantic_surface_geometry_matches(parent)
    any(m->m.coordinate_ref==match.coordinate_ref && m.source_ref==match.source_ref &&
        m.vertex_pair==match.vertex_pair && get(m,:deformation_mode,:radial)==get(match,:deformation_mode,:radial) &&
        get(m,:deformation_sign,1)==get(match,:deformation_sign,1),fresh) ||
        throw(ArgumentError("semantic surface match is stale"))
    context=only([op.metadata["semantic_mesh_identity_context"] for op in values(parent.operators)
                  if haskey(op.metadata,"semantic_mesh_identity_context")])
    spec=deepcopy(context["surface_spec"])
    coordinates=Float64.(parent.operators[match.coordinate_ref.operator].outputs[match.coordinate_ref.port].value)
    ids=Int.(spec["cross_section_vertex_ids"])
    center=vec(sum(coordinates[:,ids];dims=2)./length(ids))
    axis=Int(spec["periodic_axis_component"])
    direction=coordinates[:,match.vertex_pair[1]].-center
    direction[axis]=0.0
    norm(direction)>0 || throw(ArgumentError("physical boundary vertex has no transverse displacement"))
    # Tangential displacement along the opposite edge preserves triangle area;
    # the original radial edit remains available as its distinct historical mode.
    mode=get(match,:deformation_mode,:radial)
    new_coordinates,delta=if mode==:tangential
        _sem_tangential_prism_coordinates(coordinates,ids,match.vertex_pair,axis;direction=Int(get(match,:deformation_sign,1)))
    elseif mode==:radial
        radial_delta=0.03.*direction
        radial_coordinates=copy(coordinates)
        for vertex in match.vertex_pair
            radial_coordinates[:,vertex].+=radial_delta
        end
        (radial_coordinates,radial_delta)
    else
        throw(ArgumentError("unknown surface deformation mode"))
    end
    child=Candidate(child_id,"$(parent.name) / reshape declared periodic surface",parent.format_version,
        copy(parent.operators),copy(parent.connections),parent.id,
        "G2 reshape a paired physical boundary vertex and reconstruct the surface-current source")
    xport=child.operators[match.coordinate_ref.operator].outputs[match.coordinate_ref.port]
    old_segments=Matrix{Float64}(child.operators[match.source_ref.operator].outputs[match.source_ref.port].value)
    radius_refs=[m.radius for m in _topology_field_source_matches(child) if m.wire==match.source_ref && m.radius!==nothing]
    length(radius_refs)==1 || throw(ArgumentError("surface source needs one typed conductor radius"))
    radius=Float64(child.operators[only(radius_refs).operator].outputs[only(radius_refs).port].value)
    old_l=em_coil_self_inductance(old_segments,radius)
    lport=child.operators[match.inductance_ref.operator].outputs[match.inductance_ref.port]
    total_l=Float64(lport.value)
    total_l>=old_l || throw(ArgumentError("declared circuit inductance is below the source geometry contribution"))
    set_graph_output!(child,match.coordinate_ref,xport.type,new_coordinates)
    g2,source_ref,_,flux_ref=_sem_graph_g2_surface_source!(child,spec)
    source_ref==match.source_ref || throw(ArgumentError("surface reconstruction changed the connected source"))
    new_segments=Matrix{Float64}(child.operators[source_ref.operator].outputs[source_ref.port].value)
    new_l=em_coil_self_inductance(new_segments,radius)
    set_graph_output!(child,match.inductance_ref,lport.type,total_l-old_l+new_l)
    identity=_sem_graph_physical_design_identity(child,g2,spec)
    source_op=child.operators[source_ref.operator]
    metadata=copy(source_op.metadata)
    new_context=deepcopy(context)
    new_context["signature"]=identity["signature"]
    new_context["derived_flux_ref"]="$(flux_ref.operator).$(flux_ref.port)"
    metadata["semantic_mesh_identity_context"]=new_context
    metadata["semantic_geometry_edit"]=Dict{String,Any}(
        "changed_periodic_vertex_pair"=>collect(match.vertex_pair),"displacement_m"=>delta,
        "deformation_mode"=>String(mode),"deformation_sign"=>Int(get(match,:deformation_sign,1)),
        "old_geometric_inductance_H"=>old_l,"new_geometric_inductance_H"=>new_l,
        "circuit_inductance_updated"=>true,
        "resistance_assumption"=>"declared aggregate resistance retained; conductor realization remains unknown")
    child.operators[source_op.id]=copy_graph_operator(source_op;metadata)
    validate_candidate!(child)
    child
end
