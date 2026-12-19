"""Enumerate typed G3 computed-input sites and compatible semantic sources.

These are explicit sites for future structural generation, not an automatic
selection algorithm. A caller must compile and re-evaluate an edited model.
"""
function semantic_g3_editable_positions(compilation::SemanticCompilation)
    model=compilation.model;candidate=compilation.candidate;entries=NamedTuple[]
    sources=NamedTuple[]
    for (id,info) in compilation.source_map["stores"]
        ref=PortRef(String(info["state_operator"]),"value")
        push!(sources,(semantic="store:"*id,port=ref,type=candidate.operators[ref.operator].outputs[ref.port].type))
    end
    for id in keys(model.parameters)
        ref=PortRef("semantic_parameter_$(_sem_safe_id(id))","value")
        push!(sources,(semantic="parameter:"*id,port=ref,type=candidate.operators[ref.operator].outputs[ref.port].type))
    end
    for (id,info) in compilation.source_map["computed_processes"]
        ref=PortRef(String(info["operator"]),"value")
        push!(sources,(semantic="process:"*id,port=ref,type=candidate.operators[ref.operator].outputs[ref.port].type))
    end
    for (id,p) in model.computed_processes
        p.layer=="G3" || continue
        op=candidate.operators[String(compilation.source_map["computed_processes"][id]["operator"])]
        for (port,current) in p.inputs
            allowed=sort!([source.semantic for source in sources if _compatible(source.type,op.inputs[port]) && source.semantic!="process:"*id])
            push!(entries,(process_id=id,input_port=port,current_source=current,
                unit=op.inputs[port].unit,shape=String(op.inputs[port].shape),compatible_sources=allowed))
        end
    end
    sort!(entries;by=e->(e.process_id,e.input_port))
end

function _r3_check_computed_dag(processes)
    visiting=Set{String}();done=Set{String}()
    function visit(id)
        id in done && return
        id in visiting && throw(ArgumentError("rewire introduces a computed-process cycle"))
        push!(visiting,id)
        for source in values(processes[id].inputs)
            startswith(source,"process:") || continue
            upstream=source[length("process:")+1:end]
            haskey(processes,upstream) || throw(ArgumentError("rewire references missing process $upstream"))
            visit(upstream)
        end
        delete!(visiting,id);push!(done,id)
    end
    foreach(visit,keys(processes));true
end

"""Rewire one type-compatible G3 input on the semantic model itself."""
function semantic_rewire_g3(compilation::SemanticCompilation,process_id::String,port::String,source::String)
    sites=filter(x->x.process_id==process_id && x.input_port==port,semantic_g3_editable_positions(compilation))
    length(sites)==1 || throw(ArgumentError("G3 input site does not exist"))
    source in only(sites).compatible_sources || throw(ArgumentError("incompatible or missing semantic source"))
    source==only(sites).current_source && throw(ArgumentError("rewire must actually change the connection"))
    m=compilation.model;p=m.computed_processes[process_id];bindings=copy(p.inputs);bindings[port]=source
    processes=copy(m.computed_processes)
    processes[process_id]=SemanticComputedProcess(p.id,p.required_closure_category,bindings,p.layer,p.expression,p.root,
        deepcopy(p.model_error),copy(p.available_context_ports))
    _r3_check_computed_dag(processes)
    SemanticModel(m.model_id,m.candidate_id,m.candidate_name,m.format_version,m.regions,m.stores,
        m.boundaries,m.processes,m.closures,m.declared_g3,m.constraints,m.parameters,m.conserved_processes,
        m.algebraic_relations,processes,m.residual_relations,m.derived_relations,m.physical_task,m.surface_sources)
end

"""Recompile a G3 rewire while preserving only unchanged source-discretization data.

The complete coupled physical solution is never reused. This helper accepts
only models returned by the structural G3 rewire, which share the unchanged
physical stores, parameters, source design and equations with the parent.
"""
function semantic_recompile_g3(parent::SemanticCompilation,edited::SemanticModel)
    p=parent.model
    all(name->getfield(p,name)===getfield(edited,name),
        (:regions,:stores,:boundaries,:processes,:closures,:declared_g3,:constraints,:parameters,
         :conserved_processes,:algebraic_relations,:residual_relations,:derived_relations,
         :physical_task,:surface_sources)) ||
        throw(ArgumentError("G3 recompile cannot reuse source data after other physical edits"))
    child=lower_semantic_model(edited)
    for key in ("g2_surface","g2_revolved")
        if haskey(parent.source_map,key)
            child.source_map[key]=deepcopy(parent.source_map[key])
            pop!(child.source_map[key],"design_identity",nothing)
            pop!(child.source_map[key],"evaluation_identity_inputs",nothing)
            child.source_map[key]["identity_status"]="invalidated_by_rewire_recompute_before_comparison"
            child.report[key]=child.source_map[key]
        end
    end
    # The rewire contract above proves that the physical stores, processes and
    # task are unchanged, so preserve the wall-expansion provenance as well.
    if haskey(parent.source_map,"radial_wall_expansions")
        child.source_map["radial_wall_expansions"]=deepcopy(parent.source_map["radial_wall_expansions"])
        child.report["radial_wall_expansions"]=child.source_map["radial_wall_expansions"]
    end
    child
end

"""Enumerate physical source/basis sites from the same typed semantic model."""
function semantic_g2_editable_positions(compilation::SemanticCompilation)
    positions=NamedTuple[]
    for source in compilation.model.surface_sources
        parts=source.design isa CompositeSurfaceDesign ? source.design.components : AbstractSurfaceDesign[source.design]
        offset=0
        for (i,part) in enumerate(parts)
            count=surface_mode_count(part)
            push!(positions,(source_id=source.id,component_index=i,geometry_type=string(typeof(part)),basis_count=count,
                knot_count=size(part.potential_basis,1),current_states=source.current_states[offset+1:offset+count],
                connected_regions=copy(source.region_names)))
            offset+=count
        end
    end
    positions
end

"""Create a typed source edit; the changed graph must be rebuilt and solved.

The new current is an already-declared differential current state. This does
not fabricate its circuit equation, mutual-energy contributions or accounting.
"""
function semantic_add_surface_basis(compilation::SemanticCompilation,source_id::String,
                                    values::AbstractVector,current_state::String;component::Integer=1)
    matches=filter(s->s.id==source_id,compilation.model.surface_sources)
    length(matches)==1 || throw(ArgumentError("surface source is not uniquely declared"))
    source=only(matches)
    current_state in source.current_states && throw(ArgumentError("basis current is already connected"))
    haskey(compilation.model.stores,current_state) || throw(ArgumentError("new basis current state is absent"))
    state=compilation.model.stores[current_state]
    state.state_role=="differential" && _compatible(state.type,TypeSpec("A",:scalar)) ||
        throw(ArgumentError("new basis needs a scalar differential current state"))
    parts=source.design isa CompositeSurfaceDesign ? copy(source.design.components) : AbstractSurfaceDesign[source.design]
    1<=component<=length(parts) || throw(ArgumentError("invalid surface component index"))
    insert_at=sum(surface_mode_count(parts[i]) for i in 1:component)+1
    parts[component]=semantic_add_surface_basis(parts[component],values)
    design=source.design isa CompositeSurfaceDesign ? CompositeSurfaceDesign(parts;wire_radius=source.design.wire_radius) : only(parts)
    currents=copy(source.current_states);insert!(currents,insert_at,current_state)
    SemanticSurfaceSource(source.id,design,currents,
        source.region_bounds_m,source.region_names,source.interfaces_x_m,source.initial_magnetic_energy_store)
end
