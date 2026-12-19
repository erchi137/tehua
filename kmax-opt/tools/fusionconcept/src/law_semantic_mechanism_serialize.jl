using TOML

# Serialization must preserve every typed operator, connection, declaration and
# input. Recomputed floating-point quantities may differ by roundoff; this
# comparison is not the search's structural-duplicate criterion.
function semantic_edit_graph_equal(a,b)
    function equivalent(x,y)
        if x isa Bool || y isa Bool
            return x isa Bool && y isa Bool && x==y
        end
        isequal(x,y) && return true
        if x isa Real && y isa Real
            return isfinite(x) && isfinite(y) && isapprox(x,y;rtol=1e-12,atol=0.0)
        elseif x isa AbstractDict && y isa AbstractDict
            Set(keys(x))==Set(keys(y)) || return false
            return all(k->equivalent(x[k],y[k]),keys(x))
        elseif x isa AbstractArray && y isa AbstractArray
            size(x)==size(y) || return false
            return all(equivalent(x[i],y[i]) for i in eachindex(x,y))
        elseif x isa Tuple && y isa Tuple
            length(x)==length(y) || return false
            return all(equivalent(x[i],y[i]) for i in eachindex(x))
        end
        false
    end
    function graph(candidate)
        data=IR.candidate_dict(candidate)
        sort!(data["hypergraph"]["connections"];by=edge->(edge["source"],edge["target"]))
        data
    end
    equivalent(graph(a),graph(b))
end

"""Serialize a previously constructed typed mechanism edit to semantic TOML.

The source declarations supply shapes, ASTs and physical metadata. References
and accounts come from the actual edited SemanticModel. The reloaded candidate
must have the same typed graph as the edited model before it can be returned.
"""
function serialize_mechanism_replacement(parent_raw, donor_raw, parent_view, donor_view, edit;validate=true)
    raw=deepcopy(parent_raw)
    # Persist the already-applied typed basis edit before rebinding its current
    # ports; otherwise lowering would insert the same basis a second time.
    if haskey(raw,"semantic_g2_basis_add")
        raw,_=IR.apply_declared_surface_basis(raw)
    end
    donor_materialized=deepcopy(donor_raw)
    if haskey(donor_materialized,"semantic_g2_basis_add")
        donor_materialized,_=IR.apply_declared_surface_basis(donor_materialized)
    end
    sem=raw["semantic"];donor=donor_materialized["semantic"];model=edit.model
    ps=IR.mechanism_surfaces(parent_view);ds=IR.mechanism_surfaces(donor_view)
    generated=isempty(ds) ? (parameters=Set{String}(),computed=Set{String}()) : IR.mechanism_generated_surface(only(ds))
    pr=IR.mechanism_relation_sets(parent_view);dr=IR.mechanism_relation_sets(donor_view)
    specs=(("stores",parent_view.stores,donor_view.stores,model.stores),
           ("parameters",parent_view.parameters,donor_view.parameters,model.parameters),
           ("boundaries",parent_view.boundaries,donor_view.boundaries,model.boundaries),
           ("computed_processes",parent_view.computed,donor_view.computed,model.computed_processes),
           ("conserved_processes",parent_view.conserved,donor_view.conserved,model.conserved_processes),
           ("algebraic_relations",pr.algebraic,dr.algebraic,model.algebraic_relations),
           ("residual_relations",pr.residual,dr.residual,model.residual_relations),
           ("derived_relations",pr.derived,dr.derived,model.derived_relations))
    for (key,removed,added,objects) in specs
        rows=get!(sem,key,Any[])
        filter!(row->!(String(row["id"]) in removed),rows)
        source_rows=Dict(String(row["id"])=>row for row in get(donor,key,Any[]))
        for old in sort!(collect(added))
            ((key=="parameters" && old in generated.parameters) ||
             (key=="computed_processes" && old in generated.computed)) && continue
            haskey(source_rows,old) || throw(ArgumentError("donor $key declaration $old cannot be serialized"))
            item=deepcopy(source_rows[old]);new=edit.names[old];obj=objects[new];item["id"]=new
            if key=="stores"
                item["region_id"]=obj.region_id
            elseif key in ("algebraic_relations","residual_relations")
                item["state"]=obj.state_id;item["inputs"]=copy(obj.inputs)
            elseif key=="derived_relations"
                item["state"]=obj.state_id;item["source"]="process:"*obj.source_process
            elseif key in ("computed_processes","conserved_processes")
                item["inputs"]=copy(obj.inputs)
                if key=="conserved_processes"
                    item["contributions"]=[Dict("store"=>c.store_id,"coefficient"=>c.coefficient,
                        "unit"=>c.coefficient_unit) for c in obj.contributions]
                    isempty(obj.boundary_id) ? pop!(item,"boundary_id",nothing) : (item["boundary_id"]=obj.boundary_id)
                    isempty(obj.spatial_relation) || (item["spatial_relation"]=copy(obj.spatial_relation))
                    isempty(obj.reaction_channels) || (item["reaction_channels"]=deepcopy(obj.reaction_channels))
                end
            end
            push!(rows,item)
        end
    end
    # Persist type-checked rebindings of existing outside consumers, not just
    # the inserted declarations. Generated G2 fields are regenerated below.
    for (key,objects) in (("computed_processes",model.computed_processes),
                          ("conserved_processes",model.conserved_processes))
        for row in get(sem,key,Any[])
            id=String(row["id"]);haskey(objects,id) || continue
            object=objects[id];row["inputs"]=copy(object.inputs)
            if key=="conserved_processes"
                row["contributions"]=[Dict("store"=>c.store_id,"coefficient"=>c.coefficient,
                    "unit"=>c.coefficient_unit) for c in object.contributions]
                isempty(object.spatial_relation) || (row["spatial_relation"]=copy(object.spatial_relation))
                isempty(object.reaction_channels) || (row["reaction_channels"]=deepcopy(object.reaction_channels))
            end
        end
    end
    for (key,objects) in (("algebraic_relations",model.algebraic_relations),
                          ("residual_relations",model.residual_relations),
                          ("derived_relations",model.derived_relations))
        for row in get(sem,key,Any[])
            id=String(row["id"]);haskey(objects,id) || continue
            relation=objects[id];row["state"]=relation.state_id
            if key=="derived_relations"
                row["source"]="process:"*relation.source_process
            else
                row["inputs"]=copy(relation.inputs)
            end
        end
    end
    # The compiled parent already contains this typed signal edit. Its actual
    # binding has just been serialized, so replaying the overlay would try to
    # apply the same rewire twice.
    pop!(raw,"semantic_g3_rewire",nothing)
    if !isempty(ps)
        pop!(sem,"g2_surface",nothing);pop!(sem,"g2_revolved",nothing)
    end
    if !isempty(ds)
        source=only(ds);source_key=haskey(donor,"g2_surface") ? "g2_surface" : "g2_revolved"
        haskey(donor,source_key) || throw(ArgumentError("donor surface declaration is missing"))
        declaration=deepcopy(donor[source_key]);declaration["id"]=edit.names[source.id]
        physical=declaration["design"]
        mapped_store(id)=haskey(edit.names,id) ? edit.names[id] : edit.bindings.stores[id]
        physical["current_states"]=[mapped_store(id) for id in source.current_states]
        isempty(source.initial_magnetic_energy_store) ||
            (physical["initial_magnetic_energy_store"]=mapped_store(source.initial_magnetic_energy_store))
        isempty(source.region_names) || (physical["region_names"]=[edit.region_map[id] for id in source.region_names])
        sem[source_key]=declaration
    end
    for key in ("g2_surface","g2_revolved")
        haskey(sem,key) || continue
        declaration=sem[key];id=String(declaration["id"])
        source=only(filter(x->x.id==id,model.surface_sources))
        physical=declaration["design"];physical["current_states"]=copy(source.current_states)
        if !isempty(source.initial_magnetic_energy_store)
            energy=model.stores[source.initial_magnetic_energy_store]
            row=only(filter(x->String(x["id"])==energy.id,sem["stores"]))
            row["initial_value"]=energy.initial_value
        end
    end
    region_rows=get!(sem,"regions",Any[]);existing=Set(String(row["id"]) for row in region_rows)
    donor_regions=Dict(String(row["id"])=>row for row in get(donor,"regions",Any[]))
    for (old,new) in edit.region_map
        new in existing && continue
        row=deepcopy(donor_regions[old]);row["id"]=new;push!(region_rows,row);push!(existing,new)
    end
    closure_rows=get!(sem,"closures",Any[]);existing_closures=Set(String(row["id"]) for row in closure_rows)
    source_closures=Dict(String(row["id"])=>row for row in get(donor,"closures",Any[]))
    selected=get(donor_view.model.physical_task,"legacy_selected_closures",Dict())
    for id in donor_view.conserved
        haskey(selected,id) || continue
        closure_id=String(selected[id]);closure_id in existing_closures && continue
        haskey(source_closures,closure_id) || throw(ArgumentError("donor closure declaration is missing"))
        push!(closure_rows,deepcopy(source_closures[closure_id]));push!(existing_closures,closure_id)
    end
    sem["physical_task"]=deepcopy(model.physical_task)
    constraint_by_id=Dict(c.id=>c for c in model.constraints)
    constraint_rows=get!(sem,"constraints",Any[])
    for row in constraint_rows
        id=String(row["id"]);haskey(constraint_by_id,id) || throw(ArgumentError("constraint $id was lost"))
        row["process_id"]=constraint_by_id[id].process_id
    end
    present=Set(String(row["id"]) for row in constraint_rows)
    donor_constraints=Dict(String(row["id"])=>row for row in get(donor,"constraints",Any[]))
    for (old,new) in edit.constraint_names
        new in present && continue
        haskey(donor_constraints,old) || throw(ArgumentError("inserted constraint $old has no declaration"))
        row=deepcopy(donor_constraints[old]);row["id"]=new;row["process_id"]=constraint_by_id[new].process_id
        push!(constraint_rows,row);push!(present,new)
    end
    raw["candidate"]["id"]=model.candidate_id;sem["model_id"]=model.candidate_id
    if validate
        expected=lower_semantic_model(model);actual=lower_semantic_model(raw)
        semantic_edit_graph_equal(expected.candidate,actual.candidate) ||
            throw(ArgumentError("serialized mechanism graph differs from typed edit"))
    end
    raw
end
