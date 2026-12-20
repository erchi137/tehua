"""Compose two declared mechanisms through a shared conserved inventory.

Both retain their internal states and declared external resources. Each must
actually contribute to the shared inventory; a mere common file or equal unit
is not a connection. The common typed replacement engine performs insertion and
account construction. The resulting interaction still requires a real solve.
"""
function semantic_compose_mechanisms(parent,donor;child_id,conditions)
    for surface in F.IR.mechanism_surfaces(donor)
        energy=surface.initial_magnetic_energy_store
        !isempty(energy) && !(energy in donor.stores) &&
            throw(ArgumentError("composing a constructed external magnetic inventory requires an explicit initial-energy merge"))
    end
    without_constraints(v)=F.IR.SemanticMechanismView(v.model,v.stores,v.parameters,v.conserved,v.computed,
        v.boundaries,filter(p->p.direction!=:constraint,v.ports),v.required_conditions,v.dependencies)
    parent_interface=without_constraints(parent);donor_interface=without_constraints(donor)
    F.IR.semantic_mechanism_compatible(parent_interface,donor_interface;conditions) ||
        throw(ArgumentError("mechanism interfaces do not support this composition"))
    binding=F.IR.semantic_mechanism_bindings(parent_interface,donor_interface;conditions)
    shared=Set(values(binding.effects))
    linked=Set{String}()
    for id in parent.conserved, contribution in parent.model.conserved_processes[id].contributions
        contribution.store_id in shared && push!(linked,contribution.store_id)
    end
    isempty(linked) && throw(ArgumentError("mechanisms have no shared conserved interaction inventory"))
    blank=F.IR.SemanticMechanismView(parent.model,Set{String}(),Set{String}(),Set{String}(),Set{String}(),
        Set{String}(),parent_interface.ports,parent.required_conditions,NamedTuple[])
    edit=F.IR.semantic_replace_mechanism(blank,donor_interface;child_id,conditions)
    m=edit.model;task=deepcopy(m.physical_task)
    # Insertion must not steal the existing mechanism's outside consumers.
    # The replacement engine temporarily maps matching outputs; restore all
    # retained parent objects and expose the new outputs separately instead.
    stores=copy(m.stores);merge!(stores,parent.model.stores)
    conserved=copy(m.conserved_processes);merge!(conserved,parent.model.conserved_processes)
    computed=copy(m.computed_processes);merge!(computed,parent.model.computed_processes)
    algebraic=copy(m.algebraic_relations);merge!(algebraic,parent.model.algebraic_relations)
    residual=copy(m.residual_relations);merge!(residual,parent.model.residual_relations)
    derived=copy(m.derived_relations);merge!(derived,parent.model.derived_relations)
    inserted_processes=Set(edit.names[id] for id in donor.conserved)
    function restore_parent_contributions!(dest,original,key)
        haskey(original,key) || return
        added=filter(row->begin
            parts=split(String(row),":";limit=2)
            length(parts)==2 && String(parts[1]) in inserted_processes
        end,String.(get(dest,key,String[])))
        dest[key]=unique(vcat(String.(original[key]),added))
    end
    restore_parent_contributions!(task,parent.model.physical_task,"required_material_contributions")
    restore_parent_contributions!(task["system_energy_contract"],
        parent.model.physical_task["system_energy_contract"],"required_contributions")
    task["scope"]="Composed mechanisms exchange through the declared shared conserved inventory; external services remain explicit."
    task["missing_physics"]=unique(vcat(get(parent.model.physical_task,"missing_physics",String[]),
                                        get(donor.model.physical_task,"missing_physics",String[])))
    constraints=copy(m.constraints);constraint_names=Dict{String,String}()
    used=Set(c.id for c in constraints)
    donor_by_id=Dict(c.id=>c for c in donor.model.constraints)
    selected=Set(p.port for p in donor.ports if p.direction==:constraint)
    for id in sort!(collect(selected))
        c=donor_by_id[id]
        haskey(edit.names,c.process_id) || throw(ArgumentError("donor constraint source is not an inserted member"))
        new=F.IR.unique_operator_id(used,"mechanism_"*id);push!(used,new);constraint_names[id]=new
        push!(constraints,F.IR.rebuild_mechanism(c,Dict(:id=>new,:process_id=>edit.names[c.process_id])))
        declared=get(donor.model.physical_task,"required_engineering_constraints",nothing)
        if c.required || (declared isa AbstractVector && id in declared)
            manifest=get!(task,"required_engineering_constraints",String[])
            manifest isa AbstractVector || throw(ArgumentError("composed task needs an explicit constraint manifest"))
            push!(manifest,new)
        end
        if c.diagnostic!="value"
            source_units=get(get(donor.model.physical_task,"constraint_diagnostic_units",Dict()),c.process_id,nothing)
            source_units isa AbstractDict && haskey(source_units,c.diagnostic) ||
                throw(ArgumentError("donor constraint lacks its diagnostic unit contract"))
            units=get!(task,"constraint_diagnostic_units",Dict{String,Any}())
            get!(units,edit.names[c.process_id],Dict{String,Any}())[c.diagnostic]=source_units[c.diagnostic]
        end
    end
    surfaces=isempty(F.IR.mechanism_surfaces(donor)) ? parent.model.surface_sources : m.surface_sources
    child=F.IR.SemanticModel(m.model_id,m.candidate_id,m.candidate_name,m.format_version,m.regions,stores,
        m.boundaries,m.processes,m.closures,m.declared_g3,constraints,m.parameters,conserved,
        algebraic,computed,residual,derived,task,surfaces)
    (model=child,names=edit.names,bindings=edit.bindings,region_map=edit.region_map,constraint_names=constraint_names,
     serialization_parent_view=blank,shared_inventories=sort!(collect(linked)))
end
