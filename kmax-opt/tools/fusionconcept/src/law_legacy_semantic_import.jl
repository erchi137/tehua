"""Convert supported legacy thermal declarations into the conserved design.

This is an explicit importer: it rejects unsupported legacy closures rather
than falling back to the older lowering. The returned model is authoritative;
its equations are assembled by `_sem_lower_conserved`.
"""
function import_legacy_thermal(model::SemanticModel)::SemanticModel
    isempty(model.conserved_processes) && isempty(model.algebraic_relations) && isempty(model.computed_processes) && isempty(model.residual_relations) && isempty(model.derived_relations) ||
        throw(ArgumentError("legacy importer requires an unconverted thermal design"))
    all(isempty,values(model.declared_g3)) || throw(ArgumentError("legacy control import is not yet implemented"))
    parameters=copy(model.parameters)
    processes=Dict{String,SemanticConservedProcess}()
    original_closures=Dict{String,String}()
    original_guards=Dict{String,Any}()
    for id in sort!(collect(keys(model.processes)))
        process=model.processes[id]
        closure=_sem_choose_closure(model,process)
        original_closures[id]=closure.id
        _sem_validate_process_contract(process,closure,model)
        closure.formula in ("linear_conductance","boundary_power","spitzer_electron_ion_exchange",
            "sonic_enthalpy_flow","sonic_material_energy_flow","hydrogenic_bremsstrahlung",
            "magnetic_mirror_loss","inertial_disassembly_loss","iec_upscatter_loss",
            "tandem_mirror_loss","tandem_mirror_capture","tandem_mirror_escape") || throw(SemanticAssemblyError("unsupported_legacy_closure",id,
            "legacy closure $(closure.formula) has not been migrated to the conserved design",
            Dict{String,Any}("closure_id"=>closure.id,"formula"=>closure.formula)))
        # The legacy candidate already selected this exact declared closure.
        # Keep its physical guard local to the candidate instead of registering
        # an ID-derived global model that can collide with another candidate.
        original_guards[id]=_sem_guard(process,closure,model)
        bindings=Dict{String,String}()
        for name in closure.input_order
            if haskey(process.input_sources,name)
                bindings[name]=process.input_sources[name]
            elseif name=="temperature_from"
                bindings[name]="temperature:$(process.from_store)"
            elseif name=="temperature_to"
                if process.kind=="internal_exchange"
                    bindings[name]="temperature:$(process.to_store)"
                else
                    boundary=model.boundaries[process.boundary_id]
                    boundary.temperature_K===nothing && throw(ArgumentError("legacy boundary $(boundary.id) has no temperature"))
                    param_id="legacy_boundary_temperature_$(_sem_safe_id(boundary.id))"
                    if !haskey(parameters,param_id)
                        parameters[param_id]=SemanticParameter(param_id,TypeSpec("K",:scalar),boundary.temperature_K)
                    end
                    bindings[name]="parameter:$param_id"
                end
            elseif name=="energy"
                bindings[name]="store:$(process.from_store)"
            else
                haskey(closure.parameters,name) || throw(ArgumentError("legacy closure $(closure.id) missing input $name"))
                param_id="legacy_parameter_$(_sem_safe_id(id))_$(_sem_safe_id(name))"
                haskey(parameters,param_id) && throw(ArgumentError("legacy generated parameter name collision"))
                parameters[param_id]=SemanticParameter(param_id,closure.input_types[name],closure.parameters[name])
                bindings[name]="parameter:$param_id"
            end
        end
        coefficient=process.source_coefficient*(process.kind=="boundary_exchange" ? model.boundaries[process.boundary_id].sign : 1.0)
        contributions=SemanticContribution[SemanticContribution(process.from_store,coefficient,"1")]
        process.kind=="internal_exchange" && push!(contributions,SemanticContribution(process.to_store,process.target_coefficient,"1"))
        # Only promote a legacy pair to structural internal exchange when its
        # declared coefficients actually conserve the same typed quantity.
        balanced_pair=process.kind=="internal_exchange" &&
            abs(process.source_coefficient+process.target_coefficient)<=1e-12*max(abs(process.source_coefficient)+abs(process.target_coefficient),1.0) &&
            model.stores[process.from_store].quantity==model.stores[process.to_store].quantity &&
            model.stores[process.from_store].type.physical==model.stores[process.to_store].type.physical
        kind=process.kind=="boundary_exchange" ? "external_boundary" : balanced_pair ? "internal_exchange" : "unspecified"
        processes[id]=SemanticConservedProcess(id,process.required_closure_category,bindings,contributions,String[],process.boundary_id,
            Dict{String,ASTNode}(),"",kind,nothing,Dict{String,String}(),Dict{String,Any}[],"unclassified")
    end
    task=deepcopy(model.physical_task)
    get!(task,"scope","explicit legacy lumped thermal design imported to conserved processes")
    get!(task,"energy_boundary","declared original thermal boundaries; no electric cycle assertion")
    get!(task,"missing_physics",["legacy model uncertainties and engineering thresholds remain as declared or unknown"])
    task["legacy_model_id"]=model.model_id
    task["legacy_selected_closures"]=original_closures
    task["legacy_runtime_guards"]=original_guards
    SemanticModel(model.model_id,model.candidate_id,model.candidate_name,model.format_version,
        model.regions,model.stores,model.boundaries,Dict{String,SemanticProcess}(),model.closures,
        model.declared_g3,model.constraints,parameters,processes,Dict{String,SemanticAlgebraicRelation}(),
        Dict{String,SemanticComputedProcess}(),Dict{String,SemanticResidualRelation}(),Dict{String,SemanticDerivedRelation}(),task,model.surface_sources)
end
"""Import a legacy scalar input after executing its declared semantic edit.

G2/G3 rewires outside the explicitly translated power edit are not yet migrated;
do not silently drop them. The edit is applied to the semantic model before lowering,
so the conserved compiler sees every generated process and boundary.
"""
function import_legacy_thermal_input(raw::AbstractDict)
    for key in ("semantic_g2_basis_add","semantic_g3_rewire")
        haskey(raw,key) && throw(ArgumentError("legacy $key cannot yet be imported without losing its graph semantics"))
    end
    semantic=get(raw,"semantic",nothing)
    if semantic isa AbstractDict
        for key in ("g2_surface","g2_revolved")
            haskey(semantic,key) && throw(ArgumentError(
                "legacy scalar import cannot discard declared $key; provide the complete conserved surface graph"))
        end
    end
    model=parse_semantic_model(raw)
    generation=nothing
    if haskey(raw,"semantic_evolution")
        spec=raw["semantic_evolution"]
        spec isa AbstractDict || throw(ArgumentError("semantic_evolution must be a table"))
        String(get(spec,"rule",""))=="semantic_prescribed_outward_loss" || throw(ArgumentError("unsupported legacy evolution rule"))
        matches=semantic_prescribed_loss_matches(model)
        index=Int(get(spec,"match_index",1))
        1<=index<=length(matches) || throw(ArgumentError("no compatible outward-loss edit"))
        child_id=String(get(spec,"child_id",""));isempty(child_id) && throw(ArgumentError("semantic offspring requires child id"))
        model,generation=semantic_insert_prescribed_loss(model,matches[index];
            child_id,loss_W=Float64(get(spec,"loss_W",NaN)))
        generation["available_matches"]=length(matches)
    end
    power_spec=get(raw,"semantic_power_evolution",nothing)
    power_match=nothing;loss_id="";legacy_power_model=model
    if power_spec!==nothing
        power_spec isa AbstractDict || throw(ArgumentError("semantic_power_evolution must be a table"))
        matches=semantic_power_actuator_matches(model);index=Int(get(power_spec,"match_index",1))
        1<=index<=length(matches) || throw(ArgumentError("no compatible legacy power edit"))
        power_match=matches[index]
        child_id=String(get(power_spec,"child_id",""));isempty(child_id) && throw(ArgumentError("power child id required"))
        model,loss_id=_sem_power_actuator_model(model,power_match,child_id)
        legacy_power_model=model
    end
    imported=import_legacy_thermal(model);power_metadata=nothing
    if power_spec!==nothing
        translated=_sem_import_legacy_power(imported,legacy_power_model,power_match,loss_id,power_spec)
        imported=translated.model;power_metadata=translated.metadata
    end
    (model=imported,generation=generation,power_metadata=power_metadata)
end
