function _sem_graph_overlay(path::AbstractString,raw::AbstractDict,run_dir::Union{Nothing,AbstractString};
                            sheet_model_transform=nothing)
    spec=raw["semantic_graph"]
    enforcement=String(get(spec,"closure_contract_enforcement","typed_kernel_domains_v1"))
    enforcement=="typed_kernel_domains_v1" ||
        throw(ArgumentError("semantic graph production requires closure_contract_enforcement='typed_kernel_domains_v1'; descriptive-only contracts are not executable"))
    base_option=String(get(spec,"base_config",""))
    isempty(base_option) && throw(ArgumentError("semantic_graph.base_config is required"))
    base_path=isabspath(base_option) ? base_option : normpath(joinpath(dirname(abspath(path)),base_option))
    isfile(base_path) || throw(ArgumentError("semantic graph base configuration does not exist: $base_path"))
    base_bytes=read(base_path)
    base_sha256=bytes2hex(sha256(IOBuffer(base_bytes)))
    base_configuration=TOML.parse(String(base_bytes))
    # The base graph may declare shared native evaluation contracts without
    # any historical Part04 settings.
    candidate=candidate_from_dict(base_configuration)
    contract_specs=get(spec,"closure_contracts",Any[])
    inherit=get(spec,"retain_attached_closure_contracts",false)
    inherit isa Bool || throw(ArgumentError("retain_attached_closure_contracts must be Boolean"))
    inherit && !isempty(contract_specs) &&
        throw(ArgumentError("choose between retained attached contracts and explicit closure overlays"))
    if inherit
        modified=any(haskey(spec,key) for key in
            ("surface_current_potential","sensor_delay","controller","driver_resource","rigid_mesh_motion"))
        !modified && sheet_model_transform===nothing ||
            throw(ArgumentError("retaining attached closure contracts requires an unchanged physical graph"))
    end
    reaction_timing_policy=_sem_graph_apply_reaction_timing_policy!(candidate,contract_specs)
    # A contract-only overlay must be able to migrate an existing graph without
    # inventing a field source, sensor, controller, or resource it does not have.
    surface_declared=haskey(spec,"surface_current_potential")
    g2=Dict{String,Any}("status"=>"not_declared")
    segment_ref=current_ref=flux_state_ref=nothing
    if surface_declared
        g2,segment_ref,current_ref,flux_state_ref=_sem_graph_g2_surface_source!(candidate,spec["surface_current_potential"])
    end
    g3=Dict{String,Any}("status"=>"not_declared")
    if haskey(spec,"sensor_delay")
        g3,candidate=_sem_graph_rewire_and_delay!(candidate,spec["sensor_delay"])
    end
    controller_report=haskey(spec,"controller") ?
        _sem_graph_apply_controller_parameters!(candidate,spec["controller"]) :
        Dict{String,Any}("status"=>"not_declared")
    resource_report=Dict{String,Any}("status"=>"not_declared")
    if haskey(spec,"driver_resource")
        resource_report,candidate=_sem_graph_add_driver_resource!(candidate,spec["driver_resource"])
    end
    motion_report=Dict{String,Any}("status"=>"not_declared")
    if haskey(spec,"rigid_mesh_motion")
        candidate,motion_report=_sem_graph_add_rigid_mesh_motion(candidate,spec["rigid_mesh_motion"])
    end
    transform_report = sheet_model_transform===nothing ? nothing : sheet_model_transform(candidate,spec)
    desired_id=String(get(spec,"candidate_id","")); desired_name=String(get(spec,"candidate_name",""))
    !isempty(desired_id) && !isempty(desired_name) || throw(ArgumentError("semantic_graph candidate_id and candidate_name are required"))
    contracts,attached_coverage=inherit ? attached_closure_contracts(candidate) :
        (_sem_graph_attach_contracts!(candidate,contract_specs;enforcement),nothing)
    if enforcement=="typed_kernel_domains_v1" && !inherit
        for (operator_id,operator) in collect(candidate.operators)
            operator.kind in (:ast,:equation) || continue
            metadata=copy(operator.metadata)
            metadata["semantic_graph_contract_enforcement"]=enforcement
            candidate.operators[operator_id]=copy_graph_operator(operator;metadata)
        end
    end
    base_id=desired_id==candidate.id ? candidate.parent_id : candidate.id
    candidate=Candidate(desired_id,desired_name,candidate.format_version,candidate.operators,
        candidate.connections,base_id,String(get(spec,"edit_description","semantic typed overlay of the declared spatial field and control/resource states")))
    validate_candidate!(candidate)
    coverage=inherit ? attached_coverage : enforcement=="typed_kernel_domains_v1" ?
        _sem_graph_validate_contract_coverage!(candidate,contracts) :
        Dict{String,Any}("status"=>"legacy_descriptive_only_not_accepted_as_complete_migration",
            "active_physical_closure_formula_count"=>nothing)
    # The flux-linkage state is a declared derived initial value. Its independent
    # source-current and plasma-current inputs remain untouched.
    if surface_declared
        final_flux_state=candidate.operators[flux_state_ref.operator].outputs[flux_state_ref.port].value
        isfinite(Float64(final_flux_state)) || throw(ArgumentError("semantic derived flux initial state is nonfinite"))
    end
    inherited_identity=nothing
    if !surface_declared
        inherited=[op for op in values(candidate.operators)
                   if haskey(op.metadata,"semantic_mesh_identity_context") &&
                      haskey(op.metadata,"semantic_surface_current_potential")]
        length(inherited)<=1 || throw(ArgumentError("multiple inherited semantic surface sources require explicit composition"))
        if length(inherited)==1
            source_op=only(inherited)
            context=source_op.metadata["semantic_mesh_identity_context"]
            source_decl=source_op.metadata["semantic_surface_current_potential"]
            surface_spec=context["surface_spec"]
            g2=Dict{String,Any}("status"=>"inherited_connected_semantic_surface",
                "source_operator"=>source_op.id,
                "basis"=>"zero-mean first cosine harmonic; psi=(I/2)cos(2*pi*z/L)",
                "gauge"=>source_decl["gauge"],
                "initial_streamfunction_coefficient_A"=>source_decl["initial_potential_coefficient_A"])
            inherited_identity=_sem_graph_physical_design_identity(candidate,g2,surface_spec)
            if !inherit
                metadata=copy(source_op.metadata)
                new_context=deepcopy(context)
                new_context["signature"]=inherited_identity["signature"]
                metadata["semantic_mesh_identity_context"]=new_context
                candidate.operators[source_op.id]=copy_graph_operator(source_op;metadata)
            end
        end
    end
    source_map=Dict{String,Any}("mode"=>"typed_multidimensional_overlay",
        "base_configuration"=>abspath(base_path),"independent_source_inputs"=>get(g2,"independent_input_changes",Dict{String,Any}()),
        "derived_initial_values"=>get(g2,"derived_initial_values",Dict{String,Any}()),
        "source_segments_ref"=>(surface_declared ? "$(segment_ref.operator).$(segment_ref.port)" : ""),
        "source_current_ref"=>(surface_declared ? "$(current_ref.operator).$(current_ref.port)" : ""),
        "derived_flux_state_ref"=>(surface_declared ? "$(flux_state_ref.operator).$(flux_state_ref.port)" : ""),
        "g2_surface_current_potential"=>g2,"g3_sensor_delay"=>g3,"rigid_mesh_motion"=>motion_report,
        "g3_controller_parameters"=>controller_report,"g3_driver_resource"=>resource_report,"closure_contracts"=>contracts,
        "closure_contract_enforcement"=>enforcement,"closure_contract_coverage"=>coverage,
        "reaction_event_timing_policy"=>reaction_timing_policy,
        "unmodified_base_closures"=>"typed operators and equations are retained except metadata changes explicitly recorded by the declared reaction-event policy")
    physical_design_identity=surface_declared ? _sem_graph_physical_design_identity(candidate,g2,
        spec["surface_current_potential"]) : inherited_identity===nothing ?
        Dict{String,Any}("status"=>"unknown_without_declared_physical_surface") : inherited_identity
    if surface_declared
        source_op=candidate.operators[segment_ref.operator]
        source_metadata=copy(source_op.metadata)
        balances=operators_using_primitive(candidate,:spatial_balance)
        connectivity_refs=unique([begin
                ref=connected_source(candidate,PortRef(op.id,"connectivity"))
                (ref.operator,ref.port)
            end for op in balances if haskey(op.inputs,"connectivity")])
        length(connectivity_refs)==1 || throw(ArgumentError(
            "bounded physical mesh identity requires one shared typed connectivity source"))
        connectivity_ref=only(connectivity_refs)
        source_metadata["semantic_mesh_identity_context"]=Dict{String,Any}(
            "coordinate_ref"=>physical_design_identity["coordinate_source"],
            "connectivity_ref"=>"$(connectivity_ref[1]).$(connectivity_ref[2])",
            "derived_flux_ref"=>"$(flux_state_ref.operator).$(flux_state_ref.port)",
            "surface_spec"=>deepcopy(spec["surface_current_potential"]),
            "signature"=>physical_design_identity["signature"])
        candidate.operators[source_op.id]=copy_graph_operator(source_op;metadata=source_metadata)
    end
    source_map["physical_design_identity"]=physical_design_identity
    report=Dict{String,Any}("status"=>"compiled","mode"=>"typed_multidimensional_overlay",
        "candidate_id"=>candidate.id,"candidate_name"=>candidate.name,
        "base_config"=>abspath(base_path),"input_dependency_sha256"=>Dict("base_config"=>base_sha256),
        "selected_closure_contracts"=>contracts,
        "closure_contract_enforcement"=>enforcement,"closure_contract_coverage"=>coverage,
        "unknown_applicability_policy"=>"unknown_conditions_are_reported_as_unknown_and_never_assumed_satisfied",
        "g2_source"=>g2,"g3_sensor_delay"=>g3,"g3_controller_parameters"=>controller_report,
        "rigid_mesh_motion"=>motion_report,
        "g3_driver_resource"=>resource_report,
        "physical_design_identity"=>physical_design_identity,
        "reaction_event_timing_policy"=>reaction_timing_policy,
        "independent_hard_constraints_overwritten"=>false,
        "shared_path"=>"typed Candidate -> complete_construction! -> assemble_residual/solve_trajectory -> shared native assessment")
    if transform_report!==nothing
        source_map["selected_source_closure"]=transform_report
        report["selected_source_closure"]=transform_report
    end
    if run_dir!==nothing
        compiled_path=joinpath(abspath(run_dir),"compiled_candidate.toml")
        isfile(compiled_path) && throw(ArgumentError("refusing to overwrite compiled semantic graph $compiled_path"))
        save_candidate(candidate,compiled_path)
    end
    SemanticGraphCompilation(candidate,base_configuration,source_map,report,abspath(base_path))
end

function load_semantic_candidate(path::AbstractString;run_dir=nothing,sheet_model_transform=nothing)
    isfile(path) || throw(ArgumentError("semantic input file does not exist: $path"))
    raw=TOML.parsefile(path)
    if haskey(raw,"semantic_graph")
        return _sem_graph_overlay(path,raw,run_dir===nothing ? nothing : String(run_dir);sheet_model_transform)
    end
    sheet_model_transform===nothing || throw(ArgumentError("sheet source requires multidimensional semantic graph"))
    lower_semantic_model(raw)
end
