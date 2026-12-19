module FusionConceptStage01

include("law_l5_interface.jl")
export register_hifi_backend!, has_hifi_backend, run_hifi_backend

include("Types.jl")
include("IR.jl")
include("Geometry.jl")
include("Physics.jl")
Base.include(IR,joinpath(@__DIR__,"Compiler.jl"))
include("Solvers.jl")
include("Accounting.jl")

using .Types: TypedPhysicalValue
using .IR: RegistryContext, current_registry_context, with_registry_context
using .IR: assemble_residual, ast_plan_stats, ASTNode, build_execution_plan, Candidate,
    ClosureContract, Connection, ConstraintMargin, crossover, edit, evaluate, Evaluation,
    EvaluationSettings, HyperOperator, initial_rate, initial_state, LawExecutionPlan, load_candidate,
    load_semantic_candidate, lower_semantic_model, part05_apply_control_rule,
    part05_apply_physical_rule, part05_apply_rule, part05_control_disconnect,
    part05_control_rule_matches, part05_evaluation_key, part05_physical_rule_matches,
    part05_rule_matches, PortRef, PortSpec, propose, record!, register_semantic_diagnostic_projection!,
    register_semantic_fv_flux_adapters!, register_semantic_model!, reset_execution_stats!,
    save_candidate, SearchState, select_semantic_model, semantic_design_relation,
    semantic_evaluation_identity, semantic_evaluation_relation, semantic_g2_editable_positions,
    semantic_g3_editable_positions, semantic_negative_probe_report, semantic_revolved_identities,
    semantic_rewire_g3, semantic_runtime_domain_check, semantic_surface_identities,
    SemanticAssemblyError, SemanticCompilation, SemanticSignalObject, state_index, StateIndex,
    TypeSpec, validate_candidate!
using .Geometry: AbstractSurfaceDesign, CompositeSurfaceDesign, ExtrudedSurfaceDesign,
    coil_segments, CurveCoil, cylindrical_shell_geometry, ShellGeometry, shell_conductive_flux,
    shell_diffusive_conductance, shell_divergence, toroidal_shell_geometry,
    rebuild_spatial_discretization, revolved_design_identity, revolved_evaluation_identity,
    revolved_surface_rings, RevolvedSurfaceDesign, semantic_add_surface_basis, SemanticSurfaceSource,
    simplex_geometry, SimplexMeshGeometry, spatial_curl, spatial_divergence, spatial_gradient,
    surface_source_rings
using .Physics: DT_ALPHA_ENERGY_J, dt_bosch_hale_reactivity_m3_s, dt_fusion_sources,
    DT_NEUTRON_ENERGY_J, DT_REACTION_STOICHIOMETRY, DT_RELEASE_ENERGY_J, DTFusionModel,
    curve_coil_field, em_coil_self_inductance, em_current_adjoint_potential_gradient, em_current_continuity, em_electric_field, em_material_response,
    explicit_power_conversion, fusion_dt_rate, law_limited_actuator_rate, law_linear_state_sensor,
    law_pi_command, law_pi_integral_rate, LawPIController, magnetoquasistatic_field,
    magnetoquasistatic_residual, matter_electromagnetic_exchange, matter_mass_density,
    matter_momentum_balance, matter_species_balance, matter_two_temperature_balance,
    matter_two_temperature_closure, plasma_flux_linkage, revolved_surface_response, rl_circuit_balance,
    shell_magnetic_equilibrium, spatial_balance, spatial_boundary_work, spatial_motion_update, surface_source_response
using .Solvers: complete_construction!, initialize_algebraic_em_states!, law_dae_equilibrium_stability,
    law_dae_window_growth, LawSolveResult, solve_implicit_step, solve_steady, solve_trajectory
using .Accounting: independent_balance, native_full_saved_trace_compatibility,
    native_spatial_account_for_trajectory, semantic_assessment_record, semantic_reference_report,
    SystemAccountingSnapshot, ModelInterval, PhysicalConstraintModel, register_physical_constraint!

export ASTNode, Candidate, Connection, ConstraintMargin, Evaluation,
       EvaluationSettings, HyperOperator, PortRef, PortSpec, SearchState,
       TypeSpec, evaluate, load_candidate,
       save_candidate, validate_candidate!, record!, edit, crossover,
       propose, ast_plan_stats, StateIndex, state_index, initial_state, assemble_residual,
       LawExecutionPlan, build_execution_plan, reset_execution_stats!,
       SimplexMeshGeometry, simplex_geometry, rebuild_spatial_discretization,
       spatial_gradient, spatial_divergence, spatial_curl,
       spatial_balance, spatial_boundary_work, spatial_motion_update
export initial_rate, SystemAccountingSnapshot, ModelInterval, PhysicalConstraintModel, register_physical_constraint!
export ShellGeometry, cylindrical_shell_geometry, toroidal_shell_geometry, shell_conductive_flux,
       shell_diffusive_conductance, shell_divergence, CurveCoil, coil_segments, curve_coil_field,
       shell_magnetic_equilibrium, em_current_adjoint_potential_gradient
export RegistryContext, with_registry_context
export ClosureContract, register_semantic_model!, register_semantic_diagnostic_projection!, select_semantic_model
export TypedPhysicalValue, independent_balance, semantic_assessment_record
export LawSolveResult, solve_steady, solve_implicit_step, solve_trajectory
export magnetoquasistatic_field, magnetoquasistatic_residual,
       em_material_response, em_electric_field, em_current_continuity,
       plasma_flux_linkage, em_coil_self_inductance, rl_circuit_balance,
       matter_mass_density, matter_species_balance, matter_two_temperature_closure,
       matter_electromagnetic_exchange, matter_momentum_balance,
       matter_two_temperature_balance
export DTFusionModel, DT_REACTION_STOICHIOMETRY, DT_ALPHA_ENERGY_J,
       DT_NEUTRON_ENERGY_J, DT_RELEASE_ENERGY_J, dt_bosch_hale_reactivity_m3_s,
       fusion_dt_rate, dt_fusion_sources, explicit_power_conversion,
       LawPIController, law_linear_state_sensor, law_pi_command,
       law_pi_integral_rate, law_limited_actuator_rate,
       law_dae_equilibrium_stability, law_dae_window_growth
export RevolvedSurfaceDesign, revolved_design_identity, revolved_evaluation_identity,
       revolved_surface_rings, revolved_surface_response, semantic_revolved_identities,
       AbstractSurfaceDesign, ExtrudedSurfaceDesign, CompositeSurfaceDesign, surface_source_rings,
       surface_source_response, semantic_surface_identities,
       SemanticSurfaceSource, semantic_g2_editable_positions,
       semantic_g3_editable_positions, semantic_rewire_g3, semantic_add_surface_basis,
       semantic_design_relation, semantic_evaluation_relation, semantic_evaluation_identity
export native_full_saved_trace_compatibility, native_spatial_account_for_trajectory
export SemanticAssemblyError, SemanticCompilation, load_semantic_candidate,
       SemanticSignalObject, lower_semantic_model, semantic_negative_probe_report,
       semantic_reference_report, semantic_runtime_domain_check
export register_semantic_fv_flux_adapters!
export part05_rule_matches, part05_apply_rule, part05_evaluation_key,
       part05_physical_rule_matches, part05_apply_physical_rule,
       part05_control_rule_matches, part05_apply_control_rule,
       part05_control_disconnect, complete_construction!, initialize_algebraic_em_states!

using .Types: SI_ELEMENTARY_CHARGE_C, SI_BOLTZMANN_J_K, SI_VACUUM_PERMEABILITY_H_M, SI_ATOMIC_MASS_KG

include("law_declared_mechanism.jl")
include("law_semantic_mechanism_serialize.jl")
include("law_plasma_shell_input.jl")
include("law_plasma_concept_components.jl")
include("law_shell_magnet_engineering.jl")
include("law_shell_neutronics.jl")
include("law_hifi_attachments.jl")
include("law_plasma_concept_edits.jl")
include("law_plasma_concept_pulse.jl")
include("law_plasma_concept_evaluation.jl")
include("law_plasma_concept_archive.jl")
include("law_model_cards.jl")
include("law_mechanism_module_cards.jl")
include("law_model_contract_requests.jl")
include("law_hifi_verification_bundle.jl")
export export_hifi_verification_bundle, publish_hifi_review_to_library!
export attach_mechanism_module, detach_mechanism_module, swap_mechanism_module
export plasma_shell_input, shell_magnetic_screen
export concept_coordinates, step_concept_coordinate, concept_burn_window, concept_engineering_screens,
       set_cylindrical_aperture!, refine_concept_shells!
export ConceptTask, plasma_concept, mutate_concept_topology, mutate_concept_coils,
       mutate_concept_mechanism, compose_plasma_concepts, perturb_plasma_concept
export plasma_structure, concept_structural_distance, concept_novelty_distance, concept_lineage, gap_guided_concept,
       assess_plasma_concept, compare_plasma_concepts, plasma_frontiers, classify_concept_error
export ModelContractRequest, model_contract_requests, validate_model_card, replenish_model_library!,
       load_model_card!, load_model_library!, model_library_fingerprint, loaded_model_cards, model_library_delta,
       affected_model_cards, model_request_record, discovery_checkpoint_file, discovery_concept_task,
       checkpoint_semantic_input, plasma_model_card_usage

include("law_precompile_workload.jl")

end
