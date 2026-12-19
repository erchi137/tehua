# Physical evidence, one system ledger, and declared task assessment.
module Accounting

using LinearAlgebra
using SHA: sha256
using ..Types: FieldShape, parse_si_unit, require_type_compatible, SI_UNITY, TypedPhysicalType,
    TypedPhysicalValue, unit_compatible, unit_conversion_factor, unit_divide, unit_multiply,
    unit_power
import ..IR: evaluate
using ..IR: physical_constraint_registry, is_physical_input_error, _ast_plan_signature, _is_coupled_ast, _is_spatial_ast, _law_conserved_rate_state,
    _law_energy_inventory, _q_basis, _q_number, _SEM_EXACT_AST_OPS, _SEM_EXACT_DOMAIN_PREDICATE_OPS,
    _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS,
    _sem_apply_process_error, _sem_graph_runtime_check_specs, _sem_import_legacy_power, _sem_safe_id, _sem_store_temperature,
    _sem_validate_conserved_source_bindings, semantic_model_registry, _state_value_shape, _value_ast,
    assemble_residual, ASTNode, build_execution_plan, Candidate, edit, equation_source_leaves,
    Evaluation, FUSION_Q_METRIC, HyperOperator, ConstraintMargin, import_legacy_thermal, initial_state,
    lower_semantic_model, native_spatial_material_source_declarations, native_system_energy_contract,
    numerical_step_contracts, operator_state_sources, require_consistent_evaluation_inputs,
    require_system_search_metric, semantic_power_actuator_matches, SemanticAssemblyError,
    SemanticCompilation, SemanticConservedProcess, SemanticModel, state_index, system_uses_fusion_q,
    TypeSpec, validate_candidate!, with_evaluation_inputs
using ..Geometry: rebuild_spatial_discretization, simplex_geometry, spatial_curl, spatial_gradient
using ..Physics: _coupled_matrix_metadata, _em_plasma_energy_potential, _LAW_BOLTZMANN_J_K, _LAW_KEV_J,
    _FRC_STABILITY_DIAGNOSTIC_UNITS, _TOROIDAL_DIAGNOSTIC_UNITS, _SOL_DIAGNOSTIC_UNITS, _H_SOL_UNITS, _RECYCLED_SOL_UNITS, _SHELL_MODEL_DOMAINS,
    NUCLEAR_ATOMIC_MASS_U, nuclear_mass_defect_J, _law_species_inventory, _law_storage_components, DT_ALPHA_ENERGY_J, dt_bosch_hale_reactivity_m3_s,
    dt_event_channel, dt_fusion_event_rate_at_time, DT_NEUTRON_ENERGY_J, DT_RELEASE_ENERGY_J,
    DTFusionModel, em_current_continuity, em_electric_field, fusion_dt_rate, LAW_EM_MU0, LAW_MATTER_KB,
    spatial_balance, spatial_boundary_map, validate_state_driven_reaction_metadata
using ..Solvers: _law_bounds, _law_component_values, _law_cs_jacobian, _law_cs_positions,
    _law_cs_rate_factors, _law_implicit_predictor_row_scales, _law_periodic_state_groups,
    _law_rate_scales, law_dae_equilibrium_stability, law_dae_periodic_window_growth,
    law_dae_window_growth, consistent_initialize, LawSolveResult, require_implicit_step_method, residual_row_scales, solve_implicit_step

include("law_accounting.jl")
include("law_physical_constraints.jl")
include("law_physical_constraint_models.jl")
include("law_ledger_uncertainty.jl")
include("law_discrete_uncertainty.jl")
include("law_cycle_core.jl")
include("law_phase01.jl")
include("law_native_spatial_account.jl")
include("law_native_pointwise_account.jl")
include("law_native_inventory_account.jl")
include("law_native_pointwise_energy.jl")
include("law_native_reaction_account.jl")
include("law_native_boundary_account.jl")
include("law_native_energy_inventory.jl")
include("law_native_energy_faces.jl")
include("law_native_material_face_partition.jl")
include("law_native_derived_energy_inventory.jl")
include("law_native_derived_energy_balance.jl")
include("law_native_component_energy.jl")
include("law_native_geometry_links.jl")
include("law_native_material_energy_view.jl")
include("law_native_pressure_exchange.jl")
include("law_native_kinetic_mixing.jl")
include("law_native_kinetic_identity.jl")
include("law_native_magnetic_energy.jl")
include("law_native_energy_decomposition.jl")
include("law_native_alpha_collision.jl")
include("law_native_driver_energy.jl")
include("law_native_wall_converter.jl")
include("law_native_reaction_energy.jl")
include("law_native_system_energy.jl")
include("law_frozen_resources.jl")
include("law_native_assessment.jl")
include("law_semantic_stability.jl")
include("law_semantic_constraints.jl")
include("law_semantic_spatial_accounting.jl")
include("law_semantic_spatial_face_account.jl")
include("law_semantic_boundary_ledger.jl")
include("law_semantic_material_ledger.jl")
include("law_semantic_energy_ledger.jl")
include("law_semantic_cycle.jl")
include("law_semantic_feedback.jl")
include("law_semantic_objectives.jl")
include("law_semantic_capabilities.jl")
include("law_semantic_reference.jl")
include("law_semantic_legacy_reference.jl")
include("law_native_trajectory_evaluation.jl")
include("law_shared_public_evaluation.jl")
include("law_semantic_trajectory_evaluation.jl")

end
