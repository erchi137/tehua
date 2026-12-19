# Bounded nonlinear solves, consistent initialization, and DAE stability.
module Solvers

using LinearAlgebra
using SparseArrays: sparse
using ..Types: parse_si_unit, SI_UNITY, unit_compatible, unit_conversion_factor, unit_multiply,
    unit_power
using ..IR: is_physical_input_error, _compatible, _CompiledSemanticBalance, _law_constraint_state_sources, _state_value_shape, assemble_residual,
    build_execution_plan, Candidate, Evaluation, SemanticAssemblyError, HyperOperator, initial_rate, initial_state,
    LawExecutionPlan, current_registry_context, with_registry_context,
    native_spatial_material_source_declarations, numerical_step_contracts,
    operator_state_sources, PortRef, PortSpec, state_index, StateBlock, StateIndex,
    validate_candidate!, validate_numerical_step_contract, with_evaluation_inputs
using ..Geometry: rebuild_spatial_discretization, SimplexMeshGeometry
using ..Physics: _em_boundary_currents, _part05_mesh_bindings, _spatial_convert, em_current_continuity, spatial_balance,
    spatial_boundary_map

include("law_solver.jl")
include("law_control_stability.jl")
include("law_construction.jl")

end
