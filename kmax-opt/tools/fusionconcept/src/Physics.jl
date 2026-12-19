# Constitutive kernels and executable physical primitives.
module Physics

using LinearAlgebra
using TOML
using ..Types: SI_ELEMENTARY_CHARGE_C, SI_BOLTZMANN_J_K, SI_LIGHT_SPEED_M_S,
    SI_ELECTRON_MASS_KG, SI_PROTON_MASS_KG, SI_ATOMIC_MASS_KG, SI_REDUCED_PLANCK_J_S,
    SI_VACUUM_PERMITTIVITY_F_M, SI_VACUUM_PERMEABILITY_H_M
using ..Types: component_kind, FieldShape, is_global_scalar, parse_si_unit, shape_label, SI_UNITY,
    SIUnit, TypedPhysicalType, TypedPhysicalValue, unit_compatible, unit_conversion_factor,
    unit_divide, unit_multiply, unit_power
import ..IR: _coupled_declared_type, _evaluate_coupled_ast, _evaluate_spatial_ast, _is_coupled_ast,
    _is_spatial_ast, _spatial_declared_type
using ..IR: _compatible, _part05_ref, _registered_output_type, _sem_condition_matches, semantic_model_registry,
    _semantic_restore_reaction_contract!, _split_inputs, assemble_residual, ASTNode, Candidate,
    evaluate_registered_model, Evaluation, HyperOperator, LawExecutionPlan, SemanticAssemblyError,
    state_index, StateIndex, TypeSpec, with_evaluation_inputs
using ..Geometry: _boundary_trace_values, _em_require_finite, _em_validate_closed_wire, _shell_internal_conductance,
    AbstractSurfaceDesign, coil_segments, CurveCoil, em_segments, rebuild_spatial_discretization, RevolvedSurfaceDesign,
    ShellGeometry, shell_conductive_flux,
    simplex_geometry, SimplexMeshGeometry, spatial_curl, spatial_divergence, spatial_gradient,
    surface_mode_count, surface_source_rings

include("law_spatial.jl")
include("law_matter.jl")
include("law_em.jl")
include("law_magnetic_equilibrium.jl")
include("law_toroidal_equilibrium.jl")
include("law_sol_two_zone.jl")
include("law_shell_operators.jl")
include("law_reaction.jl")
include("law_transport.jl")
include("law_particle_physics.jl")
include("law_plasma_shell_models.jl")
include("law_control.jl")
include("law_coupled.jl")
include("law_g2_response.jl")
include("law_evaluation_traces.jl")
include("law_poynting.jl")

end
