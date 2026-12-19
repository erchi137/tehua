# Compile semantic declarations and structural edits to the same typed graph.
using TOML
using SHA: sha256
using LinearAlgebra
using Random
using ..Types: FieldShape, infer_primitive_type, is_global_scalar, parse_si_unit,
    require_shape_compatible, require_type_compatible, shape_data_extents, shape_label, SI_UNITY,
    TypedPhysicalType, TypedPhysicalValue, unit_compatible, unit_conversion_factor
import ..Geometry: semantic_add_surface_basis, surface_design_from_declaration
using ..Geometry: _em_validate_closed_wire, _law_edge_intersection_length, _law_tetra_intersection,
    _law_triangle_intersection, _law_triangle_intersection_area, _r3_rows, AbstractSurfaceDesign,
    CompositeSurfaceDesign, cylindrical_shell_geometry, em_segments, ExtrudedSurfaceDesign, rebuild_spatial_discretization,
    revolved_box_mesh, RevolvedSurfaceDesign, semantic_add_surface_basis, SemanticSurfaceSource,
    shell_diffusive_conductance, simplex_geometry, SimplexMeshGeometry, spatial_divergence, surface_design_from_declaration,
    surface_mode_count, surface_partitioned_box_mesh
using ..Physics: _face_key, _law_pi_controller, _part05_mesh_bindings, _shell_classical_shear_diffusivity,
    _SHELL_AST_OPS, _SHELL_MODEL_DOMAINS, _spatial_convert,
    _spatial_mesh_from_args, dt_event_channel, DTFusionModel, em_coil_self_inductance,
    em_current_continuity, em_electric_field, fusion_dt_rate, magnetoquasistatic_field,
    spatial_balance, spatial_boundary_map, surface_source_response

include("stage03.jl")
include("law_semantic.jl")
include("law_conserved_semantic.jl")
include("law_g2_lowering.jl")
include("law_radial_wall_expansion.jl")
using ..Physics: THERMAL_FUSION_CHANNELS, thermal_fusion_reactivity_m3_s, thermal_fusion_event_channel
include("law_semantic_reaction_models.jl")
include("law_semantic_thermal_fusion.jl")
include("law_semantic_shell_transport.jl")
include("law_semantic_fv_registration.jl")
include("law_semantic_rigid_fv_registration.jl")
include("law_cylinder_conduction_models.jl")
include("law_gray_enclosure_model.jl")
include("law_iec_material_models.jl")
include("law_inertial_material_models.jl")
include("law_edits_physical.jl")
include("law_edits_control.jl")
include("law_edits_topology.jl")
include("law_part05.jl")
include("law_g2_g3_edits.jl")
include("law_semantic_surface_edits.jl")
include("law_semantic_transfer_edits.jl")
include("law_semantic_mechanism_edits.jl")
include("law_semantic_identity.jl")
include("law_evaluation_identity.jl")
include("law_legacy_semantic_import.jl")
include("law_legacy_power_import.jl")
