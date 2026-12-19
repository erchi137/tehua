# Typed operator graph, assembly, and model contracts.
module IR

using TOML
using ..Types: SI_BOLTZMANN_J_K, SI_ELEMENTARY_CHARGE_C, SI_STEFAN_BOLTZMANN_W_M2_K4
using ..Types: component_kind, convert_physical_value, FieldShape, infer_primitive_type,
    is_global_scalar, parse_si_unit, require_shape_compatible, require_type_compatible,
    shape_data_extents, shape_label, SIUnit, typed_primitive, TypedPhysicalType, TypedPhysicalValue,
    unit_compatible, unit_conversion_factor, unit_divide

# Physical primitives extend these assembly interfaces.
function _is_spatial_ast end
function _spatial_declared_type end
function _evaluate_spatial_ast end
function _is_coupled_ast end
function _coupled_declared_type end
function _evaluate_coupled_ast end
function _semantic_restore_reaction_contract! end

include("law_registry_context.jl")
include("law_graph.jl")
include("law_core.jl")
include("law_graph_bindings.jl")
include("law_closure_contracts.jl")

end
