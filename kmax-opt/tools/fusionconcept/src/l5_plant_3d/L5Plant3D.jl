module L5Plant3D

using LinearAlgebra
using SparseArrays
using SHA
using TOML
import FusionConceptStage01

# Part results and input exceptions are consumed in declaration order.
function independent_plant_map(f,parts;threaded=true)
    (!threaded || Threads.nthreads()==1 || length(parts)<2) && return map(f,parts)
    results=Vector{NamedTuple}(undef,length(parts))
    errors=Vector{Any}(nothing,length(parts))
    Threads.@threads for i in eachindex(parts)
        try
            results[i]=f(parts[i])
        catch err
            errors[i]=err
        end
    end
    for err in errors
        isnothing(err) || throw(err)
    end
    results
end

include("fea_3d.jl")
include("thermal_hydraulics_3d.jl")
include("tritium_fuel_cycle.jl")
include("co2_thermodynamics.jl")
include("plant_bop_dec.jl")
include("bridge_plant.jl")
include("thermal_structural_coupling.jl")
include("coupled_plant.jl")
include("experiments_plant.jl")

export HexMesh, ElasticMaterial, structured_hex_mesh, elasticity_matrix
export assemble_elasticity, solve_elasticity, elastic_stress, elasticity_adjoint
export surface_load, element_quality
export cantilever_benchmark, lame_cylinder_benchmark
export ThermalGrid, thermal_grid, assemble_thermal, solve_thermal, thermal_adjoint
export mhd_duct_cross_section, hartmann_short_circuit_gradient, darcy_pressure_drop
export wall_clustered_edges,hartmann_short_circuit_profile
export liquid_metal_channel
export TritiumFuelCycle, tritium_trajectory, tritium_startup_inventory
export co2_state, co2_density_state, try_co2_state
export co2_brayton_cycle, electrostatic_dec, plant_power_balance, plant_electric_interval
export swept_winding_mesh, winding_lorentz_load, evaluate_winding_fea, maximum_stress_adjoint
export thermal_cell_index, transport_heat_source, surface_heat_source, solid_thermal_mesh
export evaluate_wall_fea, coupled_heat_stress_adjoint, thermal_response_weights
export channel_dissipation_source
export evaluate_plant_3d

end
