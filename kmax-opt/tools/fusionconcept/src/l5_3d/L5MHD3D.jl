module L5MHD3D

import FusionConceptStage01
using LinearAlgebra
using Random
include(joinpath(@__DIR__, "..", "l5", "L5Alpha.jl"))
include(joinpath(@__DIR__, "..", "l5_mhd", "L5MHD.jl"))

using .L5MHD: CylindricalGrid, FaceFluxes, EdgeVoltages, MHDState, MHDPhysics,
    MHDWorkspace, MHDLedger, ThermalWall, ZeroDrive, face_arrays, edge_arrays,
    faraday!, faraday_transpose!, next_periodic, prev_periodic, μ₀, m_i, e_charge,
    γ_minus_one, k_B
using .L5Alpha: biot_dot, biot_add, biot_scale

include("coil_field_coupling.jl")
include("twofluid_equations.jl")
include("axis_3d.jl")
include("wall_feedback_3d.jl")
include("integrator_3d.jl")
include("adjoint_3d.jl")
include("controls_3d.jl")
include("experiments_3d.jl")
include("benchmark_d_coils.jl")
include("bridge_3d.jl")
include("feedback_validation.jl")

end
