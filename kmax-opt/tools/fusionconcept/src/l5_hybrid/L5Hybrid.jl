module L5Hybrid

import FusionConceptStage01
using LinearAlgebra
using Random
using TOML
using Base.Threads

include(joinpath(@__DIR__, "..", "l5_3d", "L5MHD3D.jl"))
const MHD3D = L5MHD3D
const MHD = MHD3D.L5MHD
const Orbits = MHD3D.L5Alpha
const SI = FusionConceptStage01.Types
const Vec3 = NTuple{3,Float64}
const α = Orbits.ALPHA_3P5MEV

using .L5MHD3D.L5Alpha: boris_add_scaled, boris_cross, boris_dot, boris_scaled

include("particles_soa.jl")
include("coulomb_collisions.jl")
include("hybrid_integrator.jl")
include("hybrid_adjoint.jl")
include("experiments_hybrid.jl")
include("bridge_hybrid.jl")

end
