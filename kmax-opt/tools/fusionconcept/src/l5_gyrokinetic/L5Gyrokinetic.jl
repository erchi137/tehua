module L5Gyrokinetic

import FusionConceptStage01
using LinearAlgebra
using Random
using SHA
using SparseArrays
using TOML

include(joinpath(@__DIR__, "..", "l5_hybrid", "L5Hybrid.jl"))
const MHD3D = L5Hybrid.MHD3D
const Coils = L5Hybrid.Orbits
const Vec3 = NTuple{3,Float64}

include("flux_tube_geometry.jl")
include("neoclassical_3d.jl")
include("energy_flux_spectrum.jl")
include("gyrokinetic_fluxtube.jl")
include("linear_diagnostics.jl")
include("experiments_gk.jl")
include("bridge_gk.jl")

end
