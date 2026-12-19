module L5EdgeBurn

import FusionConceptStage01
using LinearAlgebra
using Random
using TOML

include(joinpath(@__DIR__, "..", "l5_gyrokinetic", "L5Gyrokinetic.jl"))
const GK = L5Gyrokinetic
const Hybrid = GK.L5Hybrid
const SI = FusionConceptStage01.Types
const Receipts = GK.GK_RECEIPTS
const FuelSpec = GK.MHD3D.M.FuelSpec
const fuel_applicability = GK.MHD3D.M.fuel_applicability
const e_C = SI.SI_ELEMENTARY_CHARGE_C
const keV_J = 1000e_C
const density_unit = 1.0e20

include("multispecies_fp_burn.jl")
include("kinetic_edge_sheath.jl")
include("experiments_edge_burn.jl")
include("bridge_edge_burn.jl")
end
