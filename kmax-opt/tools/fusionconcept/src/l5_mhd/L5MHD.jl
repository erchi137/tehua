module L5MHD

import FusionConceptStage01
using LinearAlgebra
using Random
using SHA
using TOML

const μ₀ = FusionConceptStage01.Types.SI_VACUUM_PERMEABILITY_H_M
const k_B = FusionConceptStage01.Types.SI_BOLTZMANN_J_K
include("fuel_spec.jl")
const m_i = DT_FUEL.effective_mass_kg
const e_charge = FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C

include("grid_ct.jl")
include("equations.jl")
include("integrator.jl")
include("adjoint_revolve.jl")
include("controls.jl")
include("optimizer.jl")
include("experiments.jl")
include("bridge.jl")

end
