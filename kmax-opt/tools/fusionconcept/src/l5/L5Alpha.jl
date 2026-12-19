module L5Alpha

using LinearAlgebra
using Random
using SHA
using TOML
import FusionConceptStage01

const Vec3 = NTuple{3,Float64}

include("mutual_inductance.jl")
include("geometry.jl")
include("biot_savart_adjoint.jl")
include("winding_loads.jl")
include("dynamics_adjoint.jl")
include("boris.jl")
include("optimizer.jl")
include("bridge.jl")
include("experiments.jl")
include("closed_ensemble.jl")

end
