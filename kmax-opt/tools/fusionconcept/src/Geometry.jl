# Simplex meshes, surface designs, and geometric integration.
module Geometry

using LinearAlgebra

include("law_geometry.jl")
include("law_shell_geometry.jl")
include("law_curve_coil.jl")
include("law_g2_revolved.jl")
include("law_g2_extruded.jl")
include("law_g2_composite.jl")
include("law_g2_box_regions.jl")
include("law_g2_semantic_source.jl")

end
