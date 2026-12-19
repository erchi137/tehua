"""Mesh-independent source connected to current states and named regions.

This semantic object stores physical inputs only; derived mesh, Green matrices,
quadrature and solved states are deliberately absent.
"""
struct SemanticSurfaceSource
    id::String
    design::AbstractSurfaceDesign
    current_states::Vector{String}
    region_bounds_m::Matrix{Float64}
    region_names::Vector{String}
    interfaces_x_m::Vector{Float64}
    initial_magnetic_energy_store::String
end
