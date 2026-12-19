"""An arbitrary collection of physical source surfaces coupled by one Green kernel.

Each component contributes its own potential modes. The current ordering is
component order, then mode order. All components currently share the same
finite core radius; otherwise a mixed-core interaction model is required and
construction rejects the input rather than omitting mutual energy.
"""
struct CompositeSurfaceDesign <: AbstractSurfaceDesign
    components::Vector{AbstractSurfaceDesign}
    wire_radius::Float64
end
function CompositeSurfaceDesign(components::AbstractVector{<:AbstractSurfaceDesign};wire_radius::Real)
    !isempty(components) || throw(ArgumentError("a composite source requires at least one surface"))
    all(d->!(d isa CompositeSurfaceDesign),components) || throw(ArgumentError("nested composite surfaces are not supported; declare a flat component array"))
    a=Float64(wire_radius);isfinite(a) && a>0 || throw(ArgumentError("composite core radius must be positive"))
    all(d->d.wire_radius==a,components) || throw(ArgumentError("mixed source core radii require an explicit mutual model"))
    CompositeSurfaceDesign(AbstractSurfaceDesign[components...],a)
end
surface_mode_count(d::RevolvedSurfaceDesign)=size(d.potential_basis,2)
surface_mode_count(d::ExtrudedSurfaceDesign)=size(d.potential_basis,2)
surface_mode_count(d::CompositeSurfaceDesign)=sum(surface_mode_count(x) for x in d.components)
function surface_source_rings(d::CompositeSurfaceDesign;meridian_subdivisions::Integer,azimuth_segments::Integer)
    total=surface_mode_count(d);offset=0;out=NamedTuple[]
    for (component_index,component) in enumerate(d.components)
        count=surface_mode_count(component)
        for ring in surface_source_rings(component;meridian_subdivisions,azimuth_segments)
            weights=zeros(total);weights[offset+1:offset+count].=ring.weights
            push!(out,(segments=ring.segments,weights=weights,profile_edge=ring.profile_edge,component_index=component_index))
        end
        offset+=count
    end
    out
end
function surface_design_from_declaration(::Val{:composite},physical)
    entries=get(physical,"components",nothing)
    entries isa AbstractVector && !isempty(entries) || throw(ArgumentError("composite source requires an array of surfaces"))
    components=AbstractSurfaceDesign[]
    for entry in entries
        entry isa AbstractDict && haskey(entry,"kind") || throw(ArgumentError("each composite component requires a physical surface kind"))
        push!(components,surface_design_from_declaration(Val(Symbol(entry["kind"])),entry))
    end
    CompositeSurfaceDesign(components;wire_radius=Float64(physical["wire_radius_m"]))
end
