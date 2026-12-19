"""Enumerate physical meridional-knot edits of R3 revolved surface designs.

The displacement is expressed as a fraction of the source's actual extent;
this does not change numerical mesh connectivity or quadrature. Invalid
profiles are excluded by the existing R3 design constructor.
"""
function semantic_revolved_geometry_matches(compilation::SemanticCompilation)
    positions=semantic_g2_editable_positions(compilation)
    result=NamedTuple[]
    for source in compilation.model.surface_sources
        source.design isa RevolvedSurfaceDesign || continue
        any(p->p.source_id==source.id,positions) || continue
        d=source.design
        extent=max(maximum(d.profile_rz[1,:])-minimum(d.profile_rz[1,:]),
                   maximum(d.profile_rz[2,:])-minimum(d.profile_rz[2,:]))
        isfinite(extent) && extent>0 || continue
        delta=0.02*extent
        for knot in axes(d.profile_rz,2), axis in 1:2, sign in (-1,1)
            profile=copy(d.profile_rz);profile[axis,knot]+=sign*delta
            try
                RevolvedSurfaceDesign(profile,d.closed,d.potential_basis;center=d.center,wire_radius=d.wire_radius)
                push!(result,(layer="G2",rule="reshape_revolved_physical_profile",source_id=source.id,
                    knot=knot,axis=axis,displacement=sign*delta))
            catch err
                err isa Union{ArgumentError,DimensionMismatch} || rethrow()
            end
        end
    end
    result
end

"""Construct an R3 physical surface source for a previously matched edit."""
function semantic_reshape_revolved(compilation::SemanticCompilation,match)
    any(m->m==match,semantic_revolved_geometry_matches(compilation)) ||
        throw(ArgumentError("surface geometry edit is stale or invalid"))
    source=only(filter(s->s.id==match.source_id,compilation.model.surface_sources))
    d=source.design::RevolvedSurfaceDesign
    profile=copy(d.profile_rz);profile[match.axis,match.knot]+=match.displacement
    design=RevolvedSurfaceDesign(profile,d.closed,d.potential_basis;center=d.center,wire_radius=d.wire_radius)
    SemanticSurfaceSource(source.id,design,copy(source.current_states),copy(source.region_bounds_m),
        copy(source.region_names),copy(source.interfaces_x_m),source.initial_magnetic_energy_store)
end

"""Compensate a physical profile edit to preserve constructed magnetic inventory.

Initial current states and all other inventories remain unchanged. The same
R3 source response and declared discretization are used to find a second
physical knot displacement; the resulting model must still be reassembled and
fully solved. Failure to bracket a direction is a bounded generation failure.
"""
function semantic_reshape_revolved_isoenergy(compilation::SemanticCompilation,match;
                                            max_brackets::Int=8, relative_target::Float64=1e-4)
    primary=semantic_reshape_revolved(compilation,match)
    original=only(filter(s->s.id==match.source_id,compilation.model.surface_sources))
    isempty(original.initial_magnetic_energy_store) && throw(ArgumentError("source has no constructed magnetic inventory"))
    meta=compilation.source_map["g2_surface"];disc=meta["discretization"]
    mesh=simplex_geometry(Matrix{Float64}(meta["mesh_coordinates_m"]),Matrix{Int}(meta["mesh_cells"]))
    currents=Float64[compilation.model.stores[id].initial_value * unit_conversion_factor(
        compilation.model.stores[id].type.physical.unit,parse_si_unit("A")) for id in original.current_states]
    target=Float64(meta["initial_magnetic_energy_J"])
    isfinite(target) && target>0 && max_brackets>0 && 0<relative_target<=1e-3 ||
        throw(ArgumentError("invalid iso-inventory target or bounded search settings"))
    design=original.design::RevolvedSurfaceDesign
    function energy(profile)
        d=RevolvedSurfaceDesign(profile,design.closed,design.potential_basis;center=design.center,wire_radius=design.wire_radius)
        response=surface_source_response(d,mesh;meridian_subdivisions=Int(disc["meridian_subdivisions"]),
            azimuth_segments=Int(disc["azimuth_segments"]))
        0.5*dot(currents,response.inductance_H*currents)
    end
    extent=max(maximum(design.profile_rz[1,:])-minimum(design.profile_rz[1,:]),
               maximum(design.profile_rz[2,:])-minimum(design.profile_rz[2,:]))
    alternatives=unique([(m.axis,m.knot) for m in semantic_revolved_geometry_matches(compilation)
        if m.source_id==match.source_id && (m.axis,m.knot)!=(match.axis,match.knot)])
    brackets=Dict{String,Any}[]
    for (axis,knot) in Iterators.take(alternatives,max_brackets)
        lo,hi=-0.08*extent,0.08*extent
        function residual(delta)
            profile=copy(primary.design.profile_rz);profile[axis,knot]+=delta
            try
                energy(profile)-target
            catch err
                err isa Union{ArgumentError,DimensionMismatch} || rethrow()
                nothing
            end
        end
        flo,fhi=residual(lo),residual(hi)
        valid=flo!==nothing && fhi!==nothing && flo*fhi<=0
        push!(brackets,Dict("axis"=>axis,"knot"=>knot,"bracket_valid"=>valid))
        valid || continue
        for _ in 1:24
            mid=(lo+hi)/2;fm=residual(mid);fm===nothing && break
            if abs(fm)<=relative_target*target
                profile=copy(primary.design.profile_rz);profile[axis,knot]+=mid
                d=RevolvedSurfaceDesign(profile,design.closed,design.potential_basis;
                    center=design.center,wire_radius=design.wire_radius)
                source=SemanticSurfaceSource(original.id,d,copy(original.current_states),copy(original.region_bounds_m),
                    copy(original.region_names),copy(original.interfaces_x_m),original.initial_magnetic_energy_store)
                return source,Dict{String,Any}("method"=>"bounded_iso_magnetic_inventory",
                    "primary_axis"=>match.axis,"primary_knot"=>match.knot,"primary_displacement_m"=>match.displacement,
                    "compensating_axis"=>axis,"compensating_knot"=>knot,"compensating_displacement_m"=>mid,
                    "parent_initial_energy_J"=>target,"trial_initial_energy_J"=>target+fm,
                    "relative_difference"=>abs(fm)/target,"brackets"=>brackets,
                    "source_discretization"=>deepcopy(disc),
                    "scope"=>"equal inventory only within the declared source discretization; convergence and physical model error remain unknown")
            end
            if signbit(fm)==signbit(flo);lo=mid;flo=fm else hi=mid;fhi=fm end
        end
    end
    throw(ArgumentError("no bounded iso-inventory profile direction found"))
end
