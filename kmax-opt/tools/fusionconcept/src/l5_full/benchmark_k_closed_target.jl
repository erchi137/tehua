"""Install double-sided limiter bays in the toroidal gap outside the declared core."""
function benchmark_k_closed_target_bays(assembly,bays;armor_material="armour",backing_material="steel")
    N=Neutronics
    geometry=assembly.geometry
    N.transport_geometry_digest(geometry)==assembly.geometry_sha256 && !isempty(bays) ||
        throw(ArgumentError("toroidal target bays require the candidate transport geometry"))
    wall=geometry.solids[assembly.first_wall_boundary]
    core=geometry.solids[assembly.plasma_boundary]
    solids=copy(geometry.solids);regions=copy(geometry.regions);roles=copy(assembly.region_roles)
    boundaries=sort!(unique([s for r in regions for s in (r.outer,r.excluded...)]))
    edges=ntuple(_->Float64[],3)
    target_patches=NamedTuple[];backings=NamedTuple[];envelopes=NamedTuple[]
    for bay in bays
        i=bay.axis;lo=bay.lower_m;hi=bay.upper_m
        i in 1:3 && length(lo)==length(hi)==3 && all(isfinite,(lo...,hi...,bay.armor_m)) &&
            all(lo .< hi) && 0<2bay.armor_m<hi[i]-lo[i] || throw(ArgumentError("invalid toroidal target bay dimensions"))
        box=(;lo,hi)
        centre=N.mul3(N.add3(lo,hi),.5)
        N.contains_point(wall,centre) && !any(t->coolant_triangle_overlap(box,t),wall.triangles) ||
            throw(DomainError(bay.name,"toroidal target must fit inside the first wall"))
        !N.contains_point(core,centre) && !any(t->coolant_triangle_overlap(box,t),core.triangles) ||
            throw(DomainError(bay.name,"toroidal target enters the declared emitting core"))
        any(q->coolant_boxes_overlap(box,q),envelopes) && throw(DomainError(bay.name,"toroidal target bays touch or overlap"))
        # A bay inside an entire excluded cavity does not intersect its host material.
        N.material_region(geometry,centre)==0 || throw(DomainError(bay.name,"toroidal target is not centred in the vacuum gap"))
        any(coolant_triangle_overlap(box,t) for s in boundaries for t in geometry.solids[s].triangles) &&
            throw(DomainError(bay.name,"toroidal target touches another transport solid"))
        push!(envelopes,(;box...,axis=i,bay.name))
        left=lo[i]+bay.armor_m;right=hi[i]-bay.armor_m
        transverse=filter(!=(i),(1,2,3))
        face_lower=Tuple(lo[a] for a in transverse);face_upper=Tuple(hi[a] for a in transverse)
        for (suffix,material,u,v,normal) in ((" armor minus",armor_material,lo[i],left,-1),
                (" backing",backing_material,left,right,0),(" armor plus",armor_material,right,hi[i],1))
            lower=Base.setindex(Tuple(lo),u,i);upper=Base.setindex(Tuple(hi),v,i)
            push!(solids,N.box_solid(lower,upper))
            push!(regions,N.MaterialRegion3(bay.name*suffix,material,length(solids),Int[]));push!(roles,:target)
            if normal==0
                push!(backings,(;bay.name,host_region=length(regions),lower_m=lower,upper_m=upper))
            else
                push!(target_patches,(;axis=i,normal,plane_m=normal<0 ? u : v,region=length(regions),
                    lower_m=face_lower,upper_m=face_upper))
            end
        end
        for a in 1:3
            append!(edges[a],(lo[a],hi[a]))
        end
        append!(edges[i],(left,right))
    end
    transport=N.TransportGeometry3(solids,regions;world=geometry.world)
    area_m2=sum(prod(p.upper_m.-p.lower_m) for p in target_patches)
    closed_target=(;area_m2,bay_count=length(bays),envelopes)
    result=merge(assembly,(;geometry=transport,geometry_sha256=N.transport_geometry_digest(transport),region_roles=roles,closed_target))
    (;assembly=result,base_geometry_sha256=assembly.geometry_sha256,target_patches,backings,
        required_edges=map(x->sort!(unique!(x)),edges),area_m2)
end

"""Build paired outboard limiter bays on either side of four diagonal SOL sectors."""
function benchmark_k_sector_limiter_bays(design;minor_radius_bounds_m,launch_minor_radius_m,
    plane_offset_m,half_height_m,half_thickness_m,armor_m)
    g=design.mapping.geometry
    g["metric"]=="toroidal" || throw(ArgumentError("paired limiter bays require a toroidal reactor"))
    inner,outer=minor_radius_bounds_m
    all(isfinite,(inner,outer,launch_minor_radius_m,plane_offset_m,half_height_m,half_thickness_m,armor_m)) &&
        0<inner<launch_minor_radius_m<outer && half_height_m>0 &&
        0<armor_m<half_thickness_m<plane_offset_m || throw(ArgumentError("invalid paired limiter dimensions"))
    R=g["major_radius_m"]
    xcentre=(R+launch_minor_radius_m)/sqrt(2)
    xcentre>plane_offset_m && xcentre+plane_offset_m<R+inner ||
        throw(ArgumentError("limiter planes leave their declared outboard sectors"))
    bays=NamedTuple[]
    for sx in (-1,1),sy in (-1,1),side in (-1,1)
        x=sx*(xcentre+side*plane_offset_m)
        y0=sqrt((R+inner)^2-x^2);y1=sqrt((R+outer)^2-x^2)
        lower_y,upper_y=minmax(sy*y0,sy*y1)
        push!(bays,(;name="sector $sx $sy $side",axis=1,armor_m,
            lower_m=(x-half_thickness_m,lower_y,-half_height_m),upper_m=(x+half_thickness_m,upper_y,half_height_m)))
    end
    benchmark_k_closed_target_bays(design.assembly,bays)
end

function closed_target_blocks(target)
    map(eachindex(target.backings)) do i
        backing_region=target.backings[i].host_region
        regions=(target.target_patches[2i-1].region,backing_region,target.target_patches[2i].region)
        envelope=target.assembly.closed_target.envelopes[i]
        (;regions,backing_region,envelope)
    end
end

function benchmark_k_bind_closed_targets(design,target,target_passages,library;closed_sol,kwargs...)
    design.mapping.geometry["metric"]=="toroidal" || throw(ArgumentError("toroidal targets require a closed reactor"))
    bound=benchmark_k_bind_target_layout(design,target,target_passages,library;target_area_m2=target.area_m2,kwargs...)
    warm_layout=merge(bound.plant.warm_layout,(;closed_target_blocks=closed_target_blocks(target)))
    merge(bound,(;plant=merge(bound.plant,(;warm_layout)),burn=merge(bound.burn,(;closed_sol))))
end

"""Measure paired one-sided SOL paths to the installed limiter on two trace grids."""
function benchmark_k_closed_sol_connections(assembly,field,card)
    N=Neutronics
    seeds=card.launches_m
    core=assembly.geometry.solids[assembly.plasma_boundary]
    !isempty(seeds) && all(p->!N.contains_point(core,p) && N.material_region(assembly.geometry,p)==0,seeds) ||
        throw(ArgumentError("limiter SOL launch points must lie in the physical gap outside the emitting core"))
    coarse=shared_wall_connections(assembly,seeds;field,card.arc_limit_m,card.maximum_step_m,trace_closed_targets=true)
    fine=shared_wall_connections(assembly,seeds;field,card.arc_limit_m,maximum_step_m=card.maximum_step_m/2,trace_closed_targets=true)
    legs(rows)=[leg for row in rows for leg in (row.forward,row.backward)]
    a=legs(coarse);b=legs(fine)
    matched=all(zip(a,b)) do (c,f)
        c.status==f.status==:limiter_target && c.target_bay==f.target_bay
    end
    matched || throw(DomainError([f.status for f in b],"limiter SOL paths did not reach matching physical faces on both grids"))
    lengths=[p.arc_m for p in b]
    error=maximum(abs(c.arc_m-f.arc_m) for (c,f) in zip(a,b))
    (;connection_length_m=sum(lengths)/length(lengths),minimum_connection_m=minimum(lengths),
        maximum_connection_m=maximum(lengths),trace_grid_allowance_m=error,resolved_launches=length(seeds),
        coarse_connections=coarse,fine_connections=fine)
end
