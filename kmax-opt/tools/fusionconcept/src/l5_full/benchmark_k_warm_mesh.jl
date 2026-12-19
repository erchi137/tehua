"""Restrict a vertical CSG ray to solids whose transverse bounds meet it."""
function benchmark_k_warm_column_cast(geometry,warm,base_z;isolated=false)
    N=Neutronics
    warm_ids=Set(warm)
    regions=isolated ? Int.(collect(warm)) : collect(eachindex(geometry.regions))
    column=if isolated
        original=geometry.regions[regions]
        selected=unique([geometry.world;[s for r in original for s in (r.outer,r.excluded...)]])
        index=Dict(s=>i for (i,s) in enumerate(selected))
        material=[N.MaterialRegion3(r.name,r.material,index[r.outer],Int[index[j] for j in r.excluded])
            for r in original]
        N.TransportGeometry3(geometry.solids[selected],material;world=index[geometry.world])
    else
        geometry
    end
    function cast(x,y,work=N.RayWorkspace())
        [(;segment.start_m,segment.end_m,region=regions[segment.region])
            for segment in N.ray_segments!(work,column,(x,y,base_z),(0.,0.,1.))
            if segment.region>0 && regions[segment.region] in warm_ids]
    end
    cast
end

"""Place Cartesian receiver centres inside the two thin outer steel layers."""
function benchmark_k_outer_steel_edges(assembly,config,required_edges)
    N=Neutronics
    edges=map(collect,required_edges)
    steel=findall(r->r in (:vessel,:support),assembly.region_roles)
    placement_m=.01
    function fit_ray(origin,direction,axes)
        for s in N.ray_segments(assembly.geometry,origin,direction)
            s.region in steel || continue
            point=N.add3(origin,N.mul3(direction,(s.start_m+s.end_m)/2))
            lower=ntuple(a->floor(point[a]/placement_m)*placement_m,3)
            upper=map(x->x+placement_m,lower)
            corners=Iterators.product(((lower[a],upper[a]) for a in 1:3)...)
            all(p->N.material_region(assembly.geometry,p)==s.region,corners) || continue
            for a in axes,x in (lower[a],upper[a])
                any(y->abs(x-y)<1e-7,edges[a]) || push!(edges[a],x)
            end
        end
    end
    if config["metric"]=="cylindrical"
        for i in 0:7
            sn,cs=sincospi(i/4)
            fit_ray((0.,0.,0.),(cs,sn,0.),(1,2))
            if iseven(i)
                for radius in (.69,1.2),side in (-1.,1.)
                    fit_ray((radius*cs,radius*sn,0.),(0.,0.,side),(3,))
                end
            end
        end
    else
        R=config["major_radius_m"]
        for i in 0:3,j in 0:7
            s,c=sincospi(i/2);z,r=sincospi(j/4)
            fit_ray((R*c,R*s,0.),(r*c,r*s,z),iseven(i) ? (1,3) : (2,3))
        end
    end
    map(sort!,edges)
end

function benchmark_k_warm_grid_edges(geometry,warm,maximum_cell_m,required_edges)
    boxes=[first(geometry.solids[geometry.regions[i].outer].nodes) for i in warm]
    ntuple(3) do a
        lo=minimum(b.lo[a] for b in boxes);hi=maximum(b.hi[a] for b in boxes)
        requested=required_edges[a]
        isempty(requested) && return range(lo,hi;length=ceil(Int,(hi-lo)/maximum_cell_m)+1)
        all(x->isfinite(x) && lo<=x<=hi,requested) ||
            throw(ArgumentError("required thermal interfaces must lie within the warm material grid"))
        knots=sort!(unique([lo;collect(requested);hi]))
        fitted=Float64[lo]
        for (left,right) in zip(knots,knots[2:end])
            segment=range(left,right;length=ceil(Int,(right-left)/maximum_cell_m)+1)
            append!(fitted,segment[2:end])
        end
        fitted
    end
end

function benchmark_k_raster_warm_cells(geometry,warm,bounds;isolated=false,excluded_cells=nothing)
    x,y,z=bounds
    shape=length.(bounds).-1
    tags=zeros(Int,shape)
    audit=zeros(3,length(geometry.regions),shape[1])
    base_z=(first(z)+first(geometry.solids[geometry.world].nodes).lo[3])/2
    widths=ntuple(a->bounds[a] isa AbstractRange ? fill(step(bounds[a]),shape[a]) : diff(bounds[a]),3)
    dx,dy,_=widths
    cast=benchmark_k_warm_column_cast(geometry,warm,base_z;isolated)
    Threads.@threads for i in 1:shape[1]
        work=Neutronics.RayWorkspace()
        for j in 1:shape[2]
            step_area=dx[i]*dy[j]
            for segment in cast(x[i]+dx[i]/2,y[j]+dy[j]/2,work)
                region=segment.region
                lower=base_z+segment.start_m;upper=base_z+segment.end_m
                for k in max(1,searchsortedlast(z,lower)):min(shape[3],searchsortedlast(z,upper))
                    lower<(z[k]+z[k+1])/2<upper && (tags[i,j,k]=region)
                end
            end
            if excluded_cells!==nothing
                for k in 1:shape[3]
                    excluded_cells[i,j,k] && (tags[i,j,k]=0)
                end
            end
            for fraction_x in (.25,.75),fraction_y in (.25,.75)
                for segment in cast(x[i]+fraction_x*dx[i],y[j]+fraction_y*dy[j])
                    region=segment.region
                    lower=base_z+segment.start_m;upper=base_z+segment.end_m
                    audit[1,region,i]+=(upper-lower)*step_area/4
                    for k in max(1,searchsortedlast(z,lower)):min(shape[3],searchsortedlast(z,upper))
                        volume=max(0.,min(z[k+1],upper)-max(z[k],lower))*step_area/4
                        tag=tags[i,j,k]
                        if iszero(tag)
                            audit[2,region,i]+=volume
                        elseif tag!=region
                            audit[3,region,i]+=volume
                        end
                    end
                end
            end
        end
    end
    measured=dropdims(sum(audit;dims=3);dims=3)
    (;tags,measured,widths)
end

# Gauss-Legendre on the physical transverse cell. Vertical CSG
# intersections are integrated exactly along each quadrature ray.
const BODY_CUT_RULE=let n=9
    rule=eigen(SymTridiagonal(zeros(n),[k/sqrt(4k^2-1) for k in 1:n-1]))
    nodes=(rule.values.+1)./2
    nodes[(n+1)÷2]=0.5
    (;nodes,weights=abs2.(rule.vectors[1,:]))
end

function benchmark_k_cut_body!(grid,geometry,warm,tags,bounds,widths,measured,assembly;separated_from=nothing)
    x,y,z=bounds
    base=(first(z)+first(geometry.solids[geometry.world].nodes).lo[3])/2
    cast=benchmark_k_warm_column_cast(geometry,warm,base;isolated=true)
    opposite=separated_from===nothing ? nothing :
        benchmark_k_warm_column_cast(geometry,separated_from,base;isolated=true)
    (;nodes,weights)=BODY_CUT_RULE
    layer=only(t for t in assembly.layer_records if t.layer=="first_wall_m")
    wall=first(geometry.solids[layer.outer].nodes)
    thickness=layer.normal_offset_outer_m-layer.normal_offset_inner_m
    # Composite Gauss panels only in the projected thin-wall span. Keep
    # the centre node and match transverse rules on shared voxel faces.
    rules=ntuple(2) do axis
        map(eachindex(widths[axis])) do i
            l=bounds[axis][i];r=bounds[axis][i+1]
            if r<=wall.lo[axis] || l>=wall.hi[axis]
                return BODY_CUT_RULE
            end
            count=ceil(Int,2maximum(weights)*(r-l)/thickness)
            iseven(count) && (count+=1)
            (;nodes=[(j+u)/count for j in 0:count-1 for u in nodes],weights=repeat(weights,count)./count)
        end
    end
    ids=LinearIndices(tags)
    batches=[Dict{Int,Matrix{Plant.CutColumn}}() for _ in axes(tags,1)]
    Threads.@threads for i in axes(tags,1)
        work=Neutronics.RayWorkspace()
        for j in axes(tags,2)
            dx,dy=widths[1][i],widths[2][j]
            rays=[cast(x[i]+u*dx,y[j]+v*dy,work) for u in rules[1][i].nodes,v in rules[2][j].nodes]
            if opposite!==nothing
                # A shared Cartesian parent is admissible only when the two
                # independently traced CSG intervals have a resolved vacuum gap.
                for J in CartesianIndices(rays)
                    isempty(rays[J]) && continue
                    X=x[i]+rules[1][i].nodes[J[1]]*dx
                    Y=y[j]+rules[2][j].nodes[J[2]]*dy
                    for b in opposite(X,Y,work), a in rays[J]
                        gap=max(a.start_m,b.start_m)-min(a.end_m,b.end_m)
                        gap>32eps(max(1.,abs(a.end_m),abs(b.end_m))) ||
                            throw(DomainError((X,Y,a,b),"inboard and outboard bodies lack a resolved vacuum"))
                    end
                end
            end
            mixed=falses(size(tags,3))
            for ray in rays
                for k in axes(tags,3)
                    r=tags[i,j,k]
                    tol=32eps(max(1.,abs(z[k]),abs(z[k+1])))
                    if iszero(r)
                        mixed[k] |= any(t->min(z[k+1],base+t.end_m)-max(z[k],base+t.start_m)>tol,ray)
                    else
                        mixed[k] |= !any(t->t.region==r && base+t.start_m<=z[k]+tol && base+t.end_m>=z[k+1]-tol,ray)
                    end
                end
            end
            for k in findall(mixed)
                dz=z[k+1]-z[k];tol=32eps(max(1.,abs(z[k]),abs(z[k+1])))
                batches[i][ids[i,j,k]]=map(rays) do ray
                    col=Plant.CutColumn();cursor=0.
                    for t in ray
                        lo=max(0.,base+t.start_m-z[k]);hi=min(dz,base+t.end_m-z[k])
                        hi-lo>tol || continue
                        lo>=cursor-tol || throw(DomainError(t,"overlapping thermal ray materials"))
                        lo>cursor+tol ? push!(col,(cursor,lo,0)) : (lo=cursor)
                        hi>=dz-tol && (hi=dz)
                        push!(col,(lo,hi,t.region));cursor=hi
                    end
                    cursor<dz && push!(col,(cursor,dz,0))
                    col
                end
            end
        end
    end
    cuts=merge(batches...)
    Plant.cut_thermal_cells!(grid,tags,cuts,weights;rules)
    # Re-evaluate the original offset-ray ledger against the actual FV owners.
    mapped=zeros(size(measured))
    for id in grid.cartesian_cells
        haskey(cuts,id) && continue
        mapped[1,tags[id]]+=prod(widths[a][CartesianIndices(tags)[id][a]] for a in 1:3)
    end
    for id in sort!(collect(keys(cuts)))
        i,j,k=Tuple(CartesianIndices(tags)[id])
        for u in (.25,.75),v0 in (.25,.75)
            for t in cast(x[i]+u*widths[1][i],y[j]+v0*widths[2][j])
                dz=min(z[k+1],base+t.end_m)-max(z[k],base+t.start_m)
                dz>0 || continue
                v=dz*widths[1][i]*widths[2][j]/4
                r=t.region
                c=get(grid.material_owner,(id,r),grid.cell_index[id])
                mapped[1,r]+=v
                if iszero(c)
                    mapped[2,r]+=v
                elseif !haskey(grid.material_owner,(id,r)) && tags[grid.cartesian_cells[c]]!=r
                    mapped[3,r]+=v
                end
            end
        end
    end
    all(isapprox.(mapped[1,:],measured[1,:];rtol=1e-10,atol=1e-13)) ||
        throw(DomainError(mapped[1,:]-measured[1,:],"cut-volume audit missed CSG intervals"))
    mapped
end

"""Rasterize the accepted transport geometry onto a candidate thermal grid.

Cartesian cell ownership is defined by centre membership. An offset ray rule
independently estimates missed warm volume and volume assigned to a different
material. It integrates the exact CSG chords in z, with quadrature in x and y.
This test locates thin layers and apertures that the staircase cannot resolve.
"""
function benchmark_k_warm_mesh(assembly;maximum_cell_m,required_edges=((),(),()),
    axial_refinement_planes=(),axial_refinement_reach_m=nothing)
    N=Neutronics
    isfinite(maximum_cell_m) && maximum_cell_m>0 || throw(ArgumentError("positive thermal spacing required"))
    geometry=assembly.geometry
    N.transport_geometry_digest(geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("thermal mesh and irradiation geometry differ"))
    warm=setdiff(eachindex(geometry.regions),assembly.winding_regions)
    benchmark_k_mesh_regions(assembly,warm;maximum_cell_m,required_edges,axial_refinement_planes,axial_refinement_reach_m)
end

function benchmark_k_mesh_regions(assembly,warm;maximum_cell_m,required_edges,
    axial_refinement_planes=(),axial_refinement_reach_m=nothing,isolated=false,bounds_choice=nothing,excluded_cells=nothing,cut_body=false,separated_from=nothing)
    geometry=assembly.geometry
    bounds=bounds_choice===nothing ? benchmark_k_warm_grid_edges(geometry,warm,maximum_cell_m,required_edges) : bounds_choice
    if axial_refinement_reach_m!==nothing && !isempty(axial_refinement_planes)
        isfinite(axial_refinement_reach_m) && axial_refinement_reach_m>0 ||
            throw(ArgumentError("positive axial endpoint refinement reach required"))
        z=bounds[3]
        additions=Float64[]
        for plane in axial_refinement_planes
            i=searchsortedfirst(z,plane)
            1<i<length(z) && z[i]==plane || throw(ArgumentError("expected an interior axial interface"))
            push!(additions,plane-min(plane-z[i-1],axial_refinement_reach_m)/2)
            push!(additions,plane+min(z[i+1]-plane,axial_refinement_reach_m)/2)
        end
        bounds=(bounds[1],bounds[2],sort!(unique!([z;additions])))
    end
    (;tags,measured,widths)=benchmark_k_raster_warm_cells(geometry,warm,bounds;isolated,excluded_cells)
    grid=Plant.thermal_grid(bounds...;active=tags.>0)
    original=measured
    if cut_body
        measured=benchmark_k_cut_body!(grid,geometry,warm,tags,bounds,widths,original,assembly;separated_from)
    end
    cell_regions=tags[grid.cartesian_cells]
    for ((id,r),c) in grid.material_owner
        cell_regions[c]=r
    end
    for ((id,r),cells) in grid.components
        cell_regions[cells].=r
    end
    raster_counts=zeros(Int,length(geometry.regions))
    raster_volumes=zeros(length(geometry.regions))
    for (region,volume) in zip(cell_regions,grid.volumes_m3)
        raster_counts[region]+=1
        raster_volumes[region]+=volume
    end
    regions=map(warm) do i
        reference=if cut_body && assembly.region_roles[i]==:first_wall
            bore=first(geometry.solids[only(assembly.port_indices)].nodes)
            plasma=first(geometry.solids[assembly.plasma_boundary].nodes)
            wall=coaxial_port_wall_volume(assembly,plasma.hi[1],bore.hi[1])
            (;analytic_volume_m3=wall.remaining_m3,bore_removed_m3=wall.removed_m3,
                analytic_relative_defect=abs(raster_volumes[i]/wall.remaining_m3-1))
        else
            (;)
        end
        (;name=geometry.regions[i].name,role=string(assembly.region_roles[i]),reference...,
            centre_unmapped_m3=original[2,i],centre_wrong_material_m3=original[3,i],
            thermal_cells=raster_counts[i],raster_volume_m3=raster_volumes[i],
            sampled_warm_volume_m3=measured[1,i],unmapped_warm_volume_m3=measured[2,i],
            different_material_volume_m3=measured[3,i])
    end
    (;grid,cell_regions,regions,spacing_m=maximum.(widths),cold_regions=copy(assembly.winding_regions),
        geometry_sha256=assembly.geometry_sha256)
end

function benchmark_k_local_duct_edges(passages)
    edges=ntuple(_->Float64[],3)
    for p in passages,a in 1:3
        append!(edges[a],range(p.lower_m[a],p.upper_m[a];length=a==p.axis ? 2 : 3))
    end
    edges
end

function benchmark_k_exact_target_mesh(assembly,group;maximum_cell_m,required_edges)
    N=Neutronics;geometry=assembly.geometry
    ids=group.regions
    backing=get(group,:backing_region,ids[2])
    duct_regions=[p.region for p in group.ducts]
    structural=setdiff(ids,duct_regions)
    duct_solids=Set(p.solid for p in group.ducts)
    backing in structural && Set(geometry.regions[backing].excluded)==duct_solids &&
        all(r->r==backing || isempty(geometry.regions[r].excluded),structural) &&
        all(p->p.host_region==backing && p.region in ids &&
            isempty(geometry.regions[p.region].excluded) && geometry.regions[p.region].outer==p.solid,group.ducts) ||
        throw(ArgumentError("the local target requires rectangular armor, backing and enclosed coolant ducts"))
    edges=benchmark_k_warm_grid_edges(geometry,ids,maximum_cell_m,required_edges)
    tags=zeros(Int,length.(edges).-1)
    function assign_box(region,prior)
        solid=geometry.solids[geometry.regions[region].outer]
        box=first(solid.nodes)
        scale=maximum(abs,(box.lo...,box.hi...,1.))
        tol=32eps(scale)
        corner(x)=all(a->min(abs(x[a]-box.lo[a]),abs(x[a]-box.hi[a]))<=tol,1:3)
        volume=prod(box.hi.-box.lo)
        length(solid.triangles)==12 && isapprox(solid.volume_m3,volume;rtol=1e-9,atol=128eps(scale^3)) &&
            all(t->corner(t.a) && corner(N.add3(t.a,t.u)) && corner(N.add3(t.a,t.v)),solid.triangles) ||
            throw(DomainError(region,"exact target stamping requires a physical Cartesian box"))
        span=ntuple(3) do a
            e=edges[a]
            lo=searchsortedfirst(e,box.lo[a]);hi=searchsortedfirst(e,box.hi[a])
            lo<hi<=length(e) && e[lo]==box.lo[a] && e[hi]==box.hi[a] ||
                throw(ArgumentError("every rectangular target face must appear on its local grid"))
            lo:hi-1
        end
        cells=view(tags,span...)
        all(==(prior),cells) || throw(DomainError(region,"target material contacts a foreign control volume"))
        cells.=region
        volume
    end
    physical=Dict(r=>assign_box(r,0) for r in structural)
    for p in group.ducts
        volume=assign_box(p.region,p.host_region)
        physical[p.region]=volume
        physical[p.host_region]-=volume
    end
    grid=Plant.thermal_grid(edges...;active=tags.>0)
    cell_regions=tags[grid.cartesian_cells]
    counts=Dict(r=>0 for r in ids);volumes=Dict(r=>0. for r in ids)
    for (region,volume) in zip(cell_regions,grid.volumes_m3)
        counts[region]+=1
        volumes[region]+=volume
    end
    regions=map(ids) do r
        isapprox(volumes[r],physical[r];rtol=1e-9) || throw(DomainError(r,"target raster volume differs from its CSG box"))
        (;name=geometry.regions[r].name,role=string(assembly.region_roles[r]),thermal_cells=counts[r],
            raster_volume_m3=volumes[r],sampled_warm_volume_m3=physical[r],unmapped_warm_volume_m3=0.,different_material_volume_m3=0.)
    end
    (;grid,cell_regions,regions,spacing_m=maximum.(diff.(grid.edges_m)),geometry_sha256=assembly.geometry_sha256)
end

"""Plan body grid dimensions without allocating any thermal cells or finite-element matrices."""
function benchmark_k_open_partition_plan(assembly,card,mapping;maximum_cell_m)
    N=Neutronics
    geometry=assembly.geometry
    N.transport_geometry_digest(geometry)==assembly.geometry_sha256 || throw(ArgumentError("partition geometry differs"))
    passages=card.layout.passages
    blocks=card.axial_target_blocks
    target_groups=map(blocks) do block
        ducts=filter(p->p.host_region==block.backing_region,passages)
        r=[block.armor_region,block.backing_region,getproperty.(ducts,:region)...]
        (;regions=r,ducts)
    end
    target_regions=reduce(vcat,getproperty.(target_groups,:regions))
    allunique(target_regions) || throw(ArgumentError("a target region was assigned to more than one thermal part"))
    body_regions=setdiff(eachindex(geometry.regions),assembly.winding_regions,target_regions)
    body_passages=filter(p->p.region in body_regions,passages)
    compact=get(card,:compact_open_body,false)
    # Cut cells carry the steel even when no sample box fits. Keep the
    # vessel/support tangencies for structural coverage, without projecting
    # artificial sample-box faces across the entire reactor.
    body_edges=ntuple(a->unique(Float64[x for p in body_passages for x in (p.lower_m[a],p.upper_m[a])]),3)
    for layer in assembly.layer_records
        layer.layer in ("vessel_and_gap_m","support_m") || continue
        for a in 1:2,id in (layer.inner,layer.outer)
            box=first(geometry.solids[id].nodes)
            append!(body_edges[a],(box.lo[a],box.hi[a]))
        end
    end
    for patches in values(card.wall_power_patches),patch in patches
        push!(body_edges[patch.axis],patch.plane_m)
    end
    # Resolve the liner on its own physical scale. A reactor-scale maximum
    # cell length can skip the entire liner in an interior Cartesian column.
    # Keep the axial end faces on exact geometric planes.
    liner=only(r for r in assembly.layer_records if r.layer=="first_wall_m" && r.region in body_regions)
    inner=first(geometry.solids[liner.inner].nodes)
    outer=first(geometry.solids[liner.outer].nodes)
    thickness=liner.normal_offset_outer_m-liner.normal_offset_inner_m
    thickness>0 || throw(ArgumentError("positive first-wall thickness required"))
    # Cut subcolumns carry the thin liner locally. Extending
    # every thin-wall sample plane through the remote bulk would create
    # redundant structural nodes and a dense direct-factor front.
    # Each axial target has its own Cartesian mesh with exact armor,
    # backing and duct bounding planes in benchmark_k_local_target_mesh.
    for a in 1:2
        # Pin all inner and outer tangencies, including the axial bore.
        # Build each interval separately to avoid slivers near an interface.
        aperture=first(geometry.solids[only(assembly.port_indices)].nodes)
        planes=sort!(unique([outer.lo[a],inner.lo[a],aperture.lo[a],aperture.hi[a],inner.hi[a],outer.hi[a]]))
        # The full set of duct and wall knots is subdivided only once by
        # benchmark_k_warm_grid_edges, avoiding near-coincident grids.
        append!(body_edges[a],planes)
    end
    for layer in assembly.layer_records
        layer.region in body_regions || continue
        for id in (layer.outer,layer.inner)
            id>0 || continue
            box=first(geometry.solids[id].nodes)
            for z in (box.lo[3],box.hi[3])
                any(t->isapprox(t,z;atol=32eps(max(1.,abs(z))),rtol=0.),body_edges[3]) || push!(body_edges[3],z)
            end
        end
    end
    bore_id=only(assembly.port_indices)
    bore=geometry.solids[bore_id]
    boxes=[first(geometry.solids[geometry.regions[r].outer].nodes) for r in body_regions]
    bounds=ntuple(a->(minimum(b.lo[a] for b in boxes),maximum(b.hi[a] for b in boxes)),3)
    target_envelopes=NamedTuple[]
    for group in target_groups
        solids=[geometry.solids[geometry.regions[r].outer] for r in group.regions]
        envelope=(;lo=ntuple(a->minimum(first(s.nodes).lo[a] for s in solids),3),
            hi=ntuple(a->maximum(first(s.nodes).hi[a] for s in solids),3))
        pad=1e-5
        collar=(;lo=envelope.lo.-pad,hi=envelope.hi.+pad)
        corners=Iterators.product(((collar.lo[a],collar.hi[a]) for a in 1:3)...)
        all(x->N.contains_point(bore,x),corners) || throw(DomainError(envelope,"target thermal block has no positive bore clearance"))
        any(box->coolant_boxes_overlap(collar,box),target_envelopes) &&
            throw(DomainError(envelope,"separate target thermal blocks do not have a physical gap"))
        for r in body_regions
            region=geometry.regions[r]
            bore_id in region.excluded && continue
            shell=geometry.solids[region.outer]
            if coolant_boxes_overlap(collar,first(shell.nodes))
                (N.contains_point(shell,(collar.lo.+collar.hi)./2) ||
                    any(t->coolant_triangle_overlap(collar,t),shell.triangles)) &&
                    throw(DomainError(r,"target thermal block touches a non-bore body region"))
            end
        end
        push!(target_envelopes,collar)
        # The collar is strictly inside the empty bore. Its faces belong
        # only to the independent target mesh, not to the global body.
    end
    body_bounds=benchmark_k_warm_grid_edges(geometry,body_regions,maximum_cell_m,body_edges)
    if compact
        # A free-standing outer jacket cannot borrow inboard nodes through
        # the gap. Resolve its radial build along each curved direction.
        jacket=filter(r->r.region>0 && r.layer in ("vessel_and_gap_m","support_m"),assembly.layer_records)
        build=maximum(r->r.normal_offset_outer_m,jacket)-minimum(r->r.normal_offset_inner_m,jacket)
        pitch=build
        barrel=mapping.geometry["length_m"]/2
        pitch>0 || throw(ArgumentError("missing outer jacket thickness"))
        body_bounds=ntuple(3) do a
            # Apply both pitch limits to each physical interval once.
            # Subdividing an already rounded grid can add spurious rim
            # planes at higher fidelity and exceed the Cartesian budget.
            b=sort!(unique([first(body_bounds[a]);body_edges[a];last(body_bounds[a])]))
            out=[first(b)]
            for (lo,hi) in zip(b,b[2:end])
                cap=a==3 && max(abs(lo),abs(hi))<=barrel ? maximum_cell_m : min(maximum_cell_m,pitch)
                n=ceil(Int,(hi-lo)/cap)
                append!(out,range(lo,hi;length=n+1)[2:end])
            end
            out
        end
    end
    body_shape=length.(body_bounds).-1
    if compact
        prod(body_shape)<=300_000 || throw(DomainError(body_shape,"compact reactor body exceeds 300,000 Cartesian cells"))
        gap=only(r for r in assembly.layer_records if r.layer=="vessel_and_gap_m" && r.region==0)
        vessel=only(r for r in assembly.layer_records if r.layer=="vessel_and_gap_m" && r.region>0)
        shield=only(r for r in assembly.layer_records if r.layer=="shield_m" && r.region>0)
        gap.inner==shield.outer && gap.outer==vessel.inner && gap.normal_offset_outer_m>gap.normal_offset_inner_m ||
            throw(ArgumentError("independent body regions require the explicit shield-to-vessel vacuum"))
        outer=[r for r in body_regions if assembly.region_roles[r] in (:vessel,:support)]
        append!(outer,[p.region for p in body_passages if p.host_region in outer])
        body_groups=[setdiff(body_regions,outer),outer]
    else
        body_groups=[body_regions]
    end
    (;body_groups,body_shape,body_bounds,body_edges,target_groups,target_envelopes,compact)
end

function benchmark_k_grid_collar_span(bounds,collar)
    ntuple(3) do a
        edges=bounds[a]
        lo=clamp(searchsortedlast(edges,collar.lo[a]),1,length(edges))
        hi=clamp(searchsortedfirst(edges,collar.hi[a])-1,0,length(edges)-1)
        lo:hi
    end
end

function benchmark_k_local_target_mesh(assembly,group;maximum_cell_m,target_endcap_cells,target_rib_cells)
    edges=benchmark_k_local_duct_edges(group.ducts)
    geometry=assembly.geometry
    for r in setdiff(group.regions,[p.region for p in group.ducts])
        box=first(geometry.solids[geometry.regions[r].outer].nodes)
        for a in 1:3
            append!(edges[a],(box.lo[a],box.hi[a]))
        end
    end
    target_endcap_cells===nothing || benchmark_k_refine_target_ducts!(edges,assembly,group.ducts,target_endcap_cells)
    target_rib_cells===nothing || benchmark_k_refine_target_ducts!(edges,assembly,group.ducts,target_rib_cells;transverse=true)
    benchmark_k_exact_target_mesh(assembly,group;maximum_cell_m,required_edges=edges)
end

function benchmark_k_local_target_meshes(assembly,groups;
        maximum_cell_m,target_endcap_cells,target_rib_cells,threaded=true)
    Plant.independent_plant_map(groups;threaded) do group
        benchmark_k_local_target_mesh(assembly,group;maximum_cell_m,target_endcap_cells,target_rib_cells)
    end
end

function benchmark_k_partitioned_warm_result(assembly,body,targets,body_shape)
    parts=[body;targets]
    grid=Plant.PartitionedThermalGrid(Plant.ThermalGrid[p.grid for p in parts])
    (;grid,parts,cell_regions=reduce(vcat,getproperty.(parts,:cell_regions)),
        regions=reduce(vcat,getproperty.(parts,:regions)),spacing_m=ntuple(a->maximum(p.spacing_m[a] for p in parts),3),
        body_part_count=length(body),body_shape,geometry_sha256=assembly.geometry_sha256)
end

"""Place fine passage/grid planes only in their own physically separated axial target bays."""
function benchmark_k_partition_open_warm(assembly,card,mapping;
        maximum_cell_m,target_endcap_cells,target_rib_cells,threaded=true)
    plan=benchmark_k_open_partition_plan(assembly,card,mapping;maximum_cell_m)
    excluded_cells=falses(plan.body_shape)
    for collar in plan.target_envelopes
        # A Cartesian cell can intersect both the bore and the liner.
        # Only exclude cells whose centres lie within the verified collar.
        for I in CartesianIndices(benchmark_k_grid_collar_span(plan.body_bounds,collar))
            excluded_cells[I] |= all(1:3) do a
                e=plan.body_bounds[a]
                collar.lo[a]<=(e[I[a]]+e[I[a]+1])/2<=collar.hi[a]
            end
        end
    end
    body=[benchmark_k_mesh_regions(assembly,group;maximum_cell_m,required_edges=plan.body_edges,
        bounds_choice=plan.body_bounds,isolated=true,excluded_cells,cut_body=true,
        separated_from=i==1 && length(plan.body_groups)==2 ? last(plan.body_groups) : nothing)
        for (i,group) in enumerate(plan.body_groups)]
    if length(body)==2
        # The parts have independent FV unknowns and no cross-part faces.
        isdisjoint(plan.body_groups...) || throw(ArgumentError("shared body region"))
        occupied=zeros(plan.body_shape)
        for part in body, (j,id) in enumerate(part.grid.cartesian_cells)
            occupied[id]+=part.grid.volumes_m3[j]
        end
        widths=diff.(plan.body_bounds)
        for I in CartesianIndices(occupied)
            full=prod(a->widths[a][I[a]],1:3)
            occupied[I]<=full*(1+1e-12) ||
                throw(DomainError((I,occupied[I],full),"body cut volumes exceed parent voxel"))
        end
    end
    for part in body,collar in plan.target_envelopes
        span=benchmark_k_grid_collar_span(plan.body_bounds,collar)
        any(I->excluded_cells[I] && !iszero(part.grid.cell_index[I]),CartesianIndices(span)) &&
            throw(DomainError(collar,"reactor-scale thermal cells intrude into an isolated target collar"))
    end
    targets=benchmark_k_local_target_meshes(assembly,plan.target_groups;
        maximum_cell_m,target_endcap_cells,target_rib_cells,threaded)
    benchmark_k_partitioned_warm_result(assembly,body,targets,plan.body_shape)
end

"""Keep the isolated toroidal limiters' rectangular duct cuts on their local grids."""
function benchmark_k_partition_closed_warm(assembly,card,mapping;
        maximum_cell_m,target_endcap_cells,target_rib_cells,threaded=true)
    geometry=assembly.geometry
    Neutronics.transport_geometry_digest(geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("closed thermal partition geometry differs"))
    passages=card.layout.passages
    blocks=card.closed_target_blocks
    groups=map(blocks) do block
        ducts=filter(p->p.host_region==block.backing_region,passages)
        regions=[block.regions...;[p.region for p in ducts]]
        (;regions,ducts,block.backing_region)
    end
    target_regions=reduce(vcat,getproperty.(groups,:regions))
    allunique(target_regions) || throw(ArgumentError("closed target regions cannot be shared between thermal parts"))
    body_regions=setdiff(eachindex(geometry.regions),assembly.winding_regions,target_regions)
    body_passages=filter(p->p.region in body_regions,passages)
    body_edges=benchmark_k_outer_steel_edges(assembly,mapping.geometry,benchmark_k_local_duct_edges(body_passages))
    for patches in values(card.wall_power_patches),patch in patches
        push!(body_edges[patch.axis],patch.plane_m)
    end
    # The limiter construction already checked positive clearance from the body CSG.
    # Only the outer envelope planes are needed to keep the body raster out of each limiter.
    boxes=[first(geometry.solids[geometry.regions[r].outer].nodes) for r in body_regions]
    bounds=ntuple(a->(minimum(b.lo[a] for b in boxes),maximum(b.hi[a] for b in boxes)),3)
    for block in blocks,a in 1:3
        for plane in (block.envelope.lo[a],block.envelope.hi[a])
            bounds[a][1]<plane<bounds[a][2] && push!(body_edges[a],plane)
        end
    end
    body=benchmark_k_mesh_regions(assembly,body_regions;maximum_cell_m,required_edges=body_edges,isolated=true)
    for block in blocks
        span=benchmark_k_grid_collar_span(body.grid.edges_m,block.envelope)
        any(!iszero,view(body.grid.cell_index,span...)) &&
            throw(DomainError(block.envelope,"closed body raster overlaps an isolated limiter"))
    end
    targets=benchmark_k_local_target_meshes(assembly,groups;
        maximum_cell_m,target_endcap_cells,target_rib_cells,threaded)
    benchmark_k_partitioned_warm_result(assembly,[body],targets,body.grid.shape)
end
