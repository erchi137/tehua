"""Find a symmetric axial span using exact transport chords across a duct section."""
function benchmark_k_warm_channel_span(geometry,host,centre,axis,section_halfwidth_m,maximum_length_m,end_margin_m)
    N=Neutronics
    bounds=first(geometry.solids[geometry.world].nodes)
    transverse=filter(!=(axis),(1,2,3))
    a,b=transverse
    tangent=ntuple(i->Float64(i==axis),3)
    start=(bounds.lo[axis]+centre[axis])/2
    available=maximum_length_m/2
    for (aoff,boff) in ((0.,0.),(-1.,-1.),(-1.,1.),(1.,-1.),(1.,1.))
        point=ntuple(i->i==axis ? start : centre[i]+section_halfwidth_m*(i==a ? aoff : boff),3)
        sections=N.ray_segments(geometry,point,tangent)
        containing=findfirst(s->s.region==host && start+s.start_m<centre[axis]<start+s.end_m,sections)
        containing===nothing && return nothing
        chord=sections[containing]
        available=min(available,centre[axis]-start-chord.start_m-end_margin_m,start+chord.end_m-centre[axis]-end_margin_m)
    end
    available
end

function benchmark_k_clear_warm_channel(geometry,host,centre,axis,available,card,obstacles)
    available===nothing && return nothing
    available>=card.minimum_length_m/2 || return nothing
    host_region=geometry.regions[host]
    boundaries=[host_region.outer;host_region.excluded]
    placement=get(card,:placement_grid_m,nothing)
    function trial(h)
        lo=ntuple(i->centre[i]-(i==axis ? h : card.section_halfwidth_m),3)
        hi=ntuple(i->centre[i]+(i==axis ? h : card.section_halfwidth_m),3)
        if placement!==nothing
            lo=max.(lo,ceil.(lo./placement).*placement)
            hi=min.(hi,floor.(hi./placement).*placement)
        end
        length_m=hi[axis]-lo[axis]
        length_m>=card.minimum_length_m && all(lo .< hi) || return nothing
        box=(;lo,hi)
        any(p->coolant_boxes_overlap(box,p),obstacles) && return nothing
        any(coolant_triangle_overlap(box,t) for s in boundaries for t in geometry.solids[s].triangles) && return nothing
        (;axis,lower_m=lo,upper_m=hi,length_m)
    end
    full=trial(available)
    full===nothing || return full
    # The cross section stays fixed. Shorter concentric boxes cannot add intersections.
    low=card.minimum_length_m/2+(placement===nothing ? 0. : placement)
    high=available
    low<high || return nothing
    last_clear=trial(low)
    last_clear===nothing && return nothing
    for _ in 1:8
        mid=(low+high)/2
        candidate=trial(mid)
        if candidate===nothing
            high=mid
        else
            low=mid
            last_clear=candidate
        end
    end
    last_clear
end

"""Fit physically located, independent primary passages around the warm vessel.

Each probe locates a layer on an actual CSG chord, so target and port gaps are
retained. Failed stations are returned with their status for layout review.
The exterior distributors remain an independently declared plant boundary.
"""
function benchmark_k_warm_cooling(assembly,probes,cards;roles=(:first_wall,:blanket))
    N=Neutronics
    geometry=assembly.geometry
    N.transport_geometry_digest(geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("warm cooling requires the candidate transport geometry"))
    !isempty(roles) && allunique(roles) && all(haskey(cards,role) for role in roles) ||
        throw(ArgumentError("a physical coolant card is required for each distinct host role"))
    for role in roles
        card=cards[role]
        all(isfinite,(card.minimum_length_m,card.maximum_length_m,card.section_halfwidth_m,card.end_margin_m)) &&
            0<card.minimum_length_m<=card.maximum_length_m && card.section_halfwidth_m>0 && card.end_margin_m>0 ||
            throw(ArgumentError("invalid physical coolant duct dimensions"))
        placement=get(card,:placement_grid_m,nothing)
        placement===nothing || (isfinite(placement) && 0<placement<card.section_halfwidth_m) ||
            throw(ArgumentError("the placement grid must be finer than the coolant half-width"))
    end
    host=Dict(role=>only(findall(==(role),assembly.region_roles)) for role in roles)
    passages=NamedTuple[];measurements=NamedTuple[]
    for probe in probes
        ray=N.ray_segments(geometry,probe.origin_m,probe.direction)
        unit=N.unit3(N.point3(probe.direction))
        for role in roles
            region=host[role]; card=cards[role]
            section=findfirst(s->s.region==region,ray)
            name=string(role," ",probe.name)
            if section===nothing
                push!(measurements,(;name,role=string(role),status="no_host_on_probe"))
                continue
            end
            interval=ray[section]
            centre=N.add3(N.point3(probe.origin_m),N.mul3(unit,(interval.start_m+interval.end_m)/2))
            obstacles=[(;lo=p.lower_m,hi=p.upper_m) for p in passages if p.host_region==region]
            if any(p->all(p.lo .<= centre .<= p.hi),obstacles)
                push!(measurements,(;name,role=string(role),status="covered_by_existing_duct",centre_m=collect(centre)))
                continue
            end
            chosen=nothing
            for a in probe.flow_axes
                span=benchmark_k_warm_channel_span(geometry,region,centre,a,card.section_halfwidth_m,card.maximum_length_m,card.end_margin_m)
                duct=benchmark_k_clear_warm_channel(geometry,region,centre,a,span,card,obstacles)
                duct===nothing && continue
                if chosen===nothing || duct.length_m>chosen.length_m
                    chosen=duct
                end
            end
            if chosen===nothing
                push!(measurements,(;name,role=string(role),status="no_clear_duct"))
                continue
            end
            push!(passages,merge(card.passage,(;name,host_region=region,chosen.axis,chosen.lower_m,chosen.upper_m)))
            push!(measurements,(;name,role=string(role),status="laid_out",chosen.axis,chosen.length_m,
                centre_m=collect(centre),area_m2=prod(chosen.upper_m.-chosen.lower_m)/chosen.length_m))
        end
    end
    (;assembly_geometry_sha256=assembly.geometry_sha256,passages,measurements)
end

function benchmark_k_cylindrical_cooling_probes(design;azimuths,cap_radii_m)
    g=design.mapping.geometry
    g["metric"]=="cylindrical" || throw(ArgumentError("cylindrical cooling probes require an axial device"))
    azimuths isa Integer && azimuths>=4 && all(r->isfinite(r)&&r>0,cap_radii_m) ||
        throw(ArgumentError("invalid cylindrical cooling station positions"))
    probes=NamedTuple[]
    for k in 0:azimuths-1
        s,c=sincos(2π*k/azimuths)
        push!(probes,(;name="side $k",origin_m=(0.,0.,0.),direction=(c,s,0.),flow_axes=(3,)))
        for (j,r) in enumerate(cap_radii_m), side in (-1,1)
            push!(probes,(;name="cap $side $j $k",origin_m=(r*c,r*s,0.),direction=(0.,0.,Float64(side)),flow_axes=(1,2)))
        end
    end
    probes
end

function benchmark_k_toroidal_cooling_probes(design;toroidal_stations,poloidal_stations)
    g=design.mapping.geometry
    g["metric"]=="toroidal" || throw(ArgumentError("toroidal cooling probes require a closed ring"))
    all(n->n isa Integer && n>=4,(toroidal_stations,poloidal_stations)) ||
        throw(ArgumentError("toroidal cooling stations must span both physical angles"))
    R=g["major_radius_m"]
    [begin
        s,c=sincos(2π*k/toroidal_stations)
        z,r=sincos(2π*j/poloidal_stations)
        (;name="ring $k $j",origin_m=(R*c,R*s,0.),direction=(r*c,r*s,z),flow_axes=(1,2,3))
    end for k in 0:toroidal_stations-1 for j in 0:poloidal_stations-1]
end
