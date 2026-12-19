const Point3 = NTuple{3,Float64}
point3(p) = length(p)==3 && all(isfinite,p) ? Tuple(Float64.(p)) :
    throw(ArgumentError("a geometry point needs three finite coordinates"))
add3(a,b) = ntuple(i->a[i]+b[i],3)
sub3(a,b) = ntuple(i->a[i]-b[i],3)
mul3(a,s) = ntuple(i->a[i]*s,3)
dot3(a,b) = sum(a[i]*b[i] for i in 1:3)
cross3(a,b) = (a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
norm3(a) = sqrt(dot3(a,a))
function unit3(a)
    p=point3(a); n=norm3(p)
    n>0 || throw(ArgumentError("zero geometry direction"))
    mul3(p,inv(n))
end

struct Triangle3
    a::Point3
    u::Point3
    v::Point3
    lo::Point3
    hi::Point3
    area_tol::Float64
end

Triangle3(a,u,v,lo,hi)=Triangle3(a,u,v,lo,hi,16eps(Float64)*norm3(u)*norm3(v))

function Triangle3(a,b,c)
    p,q,r=point3(a),point3(b),point3(c)
    u,v=sub3(q,p),sub3(r,p)
    norm3(cross3(u,v))>0 || throw(ArgumentError("degenerate geometry triangle"))
    Triangle3(p,u,v,ntuple(i->min(p[i],q[i],r[i]),3),ntuple(i->max(p[i],q[i],r[i]),3))
end

struct BoundingNode3
    lo::Point3
    hi::Point3
    left::Int
    right::Int
    first::Int
    last::Int
end

function bounding_tree(bounds)
    order=collect(eachindex(bounds));nodes=BoundingNode3[]
    function build(first,last)
        lo=ntuple(k->minimum(bounds[order[i]].lo[k] for i in first:last),3)
        hi=ntuple(k->maximum(bounds[order[i]].hi[k] for i in first:last),3)
        node=length(nodes)+1
        push!(nodes,BoundingNode3(lo,hi,0,0,first,last))
        if last-first>=8
            axis=argmax(sub3(hi,lo))
            sort!(view(order,first:last);by=i->bounds[i].lo[axis]+bounds[i].hi[axis])
            middle=(first+last)÷2
            left,right=build(first,middle),build(middle+1,last)
            nodes[node]=BoundingNode3(lo,hi,left,right,first,last)
        end
        node
    end
    isempty(order) || build(1,length(order))
    (;order,nodes)
end

"""A closed, consistently oriented triangular boundary with a ray-query BVH.

Faces use one-based vertex indices. Edge incidence is checked before assembly;
signed volume must be positive. These checks do not prove absence of global
self intersections. Geometry generation and clearance checks remain separate.
"""
struct TriangleSolid
    triangles::Vector{Triangle3}
    order::Vector{Int}
    nodes::Vector{BoundingNode3}
    volume_m3::Float64
    area_m2::Float64
end

function TriangleSolid(vertices::AbstractMatrix,faces::AbstractMatrix)
    size(vertices,1)==size(faces,1)==3 || throw(DimensionMismatch("triangle mesh columns"))
    size(vertices,2)>=4 && size(faces,2)>=4 && all(isfinite,vertices) ||
        throw(ArgumentError("closed mesh needs finite vertices and faces"))
    all(i->i isa Integer && 1<=i<=size(vertices,2),faces) || throw(ArgumentError("invalid face vertex"))
    edges=Dict{Tuple{Int,Int},Tuple{Int,Int}}()
    tris=Triangle3[]
    volume=area=0.0
    origin=point3(view(vertices,:,1))
    for face in eachcol(faces)
        length(unique(face))==3 || throw(ArgumentError("repeated triangle vertex"))
        for (a,b) in ((face[1],face[2]),(face[2],face[3]),(face[3],face[1]))
            key=minmax(a,b); count,orientation=get(edges,key,(0,0))
            edges[key]=(count+1,orientation+(a<b ? 1 : -1))
        end
        tri=Triangle3((view(vertices,:,i) for i in face)...)
        push!(tris,tri)
        normal=cross3(tri.u,tri.v)
        volume+=dot3(sub3(tri.a,origin),normal)/6
        area+=norm3(normal)/2
    end
    all(==((2,0)),values(edges)) || throw(ArgumentError("mesh is open or has inconsistent edge orientation"))
    isfinite(volume) && volume>0 || throw(ArgumentError("mesh has nonpositive oriented volume"))
    (;order,nodes)=bounding_tree(tris)
    TriangleSolid(tris,order,nodes,volume,area)
end

function ray_box(node,origin,direction,limit)
    near,far=0.0,Float64(limit)
    for i in 1:3
        if iszero(direction[i])
            node.lo[i]<=origin[i]<=node.hi[i] || return false
        else
            a,b=(node.lo[i]-origin[i])/direction[i],(node.hi[i]-origin[i])/direction[i]
            near=max(near,min(a,b));far=min(far,max(a,b))
            near<=far || return false
        end
    end
    far>=0
end

function ray_box(node,origin,direction,inv_d,limit)
    near,far=0.0,Float64(limit)
    guard=8eps(Float64)
    for i in 1:3
        if iszero(direction[i])
            node.lo[i]<=origin[i]<=node.hi[i] || return false
        else
            a=(node.lo[i]-origin[i])*inv_d[i]
            b=(node.hi[i]-origin[i])*inv_d[i]
            if !isfinite(a) || !isfinite(b) || abs(inv_d[i])<floatmin(Float64)
                return ray_box(node,origin,direction,limit)
            end
            near=max(near,min(a,b));far=min(far,max(a,b))
            # Confirm borderline slabs with the original rounded divisions.
            abs(near-far)<=guard*max(abs(near),abs(far),floatmin(Float64)) &&
                return ray_box(node,origin,direction,limit)
            near<=far || return false
        end
    end
    far>=0
end

function ray_triangle_hit(tri,origin,direction,track)
    p=cross3(direction,tri.v); determinant=dot3(tri.u,p)
    abs(determinant)>tri.area_tol || return (Inf,Int8(2))
    t=sub3(origin,tri.a); u=dot3(t,p)/determinant
    -16eps(Float64)<=u<=1+16eps(Float64) || return (Inf,Int8(0))
    q=cross3(t,tri.u);v=dot3(direction,q)/determinant
    v>=-16eps(Float64) && u+v<=1+16eps(Float64) || return (Inf,Int8(0))
    t_hit=dot3(tri.v,q)/determinant
    track || return (t_hit,Int8(0))
    edge_tol=128eps(Float64)
    orientation=min(u,v,1-(u+v))<=edge_tol ? Int8(0) : Int8(determinant>0 ? 1 : -1)
    (t_hit,orientation)
end

ray_triangle(tri,origin,direction)=first(ray_triangle_hit(tri,origin,direction,false))

point_in_box(point,node)=all(i->node.lo[i]<=point[i]<=node.hi[i],1:3)

const RaySegment = NamedTuple{(:start_m,:end_m,:region),Tuple{Float64,Float64,Int}}
const FlightCrossing = Tuple{Float64,Int,Int8}

struct RayWorkspace
    stack::Vector{Int}
    hits::Vector{Float64}
    points::Vector{Float64}
    segments::Vector{RaySegment}
    crossings::Vector{FlightCrossing}
    membership::Vector{Int8}
end
RayWorkspace()=RayWorkspace(Int[],Float64[],Float64[],RaySegment[],FlightCrossing[],Int8[])

function ray_intersections!(work::RayWorkspace,solid::TriangleSolid,origin,direction;max_distance=Inf)
    x,d=point3(origin),unit3(direction)
    max_distance>0 || throw(ArgumentError("ray limit must be positive"))
    solid_crossings!(work,solid,x,d,inv.(d),max_distance)
end

function solid_crossings!(work,solid,x,d,inv_d,max_distance,solid_id::Int=0)
    stack,hits=work.stack,work.hits
    empty!(stack);empty!(hits);push!(stack,1)
    scale=max(norm3(x),norm3(sub3(solid.nodes[1].hi,solid.nodes[1].lo)),floatmin(Float64))
    tolerance=64eps(Float64)*scale
    track=!iszero(solid_id)
    while !isempty(stack)
        node=solid.nodes[pop!(stack)]
        ray_box(node,x,d,inv_d,max_distance) || continue
        if node.left==0
            for k in node.first:node.last
                tri=solid.triangles[solid.order[k]]
                t,orientation=ray_triangle_hit(tri,x,d,track)
                if isfinite(t) && tolerance<t<=max_distance
                    push!(hits,t)
                    track && push!(work.crossings,(t,solid_id,orientation))
                elseif track && isfinite(t) && abs(t)<=tolerance
                    push!(work.crossings,(0.,solid_id,Int8(0)))
                elseif track && orientation==2 &&
                        abs(dot3(sub3(x,tri.a),cross3(tri.u,tri.v)))<=tolerance*tri.area_tol/eps(Float64) &&
                        ray_box(tri,x,d,inv_d,max_distance)
                    push!(work.crossings,(0.,solid_id,Int8(0)))
                end
            end
        else
            push!(stack,node.left,node.right)
        end
    end
    sort!(hits;alg=QuickSort)
    kept=0
    for t in hits
        if kept==0 || t-hits[kept]>max(tolerance,64eps(t))
            kept+=1
            hits[kept]=t
        end
    end
    resize!(hits,kept)
end

"""Positive ray intersections in metres, with shared triangle-edge hits merged."""
ray_intersections(solid::TriangleSolid,origin,direction;kwargs...)=
    ray_intersections!(RayWorkspace(),solid,origin,direction;kwargs...)

const CONTAINMENT_DIRECTION=unit3((1.0,sqrt(2.0),sqrt(3.0)))
const CONTAINMENT_INV_DIRECTION=inv.(CONTAINMENT_DIRECTION)

"""Point membership away from the surface, using a fixed non-axis-aligned ray."""
function contains_point(solid::TriangleSolid,point,work::RayWorkspace=RayWorkspace())
    x=point3(point); box=first(solid.nodes)
    point_in_box(x,box) || return false
    isodd(length(solid_crossings!(work,solid,x,CONTAINMENT_DIRECTION,CONTAINMENT_INV_DIRECTION,Inf)))
end

struct MaterialRegion3
    name::String
    material::String
    outer::Int
    excluded::Vector{Int}
end

"""Constructive solid geometry: each region is one solid minus explicit holes.

Distinct material regions must not overlap. Ports are represented by solids
in the exclusion lists of every pierced layer; a missing region is vacuum.
The enclosing world boundary terminates flight even through a vacuum opening.
The outer boxes index a fixed set of solids and regions for point and ray queries.
"""
struct TransportGeometry3
    solids::Vector{TriangleSolid}
    regions::Vector{MaterialRegion3}
    world::Int
    solid_order::Vector{Int}
    solid_nodes::Vector{BoundingNode3}
    region_order::Vector{Int}
    region_nodes::Vector{BoundingNode3}
    function TransportGeometry3(solids,regions;world=length(solids))
        1<=world<=length(solids) || throw(ArgumentError("invalid world solid"))
        allunique(r.name for r in regions) || throw(ArgumentError("duplicate material region"))
        all(r->1<=r.outer<=length(solids) && all(i->1<=i<=length(solids)&&i!=r.outer,r.excluded),regions) ||
            throw(ArgumentError("invalid region boundary or exclusion"))
        roots=[first(s.nodes) for s in solids]
        active=sort!(unique([id for r in regions for id in (r.outer,r.excluded...) if id!=world]))
        solid_tree=bounding_tree(roots[active])
        region_tree=bounding_tree([roots[r.outer] for r in regions])
        new(collect(solids),collect(regions),world,active[solid_tree.order],solid_tree.nodes,
            region_tree.order,region_tree.nodes)
    end
end

"""Portable identity of the actual surfaces and material assignments sampled.

This binds a result to its input mesh; it is not a physical admission rule.
BVH ordering is omitted because it does not change the geometric boundary.
"""
function transport_geometry_digest(geometry::TransportGeometry3)
    io=IOBuffer()
    println(io,"l5_transport_geometry_v1\n",geometry.world)
    for solid in geometry.solids
        println(io,length(solid.triangles))
        for triangle in solid.triangles,point in (triangle.a,triangle.u,triangle.v),x in point
            write(io,htol(reinterpret(UInt64,x)))
        end
    end
    for region in geometry.regions
        for value in (region.name,region.material)
            println(io,ncodeunits(value));write(io,value)
        end
        println(io,region.outer,":",join(sort(region.excluded),","))
    end
    bytes2hex(sha256(take!(io)))
end

function material_region(geometry::TransportGeometry3,point,work::RayWorkspace=RayWorkspace())
    x=point3(point)
    contains_point(geometry.solids[geometry.world],x,work) || return -1
    isempty(geometry.region_nodes) ? 0 :
        material_region_at_node(geometry,1,x,0,id->contains_point(geometry.solids[id],x,work))
end

function material_region_at_node(geometry,index,x,match,inside)
    node=geometry.region_nodes[index]
    point_in_box(x,node) || return match
    if node.left!=0
        match=material_region_at_node(geometry,node.left,x,match,inside)
        return material_region_at_node(geometry,node.right,x,match,inside)
    end
    for k in node.first:node.last
        i=geometry.region_order[k]
        region=geometry.regions[i]
        inside(region.outer) || continue
        any(inside,region.excluded) && continue
        iszero(match) || throw(DomainError(x,"overlapping material regions"))
        match=i
    end
    match
end

function append_solid_crossings!(work,geometry,index,x,d,inv_d,limit)
    node=geometry.solid_nodes[index]
    ray_box(node,x,d,inv_d,limit) || return true
    if node.left!=0
        return append_solid_crossings!(work,geometry,node.left,x,d,inv_d,limit) &&
            append_solid_crossings!(work,geometry,node.right,x,d,inv_d,limit)
    end
    for k in node.first:node.last
        id=geometry.solid_order[k]
        solid=geometry.solids[id]
        ray_box(first(solid.nodes),x,d,inv_d,limit) || continue
        before=length(work.crossings)
        hits=solid_crossings!(work,solid,x,d,inv_d,limit,id)
        # Edge, tangent and coalesced hits have no certified crossing parity.
        length(work.crossings)-before==length(hits) || return false
        all(i->!iszero(work.crossings[i][3]),before+1:length(work.crossings)) || return false
        append!(work.points,hits)
    end
    true
end

"""Ordered straight-flight intervals, retaining vacuum gaps and real ports."""
ray_segments(geometry::TransportGeometry3,origin,direction)=ray_segments!(RayWorkspace(),geometry,origin,direction)

function ray_segments!(work::RayWorkspace,geometry::TransportGeometry3,origin,direction)
    x,d=point3(origin),unit3(direction)
    contains_point(geometry.solids[geometry.world],x,work) || throw(DomainError(x,"ray starts outside the world"))
    # The reference intersects with a second normalization but evaluates
    # interval midpoints with the first normalized direction.
    flight=unit3(d)
    inv_d=inv.(flight)
    empty!(work.crossings)
    world_hits=solid_crossings!(work,geometry.solids[geometry.world],x,flight,inv_d,Inf,geometry.world)
    isempty(world_hits) && throw(ArgumentError("no world exit from an interior point"))
    limit=first(world_hits)
    valid_exit=count(c->c[1]<=limit,work.crossings)==1 &&
        any(c->c[1]==limit && c[3]==-1,work.crossings)
    empty!(work.crossings)
    points=work.points
    empty!(points);push!(points,0.0,limit)
    if valid_exit && (isempty(geometry.solid_nodes) || append_solid_crossings!(work,geometry,1,x,flight,inv_d,limit))
        sort!(points;alg=QuickSort)
        sort!(work.crossings;by=first,alg=QuickSort)
        ray_segments_tracked!(work,geometry,x,d,limit) && return work.segments
    end
    # The exceptional path keeps the original cuts, including inactive
    # surfaces, so even intervals at geometric or floating-point ties agree.
    empty!(points);push!(points,0.0,limit)
    for solid in geometry.solids
        ray_box(first(solid.nodes),x,flight,inv_d,limit) || continue
        append!(points,solid_crossings!(work,solid,x,flight,inv_d,limit))
    end
    sort!(points;alg=QuickSort)
    segments=work.segments
    empty!(segments)
    for i in 2:length(points)
        a,b=points[i-1],points[i]
        b-a>64eps(max(abs(a),abs(b),floatmin(Float64))) || continue
        region=material_region(geometry,add3(x,mul3(d,(a+b)/2)),work)
        region>=0 || throw(ArgumentError("world boundary re-entry must be modeled as a separate flight"))
        append_segment!(segments,a,b,region)
    end
    segments
end

function append_segment!(segments,a,b,region)
    if !isempty(segments) && last(segments).region==region
        a=pop!(segments).start_m
    end
    push!(segments,(start_m=a,end_m=b,region=region))
end

function ray_segments_tracked!(work,geometry,x,d,limit)
    points,segments,crossings=work.points,work.segments,work.crossings
    membership=resize!(work.membership,length(geometry.solids))
    fill!(membership,Int8(-1))
    empty!(segments)
    event=1
    near_surface=512eps(Float64)*max(norm3(x),limit)
    for i in 2:length(points)
        a,b=points[i-1],points[i]
        a==b && continue
        b-a>near_surface || return false
        while event<=length(crossings) && crossings[event][1]<=a
            _,id,orientation=crossings[event]
            entering=orientation>0
            membership[id]==entering && return false
            membership[id]=Int8(entering)
            event+=1
        end
        midpoint=add3(x,mul3(d,(a+b)/2))
        function inside(id)
            solid=geometry.solids[id]
            point_in_box(midpoint,first(solid.nodes)) || return false
            if membership[id]<0
                membership[id]=Int8(contains_point(solid,midpoint,work))
            end
            membership[id]==1
        end
        region=try
            isempty(geometry.region_nodes) ? 0 : material_region_at_node(geometry,1,midpoint,0,inside)
        catch error
            error isa DomainError && error.msg=="overlapping material regions" || rethrow()
            return false
        end
        append_segment!(segments,a,b,region)
    end
    true
end

function box_solid(lo,hi)
    a,b=point3(lo),point3(hi)
    all(i->a[i]<b[i],1:3) || throw(ArgumentError("box extents must be positive"))
    vertices=hcat(([x,y,z] for (x,y,z) in ((a[1],a[2],a[3]),(b[1],a[2],a[3]),
        (b[1],b[2],a[3]),(a[1],b[2],a[3]),(a[1],a[2],b[3]),(b[1],a[2],b[3]),
        (b[1],b[2],b[3]),(a[1],b[2],b[3])))...)
    faces=[1 1 5 5 1 1 2 2 3 3 4 4;3 4 6 7 2 6 3 7 4 8 1 5;2 3 7 8 6 5 7 6 8 7 5 8]
    TriangleSolid(vertices,faces)
end

"""Triangulate a periodic toroidal map x(poloidal angle,toroidal angle).

The map can come directly from mainline flux-surface Fourier coefficients.
The returned geometric volume belongs to this mesh, not its smooth limit.
"""
function toroidal_surface_solid(point;npoloidal=32,ntoroidal=48)
    npoloidal>=8 && ntoroidal>=8 || throw(ArgumentError("surface angular resolution is too small"))
    index(i,j)=mod(i,npoloidal)+1+npoloidal*mod(j,ntoroidal)
    vertices=reduce(hcat,[collect(point(2π*i/npoloidal,2π*j/ntoroidal))
        for j in 0:ntoroidal-1 for i in 0:npoloidal-1])
    faces=Matrix{Int}(undef,3,2npoloidal*ntoroidal);k=0
    for j in 0:ntoroidal-1,i in 0:npoloidal-1
        a,b,c,d=index(i,j),index(i+1,j),index(i+1,j+1),index(i,j+1)
        faces[:,k+=1]=[a,c,b];faces[:,k+=1]=[a,d,c]
    end
    TriangleSolid(vertices,faces)
end

function flux_surface_solid(surfaces,r;kwargs...)
    point=(θ,φ)->begin
        R,Z=FusionConceptStage01.flux_surface_point(surfaces,r,θ,φ)
        (R*cos(φ),R*sin(φ),Z)
    end
    toroidal_surface_solid(point;kwargs...)
end

"""Closed finite cylinder, including both end faces, in an arbitrary direction."""
function cylinder_solid(start,stop,radius;nsides=48)
    a,b=point3(start),point3(stop);d=unit3(sub3(b,a))
    radius>0 && isfinite(radius) && nsides>=8 || throw(ArgumentError("invalid cylinder radius or sampling"))
    reference=ntuple(i->i==argmin(abs.(d)) ? 1.0 : 0.0,3)
    u=unit3(cross3(d,reference));v=cross3(d,u)
    vertices=Point3[]
    for center in (a,b),j in 0:nsides-1
        push!(vertices,add3(center,mul3(add3(mul3(u,cospi(2j/nsides)),mul3(v,sinpi(2j/nsides))),radius)))
    end
    push!(vertices,a,b)
    faces=NTuple{3,Int}[]
    for i in 1:nsides
        j=mod1(i+1,nsides)
        append!(faces,[(i,j,nsides+j),(i,nsides+j,nsides+i),
            (2nsides+1,j,i),(2nsides+2,nsides+i,nsides+j)])
    end
    TriangleSolid(reduce(hcat,collect.(vertices)),reduce(hcat,collect.(faces)))
end

"""Sweep the actual mainline polygonal CurveCoil with finite pack radius.

Miter planes meet at each original vertex. An equal-area polygon represents
the circular cross section, with an explicitly reported circumradius error.
Phase-aligned ring interpolation is refined until its *computed mesh volume*
matches the mainline pi*r^2*path_length within volume_tolerance. No tally or
volume renormalization is applied. This local construction does not certify
global coil/coil or coil/wall clearance; those are checked on the same mesh.
"""
function coil_tube_solid(coil;nsides=32,volume_tolerance=5e-7,max_subdivisions=16,max_sides=512,
    tally_partition=:none,tally_sectors=8)
    nsides>=8 && 0<volume_tolerance<1 && max_subdivisions>=1 ||
        throw(ArgumentError("invalid winding mesh accuracy controls"))
    tally_partition in (:none,:axial,:sector) || throw(ArgumentError("unknown winding tally partition"))
    tally_sectors isa Integer && 2<=tally_sectors<=nsides || throw(ArgumentError("tally sectors must partition the polygon sides"))
    centers=point3.(eachcol(coil.vertices_m));n=length(centers);radius=coil.radius_m
    directions=[unit3(sub3(centers[mod1(i+1,n)],centers[i])) for i in 1:n]
    lengths=[norm3(sub3(centers[mod1(i+1,n)],centers[i])) for i in 1:n]
    nominal=π*radius^2*sum(lengths)
    polygon_radius=radius*sqrt(2π/(nsides*sinpi(2/nsides)))
    rings=Vector{Point3}[]
    for i in 1:n
        before,after=directions[mod1(i-1,n)],directions[i]
        cosine=norm3(add3(before,after))/2
        cosine>0.1 || throw(DomainError(i,"winding turn is too sharp for a finite-radius miter"))
        tangent=unit3(add3(before,after));normal=cross3(before,after)
        axis=ntuple(k->k==argmin(abs.(tangent)) ? 1.0 : 0.0,3)
        u=norm3(normal)>1e-12 ? unit3(normal) : unit3(cross3(tangent,axis))
        v=mul3(cross3(tangent,u),inv(cosine))
        push!(rings,[mul3(add3(mul3(u,cospi(2j/nsides)),mul3(v,sinpi(2j/nsides))),polygon_radius)
            for j in 0:nsides-1])
    end
    function mesh(subdivisions;partition=:none)
        vertices=Point3[];faces=NTuple{3,Int}[]
        cells=TriangleSolid[]
        for i in 1:n,j in 1:nsides
            push!(vertices,add3(centers[i],rings[i][j]))
        end
        for i in 1:n
            next=mod1(i+1,n);direction=directions[i]
            project(w)=sub3(w,mul3(direction,dot3(w,direction)))
            u=unit3(project(first(rings[i])));v=cross3(direction,u)
            angles=[atan(dot3(project(w),v),dot3(project(w),u)) for w in rings[next]]
            shift=argmin(abs.(angles));angle=angles[shift]
            start=[nsides*(i-1)+j for j in 1:nsides]
            finish=[nsides*(next-1)+mod1(j+shift-1,nsides) for j in 1:nsides]
            previous=start
            for k in 1:subdivisions
                s=k/subdivisions
                current=if k==subdivisions
                    finish
                else
                    ids=Int[]
                    for j in 1:nsides
                        a=rings[i][j];b=rings[next][mod1(j+shift-1,nsides)]
                        axial=(1-s)*dot3(a,direction)+s*dot3(b,direction)
                        # Positive projected lengths are needed throughout a miter.
                        lengths[i]+dot3(sub3(b,a),direction)>0 ||
                            throw(DomainError(i,"winding pack folds across a segment"))
                        phase=2π*(j-1)/nsides+s*angle
                        cross_section=mul3(add3(mul3(u,cos(phase)),mul3(v,sin(phase))),polygon_radius)
                        center=add3(centers[i],mul3(direction,s*lengths[i]+axial))
                        push!(vertices,add3(center,cross_section));push!(ids,length(vertices))
                    end
                    ids
                end
                for j in 1:nsides
                    j2=mod1(j+1,nsides)
                    append!(faces,[(previous[j],previous[j2],current[j2]),(previous[j],current[j2],current[j])])
                end
                partition==:none || append!(cells,winding_span_cells(vertices[previous],vertices[current];partition,sector_count=tally_sectors))
                previous=current
            end
        end
        (;solid=TriangleSolid(reduce(hcat,collect.(vertices)),reduce(hcat,collect.(faces))),cells)
    end
    subdivisions=1
    while true
        result=mesh(subdivisions);solid=result.solid;error=abs(solid.volume_m3/nominal-1)
        if error<volume_tolerance
            tally_partition==:none || (result=mesh(subdivisions;partition=tally_partition))
            tally_partition==:none || isapprox(sum(c.volume_m3 for c in result.cells),solid.volume_m3;rtol=1e-10,atol=0) ||
                throw(DomainError(sum(c.volume_m3 for c in result.cells),"winding tally cells do not cover the original swept volume"))
            return (;solid,nominal_volume_m3=nominal,
                relative_volume_error=error,circumradius_relative_error=polygon_radius/radius-1,
                nsides,axial_subdivisions=subdivisions,tally_partition,tally_sectors,tally_cells=result.cells)
        end
        subdivisions*=2
        if subdivisions>max_subdivisions
            2nsides<=max_sides || throw(DomainError(error,"winding mesh volume has not converged"))
            return coil_tube_solid(coil;nsides=2nsides,volume_tolerance,max_subdivisions,max_sides,tally_partition,tally_sectors)
        end
    end
end

"""Partition one swept winding span using the identical outer triangles.

Internal radial faces use the same diagonal on both adjoining cells. This
also preserves volume when neighboring cross sections twist: inconsistent
quadrilateral triangulations would create hidden gaps or overlaps.
"""
function winding_span_cells(start,finish;partition,sector_count=length(start))
    n=length(start);length(finish)==n>=3 || throw(ArgumentError("matching winding rings required"))
    a=ntuple(k->sum(p[k] for p in start)/n,3)
    b=ntuple(k->sum(p[k] for p in finish)/n,3)
    if partition==:axial
        points=[start;finish;[a,b]];faces=NTuple{3,Int}[]
        for j in 1:n
            q=mod1(j+1,n)
            append!(faces,[(j,q,n+q),(j,n+q,n+j),(2n+1,q,j),(2n+2,n+j,n+q)])
        end
        return [TriangleSolid(reduce(hcat,collect.(points)),reduce(hcat,collect.(faces)))]
    end
    partition==:sector || throw(ArgumentError("unknown winding span partition"))
    2<=sector_count<=n || throw(ArgumentError("invalid number of angular tally sectors"))
    cells=TriangleSolid[];edges=round.(Int,range(0,n;length=sector_count+1))
    for sector in 1:sector_count
        indices=mod1.(collect(edges[sector]+1:edges[sector+1]+1),n)
        polygon=length(indices)+1
        points=[[a];start[indices];[b];finish[indices]];faces=NTuple{3,Int}[]
        for j in 2:polygon-1
            append!(faces,[(1,j+1,j),(polygon+1,polygon+j,polygon+j+1),
                (j,j+1,polygon+j+1),(j,polygon+j+1,polygon+j)])
        end
        append!(faces,[(1,2,polygon+2),(1,polygon+2,polygon+1),
            (1,2polygon,polygon),(1,polygon+1,2polygon)])
        push!(cells,TriangleSolid(reduce(hcat,collect.(points)),reduce(hcat,collect.(faces))))
    end
    cells
end
