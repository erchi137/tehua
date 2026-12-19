function wall_face_vertices(t)
    N=Neutronics
    (t.a,N.add3(t.a,t.u),N.add3(t.a,t.v))
end

function paired_wall_vertices(inner,outer)
    length(inner.triangles)==length(outer.triangles) || throw(DimensionMismatch("paired wall tessellations"))
    points=Tuple{Neutronics.Point3,Neutronics.Point3}[]
    vertices=Dict{NTuple{3,Int},Int}()
    faces=NTuple{3,Int}[]
    key(point)=round.(Int,point.*1e12)
    for (a,b) in zip(inner.triangles,outer.triangles)
        ids=map(wall_face_vertices(a),wall_face_vertices(b)) do pi,po
            index=get!(vertices,key(pi)) do
                push!(points,(pi,po))
                length(points)
            end
            key(last(points[index]))==key(po) || throw(ArgumentError("wall tessellations disagree at a shared vertex"))
            index
        end
        push!(faces,ids)
    end
    # Interior and outer edge pairings are identical by construction.
    edges=Dict{Tuple{Int,Int},Int}()
    for (a,b,c) in faces, edge in (minmax(a,b),minmax(b,c),minmax(c,a))
        edges[edge]=get(edges,edge,0)+1
    end
    all(==(2),values(edges)) || throw(ArgumentError("paired wall triangulation is not closed"))
    points,faces
end

function wall_midpoint!(points,edges,a,b)
    get!(edges,minmax(a,b)) do
        N=Neutronics
        push!(points,map((p,q)->N.mul3(N.add3(p,q),.5),points[a],points[b]))
        length(points)
    end
end

function wall_port_planes(port)
    N=Neutronics
    vertices=unique(Iterators.flatten(wall_face_vertices(t) for t in port.triangles))
    box=first(port.nodes)
    slack=128eps(max(N.norm3(box.lo),N.norm3(box.hi),1.))
    planes=map(port.triangles) do t
        normal=N.unit3(N.cross3(t.u,t.v))
        offset=N.dot3(normal,t.a)
        all(p->N.dot3(normal,p)-offset<=slack,vertices) ||
            throw(ArgumentError("HEX8 port classification requires a convex void"))
        (;normal,offset)
    end
    (;planes,box,slack)
end

function wall_port_status(points,port)
    N=Neutronics
    any(axis->all(p->p[axis]<port.box.lo[axis]-port.slack,points) ||
              all(p->p[axis]>port.box.hi[axis]+port.slack,points),1:3) && return :outside
    interior=true
    for plane in port.planes
        distances=map(p->N.dot3(plane.normal,p)-plane.offset,points)
        minimum(distances)>port.slack && return :outside
        interior &= maximum(distances)<-port.slack
    end
    interior ? :inside : :cut
end

"""Extrude paired irradiation triangles into conforming first-wall HEX8 cells.

Each triangle is split into three quadrilaterals with shared edge midpoints.
An optional uniform refinement splits the triangles and thickness together.
Convex port half-spaces distinguish proven solid and void cells. Any cell
whose intersection remains unresolved is excluded and counted in the volume
interval. The retained mesh therefore under-approximates the pierced wall.
"""
function paired_wall_hex_mesh(inner,outer,ports;refinement::Integer=0)
    N=Neutronics
    refinement>=0 || throw(ArgumentError("nonnegative wall refinement level required"))
    points,faces=paired_wall_vertices(inner,outer)
    for _ in 1:refinement
        mids=Dict{Tuple{Int,Int},Int}()
        refined=NTuple{3,Int}[]
        for (a,b,c) in faces
            ab=wall_midpoint!(points,mids,a,b);bc=wall_midpoint!(points,mids,b,c);ca=wall_midpoint!(points,mids,c,a)
            append!(refined,((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)))
        end
        faces=refined
    end
    mids=Dict{Tuple{Int,Int},Int}()
    quads=NTuple{4,Int}[]
    for (a,b,c) in faces
        ab=wall_midpoint!(points,mids,a,b);bc=wall_midpoint!(points,mids,b,c);ca=wall_midpoint!(points,mids,c,a)
        centre=map((p,q,r)->N.mul3(N.add3(N.add3(p,q),r),1/3),points[a],points[b],points[c])
        push!(points,centre);g=length(points)
        append!(quads,((a,ab,g,ca),(b,bc,g,ab),(c,ca,g,bc)))
    end
    layers=2^refinement
    coordinates=[N.add3(N.mul3(p,1-t),N.mul3(q,t)) for t in range(0.,1.;length=layers+1) for (p,q) in points]
    stride=length(points)
    cells=[((quad.+k*stride)...,(quad.+(k+1)*stride)...) for k in 0:layers-1 for quad in quads]
    X=reduce(hcat,collect.(coordinates));connectivity=reduce(hcat,collect.(cells))
    whole=Plant.HexMesh(X,connectivity)
    quality=Plant.element_quality(whole)
    clipping=wall_port_planes.(ports)
    statuses=map(cells) do ids
        statuses=[wall_port_status(coordinates[collect(ids)],port) for port in clipping]
        :inside in statuses ? :inside : :cut in statuses ? :cut : :outside
    end
    retained=findall(==(:outside),statuses)
    nodes=sort!(unique(vec(connectivity[:,retained])));index=zeros(Int,size(X,2));index[nodes]=eachindex(nodes)
    mesh=Plant.HexMesh(X[:,nodes],index[connectivity[:,retained]])
    volume(status)=sum(quality.volumes_m3[i] for i in findall(==(status),statuses);init=0.)
    solid=volume(:outside);cut=volume(:cut)
    expected=outer.volume_m3-inner.volume_m3
    (;mesh,original_elements=length(cells),port_interior_elements=count(==(:inside),statuses),
        port_cut_elements=count(==(:cut),statuses),minimum_scaled_jacobian=quality.minimum_scaled_jacobian,
        uncut_relative_volume_defect=abs(sum(quality.volumes_m3)-expected)/expected,
        uncut_volume_m3=sum(quality.volumes_m3),retained_volume_m3=solid,port_cut_volume_m3=cut,
        wall_volume_interval_m3=(solid,solid+cut))
end

function benchmark_k_wall_mesh(assembly;refinement::Integer=0)
    geometry=assembly.geometry
    Neutronics.transport_geometry_digest(geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("structural wall and irradiation geometry differ"))
    wall=only(filter(layer->layer.layer=="first_wall_m",assembly.layer_records))
    paired_wall_hex_mesh(geometry.solids[wall.inner],geometry.solids[wall.outer],
        geometry.solids[assembly.port_indices];refinement)
end
