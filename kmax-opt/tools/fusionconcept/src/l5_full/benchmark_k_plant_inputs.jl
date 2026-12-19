"""Map planar physical receiver patches to boundary faces by exact overlap.

`lower_m` and `upper_m` are bounds in the two Cartesian coordinates transverse
to `axis`. `normal` points out of the declared solid `region`, into the gap
that supplies the load. Missing area is rejected without renormalization.
"""
function benchmark_k_receiver_faces(warm,patches)
    grid=Plant.shared_thermal_grid(warm.grid)
    if grid isa Plant.PartitionedThermalGrid
        ports=Pair{Int,Float64}[]
        count=0
        for (i,part) in pairs(warm.parts)
            owned=BitSet(part.cell_regions)
            selected=filter(p->p.region in owned,patches)
            count+=length(selected)
            append!(ports,[(face+grid.face_offsets[i])=>area for (face,area) in benchmark_k_receiver_faces(part,selected)])
        end
        count==length(patches) || throw(ArgumentError("a receiving patch has no unique thermal part"))
        return ports
    end
    cartesian=CartesianIndices(grid.shape)
    faces_by_patch=Dict{NTuple{4,Int},Vector{Int}}()
    patch_keys=NTuple{4,Int}[]
    for patch in patches
        a=patch.axis
        lo=patch.lower_m;hi=patch.upper_m
        a in 1:3 && patch.normal in (-1,1) && isfinite(patch.plane_m) &&
            length(lo)==length(hi)==2 && all(isfinite,lo) && all(isfinite,hi) && all(lo .< hi) ||
            throw(ArgumentError("invalid physical receiving patch"))
        edges=grid.edges_m[a]
        index=searchsortedfirst(edges,patch.plane_m;lt=(<))
        plane=index<=length(edges) && edges[index]==patch.plane_m ? index : 0
        key=(a,patch.normal,plane,patch.region)
        push!(patch_keys,key)
        get!(Vector{Int},faces_by_patch,key)
    end
    isempty(faces_by_patch) && return Pair{Int,Float64}[]
    for (i,face) in enumerate(grid.boundary)
        a=face.axis
        I=cartesian[grid.cartesian_cells[face.cell]]
        plane=I[a]+(face.side>0)
        indices=get(faces_by_patch,(a,face.side,plane,warm.cell_regions[face.cell]),nothing)
        indices===nothing || push!(indices,i)
    end
    areas=Dict{Int,Float64}()
    for (j,patch) in enumerate(patches)
        a=patch.axis
        lo=patch.lower_m;hi=patch.upper_m
        key=patch_keys[j]
        for i in 1:j-1
            if patch_keys[i]==key
                prior=patches[i]
                all(max.(prior.lower_m,lo) .< min.(prior.upper_m,hi)) &&
                    throw(ArgumentError("overlapping physical receiver patches"))
            end
        end
        transverse=filter(!=(a),(1,2,3))
        selected_area=0.
        for i in faces_by_patch[key]
            face=grid.boundary[i]
            I=cartesian[grid.cartesian_cells[face.cell]]
            overlap=prod(enumerate(transverse)) do (k,b)
                edges=grid.edges_m[b]
                max(0.,min(hi[k],edges[I[b]+1])-max(lo[k],edges[I[b]]))
            end
            overlap>0 || continue
            selected_area+=overlap
            areas[i]=get(areas,i,0.)+overlap
            areas[i]<=face.area_m2*(1+1e-12) || throw(ArgumentError("receiver patches overlap on the same thermal face"))
        end
        expected=prod(hi.-lo)
        isapprox(selected_area,expected;rtol=1e-12,atol=0) ||
            throw(DomainError(selected_area,"physical receiver area is not covered by the declared material faces"))
    end
    sort!(collect(areas);by=first)
end

const K_UNMOUNTED_WARM_MESH = "warm structural mesh has disconnected components without physical anchors"

function benchmark_k_wall_anchors(mesh,anchors)
    constraints=Dict{Int,Float64}()
    for anchor in anchors
        axes=anchor.components
        !isempty(axes) && allunique(axes) && all(a->a in 1:3,axes) &&
            all(isfinite,anchor.lower_m) && all(isfinite,anchor.upper_m) &&
            all(anchor.lower_m .<= anchor.upper_m) || throw(ArgumentError("invalid physical wall anchor"))
        start=length(constraints)
        for (node,x) in enumerate(eachcol(mesh.coordinates))
            all(anchor.lower_m .<= x .<= anchor.upper_m) || continue
            for a in axes
                constraints[3node-3+a]=0.
            end
        end
        length(constraints)>start || throw(ArgumentError("declared wall anchor adds no constrained mesh nodes"))
    end
    benchmark_k_validate_wall_mounts(mesh,constraints)
end

function benchmark_k_validate_wall_mounts(mesh,constraints;require_connected=false)
    isempty(constraints) && throw(ArgumentError("physical wall anchors are required"))
    parents=collect(axes(mesh.coordinates,2))
    function component(node)
        while parents[node]!=node
            parents[node]=parents[parents[node]]
            node=parents[node]
        end
        node
    end
    for element in eachcol(mesh.cells)
        root=component(first(element))
        for node in element
            other=component(node)
            parents[max(root,other)]=min(root,other)
            root=min(root,other)
        end
    end
    mounted=BitSet(component(cld(dof,3)) for dof in keys(constraints))
    detached=Set(component(node) for node in eachindex(parents) if component(node) ∉ mounted)
    isempty(detached) || throw(DomainError(length(detached),K_UNMOUNTED_WARM_MESH))
    require_connected && length(mounted)!=1 &&
        throw(DomainError(length(mounted),"one cold bearing cannot anchor disconnected structural regions"))
    constraints
end

const K_UNRESTRAINED_WARM_MESH = "wall raster has unrestrained rigid components"

function benchmark_k_validate_closed_wall_contacts(solid,constraints)
    mesh=solid.mesh
    grid=solid.grid
    parents=collect(eachindex(solid.thermal_cells))
    thermal_element=zeros(Int,length(grid.volumes_m3))
    thermal_element[solid.thermal_cells].=eachindex(solid.thermal_cells)
    cartesian=CartesianIndices(grid.shape)
    function root(element)
        while parents[element]!=element
            parents[element]=parents[parents[element]]
            element=parents[element]
        end
        element
    end
    for (element,cell) in pairs(solid.thermal_cells)
        position=cartesian[grid.cartesian_cells[cell]]
        for axis in 1:3
            position[axis]>1 || continue
            neighbor=CartesianIndex(ntuple(a->position[a]-Int(a==axis),3))
            adjacent_cell=grid.cell_index[neighbor]
            iszero(adjacent_cell) && continue
            adjacent_element=thermal_element[adjacent_cell]
            iszero(adjacent_element) && continue
            a,b=root(element),root(adjacent_element)
            parents[max(a,b)]=min(a,b)
        end
    end
    parts=root.(eachindex(parents))
    ids=Dict(component=>i for (i,component) in enumerate(unique(parts)))
    owner=zeros(Int,size(mesh.coordinates,2))
    ties=Set{Tuple{Int,Int}}()
    for element in axes(mesh.cells,2),node in view(mesh.cells,:,element)
        component=ids[parts[element]]
        if iszero(owner[node])
            owner[node]=component
        elseif owner[node]!=component
            push!(ties,(node,component))
        end
    end
    # Each volume-connected block has six rigid motions. A shared node ties
    # the displacements of two blocks to each other. Only a bearing ties a
    # displacement to ground.
    origin=vec(minimum(mesh.coordinates;dims=2))
    span=maximum(vec(maximum(mesh.coordinates;dims=2)).-origin)
    rows=Int[];columns=Int[];values=Float64[]
    function motion!(row,component,node,a,orientation)
        x,y,z=(view(mesh.coordinates,:,node).-origin)./span
        rotation=(a==2 ? -z : a==3 ? y : 0.,a==1 ? z : a==3 ? -x : 0.,a==1 ? -y : a==2 ? x : 0.)
        for (col,value) in ((a,1.),(4,rotation[1]),(5,rotation[2]),(6,rotation[3]))
            iszero(value) && continue
            push!(rows,row);push!(columns,6(component-1)+col);push!(values,orientation*value)
        end
    end
    row=0
    for dof in sort!(collect(keys(constraints)))
        node=cld(dof,3);row+=1
        motion!(row,owner[node],node,mod1(dof,3),1)
    end
    for (node,component) in sort!(collect(ties)),axis in 1:3
        row+=1
        motion!(row,component,node,axis,1)
        motion!(row,owner[node],node,axis,-1)
    end
    modes=6length(ids)
    missing=iszero(row) ? modes : modes-rank(qr(sparse(rows,columns,values,row,modes)))
    iszero(missing) || throw(DomainError((;unrestrained_modes_at_least=missing,
        face_connected_components=length(ids)),K_UNRESTRAINED_WARM_MESH))
    constraints
end

# A normal seat restrains its normal translation and two rotations. The datum
# and transverse guide remove the three in-plane rigid modes.
function benchmark_k_sliding_target_mount(solid,anchor)
    mesh=solid.mesh
    candidates=[i for (i,x) in enumerate(eachcol(mesh.coordinates)) if all(anchor.lower_m .<= x .<= anchor.upper_m)]
    isempty(candidates) && throw(DomainError(anchor,"target expansion seat has no physical bearing nodes"))
    x0=minimum(i->mesh.coordinates[1,i],candidates)
    y(i)=mesh.coordinates[2,i]
    z(i)=mesh.coordinates[3,i]
    nodes=filter(i->mesh.coordinates[1,i]==x0,candidates)
    datum=argmin(i->(y(i),z(i)),nodes)
    guide=argmax(y,filter(i->z(i)==z(datum),nodes))
    y(guide)>y(datum) && maximum(z,nodes)>minimum(z,nodes) ||
        throw(DomainError(anchor,"target expansion seat cannot restrain the six rigid modes"))
    fixed=Dict(3node-2=>0. for node in nodes)
    fixed[3datum-1]=fixed[3datum]=fixed[3guide]=0.
    benchmark_k_validate_wall_mounts(mesh,fixed;require_connected=true)
end

# Select three disjoint real facets on the same cold lower bearing. Tangential
# expansion is free except at the in-plane datum and guide.
function benchmark_k_expansion_bearing_nodes(mesh,faces,plane,hot_nodes)
    facets=Vector{NTuple{4,Int}}()
    centers=Vector{NTuple{2,Float64}}()
    for face in faces
        nodes=Tuple(i for i in view(mesh.cells,:,face.element)
            if mesh.coordinates[3,i]==plane)
        length(nodes)==4 && all(i->i ∉ hot_nodes,nodes) || continue
        push!(facets,nodes)
        push!(centers,ntuple(a->sum(i->mesh.coordinates[a,i],nodes)/4,2))
    end
    used=BitSet()
    seats=Int[]
    for angle in (0.,2π/3,4π/3)
        available=filter(i->all(node->node ∉ used,facets[i]),eachindex(facets))
        isempty(available) && throw(DomainError(plane,"three disjoint cold expansion seats do not fit"))
        sn,cs=sincos(angle)
        best=argmax(i->cs*centers[i][1]+sn*centers[i][2],available)
        push!(seats,best)
        union!(used,facets[best])
    end
    a,b,c=centers[seats]
    abs((b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]))>1e-12 ||
        throw(DomainError(plane,"cold expansion seats are collinear"))
    used
end

"""Anchor the cold lower bearing plane with a transverse datum and a sliding guide."""
function benchmark_k_open_body_anchors(solid,part,assembly;outer,expansion_mounts=false)
    mesh=solid.mesh
    roles=assembly.region_roles[part.cell_regions[solid.thermal_cells]]
    bearing_role=outer ? :vessel : :shield
    hot_nodes=BitSet()
    for element in findall(==(:first_wall),roles)
        union!(hot_nodes,view(mesh.cells,:,element))
    end

    bearing_faces=[face for face in solid.exposed_faces
        if face.axis==3 && face.side==-1 && roles[face.element]==bearing_role]
    isempty(bearing_faces) && throw(DomainError(bearing_role,"cold lower bearing face is missing"))
    zmin(face)=minimum(view(mesh.coordinates,3,view(mesh.cells,:,face.element)))
    plane=minimum(zmin,bearing_faces)
    bearing_nodes=BitSet()
    for face in bearing_faces
        zmin(face)==plane || continue
        for node in view(mesh.cells,:,face.element)
            mesh.coordinates[3,node]==plane && node ∉ hot_nodes && push!(bearing_nodes,node)
        end
    end
    isempty(bearing_nodes) && throw(DomainError(bearing_role,"cold lower bearing has no admissible nodes"))
    if expansion_mounts
        bearing_nodes=benchmark_k_expansion_bearing_nodes(mesh,bearing_faces,plane,hot_nodes)
    end
    rows=Dict{Float64,Vector{Int}}()
    for node in bearing_nodes
        push!(get!(() -> Int[],rows,mesh.coordinates[2,node]),node)
    end
    x(node)=mesh.coordinates[1,node]
    row=argmax(nodes->maximum(x,nodes)-minimum(x,nodes),[rows[y] for y in sort!(collect(keys(rows)))])
    datum=argmin(x,row);guide=argmax(x,row)
    x(guide)>x(datum) && any(node->mesh.coordinates[2,node]!=mesh.coordinates[2,datum],bearing_nodes) ||
        throw(DomainError(bearing_role,"cold bearing cannot restrain all six rigid modes"))
    constraints=Dict(3node=>0. for node in bearing_nodes)
    constraints[3datum-2]=constraints[3datum-1]=constraints[3guide-1]=0.
    benchmark_k_validate_wall_mounts(mesh,constraints;require_connected=true)
end

function benchmark_k_support_frames(coil,axis_radius_m;transported=Plant.closed_coil_frames(coil.vertices_m))
    axis_radius_m===nothing && return transported
    isfinite(axis_radius_m) && axis_radius_m>0 || throw(ArgumentError("invalid poloidal support reference radius"))
    normals=similar(transported.normals);binormals=similar(transported.binormals)
    for (i,x) in enumerate(eachcol(coil.vertices_m))
        r=hypot(x[1],x[2])
        r>0 || throw(ArgumentError("poloidally aligned support requires positive major-radius coordinates"))
        radial=x-[axis_radius_m*x[1]/r,axis_radius_m*x[2]/r,0.]
        t=transported.tangents[:,i]
        normal=radial-dot(radial,t)*t
        norm(normal)>1e-10norm(radial) ||
            throw(ArgumentError("poloidal support normal cannot be resolved at a winding station"))
        normals[:,i]=normalize(normal)
        binormals[:,i]=cross(t,normals[:,i])
    end
    merge(transported,(;normals,binormals))
end

function benchmark_k_support_segments(coil,width;axis_radius_m=nothing)
    N=Neutronics
    vertices=coil.vertices_m
    frames=benchmark_k_support_frames(coil,axis_radius_m)
    stations=[Tuple(N.point3(vertices[:,i]+width*(u*frames.normals[:,i]+v*frames.binormals[:,i]))
        for (u,v) in ((-1.,-1.),(-1.,1.),(1.,-1.),(1.,1.))) for i in axes(vertices,2)]
    map(eachindex(stations)) do i
        points=(stations[i]...,stations[mod1(i+1,length(stations))]...)
        lo=ntuple(a->minimum(p[a] for p in points),3)
        hi=ntuple(a->maximum(p[a] for p in points),3)
        (;points,lo,hi)
    end
end

function benchmark_k_support_aabb_gap(a,b)
    sqrt(sum(max(a.lo[j]-b.hi[j],b.lo[j]-a.hi[j],0.)^2 for j in 1:3))
end

function benchmark_k_support_hulls_separated(a,b;clearance_m=0.)
    N=Neutronics
    benchmark_k_support_aabb_gap(a,b)>clearance_m && return true
    scale=max(maximum(abs,a.lo),maximum(abs,a.hi),maximum(abs,b.lo),maximum(abs,b.hi),1.)
    function separated(axis)
        low_a,high_a=extrema(N.dot3(axis,p) for p in a.points)
        low_b,high_b=extrema(N.dot3(axis,p) for p in b.points)
        tolerance=(clearance_m+64eps(scale))*N.norm3(axis)
        high_a+tolerance<low_b || high_b+tolerance<low_a
    end
    for points in (a.points,b.points),i in 1:length(points)-2,j in i+1:length(points)-1,k in j+1:length(points)
        n=N.cross3(N.sub3(points[j],points[i]),N.sub3(points[k],points[i]))
        separated(n) && return true
    end
    for i in 1:length(a.points)-1,j in i+1:length(a.points),k in 1:length(b.points)-1,l in k+1:length(b.points)
        n=N.cross3(N.sub3(a.points[j],a.points[i]),N.sub3(b.points[l],b.points[k]))
        separated(n) && return true
    end
    false
end

function benchmark_k_support_clears_solid(segment,solid,clearance_m)
    N=Neutronics
    stack=[1]
    while !isempty(stack)
        node=solid.nodes[pop!(stack)]
        benchmark_k_support_aabb_gap(segment,node)>clearance_m && continue
        if node.left==0
            for j in node.first:node.last
                triangle=solid.triangles[solid.order[j]]
                face=(;points=wall_face_vertices(triangle),triangle.lo,triangle.hi)
                benchmark_k_support_hulls_separated(segment,face;clearance_m) || return false
            end
        else
            push!(stack,node.left,node.right)
        end
    end
    !N.contains_point(solid,first(segment.points))
end

# Kinematic boundary already used for the independently cooled K rings.
# Datum is the centroid of the actual polygon, not the reactor origin.
function winding_anchor_boundary(coil,stations,components,frame,shrink)
    if frame=="fixed"
        return (point,station,node)->station in stations ? components : ()
    end
    frame=="cooled_support_ring" || throw(ArgumentError("unknown winding anchor frame"))
    isfinite(shrink) && -1<shrink<=0 || throw(ArgumentError("invalid free support contraction"))
    datum=vec(sum(coil.vertices_m;dims=2))/size(coil.vertices_m,2)
    (point,station,node)->station in stations ? Tuple(k=>shrink*(point[k]-datum[k]) for k in components) : ()
end

function benchmark_k_cooled_winding_support(assembly,mapping;
    support_half_width_m,assembly_temperature_K=300.,pad_count=4,port_rays=(),
    support_alignment=:transported)
    F=FusionConceptStage01;N=Neutronics;P=Plant
    g=mapping.geometry
    coils=assembly.mainline_coils
    engineering=g["magnet_engineering"]
    cold=engineering["operating_temperature_K"]
    width=support_half_width_m
    !isempty(coils) && isfinite(width) && all(c->width>c.radius_m,coils) && isfinite(assembly_temperature_K) &&
        0<cold<=assembly_temperature_K && pad_count isa Integer && !(pad_count isa Bool) && pad_count>=1 ||
        throw(ArgumentError("invalid co-cooled winding support dimensions or operating temperatures"))
    support_alignment in (:transported,:poloidal_normal) || throw(ArgumentError("unsupported winding box alignment"))
    support_alignment==:poloidal_normal && g["metric"]!="toroidal" &&
        throw(ArgumentError("poloidal winding box alignment requires toroidal geometry"))
    axis_radius_m=support_alignment==:poloidal_normal ? g["major_radius_m"] : nothing
    radius=sqrt(2)*width
    envelope=merge(engineering,Dict("winding_pack_radius_m"=>radius))
    pack_basis="circumscribed winding pack envelopes"
    segments=nothing
    packs=try
        F.shell_winding_pack_coils(merge(g,Dict("magnet_engineering"=>envelope)),coils)
    catch err
        err isa DomainError && err.msg=="distinct winding pack envelopes intersect" || rethrow()
        # The station-corner convex hull encloses each swept section, including a warped HEX8 side.
        segments=[benchmark_k_support_segments(c,width;axis_radius_m) for c in coils]
        for i in 1:length(segments)-1,j in i+1:length(segments),a in segments[i],b in segments[j]
            benchmark_k_support_hulls_separated(a,b) ||
                throw(DomainError((i,j),"swept support segment envelopes intersect"))
        end
        pack_basis="disjoint convex envelopes of the actual square support sections"
        [F.CurveCoil(c.vertices_m;current_A=c.current_A,radius_m=radius) for c in coils]
    end
    radial_basis="circumscribed winding pack envelopes"
    build=try
        F.shell_radial_build(g,mapping.shell_geometry,packs)
    catch err
        err isa DomainError && err.msg=="winding envelope intersects the radial build" &&
            g["metric"]=="toroidal" || rethrow()
        segments===nothing && (segments=[benchmark_k_support_segments(c,width;axis_radius_m) for c in coils])
        cold_regions=Set(assembly.winding_regions)
        solids=assembly.geometry.solids
        exterior=solids[last(assembly.layer_records).outer]
        captured=[exterior;[solids[r.outer] for (i,r) in enumerate(assembly.geometry.regions) if i ∉ cold_regions &&
            !any(layer->layer.outer==r.outer,assembly.layer_records) && assembly.region_roles[i]!=:coolant]]
        clearance=1e-4
        bore=g["radial_build"]["minimum_bore_radius_m"]
        all(s->hypot(max(s.lo[1],-s.hi[1],0.),max(s.lo[2],-s.hi[2],0.))>=bore,Iterators.flatten(segments)) ||
            throw(DomainError(bore,"swept support approaches the minimum central bore"))
        all(benchmark_k_support_clears_solid(s,solid,clearance) for ss in segments for s in ss for solid in captured) ||
            throw(DomainError(clearance,"swept support does not clear the physical warm solid envelope"))
        radial_basis="verified lower bound against actual warm solid faces and the central bore"
        merge(F.shell_radial_build(g,mapping.shell_geometry,coils),(;clearance))
    end
    physical_ports=[assembly.geometry.solids[i] for i in assembly.port_indices]
    axial=g["metric"]=="cylindrical"
    axial && isempty(physical_ports) && throw(ArgumentError("open winding support requires the physical bore"))
    port_radius=axial ? maximum(hypot(p[1],p[2]) for port in physical_ports for triangle in port.triangles
        for p in wall_face_vertices(triangle)) : 0.
    function clearance(coil,port)
        vertices=coil.vertices_m
        minimum(axes(vertices,2)) do i
            a=vertices[:,i];b=vertices[:,mod1(i+1,size(vertices,2))]
            allowance=norm(b-a)/2+radius
            if axial
                return min(hypot(a[1],a[2]),hypot(b[1],b[2]))-allowance-port_radius
            end
            N.solid_signed_distance(port,(a+b)/2)-allowance
        end
    end
    port_gap=minimum((clearance(coil,port) for coil in coils for port in physical_ports);init=Inf)
    port_gap>0 || throw(DomainError(port_gap,"winding support envelope intersects or cannot be separated from a physical port"))
    ray_clearance=map(p->N.benchmark_i_port_clearance(packs,p.axis,p.window,p.radius_m),port_rays)
    all(>(0),ray_clearance) || throw(DomainError(ray_clearance,"winding support intersects the declared port ray envelope"))
    support=P.ElasticMaterial(2e11,.30;expansion_per_K=1.2e-5,yield_Pa=7e8)
    winding=P.ElasticMaterial(8e10,.29;expansion_per_K=9e-6,yield_Pa=6e8)
    shrink=support.expansion_per_K*(cold-assembly_temperature_K)
    cards=map(coils) do coil
        vertices=coil.vertices_m
        count=size(vertices,2)
        pad_count<=count || throw(ArgumentError("winding support pads exceed the physical coil stations"))
        pads=[1+fld(i*count,pad_count) for i in 0:pad_count-1]
        anchor=winding_anchor_boundary(coil,pads,1:3,"cooled_support_ring",shrink)
        (;mesh_parameters=(;support_half_width_m=width),axis_radius_m,winding_material=winding,support_material=support,pads,
            settings=(;assembly_temperature_K,operating_temperature_K=cold,anchor,mainline_design=engineering,mainline_build=build))
    end
    evidence=(;support_half_width_m=width,support_alignment=string(support_alignment),radial_clearance_m=build.clearance,
        port_ray_clearance_m=collect(ray_clearance),pack_basis,radial_basis,
        pad_stations=[w.pads for w in cards],support_thermal_strain=shrink)
    isfinite(port_gap) && (evidence=merge(evidence,(;port_envelope_clearance_m=port_gap)))
    (;cards,evidence)
end

function benchmark_k_winding_model(coil,card;core_cells,support_layers)
    sweep=Plant.swept_winding_mesh(coil;core_cells,support_layers,card.mesh_parameters...)
    axis_radius_m=get(card,:axis_radius_m,nothing)
    if axis_radius_m!==nothing
        frames=benchmark_k_support_frames(coil,axis_radius_m;transported=sweep.frames)
        coordinates=similar(sweep.mesh.coordinates)
        coordinate_direction=similar(sweep.coordinate_direction)
        for i in axes(coil.vertices_m,2),j in 1:sweep.nodes_per_station
            k=(i-1)*sweep.nodes_per_station+j
            n=frames.normals[:,i];b=frames.binormals[:,i]
            coordinates[:,k]=coil.vertices_m[:,i]+sweep.section_m[1,j]*n+sweep.section_m[2,j]*b
            d=sweep.coordinate_direction[:,k]
            coordinate_direction[:,k]=dot(sweep.frames.normals[:,i],d)*n+dot(sweep.frames.binormals[:,i],d)*b
        end
        mesh=Plant.HexMesh(coordinates,sweep.mesh.cells)
        quality=Plant.element_quality(mesh)
        sweep=merge(sweep,(;mesh,frames,coordinate_direction,quality))
    end
    settings=card.settings
    if hasproperty(card,:pads)
        comparison=merge(settings.mainline_design,Dict("support_section_m2"=>sweep.support_area_m2))
        settings=merge(settings,(;mainline_design=comparison))
    end
    (;sweep,card.winding_material,card.support_material,settings)
end

"""Resolve the solid webs and adjacent coolant near the target ducts."""
function benchmark_k_refine_target_ducts!(edges,assembly,passages,cells::Int;transverse=false)
    cells>=2 || throw(ArgumentError("target coolant webs require at least two cells"))
    rows=Dict{Any,Vector{NamedTuple}}()
    for passage in passages
        assembly.region_roles[passage.host_region]==:target || continue
        region=assembly.geometry.regions[passage.host_region]
        backing=first(assembly.geometry.solids[region.outer].nodes)
        axis=passage.axis
        if transverse
            cross=filter(!=(axis),(1,2,3))
            axis=cross[argmax([backing.hi[a]-backing.lo[a] for a in cross])]
        end
        section=filter(!=(axis),(1,2,3))
        key=(passage.host_region,axis,map(a->(passage.lower_m[a],passage.upper_m[a]),section))
        push!(get!(()->NamedTuple[],rows,key),(;low=passage.lower_m[axis],high=passage.upper_m[axis],
            outer_low=backing.lo[axis],outer_high=backing.hi[axis]))
    end
    for ((_,axis,_),ducts) in rows
        fitted=edges[axis]
        sort!(ducts;by=d->d.low)
        for (i,d) in enumerate(ducts)
            before=i==1 ? d.outer_low : ducts[i-1].high
            after=i==length(ducts) ? d.outer_high : ducts[i+1].low
            for (outer,face,inward) in ((before,d.low,1),(after,d.high,-1))
                thickness=inward*(face-outer)
                thickness>0 || throw(DomainError(thickness,"target coolant passages require a solid web"))
                for j in 1:cells-1
                    point=outer+(face-outer)*j/cells
                    any(x->abs(x-point)<1e-9,fitted) || push!(fitted,point)
                end
                offsets=transverse ? (min(thickness/cells,(d.high-d.low)/8),min(2thickness,(d.high-d.low)/4)) :
                    thickness.*(1/cells,1,3,9)
                for offset in offsets
                    2offset<d.high-d.low || continue
                    point=face+inward*offset
                    any(x->abs(x-point)<1e-9,fitted) || push!(fitted,point)
                end
            end
        end
    end
    edges
end

function benchmark_k_warm_required_edges(assembly,card;target_endcap_cells=nothing,target_rib_cells=nothing)
    edges=map(collect,card.layout.required_edges)
    if target_endcap_cells!==nothing
        benchmark_k_refine_target_ducts!(edges,assembly,card.layout.passages,target_endcap_cells)
    end
    if target_rib_cells!==nothing
        benchmark_k_refine_target_ducts!(edges,assembly,card.layout.passages,target_rib_cells;transverse=true)
    end
    for patches in (card.target_patches,values(card.wall_power_patches)...),patch in patches
        push!(edges[patch.axis],patch.plane_m)
    end
    edges
end

"""Discretize one physical plant declaration at the requested spatial resolution.

Thermal cells, HEX8 cells, surface loads and duct connections are generated
from the same new grid. Refinement never changes the transport geometry,
the material cards, the physical ports or the support locations.
"""
function benchmark_k_warm_plant(assembly,plant;maximum_cell_m,core_cells,support_layers,mapping=nothing,
    closed_maximum_cell_m=nothing,closed_anchor_refinement_m=nothing,target_endcap_cells=nothing,target_rib_cells=nothing,
    axial_vessel_endpoint_refinement_m=nothing,partition_open_targets=false,partition_closed_targets=false,
    closed_wall_direct_factor_budget_bytes::Int=0,open_wall_direct_factor_budget_bytes::Int=0)
    min(closed_wall_direct_factor_budget_bytes,open_wall_direct_factor_budget_bytes)>=0 ||
        throw(ArgumentError("the wall factor budgets must be nonnegative"))
    card=plant.warm_layout
    geometry=assembly.geometry
    closed=mapping!==nothing && mapping.geometry["metric"]=="toroidal"
    if closed_maximum_cell_m!==nothing && closed
        maximum_cell_m=closed_maximum_cell_m
    end
    card.layout.assembly.geometry_sha256==assembly.geometry_sha256 ||
        throw(ArgumentError("plant warm layout is bound to a different physical reactor"))
    connections=get(plant.parameters,:thermal_connections,NamedTuple())
    streams=get(plant.parameters,:primary_streams,NamedTuple[])
    isempty(get(plant,:channels,NamedTuple[])) && isempty(streams) && all(isempty,values(connections)) ||
        throw(ArgumentError("the refined plant requires physical coolant passages instead of pre-indexed thermal connections"))
    open_partition=partition_open_targets && mapping!==nothing && mapping.geometry["metric"]=="cylindrical"
    open_partition && (!hasproperty(card,:axial_target_blocks) || isempty(card.axial_target_blocks) ||
        axial_vessel_endpoint_refinement_m!==nothing) &&
        throw(ArgumentError("independent target grids require isolated blocks without unrepresented vessel endpoint planes"))
    closed_partition=closed && partition_closed_targets
    closed_partition && !hasproperty(card,:closed_target_blocks) &&
        throw(ArgumentError("closed thermal partition needs declared isolated limiter blocks"))
    partition=open_partition || closed_partition
    edges=partition ? nothing : benchmark_k_warm_required_edges(assembly,card;target_endcap_cells,target_rib_cells)
    vessel_ends=Float64[]
    if axial_vessel_endpoint_refinement_m!==nothing
        for p in card.layout.passages
            p.axis==3 && assembly.region_roles[p.host_region]==:vessel || continue
            push!(vessel_ends,p.lower_m[3],p.upper_m[3])
        end
        unique!(vessel_ends)
    end
    function anchored_mesh(spacing)
        if partition
            partition_mesh=closed_partition ? benchmark_k_partition_closed_warm : benchmark_k_partition_open_warm
            warm=partition_mesh(assembly,card,mapping;maximum_cell_m=spacing,target_endcap_cells,target_rib_cells)
            body_count=warm.body_part_count
            target_count=length(warm.parts)-body_count
            compact=open_partition && get(card,:compact_open_body,false)
            expansion_mounts=get(card,:expansion_mounts,false)
            expansion_mounts && !compact &&
                throw(ArgumentError("expansion mounts require independent installed target blocks and cold bearings"))
            valid_anchors=compact ? length(card.wall_anchors)==target_count : length(card.wall_anchors)>target_count
            valid_anchors && length(warm.parts)==target_count+body_count ||
                throw(ArgumentError("each isolated target and the reactor body need their declared mounts"))
            solids=map(warm.parts) do part
                Plant.solid_thermal_mesh(part.grid,[(assembly.region_roles[r]!=:coolant) for r in part.cell_regions])
            end
            anchors=map(eachindex(solids)) do i
                solid=solids[i]
                fixed=if i>body_count
                    anchor=card.wall_anchors[i-body_count]
                    expansion_mounts ? benchmark_k_sliding_target_mount(solid,anchor) :
                        benchmark_k_wall_anchors(solid.mesh,[anchor])
                elseif compact
                    benchmark_k_open_body_anchors(solid,warm.parts[i],assembly;outer=i==2,expansion_mounts)
                else
                    benchmark_k_wall_anchors(solid.mesh,card.wall_anchors[target_count+1:end])
                end
                benchmark_k_validate_closed_wall_contacts(solid,fixed)
            end
            return (;warm,solids,anchors,spacing)
        end
        warm=benchmark_k_warm_mesh(assembly;maximum_cell_m=spacing,required_edges=edges,
            axial_refinement_planes=vessel_ends,axial_refinement_reach_m=axial_vessel_endpoint_refinement_m)
        solids=Plant.solid_thermal_mesh(warm.grid,[(assembly.region_roles[r]!=:coolant) for r in warm.cell_regions])
        fixed=benchmark_k_wall_anchors(solids.mesh,card.wall_anchors)
        (;warm,solids,anchors=benchmark_k_validate_closed_wall_contacts(solids,fixed),spacing)
    end
    selected=try
        anchored_mesh(maximum_cell_m)
    catch err
        closed && closed_anchor_refinement_m!==nothing && 0<closed_anchor_refinement_m<maximum_cell_m &&
            err isa DomainError && err.msg in (K_UNMOUNTED_WARM_MESH,K_UNRESTRAINED_WARM_MESH) || rethrow()
        # A curved shell can fragment in the Cartesian raster. Resolve the
        # physical load path with the same installed mounts and material solid.
        anchored_mesh(closed_anchor_refinement_m)
    end
    (;warm,solids,anchors)=selected
    grid=warm.grid
    regions=warm.cell_regions
    jacket=get(card,:support_heat_rejection,nothing)
    if jacket!==nothing
        layer=only(filter(r->r.layer=="support_m" && r.region>0,assembly.layer_records))
        outer=assembly.geometry.solids[layer.outer]
        excluded=assembly.geometry.regions[layer.region].excluded
        thickness=layer.normal_offset_outer_m-layer.normal_offset_inner_m
        boundaries=Tuple{Int,Float64,Float64}[]
        for (i,f) in enumerate(grid.boundary)
            regions[f.cell]==layer.region || continue
            centre=grid.centres_m[:,f.cell]
            direction=ntuple(a->a==f.axis ? Float64(f.side) : 0.,3)
            if closed
                reach=max(2f.distance_m,2thickness)
                crossings=Neutronics.ray_intersections(outer,centre,direction;max_distance=reach)
                isempty(crossings) && continue
                distance=first(crossings)
                any(id->!isempty(Neutronics.ray_intersections(geometry.solids[id],centre,direction;max_distance=distance)),
                    excluded) && continue
            else
                outside=ntuple(a->centre[a]+2f.distance_m*direction[a],3)
                Neutronics.contains_point(outer,outside) && continue
            end
            push!(boundaries,(i,jacket.film_W_m2_K,jacket.sink_K))
        end
        isempty(boundaries) && throw(ArgumentError("external support jacket has no exposed support faces"))
        connections=merge(connections,(;boundaries))
    end
    names=[geometry.regions[r].material for r in regions]
    conductivity=[card.conductivity_W_m_K[name] for name in names]
    if partition
        # The independently anchored cylindrical parts vary widely in size.
        # Admit a sparse direct solve based on fill, with a separate cap per part.
        wall_model=map(eachindex(solids)) do i
            solid=solids[i]
            materials=[card.elastic_materials[names[cell+grid.cell_offsets[i]]] for cell in solid.thermal_cells]
            direct_factor_budget_bytes=if i<=warm.body_part_count
                closed_partition ? closed_wall_direct_factor_budget_bytes : max(4*1024^3,open_wall_direct_factor_budget_bytes)
            else
                4*1024^3
            end
            (;solid,materials,settings=(;reference_temperature_K=card.wall_reference_K,
                dirichlet=anchors[i],direct_factor_budget_bytes,equilibrate_direct=closed_partition))
        end
        solid_elements=sum(s->length(s.thermal_cells),solids)
        wall_anchor_dofs=sum(length,anchors)
        wall_free_dofs=sum(s->3size(s.mesh.coordinates,2),solids)-wall_anchor_dofs
    else
        materials=[card.elastic_materials[names[i]] for i in solids.thermal_cells]
        direct_factor_budget_bytes=closed ? closed_wall_direct_factor_budget_bytes : open_wall_direct_factor_budget_bytes
        wall_model=(;solid=solids,materials,settings=(;reference_temperature_K=card.wall_reference_K,
            dirichlet=anchors,direct_factor_budget_bytes,equilibrate_direct=closed || open_wall_direct_factor_budget_bytes>0))
        solid_elements=length(solids.thermal_cells)
        wall_anchor_dofs=length(anchors)
        wall_free_dofs=3size(solids.mesh.coordinates,2)-wall_anchor_dofs
    end
    winding_support=get(card,:winding_support,nothing)
    support_inputs=nothing
    if winding_support!==nothing
        mapping!==nothing && !hasproperty(card,:winding_cards) ||
            throw(ArgumentError("provide one winding support declaration with the physical mapping"))
        support_inputs=benchmark_k_cooled_winding_support(assembly,mapping;winding_support...)
    end
    winding_cards=support_inputs===nothing ? card.winding_cards : support_inputs.cards
    length(winding_cards)==length(assembly.mainline_coils) || throw(DimensionMismatch("winding support cards"))
    winding_models=map(assembly.mainline_coils,winding_cards) do coil,winding
        benchmark_k_winding_model(coil,winding;core_cells,support_layers)
    end
    temperature_windows=[(;name,cells=findall(==(name),names),bounds_K) for (name,bounds_K) in card.temperature_limits_K]
    !isempty(temperature_windows) && all(w->!isempty(w.cells),temperature_windows) ||
        throw(ArgumentError("physical material temperature windows are required on the warm mesh"))
    target_faces=if hasproperty(card,:toroidal_reference_target_area_m2)
        reference_toroidal_target(warm,assembly,card.toroidal_reference_target_area_m2)
    elseif hasproperty(card,:cylindrical_reference_target_area_m2)
        reference_cylindrical_target(warm,assembly,card.cylindrical_reference_target_area_m2)
    else
        benchmark_k_receiver_faces(warm,card.target_patches)
    end
    wall_power_ports=Dict(name=>benchmark_k_receiver_faces(warm,patches) for (name,patches) in card.wall_power_patches)
    if hasproperty(card,:radial_heat_receiver)
        radial_faces=cylindrical_wall_receiver(warm,assembly)
        for name in ("ion_radial_loss","electron_radial_loss")
            wall_power_ports[name]=radial_faces
        end
    end
    embedded=benchmark_k_coolant_paths(warm,card.layout.passages)
    embedded_coolant=merge(embedded,(;external_loops=card.external_loops))
    parameters=merge(plant.parameters,(;grid,conductivity_W_m_K=conductivity,wall_model,winding_models,
        temperature_windows,thermal_connections=connections,primary_streams=streams))
    evidence=(;geometry_sha256=warm.geometry_sha256,spacing_m=collect(warm.spacing_m),
        requested_maximum_cell_m=maximum_cell_m,used_maximum_cell_m=selected.spacing,
        refined_for_mount_connectivity=selected.spacing<maximum_cell_m,
        warm_cells=length(grid.volumes_m3),solid_elements,winding_elements=[size(w.sweep.mesh.cells,2) for w in winding_models],
        region_coverage=warm.regions,target_footprint_m2=sum(last,target_faces;init=0.),wall_anchor_dofs,wall_free_dofs)
    if partition
        parts=[(;thermal_cells=length(p.grid.volumes_m3),hex8_elements=length(solids[i].thermal_cells),
            cartesian_shape=p.grid.shape) for (i,p) in pairs(warm.parts)]
        evidence=merge(evidence,(;independent_parts=parts,body_grid_shape=warm.body_shape,body_part_count=warm.body_part_count))
    elseif closed && solid_elements>40_000
        coupled_grid=Plant.PartitionedThermalGrid(grid,40_000)
        parameters=merge(parameters,(;grid=coupled_grid))
        evidence=merge(evidence,(;connected_wall_partition_cells=length.(coupled_grid.parts)))
    end
    closed && (evidence=merge(evidence,(;closed_wall_direct_factor_budget_bytes)))
    target_endcap_cells===nothing || (evidence=merge(evidence,(;target_endcap_cells)))
    target_rib_cells===nothing || (evidence=merge(evidence,(;target_rib_cells)))
    jacket===nothing || (evidence=merge(evidence,(;support_heat_rejection=merge(jacket,
        (;boundary_faces=length(connections.boundaries),
            projected_area_m2=sum(grid.boundary[face].area_m2 for (face,_,_) in connections.boundaries))))))
    support_inputs===nothing || (evidence=merge(evidence,(;winding_support=support_inputs.evidence)))
    # Compare the two declared cold boundaries without adding an unknown
    # fraction of lead heat twice to an explicit aggregate.
    if mapping!==nothing && hasproperty(mapping,:magnet) && hasproperty(mapping.magnet,:lead_W)
        m=mapping.magnet
        s=reactor_lead_services(parameters.power_services,mapping)
        parameters=merge(parameters,(;power_services=s))
        factor=(s.ambient_temperature_K/s.cold_temperature_K-1)/s.cryogenic_second_law_efficiency
        mode=get(plant,:refrigerator,nothing)
        if mode!==nothing
            expected=FusionConceptStage01.benchmark_refrigerator(m,mapping.geometry["magnet_engineering"],mode)
            all(k->getproperty(s,k)==getproperty(expected,k),keys(expected)) ||
                throw(ArgumentError("K service boundary differs from selected refrigerator"))
        end
        cold_boundary=(;refrigerator=something(mode,"explicit"),s.cold_temperature_K,s.ambient_temperature_K,
            s.cryogenic_second_law_efficiency,m.refrigeration_ratio,m.lead_W,m.lead_electric_W,m.static_W,m.cold_static_W,s.cold_static_heat_W,
            mainline_refrigeration_W=m.cold_static_W*m.refrigeration_ratio,
            plant_refrigeration_W=s.cold_static_heat_W*factor,
            cold_difference_W=s.cold_static_heat_W-m.cold_static_W)
        evidence=merge(evidence,(;cold_boundary))
    end
    measurements=get(card,:warm_cooling_measurements,nothing)
    measurements===nothing || (evidence=merge(evidence,(;warm_cooling_measurements=measurements)))
    merge(plant,(;parameters,channels=NamedTuple[],target_faces,wall_power_ports,embedded_coolant,
        thermal_cell_regions=regions,spatial_discretization=evidence))
end
