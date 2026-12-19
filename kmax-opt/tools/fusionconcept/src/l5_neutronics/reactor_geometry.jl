"""Analytic tangents of the physical last closed surface, without radial extrapolation."""
function plasma_surface_frame(g,r,theta,phi,surfaces)
    if surfaces===nothing
        delta=asin(g["triangularity"]);angle=theta+delta*sin(theta)
        R=g["major_radius_m"]+r*cos(angle);Z=g["elongation"]*r*sin(theta)
        Rt=-r*sin(angle)*(1+delta*cos(theta));Zt=g["elongation"]*r*cos(theta)
        Rp=Zp=0.
    else
        (rc,_),(zc,_)=FusionConceptStage01.surface_coefficients(surfaces,r)
        m,n=surfaces.poloidal_modes,surfaces.toroidal_modes
        phase=m.*theta.-n.*phi;c=cos.(phase);s=sin.(phase)
        R=dot(rc,c);Z=dot(zc,s)
        Rt=-dot(m.*rc,s);Zt=dot(m.*zc,c)
        Rp=dot(n.*rc,s);Zp=-dot(n.*zc,c)
    end
    R>0 || throw(DomainError(R,"plasma surface crosses the cylindrical axis"))
    c,s=cos(phi),sin(phi)
    point=(R*c,R*s,Z);tangent_theta=(Rt*c,Rt*s,Zt)
    tangent_phi=(Rp*c-R*s,Rp*s+R*c,Zp)
    normal=unit3(cross3(tangent_phi,tangent_theta))
    (;point,tangent_theta,tangent_phi,normal)
end

"""Boundary of the Euclidean offset of a finite, flat-ended cylinder.

The quarter-circle rim joins offset side and end faces. Opening an end is a
separate CSG aperture, so a capped cylinder is never silently called open.
"""
function offset_cylinder_solid(radius,half_length,offset;nsides=48,rim_steps=8)
    all(x->isfinite(x)&&x>0,(radius,half_length)) && isfinite(offset)&&offset>=0 &&
        nsides>=8 && rim_steps>=1 || throw(ArgumentError("invalid offset cylinder"))
    offset==0 && return cylinder_solid((0.,0.,-half_length),(0.,0.,half_length),radius;nsides)
    profile=Tuple{Float64,Float64}[]
    for theta in range(-pi/2,0.;length=rim_steps+1)
        push!(profile,(radius+offset*cos(theta),-half_length+offset*sin(theta)))
    end
    for theta in range(0.,pi/2;length=rim_steps+1)
        push!(profile,(radius+offset*cos(theta),half_length+offset*sin(theta)))
    end
    vertices=Point3[(r*cospi(2j/nsides),r*sinpi(2j/nsides),z)
        for (r,z) in profile for j in 0:nsides-1]
    rings=length(profile);push!(vertices,(0.,0.,-half_length-offset),(0.,0.,half_length+offset))
    faces=NTuple{3,Int}[]
    for ring in 1:rings-1,j in 1:nsides
        k=mod1(j+1,nsides);a=(ring-1)*nsides+j;b=(ring-1)*nsides+k
        c=ring*nsides+k;d=ring*nsides+j
        append!(faces,[(a,b,c),(a,c,d)])
    end
    for j in 1:nsides
        k=mod1(j+1,nsides)
        append!(faces,[(rings*nsides+1,k,j),
            (rings*nsides+2,(rings-1)*nsides+j,(rings-1)*nsides+k)])
    end
    TriangleSolid(reduce(hcat,collect.(vertices)),reduce(hcat,collect.(faces)))
end

"""Build material shells from the same mainline surfaces, layers and windings.

Every layer material is explicit. A mixed vessel/gap layer must be supplied as
parts with physical thickness and `material=nothing` for vacuum. No nominal
layer thickness is interpreted as uniform metal by default. Ports are closed
void solids piercing the chosen layers; end apertures use this same mechanism.

Toroidal shells are true normal offsets of the supplied plasma surface,
including nonplanar Fourier modes. They are triangulations of that definition,
not certified CAD booleans. Their global self-intersection and mesh refinement
remain separate acceptance requirements, and effective volumes of pierced
layers are not inferred by subtracting overlapping void volumes.
"""
function reactor_transport_geometry(g,shells,coils;layer_materials,winding_materials,
    ports=TriangleSolid[],npoloidal=32,ntoroidal=48,coil_sides=32,rim_steps=8,world_padding_m=1.,
    winding_tally_partition=:none,winding_tally_sectors=8)
    F=FusionConceptStage01
    metric=g["metric"];metric in ("toroidal","cylindrical") ||
        throw(ArgumentError("physical toroidal or cylindrical geometry required"))
    !isempty(coils) && length(winding_materials)==length(coils) &&
        all(x->x isa AbstractString&&!isempty(x),winding_materials) &&
        isfinite(world_padding_m)&&world_padding_m>0 || throw(ArgumentError("explicit windings and world margin required"))
    all(coil->coil isa F.CurveCoil,coils) || throw(ArgumentError("actual mainline CurveCoils required"))
    F.winding_geometry_identity(F.canonical_winding.(coils))==
        F.winding_geometry_identity(F.canonical_winding.(F.shell_curve_coils(g))) ||
        throw(ArgumentError("transport windings differ from the mainline field geometry"))
    last(shells.edges)==g["radius_m"] || throw(ArgumentError("plasma shell and geometry radii disagree"))
    build=F.shell_radial_build(g,shells,coils)
    surfaces=F.toroidal_flux_surfaces(g)
    radius=last(shells.edges)
    boundary(r,t)=if metric=="cylindrical"
        offset_cylinder_solid(r,g["length_m"]/2,t;nsides=npoloidal,rim_steps)
    else
        toroidal_surface_solid(;npoloidal,ntoroidal) do theta,phi
            f=plasma_surface_frame(g,r,theta,phi,surfaces)
            add3(f.point,mul3(f.normal,t))
        end
    end
    solids=TriangleSolid[];source_shells=NamedTuple[]
    previous=0
    for edge in shells.edges[2:end]
        push!(solids,boundary(edge,0.));index=length(solids)
        push!(source_shells,(outer=index,inner=previous));previous=index
    end
    plasma_boundary=previous
    thickness=Float64(g["radial_build"]["sol_m"])
    push!(solids,boundary(radius,thickness));previous=length(solids)
    first_wall_boundary=previous
    regions=MaterialRegion3[];roles=Symbol[];layer_records=NamedTuple[]
    layers=("first_wall_m","blanket_m","shield_m","vessel_and_gap_m","support_m")
    roles_by_layer=(:first_wall,:blanket,:shield,:vessel,:support)
    for (key,role) in zip(layers,roles_by_layer)
        haskey(layer_materials,key) || throw(ArgumentError("missing material partition for "*key))
        declared=layer_materials[key]
        parts=declared isa AbstractString ? [(thickness_m=g["radial_build"][key],material=declared)] : declared
        !isempty(parts) && all(p->isfinite(p.thickness_m)&&p.thickness_m>0 &&
            (p.material===nothing || p.material isa AbstractString&&!isempty(p.material)),parts) ||
            throw(ArgumentError("invalid physical layer partition"))
        isapprox(sum(p.thickness_m for p in parts),g["radial_build"][key];rtol=1e-12,atol=0) ||
            throw(ArgumentError("material partition changes radial-build thickness"))
        for (part,p) in enumerate(parts)
            inner=previous;start=thickness;thickness+=p.thickness_m
            push!(solids,boundary(radius,thickness));previous=length(solids)
            region=0
            if p.material!==nothing
                push!(regions,MaterialRegion3(key*"_"*string(part),String(p.material),previous,[inner]))
                push!(roles,role);region=length(regions)
            end
            push!(layer_records,(;layer=key,part,region,inner,outer=previous,
                normal_offset_inner_m=start,normal_offset_outer_m=thickness,material=p.material))
        end
    end
    port_indices=Int[]
    for port in ports
        push!(solids,port);push!(port_indices,length(solids))
    end
    regions=[MaterialRegion3(r.name,r.material,r.outer,vcat(r.excluded,port_indices)) for r in regions]
    winding_regions=Int[];winding_meshes=NamedTuple[]
    for (i,coil) in enumerate(coils)
        mesh=coil_tube_solid(coil;nsides=coil_sides,tally_partition=winding_tally_partition,tally_sectors=winding_tally_sectors)
        # Mainline clearance measures the nominal circular pack. Retain the
        # actual polygon's outward radius excess instead of hiding it.
        build.clearance>coil.radius_m*mesh.circumradius_relative_error ||
            throw(DomainError(build.clearance,"winding triangulation consumes certified radial clearance"))
        push!(solids,mesh.solid);push!(winding_meshes,mesh)
        push!(regions,MaterialRegion3("winding_"*string(i),String(winding_materials[i]),length(solids),Int[]))
        push!(roles,:winding);push!(winding_regions,length(regions))
    end
    lo=ntuple(k->minimum(s.nodes[1].lo[k] for s in solids)-world_padding_m,3)
    hi=ntuple(k->maximum(s.nodes[1].hi[k] for s in solids)+world_padding_m,3)
    push!(solids,box_solid(lo,hi));geometry=TransportGeometry3(solids,regions)
    (;geometry,source_shells,plasma_boundary,first_wall_boundary,layer_records,port_indices,
        mainline_coils=collect(coils),
        region_roles=roles,winding_regions,winding_meshes,mainline_radial_build=build,
        surfaces,geometry_sha256=transport_geometry_digest(geometry),
        mesh_resolution=(;npoloidal,ntoroidal,coil_sides,rim_steps),
        effective_pierced_layer_volumes_available=false,
        global_surface_self_intersection_certified=false,mesh_convergence_certified=false,
        whole_gamma1_validated=false,full_physics_verified_net_gain=false)
end

function triangle_distance_squared(triangle::Triangle3,point)
    a,u,v=triangle.a,triangle.u,triangle.v
    q=sub3(point,a);normal=cross3(u,v);area2=dot3(normal,normal)
    height=dot3(q,normal);projected=sub3(q,mul3(normal,height/area2))
    s=dot3(cross3(projected,v),normal)/area2
    t=dot3(cross3(u,projected),normal)/area2
    s>=0 && t>=0 && s+t<=1 && return height^2/area2
    segment_distance(start,direction)=begin
        relative=sub3(point,start)
        fraction=clamp(dot3(relative,direction)/dot3(direction,direction),0.,1.)
        d=sub3(relative,mul3(direction,fraction));dot3(d,d)
    end
    min(segment_distance(a,u),segment_distance(a,v),segment_distance(add3(a,u),sub3(v,u)))
end

"""Exact nearest-triangle distance to the sampled boundary, accelerated by its BVH.

The sign uses the same closed-mesh parity test as neutron transport. This is
the distance to the triangulation, with no smooth-surface correction. On a
valid embedded closed mesh it is 1-Lipschitz, as required by continuous-drift
wall checks in the existing full-orbit integrator.
"""
function solid_signed_distance(solid::TriangleSolid,position)
    point=point3(position);best=Inf;stack=Int[1]
    lower(node)=sum(max(node.lo[k]-point[k],point[k]-node.hi[k],0.)^2 for k in 1:3)
    while !isempty(stack)
        node=solid.nodes[pop!(stack)];lower(node)>best && continue
        if node.left==0
            for j in node.first:node.last
                best=min(best,triangle_distance_squared(solid.triangles[solid.order[j]],point))
            end
        else
            a,b=node.left,node.right
            if lower(solid.nodes[a])<lower(solid.nodes[b])
                push!(stack,b,a)
            else
                push!(stack,a,b)
            end
        end
    end
    distance=sqrt(best)
    contains_point(solid,point) ? -distance : distance
end

"""Physical joint space/energy source rates, uniform only inside each declared shell.

Columns specify neutron energies and rows specify actual mesh volumes between
nested boundaries. Rates are supplied independently from burn emissivity;
they need not factor into a common spectrum and spatial profile. Sampling is
uniform in Cartesian volume by rejection, not uniform in poloidal coordinates.
"""
struct VolumeNeutronSource
    geometry::TransportGeometry3
    regions::Vector{NamedTuple{(:outer,:inner),Tuple{Int,Int}}}
    rates_s::Matrix{Float64}
    energies_eV::Vector{Float64}
    cumulative_rates_s::Vector{Float64}
    total_rate_s::Float64
    maximum_volume_trials::Int
end

function VolumeNeutronSource(geometry,regions,rates_s,energies_eV;maximum_volume_trials=100000)
    rates=Matrix{Float64}(rates_s);energies=Float64.(energies_eV)
    size(rates)==(length(regions),length(energies)) && !isempty(regions) && !isempty(energies) &&
        all(x->isfinite(x)&&x>=0,rates) && sum(rates)>0 && isfinite(sum(rates)) &&
        all(x->isfinite(x)&&x>0,energies) && maximum_volume_trials>0 ||
        throw(ArgumentError("finite nonnegative joint source rates and positive energies required"))
    all(r->1<=r.outer<=length(geometry.solids) && 0<=r.inner<=length(geometry.solids) &&
        r.inner!=r.outer,regions) || throw(ArgumentError("invalid source volume boundaries"))
    entries=[(outer=Int(r.outer),inner=Int(r.inner)) for r in regions]
    VolumeNeutronSource(geometry,entries,rates,energies,cumsum(vec(rates)),sum(rates),Int(maximum_volume_trials))
end

function (source::VolumeNeutronSource)(rng)
    j=searchsortedlast(source.cumulative_rates_s,rand(rng)*source.total_rate_s)+1
    shell=mod1(j,length(source.regions));energy=(j-1)÷length(source.regions)+1
    region=source.regions[shell];outer=source.geometry.solids[region.outer];box=outer.nodes[1]
    for _ in 1:source.maximum_volume_trials
        point=ntuple(k->box.lo[k]+rand(rng)*(box.hi[k]-box.lo[k]),3)
        contains_point(outer,point) || continue
        region.inner>0 && contains_point(source.geometry.solids[region.inner],point) && continue
        material_region(source.geometry,point)==0 || throw(DomainError(point,"burn source intersects material"))
        return isotropic_neutron(rng,point;energy_eV=source.energies_eV[energy])
    end
    error("source volume sampling did not find a valid point; inspect the declared geometry")
end
