"""Rebuild the exact accepted Benchmark I seed for a physical K declaration.

The stored inventory belongs to the unmodified geometry and source shells.
New shapes or material edits need their own inventory and mapping inputs.
The caller supplies the numerical transport controls for its K fidelity.
"""
function benchmark_k_neutronic_seed(seed, library; settings, seed_number::Integer)
    N=Neutronics
    variables=seed["geometry_variables"]
    case=N.benchmark_i_geometry(seed["topology"],variables;fine=seed["uses_fine_irradiation_geometry"])
    assembly=case.assembly
    assembly.geometry_sha256==seed["irradiation_mesh_sha256"] ||
        throw(ArgumentError("K seed mesh differs from its qualified irradiation geometry"))
    inventory=Float64.(seed["initial_nuclear_mass_energy_J"])
    length(inventory)==length(assembly.source_shells)==length(case.shells.centers) &&
        all(x->isfinite(x) && x>0,inventory) || throw(ArgumentError("invalid source-shell nuclear inventory"))
    definitions=N.benchmark_i_materials(library,variables[4],variables[5],variables[8])
    neutronics=(;materials=definitions.materials,settings,seed=seed_number,initial_nuclear_mass_energy_J=inventory)
    mapping=(;geometry=case.g,shell_geometry=case.shells,magnet=case.magnet,surfaces=assembly.surfaces,
        parameters=NamedTuple())
    boundary=assembly.geometry.solids[assembly.plasma_boundary]
    radial_area_m2=seed["topology"]=="cylindrical" ? axisymmetric_side_area(boundary) : boundary.area_m2
    burn_geometry=(;volume_m3=sum(reactor_source_volumes(assembly)),radial_area_m2)
    (;assembly,neutronics,mapping,burn_geometry)
end

function axisymmetric_side_area(solid)
    N=Neutronics
    area=0.
    for face in solid.triangles
        normal=N.cross3(face.u,face.v)
        # The axial caps already feed the open-boundary loss model.
        iszero(normal[3]) && (area+=N.norm3(normal)/2)
    end
    area>0 || throw(ArgumentError("cylindrical plasma mesh has no radial boundary area"))
    area
end

"""Deform installed 3D winding paths in three independent periodic directions."""
function benchmark_k_deform_winding_paths(paths,modes_m)
    radial_m,tangential_m,vertical_m=modes_m
    all(isfinite,modes_m) || throw(ArgumentError("winding shape amplitudes must be finite"))
    all(iszero,modes_m) && return paths
    map(paths) do path
        repeated_endpoint=first(path)==last(path)
        count=length(path)-Int(repeated_endpoint)
        count>=3 || throw(ArgumentError("periodic winding shape modes require at least three vertices"))
        lengths=map(1:count) do j
            start=Tuple(path[j]); stop=Tuple(path[mod1(j+1,count)])
            Neutronics.norm3(Neutronics.sub3(stop,start))
        end
        all(>(0),lengths) || throw(ArgumentError("winding shape modes require distinct adjacent vertices"))
        arc=cumsum([0.;lengths])
        displaced=map(1:count) do j
            x,y,z=path[j]
            R=hypot(x,y)
            R>0 || throw(DomainError(path[j],"the winding shape basis is undefined on the device axis"))
            t=arc[j]/last(arc)
            dr=radial_m*cospi(4t)
            ds=tangential_m*sinpi(6t)
            [x+(x*dr-y*ds)/R,y+(y*dr+x*ds)/R,z+vertical_m*sinpi(2t)]
        end
        repeated_endpoint && push!(displaced,copy(first(displaced)))
        displaced
    end
end

function benchmark_k_open_winding_modes!(g,modes_m)
    all(iszero,modes_m) && return g
    coils=FusionConceptStage01.shell_curve_coils(g)
    design=g["curve_coils"]
    design["paths_m"]=benchmark_k_deform_winding_paths([collect.(eachcol(c.vertices_m)) for c in coils],modes_m)
    design["path_relative_currents"]=[c.current_A/design["current_A"] for c in coils]
    g
end

"""Rebuild the open K candidate with an axial bore through the two flat caps.

The bore fits wholly inside the inscribed circle of each wall cap. The
removed volume is its polygonal area times the combined cap thickness;
the long portion of the port through existing vacuum removes no material.
"""
function benchmark_k_open_aperture(seed,library,port_radius_m;settings,seed_number::Integer,
    blanket_thickness_m=seed["geometry_variables"][2],shield_thickness_m=seed["geometry_variables"][3],
    coil_current_scale=1.,coil_pitch_m=.07,coil_shape_modes_m=(0.,0.,0.),
    lithium6_fraction=seed["geometry_variables"][4],beryllium_multiplier=seed["geometry_variables"][5],
    shield_tungsten_fraction=seed["geometry_variables"][8],inboard_vessel_gap=false)
    N=Neutronics
    seed["topology"]=="cylindrical" || throw(ArgumentError("an axial bore requires an open cylindrical seed"))
    variables=Float64.(seed["geometry_variables"])
    variables[2]=blanket_thickness_m;variables[3]=shield_thickness_m;variables[6]=port_radius_m
    variables[4]=lithium6_fraction;variables[5]=beryllium_multiplier;variables[8]=shield_tungsten_fraction
    case=N.benchmark_i_geometry("cylindrical",variables;fine=seed["uses_fine_irradiation_geometry"],
        coil_current_scale,coil_pitch_m,inboard_vessel_gap,
        cylindrical_winding_update=g->benchmark_k_open_winding_modes!(g,coil_shape_modes_m))
    assembly=case.assembly
    wall_volume=coaxial_port_wall_volume(assembly,case.g["radius_m"],port_radius_m)
    definitions=N.benchmark_i_materials(library,variables[4],variables[5],variables[8])
    c=299_792_458.0
    inventory=[wall_volume.remaining_m3*definitions.compositions["armour"].density_kg_m3*c^2]
    neutronics=(;materials=definitions.materials,settings,seed=seed_number,initial_nuclear_mass_energy_J=inventory)
    mapping=(;geometry=case.g,shell_geometry=case.shells,magnet=case.magnet,surfaces=assembly.surfaces,
        parameters=NamedTuple())
    (;assembly,case,neutronics,mapping,wall_volume,variables,basis_geometry_sha256=seed["irradiation_mesh_sha256"])
end

function coaxial_port_wall_volume(assembly,plasma_radius_m,port_radius_m)
    0<port_radius_m<plasma_radius_m*cospi(1/assembly.mesh_resolution.npoloidal) ||
        throw(ArgumentError("axial bore must fit inside both flat cap polygons"))
    wall=only(filter(layer->layer.layer=="first_wall_m",assembly.layer_records))
    solids=assembly.geometry.solids;inner=solids[wall.inner];outer=solids[wall.outer]
    port=solids[only(assembly.port_indices)]
    extents(s)=(first(s.nodes).lo[3],first(s.nodes).hi[3])
    lo,hi=extents(port);a,b=extents(outer);c,d=extents(inner)
    lo<a<c<d<b<hi || throw(ArgumentError("bore must span both wall caps"))
    removed=port.volume_m3/(hi-lo)*((c-a)+(b-d))
    whole=outer.volume_m3-inner.volume_m3
    whole>removed>0 || throw(ArgumentError("axial bore consumes the wall inventory"))
    (;uncut_m3=whole,removed_m3=removed,remaining_m3=whole-removed)
end

"""Move a winding in the poloidal direction away from the torus centreline."""
function benchmark_k_offset_toroidal_windings(paths,major_radius_m,offset_m)
    isfinite(major_radius_m) && major_radius_m>0 && isfinite(offset_m) ||
        throw(ArgumentError("invalid toroidal winding clearance offset"))
    map(paths) do path
        map(path) do vertex
            x,y,z=vertex
            R=hypot(x,y)
            radius=hypot(R-major_radius_m,z)
            R>0 && radius>0 && radius+offset_m>0 ||
                throw(DomainError(vertex,"winding clearance offset reaches the torus axis"))
            scale=1+offset_m/radius
            displaced_R=major_radius_m+scale*(R-major_radius_m)
            displaced_R>0 || throw(DomainError(displaced_R,"winding clearance offset leaves the cylindrical bore"))
            [x*(displaced_R/R),y*(displaced_R/R),scale*z]
        end
    end
end

"""Rebuild the observed closed-core winding paths with a different excitation.

The installed first wall stays at the archived radius. The K radial build
and material assignment are independent of the archive's power assessment.
Changing blanket and shield thickness moves the winding along the local
poloidal direction by the stack change and the independent clearance change.
Uniform current scaling preserves the vacuum line directions, while winding
loads, neutron transport, and finite-beta operation require fresh evidence.
"""
function benchmark_k_closed_excitation(seed,archived,library,current_scale;settings,seed_number::Integer,
    core_radius_m=nothing,blanket_thickness_m=seed["geometry_variables"][2],shield_thickness_m=.45,
    coil_poloidal_clearance_delta_m=0.,coil_shape_modes_m=(0.,0.,0.),
    lithium6_fraction=seed["geometry_variables"][4],beryllium_multiplier=seed["geometry_variables"][5],
    shield_tungsten_fraction=seed["geometry_variables"][8])
    F=FusionConceptStage01;N=Neutronics
    seed["topology"]=="toroidal" && 0<current_scale<=1 || throw(ArgumentError("invalid closed winding excitation"))
    core=archived["mainline_audit"]["closed_core"]
    core["status"]=="met" && archived["native_paths_m_exact"] && core["winding_sha256"]==archived["winding_sha256"] ||
        throw(ArgumentError("closed winding record has no matching physical core"))
    R=core["major_radius_m"];reference_r=core["core_radius_m"];wall=core["first_wall_radius_m"]
    r=core_radius_m===nothing ? reference_r : Float64(core_radius_m)
    0<r<wall<R || throw(ArgumentError("invalid archived core and wall radii"))
    reference=TOML.parsefile(joinpath(dirname(dirname(@__DIR__)),"models","baseline","inductive_engineering_seed.toml"))
    g=deepcopy(reference["geometry"])
    coils=deepcopy(archived["curve_coils"])
    coils["current_A"]*=current_scale
    variables=seed["geometry_variables"]
    stack_delta=(blanket_thickness_m-variables[2])+(shield_thickness_m-.45)
    winding_offset=stack_delta+coil_poloidal_clearance_delta_m
    if !iszero(winding_offset)
        coils["paths_m"]=benchmark_k_offset_toroidal_windings(coils["paths_m"],R,winding_offset)
    end
    coils["paths_m"]=benchmark_k_deform_winding_paths(coils["paths_m"],coil_shape_modes_m)
    radial=Dict("sol_m"=>wall-r,"first_wall_m"=>variables[1],"blanket_m"=>blanket_thickness_m,"shield_m"=>shield_thickness_m,
        "vessel_and_gap_m"=>.11,"support_m"=>.06,"minimum_bore_radius_m"=>1.25)
    merge!(g,Dict("metric"=>"toroidal","radius_m"=>r,"major_radius_m"=>R,"elongation"=>1.,"triangularity"=>0.,
        "plasma_current_A"=>0.,"curve_coils"=>coils,"radial_build"=>radial,"first_wall_radius_m"=>wall))
    g["toroidal_equilibrium"]["vacuum_axis_seed_RZ_m"]=core["axis_seed_RZ_m"]
    g["toroidal_equilibrium"]["conducting_wall_radius_m"]=wall
    engineering=g["magnet_engineering"]
    engineering["support_section_m2"]=min(engineering["support_section_m2"],.05engineering["support_span_m"])
    shells=F.toroidal_shell_geometry([0.,r];major_radius_m=R,elongation=1.,triangularity=0.)
    magnet=F.shell_magnet_engineering(g,shells)
    shield_start=R+wall+radial["first_wall_m"]+radial["blanket_m"]
    window=(shield_start+.05,shield_start+radial["shield_m"]-.05)
    port_radius=variables[6]
    phases=range(0.,2pi;length=145)[1:end-1]
    port_gap,phase=findmax(phi->N.benchmark_i_port_clearance(magnet.coils,(cos(phi),sin(phi),0.),window,port_radius),collect(phases))
    # findmax returns the index of the tested toroidal angle.
    phi=phases[phase];axis=(cos(phi),sin(phi),0.)
    port_gap>0 || throw(DomainError(port_gap,"no clear line of sight through the closed candidate port"))
    port=N.cylinder_solid(N.mul3(axis,R+reference_r-.12),N.mul3(axis,R+wall+1.8),port_radius;nsides=16)
    layers=Dict{String,Any}("first_wall_m"=>"armour","blanket_m"=>"breeder","shield_m"=>"shield",
        "vessel_and_gap_m"=>[(thickness_m=.035,material="steel"),(thickness_m=.075,material=nothing)],"support_m"=>"steel")
    assembly=N.reactor_transport_geometry(g,shells,magnet.coils;layer_materials=layers,
        winding_materials=fill("winding",length(magnet.coils)),ports=[port],npoloidal=32,ntoroidal=64,coil_sides=16,
        winding_tally_partition=:axial)
    wall_layer=only(filter(layer->layer.layer=="first_wall_m",assembly.layer_records))
    solids=assembly.geometry.solids
    wall_mass_volume=solids[wall_layer.outer].volume_m3-solids[wall_layer.inner].volume_m3-port.volume_m3
    wall_mass_volume>0 || throw(ArgumentError("conservative wall inventory must be positive"))
    definitions=N.benchmark_i_materials(library,lithium6_fraction,beryllium_multiplier,shield_tungsten_fraction)
    inventory=[wall_mass_volume*definitions.compositions["armour"].density_kg_m3*299_792_458.0^2]
    neutronics=(;materials=definitions.materials,settings,seed=seed_number,initial_nuclear_mass_energy_J=inventory)
    mapping=(;geometry=g,shell_geometry=shells,magnet,surfaces=assembly.surfaces,parameters=NamedTuple())
    (;assembly,case=(;g,magnet,port_gap),neutronics,mapping,current_scale,port_phase_rad=phi,port_radius_m=port_radius,
        winding_clearance_offset_m=winding_offset,
        axis_seed_RZ_m=core["axis_seed_RZ_m"],winding_record_sha256=archived["winding_sha256"])
end
