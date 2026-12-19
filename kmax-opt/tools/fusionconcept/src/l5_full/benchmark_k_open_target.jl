"""Upper-bound net export while admitting ideal recovery at every unresolved port.

The target is the one measured heat stream with a declared hot-side limit.
Its Carnot loss remains even if the rest of the plant converts its available
energy losslessly. Deposited electrical services can recover at most their
own input, so they cancel from this upper bound. No service cap or omitted
heat recovery is needed to make the upper bound finite.
"""
function open_target_net_export_ceiling(window,reference,neutron_power,
    target_hot_limit_K,sink_K)
    F=FusionConceptStage01
    source=window["plant_source"]
    powers=source["signed_boundary_powers_W"]
    drift=window["window_port_drift_W"]
    Set(keys(powers))==Set(keys(drift)) && all(isfinite,values(powers)) &&
        all(x->isfinite(x) && x>=0,values(drift)) || throw(ArgumentError("complete finite burn boundary powers and drift required"))
    all(isfinite,(target_hot_limit_K,sink_K,neutron_power)) && target_hot_limit_K>sink_K>0 && neutron_power>=0 ||
        throw(ArgumentError("positive target and sink temperatures and a finite nuclear Q ceiling required"))
    storage=source["plasma_stored_energy_change_W"]
    throughput=sum(abs,values(powers))
    duration=window["window_duration_s"]
    isfinite(storage) && isfinite(duration) && duration>0 && throughput>0 ||
        throw(ArgumentError("positive burn-window duration and measured storage change required"))
    SI=F.Types;unit=SI.TypedPhysicalType(SI.parse_si_unit("J"),SI.FieldShape())
    energy(power)=F.TypedPhysicalValue(Float64(power*duration),unit)
    terms=Dict(key=>energy(power) for (key,power) in powers)
    burn_balance=F.independent_balance(energy(0.),energy(storage),terms;
        required=collect(keys(terms)),scale=throughput*duration,tolerance=1e-6)
    burn_balance.relative_defect<1e-6 || throw(ArgumentError("signed burn ports do not close against the observed inventory change"))
    fusion=powers["nuclear_release_and_transmutation"]
    target=-powers["target_heat"]
    isapprox(fusion,window["fusion_power_W"];rtol=1e-12,atol=0) &&
        isapprox(target,window["target_heat_W"];rtol=1e-12,atol=0) && min(fusion,target)>0 ||
        throw(ArgumentError("burn generation and target load differ from their signed ports"))
    all(k->powers[k]>=0,("auxiliary_heating","quasineutral_fuel","edge_neutral_gas")) ||
        throw(ArgumentError("the declared electrical drivers must deliver nonnegative power"))
    electrical_inputs=("auxiliary_heating","quasineutral_fuel","edge_neutral_gas")
    external_upper=sum((max(value+drift[key],0.) for (key,value) in powers
        if key ∉ electrical_inputs && key!="nuclear_release_and_transmutation");init=0.)
    fusion_band=abs(fusion-reference["fusion_power_W"])+drift["nuclear_release_and_transmutation"]
    target_band=abs(target-reference["target_heat_W"])+drift["target_heat"]
    storage_band=abs(window["stored_energy_drift_W"]-reference["stored_energy_drift_W"])
    depletion_upper=max(0.,-storage)+storage_band
    available_non_electric_W=fusion+fusion_band+neutron_power+external_upper+depletion_upper+abs(burn_balance.defect)/duration
    target_lower=max(0.,target-target_band)
    unavoidable_target_rejection_W=target_lower*sink_K/target_hot_limit_K
    Dict("net_export_upper_W"=>available_non_electric_W-unavoidable_target_rejection_W,
        "non_electric_available_upper_W"=>available_non_electric_W,
        "unavoidable_target_rejection_lower_W"=>unavoidable_target_rejection_W,
        "electrical_heat_deposition_W"=>sum(powers[key] for key in electrical_inputs),
        "non_fusion_nuclear_release_upper_W"=>neutron_power,"other_external_input_upper_W"=>external_upper,
        "storage_depletion_upper_W"=>depletion_upper,"fusion_drift_and_grid_band_W"=>fusion_band,
        "target_drift_and_grid_band_W"=>target_band,"target_heat_lower_W"=>target_lower,
        "target_hot_limit_K"=>target_hot_limit_K,"sink_K"=>sink_K,
        "signed_burn_balance_relative_defect"=>burn_balance.relative_defect)
end

open_target_cycle_parameters()=(;sink_K=295.,compressor_inlet_K=310.,low_pressure_Pa=8e6,
    high_pressure_Pa=20e6,turbine_efficiency=.9,compressor_efficiency=.85,generator_efficiency=.97,
    recuperator_effectiveness=.85,minimum_pinch_K=10.,hot_side_pressure_loss_fraction=.01,
    cold_side_pressure_loss_fraction=.01)

"""Give the warm Cartesian grid a vacuum interval outside each target envelope."""
function open_target_clearance_edges!(edges,envelopes,assembly,port_index)
    N=Neutronics
    geometry=assembly.geometry
    bore=geometry.solids[port_index]
    port_box=first(bore.nodes)
    centre=(port_box.lo.+port_box.hi)./2
    planes=map(bore.triangles) do face
        normal=N.unit3(N.cross3(face.u,face.v))
        inward=sign(N.dot3(normal,N.sub3(centre,face.a))).*normal
        (;point=face.a,normal=inward)
    end
    warm=[first(geometry.solids[r.outer].nodes) for (i,r) in enumerate(geometry.regions) if i ∉ assembly.winding_regions]
    bounds=vcat(warm,envelopes)
    lo=ntuple(a->minimum(box.lo[a] for box in bounds),3)
    hi=ntuple(a->maximum(box.hi[a] for box in bounds),3)
    other_solids=[geometry.solids[r.outer] for r in geometry.regions if port_index ∉ r.excluded]
    for (i,bay) in enumerate(envelopes)
        port_allowance=minimum(planes) do plane
            corner=ntuple(a->plane.normal[a]>=0 ? bay.lo[a] : bay.hi[a],3)
            N.dot3(plane.normal,N.sub3(corner,plane.point))/sum(abs,plane.normal)
        end
        bay_allowance=minimum((maximum(max.(bay.lo.-other.hi,other.lo.-bay.hi))/2
            for (j,other) in enumerate(envelopes) if i!=j);init=Inf)
        pad=min(port_allowance,bay_allowance)/2
        threshold=64eps(maximum(abs,(bay.lo...,bay.hi...,1.)))
        while pad>threshold
            collar=(;lo=bay.lo.-pad,hi=bay.hi.+pad)
            if all(shell->!any(t->coolant_triangle_overlap(collar,t),shell.triangles),other_solids)
                for axis in 1:3,x in (collar.lo[axis],collar.hi[axis])
                    lo[axis]<x<hi[axis] && !any(y->abs(x-y)<=threshold,edges[axis]) && push!(edges[axis],x)
                end
                break
            end
            pad/=2
        end
    end
    edges
end

"""Install axial target armor and cooled backing bays inside the physical end port.

Each bay declares its physical rectangular projected footprint. The central
DEC corridor and gaps between bays remain vacuum in the very same transport
mesh. Coolant passages can subsequently be embedded in the returned backing
regions. This geometry does not infer unmodeled collector acceptance.
"""
function benchmark_k_axial_target_bays(assembly,bays;dec_radius_m,armor_material="armour",backing_material="steel")
    N=Neutronics
    geometry=assembly.geometry
    N.transport_geometry_digest(geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("axial targets require the candidate transport geometry"))
    length(assembly.port_indices)==1 && !isempty(bays) && Set(b.side for b in bays)==Set((-1,1)) &&
        isfinite(dec_radius_m) && dec_radius_m>0 || throw(ArgumentError("two physical target ends and a positive DEC radius required"))
    port_index=only(assembly.port_indices)
    bore=geometry.solids[port_index]
    wall=first(geometry.solids[assembly.first_wall_boundary].nodes)
    solids=copy(geometry.solids);regions=copy(geometry.regions);roles=copy(assembly.region_roles)
    edges=ntuple(_->Float64[],3)
    target_patches=NamedTuple[];backings=NamedTuple[];envelopes=NamedTuple[]
    for bay in bays
        lo=bay.lower_m;hi=bay.upper_m;side=bay.side
        edge=side==1 ? wall.hi[3] : wall.lo[3]
        length(lo)==length(hi)==2 && bay.name isa AbstractString && !isempty(bay.name) &&
            all(isfinite,(lo...,hi...,bay.hot_plane_m,bay.armor_m,bay.backing_m)) && all(lo .< hi) &&
            side*(bay.hot_plane_m-edge)>0 && bay.armor_m>0 && bay.backing_m>0 ||
            throw(ArgumentError("target bays must have positive dimensions downstream of their physical end opening"))
        radial=hypot(max(lo[1],-hi[1],0.),max(lo[2],-hi[2],0.))
        radial>dec_radius_m || throw(DomainError(bay.name,"target bay intrudes into the reserved DEC corridor"))
        split=bay.hot_plane_m+side*bay.armor_m
        back=split+side*bay.backing_m
        lower=(lo...,min(bay.hot_plane_m,back));upper=(hi...,max(bay.hot_plane_m,back))
        box=(;lo=lower,hi=upper)
        vertices=((x,y,z) for x in (lo[1],hi[1]) for y in (lo[2],hi[2]) for z in (lower[3],upper[3]))
        all(p->N.contains_point(bore,p) && N.contains_point(geometry.solids[geometry.world],p),vertices) ||
            throw(DomainError(bay.name,"target bay lies outside the physical port or transport world"))
        any(q->coolant_boxes_overlap(box,q),envelopes) && throw(DomainError(bay.name,"target bay envelopes touch or overlap"))
        centre=N.mul3(N.add3(lower,upper),.5)
        for region in geometry.regions
            port_index in region.excluded && continue
            shell=geometry.solids[region.outer]
            (N.contains_point(shell,centre) || any(t->coolant_triangle_overlap(box,t),shell.triangles)) &&
                throw(DomainError(bay.name,"target bay intersects another physical transport solid"))
        end
        push!(envelopes,box)
        for (name,material,z0,z1,role) in ((bay.name*" armor",armor_material,bay.hot_plane_m,split,:target),
                (bay.name*" backing",backing_material,split,back,:target))
            push!(solids,N.box_solid((lo...,min(z0,z1)),(hi...,max(z0,z1))))
            push!(regions,N.MaterialRegion3(name,material,length(solids),Int[]));push!(roles,role)
        end
        push!(target_patches,(;axis=3,normal=-side,plane_m=bay.hot_plane_m,region=length(regions)-1,lower_m=lo,upper_m=hi))
        push!(backings,(;bay.name,side,host_region=length(regions),lower_m=(lo...,min(split,back)),upper_m=(hi...,max(split,back))))
        append!(edges[1],(lo[1],hi[1]));append!(edges[2],(lo[2],hi[2]));append!(edges[3],(bay.hot_plane_m,split,back))
    end
    open_target_clearance_edges!(edges,envelopes,assembly,port_index)
    transport=N.TransportGeometry3(solids,regions;world=geometry.world)
    projected_area_m2=sum(prod(p.upper_m.-p.lower_m) for p in target_patches)
    axial_target=(;projected_area_m2,dec_radius_m,bay_count=length(bays))
    result=merge(assembly,(;geometry=transport,geometry_sha256=N.transport_geometry_digest(transport),region_roles=roles,axial_target))
    (;assembly=result,base_geometry_sha256=assembly.geometry_sha256,target_patches,backings,required_edges=map(x->sort!(unique!(x)),edges),
        projected_area_m2,dec_radius_m)
end

"""Lay out axial target strips within the actual polygonal port."""
function benchmark_k_axial_strip_bays(assembly;dec_radius_m,strips,plate_spacing_m,downstream_offset_m,
    armor_m,backing_m,minimum_span_m,maximum_bay_span_m=Inf,transverse_lattice_m=0.)
    N=Neutronics
    strips isa Integer && !(strips isa Bool) && strips>=2 &&
        all(x->isfinite(x)&&x>0,(dec_radius_m,plate_spacing_m,downstream_offset_m,armor_m,backing_m,minimum_span_m)) &&
        maximum_bay_span_m>minimum_span_m && isfinite(transverse_lattice_m) && transverse_lattice_m>=0 ||
        throw(ArgumentError("invalid axial target strip dimensions"))
    bore=assembly.geometry.solids[only(assembly.port_indices)]
    side_distances=Float64[]
    for face in bore.triangles
        n=N.unit3(N.cross3(face.u,face.v))
        abs(n[3])<1e-12 && push!(side_distances,abs(N.dot3(n,face.a)))
    end
    isempty(side_distances) && throw(ArgumentError("axial target strips require a straight polygonal port"))
    radius=minimum(side_distances)-plate_spacing_m
    radius>dec_radius_m && radius/strips>plate_spacing_m ||
        throw(ArgumentError("the port has no room for the declared target strips and DEC corridor"))
    opening=open_bore_footprint(assembly)
    cuts=range(-radius,radius;length=strips+1)
    bays=NamedTuple[]
    for i in 1:strips
        lower=cuts[i]+plate_spacing_m;upper=cuts[i+1]-plate_spacing_m
        upper-lower>minimum_span_m || continue
        y=sqrt(max(0.,radius^2-max(abs(lower),abs(upper))^2))-plate_spacing_m
        intervals=max(lower,-upper)>dec_radius_m ? ((-y,y),) :
            ((-y,-dec_radius_m-plate_spacing_m),(dec_radius_m+plate_spacing_m,y))
        for (j,(lo,hi)) in enumerate(intervals)
            hi-lo>minimum_span_m || continue
            count=max(1,ceil(Int,(hi-lo+2plate_spacing_m)/(maximum_bay_span_m+2plate_spacing_m)))
            transverse=range(lo,hi;length=count+1)
            for k in 1:count
                bottom=transverse[k]+(k==1 ? 0. : plate_spacing_m)
                top=transverse[k+1]-(k==count ? 0. : plate_spacing_m)
                if transverse_lattice_m>0
                    bottom=ceil(Int,bottom/transverse_lattice_m)*transverse_lattice_m
                    top=floor(Int,top/transverse_lattice_m)*transverse_lattice_m
                end
                top-bottom>minimum_span_m || throw(DomainError(top-bottom,"target subdivisions leave an undersized bay"))
                index=count==1 ? string(j) : "$j $k"
                for end_plane in opening.patches
                    side=Int(sign(end_plane.z_m))
                    push!(bays,(;name="target $side $i $index",side,lower_m=(lower,bottom),upper_m=(upper,top),
                        hot_plane_m=end_plane.z_m+side*downstream_offset_m,armor_m,backing_m))
                end
            end
        end
    end
    benchmark_k_axial_target_bays(assembly,bays;dec_radius_m)
end

"""Bind installed target bays to the same burn, transport and warm-plant inputs."""
function benchmark_k_bind_target_layout(design,target,target_passages,library;
    target_area_m2,lithium_atom_fraction,lithium6_fraction=nothing,warm_passages=NamedTuple[],warm_cooling=nothing,
    coolant_conductivity_W_m_K=16.)
    design.assembly.geometry_sha256==target.base_geometry_sha256 ||
        throw(ArgumentError("target layout belongs to a different physical reactor"))
    Set(p.host_region for p in target_passages)==Set(b.host_region for b in target.backings) ||
        throw(ArgumentError("every target backing needs its own physical coolant passages"))
    first_passage=first(target_passages)
    name=first_passage.material
    rho=first_passage.parameters.density_kg_m3
    all(p->p.material==name && p.parameters.density_kg_m3==rho,target_passages) ||
        throw(ArgumentError("target passages require one declared Li–Pb material and density"))
    if warm_cooling!==nothing
        isempty(warm_passages) && warm_cooling.assembly_geometry_sha256==target.assembly.geometry_sha256 ||
            throw(ArgumentError("use the warm cooling layout of the same target geometry"))
        warm_passages=warm_cooling.passages
    end
    all(p->p.material!=name || p.parameters.density_kg_m3==rho,warm_passages) ||
        throw(ArgumentError("coolant passages using the same transport material must share its density"))
    isfinite(coolant_conductivity_W_m_K) && coolant_conductivity_W_m_K>0 ||
        throw(ArgumentError("a positive target coolant conductivity is required"))
    iszero(design.burn.controls[4]) || throw(ArgumentError("fixed target hardware requires the fixed footprint SOL control"))
    layout=benchmark_k_embed_coolant_passages(target.assembly,[target_passages;warm_passages];required_edges=target.required_edges)
    coolant=benchmark_k_lipb_material(library;name,density_kg_m3=rho,lithium_atom_fraction,lithium6_fraction)
    materials=design.neutronics.materials
    prior=get(materials,name,nothing)
    prior===nothing || (prior.number_density_m3==coolant.material.number_density_m3 &&
        [k.name for k in prior.neutrons]==[k.name for k in coolant.material.neutrons]) ||
        throw(ArgumentError("a different transport composition already uses the coolant material name"))
    neutronics=merge(design.neutronics,(;materials=merge(materials,Dict(name=>coolant.material))))
    card=design.plant.warm_layout
    conductivity=merge(card.conductivity_W_m_K,Dict(name=>coolant_conductivity_W_m_K))
    warm_layout=merge(card,(;layout,target_patches=target.target_patches,conductivity_W_m_K=conductivity))
    if hasproperty(target.assembly,:axial_target)
        blocks=[(;armor_region=patch.region,backing_region=backing.host_region)
            for (patch,backing) in zip(target.target_patches,target.backings)]
        warm_layout=merge(warm_layout,(;axial_target_blocks=blocks))
    end
    warm_cooling===nothing || (warm_layout=merge(warm_layout,(;warm_cooling_measurements=warm_cooling.measurements)))
    plant=merge(design.plant,(;warm_layout))
    support=merge(design.burn.support,(;target_area_m2))
    burn=merge(design.burn,(;support))
    merge(design,(;assembly=layout.assembly,neutronics,plant,burn))
end

function benchmark_k_bind_axial_targets(design,target,target_passages,library;kwargs...)
    design.mapping.geometry["metric"]=="cylindrical" || throw(ArgumentError("axial targets require an open reactor"))
    benchmark_k_bind_target_layout(design,target,target_passages,library;target_area_m2=target.projected_area_m2,kwargs...)
end

"""Solve a physical W/steel/LiPb target module at the declared SOL load.

The thermal coordinates are across the channel, through the target, and
along the channel. The magnetic field is sampled on this specific physical
module. A tilted module has a smaller axial projection and the same incident
power per projected area. No thermal resistance films are fitted here.
"""
function open_target_module(field,axial_flux,plane_z,radius,design;refinement::Integer,
    fold_direction=1,azimuth_rad=π/2,resolved_profile=false,outlet_pressure_Pa=1e5)
    P=Plant
    (;channel_width_m,channel_depth_m,armor_m,roof_m,rib_m,length_m,velocity_m_s,inlet_K,tilt_rad)=design
    all(x->isfinite(x)&&x>0,(axial_flux,channel_width_m,channel_depth_m,armor_m,roof_m,rib_m,length_m,velocity_m_s,inlet_K)) &&
        0<=tilt_rad<π/2 && refinement>=1 && fold_direction in (-1,1) && isfinite(azimuth_rad) &&
        isfinite(outlet_pressure_Pa) && outlet_pressure_Pa>=0 ||
        throw(ArgumentError("positive target inputs and a valid facet direction are required"))
    width=channel_width_m+2rib_m
    hot_interface=armor_m+roof_m
    cold_interface=hot_interface+channel_depth_m
    # Segment grids meet exactly at the channel and material interfaces.
    axis_edges(points,subdivisions)=vcat([first(points)],mapreduce(vcat,1:length(subdivisions)) do i
        collect(range(points[i],points[i+1];length=subdivisions[i]*refinement+1))[2:end]
    end)
    x=axis_edges((-.5width,-.5channel_width_m,.5channel_width_m,.5width),(1,4,1))
    y=axis_edges((0.,armor_m,hot_interface,cold_interface,cold_interface+roof_m),(1,2,4,1))
    z=axis_edges((0.,length_m),(4,))
    grid=P.thermal_grid(x,y,z)
    mid=(hot_interface+cold_interface)/2
    XC=(x[1:end-1]+x[2:end])/2;YC=(y[1:end-1]+y[2:end])/2
    masks=[v<armor_m ? :armor : abs(u)<channel_width_m/2 && hot_interface<v<cold_interface ? :coolant : :steel
        for u in XC,v in YC]
    fluid=masks.==:coolant
    side=sign(plane_z);rise,c=sincos(tilt_rad);s=fold_direction*rise
    side!=0 || throw(ArgumentError("an axial target plane is required"))
    sa,ca=sincos(azimuth_rad-π/2)
    rotate(x,y,z)=[ca*x-sa*y,sa*x+ca*y,z]
    X=rotate(0.,side,0.);Y=rotate(-s,0.,side*c);Z=rotate(c,0.,side*s)
    origin=rotate(0.,radius,plane_z+side*(.002+length_m*rise/2))
    function module_field(p)
        B=first(field.sample(origin+p[1]*X+p[2]*Y+(p[3]-length_m/2)*Z))
        [dot(B,X),dot(B,Y),dot(B,Z)]
    end
    path=vcat(zeros(1,length(z)),fill(mid,1,length(z)),reshape(z,1,:))
    conductivity=map(m->m==:coolant ? 8e5 : m==:armor ? 1e7 : 1.2e6,masks)
    channel=P.liquid_metal_channel(path,x,y.-mid,fluid;viscosity_Pa_s=.0018,electrical_conductivity_S_m=conductivity,
        density_kg_m3=9200.,mean_velocity_m_s=velocity_m_s,magnetic_field=module_field)
    hydraulic=P.channel_dissipation_source(grid,[channel]);cp=190.
    profile=resolved_profile ?
        sum(s.length_m*s.result.velocity_m_s for s in channel.segments)/length_m :
        fill(velocity_m_s,size(fluid))
    all(>(0),profile[fluid]) || throw(ArgumentError("the thermal stream needs forward flow through every fluid cell"))
    flows=Tuple[];inlets=Tuple[];outlets=Tuple[]
    for cell in findall(fluid)
        i,j=Tuple(cell);mass=profile[i,j]*9200*(x[i+1]-x[i])*(y[j+1]-y[j])
        col=grid.cell_index[i,j,:]
        push!(inlets,(first(col),mass,cp,inlet_K));push!(outlets,(last(col),mass,cp))
        append!(flows,[(col[k],col[k+1],mass,cp) for k in 1:length(col)-1])
    end
    isapprox(sum(entry[2] for entry in inlets),channel.mass_flow_kg_s;rtol=1e-12) || error("target duct mass flow differs from thermal stream")
    projected_area=length_m*width*c
    faces=[(i,axial_flux*c) for (i,f) in enumerate(grid.boundary) if f.axis==2 && f.side==-1]
    surface=P.surface_heat_source(grid,faces)
    isapprox(surface.total_power_W,axial_flux*projected_area;rtol=1e-12) || error("target module loses incident power")
    cart=CartesianIndices(grid.shape)
    material=[masks[cart[i][1],cart[i][2]] for i in grid.cartesian_cells]
    conduction=[m==:coolant ? 16. : m==:armor ? 145. : 28. for m in material]
    thermal=P.solve_thermal(P.assemble_thermal(grid,conduction;flows,inlets,outlets,
        heat_W=surface.heat_W+hydraulic.heat_W))
    thermal.balance.relative_defect<1e-12 || error("target module thermal balance failed")
    solid=P.solid_thermal_mesh(grid,material.!=:coolant)
    armor=P.ElasticMaterial(390e9,.28;expansion_per_K=4.7e-6)
    steel=P.ElasticMaterial(2e11,.30;expansion_per_K=1.15e-5,yield_Pa=400e6)
    materials=[material[i]==:armor ? armor : steel for i in solid.thermal_cells]
    anchors=Dict(3i-3+k=>0. for i in axes(solid.mesh.coordinates,2) for k in 1:3 if iszero(solid.mesh.coordinates[3,i]))
    pressures=[(f.element,f.axis,f.side,outlet_pressure_Pa+channel.pressure_drop_Pa*(1-grid.centres_m[3,f.thermal_cell]/length_m))
        for f in solid.exposed_faces if f.neighbour_thermal_cell!=0 && material[f.neighbour_thermal_cell]==:coolant]
    wall=P.evaluate_wall_fea(solid,thermal,materials;reference_temperature_K=inlet_K,dirichlet=anchors,pressure_faces=pressures)
    steel_cells=findall(==(:steel),material);armor_cells=findall(==(:armor),material)
    steel_stress=maximum(p.von_mises_Pa for p in wall.stress.points if materials[p.element]===steel)
    tungsten_stress=maximum(p.von_mises_Pa for p in wall.stress.points if materials[p.element]===armor)
    Tmin,Tmax=extrema(thermal.temperature_K[steel_cells])
    diameter=2channel_width_m*channel_depth_m/(channel_width_m+channel_depth_m)
    (;projected_area_m2=projected_area,real_area_m2=width*length_m,incident_flux_W_m2=axial_flux*c,
        incident_W=surface.total_power_W,hydraulic_W=hydraulic.hydraulic_power_W,pressure_drop_Pa=channel.pressure_drop_Pa,
        coolant_mass_flow_kg_s=channel.mass_flow_kg_s,coolant_heat_W=thermal.outlet_enthalpy_rise_W,
        coolant_outlet_K=inlet_K+thermal.outlet_enthalpy_rise_W/(cp*channel.mass_flow_kg_s),
        liquid_metal_Re=channel.Reynolds,liquid_metal_Rm=channel.magnetic_Reynolds,
        hydraulic_diameter_m=diameter,liquid_metal_hydraulic_Re=9200velocity_m_s*diameter/.0018,
        max_segment_axial_field_change=maximum(s.axial_field_relative_change for s in channel.segments),
        steel_minimum_K=Tmin,steel_maximum_K=Tmax,tungsten_peak_K=maximum(thermal.temperature_K[armor_cells]),
        steel_peak_stress_Pa=steel_stress,tungsten_peak_stress_Pa=tungsten_stress,
        steel_window_margin_K=min(Tmin-623.15,823.15-Tmax),steel_yield_margin_Pa=400e6-steel_stress,
        thermal_balance=thermal.balance.relative_defect,solid_force_balance=wall.net_force_relative_defect,
        hex8_elements=size(solid.mesh.cells,2),pipe_energy_defect=channel.relative_energy_defect)
end

"""Size independent LiPb supply and return pipes outside both target end caps.

The Darcy solve is evaluated at the total bank flow divided among physical
parallel pipes. The separate electromagnetic allowance is the inductionless
short-circuit dissipation at the sampled perpendicular field and the declared
velocity ceiling. Flow balance between modules and the distributor interface
are outside this pipe calculation.
"""
function open_target_external_pipes(field,assembly,ports,flow_by_port_kg_s;
    pipes_per_port,diameter_m,supply_radius_m,return_radius_m,external_z_m,
    roughness_m,minor_loss_coefficient,velocity_ceiling_factor)
    P=Plant;N=Neutronics
    length(ports)==length(flow_by_port_kg_s)==2 && pipes_per_port>=3 ||
        throw(ArgumentError("external target pipes require the two physical end banks"))
    all(x->isfinite(x)&&x>0,(diameter_m,supply_radius_m,return_radius_m,external_z_m)) &&
        velocity_ceiling_factor>=1 || throw(ArgumentError("invalid external pipe dimensions"))
    radius=diameter_m/2
    return_radius_m-supply_radius_m>diameter_m && 2supply_radius_m*sinpi(1/pipes_per_port)>diameter_m ||
        throw(ArgumentError("external target pipe envelopes intersect"))
    geometry=assembly.geometry
    bore=first(geometry.solids[only(assembly.port_indices)].nodes)
    opening_radius=max(abs(bore.lo[1]),abs(bore.hi[1]),abs(bore.lo[2]),abs(bore.hi[2]))
    supply_radius_m-radius>opening_radius ||
        throw(ArgumentError("external target pipes intrude into the optical aperture"))
    warm=setdiff(eachindex(geometry.regions),assembly.winding_regions)
    material_boxes=[first(geometry.solids[geometry.regions[i].outer].nodes) for i in warm]
    highest_z=maximum(max(abs(box.lo[3]),abs(box.hi[3])) for box in material_boxes)
    # Leave space for a distinct distribution plate behind the cap.
    local_z=highest_z+.06
    external_z_m>local_z || throw(ArgumentError("external pipe outlet is inside the blanket envelope"))
    pipe_length=external_z_m-local_z
    rho=9200.;mu=.0018;sigma=8e5
    area=π*radius^2
    map(eachindex(ports)) do i
        side=sign(ports[i]["z_m"])
        side!=0 || throw(ArgumentError("external pipe needs a signed target end"))
        pipe_flow=flow_by_port_kg_s[i]/(rho*pipes_per_port)
        velocity=pipe_flow/area
        fluid=P.darcy_pressure_drop(;length_m=pipe_length,diameter_m,density_kg_m3=rho,
            viscosity_Pa_s=mu,velocity_m_s=velocity,roughness_m,minor_loss_coefficient)
        sync_flow=fluid.flow_m3_s*pipes_per_port*rho
        isapprox(sync_flow,flow_by_port_kg_s[i];rtol=1e-12,atol=0) ||
            error("parallel target pipes do not carry the full bank mass flow")
        Rm=4π*1e-7*sigma*velocity*velocity_ceiling_factor*diameter_m
        Rm<=.1 || throw(DomainError(Rm,"external target pipe exceeds the declared inductionless range"))
        routes=map((supply_radius_m,return_radius_m)) do r
            stations=range(local_z,external_z_m;length=65)
            samples=map(0:pipes_per_port-1) do j
                theta=2π*j/pipes_per_port
                x,y=r*cos(theta),r*sin(theta)
                offsets=((0.,0.),(radius,0.),(0.,radius),(-radius,0.),(0.,-radius))
                maximum(stations) do z
                    maximum(offsets) do (dx,dy)
                        point=(x+dx,y+dy,side*z)
                        any(region->N.contains_point(geometry.solids[geometry.regions[region].outer],point),assembly.winding_regions) &&
                            throw(DomainError(point,"external pipe samples intersect a winding"))
                        B=first(field.sample(point))
                        abs2(B[1])+abs2(B[2])
                    end
                end
            end
            Bperp2=maximum(samples)
            magnetic=sigma*(velocity_ceiling_factor*velocity)^2*Bperp2*area*pipe_length*pipes_per_port
            nominal=fluid.hydraulic_power_W*pipes_per_port
            (;radius_m=r,nominal_hydraulic_W=nominal,magnetic_allowance_W=magnetic,
                declared_hydraulic_W=nominal+magnetic,peak_sampled_transverse_field_T=sqrt(Bperp2),
                declared_pressure_drop_Pa=(nominal+magnetic)/(pipe_flow*pipes_per_port))
        end
        (;port_z_m=ports[i]["z_m"],pipe_start_z_m=side*local_z,pipe_end_z_m=side*external_z_m,
            pipes_per_port,diameter_m,bank_mass_flow_kg_s=sync_flow,velocity_m_s=velocity,
            fluid_Re=fluid.Reynolds,magnetic_Re_upper=Rm,supply=routes[1],return_pipe=routes[2])
    end
end
