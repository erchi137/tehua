"""Numerical resolutions for finite-window review and production sampling.

Physical observation times, geometry, materials and loads come from the candidate.
"""
function l5_verification_fidelity_preset(fidelity::Int)
    fidelity in (2,3) || throw(ArgumentError("full L5 verification fidelity must be 2 or 3"))
    fidelity==2 ? (;neutronics=(;histories=1024,batch_size=128)) :
        (;neutronics=(;histories=51_200,batch_size=512))
end

mainline_l5_fields(table,keys::Tuple)=NamedTuple{Symbol.(keys)}(Tuple(table[k] for k in keys))

function mainline_l5_materials(data,library)
    N=Neutronics;P=Plant
    materials=Dict{String,N.TransportMaterial}();densities=Dict{String,Float64}()
    conductivity=Dict{String,Float64}();elastic=Dict{String,P.ElasticMaterial}()
    limits=Dict{String,Tuple{Float64,Float64}}()
    for (name,row) in data
        density=row["density_kg_m3"]
        composition=N.isotope_number_densities(library;density_kg_m3=density,
            element_mass_fractions=row["element_mass_fractions"],isotope_atom_fractions=get(row,"isotope_atom_fractions",Dict()))
        materials[name]=N.material_from_composition(name,composition,library;
            displacement_threshold_eV=row["displacement_threshold_eV"])
        densities[name]=density
        if haskey(row,"conductivity_W_m_K")
            conductivity[name]=row["conductivity_W_m_K"]
            limits[name]=Tuple(row["temperature_limits_K"])
        end
        if haskey(row,"elastic")
            m=row["elastic"]
            elastic[name]=P.ElasticMaterial(m["young_Pa"],m["poisson"];
                expansion_per_K=m["expansion_per_K"],yield_Pa=m["yield_Pa"])
        end
    end
    (;materials,densities,conductivity,elastic,limits)
end

function mainline_l5_plant(assembly,data,properties,g)
    # Only the installed passages supply primary thermal ports.
    region(name)=something(findfirst(r->r.name==name,assembly.geometry.regions),0)
    transport_materials=properties.materials
    parse_patch(row)=merge(mainline_l5_fields(row,("axis","normal","plane_m","lower_m","upper_m")),
        (;region=region(row["region"])))
    electrical_keys=("viscosity_Pa_s","electrical_conductivity_S_m","mean_velocity_m_s")
    cycle_keys=("sink_K","compressor_inlet_K","low_pressure_Pa","high_pressure_Pa","turbine_efficiency",
        "compressor_efficiency","generator_efficiency","recuperator_effectiveness","minimum_pinch_K",
        "hot_side_pressure_loss_fraction","cold_side_pressure_loss_fraction")
    coolant=map(data["coolant_passages"]) do p
        material=p["material"]
        parameters=merge(mainline_l5_fields(p,electrical_keys),(;density_kg_m3=properties.densities[material]))
        common=mainline_l5_fields(p,("name","material","axis","direction","lower_m","upper_m",
            "inlet_K","heat_capacity_J_kg_K","outlet_gauge_pressure_Pa"))
        merge(common,(;parameters,host_region=region(p["host_region"]),
            primary_loop=get(p,"primary_loop",p["name"]),cycle_parameters=mainline_l5_fields(p["cycle"],cycle_keys)))
    end
    all(r->haskey(transport_materials,r.material),assembly.geometry.regions) ||
        throw(ArgumentError("a warm or winding layer has no evaluated material"))
    grid_edges=map(v->Float64.(v),get(data,"thermal_edges_m",[Float64[],Float64[],Float64[]]))
    length(grid_edges)==3 || throw(ArgumentError("three axes of optional thermal refinement planes required"))
    layout=benchmark_k_embed_coolant_passages(assembly,coolant;required_edges=Tuple(grid_edges))
    wall_anchors=[mainline_l5_fields(row,("components","lower_m","upper_m")) for row in data["wall_anchors"]]
    target_patches=parse_patch.(data["target_patches"])
    wall_power_patches=Dict(name=>parse_patch.(rows) for (name,rows) in get(data,"wall_power_patches",Dict()))
    winding=data["winding"]
    support_half_width_m=Float64(winding["support_half_width_m"])
    winding_material=properties.elastic[winding["elastic_material"]]
    support_material=properties.elastic[winding["support_elastic_material"]]
    magnet=g["magnet_engineering"]
    assembly_temperature_K=winding["assembly_temperature_K"]
    operating_temperature_K=magnet["operating_temperature_K"]
    components=Tuple(winding["anchor_components"])
    !isempty(components) && allunique(components) && all(in(1:3),components) ||
        throw(ArgumentError("declare winding anchor Cartesian components"))
    stations=Int.(winding["anchor_stations"])
    !isempty(stations) && allunique(stations) || throw(ArgumentError("declare winding mounting stations"))
    anchor=(point,station,node)->station in stations ? components : ()
    winding_cards=map(assembly.mainline_coils) do coil
        all(in(axes(coil.vertices_m,2)),stations) || throw(ArgumentError("winding mount station outside declared coil"))
        support_half_width_m>coil.radius_m && sqrt(2)*support_half_width_m-coil.radius_m<assembly.mainline_radial_build.clearance ||
            throw(ArgumentError("winding support violates the mainline clearance"))
        settings=(;assembly_temperature_K,operating_temperature_K,anchor,strain_limit=winding["strain_limit"],
            mainline_design=magnet,mainline_build=assembly.mainline_radial_build)
        (;settings,winding_material,support_material,mesh_parameters=(;support_half_width_m))
    end
    warm_names=Set(r.material for (i,r) in pairs(layout.assembly.geometry.regions) if i ∉ assembly.winding_regions)
    temperature_limits_K=Dict(k=>properties.limits[k] for k in sort!(collect(warm_names)))
    warm_layout=(;layout,target_patches,wall_power_patches,wall_anchors,winding_cards,temperature_limits_K,
        wall_reference_K=data["wall_reference_K"],external_loops=nothing,
        conductivity_W_m_K=properties.conductivity,elastic_materials=properties.elastic)
    if get(data,"toroidal_reference_target",false)
        warm_layout=merge(warm_layout,(;toroidal_reference_target_area_m2=data["target_area_m2"]))
    end
    if haskey(data,"support_heat_rejection")
        jacket=mainline_l5_fields(data["support_heat_rejection"],("film_W_m2_K","sink_K"))
        warm_layout=merge(warm_layout,(;support_heat_rejection=jacket))
    end
    services=mainline_l5_fields(data["power_services"],("wall_plug_efficiency","pump_efficiency","cold_static_heat_W",
        "ambient_temperature_K","cryogenic_second_law_efficiency","tritium_processing_W","vacuum_W","utilities_W"))
    power_services=merge(services,(;cold_temperature_K=operating_temperature_K))
    fuel=data["fuel_cycle"]
    fuel_parameters=(;residence_s=Tuple(fuel["residence_s"]),permeation_s_inv=Tuple(fuel["permeation_s_inv"]))
    parameters=(;power_services,fuel_parameters,fuel_horizon_s=fuel["horizon_s"])
    coolant_field=Symbol(data["coolant_field"])
    (;assembly=layout.assembly,plant=(;parameters,warm_layout,coolant_field))
end

function mainline_l5_terminal_profiles(design,shells)
    expected=length(shells.centers)
    fields=(design.profiles["electron_density_m3"],design.temperatures["ion_keV"].*1000,
        design.temperatures["electron_keV"].*1000)
    design.profiles["shell_edges_m"]==shells.edges && expected>=2 &&
        all(v->length(v)==expected && all(x->isfinite(x)&&x>0,v),fields) ||
        throw(ArgumentError("positive terminal density and temperatures on the declared mainline radial grid required"))
    fields
end

function mainline_l5_kinetics(design,shells,profiles,controls,fidelity)
    F=FusionConceptStage01;SI=F.Types;g=design.config["geometry"]
    n,Ti,Te=profiles
    a=g["radius_m"]
    radius=a*controls["kinetic_seed_radius_fraction"]
    0<radius<a || throw(ArgumentError("kinetic launch must lie within the plasma radius"))
    j=clamp(searchsortedlast(shells.centers,radius),1,length(n)-1)
    dx=shells.centers[j+1]-shells.centers[j]
    fraction=clamp((radius-shells.centers[j])/dx,0.,1.)
    sample(p)=(1-fraction)*p[j]+fraction*p[j+1]
    slope(p)=log(p[j+1]/p[j])/dx
    density=sample(n);ion=sample(Ti)*SI.SI_ELEMENTARY_CHARGE_C;electron=sample(Te)*SI.SI_ELEMENTARY_CHARGE_C
    mD,mT=Edge.masses[1:2];me=SI.SI_ELECTRON_MASS_KG
    nuD=F.Physics.thermal_ion_pitch_frequency(ion/SI.SI_BOLTZMANN_J_K,density,mD,1)
    nuT=F.Physics.thermal_ion_pitch_frequency(ion/SI.SI_BOLTZMANN_J_K,density,mT,1)
    nue=nuD*sqrt(2mD/me)*(ion/electron)^1.5
    fd=design.fuel.deuterium_fraction
    species=[GK.NeoclassicalSpecies(mD,1,fd*density,ion,slope(n),slope(Ti),nuD),
        GK.NeoclassicalSpecies(mT,1,(1-fd)*density,ion,slope(n),slope(Ti),nuT),
        GK.NeoclassicalSpecies(me,-1,density,electron,slope(n),slope(Te),nue)]
    cylindrical=g["metric"]=="cylindrical"
    seed_position=(cylindrical ? radius : g["major_radius_m"]+radius,0.,0.)
    half_length_m=controls["kinetic_half_length_m"]
    if cylindrical
        half_length_m<g["length_m"]/2 || throw(ArgumentError("kinetic trace window exceeds the declared axial half length"))
    end
    duration_s=controls["kinetic_duration_s"]
    mode_numbers=controls["kinetic_modes"]
    mode=GK.PerpendicularModes(Int(mode_numbers[1]),mode_numbers[2],mode_numbers[3])
    (;seed_position,radial_direction=(1.,0.,0.),half_length_m,trace_points=fidelity==2 ? 25 : 65,
        kinetic_stride=fidelity==2 ? 6 : 8,reference_radius_m=cylindrical ? a : g["major_radius_m"],
        physical_species=species,reference_mass_kg=mD,reference_temperature_J=ion,reference_density_m3=density,
        parallel_boundary=cylindrical ? :open : :closed,require_periodic_seam=!cylindrical,
        allow_local_closed_trace=!cylindrical && fidelity==2,
        parallel_cells=fidelity==2 ? 4 : 8,magnetic_moment_cells=fidelity==2 ? 2 : 4,pitch_cells=fidelity==2 ? 24 : 48,
        bootstrap_pitch_cells=8,bootstrap_energy_cells=8,perpendicular_modes=mode,
        duration_s,maximum_step_s=duration_s/(fidelity==2 ? 8 : 24),
        amplitude=controls["kinetic_amplitude"],extend_until_stationary=false)
end

function mainline_l5_transport_geometry(g,shells,coils,data,fidelity)
    N=Neutronics
    layers=Dict(k=>v isa AbstractString ? v :
        [(;thickness_m=p["thickness_m"],material=get(p,"material",nothing)) for p in v] for (k,v) in data["layer_materials"])
    declared_neutronics=get(g,"neutron_transport",Dict())
    isempty(get(declared_neutronics,"apertures",[])) ||
        throw(ArgumentError("angular aperture masks need declared 3D port solids for full L5 verification"))
    aperture=get(declared_neutronics,"end_aperture_radius_m",nothing)
    ports=N.TriangleSolid[]
    if aperture!==nothing
        g["metric"]=="cylindrical" && 0<aperture<g["radius_m"]*cospi(1/16) ||
            throw(ArgumentError("axial port must fit wholly inside the cylindrical cap"))
        radial=g["radial_build"]
        extent=g["length_m"]/2+sum(radial[k] for k in
            ("sol_m","first_wall_m","blanket_m","shield_m","vessel_and_gap_m","support_m"))+g["radius_m"]
        push!(ports,N.cylinder_solid((0.,0.,-extent),(0.,0.,extent),aperture;nsides=fidelity==2 ? 16 : 32))
    end
    N.reactor_transport_geometry(g,shells,coils;layer_materials=layers,ports,
        winding_materials=fill(data["winding"]["transport_material"],length(coils)),
        npoloidal=fidelity==2 ? 16 : 32,ntoroidal=fidelity==2 ? 24 : 48,coil_sides=fidelity==2 ? 8 : 16,
        rim_steps=fidelity==2 ? 2 : 4)
end

"""Build the seven-pillar finite-window reactor from declared Stage 7.5 inputs.

The candidate's `l5_verification` table supplies physical inputs absent from the
shell model (isotopic materials, coolant passages, receiver patches, mount
fixtures and finite observation windows). Missing inputs reject the handoff.
"""
function mainline_bundle_design_builder(design;fidelity::Int=2,allow_reference_envelope::Bool=true,
        oracle_manifest_path=FusionConceptStage01.HIFI_REVIEW_MANIFEST,oracle_manifest=nothing)
    F=FusionConceptStage01;N=Neutronics
    l5_verification_fidelity_preset(fidelity)
    design.applicable===true && design.config!==nothing && !isempty(design.coils) ||
        throw(ArgumentError("an applicable, scoped L5 candidate with physical coils is required"))
    g=design.config["geometry"]
    g["metric"] in ("cylindrical","toroidal") && all(k->haskey(g,k),("radial_build","magnet_engineering")) ||
        throw(ArgumentError("cylindrical or toroidal geometry with radial build and magnet engineering required"))
    declared=Dict(k=>v for (k,v) in g if k!="curve_coils")
    exported=Dict(k=>v for (k,v) in design.geometry if k!="winding_paths")
    declared==exported || throw(ArgumentError("bundle geometry differs from its candidate declaration"))
    is_reference=!haskey(design.config,"l5_verification")
    reference=if is_reference
        allow_reference_envelope || throw(ArgumentError("candidate has no l5_verification physical declaration"))
        synthesize_l5_reference_envelope(design;fidelity)
    else
        nothing
    end
    data=is_reference ? reference.data : design.config["l5_verification"]
    data isa AbstractDict || throw(ArgumentError("l5_verification must be a physical declaration table"))
    isempty(design.equilibrium) && throw(ArgumentError("missing terminal magnetic assessment"))
    isempty(design.winding_loads) && throw(ArgumentError("missing terminal winding-load observations"))
    fuel=fuel_applicability(get(design.config,"fuel_mixture",get(design.config,"dt_fuel",nothing)))
    fuel.applicable && fuel.fuel.deuterium_fraction==design.fuel.deuterium_fraction ||
        throw(ArgumentError("bundle fuel composition differs from its candidate declaration"))
    run=design.config["run"]
    edges=get(()->collect(range(0.,g["radius_m"];length=run["shells"]+1)),run,"shell_edges_m")
    shells=F.benchmark_shell_geometry(g,edges)
    profiles=mainline_l5_terminal_profiles(design,shells)
    library=N.load_processed_library()
    properties=mainline_l5_materials(data["materials"],library)
    base=is_reference ? reference.base : mainline_l5_transport_geometry(g,shells,design.coils,data,fidelity)
    (;assembly,plant)=mainline_l5_plant(base,data,properties,g)
    magnet=F.shell_magnet_engineering(g,shells)
    identity(coils)=F.winding_geometry_identity(F.canonical_winding.(coils))
    identity(magnet.coils)==identity(assembly.mainline_coils) ||
        throw(ArgumentError("mainline winding pack and orbit/irradiation coils differ"))
    mapping=(;geometry=g,shell_geometry=shells,magnet,surfaces=assembly.surfaces,parameters=(;),
        declaration=is_reference ? Dict("irradiation_time_s"=>data["fuel_cycle"]["horizon_s"]) : Dict())
    # The actual warm material mass is finite. Separate source bins are
    # independent responses through the same irradiated inventory.
    mass=0.
    for (i,region) in pairs(assembly.geometry.regions)
        i in assembly.winding_regions && continue
        solids=assembly.geometry.solids
        volume=solids[region.outer].volume_m3-sum(j->solids[j].volume_m3,
            (j for j in region.excluded if j ∉ assembly.port_indices);init=0.)
        if !isempty(assembly.port_indices) && only(assembly.port_indices) in region.excluded
            axial_span(i)=solids[i].nodes[1].hi[3]-solids[i].nodes[1].lo[3]
            port=only(assembly.port_indices)
            cut=solids[port].volume_m3/axial_span(port)
            volume-=cut*(axial_span(region.outer)-axial_span(first(region.excluded)))
        end
        volume>0 || throw(DomainError(volume,"nonpositive installed material volume"))
        mass+=properties.densities[region.material]*volume
    end
    c=299_792_458.
    neutronics=(;materials=properties.materials,seed=20261207,settings=(;parameters=String[],threaded=true),
        initial_nuclear_mass_energy_J=fill(mass*c^2,length(shells.centers)))
    kinetics=mainline_l5_kinetics(design,shells,profiles,data,fidelity)
    density,Ti,Te=profiles
    plasma=Dict("axis_density_m3"=>first(density),"edge_density_fraction"=>last(density)/first(density),
        "initial_electron_axis_eV"=>first(Te),"initial_electron_edge_eV"=>last(Te),
        "initial_ion_axis_eV"=>first(Ti),"initial_ion_edge_eV"=>last(Ti))
    hybrid_inputs=benchmark_k_hybrid_inputs((;assembly,mapping),plasma;
        cells=fidelity==2 ? (4,4,4) : (8,8,12),duration_s=data["mhd_duration_s"],steps=fidelity==2 ? 2 : 8,
        markers=fidelity==2 ? 8 : 64,seed=20261207,
        exterior_temperature_eV=design.config["plasma"]["reservoir_eV"],fuel=design.fuel)
    orbit_duration_s=data["orbit_duration_s"]
    energies_keV=[80.,600.,3500.]
    orbit=(;energies_keV,durations_s=fill(orbit_duration_s,3),
        maximum_steps_s=fill(orbit_duration_s/(fidelity==2 ? 32 : 128),3),
        particles_per_energy=fidelity==2 ? 8 : 64)
    controls=Float64.(data["burn_controls"])
    length(controls)==6 && all(x->isfinite(x)&&0<=x<=1,controls) ||
        throw(ArgumentError("six bounded burn controls required"))
    target_area=data["target_area_m2"]
    target_area>0 && isfinite(target_area) || throw(ArgumentError("positive physical SOL footprint area required"))
    if haskey(design.sol,"target_area_m2")
        isapprox(target_area,design.sol["target_area_m2"];rtol=1e-12,atol=0) ||
            throw(ArgumentError("L5 target area differs from the exported SOL footprint"))
    end
    boundary=assembly.geometry.solids[assembly.plasma_boundary]
    radial_area_m2=g["metric"]=="cylindrical" ? axisymmetric_side_area(boundary) : boundary.area_m2
    duration=data["burn_duration_s"]
    connection_length_m=haskey(design.sol,"connection_length_m") ?
        design.sol["connection_length_m"] : data["sol_connection_length_m"]
    impurities=mainline_l5_fields(data["terminal_impurities"],("ash_fraction","tungsten_fraction_per_charge"))
    support=(;radial_area_m2,target_area_m2=target_area/(1+16controls[4]),connection_length_m,
        burn_energy_cells=fidelity==2 ? 24 : 48,sol_cells=fidelity==2 ? 8 : 16,dt_s=duration/(fidelity==2 ? 4 : 12),
        collision_angle_nodes=fidelity==2 ? 12 : 24,fast_energy_keV=exp.(range(log(4.),log(4100.);length=fidelity==2 ? 12 : 24)))
    burn=(;controls,support,window=(;duration),terminal_impurities=impurities)
    plant_mesh=(;maximum_cell_m=data["thermal_maximum_cell_m"]/(fidelity==2 ? 1 : 2),
        core_cells=fidelity==2 ? 2 : 4,support_layers=fidelity==2 ? 1 : 2)
    if is_reference && g["metric"]=="toroidal"
        plant_mesh=merge(plant_mesh,(;closed_wall_direct_factor_budget_bytes=2*1024^3))
    elseif is_reference
        plant_mesh=merge(plant_mesh,(;open_wall_direct_factor_budget_bytes=2*1024^3))
    end
    # Build on the same triangulation used by transport. Footprint coverage is
    # checked before the expensive trajectory begins.
    plant_input=benchmark_k_warm_plant(assembly,plant;mapping,plant_mesh...)
    target_footprint_areas(plant_input.parameters.grid,plant_input.target_faces,target_area)
    plant=merge(plant_input,(;warm_layout=nothing,parameters=merge(plant_input.parameters,(;retain_wall_stress_points=true))))
    manifest=validate_l5_full_oracle_manifest(oracle_manifest_path)
    oracle_manifest===nothing || oracle_manifest==manifest || throw(ArgumentError("supplied manifest differs from the validated file"))
    review_duration=run["duration_s"]
    task=F.ConceptTask(duration_s=review_duration,step_s=get(data,"mainline_step_s",review_duration/2))
    verification=(;config=design.config,oracle_manifest_path,oracle_manifest=manifest,task,
        synthetic_projection=false,review_finite_window=true,force_finite_window=is_reference)
    envelope=is_reference ? (;envelope_provenance=reference.provenance,envelope_sha256=reference.envelope_sha256) : (;)
    limitations=copy(hybrid_inputs.limitations)
    is_reference && push!(limitations,"3D coolant passages, mounts and BOP cycles use a parametric reference engineering envelope")
    axis=g["metric"]=="toroidal" ? get(get(g,"toroidal_equilibrium",Dict()),"vacuum_axis_seed_RZ_m",
        [g["major_radius_m"]+get(design.equilibrium,"magnetic_axis_shift_m",0.),0.]) : nothing
    (;assembly,mapping,mhd=(;),hybrid=hybrid_inputs.parameters,kinetics,orbit,burn,neutronics,plant,fuel=design.fuel,
        limitations,mainline_verification=verification,axis_seed_RZ_m=axis,envelope...)
end
