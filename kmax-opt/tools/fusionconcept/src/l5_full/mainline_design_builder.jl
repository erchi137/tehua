"""Numerical resolutions for finite-window review and production sampling.

Physical observation times, geometry, materials and loads come from the candidate.
"""
function l5_verification_fidelity_preset(fidelity::Int,source_shells::Int=2)
    fidelity in (2,3) || throw(ArgumentError("full L5 verification fidelity must be 2 or 3"))
    source_shells>0 || throw(ArgumentError("neutron transport needs at least one source shell"))
    fidelity==3 && return (;neutronics=(;histories=51_200,batch_size=512))
    histories=max(256,cld(2048,source_shells))
    (;neutronics=(;histories,batch_size=clamp(histories÷4,64,128)))
end

mainline_l5_fields(table,keys::Tuple)=NamedTuple{Symbol.(keys)}(Tuple(table[k] for k in keys))

function mainline_burn_timing(data,config;fidelity,qualification_window)
    windows=get(data,"burn_windows",nothing)
    external_step=get(data,"mainline_step_s",nothing)
    intervals=fidelity==2 ? 4 : 12
    if windows===nothing
        duration_s=data["burn_duration_s"]
        return (;duration_s,step_s=duration_s/intervals,mainline_step_s=external_step,maximum_inventory_fraction=nothing)
    end
    screen=windows["screening_duration_s"];requested=windows["qualification_duration_s"]
    fraction=windows["maximum_inventory_fraction_per_step"]
    all(x->x isa Real && isfinite(x),(screen,requested,fraction)) && 0<screen<=requested && 0<fraction<1 ||
        throw(ArgumentError("invalid screening or qualification burn declaration"))
    isapprox(requested,config["run"]["duration_s"];rtol=1e-12,atol=0) ||
        throw(ArgumentError("qualification duration differs from the candidate physical task"))
    if !qualification_window
        return (;duration_s=screen,step_s=screen/intervals,mainline_step_s=external_step,maximum_inventory_fraction=nothing)
    end
    native_step=config["run"]["step_s"]
    isfinite(native_step) && 0<native_step<=requested || throw(ArgumentError("invalid candidate mainline step"))
    refinement=fidelity==2 ? 1 : 2
    (;duration_s=requested,step_s=min(requested/intervals,native_step/refinement),
        mainline_step_s=something(external_step,native_step),maximum_inventory_fraction=fraction/refinement)
end

function limit_burn_inventory_step(s,burn)
    fraction=get(burn,:maximum_inventory_fraction,nothing)
    fraction===nothing && return s
    inventory=burn.original_inventory
    inventory.status=="computed" || throw(ArgumentError("a declared thermal inventory is required to bound the burn step"))
    n=vec(inventory.density'*inventory.volumes);U=vec(inventory.energy'*inventory.volumes)
    ni=n[1]+n[2];Ui=U[1]+U[2]
    thermal_speed=sqrt((2/3)*(Ui/ni+U[4]/n[4])/s.g.fuel.effective_mass_kg)
    # The mirror escape term is bounded by loss cone times the inverse transit
    # time at any collision frequency. Face transport and heat use measured SI ports.
    rates=Dict("ion_radial_power"=>abs(s.physical_fluxes.ion_conductive_W)/Ui,
        "electron_radial_power"=>abs(s.physical_fluxes.electron_conductive_W)/U[4],
        "particle_outflow"=>abs(s.physical_fluxes.outward_particles_s)/ni+s.transport.loss_cone*thermal_speed/s.half_length)
    heater=get(s,:auxiliary_heater,nothing)
    if heater!==nothing
        rates["ion_heating"]=heater.total_power_W*heater.ion_fraction/Ui
        rates["electron_heating"]=heater.total_power_W*(1-heater.ion_fraction)/U[4]
    end
    seed=project_shell_burn_population(inventory,s.g,s.volume)
    events=seed.initial_projection["initial_shell_neutron_s"]
    rates["fuel_consumption"]=events/min(n[1],n[2])
    all(x->isfinite(x) && x>=0,values(rates)) || throw(ArgumentError("invalid burn inventory turnover rates"))
    peak=maximum(values(rates))
    dt=iszero(peak) ? s.dt : min(s.dt,fraction/peak)
    merge(s,(;dt,inventory_step_bound=Dict("maximum_fraction"=>fraction,"rates_s_inv"=>rates,
        "declared_maximum_step_s"=>s.dt,"actual_maximum_step_s"=>dt)))
end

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

function mainline_declared_limiter(assembly,data,g)
    card=get(data,"toroidal_limiter",nothing)
    card===nothing && return nothing
    g["metric"]=="toroidal" && !get(data,"toroidal_reference_target",false) ||
        throw(ArgumentError("installed limiter bays require a toroidal design"))
    bays=[(;name=b["name"],axis=b["axis"],armor_m=b["armor_m"],lower_m=Tuple(b["lower_m"]),upper_m=Tuple(b["upper_m"]))
        for b in card["bays"]]
    allunique(b.name for b in bays) || throw(ArgumentError("installed limiter bay names must be distinct"))
    target=benchmark_k_closed_target_bays(assembly,bays;armor_material=card["armor_material"],backing_material=card["backing_material"])
    isapprox(target.area_m2,data["target_area_m2"];rtol=1e-12) || throw(ArgumentError("declared SOL footprint differs from the installed limiter area"))
    seeds=Tuple.(card["launches_m"]);arc=card["arc_limit_m"];step=card["maximum_step_m"]
    !isempty(seeds) && allunique(seeds) && all(p->length(p)==3 && all(isfinite,p),seeds) &&
        isfinite(arc) && isfinite(step) && arc>step>0 || throw(ArgumentError("invalid limiter SOL launches or trace spacing"))
    (;target,closed_sol=(;launches_m=seeds,arc_limit_m=arc,maximum_step_m=step),measurement_start_s=card["measurement_start_s"])
end

function mainline_l5_plant(assembly,data,properties,g;limiter=nothing)
    winding=data["winding"]
    support_half_width_m=Float64(winding["support_half_width_m"])
    support_profile=Symbol(get(winding,"support_profile","square"))
    support_profile in (:square,:circular) || throw(ArgumentError("unsupported winding support profile"))
    reference_winding_support_clears(assembly,g,assembly.mainline_coils,support_half_width_m;profile=support_profile) ||
        throw(ArgumentError("winding support violates the mainline clearance"))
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
    grid_edges=[Float64[x for x in axis] for axis in get(data,"thermal_edges_m",((),(),()))]
    length(grid_edges)==3 || throw(ArgumentError("three axes of optional thermal refinement planes required"))
    target_patches=if limiter===nothing
        parse_patch.(data["target_patches"])
    else
        target=limiter.target
        existing=get(data,"target_patches",[])
        patch_id(p)=(p.axis,p.normal,p.plane_m,Tuple(p.lower_m),Tuple(p.upper_m),p.region)
        isempty(existing) || Set(patch_id.(parse_patch.(existing)))==Set(patch_id.(target.target_patches)) ||
            throw(ArgumentError("receiver patches differ from the physical limiter faces"))
        all(b->any(p->p.host_region==b.host_region,coolant),target.backings) ||
            throw(ArgumentError("each installed limiter backing needs a physical coolant passage"))
        for a in 1:3
            append!(grid_edges[a],target.required_edges[a])
        end
        target.target_patches
    end
    if get(get(data,"design_basis",Dict()),"schema","")=="axial_installed_engineering_v1"
        # The cell centre used to tag a receiver must lie on its material.
        # Fit the cap tiles and the full wall thickness on both end planes.
        for p in target_patches
            p.axis==3 && p.region>0 || throw(ArgumentError("axial collectors require end-cap material faces"))
            for a in 1:2, x in (p.lower_m[a],p.upper_m[a])
                any(y->isapprox(y,x;rtol=0,atol=32eps(max(abs(x),1.))),grid_edges[a]) || push!(grid_edges[a],x)
            end
            box=first(assembly.geometry.solids[assembly.geometry.regions[p.region].outer].nodes)
            push!(grid_edges[3],box.lo[3],box.hi[3],p.plane_m)
        end
        foreach(unique!,grid_edges)
    end
    layout=benchmark_k_embed_coolant_passages(assembly,coolant;required_edges=Tuple(grid_edges))
    wall_anchors=[mainline_l5_fields(row,("components","lower_m","upper_m")) for row in data["wall_anchors"]]
    wall_power_patches=Dict(name=>parse_patch.(rows) for (name,rows) in get(data,"wall_power_patches",Dict()))
    winding_material=properties.elastic[winding["elastic_material"]]
    support_material=properties.elastic[winding["support_elastic_material"]]
    magnet=g["magnet_engineering"]
    assembly_temperature_K=winding["assembly_temperature_K"]
    operating_temperature_K=magnet["operating_temperature_K"]
    isfinite(assembly_temperature_K) && 0<operating_temperature_K<=assembly_temperature_K ||
        throw(ArgumentError("invalid winding operating or assembly temperature"))
    components=Tuple(winding["anchor_components"])
    !isempty(components) && allunique(components) && all(in(1:3),components) ||
        throw(ArgumentError("declare winding anchor Cartesian components"))
    stations=Int.(winding["anchor_stations"])
    !isempty(stations) && allunique(stations) || throw(ArgumentError("declare winding mounting stations"))
    frame=get(winding,"anchor_frame","fixed")
    contraction=support_material.expansion_per_K*(operating_temperature_K-assembly_temperature_K)
    mesh_parameters=support_profile==:square ? (;support_half_width_m) : (;support_half_width_m,support_profile)
    winding_cards=map(assembly.mainline_coils) do coil
        all(in(axes(coil.vertices_m,2)),stations) || throw(ArgumentError("winding mount station outside declared coil"))
        anchor=winding_anchor_boundary(coil,stations,components,frame,contraction)
        settings=(;assembly_temperature_K,operating_temperature_K,anchor,strain_limit=winding["strain_limit"],
            mainline_design=magnet,mainline_build=assembly.mainline_radial_build)
        (;settings,winding_material,support_material,mesh_parameters)
    end
    warm_names=Set(r.material for (i,r) in pairs(layout.assembly.geometry.regions) if i ∉ assembly.winding_regions)
    temperature_limits_K=Dict(k=>properties.limits[k] for k in sort!(collect(warm_names)))
    warm_layout=(;layout,target_patches,wall_power_patches,wall_anchors,winding_cards,temperature_limits_K,
        wall_reference_K=data["wall_reference_K"],external_loops=mainline_external_loops(data,data["coolant_passages"]),
        conductivity_W_m_K=properties.conductivity,elastic_materials=properties.elastic)
    if haskey(data,"radial_heat_receiver")
        g["metric"]=="cylindrical" && data["radial_heat_receiver"]=="cylindrical_first_wall" ||
            throw(ArgumentError("unrecognized radial heat receiver"))
        any(k->haskey(wall_power_patches,k),("ion_radial_loss","electron_radial_loss")) &&
            throw(ArgumentError("duplicate radial heat receiver"))
        warm_layout=merge(warm_layout,(;radial_heat_receiver=data["radial_heat_receiver"]))
    end
    limiter===nothing || (warm_layout=merge(warm_layout,(;closed_target_blocks=closed_target_blocks(limiter.target))))
    if get(data,"toroidal_reference_target",false)
        warm_layout=merge(warm_layout,(;toroidal_reference_target_area_m2=data["target_area_m2"]))
    elseif get(data,"cylindrical_reference_target",false)
        warm_layout=merge(warm_layout,(;cylindrical_reference_target_area_m2=data["target_area_m2"]))
    end
    if haskey(data,"support_heat_rejection")
        jacket=mainline_l5_fields(data["support_heat_rejection"],("film_W_m2_K","sink_K"))
        warm_layout=merge(warm_layout,(;support_heat_rejection=jacket))
    end
    loads=data["power_services"]
    FusionConceptStage01.shell_fixed_services_W(loads) # also reject double counting
    parts=haskey(loads,"fixed_services_W") ? ("fixed_services_W",) :
        ("tritium_processing_W","vacuum_W","utilities_W")
    services=mainline_l5_fields(loads,("wall_plug_efficiency","pump_efficiency","cold_static_heat_W",
        "ambient_temperature_K","cryogenic_second_law_efficiency",parts...))
    power_services=merge(services,(;cold_temperature_K=operating_temperature_K,
        winding_ohmic_W=get(loads,"winding_ohmic_W",0.)))
    if haskey(loads,"lead_electric_W")
        power_services=merge(power_services,(;lead_electric_W=loads["lead_electric_W"]))
    end
    collector=cold_exhaust_collector(get(data,"sol_boundary",nothing))
    if collector!==nothing
        hasproperty(power_services,:vacuum_W) && power_services.vacuum_W>=collector.electric_W ||
            throw(ArgumentError("installed vacuum total must include cold collector draw"))
    end
    if haskey(loads,"fuel_feed_heater_efficiency")
        eta=loads["fuel_feed_heater_efficiency"]
        FusionConceptStage01.card_number(eta) && 0<eta<=1 || throw(ArgumentError("invalid inlet heating efficiency"))
        power_services=merge(power_services,(;fuel_feed_heater_efficiency=eta))
    end
    service_initial_state(data,power_services)
    fuel=data["fuel_cycle"]
    fuel_parameters=(;residence_s=Tuple(fuel["residence_s"]),permeation_s_inv=Tuple(fuel["permeation_s_inv"]))
    for k in ("reserve_floor_kg","half_life_s")
        haskey(fuel,k) && (fuel_parameters=merge(fuel_parameters,NamedTuple{(Symbol(k),)}((fuel[k],))))
    end
    parameters=(;power_services,fuel_parameters,fuel_horizon_s=fuel["horizon_s"])
    coolant_field=Symbol(data["coolant_field"])
    plant=(;parameters,warm_layout,coolant_field)
    dec_stages=mainline_dec_stages(data,g)
    dec_stages===nothing || (plant=merge(plant,(;dec_stages)))
    (;assembly=layout.assembly,plant)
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

# Recover the pressure-equivalent two-fluid moments of the actual FP seed.
# The exported equilibrium can be a separate steady solve of the same input.
# It cannot supply the initial radial flux of a startup inventory.
function mainline_l5_start_profiles(inventory)
    inventory.status=="computed" || throw(ArgumentError("unavailable shell startup inventory"))
    if get(inventory,:startup_profiles,nothing)!==nothing
        return inventory.startup_profiles
    end
    n=inventory.density[:,4]
    factor=(2/3)./(n.*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C)
    Ti=factor.*vec(sum(view(inventory.energy,:,1:3);dims=2))
    Te=factor.*inventory.energy[:,4]
    all(p->all(x->isfinite(x)&&x>0,p),(n,Ti,Te)) ||
        throw(ArgumentError("nonpositive two-fluid shell startup moments"))
    n,Ti,Te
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
    target=get(design.config,"target",Dict())
    circuit=get(target,"parallel_circuit","resistive_return")
    circuit in ("open_circuit","resistive_return") || throw(ArgumentError("unknown parallel circuit boundary"))
    open_parallel_circuit=circuit=="open_circuit"
    if open_parallel_circuit
        cylindrical && iszero(get(g,"plasma_current_A",0.)) && iszero(get(target,"bias_V",0.)) &&
            !any(k->haskey(design.config,k),("current_drive","beam","radial_dynamics")) ||
            throw(ArgumentError("the open parallel circuit requires unbiased axial collectors and no imposed plasma current or beam"))
    end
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
        parallel_boundary=cylindrical ? :open : :closed,open_parallel_circuit,require_periodic_seam=!cylindrical,
        allow_local_closed_trace=!cylindrical && fidelity==2,
        parallel_cells=fidelity==2 ? 4 : 8,magnetic_moment_cells=fidelity==2 ? 2 : 4,pitch_cells=fidelity==2 ? 24 : 48,
        bootstrap_pitch_cells=8,bootstrap_energy_cells=8,perpendicular_modes=mode,
        duration_s,maximum_step_s=duration_s/(fidelity==2 ? 8 : 24),
        amplitude=controls["kinetic_amplitude"],extend_until_stationary=false)
end

function mainline_l5_transport_geometry(g,shells,coils,data,fidelity;radial_build=nothing)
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
    build=radial_build===nothing ? FusionConceptStage01.shell_radial_build(g,shells,coils) : radial_build
    coil_sides=fidelity==2 ? 8 : 16
    # Preserve the conductor area and the existing clearance gate for the
    # polygon's outward radius error. Refine only when that error would fail it.
    radius_scale_limit=min(reference_winding_pair_clearance(coils).radius_scale,
        get(data,"reference_winding_radius_scale_limit",Inf))
    while true
        scale=sqrt(2π/(coil_sides*sinpi(2/coil_sides)))
        scale<radius_scale_limit &&
            all(c->build.clearance>c.radius_m*((c.radius_m*scale)/c.radius_m-1),coils) && break
        coil_sides<512 || throw(ArgumentError("insufficient radial clearance for winding support"))
        coil_sides*=2
    end
    N.reactor_transport_geometry(g,shells,coils;layer_materials=layers,ports,
        winding_materials=fill(data["winding"]["transport_material"],length(coils)),
        npoloidal=fidelity==2 ? 16 : 32,ntoroidal=fidelity==2 ? 24 : 48,coil_sides,
        rim_steps=fidelity==2 ? 2 : 4)
end

function mainline_burn_energy_cells(data,fidelity)
    minimum_cells=fidelity==2 ? 48 : 96
    cells=get(data,"burn_energy_cells",minimum_cells)
    cells isa Int && cells>=minimum_cells ||
        throw(ArgumentError("burn_energy_cells below verification resolution or non-integer"))
    cells
end

# For an automatic screening mesh, resolve the Maxwellian on its
# velocity scale. The quadratic energy grid has constant delta-v. Using
# shell volumes at their centre adds a term proportional to delta-v^3,
# which can bias the fitted inverse temperature on a cold, coarse mesh.
# Use the production mesh if fewer than four intervals span sqrt(2T/m).
# Explicitly installed meshes and production resolution are immutable.
function thermal_burn_resolution(data,fidelity,inventory)
    n=mainline_burn_energy_cells(data,fidelity)
    (fidelity==2 && !haskey(data,"burn_energy_cells") && inventory!==nothing) || return n
    delta_energy=Edge.burn_energy_nodes_keV(n)[2]*Edge.keV_J
    for k in 1:4, i in axes(inventory.density,1)
        density=inventory.density[i,k]
        iszero(density) && continue
        thermal=(2/3)*inventory.energy[i,k]/density
        isfinite(thermal) && thermal>0 || throw(DomainError(thermal,"invalid thermal energy"))
        thermal<16delta_energy && return mainline_burn_energy_cells(data,3)
    end
    n
end

"""Build the seven-pillar finite-window reactor from declared Stage 7.5 inputs.

The candidate's `l5_verification` table supplies physical inputs absent from the
shell model (isotopic materials, coolant passages, receiver patches, mount
fixtures and finite observation windows). Missing inputs reject the handoff.
"""
function mainline_bundle_design_builder(design;fidelity::Int=2,geometry_fidelity::Int=fidelity,allow_reference_envelope::Bool=true,
        oracle_manifest_path=FusionConceptStage01.HIFI_REVIEW_MANIFEST,oracle_manifest=nothing,burn_initialization=:original_shell,
        qualification_window::Bool=(fidelity==3),wall_factor_budget_bytes::Int=32*1024^3)
    F=FusionConceptStage01;N=Neutronics
    l5_verification_fidelity_preset(fidelity)
    wall_factor_budget_bytes>=0 || throw(ArgumentError("negative wall factor memory budget"))
    geometry_fidelity in (2,3) || throw(ArgumentError("unsupported transport geometry resolution"))
    design.applicable===true && design.config!==nothing && !isempty(design.coils) ||
        throw(ArgumentError("an applicable, scoped L5 candidate with physical coils is required"))
    g=design.config["geometry"]
    g["metric"] in ("cylindrical","toroidal") && all(k->haskey(g,k),("radial_build","magnet_engineering")) ||
        throw(ArgumentError("cylindrical or toroidal geometry with radial build and magnet engineering required"))
    declared=Dict(k=>v for (k,v) in g if k!="curve_coils")
    exported=Dict(k=>v for (k,v) in design.geometry if k!="winding_paths")
    declared==exported || throw(ArgumentError("bundle geometry differs from its candidate declaration"))
    mission=get(design,:comparison_task,nothing)
    physical=mission===nothing ? design.config : F.concept_config(design.config,mission)
    is_reference=!haskey(design.config,"l5_verification")
    reference=if is_reference
        allow_reference_envelope || throw(ArgumentError("candidate has no l5_verification physical declaration"))
        synthesize_l5_reference_envelope(merge(design,(;config=physical));fidelity)
    else
        nothing
    end
    data=is_reference ? reference.data : design.config["l5_verification"]
    data isa AbstractDict || throw(ArgumentError("l5_verification must be a physical declaration table"))
    periodic=get(data,"periodic_initialization",false)
    periodic isa Bool || throw(ArgumentError("periodic_initialization must be boolean"))
    if periodic
        haskey(data,"burn_windows") || throw(ArgumentError("periodic solve needs the complete declared burn window"))
        qualification_window=true
    end
    timing=mainline_burn_timing(data,physical;fidelity,qualification_window)
    fixed_cycle=F.shell_fixed_cycle(physical)
    grid_multiple=1
    if fixed_cycle!==nothing
        run=physical["run"]
        period=last(fixed_cycle["phase_edges_s"])
        cycle_steps=round(Int,period/run["step_s"])
        cycle_steps>=4 && all(x->isapprox(x,round(x);rtol=1e-12,atol=0),
            fixed_cycle["phase_edges_s"]./run["step_s"]) ||
            throw(ArgumentError("all fixed-volume phases must resolve on the declared burn grid"))
        grid_multiple=Base.checked_mul(cycle_steps,Int(fixed_cycle["cycles"]))
        isapprox(grid_multiple*run["step_s"],run["duration_s"];rtol=1e-12,atol=0) ||
            throw(ArgumentError("cycle count disagrees with the declared run"))
    end
    radial=get(physical,"radial_dynamics",nothing)
    if radial!==nothing
        window=physical["run"]["duration_s"]
        F.shell_cycle_period(radial,window)
        isapprox(timing.duration_s,window;rtol=1e-12,atol=0) ||
            throw(DomainError((;screening_window_s=timing.duration_s,declared_cycle_window_s=window),
                "the L5 screening window does not cover the declared radial cycle audit"))
    end
    if !is_reference
        any(k->get(data,k,false),("toroidal_reference_target","cylindrical_reference_target")) &&
            throw(ArgumentError("explicit engineering declarations require installed target patches"))
    end
    isempty(design.equilibrium) && throw(ArgumentError("missing terminal magnetic assessment"))
    isempty(design.winding_loads) && throw(ArgumentError("missing terminal winding-load observations"))
    fuel=mainline_declared_dt(design.config)
    fuel.applicable && fuel.fuel.deuterium_fraction==design.fuel.deuterium_fraction ||
        throw(ArgumentError("bundle fuel composition differs from its candidate declaration"))
    edges=mainline_l5_shell_edges(design.config)
    shells=F.benchmark_shell_geometry(g,edges)
    terminal_profiles=mainline_l5_terminal_profiles(design,shells)
    original_shell=original_shell_burn_inventory(design.config;task=mission,
        shell_edges=get(design.profiles,"shell_edges_m",nothing))
    start_from_shell=burn_initialization==:original_shell && original_shell.status=="computed"
    if haskey(get(design.config,"sol_two_zone",Dict()),"table_electron_densities_m3")
        cold=original_shell.cold_fuel
        start_from_shell && cold.status=="computed" && hasproperty(cold.drives,:edge_impurity) &&
            hasproperty(cold.drives.edge_impurity,:densities_m3) ||
            throw(ArgumentError("density-dependent L5 radiation requires original compiled shell drives"))
    end
    profiles=start_from_shell ? mainline_l5_start_profiles(original_shell) : terminal_profiles
    library=N.load_processed_library()
    properties=mainline_l5_materials(data["materials"],library)
    base=is_reference ? reference.base : mainline_l5_transport_geometry(g,shells,design.coils,data,geometry_fidelity)
    if !is_reference && get(get(data,"design_basis",Dict()),"schema","")=="axial_installed_engineering_v1"
        g["metric"]=="cylindrical" && radial===nothing || throw(ArgumentError("stationary axial installation required"))
        check_axial_support(design.config,base,design.coils)
    end
    limiter=mainline_declared_limiter(base,data,g)
    (;assembly,plant)=mainline_l5_plant(limiter===nothing ? base : limiter.target.assembly,data,properties,g;limiter)
    magnet=F.shell_magnet_engineering(g,shells)
    identity(coils)=F.winding_geometry_identity(F.canonical_winding.(coils))
    identity(magnet.coils)==identity(assembly.mainline_coils) ||
        throw(ArgumentError("mainline winding pack and orbit/irradiation coils differ"))
    installed=reactor_lead_services(plant.parameters.power_services,(;magnet))
    plant=merge(plant,(;parameters=merge(plant.parameters,(;power_services=installed))))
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
    neutron_settings=l5_verification_fidelity_preset(fidelity,length(assembly.source_shells)).neutronics
    neutronics=(;materials=properties.materials,seed=20261207,
        settings=merge((;parameters=String[],threaded=true),neutron_settings),
        initial_nuclear_mass_energy_J=fill(mass*c^2,length(shells.centers)))
    kinetics=mainline_l5_kinetics(design,shells,profiles,data,fidelity)
    density,Ti,Te=profiles
    plasma=Dict("axis_density_m3"=>first(density),"edge_density_fraction"=>last(density)/first(density),
        "initial_electron_axis_eV"=>first(Te),"initial_electron_edge_eV"=>last(Te),
        "initial_ion_axis_eV"=>first(Ti),"initial_ion_edge_eV"=>last(Ti))
    minimum_steps=if haskey(data,"mhd_maximum_step_s")
        requested=data["mhd_duration_s"]
        maximum_step=data["mhd_maximum_step_s"]
        all(F.card_number,(requested,maximum_step)) && 0<maximum_step<=requested<=physical["run"]["duration_s"] &&
            requested/maximum_step<typemax(Int)/2 || throw(ArgumentError("invalid Hybrid time grid"))
        (fidelity==2 ? 1 : 2)*ceil(Int,requested/maximum_step)
    else
        1
    end
    hybrid_parameters(cells,steps,markers)=benchmark_k_hybrid_inputs((;assembly,mapping),plasma;
        cells,duration_s=data["mhd_duration_s"],
        steps=isapprox(data["mhd_duration_s"],physical["run"]["duration_s"];rtol=1e-12) ?
            Base.checked_mul(grid_multiple,cld(max(steps,minimum_steps),grid_multiple)) : max(steps,minimum_steps),
        markers,seed=20261207,
        exterior_padding_cells=limiter===nothing ? 0 : 1,
        exterior_temperature_eV=design.config["plasma"]["reservoir_eV"],fuel=design.fuel,
        shell_start=start_from_shell ? (;centers=shells.centers,profiles) : nothing)
    # Closed kinetic fits require a one-cell interior guard and four
    # independent samples even in the initial feedback predictor. Use the
    # same hierarchy as the closed convergence study, including its markers.
    hybrid_inputs=if limiter===nothing
        hybrid_parameters(fidelity==2 ? (4,4,4) : (8,8,12),fidelity==2 ? 2 : 8,fidelity==2 ? 8 : 64)
    else
        resolution=closed_burn_grid(fidelity==2 ? 0 : 1)
        hybrid_parameters(resolution.hybrid_cells,resolution.hybrid_steps,resolution.hybrid_markers)
    end
    orbit_duration_s=data["orbit_duration_s"]
    energies_keV=[80.,600.,3500.]
    orbit=(;energies_keV,durations_s=fill(orbit_duration_s,3),
        maximum_steps_s=fill(orbit_duration_s/(fidelity==2 ? 32 : 128),3),
        particles_per_energy=fidelity==2 ? 8 : 64)
    name=get(data,"alpha_electron_drag","stix_low_speed_v1")
    name in ("stix_low_speed_v1","maxwellian_speed_v1") || throw(ArgumentError("unknown declared alpha electron drag"))
    alpha_electron_drag=Symbol(name)
    controls=Float64.(data["burn_controls"])
    length(controls)==6 && all(x->isfinite(x)&&0<=x<=1,controls) ||
        throw(ArgumentError("six bounded burn controls required"))
    target_area=data["target_area_m2"]
    target_area>0 && isfinite(target_area) || throw(ArgumentError("positive physical SOL footprint area required"))
    if haskey(design.sol,"target_area_m2")
        isapprox(target_area,design.sol["target_area_m2"];rtol=1e-12,atol=0) ||
            throw(ArgumentError("L5 target area differs from the exported SOL footprint"))
    elseif get(get(data,"design_basis",Dict()),"schema","")=="axial_installed_engineering_v1"
        haskey(design.config,"sol_two_zone") &&
            throw(ArgumentError("the installed axial collector requires its independently evaluated SOL footprint"))
        surface=design.sol["target_geometry"]
        isapprox(target_area,surface["base_area_m2"]*get(surface,"flux_expansion",1.);rtol=1e-12) ||
            throw(ArgumentError("installed cap area differs from the exported collector geometry"))
    end
    boundary=assembly.geometry.solids[assembly.plasma_boundary]
    radial_area_m2=g["metric"]=="cylindrical" ? axisymmetric_side_area(boundary) : boundary.area_m2
    duration=timing.duration_s
    connection_length_m=haskey(design.sol,"connection_length_m") ?
        design.sol["connection_length_m"] : data["sol_connection_length_m"]
    if haskey(get(design.config,"sol_two_zone",Dict()),"table_electron_densities_m3")
        trace=original_shell.cold_fuel.drives.edge_impurity
        haskey(design.sol,"connection_length_m") &&
            isapprox(connection_length_m,trace.connection_length_m;rtol=1e-12,atol=0) &&
            (is_reference || !haskey(data,"sol_connection_length_m") ||
             isapprox(connection_length_m,data["sol_connection_length_m"];rtol=1e-12,atol=0)) ||
            throw(ArgumentError("density-dependent SOL requires a matched physical connection length"))
    end
    impurities=mainline_l5_fields(data["terminal_impurities"],("ash_fraction","tungsten_fraction_per_charge"))
    boundary_data=get(data,"sol_boundary",nothing)
    if cold_exhaust_collector(boundary_data)!==nothing
        data["power_services"]["vacuum_W"]==physical["plant"]["vacuum_W"] ||
            throw(ArgumentError("shell and reactor must bill the same inclusive vacuum load"))
    end
    if boundary_data!==nothing
        fields=("target_recycling_fraction","impurity_pump_area_m2")
        boundary_data isa AbstractDict && setdiff(Set(keys(boundary_data)),Set(["cold_collector"]))==Set(fields) &&
            all(k->FusionConceptStage01.card_number(boundary_data[k]),fields) &&
            0<=boundary_data["target_recycling_fraction"]<1 && boundary_data["impurity_pump_area_m2"]>=0 ||
            throw(ArgumentError("SOL boundary requires target recycling and impurity pump aperture"))
    end
    breaks=get(data,"neutron_breaks_eV",nothing)
    timed=get(data,"neutron_time_strata",periodic)
    timed isa Bool && (timed || breaks===nothing) && (!periodic || (timed && breaks!==nothing)) ||
        throw(ArgumentError("periodic closure needs timed MC with spectral boundaries"))
    support=(;alpha_electron_drag,neutron_breaks_eV=breaks,sol_boundary=boundary_data,radial_area_m2,target_area_m2=target_area/(1+16controls[4]),connection_length_m,
        # Resolve the cold end of the quadratic energy mesh as well as the fusion tail.
        burn_energy_cells=thermal_burn_resolution(data,fidelity,start_from_shell ? original_shell : nothing),
        sol_cells=fidelity==2 ? 8 : 16,dt_s=timing.step_s,
        collision_angle_nodes=fidelity==2 ? 24 : 48,fast_energy_keV=exp.(range(log(4.),log(4100.);length=fidelity==2 ? 12 : 24)))
    if get(data,"auxiliary_heating_mode","thermostat")=="declared_power"
        total_power_W=data["auxiliary_power_W"]
        ion_fraction=data["auxiliary_ion_fraction"]
        total_power_W isa Real && isfinite(total_power_W) && total_power_W>=0 &&
            ion_fraction isa Real && isfinite(ion_fraction) && 0<=ion_fraction<=1 ||
            throw(ArgumentError("finite nonnegative auxiliary power and a bounded ion fraction required"))
        support=merge(support,(;auxiliary_heater=(;total_power_W,ion_fraction)))
    end
    support=merge(support,(;shell_cold_fuel=original_shell.cold_fuel))
    original_inventory=if burn_initialization==:original_shell
        original_shell
    elseif burn_initialization==:terminal_local_diagnostic && fidelity==2
        (;status="diagnostic_local_terminal",reason="local terminal D/T/e profiles are a counterfactual burn start")
    else
        throw(ArgumentError("unsupported burn initialization for this fidelity"))
    end
    if !is_reference && (fidelity==3 || qualification_window)
        terminal=(;physical_duration_s=kinetics.duration_s,physical_maximum_step_s=kinetics.maximum_step_s,
            open_seed_fraction=data["kinetic_seed_radius_fraction"],open_trace_points=kinetics.trace_points,
            declared_open_half_length_m=kinetics.half_length_m,
            closed_maximum_turns=52,closed_half_steps=fidelity==2 ? 48 : 96)
        if g["metric"]=="toroidal"
            angular=fidelity==2 ? (4,4) : (8,8)
            terminal=merge(terminal,(;surface_angular_cells=angular))
            kinetics=merge(kinetics,(;neoclassical_stride=kinetics.kinetic_stride,allow_local_closed_trace=false))
        end
        kinetics=merge(kinetics,(;terminal_hybrid=terminal,
            flux_energy_edges_J=Edge.burn_energy_nodes_keV(support.burn_energy_cells).*Edge.keV_J))
    end
    burn=(;controls,support,window=(;duration),terminal_impurities=impurities,original_inventory,
        kinetic_initialization=start_from_shell ? "original_shell_moments" : "terminal_profile_diagnostic")
    if grid_multiple>1 && isapprox(duration,physical["run"]["duration_s"];rtol=1e-12)
        burn=merge(burn,(;window=(;duration,grid_multiple,spectral_cycle=fixed_cycle)))
    end
    if limiter!==nothing
        start=limiter.measurement_start_s
        isfinite(start) && 0<=start || throw(ArgumentError("invalid limiter measurement start"))
        burn=merge(burn,(;limiter.closed_sol))
        if qualification_window
            start<duration || throw(ArgumentError("limiter measurement starts after the burn window"))
            burn=merge(burn,(;measurement_start_s=start))
        end
    end
    if timing.maximum_inventory_fraction!==nothing
        burn=merge(burn,(;maximum_inventory_fraction=timing.maximum_inventory_fraction))
    end
    plant_mesh=(;maximum_cell_m=data["thermal_maximum_cell_m"]/(fidelity==2 ? 1 : 2),
        core_cells=fidelity==2 ? 2 : 4,support_layers=fidelity==2 ? 1 : 2)
    plant_mesh=merge(plant_mesh,(;closed_wall_direct_factor_budget_bytes=wall_factor_budget_bytes,
        open_wall_direct_factor_budget_bytes=wall_factor_budget_bytes))
    if limiter!==nothing && get(data["toroidal_limiter"],"independent_mounts",false)
        # Isolated bays must have their own physical mounts. The body and
        # each backing are independently checked for all six rigid modes.
        count=length(limiter.target.backings)
        length(data["wall_anchors"])>count ||
            throw(ArgumentError("declare a seat for each limiter followed by the vessel supports"))
        for (seat,block) in zip(data["wall_anchors"],limiter.target.backings)
            all(block.lower_m .<= seat["lower_m"]) && all(seat["upper_m"] .<= block.upper_m) ||
                throw(ArgumentError("limiter bearing outside its backing"))
        end
        plant_mesh=merge(plant_mesh,(;partition_closed_targets=true,
            target_endcap_cells=fidelity+1,target_rib_cells=fidelity+1,
            closed_anchor_refinement_m=plant_mesh.maximum_cell_m/2))
    end
    # Build on the same triangulation used by transport. Footprint coverage is
    # checked before the expensive trajectory begins.
    plant_input=benchmark_k_warm_plant(assembly,plant;mapping,plant_mesh...)
    target_footprint_areas(plant_input.parameters.grid,plant_input.target_faces,target_area)
    # As on the production warm mesh, guard sparse thermal fill at the
    # finest resolution. Keep every wall element, stress point and audit.
    plant=merge(plant_input,(;warm_layout=nothing,parameters=merge(plant_input.parameters,
        (;retain_wall_stress_points=true,reduce_thermal_fill=fidelity==3))))
    manifest=validate_l5_full_oracle_manifest(oracle_manifest_path)
    oracle_manifest===nothing || oracle_manifest==manifest || throw(ArgumentError("supplied manifest differs from the validated file"))
    mainline_step_s=timing.mainline_step_s
    verification=(;config=design.config,comparison_task=mission,oracle_manifest_path,oracle_manifest=manifest,mainline_step_s,
        synthetic_projection=false,review_finite_window=true,force_finite_window=is_reference,
        # Mainline reviews model a finite SOL. The resolved branch must
        # replay the applied spectrum and carry the unmet power allowance.
        allow_supply_limited_screening=true)
    envelope=is_reference ? (;envelope_provenance=reference.provenance,envelope_sha256=reference.envelope_sha256) : (;)
    limitations=copy(hybrid_inputs.limitations)
    alpha_electron_drag==GK.L5Hybrid.MAXWELLIAN_SPEED && push!(limitations,
        "Finite-speed Maxwellian alpha friction is unvalidated. Signed finite-mass energy corrections are diagnostic only. Edge and Hybrid retain their separate prescribed Coulomb logs. Energy diffusion and near-thermal partition remain unresolved.")
    if get(data["winding"],"anchor_frame","fixed")=="cooled_support_ring"
        push!(limitations,"The declared cold mounting rings contract about each coil centroid. Load transfer to the external foundation and joint compliance require independent verification.")
    end
    haskey(data,"external_loops") || push!(limitations,"External supply and return pipe losses are undeclared.")
    kinetics.open_parallel_circuit && push!(limitations,
        "The isolated axial circuit balances the trace-averaged current with one uniform parallel electric field. Local sheath potentials and electrode currents require spatial resolution.")
    if !is_reference && haskey(data,"design_basis")
        append!(limitations,get(data["design_basis"],"assumptions",String[]))
    end
    is_reference && push!(limitations,"3D coolant passages, mounts and BOP cycles use a parametric reference engineering envelope")
    if get(data,"cylindrical_reference_target",false)
        push!(limitations,"cylindrical reference end-cap distributes the declared flux-expanded target power over the compact throat annulus; external expander tank geometry is unresolved")
    end
    axis=g["metric"]=="toroidal" ? get(get(g,"toroidal_equilibrium",Dict()),"vacuum_axis_seed_RZ_m",
        [g["major_radius_m"]+get(design.equilibrium,"magnetic_axis_shift_m",0.),0.]) : nothing
    refine_feedback=qualification_window && !is_reference
    solver=get(data,"hybrid_fluid_solver","ssp_rk3")
    solver in ("ssp_rk3","backward_euler") || throw(ArgumentError("unsupported Hybrid fluid solver"))
    with_solver(inputs)=merge(inputs.parameters,(;fluid_solver=Symbol(solver)))
    hybrid=with_solver(hybrid_inputs)
    result=(;assembly,mapping,mhd=(;),hybrid,kinetics,orbit,burn,neutronics,plant,fuel=design.fuel,
        finite_beta_feedback=refine_feedback || (fidelity==3 && !is_reference),
        max_beta_iters=refine_feedback ? 24 : 4,max_beta_backtracks=refine_feedback ? 5 : 0,
        limitations,mainline_verification=verification,
        axis_seed_RZ_m=axis,envelope...)
    if limiter!==nothing && fidelity==3 && qualification_window
        subject=Receipts.portable_mhd((;alpha_electron_drag=String(alpha_electron_drag),mainline_fingerprint=F.discovery_contract_digest(design.config),
            geometry_sha256=assembly.geometry_sha256,coordinate_vector=controls,controls,terminal_impurities=impurities,
            hybrid_minimum_steps=minimum_steps,hybrid_fluid_solver=solver,
            hybrid_phase_multiple=isapprox(data["mhd_duration_s"],physical["run"]["duration_s"];rtol=1e-12) ? grid_multiple : 1,
            sol_launches=limiter.closed_sol.launches_m,hybrid_duration_s=hybrid_inputs.parameters.duration_s,
            kinetic_duration_s=kinetics.terminal_hybrid.physical_duration_s,burn_duration_s=duration,burn.measurement_start_s))
        candidate=merge(result,(;closed_refinement_subject=subject,closed_refinement_coordinates=Tuple(controls)))
        refined=r->merge(candidate,(;hybrid=with_solver(hybrid_parameters(r.hybrid_cells,r.hybrid_steps,r.hybrid_markers))))
        return merge(candidate,(;closed_refinement_design=refined,qualify_closed_surface=true))
    end
    result
end

function mainline_declared_dt(cfg)
    declaration=get(cfg,"fuel_mixture",get(cfg,"dt_fuel",nothing))
    declaration isa AbstractDict && (!haskey(cfg,"fuel_mixture") || haskey(declaration,"channels")) ||
        throw(ArgumentError("missing declared fuel channel"))
    fuel=fuel_applicability(declaration)
    fuel.applicable || throw(ArgumentError(fuel.reason))
    fuel
end

function mainline_external_loops(data,passages)
    haskey(data,"external_loops") || return nothing
    cards=data["external_loops"]
    names=Set(get(p,"primary_loop",p["name"]) for p in passages)
    cards isa AbstractDict && !isempty(names) && Set(keys(cards))==names ||
        throw(ArgumentError("external supply and return must cover every declared primary loop"))
    fields=("parallel_pipes","diameter_m","length_m","roughness_m","minor_loss_coefficient",
        "minor_loss_coefficient_upper","transverse_field_upper_T","velocity_ceiling_factor")
    function pipe(card,key)
        row=get(card,key,nothing)
        row isa AbstractDict && all(k->haskey(row,k),fields) ||
            throw(ArgumentError("incomplete external $key pipe"))
        mainline_l5_fields(row,fields)
    end
    all(card->card isa AbstractDict,values(cards)) || throw(ArgumentError("invalid external loop table"))
    Dict(name=>(;supply=pipe(card,"supply"),return_pipe=pipe(card,"return_pipe")) for (name,card) in cards)
end

function mainline_dec_stages(data,g)
    haskey(data,"dec_stages") || return nothing
    haskey(get(data,"wall_power_patches",Dict()),"fast_alpha_wall") &&
        throw(ArgumentError("duplicate fast-alpha wall and direct conversion routes"))
    g["metric"]=="cylindrical" || throw(ArgumentError("axial DEC requires cylindrical geometry"))
    row=data["dec_stages"]
    fields=("collector_voltage_V","stage_transmission","secondary_loss_eV_per_ion","dc_ac_efficiency")
    row isa AbstractDict && all(k->haskey(row,k),fields) || throw(ArgumentError("incomplete DEC stages"))
    mainline_l5_fields(row,fields)
end
