# Executed by the verified Benchmark K runner. The two portable inputs carry
# installed geometry and design provenance. All operating results are computed
# afresh by evaluate_l5_full_reactor.

function k_coolant_card(loop,inlet,velocity)
    (;primary_loop=loop,direction=1,material="LiPb",inlet_K=inlet,heat_capacity_J_kg_K=190.,
        outlet_gauge_pressure_Pa=1e5,cycle_parameters=L5Full.open_target_cycle_parameters(),
        parameters=(;density_kg_m3=9200.,viscosity_Pa_s=.0018,
            electrical_conductivity_S_m=8e5,mean_velocity_m_s=velocity))
end

function k_target_channel_cuts(lo,hi,channels,max_pitch_m,lattice_m)
    if iszero(lattice_m)
        count=max(channels,ceil(Int,(hi-lo)/max_pitch_m))
        return range(lo,hi;length=count+1)
    end
    first_tick,last_tick=round(Int,lo/lattice_m),round(Int,hi/lattice_m)
    lo==first_tick*lattice_m && hi==last_tick*lattice_m ||
        throw(ArgumentError("target bay faces must lie on the coolant lattice"))
    span=last_tick-first_tick
    max_width=isfinite(max_pitch_m) ? floor(Int,max_pitch_m/lattice_m) : span
    max_width>0 || throw(ArgumentError("target coolant pitch is smaller than the lattice spacing"))
    count=max(channels,cld(span,max_width))
    count<=span || throw(DomainError((;span,channels),"target bay is too narrow for the required lattice channels"))
    [(first_tick+fld(j*span,count))*lattice_m for j in 0:count]
end

function k_target_passages(targets,open,card;channels,roof_m,rib_m,endcap_m,banks=1,max_pitch_m=Inf,
    transverse_lattice_m=0.)
    isfinite(endcap_m) && endcap_m>0 || throw(ArgumentError("target coolant end-cap thickness must be positive"))
    banks isa Int && banks>=1 || throw(ArgumentError("target coolant requires a positive number of parallel banks"))
    channels isa Int && channels>=1 || throw(ArgumentError("target coolant requires a positive number of channels"))
    max_pitch_m>rib_m || throw(ArgumentError("target coolant pitch must exceed the rib thickness"))
    isfinite(transverse_lattice_m) && transverse_lattice_m>=0 && (open || iszero(transverse_lattice_m)) ||
        throw(ArgumentError("a coolant lattice is supported for open axial targets"))
    passages=NamedTuple[]
    for backing in targets.backings
        lo,hi=backing.lower_m,backing.upper_m
        normal=open ? 3 : argmin(hi.-lo)
        split=open ? 2 : 3-normal
        axis=open ? 1 : 3
        cuts=k_target_channel_cuts(lo[split],hi[split],channels,max_pitch_m,transverse_lattice_m)
        minimum(diff(cuts))>rib_m || throw(DomainError(rib_m,"target coolant span leaves no clear channel between ribs"))
        count=length(cuts)-1
        bank_cuts=range(lo[axis],hi[axis];length=banks+1)
        step(bank_cuts)>2endcap_m || throw(DomainError(endcap_m,"target coolant bank is shorter than its two end caps"))
        inset(a)=a==normal ? roof_m : a==split ? rib_m/2 : endcap_m
        for b in 1:banks,j in 1:count
            lower_m=ntuple(a->(a==split ? cuts[j] : a==axis ? bank_cuts[b] : lo[a])+inset(a),3)
            upper_m=ntuple(a->(a==split ? cuts[j+1] : a==axis ? bank_cuts[b+1] : hi[a])-inset(a),3)
            name=banks==1 ? "$(backing.name) passage $j" : "$(backing.name) bank $b passage $j"
            push!(passages,merge(card,(;name,backing.host_region,axis,lower_m,upper_m)))
        end
    end
    passages
end

function k_warm_anchor_regions(design,targets,open;target_endcap_m,compact_open_body=false)
    # The installed target backs are held at their manifold end. The other
    # fixtures approximate the vessel mounts at its lower face and underside.
    anchors=map(targets.backings) do backing
        axis=open ? 1 : 3
        hi=Base.setindex(backing.upper_m,backing.lower_m[axis]+target_endcap_m,axis)
        (;lower_m=backing.lower_m,upper_m=hi,components=(1,2,3))
    end
    compact_open_body && return anchors
    a=design.assembly;g=design.mapping.geometry
    outer=first(a.geometry.solids[a.layer_records[end].outer].nodes)
    wall=first(a.geometry.solids[a.first_wall_boundary].nodes)
    r=open ? g["radius_m"]+g["radial_build"]["sol_m"] : g["first_wall_radius_m"]
    if open
        push!(anchors,(;lower_m=(.65r,-.25r,outer.lo[3]),upper_m=(1.15r,.25r,wall.lo[3]-.025),components=(1,2,3)))
    else
        R=g["major_radius_m"]
        push!(anchors,(;lower_m=(R-.45,-.35,outer.lo[3]),upper_m=(R+.45,.35,-r-.02),components=(1,2,3)))
    end
    anchors
end

function k_prepare_hardware(design,library,open;
    cylindrical_azimuths=4,cap_radii_m=(.70,),toroidal_stations=4,poloidal_stations=4,
    axial_target_strips=4,armor_m,backing_m,channels,roof_m,rib_m,target_endcap_m=.003,target_banks=1,
    max_target_channel_pitch_m=Inf,maximum_axial_target_bay_span_m=Inf,transverse_lattice_m=0.,
    axial_vessel_cooling_azimuths=0,axial_vessel_maximum_length_m=.65,axial_vessel_cap_radii_m=(),
    axial_source_cooling=false,source_header_speeds=(;blanket=.52,target=5.5),
    expansion_mounts::Bool=false,closed_support_half_width_m=.1525,
    closed_limiter=(;minor_radius_bounds_m=(.48,.73),half_height_m=.20))
    g=design.mapping.geometry
    expansion_mounts && !(open && axial_source_cooling) &&
        throw(ArgumentError("expansion mounts require the declared compact open target and vessel assembly"))
    targets=if open
        L5Full.benchmark_k_axial_strip_bays(design.assembly;dec_radius_m=.16,strips=axial_target_strips,
            plate_spacing_m=.001,downstream_offset_m=.004,armor_m,backing_m,minimum_span_m=.015,
            maximum_bay_span_m=maximum_axial_target_bay_span_m,transverse_lattice_m)
    else
        L5Full.benchmark_k_sector_limiter_bays(design;closed_limiter.minor_radius_bounds_m,
            closed_limiter.half_height_m,launch_minor_radius_m=.55,plane_offset_m=.26,
            half_thickness_m=backing_m/2+armor_m,armor_m)
    end
    target_passages=k_target_passages(targets,open,k_coolant_card("target",627.,.15);
        channels,roof_m,rib_m,endcap_m=target_endcap_m,banks=target_banks,max_pitch_m=max_target_channel_pitch_m,
        transverse_lattice_m)
    probes=open ? L5Full.benchmark_k_cylindrical_cooling_probes(design;azimuths=cylindrical_azimuths,cap_radii_m) :
        L5Full.benchmark_k_toroidal_cooling_probes(design;toroidal_stations,poloidal_stations)
    cards=Dict(:first_wall=>(;passage=k_coolant_card("first wall",627.,1.5),section_halfwidth_m=.0025,
        placement_grid_m=.0005,minimum_length_m=.065,maximum_length_m=.8,end_margin_m=.005),
        :blanket=>(;passage=k_coolant_card("blanket",627.,.30),section_halfwidth_m=.012,
        placement_grid_m=.002,minimum_length_m=.10,maximum_length_m=.65,end_margin_m=.008))
    warm_cooling=if axial_source_cooling
        open || throw(ArgumentError("aligned source cooling requires a cylindrical vessel"))
        passages=NamedTuple[];measurements=NamedTuple[]
        common_stations=L5Full.benchmark_k_cylindrical_cooling_probes(design;azimuths=8,cap_radii_m=())
        for (role,loop,azimuths,halfwidth,velocity) in ((:first_wall,"first wall",8,.0035,1.5),
            (:blanket,"blanket",8,.035,.65),(:shield,"shield",8,.035,.65),(:vessel,"first wall",4,.008,.65))
            aligned=azimuths==8 ? common_stations : common_stations[1:2:end]
            card=(;passage=k_coolant_card(loop,627.,velocity),section_halfwidth_m=halfwidth,
                placement_grid_m=.002,minimum_length_m=2.75,maximum_length_m=2.80,end_margin_m=.008)
            fitted=L5Full.benchmark_k_warm_cooling(targets.assembly,aligned,Dict(role=>card);roles=(role,))
            length(fitted.passages)==azimuths || throw(DomainError(role,"an aligned axial coolant station failed the physical fit"))
            append!(passages,fitted.passages)
            append!(measurements,fitted.measurements)
        end
        length(unique((p.lower_m[3],p.upper_m[3]) for p in passages))==1 ||
            throw(ArgumentError("aligned source coolant passages must share their axial end planes"))
        (;assembly_geometry_sha256=targets.assembly.geometry_sha256,passages,measurements)
    else
        L5Full.benchmark_k_warm_cooling(targets.assembly,probes,cards)
    end
    if !axial_source_cooling && axial_vessel_cooling_azimuths!=0
        open || throw(ArgumentError("axial vessel passages require the open cylindrical design"))
        vessel_probes=L5Full.benchmark_k_cylindrical_cooling_probes(design;
            azimuths=axial_vessel_cooling_azimuths,cap_radii_m=())
        if !isempty(axial_vessel_cap_radii_m)
            cap_probes=L5Full.benchmark_k_cylindrical_cooling_probes(design;
                azimuths=max(4,cld(axial_vessel_cooling_azimuths,2)),cap_radii_m=axial_vessel_cap_radii_m)
            append!(vessel_probes,filter(p->p.flow_axes==(1,2),cap_probes))
        end
        vessel_card=(;passage=k_coolant_card("first wall",627.,.30),section_halfwidth_m=.006,
            placement_grid_m=.002,minimum_length_m=.10,maximum_length_m=axial_vessel_maximum_length_m,end_margin_m=.007)
        vessel=L5Full.benchmark_k_warm_cooling(targets.assembly,vessel_probes,Dict(:vessel=>vessel_card);roles=(:vessel,))
        isempty(vessel.passages) && throw(ArgumentError("no physical vessel coolant passage fits the axial design"))
        for passage in vessel.passages
            if passage.axis!=3
                end_name=passage.lower_m[3]>0 ? "upper" : "lower"
                passage=merge(passage,(;primary_loop="vessel $end_name cap"))
            end
            push!(warm_cooling.passages,passage)
        end
        append!(warm_cooling.measurements,vessel.measurements)
    end
    steel=L5Full.Plant.ElasticMaterial(2e11,.30;expansion_per_K=1.15e-5,yield_Pa=4e8)
    armor=L5Full.Plant.ElasticMaterial(3.9e11,.28;expansion_per_K=4.7e-6,yield_Pa=4e8)
    # Breeder and shield stiffness use a bonded steel carrier approximation.
    # External surfaces of the collector modules and blanket circuits are not
    # used as additional plasma radiation receivers in this declaration.
    pipe=(;parallel_pipes=12,length_m=12.,diameter_m=.10,roughness_m=5e-5,
        minor_loss_coefficient=6.,minor_loss_coefficient_upper=12.,transverse_field_upper_T=.3,
        velocity_ceiling_factor=1.25)
    external_loops=Dict(name=>(;supply=pipe,return_pipe=pipe) for name in ("first wall","blanket","target"))
    if axial_source_cooling
        wall_ducts=filter(p->p.primary_loop=="first wall",warm_cooling.passages)
        wall_pipe=L5Full.benchmark_k_size_laminar_supply_pipe(pipe,wall_ducts)
        external_loops["first wall"]=(;supply=wall_pipe,return_pipe=wall_pipe)
        for header in ("blanket","shield")
            ducts=filter(p->p.primary_loop==header,warm_cooling.passages)
            nominal=merge(pipe,(;parallel_pipes=cld(length(ducts),4)))
            speed=header=="blanket" ? source_header_speeds.blanket : maximum(p->p.parameters.mean_velocity_m_s,ducts)
            source_pipe=L5Full.benchmark_k_size_supply_pipe(nominal,ducts,speed)
            external_loops[header]=(;supply=source_pipe,return_pipe=source_pipe)
        end
    end
    for header in ("vessel upper cap","vessel lower cap")
        branches=count(p->p.primary_loop==header,warm_cooling.passages)
        branches>0 || continue
        cap_pipe=merge(pipe,(;parallel_pipes=cld(branches,4)))
        external_loops[header]=(;supply=cap_pipe,return_pipe=cap_pipe)
    end
    if !open
        branches=count(p->p.primary_loop=="first wall",warm_cooling.passages)
        wall_pipe=merge(pipe,(;parallel_pipes=max(1,cld(branches,4))))
        external_loops["first wall"]=(;supply=wall_pipe,return_pipe=wall_pipe)
    end
    target_pipe=merge(pipe,(;parallel_pipes=open ? 64 : 96,diameter_m=.12))
    axial_source_cooling && (target_pipe=L5Full.benchmark_k_size_supply_pipe(target_pipe,target_passages,source_header_speeds.target))
    external_loops["target"]=(;supply=target_pipe,return_pipe=target_pipe)
    winding_support=if open
        (;support_half_width_m=.105)
    else
        radial=g["radial_build"]
        entrance=g["major_radius_m"]+g["first_wall_radius_m"]+radial["first_wall_m"]+radial["blanket_m"]
        sn,cs=sincos(design.port_phase_rad)
        port_rays=((;axis=(cs,sn,0.),window=(entrance+.05,entrance+radial["shield_m"]-.05),
            radius_m=design.port_radius_m),)
        (;support_half_width_m=closed_support_half_width_m,support_alignment=:poloidal_normal,port_rays)
    end
    warm_layout=(;conductivity_W_m_K=Dict("armour"=>145.,"breeder"=>22.,"shield"=>20.,"steel"=>28.),
        elastic_materials=Dict("armour"=>armor,"breeder"=>steel,"shield"=>steel,"steel"=>steel),
        wall_reference_K=650.,wall_anchors=k_warm_anchor_regions(design,targets,open;
            target_endcap_m,compact_open_body=axial_source_cooling),
        wall_power_patches=Dict{String,Any}(),temperature_limits_K=Dict("steel"=>(623.15,823.15)),
        winding_support,external_loops,compact_open_body=axial_source_cooling,expansion_mounts,
        support_heat_rejection=(;film_W_m2_K=100.,sink_K=627.))
    decl=merge(design,(;plant=(;warm_layout),burn=(;support=NamedTuple(),controls=zeros(6))))
    bound=if open
        L5Full.benchmark_k_bind_axial_targets(decl,targets,target_passages,library;
            lithium_atom_fraction=.17,warm_cooling)
    else
        R=g["major_radius_m"]
        launches_m=[((R+.55)*cos(phi),(R+.55)*sin(phi),z) for phi in (π/4,3π/4,5π/4,7π/4) for z in (-.03,.03)]
        closed_sol=(;launches_m,arc_limit_m=1.5π*R,maximum_step_m=.05)
        L5Full.benchmark_k_bind_closed_targets(decl,targets,target_passages,library;
            closed_sol,lithium_atom_fraction=.17,warm_cooling)
    end
    card=bound.plant.warm_layout;layout=card.layout
    required_edges=L5Full.benchmark_k_outer_steel_edges(bound.assembly,g,layout.required_edges)
    warm_layout=merge(card,(;layout=merge(layout,(;required_edges))))
    merge(bound,(;plant=merge(bound.plant,(;warm_layout))))
end

function k_candidate(hardware,plasma,coordinates,open;
    hybrid_cells=open ? (12,12,24) : L5Full.closed_burn_grid(0).hybrid_cells,
    hybrid_steps=96,hybrid_markers=96,closed_temperature_scale=1.,closed_window_doublings=8,
    closed_axis_density_m3=4.8e19,refrigerator="legacy_295",settling_duration_s=nothing)
    (;inlet_K,target_velocity_m_s,blanket_velocity_m_s)=coordinates
    layout=hardware.plant.warm_layout.layout
    vessel_velocity=get(coordinates,:vessel_velocity_m_s,nothing)
    region_roles=hardware.assembly.region_roles
    passages=map(layout.passages) do passage
        velocity=passage.primary_loop=="target" ? target_velocity_m_s :
            passage.primary_loop=="blanket" ? blanket_velocity_m_s : passage.parameters.mean_velocity_m_s
        if vessel_velocity!==nothing && region_roles[passage.host_region]==:vessel
            velocity=vessel_velocity
        end
        merge(passage,(;inlet_K,parameters=merge(passage.parameters,(;mean_velocity_m_s=velocity))))
    end
    warm_layout=merge(hardware.plant.warm_layout,(;layout=merge(layout,(;passages))))
    cooling=L5Full.FusionConceptStage01.benchmark_refrigerator(hardware.mapping.magnet,
        hardware.mapping.geometry["magnet_engineering"],refrigerator)
    if !hasproperty(hardware.mapping.magnet,:lead_W)
        cold=get(hardware.mapping.geometry["magnet_engineering"],"operating_temperature_K",4.5)
        cooling=merge(cooling,(;cold_temperature_K=cold))
    end
    parameters=(;reduce_thermal_fill=true,retain_wall_stress_points=false,
        fuel_parameters=(;residence_s=(.1,600.,1800.,650.),permeation_s_inv=ntuple(_->1e-8,5)),
        fuel_horizon_s=31_557_600.,power_services=(;wall_plug_efficiency=.5,pump_efficiency=.75,
            cooling...,
            tritium_processing_W=1e4,vacuum_W=2e4,utilities_W=4e4))
    plant=(;warm_layout,parameters,coolant_field=:vacuum,refrigerator)
    if open
        dec_stages=(;collector_voltage_V=[25e3,125e3,400e3,900e3,1.5e6],stage_transmission=ones(5),
            secondary_loss_eV_per_ion=zeros(5),dc_ac_efficiency=1.)
        plant=merge(plant,(;dec_stages))
    end
    g=hardware.mapping.geometry
    extent=open ? g["length_m"]/2 : 2π*g["major_radius_m"]
    startup=open ? plasma : merge(plasma,Dict("axis_density_m3"=>closed_axis_density_m3,"edge_density_fraction"=>.97,
        "initial_electron_axis_eV"=>2300.,"initial_electron_edge_eV"=>2125.,
        "initial_ion_axis_eV"=>2600.,"initial_ion_edge_eV"=>2400.,"reservoir_eV"=>2000.))
    if !open && closed_temperature_scale!=1
        for key in ("initial_electron_axis_eV","initial_electron_edge_eV","initial_ion_axis_eV",
                "initial_ion_edge_eV","reservoir_eV")
            startup[key]*=closed_temperature_scale
        end
    end
    hybrid=L5Full.benchmark_k_hybrid_inputs(hardware,startup;cells=hybrid_cells,duration_s=3e-7,steps=hybrid_steps,
        markers=hybrid_markers,seed=218373,exterior_temperature_eV=open ? 20. : startup["reservoir_eV"],
        exterior_padding_cells=open ? 0 : 1).parameters
    terminal_hybrid=(;open_seed_fraction=.42,connection_step_m=.025,open_trace_points=65,
        normalized_duration=open ? 48. : 384.,normalized_maximum_step=.05,
        closed_maximum_turns=52,closed_half_steps=64)
    if !open
        R,Z=hardware.axis_seed_RZ_m
        B=norm(L5Full.shared_magnetic_field(L5Full.shared_reactor_field(hardware.assembly),(R,0.,Z)))
        isfinite(B) && B>0 || throw(ArgumentError("closed candidate kinetic clock requires its vacuum anchor field"))
        duration=terminal_hybrid.normalized_duration*L5Full.Edge.masses[1]/(L5Full.Edge.e_C*B)
        settling=something(settling_duration_s,duration/2)
        isfinite(settling) && settling>=0 || throw(ArgumentError("invalid closed kinetic settling duration"))
        terminal_hybrid=merge(terminal_hybrid,(;surface_angular_cells=(4,4),physical_duration_s=duration,common_window_doublings=closed_window_doublings,imex_clock=true,
            settling_duration_s=settling))
    end
    kinetics=(;terminal_hybrid,kinetic_stride=open ? 4 : 32,neoclassical_stride=open ? 1 : 32,
        parallel_cells=open ? 8 : 12,magnetic_moment_cells=open ? 4 : 3,pitch_cells=open ? 24 : 12,
        bootstrap_pitch_cells=8,bootstrap_energy_cells=8,perpendicular_modes=L5Full.GK.PerpendicularModes(1,.55,.65),
        amplitude=1e-6,imex=!open,extend_until_stationary=open,open_parallel_circuit=open)
    energies_keV=[80.,600.,3500.]
    alpha_mass=L5Full.GK.Coils.ALPHA_3P5MEV.mass_kg
    speed=sqrt.(2L5Full.Edge.keV_J.*energies_keV./alpha_mass)
    orbit=(;energies_keV,durations_s=4extent./speed,maximum_steps_s=fill(5e-10,length(energies_keV)),
        particles_per_energy=64,seed=653817)
    a=hardware.assembly;core=a.geometry.solids[a.plasma_boundary]
    radial_area_m2=open ? L5Full.axisymmetric_side_area(core) : core.area_m2
    support=merge(hardware.burn.support,(;radial_area_m2,connection_length_m=extent))
    if open
        support=merge(support,(;radial_boundary_law=:axial_funded_effusion))
    end
    # The installed footprints set expansion. Its free numerical factor must
    # remain zero so the thermal faces receive the exact kinetic target power.
    controls=[coordinates.fuel,coordinates.neutral_puff,coordinates.ash_exhaust,0.,
        coordinates.ion_heating_mix,coordinates.electron_heating]
    # Refine the burn mesh and time step over the same observation window.
    burn=merge(hardware.burn,(;controls,support,window=(;duration=.48),measurement_start_s=.32,
        terminal_impurities=(;ash_fraction=1e-6,tungsten_fraction_per_charge=1e-8)))
    mapping=merge(hardware.mapping,(;geometry=merge(g,Dict("neutron_transport"=>Dict("irradiation_time_s"=>5*31_557_600.)))))
    limitations=["declared warm assembly fixtures and effective bonded breeder and shield stiffness",
        "outer support jacket uses a declared film and sink temperature; rejected heat goes outside the primary cycle",
        "unmapped plasma radiation and particle wall ports leave the recovery boundary",
        "common Hybrid grid and initial marker cohort at both thermal and transport fidelities",
        L5Full.K_WALL_STRUCTURAL_LIMITATION]
    open || push!(limitations,"closed topology uses a declared low-beta startup profile and a finite kinetic observation")
    result=merge(hardware,(;mapping,plant,mhd=NamedTuple(),hybrid,kinetics,orbit,burn,limitations,mainline_plasma=startup))
    open && return result
    subject=L5Full.Receipts.portable_mhd((;alpha_electron_drag="stix_low_speed_v1",refrigerator,cooling,coordinates,coordinate_vector=collect(values(coordinates)),geometry_sha256=a.geometry_sha256,startup,controls,
        hybrid_duration_s=hybrid.duration_s,kinetic_duration_s=terminal_hybrid.physical_duration_s,
        kinetic_settling_duration_s=terminal_hybrid.settling_duration_s,common_window_doublings=terminal_hybrid.common_window_doublings,
        burn_duration_s=burn.window.duration,burn.measurement_start_s,burn.terminal_impurities,
        support_half_width_m=warm_layout.winding_support.support_half_width_m,
        sol_launches=burn.closed_sol.launches_m,hybrid_seed=hybrid.seed,orbit_seed=orbit.seed))
    merge(result,(;closed_refinement_subject=subject))
end

function k_search_bounds(open,basis)
    # Initialize each topology from its measured detachment screen. All five
    # controls remain independent coordinates in the subsequent search.
    initial=open ? (.02,.95,.30,.03,.01) : (.02,.65,.30,.005,.002)
    variables=basis["geometry_variables"]
    blanket=variables[2]
    shield=open ? variables[3] : .45
    enrichment,multiplier,tungsten=variables[[4,5,8]]
    # Bounds are in physical units except for the five normalized burn controls.
    (;fuel=(.02,initial[1],.95),neutral_puff=(0.,initial[2],1.),
        ash_exhaust=(0.,initial[3],1.),ion_heating_mix=(0.,initial[4],1.),
        electron_heating=(0.,initial[5],1.),
        inlet_K=(625.,627.,642.),target_velocity_m_s=(1.8,5.5,5.5),
        blanket_velocity_m_s=(.24,.30,.52),armor_m=(.00025,open ? .00025 : .00045,.0014),
        backing_m=(.0015,.00165,.012),channels=(2.,8.,12.),
        roof_m=(.00025,.00030,.0012),rib_m=(.00045,.00045,.002),
        blanket_thickness_m=(.92blanket,blanket,1.08blanket),
        shield_thickness_m=(max(.45,shield-.04),shield,min(.70,shield+.06)),
        lithium6_fraction=(max(0.,enrichment-.12),enrichment,min(1.,enrichment+.12)),
        beryllium_multiplier=(max(0.,multiplier-.12),multiplier,min(1.,multiplier+.12)),
        shield_tungsten_fraction=(max(0.,tungsten-.10),tungsten,min(.65,tungsten+.10)),
        current_scale=open ? (.88,1.,1.10) : (.40,.44,.51),
        winding_shape_m=open ? (.055,.07,.084) : (-.006,0.,.006),
        winding_radial_mode_m=(-.003,0.,.003),winding_tangential_mode_m=(-.004,0.,.004),
        winding_vertical_mode_m=(-.003,0.,.003),
        target_endcap_m=(.0005,.0005,.004),target_banks=(1.,8.,8.))
end

function k_production_declarations(seed_path,winding_path;prepare_hardware=k_prepare_hardware,refrigerator="legacy_295",
    open_target_layout=true,open_vessel_search=false,open_vessel_maximum_length_m=.65,partition_open_targets=false,
    axial_vessel_endpoint_refinement_m=nothing,axial_vessel_cap_radii_m=(),axial_source_cooling=false,
    expected_winding_sha256=nothing,core_radius_m=.4125,closed_temperature_scale=1.,closed_axis_density_m3=4.8e19,
    settling_duration_s=nothing,closed_window_doublings::Int=8)
    0<=closed_window_doublings<=12 || throw(ArgumentError("invalid closed transport window extension"))
    refrigerator in ("legacy_295","magnet_rated_v1") || throw(ArgumentError("unknown K refrigerator"))
    all(x->isfinite(x) && x>0,(core_radius_m,closed_temperature_scale,closed_axis_density_m3)) ||
        throw(ArgumentError("positive finite core radius, startup temperature scale and density required"))
    (partition_open_targets || axial_source_cooling) && (!open_target_layout || axial_vessel_endpoint_refinement_m!==nothing) &&
        throw(ArgumentError("independent target grids need segmented blocks and cannot omit requested vessel endpoint planes"))
    open_vessel_search && !open_target_layout &&
        throw(ArgumentError("the vessel search uses the segmented open target layout"))
    N=L5Full.Neutronics
    seeds=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")["seeds"]
    isfile(winding_path) || throw(ArgumentError("missing declared toroidal winding input"))
    expected_winding_sha256===nothing || bytes2hex(open(sha256,winding_path))==expected_winding_sha256 ||
        throw(ArgumentError("toroidal winding input differs from its expected digest"))
    winding=TOML.parsefile(winding_path)
    library=N.load_processed_library()
    # K needs the coupled energy and regional uncertainty, while the separate
    # Benchmark I acceptance owns derivatives with respect to the nuclear data.
    settings=(;batch_size=512,threaded=true,parameters=String[])
    root=normpath(joinpath(@__DIR__,"..",".."))
    plasma=TOML.parsefile(joinpath(root,"models","baseline","inductive_engineering_seed.toml"))["plasma"]
    families=map((("cylindrical",true),("toroidal",false))) do (family,open)
        basis=first(s for s in seeds if s["topology"]==family)
        bounds=k_search_bounds(open,basis)
        explore_target=open && open_target_layout
        if explore_target
            bounds=merge(bounds,(;inlet_K=(625.,642.,642.),target_banks=(1.,3.,8.),
                axial_target_strips=(8.,12.,12.),maximum_axial_target_bay_span_m=(.18,.225,.28),
                max_target_channel_pitch_m=(.0065,.014,.022)))
        end
        explore_vessel=explore_target && open_vessel_search
        if explore_vessel
            # Start from the measured segmented control and the aligned vessel layout.
            bounds=merge(bounds,(;neutral_puff=(0.,.90,1.),ion_heating_mix=(0.,0.,1.),
                electron_heating=(0.,0.,1.),channels=(2.,4.,12.),vessel_velocity_m_s=(.15,.30,.65)))
            axial_source_cooling || (bounds=merge(bounds,(;axial_vessel_cooling_azimuths=(8.,16.,24.))))
        end
        coordinate_names=keys(bounds)
        function design(x;hybrid_numerics=NamedTuple())
            physical=NamedTuple{coordinate_names}(Tuple(x))
            (;blanket_thickness_m,shield_thickness_m,current_scale,winding_shape_m)=physical
            coil_shape_modes_m=(physical.winding_radial_mode_m,physical.winding_tangential_mode_m,physical.winding_vertical_mode_m)
            neutron_materials=(;physical.lithium6_fraction,physical.beryllium_multiplier,physical.shield_tungsten_fraction)
            built=if open
                L5Full.benchmark_k_open_aperture(basis,library,.64;settings,seed_number=174209,
                    blanket_thickness_m,shield_thickness_m,coil_current_scale=current_scale,coil_pitch_m=winding_shape_m,
                    coil_shape_modes_m,inboard_vessel_gap=axial_source_cooling,neutron_materials...)
            else
                L5Full.benchmark_k_closed_excitation(basis,winding,library,current_scale;settings,seed_number=174401,
                    core_radius_m,blanket_thickness_m,shield_thickness_m,coil_poloidal_clearance_delta_m=winding_shape_m,
                    coil_shape_modes_m,neutron_materials...)
            end
            (;armor_m,backing_m,channels,roof_m,rib_m,target_endcap_m,target_banks)=physical
            layout=if explore_target
                (;axial_target_strips=round(Int,physical.axial_target_strips),
                    physical.maximum_axial_target_bay_span_m,physical.max_target_channel_pitch_m)
            else
                NamedTuple()
            end
            if explore_vessel
                layout=merge(layout,(;transverse_lattice_m=.002,
                    axial_vessel_cooling_azimuths=round(Int,get(physical,:axial_vessel_cooling_azimuths,0)),
                    axial_vessel_maximum_length_m=open_vessel_maximum_length_m,axial_vessel_cap_radii_m,axial_source_cooling,
                    source_header_speeds=(;blanket=last(bounds.blanket_velocity_m_s),target=last(bounds.target_velocity_m_s))))
            end
            hardware=prepare_hardware(built,library,open;armor_m,backing_m,channels=round(Int,channels),
                roof_m,rib_m,target_endcap_m,target_banks=round(Int,target_banks),layout...)
            candidate=k_candidate(hardware,plasma,physical,open;
                closed_temperature_scale,closed_axis_density_m3,refrigerator,settling_duration_s,closed_window_doublings,hybrid_numerics...)
            open && return candidate
            closed_refinement_design=r->k_candidate(hardware,plasma,physical,false;r.hybrid_cells,r.hybrid_steps,
                r.hybrid_markers,closed_temperature_scale,closed_axis_density_m3,refrigerator,settling_duration_s,closed_window_doublings)
            merge(candidate,(;closed_refinement_design,closed_refinement_coordinates=Tuple(x)))
        end
        (;family,design,refrigerator,coordinate_names,coordinates=[b[2] for b in values(bounds)],
            lower=[b[1] for b in values(bounds)],upper=[b[3] for b in values(bounds)])
    end
    fidelities=map((0,2),(120,240),(.36,.26),(.36,.16),(2,4),(1,2),(51_200,204_800)) do level,steps,spacing,closed_spacing,core_cells,support_layers,histories
        r=L5Full.edge_refinement(level)
        # Both high-fidelity limits are from fixed-space time scans on their respective starting cases.
        burn=(;r.burn_energy_cells,r.sol_cells,r.collision_angle_nodes,dt_s=level==2 ? 1/16_000. : .12/(steps-.25),
            fast_energy_keV=exp.(range(log(4.),log(4100.);length=r.fast_alpha_energy_cells)))
        closed_burn=level==2 ? (;dt_s=1/48_000.) : NamedTuple()
        plant=(;maximum_cell_m=spacing,closed_maximum_cell_m=closed_spacing,closed_anchor_refinement_m=.20,
            core_cells,support_layers,target_endcap_cells=level+2,target_rib_cells=level+2,partition_closed_targets=true)
        if axial_vessel_endpoint_refinement_m!==nothing
            plant=merge(plant,(;axial_vessel_endpoint_refinement_m))
        end
        if axial_source_cooling || partition_open_targets
            plant=merge(plant,(;partition_open_targets=true,
                open_wall_direct_factor_budget_bytes=parse(Int,get(ENV,"L5_FEA_BODY_FACTOR_BYTES","0"))))
        end
        (;burn,plant,neutronics=(;histories),closed_burn,qualify_closed_surface=level==2)
    end
    (;seeds=collect(families),fidelities=collect(fidelities))
end

function k_closed_installation(path)
    c=TOML.parsefile(path)
    fields=("emitting_radius_m","closed_temperature_scale","closed_axis_density_m3",
        "limiter_inner_m","limiter_outer_m","limiter_half_height_m","support_half_width_m")
    required=(fields...,"winding_file_sha256")
    settling=get(c,"settling_duration_s",nothing)
    all(k->haskey(c,k),required) && all(k->k in required || k=="settling_duration_s",keys(c)) &&
        all(k->c[k] isa Real && !(c[k] isa Bool) && isfinite(c[k]) && c[k]>0,fields) &&
        (settling===nothing || settling isa Real && !(settling isa Bool) && isfinite(settling) && settling>=0) &&
        c["winding_file_sha256"] isa String && occursin(r"^[0-9a-f]{64}$",c["winding_file_sha256"]) ||
        throw(ArgumentError("incomplete or invalid closed installation declaration"))
    bounds=(c["limiter_inner_m"],c["limiter_outer_m"])
    first(bounds)<.55<last(bounds) || throw(ArgumentError("limiter bounds exclude the SOL launches"))
    limiter=(;minor_radius_bounds_m=bounds,half_height_m=c["limiter_half_height_m"])
    function installed(design,library,axial;kwargs...)
        k_prepare_hardware(design,library,axial;kwargs...,closed_limiter=limiter,
            closed_support_half_width_m=c["support_half_width_m"])
    end
    (;prepare_hardware=installed,expected_winding_sha256=c["winding_file_sha256"],
        core_radius_m=c["emitting_radius_m"],closed_temperature_scale=c["closed_temperature_scale"],
        closed_axis_density_m3=c["closed_axis_density_m3"],settling_duration_s=settling)
end

function k_production_declarations_from_environment(environment=ENV)
    keys=("L5_BENCHMARK_K_SEEDS","L5_BENCHMARK_K_WINDINGS")
    all(k->!isempty(get(environment,k,"")),keys) || throw(ArgumentError("declare Benchmark K seed and winding input files"))
    refinement=get(environment,"L5_BENCHMARK_K_VESSEL_ENDPOINT_REFINEMENT_M","")
    cap_radii=get(environment,"L5_BENCHMARK_K_VESSEL_CAP_RADII_M","")
    installation=get(environment,"L5_BENCHMARK_K_CLOSED_INSTALLATION","")
    options=isempty(installation) ? NamedTuple() : k_closed_installation(installation)
    k_production_declarations(environment[keys[1]],environment[keys[2]];options...,
        closed_window_doublings=parse(Int,get(environment,"L5_BENCHMARK_K_CLOSED_WINDOW_DOUBLINGS","8")),
        refrigerator=get(environment,"L5_BENCHMARK_K_REFRIGERATOR","legacy_295"),
        partition_open_targets=parse(Bool,get(environment,"L5_BENCHMARK_K_PARTITION_OPEN_TARGETS","false")),
        open_vessel_search=parse(Bool,get(environment,"L5_BENCHMARK_K_OPEN_VESSEL_SEARCH","false")),
        open_vessel_maximum_length_m=parse(Float64,get(environment,"L5_BENCHMARK_K_OPEN_VESSEL_MAXIMUM_LENGTH_M","0.65")),
        axial_vessel_endpoint_refinement_m=isempty(refinement) ? nothing : parse(Float64,refinement),
        axial_vessel_cap_radii_m=isempty(cap_radii) ? () : Tuple(parse.(Float64,split(cap_radii,','))),
        axial_source_cooling=parse(Bool,get(environment,"L5_BENCHMARK_K_AXIAL_SOURCE_COOLING","false")))
end

k_production_declarations_from_environment
