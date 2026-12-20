using FusionConceptStage01
using TOML
using FusionConceptStage01: discovery_assessment_binding, discovery_contract_digest, verify_discovery_assessment
using FusionConceptStage01: concept_parallel_bulk, concept_open_end_parents, concept_macro_confinement,
    mechanism_registry, eligible_mechanism_modules
using FusionConceptStage01: clear_vacuum_sol_connection!
using FusionConceptStage01: current_registry_context, with_shell_geometry_cache, with_registry_context,
    active_shell_geometry_cache
using FusionConceptStage01: ConceptDeadlineExceeded, ConceptStepBudgetExceeded
using FusionConceptStage01: plasma_niche_elites, update_niche_elites!
using FusionConceptStage01: near_feasible_plasma_concept, finite_concept_value,
    step_concept_coordinates, coupled_concept_directions, concept_cold_directions, concept_hot_low_q_directions,
    concept_overheated_low_q_directions,
    concept_detachment_step
using FusionConceptStage01: switch_radial_transport_regime, switch_open_end_closure, switch_fuel_channels, switch_pulse_drive

const STAGE6_ROOT=dirname(@__DIR__)
include("stage9_pulse_profiles.jl")
include("stage6_structure_history.jl")

function stage6_seeds()
    iter=TOML.parsefile(joinpath(STAGE6_ROOT,"models","benchmarks","iter.toml"))
    gdt=TOML.parsefile(joinpath(STAGE6_ROOT,"models","benchmarks","gdt.toml"))
    frc=TOML.parsefile(joinpath(STAGE6_ROOT,"models","benchmarks","c2w.toml"))
    gaps=merge(iter["case"]["constraint_model_gaps"],gdt["case"]["constraint_model_gaps"],frc["case"]["constraint_model_gaps"])
    radius=0.6
    common=Dict{String,Any}(
        "case"=>Dict{String,Any}("id"=>"shell_concept","name"=>"Stationary D–T shell concept",
            "constraint_model_gaps"=>gaps,"model_gaps"=>[
                "Full 3D flux surfaces and mode coupling are unresolved.",
                "Blanket capture, coil supply, fuel recycling and the recirculating plant budget are reduced design assumptions.",
                "Profile, atomic, transport and closure-form errors beyond the declared support remain unquantified."]),
        "run"=>Dict{String,Any}("shells"=>4,"duration_s"=>0.04),
        "geometry"=>Dict{String,Any}("radius_m"=>radius,"external_field_T"=>2.0,"length_m"=>5.0),
        "plasma"=>Dict{String,Any}("ion_mass_u"=>2.5,"effective_ion_charge"=>1.0,"free_free_zeff"=>1.0,
            "axis_density_m3"=>3e19,"edge_density_fraction"=>0.9,"initial_electron_axis_eV"=>1300.0,
            "initial_electron_edge_eV"=>1100.0,"initial_ion_axis_eV"=>1200.0,"initial_ion_edge_eV"=>1000.0,
            "reservoir_eV"=>250.0),
        "dt_fuel"=>Dict{String,Any}("particles_per_species_s"=>2.5e19,"open_particles_per_species_s"=>1e22,
            "closed_fuel_residence_s"=>10.0,"initial_ash_density_fraction"=>1e-6),
        "transport"=>Dict{String,Any}("bulk"=>"closed_field_core","outer"=>"conducting_reservoir"),
        "rf"=>Dict("power_W"=>1.7e5,"footprint_m"=>0.5),
        "target"=>Dict{String,Any}("base_area_m2"=>0.005,"rating_W_m2"=>1e7,
            "rating_source"=>"https://www.iter.org/machine/divertor"),
        "plant"=>Dict{String,Any}("auxiliary_thermal_time_s"=>0.1,
            "wall_plug_efficiency"=>[0.45,0.55,0.65],"meter_relative_error"=>0.02,
            "heat_engine"=>Dict("hot_K"=>800.0,"cold_K"=>310.0,"fraction_of_carnot"=>[0.5,0.6,0.7])))
    torus=mutate_concept_topology(common,:closed_torus)
    mirror=mutate_concept_topology(common,:open_mirror)
    mirror["case"]["id"]="open_mirror"
    mirror["target"]["base_area_m2"]=0.4
    mirror["rf"]["power_W"]=1.5e7
    mirror["rf"]["ion_power_fraction"]=0.5
    reversed=mutate_concept_topology(common,:reversed_open)
    reversed["case"]["id"]="reversed_core"
    reversed["rf"]["power_W"]=2.0e6
    reversed["rf"]["footprint_m"]=0.11
    reversed["rf"]["ion_power_fraction"]=0.5
    reversed["rf"]["center_m"]=0.21
    reversed["geometry"]["external_field_T"]=0.32
    reversed["geometry"]["conserver_flux_Wb"]=0.06
    reversed["dt_fuel"]["particles_per_species_s"]=2.1e18
    reversed["dt_fuel"]["open_particles_per_species_s"]=3e20
    reversed["dt_fuel"]["annular_closed_fueling"]=Dict("center_fraction"=>0.75,
        "width_fraction"=>0.22,"relative_peak"=>3.0)
    torus["case"]["id"]="closed_torus"
    [torus,mirror,reversed]
end

using Random: MersenneTwister, shuffle!

function stage65_burn_seeds()
    torus,mirror,reversed=stage6_seeds()
    function condition!(cfg,radius,length_m,field,density,ion_eV,electron_eV,drive_W,area)
        g,p=cfg["geometry"],cfg["plasma"]
        merge!(g,Dict("radius_m"=>radius,"length_m"=>length_m,"external_field_T"=>field))
        if g["metric"]=="toroidal"
            g["major_radius_m"]=3radius
        end
        merge!(p,Dict("axis_density_m3"=>density,"initial_ion_axis_eV"=>ion_eV,
            "initial_ion_edge_eV"=>0.55ion_eV,"initial_electron_axis_eV"=>electron_eV,
            "initial_electron_edge_eV"=>0.55electron_eV,"reservoir_eV"=>750.0))
        merge!(cfg["rf"],Dict("power_W"=>drive_W,"footprint_m"=>0.55radius,"ion_power_fraction"=>0.35))
        cfg["target"]["base_area_m2"]=area
    end
    condition!(torus,3.0,18.0,9.0,1.2e20,18000.0,17000.0,3.5e8,30.0)
    torus["dt_fuel"]["particles_per_species_s"]=1.35e22
    condition!(mirror,0.8,7.5,0.8,2e17,11000.0,9000.0,5e8,55.0)
    mirror["rf"]["ion_power_fraction"]=0.5
    mirror["dt_fuel"]["open_particles_per_species_s"]=5e22
    mirror=mutate_concept_coils(mirror;count=8,mode=2,clearance_fraction=0.5,spacing_fraction=0.37)
    # Scale the reversed core and end-zone together. For fixed density,
    # B ~ sqrt(T) preserves beta and makes the mixing-length energy loss
    # scale with T^(3/2), as does sonic enthalpy loss at fixed geometry.
    reversed=step_concept_coordinate(reversed,:size,log(1.25))
    temperature_scale=10.0
    g=reversed["geometry"]
    power_scale=0.48
    g["external_field_T"]*=sqrt(power_scale*temperature_scale)
    g["conserver_flux_Wb"]*=sqrt(power_scale*temperature_scale)
    for key in ("initial_electron_axis_eV","initial_electron_edge_eV","initial_ion_axis_eV","initial_ion_edge_eV")
        reversed["plasma"][key]*=temperature_scale
    end
    reversed["dt_fuel"]["open_particles_per_species_s"]*=sqrt(power_scale*temperature_scale)/1.25
    reversed["rf"]["power_W"]*=power_scale*temperature_scale^1.5/1.25
    reversed["target"]["base_area_m2"]=8.0
    [torus,mirror,reversed]
end

function stage76_sheared_burn_seed(reference)
    task=ConceptTask(require_engineering_bounds=true)
    seed=FusionConceptStage01.concept_config(reference,task)
    seed["dt_fuel"]["particles_per_species_s"]=2.8e21
    seed["plasma"]["axis_density_m3"]=2.8e21/1.5e22*1e20
    seed=step_concept_coordinate(seed,:size,log(1.2))
    g=seed["geometry"]
    R,B,k=18.5,8.4,1.30
    count=42
    volume_ratio=R/g["major_radius_m"]*k/g["elongation"]
    w=g["curve_coils"]
    w["current_A"]*=B*R/(g["external_field_T"]*g["major_radius_m"])*w["count"]/count
    merge!(w,Dict("count"=>count,"wire_radius_m"=>0.67))
    merge!(g,Dict("major_radius_m"=>R,"external_field_T"=>B,"plasma_current_A"=>16e6,"elongation"=>k))
    g["toroidal_equilibrium"]["current_profile_exponent"]=2.6
    FusionConceptStage01.keep_concept_winding_clear!(g)
    seed["dt_fuel"]["particles_per_species_s"]*=volume_ratio
    merge!(seed["rf"],Dict("power_W"=>150e6,"center_m"=>0.74g["radius_m"]))
    merge!(seed["plasma"],Dict("initial_electron_axis_eV"=>17000.0,"initial_ion_axis_eV"=>19000.0,
        "initial_electron_edge_eV"=>4500.0,"initial_ion_edge_eV"=>5000.0))
    seed["transport"]["radial_model"]="classical_shear"
    seed["radial_shear"]=Dict("electric_field_V_m"=>2.2e5,"shear_width_m"=>0.04,
        "curvature_radius_m"=>R,"pressure_length_m"=>1.0)
    push!(seed["case"]["model_gaps"],
        "Declared effective shear well requires a resolved radial electric field and transport-barrier profile.")
    seed
end

function stage76_burn_seeds()
    inductive=TOML.parsefile(joinpath(STAGE6_ROOT,"models","baseline","inductive_engineering_seed.toml"))
    # Use the unscaled reference bore of the tilted-coil field, with an
    # independent field level and a small-volume plasma source.
    vacuum=deepcopy(inductive)
    vg=vacuum["geometry"]
    vg["radius_m"]=0.24
    vg["external_field_T"]=2.5
    vg["toroidal_equilibrium"]["conducting_wall_radius_m"]=1.1vg["radius_m"]
    vacuum=mutate_concept_topology(vacuum,:vacuum_torus)
    vg=vacuum["geometry"]
    vg["radius_m"]=0.065
    vg["elongation"]=1.0
    vg["radial_build"]["sol_m"]=0.505
    vg["toroidal_equilibrium"]["conducting_wall_radius_m"]=0.57
    vg["curve_coils"]["clearance_m"]=2.64-vg["radius_m"]
    vg["curve_coils"]["poloidal_field_coils"][1]["relative_current"]=2.25
    vg["curve_coils"]["wire_radius_m"]=0.20
    vg["radial_build"]["support_m"]=0.24
    vg["magnet_engineering"]["support_section_m2"]=0.60
    vg["neutron_transport"]["toroidal_panels"]=24
    vacuum["transport"]["radial_model"]="local_gyro_bohm"
    ig=inductive["geometry"]
    scale=(vg["major_radius_m"]*vg["elongation"]*vg["radius_m"]^2)/
        (ig["major_radius_m"]*ig["elongation"]*ig["radius_m"]^2)
    vacuum["rf"]["power_W"]=4.8e6
    vacuum["rf"]["footprint_m"]=0.55vg["radius_m"]
    # The wall intercept supplies the flux-tube expansion. This seed adds no
    # separate expansion between the intercept and the modeled collector.
    vacuum["target"]["flux_expansion"]=1.0
    vp=vacuum["plasma"]
    vp["initial_electron_axis_eV"]=vp["initial_ion_axis_eV"]=1500.0
    vp["initial_electron_edge_eV"]=vp["initial_ion_edge_eV"]=vp["reservoir_eV"]+100.0
    vacuum["dt_fuel"]["particles_per_species_s"]*=scale
    _,mirror,reversed=stage65_burn_seeds()
    for cfg in (mirror,reversed)
        g=cfg["geometry"]
        cfg["transport"]["end_loss_closure"]="pitch_angle_scattering"
        for key in ("radial_build","magnet_engineering","neutron_transport")
            g[key]=deepcopy(inductive["geometry"][key])
        end
        cfg["sol_two_zone"]=deepcopy(inductive["sol_two_zone"])
        for key in ("incidence_angle_rad","flux_expansion")
            cfg["target"][key]=inductive["target"][key]
        end
        set_cylindrical_aperture!(g)
    end
    mirror=mutate_concept_coils(mirror;count=8,mode=1,helical_pitch_fraction=0.0,
        clearance_fraction=1.6,wire_radius_m=0.13,spacing_fraction=0.37)
    mirror["plasma"]["axis_density_m3"]=2e19
    mirror["dt_fuel"]["open_particles_per_species_s"]=5e20
    mirror["rf"]["power_W"]=3.4e8
    mirror["target"]["flux_expansion"]=1.15
    g=reversed["geometry"]
    merge!(reversed["reversal_screen"],Dict("rotation_speed_m_s"=>[0.0,15000.0],
        "rotation_basis"=>"Reduced main-ion rotation envelope with edge bias, from Gota et al. https://doi.org/10.1088/1741-4326/ac1e5f"))
    length_scale=18.0/g["length_m"]
    g["length_m"]=18.0
    g["external_field_T"]*=2.1
    g["conserver_flux_Wb"]*=2.1
    reversed["reversal_screen"]["separatrix_length_m"]=g["length_m"]
    reversed["dt_fuel"]["particles_per_species_s"]*=length_scale
    reversed["dt_fuel"]["open_particles_per_species_s"]=2e20
    reversed["rf"]["power_W"]=5.0e8
    reversed=mutate_concept_coils(reversed;count=8,mode=1,helical_pitch_fraction=0.0,
        clearance_fraction=1.7,wire_radius_m=0.36,spacing_fraction=0.38)
    [inductive,mirror,reversed,vacuum,stage76_sheared_burn_seed(inductive)]
end

function write_stage6_toml(path,data)
    temp=path*".tmp"
    open(io->TOML.print(io,data;sorted=true),temp,"w")
    mv(temp,path;force=true)
end

function stage92_seed_profile(profile)
    seeds=stage76_burn_seeds()
    profile=="steady" && return seeds
    profile=="heterogeneous" || throw(ArgumentError("unknown seed profile $profile"))
    inductive,mirror,reversed,_,_=seeds
    hybrid=compose_plasma_concepts(reversed,mirror)
    toroidal_hybrid=compose_plasma_concepts(inductive,mirror)
    advanced=switch_fuel_channels(inductive,:dhe3)
    advanced["transport"]["radial_model"]="local_gyro_bohm"
    deuterium=switch_fuel_channels(inductive,:dd)
    deuterium["transport"]["radial_model"]="local_gyro_bohm"
    append!(seeds,[hybrid,stage91_macro_pulse_config(reversed;circuit=false),
        stage91_macro_pulse_config(reversed;circuit=true),advanced,toroidal_hybrid,deuterium])
    seeds
end

function stage10c_seed_profile(profile)
    seeds=stage92_seed_profile(profile)
    for (i,seed) in enumerate(seeds)
        haskey(seed,"radial_dynamics") && continue
        g=seed["geometry"]
        bulk=concept_parallel_bulk(g,seed["transport"])
        if g["metric"]=="toroidal" && bulk=="closed_field_core" && !haskey(g,"plasma_current_A")
            # Keep the physical wall and coils in place while testing a wider
            # closed core. The solver retraces the core/SOL at each support.
            cfg=step_concept_coordinate(seed,:field,log(1.18))
            cfg=step_concept_coordinate(cfg,:field,log(1.17))
            geometry=cfg["geometry"]
            geometry["radius_m"]=0.14
            geometry["radial_build"]["sol_m"]=
                geometry["toroidal_equilibrium"]["conducting_wall_radius_m"]-geometry["radius_m"]
            cfg["rf"]["footprint_m"]=0.55geometry["radius_m"]
            cfg["rf"]["power_W"]=34e6
            cfg["rf"]["ion_power_fraction"]=0.55
            p=cfg["plasma"]
            p["initial_ion_axis_eV"]=6800.0
            p["initial_electron_axis_eV"]=5000.0
            seeds[i]=cfg
        elseif bulk=="gas_dynamic" && g["metric"]=="cylindrical"
            cfg=step_concept_coordinate(seed,:field,log(1.23))
            cfg["rf"]["power_W"]*=1.25
            cfg["dt_fuel"]["open_particles_per_species_s"]*=0.72
            cfg["plasma"]["axis_density_m3"]*=0.85
            seeds[i]=cfg
        elseif "d_he3" in get(get(seed,"fuel_mixture",Dict()),"channels",[])
            cfg=step_concept_coordinate(seed,:field,log(1.10))
            cfg["rf"]["power_W"]*=1.3
            cfg["rf"]["ion_power_fraction"]=0.66
            cfg["plasma"]["initial_ion_axis_eV"]=26000.0
            seeds[i]=cfg
        end
    end
    seeds
end

function stage105_attach_categories(config,categories)
    for category in categories
        cards=filter(c->c.category==category,eligible_mechanism_modules(config))
        isempty(cards) || (config=attach_mechanism_module(config,first(cards).id))
    end
    config
end

function stage105_pulse_seed(reference,amplitude)
    config=stage9_preloaded_pulse(reference;circuit=true)
    radial=config["radial_dynamics"]
    radial["step_method"]="implicit_trapezoid"
    force=radial["pulse_force_N"]
    radial["pulse_force_N"]=amplitude*force
    radial["bias_force_N"]+=(force-radial["pulse_force_N"])/2
    radial["drag_N_s_m"]=amplitude>0.01 ? 8e7 : radial["drag_N_s_m"]
    drive=radial["coaxial_circuit"]
    swing=drive["pulse_voltage_V"]
    drive["pulse_voltage_V"]=amplitude*swing
    drive["bias_voltage_V"]+=(swing-drive["pulse_voltage_V"])/2
    stage105_attach_categories(config,("inductive_regeneration",))
end

function stage105_seed_profile(profile)
    profile in ("steady","heterogeneous") || throw(ArgumentError("unknown Stage 10.5 seed profile $profile"))
    roots=stage10c_seed_profile("heterogeneous")
    for (i,cfg) in enumerate(roots)
        haskey(cfg,"radial_dynamics") && continue
        g=cfg["geometry"]
        family=concept_macro_confinement(cfg)
        if family=="current_free"
            # Widen the dimensionless core, then scale the traced winding,
            # shield and collector together instead of widening the plasma
            # inside an unchanged wall/coil envelope.
            old_radius=g["radius_m"]
            cfg=step_concept_coordinate(cfg,:field,log(1.15))
            g=cfg["geometry"]
            core=0.20
            wall=0.60
            scale=2.5
            g["radius_m"]=core
            g["curve_coils"]["clearance_m"]=2.70-core
            g["toroidal_equilibrium"]["conducting_wall_radius_m"]=wall
            g["radial_build"]["sol_m"]=wall-core
            cfg["rf"]["footprint_m"]=0.55core
            cfg["rf"]["power_W"]=200e6/scale^3
            cfg["dt_fuel"]["particles_per_species_s"]*=0.8*(core/old_radius)^2/scale
            increments=ceil(Int,log(scale)/0.24)
            for _ in 1:increments
                cfg=step_concept_coordinate(cfg,:size,log(scale)/increments)
            end
            roots[i]=cfg
        elseif family in ("open_mirror","reversed_open")
            cfg=step_concept_coordinate(cfg,:field,log(1.10))
            cfg=step_concept_coordinate(cfg,:mirror_spacing,log(1.07))
            cfg["geometry"]["mirror_ratio"]*=1.2
            roots[i]=stage105_attach_categories(cfg,("electrostatic_conversion","powered_end_plug"))
        elseif family=="closed_open_hybrid" && g["metric"]=="toroidal"
            # The nine-card hybrid probe converged at this SOL impurity seeding.
            roots[i]=step_concept_coordinate(cfg,:sol_seeding,0.24)
        end
    end
    filter!(cfg->!haskey(cfg,"radial_dynamics"),roots)
    if profile=="heterogeneous"
        reference=only(filter(cfg->!haskey(cfg,"radial_dynamics") &&
            concept_macro_confinement(cfg)=="reversed_open",stage76_burn_seeds()))
        append!(roots,[stage105_pulse_seed(reference,a) for a in (0.005,0.18)])
    end
    roots
end

function stage65_burning(row)
    supports=get(row,"support",[])
    function in_window(support)
        haskey(support,"temperatures") || return false
        concept_burn_window(support["temperatures"],get(row,"closed_shells",0))
    end
    !isempty(supports) && all(in_window,supports)
end

function stage65_sol_minimum(rows)
    minimum((t for row in rows for s in get(row,"support",[])
        for t in (get(get(s,"sol",Dict()),"target_temperature_K",nothing),)
        if s["status"]=="computed" && finite_concept_value(t) && t>0);init=Inf)
end

function stage6_detachment_counts(eligible)
    totals=Dict("met"=>0,"not_met"=>0,"unknown"=>0)
    for r in eligible
        status=stage6_sol_evidence(r)["status"]
        totals[haskey(totals,status) ? status : "unknown"]+=1
    end
    totals
end

function stage6_sol_evidence(row)
    key="divertor_detachment_temperature"
    c=get(get(row,"constraints",Dict()),key,Dict())
    span=get(c,"support_margin_span",[])
    nominal=get(get(row,"nominal_constraints",Dict()),key,Dict())
    low=stage65_sol_minimum((row,))
    rejected=[reason for s in get(row,"support",[]) if get(s,"status","")=="solve_failed"
        for reason in get(s,"sol_rejected_trials",String[])]
    Dict("rejected_sol_trials"=>rejected,"status"=>get(c,"status","unknown"),"minimum_K"=>isfinite(low) ? low : "unknown",
        "nominal_K"=>get(nominal,"nominal_value",get(nominal,"worst_value","unknown")),
        "support_worst_margin_K"=>span isa AbstractVector && !isempty(span) ? minimum(span) : "unknown",
        "margin_lower_K"=>get(c,"margin_lower","unknown"),
        "model_gap"=>get(get(row,"constraint_model_gaps",Dict()),key,"unknown"))
end

# Preserve denominators, including timeouts and incomplete evaluations.
"""Check the actual mainline meters. A stored bound by itself is not a complete account."""
function stage6_closed_electric_meters(s)
    get(s,"status",nothing)=="computed" && get(s,"operating_regime","") in ("steady","closed_cycle") ||
        return false
    m=get(s,"metered",Dict())
    keys=("gross_electric_output_J","recirculating_input_J","auxiliary_draw_J","plasma_drive_J",
        "fusion_yield_J","Q_eng_lower","Q_eng_upper","net_electric_lower_J","net_electric_upper_J")
    all(k->finite_concept_value(get(m,k,nothing)),keys) || return false
    gross,load,aux,drive,fusion,qlo,qhi,lo,hi=(m[k] for k in keys)
    load>0 && 0<=aux<=load && min(gross,drive,fusion)>=0 || return false
    net=gross-load
    # Both forms of the nominal ratio occur in older receipts.
    nominal=gross/load-1
    lo<=net<=hi && (qlo<=nominal<=qhi || qlo<=net/load<=qhi)
end

# Never compare Q or absolute electric energy across different tasks.
function stage6_physics_metrics(records;target_count=length(records),strata=true)
    F=FusionConceptStage01
    n=length(records)
    ratio(k,m)=iszero(m) ? "unavailable" : k/m
    graphs=Set(r["fingerprint"] for r in records if haskey(r,"fingerprint") &&
        get(r,"structure_schema","")=="physical_graph_v3")
    meters=Dict{String,Any}()
    failure_counts=Dict{String,Int}()
    target_count>=n || throw(ArgumentError("fewer registered slots than evaluations"))
    gains=joint=resolved=measured=formal=0
    incomplete=unknown=failed=intersection=not_applicable=hard=0
    groups=Dict{String,Vector{Any}}()
    for r in records
        if strata
            task=haskey(r,"task") ? F.concept_task_digest(r["task"]) : "unknown"
            family=join(first(split(get(r,"niche_key","unknown"),'|'),2),"|")
            push!(get!(groups,task*"|"*family,Any[]),r)
        end
        coverage=get(r,"joint_support_evidence",Dict())
        complete=get(coverage,"all_computed",false) && get(coverage,"requested",0)>0 &&
            get(coverage,"requested",0)==length(get(r,"support",[])) && all(get(s,"status","")=="computed" for s in r["support"])
        constraints=get(r,"constraints",Dict())
        for (id,c) in constraints
            get(c,"status","unknown")=="met" && continue
            failure_counts[id]=get(failure_counts,id,0)+1
        end
        statuses=[get(c,"status","unknown") for c in values(constraints)]
        missing_status=isempty(statuses) || any(s->s ∉ ("met","not_met","not_applicable"),statuses)
        failed_status="not_met" in statuses
        incomplete+=!complete
        unknown+=missing_status
        failed+=failed_status
        intersection+=missing_status && failed_status
        not_applicable+="not_applicable" in statuses
        hard+=get(r,"bucket","")=="hard_reject"
        complete || continue
        corners=get(coverage,"all_sign_corners",false)
        corners && !isempty(constraints) && all(c->get(c,"status","")=="met",values(constraints)) &&
            isempty(get(r,"hard_reasons",String[])) && (joint+=1)
        q=get(get(r,"gains",Dict()),"Q_eng_lower",nothing)
        F.finite_concept_value(q) || continue
        all(s->get(s,"operating_regime","") in ("steady","closed_cycle"),r["support"]) || continue
        gains+=1
        formal+=all(stage6_closed_electric_meters,r["support"])
        corners && isempty(get(r,"constraint_model_gaps",Dict())) &&
            isempty(get(r,"process_model_gaps",Dict())) && (resolved+=1)
        lower=[get(get(s,"metered",Dict()),"net_electric_lower_J",nothing) for s in r["support"]]
        all(F.finite_concept_value,lower) || continue
        haskey(r,"task") || continue
        measured+=1
        upper=[get(get(s,"metered",Dict()),"net_electric_upper_J",nothing) for s in r["support"]]
        upper_q=[get(get(s,"metered",Dict()),"Q_eng_upper",nothing) for s in r["support"]]
        index=argmin(lower)
        plan=get(r,"support_plan",[])
        meters[r["id"]]=Dict("task"=>F.concept_task_digest(r["task"]),"minimum_J"=>minimum(lower),
            "maximum_J"=>all(F.finite_concept_value,upper) ? maximum(upper) : "unavailable",
            "Q_eng_lower"=>q,"Q_eng_upper"=>all(F.finite_concept_value,upper_q) ? maximum(upper_q) : "unavailable",
            "worst_support_index"=>index,"worst_support"=>length(plan)==length(lower) ? plan[index] : "unavailable",
            "supports"=>length(lower),"all_sign_corners"=>corners,
            "continuous_coverage"=>get(coverage,"continuous_coverage","not_established"))
    end
    result=Dict{String,Any}("evaluations"=>n,"unique_graphs"=>length(graphs),
        "registered_targets"=>target_count,"unevaluated"=>target_count-n,
        "bounded_gain_per_target"=>ratio(gains,target_count),"joint_pass_per_target"=>ratio(joint,target_count),
        "mainline_closed_and_metered"=>formal,"mainline_closed_and_metered_per_target"=>ratio(formal,target_count),
        "incomplete_support"=>incomplete,"unknown_constraints"=>unknown,"physical_constraint_failures"=>failed,
        "both_failed_and_unknown"=>intersection,"with_inapplicable_constraints"=>not_applicable,"hard_rejects"=>hard,
        "bucket_A"=>count(r->get(r,"bucket","")=="A",records),
        "unique_graphs_per_1000"=>iszero(n) ? "unavailable" : 1000length(graphs)/n,
        "bounded_engineering_gain"=>gains,"bounded_engineering_gain_fraction"=>ratio(gains,n),
        "engineering_without_declared_gaps"=>resolved,"engineering_without_declared_gaps_fraction"=>ratio(resolved,n),
        "all_constraints_met_on_joint_corners"=>joint,"joint_pass_fraction"=>ratio(joint,n),
        "constraint_failures_or_gaps"=>failure_counts,"worst_net_electric"=>meters,"net_metered"=>measured,
        "scope"=>"this pool, all assessments; per-candidate meter enclosures on the evaluated finite support only")
    if strata
        result["by_task_and_family"]=Dict(k=>stage6_physics_metrics(rows;strata=false) for (k,rows) in groups)
    end
    result
end

function stage6_summary(records,mission;structure_history=nothing)
    front=plasma_frontiers(records)
    niches=plasma_niche_elites(records)
    seed_keys=Set(r["fingerprint"] for r in records if r["generation"]==0 && haskey(r,"fingerprint"))
    original(rows)=[r for r in rows if r["generation"]>0 && r["fingerprint"] ∉ seed_keys &&
        get(r,"structure_schema","")=="physical_graph_v3" && get(r,"edit_level","") in ("N1","N2","N3")]
    originals=Dict(k=>original(v) for (k,v) in front)
    original_niches=Dict(k=>original(v) for (k,v) in niches)
    burning_originals=Dict(k=>filter(stage65_burning,v) for (k,v) in originals)
    burning=filter(stage65_burning,records)
    strict=get(mission,"require_engineering_bounds",false)
    eligible=filter(r->r["bucket"]!="hard_reject" && (!strict || get(r,"burn_eligible",false)),burning)
    request_ids=Set(r["id"] for r in eligible)
    union!(request_ids,(r["id"] for pool in values(niches) for r in pool))
    frequency=Dict{String,Any}()
    for r in records, (id,gap) in get(r,"constraint_model_gaps",Dict())
        r["id"] in request_ids || continue
        row=get!(frequency,id,Dict{String,Any}("count"=>0,"examples"=>String[],"requirement"=>gap,
            "active_cards"=>Dict{String,Any}()))
        row["count"]+=1
        push!(row["examples"],r["id"])
        haskey(gap,"card_digest") && (row["active_cards"][r["id"]]=Dict(
            "id"=>gap["card_id"],"sha256"=>gap["card_digest"]))
    end
    requests=sort!([merge(Dict("constraint"=>id,"kind"=>"physical_constraint"),row) for (id,row) in frequency];
        by=r->(-r["count"],r["constraint"]))
    process_gaps=Dict{String,Any}()
    for r in records, (category,gap) in get(r,"process_model_gaps",Dict())
        row=get!(process_gaps,category,Dict{String,Any}("kind"=>"process_closure","category"=>category,
            "count"=>0,"examples"=>String[],"requirement"=>gap))
        row["count"]+=1
        push!(row["examples"],r["id"])
    end
    append!(requests,[process_gaps[k] for k in sort!(collect(keys(process_gaps)))])
    maxima=Dict{String,Any}()
    for metric in ("Q_sci_lower","Q_eng_lower")
        rows=[r for r in eligible if get(r["gains"],metric,nothing) isa Real]
        if !isempty(rows)
            best=argmax(r->r["gains"][metric],rows)
            maxima[metric]=Dict("candidate"=>best["id"],"value"=>best["gains"][metric])
        end
    end
    generations=map(0:maximum(r->r["generation"],records;init=0)) do number
        prefix=filter(r->r["generation"]<=number,records)
        archive=plasma_frontiers(prefix)
        Dict("generation"=>number,"evaluations"=>count(r->r["generation"]==number,prefix),
            "frontier_A"=>[r["id"] for r in archive["A"]],"frontier_B"=>[r["id"] for r in archive["B"]])
    end
    topologies=sort!(unique([join(r["topology"],"/") for rows in values(burning_originals) for r in rows]))
    by_id=Dict(r["id"]=>r for r in records)
    hybrids=filter(records) do row
        row["operation"]=="compose_core_and_open_region" && length(row["parents"])==2 &&
            length(unique([get(by_id[id],"topology",[]) for id in row["parents"]]))==2
    end
    archived_burn=filter(stage65_burning,[front["A"];front["B"]])
    archived_ids=Set(r["id"] for r in archived_burn)
    hybrid_summary=Dict("proposed"=>length(hybrids),
        "passed_hard_gates"=>count(r->isempty(r["hard_reasons"]),hybrids),
        "burning_archived"=>[r["id"] for r in hybrids if r["id"] in archived_ids])
    frontier_gains=Dict(bucket=>Dict(metric=>maximum((r["gains"][metric] for r in rows if stage65_burning(r));init=-Inf)
        for metric in ("Q_sci_lower","Q_eng_lower")) for (bucket,rows) in front if any(stage65_burning,rows))
    stage65_coverage=Dict(
        "original_burning_A"=>!isempty(burning_originals["A"]),
        "original_burning_B"=>!isempty(burning_originals["B"]),
        "multiple_original_burning_topologies"=>length(topologies)>=2,
        "scientific_break_even"=>get(get(maxima,"Q_sci_lower",Dict()),"value",-Inf)>=1)
    acceptance=Dict("budget_complete"=>length(records)==mission["budget"],
        "explicit_burning_hybrid_archived"=>!isempty(hybrid_summary["burning_archived"]))
    keys_for_summary=("id","index","fingerprint","parents","generation","operation","change","topology",
        "bucket","burn_eligible","gains","worst_normalized_margin","novelty","structure_added","structure_removed",
        "niche_key","action","parent_pool","candidate_failure","declared_l5_hardware","l5_orbit_geometry_sha256",
        "search_arm","search_budget","search_objective","progress_family","local_burning_step","coordinate","log_step","coordinate_steps",
        "sol_branch_jump","sol_attempt_interval","sol_opportunity","warm_climb_turn","structural_parameter_steps",
        "mechanism_module_id","mechanism_host_family","ablation_module","ablation_comparison","full_vs_control","edit_level","structure_schema",
        "reused_support_binding","proposed_change","feedback_gaps","parent_exhaust","parent_meters","parent_support_index","fixed_footprint_relief_W","feedback_available","feedback_reasons","feedback_attempt","feedback_cooldown","sheath_excess_ratio","parent_periodic_necessary_conditions",
        "parent_fingerprints","proposal_rejections","task","hifi_attachments","effective_evidence","parent_comparisons",
        "constraint_model_gaps","process_model_gaps","model_scope_net_gain","full_physics_verified_net_gain","hard_reasons")
    function summary_entry(r)
        result=Dict{String,Any}(k=>r[k] for k in keys_for_summary if haskey(r,k))
        result["detachment"]=stage6_sol_evidence(r)
        result["constraint_statuses"]=Dict(k=>v["status"] for (k,v) in get(r,"constraints",Dict()))
        if !isempty(get(r,"process_card_uncertainty",Dict()))
            result["process_card_verification"]=Dict(e["factor"]=>get(e,"model_form_status","unknown")
                for e in values(r["process_card_uncertainty"]))
        end
        result
    end
    edits=count(r->get(r,"change","")=="structure_edit",records)
    trials=count(r->r["generation"]>0,records)
    sol_min=stage65_sol_minimum(filter(r->r["bucket"]!="hard_reject",records))
    burning_sol_min=stage65_sol_minimum(eligible)
    Dict("schema"=>mission["schema"],"mission"=>mission,
        "model_library_fingerprint"=>get(mission,"model_library_fingerprint",model_library_fingerprint(Dict())),
        "frontier_A"=>[r["id"] for r in front["A"]],"frontier_B"=>[r["id"] for r in front["B"]],
        "physics_metrics"=>stage6_physics_metrics(records;target_count=mission["budget"]),
        "historical_structure_comparison"=>stage6_history_comparison(records,structure_history),
        "original_metric_scope"=>"pool-local N1-N3 structural edits outside seed graphs; cross-pool attribution requires a verified lineage",
        "burning_detachment"=>stage6_detachment_counts(eligible),
        "original_A"=>[r["id"] for r in originals["A"]],"original_B"=>[r["id"] for r in originals["B"]],
        "original_burning_topologies"=>topologies,"discovery_acceptance"=>acceptance,"stage65_coverage"=>stage65_coverage,
        "hard_reject"=>[r["id"] for r in records if r["bucket"]=="hard_reject"],
        "outside_frontiers"=>[r["id"] for r in records if r["bucket"]=="outside_frontiers"],
        "candidate_lineage"=>summary_entry.(records),"generations"=>generations,"burning_candidates"=>[r["id"] for r in eligible],
        "niche_elites"=>Dict(k=>[r["id"] for r in v] for (k,v) in niches),
        "niche_originals"=>Dict(k=>[r["id"] for r in v] for (k,v) in original_niches if !isempty(v)),
        "structural_edits"=>edits,"nonseed_evaluations"=>trials,
        "structural_edit_fraction"=>iszero(trials) ? 0.0 : edits/trials,
        "unique_original_frontier_structures"=>length(Set(r["fingerprint"] for rows in values(originals) for r in rows)),
        "unique_original_archived_structures"=>length(Set(r["fingerprint"]
            for rows in Iterators.flatten((values(originals),values(original_niches))) for r in rows)),
        "best_burning_gains"=>maxima,"best_archived_burning_gains"=>frontier_gains,
        "min_sol_target_temperature_K"=>isfinite(sol_min) ? sol_min : "unknown",
        "best_burning_min_sol_target_temperature_K"=>isfinite(burning_sol_min) ? burning_sol_min : "unknown",
        "model_scope_net_gain_count"=>count(r->get(r,"model_scope_net_gain",false),[front["A"];front["B"]]),
        "explicit_hybrids"=>hybrid_summary,"model_gap_demand"=>requests)
end

function topology_choices(config)
    g=config["geometry"]
    bulk=concept_parallel_bulk(g,config["transport"])
    choices=[:closed_torus,:open_mirror,:closed_open,:reversed_open]
    haskey(g,"radial_build") && push!(choices,:vacuum_torus)
    haskey(config,"radial_dynamics") && filter!(choice->choice ∉ (:closed_torus,:vacuum_torus),choices)
    haskey(config,"fuel_mixture") && filter!(choice->choice in (:closed_torus,:vacuum_torus),choices)
    current=bulk=="closed_field_core" ?
        (haskey(g,"toroidal_equilibrium") && get(g,"plasma_current_A",0)==0 ? :vacuum_torus : :closed_torus) :
        bulk=="gas_dynamic" ? :open_mirror :
        get(g,"reversed_topology",false) ? :reversed_open : :closed_open
    filter(!=(current),choices)
end

function stage65_heating_deposition(cfg,rf)
    child=mutate_concept_mechanism(cfg,:rf,rf)
    basis=get(get(cfg,"l5_verification",Dict()),"design_basis",Dict())
    get(basis,"schema","")=="axial_installed_engineering_v1" || return child
    basis["installation_sha256"]==FusionConceptStage01.axial_installation_digest(cfg) ||
        throw(ArgumentError("RF edit requires a matching parent installation"))
    FusionConceptStage01.rebuild_sol_installation(cfg,child)
end

function stage65_heating_profile(cfg,rng;redistribute=false)
    rf=deepcopy(cfg["rf"])
    haskey(rf,"outside_core_fraction") && !redistribute ? delete!(rf,"outside_core_fraction") :
        (rf["outside_core_fraction"]=0.03+0.12rand(rng))
    stage65_heating_deposition(cfg,rf)
end

function stage65_explore(cfg,rng;pulse_duration=nothing)
    g=cfg["geometry"]
    t=cfg["transport"]
    opened=concept_parallel_bulk(g,t)!="closed_field_core"
    moves=[:windings,:transport,:heating_profile,:thermal_recovery,:utility_cooling]
    isempty(topology_choices(cfg)) || push!(moves,:topology)
    haskey(cfg,"rf") || filter!(!=(:heating_profile),moves)
    opened && append!(moves,[:barrier,:direct_recovery,:end_closure])
    modules=get(cfg,"mechanism_modules",[])
    additions=eligible_mechanism_modules(cfg)
    replacements=[(e["id"],c.id) for e in modules for c in eligible_mechanism_modules(detach_mechanism_module(cfg,e["id"]))
        if c.id!=e["id"] && c.role==mechanism_registry()[e["id"]].role]
    isempty(additions) || push!(moves,:attach_module)
    isempty(modules) || push!(moves,:detach_module)
    isempty(replacements) || push!(moves,:swap_module)
    !opened && !haskey(cfg,"beam") && push!(moves,:fuel_channels)
    pulse_duration!==nothing && g["metric"]=="cylindrical" && push!(moves,:pulse)
    action=rand(rng,moves)
    if action==:attach_module
        return "attach_mechanism_module",attach_mechanism_module(cfg,rand(rng,additions).id)
    elseif action==:detach_module
        return "detach_mechanism_module",detach_mechanism_module(cfg,rand(rng,modules)["id"])
    elseif action==:swap_module
        return "swap_mechanism_module",swap_mechanism_module(cfg,rand(rng,replacements)...)
    elseif action==:topology
        return "repartition_shells",mutate_concept_topology(cfg,rand(rng,topology_choices(cfg)))
    elseif action==:windings
        wind=get(g,"curve_coils",nothing)
        if wind!==nothing && haskey(wind,"tilt_rad")
            child=clear_vacuum_sol_connection!(deepcopy(cfg))
            winding=child["geometry"]["curve_coils"]
            if rand(rng,1:3)==1
                planar=iszero(winding["helical_pitch_m"])
                winding["helical_pitch_m"]=planar ? (rand(rng,Bool) ? 0.03 : -0.03)*g["radius_m"] : 0.0
                winding["mode"]=planar ? rand(rng,2:3) : 1
                return "switch_tilted_winding_helicity",child
            end
            compensation=get(winding,"poloidal_field_coils",[])
            if length(compensation)==1 && rand(rng,Bool)
                row=only(compensation)
                offset=1.3winding["wire_radius_m"]
                if row["height_m"]-offset>winding["wire_radius_m"]
                    winding["poloidal_field_coils"]=[merge(row,Dict(
                        "height_m"=>row["height_m"]+side*offset,
                        "relative_current"=>row["relative_current"]/2)) for side in (-1,1)]
                    return "split_poloidal_compensation_pair",child
                end
            end
            previous=winding["count"]
            winding["count"]=rand(rng,filter(>=(2),[previous-2,previous+2]))
            winding["current_A"]*=previous/winding["count"]
            for pf in get(winding,"poloidal_field_coils",[])
                pf["relative_current"]*=winding["count"]/previous
            end
            return "evolve_tilted_winding_count",child
        end
        counts=filter(!=(get(something(wind,Dict()),"count",0)),[6,8,10,12])
        return "evolve_spatial_winding",mutate_concept_coils(cfg;count=rand(rng,counts),
            mode=rand(rng,1:3),stations=rand(rng,2:3),clearance_fraction=0.4+0.35rand(rng),
            spacing_fraction=0.27+0.16rand(rng),helical_pitch_fraction=0.08+0.12rand(rng),
            wire_radius_m=wind===nothing ? nothing : wind["wire_radius_m"])
    elseif action==:transport
        regimes=["local_gyro_bohm","classical_shear"]
        haskey(g,"toroidal_equilibrium") && !get(g,"reversed_topology",false) && push!(regimes,"critical_gradient")
        regime=rand(rng,filter(!=(get(t,"radial_model","local_gyro_bohm")),regimes))
        return "switch_radial_transport_regime",switch_radial_transport_regime(cfg,regime)
    elseif action==:end_closure
        current=get(t,"end_loss_closure","gas_dynamic")
        return "switch_open_end_closure",switch_open_end_closure(cfg,
            current=="gas_dynamic" ? "pitch_angle_scattering" : "gas_dynamic")
    elseif action==:fuel_channels
        fuel=get(cfg,"fuel_mixture",Dict())
        current=haskey(cfg,"dt_fuel") ? :dt : ("d_he3" in fuel["channels"] ? :dhe3 : :dd)
        dd_supported=!haskey(g,"magnet_engineering") ||
            haskey(get(g,"neutron_transport_by_channel",Dict()),"dd_neutron")
        channels=dd_supported ? [:dt,:dd,:dhe3] : [:dt,:dhe3]
        return "switch_fuel_channels",switch_fuel_channels(cfg,rand(rng,filter(!=(current),channels)))
    elseif action==:pulse
        spec=get(cfg,"radial_dynamics",Dict())
        current=isempty(spec) ? :stationary : haskey(spec,"coaxial_circuit") ? :coaxial_circuit : :frozen_axial_flux
        drive=rand(rng,filter(!=(current),[:stationary,:coaxial_circuit,:frozen_axial_flux]))
        return "switch_pulse_drive",switch_pulse_drive(cfg,drive;duration_s=pulse_duration)
    elseif action==:heating_profile
        return "edit_heating_deposition",stage65_heating_profile(cfg,rng)
    elseif action==:thermal_recovery
        engine=haskey(cfg["plant"],"heat_engine") ? nothing :
            Dict("hot_K"=>800.0,"cold_K"=>310.0,"fraction_of_carnot"=>[0.5,0.6,0.7],
                "first_wall_recovery_fraction"=>0.3,"target_recovery_fraction"=>0.20)
        return "edit_thermal_recovery",mutate_concept_mechanism(cfg,:heat_engine,engine)
    elseif action==:utility_cooling
        child=deepcopy(cfg)
        if pop!(child,"mechanism_rewrite",nothing)===nothing
            child["mechanism_rewrite"]="series_utility_cooling"
        end
        return "rewrite_utility_cooling",child
    elseif action==:barrier
        barrier=haskey(cfg["transport"],"end_barrier_V") ? nothing : 400+1200rand(rng)
        return "edit_end_barrier",mutate_concept_mechanism(cfg,:end_barrier,barrier)
    else
        fraction=haskey(cfg["plant"],"direct_recovery_fraction") ? nothing : 0.12+0.16rand(rng)
        return "edit_direct_recovery",mutate_concept_mechanism(cfg,:direct_recovery_fraction,fraction)
    end
end

function stage65_direction(cfg,parent,records,rng)
    coordinate=rand(rng,concept_coordinates(cfg))
    steps=[r for r in records if r["parents"]==[parent["id"]] &&
        get(r,"coordinate","")==string(coordinate)]
    default=coordinate==:heating ? -1.0 : 1.0
    if haskey(parent,"coordinate") && Symbol(parent["coordinate"]) in concept_coordinates(cfg) &&
            compare_plasma_concepts(parent,records[only(parent["parent_indices"])])=="dominates" && rand(rng)<0.65
        coordinate=Symbol(parent["coordinate"])
        return coordinate,sign(parent["log_step"])*min(0.21,1.25abs(parent["log_step"]))
    end
    # Failed and dominated directions contract and reverse. Non-dominated
    # trials can continue through their own lineage and do not define a score.
    if !isempty(steps)
        last_step=last(steps)
        improved=haskey(last_step,"gains") && compare_plasma_concepts(last_step,parent)=="dominates"
        sign_step=improved ? sign(last_step["log_step"]) : -sign(last_step["log_step"])
        return coordinate,sign_step*max(0.025,0.7abs(last_step["log_step"]))
    end
    coordinate,default*(0.07+0.10rand(rng))
end

function stage65_try_edit(edit, operation, parents, rejections)
    try
        edit()
    catch err
        err isa Union{DomainError,ArgumentError} || rethrow()
        push!(rejections,Dict("operation"=>operation,"parents"=>copy(parents),
            "error_type"=>string(typeof(err)),"reason"=>sprint(showerror,err)))
        nothing
    end
end

function stage65_module_coverage(roots,records,designs,retry)
    isempty(mechanism_registry()) && return nothing
    visited=Set((get(row,"mechanism_module_id",""),get(row,"mechanism_host_family","")) for row in records)
    available=NamedTuple[]
    for root in roots
        config=designs[root["id"]]
        family=join((config["geometry"]["metric"],concept_macro_confinement(config),
            haskey(config,"radial_dynamics") ? "pulsed" : "stationary"),"|")
        for card in eligible_mechanism_modules(config)
            (card.id,family) in visited && continue
            push!(available,(;root,config,family,card))
            push!(visited,(card.id,family))
        end
    end
    sort!(available;by=m->(count(row->get(row,"mechanism_module_id","")==m.card.id,records),-m.card.contract.priority,m.card.id,m.root["index"]))
    retry<length(available) ? available[retry+1] : nothing
end

const STAGE10C_OBJECTIVES=("Q_sci_lower","Q_eng_lower","E_net_adj","worst_normalized_margin")
stage10c_metric(row,metric)=get(metric=="worst_normalized_margin" ? row : get(row,"gains",Dict()),metric,nothing)
stage10c_exploration(slot)=mod1(slot,11) in (1,5,9)

function stage10c_progress(records)
    # Compare receipts in their evaluated physical task. Count genuine new extrema,
    # and disallow a gain hit from a row dominated by an earlier comparable row.
    recent=last(records,min(44,length(records)))
    old=length(records)-length(recent)
    history=Dict{Any,Vector{Dict{String,Any}}}()
    statistics=Dict{String,Tuple{Int,Vector{Int}}}()
    for (i,row) in enumerate(records)
        arm=get(row,"search_arm","")
        trial=i>old && !isempty(arm) && get(row,"search_budget","")=="progress"
        count,hits=get(statistics,arm,(0,zeros(Int,length(STAGE10C_OBJECTIVES))))
        prior_margin_hits=hits[end]
        if row["bucket"]!="hard_reject" && haskey(row,"task") && haskey(row,"uncertainty_width")
            key=Tuple(row["task"])
            peers=get!(Vector{Dict{String,Any}},history,key)
            if trial && !isempty(peers) && !any(p->compare_plasma_concepts(p,row)=="dominates",peers)
                for (j,metric) in enumerate(STAGE10C_OBJECTIVES)
                    value=stage10c_metric(row,metric)
                    previous=maximum((x for peer in peers for x in (stage10c_metric(peer,metric),)
                        if finite_concept_value(x));init=-Inf)
                    if finite_concept_value(value) && isfinite(previous) &&
                            value>previous+1e-9max(1.0,abs(previous))
                        hits[j]+=1
                    end
                end
            end
            if trial
                parents=get(row,"parent_indices",[])
                if length(parents)==1
                    parent=records[only(parents)]
                    now,before=stage10c_metric(row,"worst_normalized_margin"),stage10c_metric(parent,"worst_normalized_margin")
                    if row["task"]==parent["task"] && all(finite_concept_value,(now,before)) && before<0 && now>before+0.005
                        hits[end]=prior_margin_hits+1
                    end
                end
            end
            push!(peers,row)
        end
        trial && (statistics[arm]=(count+1,hits))
    end
    statistics
end

function stage10c_pick_parent(pool,metric,visits,rng;axis_leaders=false)
    # Choose within a physical task, then prefer its selected extremum while giving
    # other Pareto extrema and lightly visited parents a chance.
    tasks=Dict{Tuple,Vector{Dict{String,Any}}}()
    for row in pool
        axis_leaders && !finite_concept_value(stage10c_metric(row,metric)) && continue
        push!(get!(Vector{Dict{String,Any}},tasks,Tuple(get(row,"task",[]))),row)
    end
    groups=sort!(collect(values(tasks));by=rows->minimum(r->r["index"],rows))
    group=rand(rng,groups)
    if axis_leaders
        best=maximum(r->stage10c_metric(r,metric),group)
        group=filter(r->stage10c_metric(r,metric)==best,group)
    end
    extremes=Dict{String,Any}[]
    for axis in (axis_leaders ? () : STAGE10C_OBJECTIVES)
        known=filter(r->finite_concept_value(stage10c_metric(r,axis)),group)
        isempty(known) && continue
        best=maximum(r->stage10c_metric(r,axis),known)
        best_rows=filter(r->stage10c_metric(r,axis)==best,known)
        append!(extremes,best_rows)
        axis==metric && append!(extremes,best_rows)
    end
    choices=[extremes;group]
    weights=cumsum([1/(1+get(visits,r["id"],0)) for r in choices])
    choices[searchsortedfirst(weights,rand(rng)*last(weights))]
end

function stage10c_parent(records,niches,front,viable,slot,niche_visits,parent_visits,rng)
    exploration=stage10c_exploration(slot)
    axis=mod1(slot,length(STAGE10C_OBJECTIVES))
    metric=STAGE10C_OBJECTIVES[axis]
    pools=Dict("niche:"*key=>rows for (key,rows) in niches)
    isempty(pools) && (pools["viable"]=viable)
    if !exploration
        for bucket in ("A","B")
            isempty(front[bucket]) || (pools[bucket]=front[bucket])
        end
        near=filter(near_feasible_plasma_concept,viable)
        isempty(near) || (pools["near_feasible"]=near)
        burning=filter(viable) do row
            get(row,"burn_eligible",false) && isempty(get(row,"hard_reasons",[])) &&
                finite_concept_value(stage10c_metric(row,metric))
        end
        isempty(burning) || (pools["burning_axis_leaders"]=burning)
    end
    arms=sort!(collect(keys(pools)))
    if exploration
        count_for(key)=get(niche_visits,chopprefix(key,"niche:"),0)
        minimum_count=minimum(count_for,arms)
        arm=rand(rng,filter(key->count_for(key)==minimum_count,arms))
    else
        stats=stage10c_progress(records)
        total=sum(first,values(stats);init=0)
        function confidence(key)
            n,hits=get(stats,key,(0,zeros(Int,length(STAGE10C_OBJECTIVES))))
            # Dedicated exploration already services poorly sampled niches.
            # Keep an optimism bonus without letting it overwhelm real progress.
            (hits[axis]+0.25)/(n+2)+0.10sqrt(log1p(total)/(n+1))
        end
        best=maximum(confidence,arms)
        arm=rand(rng,filter(key->confidence(key)==best,arms))
    end
    parent=stage10c_pick_parent(pools[arm],metric,parent_visits,rng;axis_leaders=arm=="burning_axis_leaders")
    (;arm,parent,metric,budget=exploration ? "exploration" : "progress")
end

const STAGE105_FAMILY_WINDOW=20
const STAGE105_COLD_OBJECTIVES=("peak_ion_temperature_keV",STAGE10C_OBJECTIVES...)

stage105_family(config)=haskey(config,"radial_dynamics") ? "pulsed" : concept_macro_confinement(config)
stage105_cold(row)=!get(row,"burn_eligible",false) ||
    !(finite_concept_value(stage10c_metric(row,"Q_sci_lower")) && stage10c_metric(row,"Q_sci_lower")>=0.2)

function stage105_metric(row,metric)
    metric!="peak_ion_temperature_keV" && return stage10c_metric(row,metric)
    maximum((T for s in get(row,"support",[]) if s["status"]=="computed"
        for T in get(get(s,"temperatures",Dict()),"ion_keV",[]) if finite_concept_value(T));init=-Inf)
end

function stage106_hot_low_q(row)
    gain=stage10c_metric(row,"Q_sci_lower")
    finite_concept_value(gain) && gain<0.2 && stage105_metric(row,"peak_ion_temperature_keV")>=18
end

stage107_overheated_low_q(row)=stage106_hot_low_q(row) &&
    stage105_metric(row,"peak_ion_temperature_keV")>=45.0

# Compare measured outcomes with the best previously observed in this family.
# Failed trials count as attempts. Only an actual improvement ends the streak.
function stage106_sol_progress(records,designs,family;streak_ids=nothing)
    best_t,best_margin=Inf,-Inf
    misses=0
    streak_ids===nothing || empty!(streak_ids)
    for r in records
        stage105_family(designs[r["id"]])==family || continue
        attempt=get(r,"operation","")=="continuous_coupled_sol_detachment"
        valid=r["bucket"]!="hard_reject" && get(r,"burn_eligible",false)
        t=valid ? stage65_sol_minimum((r,)) : Inf
        constraint=get(get(r,"constraints",Dict()),"divertor_detachment_temperature",Dict())
        margin=get(constraint,"margin_lower",nothing)
        if !finite_concept_value(margin)
            span=get(constraint,"support_margin_span",[])
            margin=span isa AbstractVector && !isempty(span) ? first(span) : nothing
        end
        m=valid && finite_concept_value(margin) ? margin : -Inf
        improved=m>best_margin || (isfinite(m) && m==best_margin && isfinite(t) && t<=0.99best_t)
        if improved
            misses=0
            streak_ids===nothing || empty!(streak_ids)
        elseif attempt
            misses+=1
            streak_ids===nothing || push!(streak_ids,r["id"])
        end
        best_t,best_margin=min(t,best_t),max(m,best_margin)
    end
    (;misses,interval=misses>=6 ? 8 : 3,best_t,best_margin)
end

stage106_sol_interval(records,designs,family)=stage106_sol_progress(records,designs,family).interval

function stage106_detachment_edit(cfg,parent,variant,metadata)
    start=cfg
    jumped=false
    if mod(variant,3)==1
        jump=gap_guided_concept(cfg,parent)
        if jump!==nothing && first(jump)=="improve_sol_detachment"
            start=last(jump)
            jumped=true
        end
    end
    mount=mod(variant,3)==0 ? start : stage105_attach_categories(start,("vapor_shielding",))
    steps=concept_detachment_step(mount,variant)
    length(steps)>=2 || return nothing
    scaled=[c=>s*max(0.20,0.78^variant) for (c,s) in steps]
    out=step_concept_coordinates(mount,scaled;preserve_engineering_limits=true)
    jumped && (metadata["sol_branch_jump"]=true)
    mounted=get(mount,"mechanism_modules",[])!=get(cfg,"mechanism_modules",[])
    field=jumped || mounted ? "structural_parameter_steps" : "coordinate_steps"
    metadata[field]=[Dict("coordinate"=>string(c),"log_step"=>s) for (c,s) in scaled]
    FusionConceptStage01.rebuild_sol_installation(cfg,out)
end

function stage106_family_turn(records,reservations,family,field)
    eligible(r)=r isa AbstractDict && get(r,"progress_family","")==family &&
        get(r,"parent_pool","")!="frontier_repair" && haskey(r,field)
    1+count(eligible,records)+count(eligible,reservations)
end

function stage105_family_capacity(history,family)
    # Two initial slots cannot each satisfy a 35% integral quota. Require
    # distinct families while starting, then enforce the exact bound.
    recent=last(history,min(length(history),STAGE105_FAMILY_WINDOW-1))
    bound(n)=n<3 ? 1 : fld(35n,100)
    count(==(family),history)<bound(length(history)+1) &&
        count(==(family),recent)<bound(length(recent)+1)
end

function stage105_repair_pool(rows)
    candidates=filter(r->near_feasible_plasma_concept(r;search_pool=true),rows)
    repairs=Dict{String,Any}[]
    for task in unique(r["task"] for r in candidates)
        peers=filter(r->r["task"]==task,candidates)
        for axis in ("worst_normalized_margin","Q_sci_lower")
            known=filter(r->finite_concept_value(stage105_metric(r,axis)),peers)
            isempty(known) && continue
            best=maximum(r->stage105_metric(r,axis),known)
            append!(repairs,filter(r->stage105_metric(r,axis)==best,known))
        end
        append!(repairs,filter(peers) do r
            q=stage105_metric(r,"Q_sci_lower")
            finite_concept_value(q) && q>=0.5
        end)
    end
    unique!(repairs)
end

function stage105_parent(records,designs,niches,front,viable,slot,niche_visits,parent_visits,rng,reservations=String[])
    explore()=begin
        pools=isempty(niches) ? Dict("viable"=>viable) : niches
        visits(k)=get(niche_visits,k,0)
        n=minimum(visits,keys(pools))
        keys_at_min=sort!([k for k in keys(pools) if visits(k)==n])
        key=rand(rng,keys_at_min)
        metric="worst_normalized_margin"
        (;arm="niche:"*key,parent=stage10c_pick_parent(pools[key],metric,parent_visits,rng),
            metric,budget="exploration",family="")
    end
    stage10c_exploration(slot) && return explore()
    families=Dict{String,Vector{Dict{String,Any}}}()
    for row in viable
        row["bucket"]=="hard_reject" && continue
        finite_concept_value(stage105_metric(row,"peak_ion_temperature_keV")) || continue
        family=stage105_family(designs[row["id"]])
        push!(get!(Vector{Dict{String,Any}},families,family),row)
    end
    history=[r["progress_family"] for r in records if get(r,"search_budget","")=="progress" &&
        haskey(r,"progress_family")]
    append!(history,(r isa AbstractString ? r : r["progress_family"] for r in reservations
        if r isa AbstractString || haskey(r,"progress_family")))
    arms=sort!([family for family in keys(families) if stage105_family_capacity(history,family)])
    isempty(arms) && return explore()
    used(family)=count(==(family),history)
    least=minimum(used,arms)
    family=rand(rng,filter(f->used(f)==least,arms))
    pool=families[family]
    arm="family_axis_leaders:"*family
    turn=used(family)+1
    if mod1(turn,4)==2
        near=stage105_repair_pool(pool)
        isempty(near) || ((arm,pool)=("near_feasible",near))
    elseif mod1(turn,4)==3
        objective=isodd(cld(turn,4)) ? "Q_eng_lower" : "E_net_adj"
        available=Set(r["id"] for r in pool)
        feasible=filter(r->r["id"] in available && !stage105_cold(r) &&
            finite_concept_value(stage105_metric(r,objective)) && !isempty(concept_coordinates(designs[r["id"]])),front["A"])
        isempty(feasible) || ((arm,pool)=("engineering_gain",feasible))
    elseif mod1(turn,4)==4
        available=Set(r["id"] for r in pool)
        for label in (isodd(cld(turn,4)) ? ("B","A") : ("A","B"))
            archived=filter(r->r["id"] in available,front[label])
            isempty(archived) && continue
            (arm,pool)=(label,archived)
            break
        end
        if startswith(arm,"family_axis_leaders:")
            warm=filter(pool) do r
                q=stage105_metric(r,"Q_sci_lower")
                !stage105_cold(r) && finite_concept_value(q) && q>=1 &&
                    any(first(direction)=="compact_high_field" for direction in coupled_concept_directions(designs[r["id"]]))
            end
            isempty(warm) || ((arm,pool)=("frontier_repair",warm))
        end
    end
    cold_only=all(r->stage105_cold(r) && !stage106_hot_low_q(r),pool)
    axes=cold_only ? STAGE105_COLD_OBJECTIVES : STAGE10C_OBJECTIVES
    metric=arm=="engineering_gain" ? objective : arm=="near_feasible" ? "worst_normalized_margin" :
        arm=="frontier_repair" ? "Q_sci_lower" : axes[mod1(turn,length(axes))]
    known=filter(r->finite_concept_value(stage105_metric(r,metric)),pool)
    for fallback in axes
        isempty(known) || break
        metric=fallback
        known=filter(r->finite_concept_value(stage105_metric(r,metric)),pool)
    end
    isempty(known) && return explore()
    tasks=unique(r["task"] for r in known)
    visits(task)=sum(r->get(parent_visits,r["id"],0),filter(r->r["task"]==task,known))
    min_visits=minimum(visits,tasks)
    task=rand(rng,filter(t->visits(t)==min_visits,tasks))
    peers=filter(r->r["task"]==task,known)
    best=maximum(r->stage105_metric(r,metric),peers)
    leaders=filter(r->stage105_metric(r,metric)==best,peers)
    min_parent_visits=minimum(r->get(parent_visits,r["id"],0),leaders)
    parent=rand(rng,filter(r->get(parent_visits,r["id"],0)==min_parent_visits,leaders))
    (;arm,parent,metric,budget="progress",family)
end

function stage10c_pattern(parent,records,available;gain_momentum=false,hot_regime=false)
    steps=Dict{Symbol,Float64}()
    row=parent
    for _ in 1:3
        indices=get(row,"parent_indices",[])
        length(indices)==1 || break
        ancestor=records[only(indices)]
        get(row,"task",nothing)==get(ancestor,"task",nothing) || break
        hot_regime && !stage106_hot_low_q(ancestor) && break
        row_steps=get(row,"coordinate_steps",haskey(row,"coordinate") ?
            [Dict("coordinate"=>row["coordinate"],"log_step"=>row["log_step"])] : [])
        isempty(row_steps) && break
        a,b=stage10c_metric(row,"worst_normalized_margin"),stage10c_metric(ancestor,"worst_normalized_margin")
        comparison=compare_plasma_concepts(row,ancestor)
        margin_gain=all(finite_concept_value,(a,b)) && b<0 && a>b+0.005
        gain_progress=gain_momentum && any(("Q_sci_lower","Q_eng_lower")) do axis
            x,y=stage10c_metric(ancestor,axis),stage10c_metric(row,axis)
            all(finite_concept_value,(x,y)) && y>x
        end
        if hot_regime
            gain_progress || break
            any(m->m["coordinate"]=="heating" && m["log_step"]>0,row_steps) && break
        end
        comparison=="dominates" || margin_gain || (gain_progress && comparison!="dominated") || break
        for move in row_steps
            coordinate=Symbol(move["coordinate"])
            coordinate in available || continue
            steps[coordinate]=get(steps,coordinate,0.0)+move["log_step"]
        end
        row=ancestor
    end
    sort!([c=>clamp(1.15s,-0.20,0.20) for (c,s) in steps if abs(s)>=0.004];by=p->string(first(p)))
end

function stage10c_burning_direction(cfg,parent,records,metric,retry)
    available=concept_coordinates(cfg)
    preferred=[:fuel=>0.006,:plasma_current=>-0.006,:sol_seeding=>0.012,:heating=>-0.006,:field=>0.006]
    directions=filter(move->first(move) in available,preferred)
    append!(directions,[c=>0.006 for c in available if !any(move->first(move)==c,preferred)])
    trials=[directions;[c=>-s for (c,s) in directions]]
    parents=get(parent,"parent_indices",[])
    if get(parent,"local_burning_step",false) && length(parents)==1 && haskey(parent,"coordinate")
        ancestor=records[only(parents)]
        coordinate=Symbol(parent["coordinate"])
        now,before=stage10c_metric(parent,metric),stage10c_metric(ancestor,metric)
        if coordinate in available && parent["task"]==ancestor["task"] &&
                all(finite_concept_value,(now,before)) && now>before &&
                compare_plasma_concepts(parent,ancestor)!="dominated"
            step=parent["log_step"]
            pushfirst!(trials,coordinate=>sign(step)*min(1.25abs(step),0.02))
        end
    end
    sampled=Set((Symbol(row["coordinate"]),sign(row["log_step"])) for row in records
        if get(row,"parents",[])==[parent["id"]] && get(row,"local_burning_step",false) && haskey(row,"coordinate"))
    outstanding=filter(move->(first(move),sign(last(move))) ∉ sampled,trials)
    if !isempty(outstanding)
        return outstanding[mod1(retry+1,length(outstanding))]
    end
    coordinate,step=trials[mod1(retry+1,length(trials))]
    count_trials=count(row->get(row,"parents",[])==[parent["id"]] && get(row,"local_burning_step",false),records)
    coordinate=>step*0.5^(max(1,count_trials÷length(trials)))
end

function stage10c_retry_direction(op,steps,parent,records)
    prior=findlast(row->get(row,"parents",[])==[parent["id"]] &&
        get(row,"operation","")==op && haskey(row,"coordinate_steps"),records)
    if prior!==nothing
        trial=records[prior]
        if trial["bucket"]=="hard_reject" || compare_plasma_concepts(trial,parent)=="dominated"
            steps=[Symbol(m["coordinate"])=>0.5m["log_step"] for m in trial["coordinate_steps"]]
        end
    end
    op,steps
end

stage10c_scaled_direction(label,steps,parent,records)=
    stage10c_retry_direction("continuous_coupled_"*label,steps,parent,records)

function stage10c_climb(cfg,parent,records,slot,retry;coupled=false)
    pattern=stage10c_pattern(parent,records,concept_coordinates(cfg);gain_momentum=coupled)
    directions=coupled_concept_directions(cfg)
    if coupled
        # Warm detachment trials have their own measured dispatch interval.
        filter!(d->first(d)!="sol_detachment",directions)
    end
    if length(pattern)>=2 && mod1(slot,3)!=3
        coupled && return stage10c_retry_direction("continuous_lineage_pattern",pattern,parent,records)
        return "continuous_lineage_pattern",pattern
    elseif !isempty(directions) && (coupled || mod1(slot,4)!=4)
        offset=count(r->get(r,"parents",[])==[parent["id"]] &&
            startswith(get(r,"operation",""),"continuous_coupled_"),records)
        label,steps=directions[mod1(offset+retry+1,length(directions))]
        return stage10c_scaled_direction(label,steps,parent,records)
    end
    nothing
end

function stage106_warm_climb(cfg,parent,records,source,metric,slot,retry)
    if source=="frontier_repair"
        compact=only(filter(d->first(d)=="compact_high_field",coupled_concept_directions(cfg)))
        return stage10c_scaled_direction(first(compact),last(compact),parent,records),nothing
    end
    if mod1(slot,5) in (1,3)
        step=stage10c_burning_direction(cfg,parent,records,metric,retry)
        abs(last(step))>=0.0015 && return nothing,step
    end
    stage10c_climb(cfg,parent,records,slot,retry;coupled=true),nothing
end

function stage105_cold_climb(cfg,parent,records,retry)
    hot=stage106_hot_low_q(parent)
    overheated=stage107_overheated_low_q(parent)
    if hot && !overheated && iseven(retry)
        pattern=stage10c_pattern(parent,records,concept_coordinates(cfg);gain_momentum=true,hot_regime=true)
        length(pattern)>=2 && return "continuous_lineage_pattern",pattern
    end
    prefix,choices=if overheated
        "continuous_coupled_overheated_low_q_",concept_overheated_low_q_directions(cfg)
    elseif hot
        "continuous_coupled_hot_low_q_",concept_hot_low_q_directions(cfg)
    else
        "continuous_coupled_cold_",concept_cold_directions(cfg)
    end
    isempty(choices) && return nothing
    prior=filter(r->get(r,"parents",[])==[parent["id"]] &&
        startswith(get(r,"operation",""),prefix),records)
    label,steps=choices[mod1(length(prior)+retry+1,length(choices))]
    scale=0.7^fld(length(prior)+retry,length(choices))
    prefix*label,[coordinate=>step*scale for (coordinate,step) in steps]
end

"""Reuse only an identical, completed control with the same comparison basis."""
function stage65_ablation_inputs(full,control,a,b,mechanism;expected=nothing)
    for (config,row) in ((full,a),(control,b))
        get(get(row,"effective_evidence",Dict()),"input",nothing)==discovery_contract_digest(config) || return false
    end
    count(entry->entry["id"]==mechanism,get(full,"mechanism_modules",[]))==1 || return false
    removed=detach_mechanism_module(full,mechanism)
    if expected===nothing
        return FusionConceptStage01.hifi_physical_digest(removed)==FusionConceptStage01.hifi_physical_digest(control) &&
            get(removed,"hifi_observations",nothing)==get(control,"hifi_observations",nothing)
    end
    # Defaults are admissible only when their registered values are available.
    try
        stage65_input_digest(removed)==expected==stage65_input_digest(control)
    catch err
        err isa KeyError || rethrow()
        false
    end
end

# An ablated mechanism contributes one additional uncertainty to the
# full solve. Reconstruct both complete plans, retaining every endpoint
# of that uncertainty and matching all the common axes without rounding.
function stage65_ablation_grid(row)
    plan=get(row,"support_plan",[])
    evidence=get(row,"joint_support_evidence",Dict())
    get(evidence,"all_computed",false) && get(evidence,"all_sign_corners",false) &&
        length(plan)==get(evidence,"evaluated",-1)==get(evidence,"requested",-1) || return nothing
    radial=Float64[]; axes=Set{String}()
    for p in plan
        get(p,"sampling_mode","")=="full_corners" && get(p,"status","")=="computed" &&
            get(p,"error_sample",nothing) isa AbstractDict &&
            FusionConceptStage01.card_number(get(p,"radial",nothing)) || return nothing
        isempty(p["error_sample"]) && push!(radial,p["radial"])
        union!(axes,keys(p["error_sample"]))
    end
    !isempty(radial) && length(axes)==get(evidence,"factor_count",-1)<=3 || return nothing
    bounds=Dict{String,Tuple{Float64,Float64}}()
    for error in values(get(row,"process_card_uncertainty",Dict()))
        factor=get(error,"factor",nothing)
        factor in axes || continue
        lo,hi=get(error,"lower",nothing),get(error,"upper",nothing)
        all(FusionConceptStage01.card_number,(lo,hi)) && lo<=hi || return nothing
        get!(bounds,factor,(lo,hi))==(lo,hi) || return nothing
    end
    keys(bounds)==axes || return nothing
    required=FusionConceptStage01.joint_concept_support_plan(radial,bounds)
    length(required)==length(plan) && all(p.radial==q["radial"] && p.error_sample==q["error_sample"]
        for (p,q) in zip(required,plan)) || return nothing
    (;radial,bounds)
end

function stage65_mechanism_pair(full,control,id)
    a,b=full["effective_evidence"],control["effective_evidence"]
    all(rec->get(rec,"active_dependencies_known",false),(a,b)) || return false
    ma=get(full,"mechanism_modules",[]);mb=get(control,"mechanism_modules",[])
    all(m->m isa AbstractDict && haskey(m,"id"),ma) || return false
    selected=filter(m->m["id"]==id,ma)
    length(selected)==1 && filter(m->m["id"]!=id,ma)==mb || return false
    module_card=only(selected)
    sha=get(module_card,"sha256",nothing)
    sha isa String && occursin(r"^[0-9a-f]{64}$",sha) && get(a["active_dependencies"],id,nothing)==sha &&
        !haskey(b["active_dependencies"],id) &&
        filter(p->first(p)!=id,a["active_dependencies"])==b["active_dependencies"] || return false
    ua=get(full,"process_card_uncertainty",Dict());ub=get(control,"process_card_uncertainty",Dict())
    term="module:"*id
    haskey(ua,term) && get(module_card,"uncertainty",nothing)==ua[term] &&
        filter(p->first(p)!=term,ua)==ub || return false
    x=stage65_ablation_grid(full);y=stage65_ablation_grid(control)
    x!==nothing && y!==nothing && x.radial==y.radial || return false
    factor=get(ua[term],"factor",nothing)
    factor==id && haskey(x.bounds,factor) && !haskey(y.bounds,factor) &&
        filter(p->first(p)!=factor,x.bounds)==y.bounds
end

function stage65_ablation_comparison(full,control;mechanism=nothing,inputs=nothing,expected=nothing)
    get(full,"task",nothing)==get(control,"task",[]) || return "not_comparable"
    for row in (full,control)
        key=get(row,"task",nothing)
        key isa AbstractVector && !isempty(key) &&
            get(get(row,"effective_evidence",Dict()),"task",nothing)==FusionConceptStage01.concept_task_digest(key) ||
            return "not_comparable"
        support=get(row,"support",[])
        !isempty(support) && length(support)==length(get(row,"support_plan",[])) &&
            all(s->get(s,"status",nothing)=="computed",support) || return "not_comparable"
        get(row,"bucket","hard_reject")!="hard_reject" || return "not_comparable"
    end
    a=full["effective_evidence"];b=control["effective_evidence"]
    all(e->get(e,"active_dependencies_known",false)===true,(a,b)) || return "not_comparable"
    haskey(a,"attachments") && get(b,"attachments",nothing)==a["attachments"] &&
        haskey(a,"active_dependencies") && haskey(b,"active_dependencies") || return "not_comparable"
    if mechanism===nothing
        a["active_dependencies"]==b["active_dependencies"] &&
            full["support_plan"]==control["support_plan"] || return "not_comparable"
    else
        inputs!==nothing && stage65_ablation_inputs(inputs...,full,control,mechanism;expected) &&
            stage65_mechanism_pair(full,control,mechanism) || return "not_comparable"
    end
    compare_plasma_concepts(full,control)
end

function stage65_seen_ablation!(reports,trial,parent,module_id,records,designs,committed_inputs)
    key=stage65_input_digest(trial)
    id=get(committed_inputs,key,nothing)
    id===nothing && return false
    row=findfirst(r->r["id"]==id,records)
    # A sibling reservation cannot be used as a result.
    control=row===nothing ? nothing : records[row]
    result="not_comparable"
    if control!==nothing && haskey(designs,id) && stage65_input_digest(designs[id])==key
        evidence=get(control,"effective_evidence",Dict())
        if haskey(designs,parent["id"]) && get(evidence,"input",nothing)==discovery_contract_digest(designs[id])
            result=stage65_ablation_comparison(parent,control;mechanism=module_id,
                inputs=(designs[parent["id"]],designs[id]),expected=key)
        end
    end
    push!(reports,Dict{String,Any}("operation"=>"detach_mechanism_module","parents"=>[parent["id"]],
        "reason"=>"exact control already evaluated or reserved","duplicate_of"=>id,
        "ablation_module"=>module_id,"control_input"=>key,"full_vs_control"=>result))
    true
end

# A saved aggregate is a derived view, not an independent observation.
# Rebuild the two exhaust screens from the bound support rows before a
# checkpoint can affect parent selection, archive comparison or admission.
function stage65_verified_assessment(args...)
    row=verify_discovery_assessment(args...)
    get(get(row,"joint_support_evidence",Dict()),"all_computed",false)===true || return row
    screens=("divertor_detachment_temperature","partially_detached_target_load")
    data=row["support_constraints"]
    listed=row["constraints"]
    any(k->haskey(listed,k) || any(r->haskey(r,k),data),screens) || return row
    subset=[Dict(k=>r[k] for k in screens if haskey(r,k)) for r in data]
    scope="Finite support ($(row["sampling_mode"])) with Stage 4 observation enclosures. No continuous joint enclosure is inferred."
    expected=FusionConceptStage01.Accounting.finite_support_constraints(subset;scope)
    for k in screens
        isequal(get(expected,k,nothing),get(listed,k,nothing)) ||
            throw(ArgumentError("checkpoint exhaust constraint disagrees with support for $(row["id"])/$k"))
    end
    row
end

function stage65_proposal(records,designs,seed,index,generation;require_engineering_bounds=false,retry=0,
        niches=plasma_niche_elites(records),pulse_duration=nothing,search_schedule="legacy",reservations=String[],
        engineering_duration_s=nothing,committed_inputs=Dict{String,String}(),failure_feedback=true,cooldowns=Dict{String,Any}[])
    random_words=[UInt32(seed & 0xffffffff),UInt32(seed>>32),UInt32(index & 0xffffffff),UInt32(index>>32)]
    retry==0 || push!(random_words,UInt32(retry))
    rng=MersenneTwister(random_words)
    front=plasma_frontiers(records)
    viable=filter(r->r["bucket"]!="hard_reject" && haskey(r,"fingerprint"),records)
    if isempty(viable)
        viable=filter(r->r["generation"]==0,records)
    end
    rejections=Dict{String,Any}[]
    recent=last(records,min(12,length(records)))
    function cooled(operation,parents)
        repeats(row)=get(row,"operation","")==operation &&
            Set(get(row,"parents",[]))==Set(parents) && row["bucket"] in ("hard_reject","outside_frontiers")
        # Observing a cooldown is not a failed edit. Older archives can
        # include these observations in the rejection list on the last draw.
        rejected(row)=any(get(r,"reason","")!="feedback cooldown" &&
            get(r,"operation","")==operation && Set(r["parents"])==Set(parents)
            for r in get(row,"proposal_rejections",[]))
        hits=filter(row->repeats(row)||rejected(row),recent)
        length(hits)>=2 || return false
        if operation=="escape_necessary_condition" &&
                !any(x->x["parents"]==parents && x["retry"]==retry,cooldowns)
            push!(cooldowns,Dict("operation"=>operation,"parents"=>copy(parents),"retry"=>retry,
                "witnesses"=>[row["id"] for row in hits],"window"=>length(recent)))
        end
        true
    end
    function compatible_ends(left,right)
        cooled("compose_core_and_open_region",[left["id"],right["id"]]) && return false
        a_design,b_design=designs[left["id"]],designs[right["id"]]
        get(left,"topology",[])!=get(right,"topology",[]) &&
            concept_open_end_parents(a_design,b_design)!==nothing
    end
    roots=filter(r->r["generation"]==0 && r["bucket"]!="hard_reject",records)
    pair_index=index-count(r->r["generation"]==0,records)
    fair=search_schedule=="stage105"
    adaptive=fair || search_schedule=="adaptive"
    # Spend one exploration slot on a dimensioned engineering child. A failed
    # fit is retained as a proposal rejection and the usual search continues.
    if fair && require_engineering_bounds && retry==0 && mod1(pair_index,11)==4
        operation="install_axial_engineering"
        batch=cld(pair_index,11)
        candidates=unique(r->r["id"],[roots;reverse(last(viable,min(8,length(viable))))])
        if !isempty(candidates)
            for parent in circshift(candidates,1-batch)
                id=parent["id"]; cfg=designs[id]
                cfg["geometry"]["metric"]=="cylindrical" && haskey(cfg["geometry"],"magnet_engineering") &&
                    !haskey(cfg,"radial_dynamics") && !haskey(cfg,"l5_verification") || continue
                variant=mod1(batch,3)
                any(r->get(r,"operation","")==operation && r["parents"]==[id] &&
                    get(r,"engineering_variant",0)==variant,records) && continue
                length(rejections)>=3 && break
                child=stage65_try_edit(operation,[id],rejections) do
                    FusionConceptStage01.ensure_l5_backend!()
                    run_hifi_backend("l5_full","propose_axial_engineering",cfg;variant,
                        qualification_duration_s=something(engineering_duration_s,cfg["run"]["duration_s"]))
                end
                child===nothing && continue
                metadata=Dict{String,Any}("generation"=>generation,"parents"=>[id],"parent_indices"=>[parent["index"]],
                    "parent_pool"=>"engineering_design","action"=>"explore","operation"=>operation,
                    "search_budget"=>"exploration","engineering_variant"=>variant,"proposal_rejections"=>rejections)
                return metadata,child
            end
        end
    end
    coverage_slot=mod1(pair_index,11)==5
    attachment=(!adaptive || coverage_slot) ? stage65_module_coverage(roots,records,designs,retry) : nothing
    if attachment!==nothing
        m=attachment
        metadata=Dict{String,Any}("generation"=>generation,"parents"=>[m.root["id"]],
            "parent_indices"=>[m.root["index"]],"parent_pool"=>"root","action"=>"explore",
            "operation"=>"attach_mechanism_module","mechanism_module_id"=>m.card.id,"mechanism_host_family"=>m.family)
        adaptive && (metadata["search_budget"]="exploration")
        return metadata,attach_mechanism_module(m.config,m.card.id)
    end
    initial_pairs=[(a,b) for (i,a) in enumerate(roots) for b in roots[i+1:end] if compatible_ends(a,b)]
    # Exercise each compatible seed pair once before stochastic parent selection.
    pair_slot=adaptive ? (mod1(pair_index,11)==1 && pair_index<=22 ? cld(pair_index,11) : 0) : pair_index
    if retry==0 && 1<=pair_slot<=length(initial_pairs)
        a,b=initial_pairs[pair_slot]
        parents=[a["id"],b["id"]]
        metadata=Dict{String,Any}("generation"=>generation,"parents"=>parents,
            "parent_indices"=>[a["index"],b["index"]],"parent_pool"=>"root_pair",
            "action"=>"compose","operation"=>"compose_core_and_open_region")
        adaptive && (metadata["search_budget"]="exploration")
        child=stage65_try_edit("compose_core_and_open_region",parents,rejections) do
            compose_plasma_concepts(designs[parents[1]],designs[parents[2]])
        end
        child===nothing || return metadata,child
    end
    if fair && retry==0 && mod1(pair_index,11)==9
        offspring=filter(r->r["generation"]>0 && r["bucket"]!="hard_reject",viable)
        shuffle!(rng,offspring)
        for a in offspring, b in offspring
            stage105_family(designs[a["id"]])!=stage105_family(designs[b["id"]]) || continue
            compatible_ends(a,b) || continue
            ids=[a["id"],b["id"]]
            label="compose_core_and_open_region"
            trial=stage65_try_edit(label,ids,rejections) do
                compose_plasma_concepts(designs[ids[1]],designs[ids[2]])
            end
            trial===nothing || return Dict{String,Any}("generation"=>generation,"parents"=>ids,
                "parent_indices"=>[a["index"],b["index"]],"parent_pool"=>"descendant_pair",
                "action"=>"compose","operation"=>label,"search_budget"=>"exploration",
                "search_arm"=>"mechanism_discovery","proposal_rejections"=>rejections),trial
            length(rejections)>=3 && break
        end
        isempty(rejections) && push!(rejections,Dict("operation"=>"compose_core_and_open_region",
            "parents"=>String[],"reason"=>"no compatible cross-family descendants outside cooldown",
            "eligible_descendants"=>length(offspring)))
    end
    # Spend a normal discovery evaluation on a one-module counterfactual.
    if fair && retry==0 && mod1(pair_index,11)==1 && pair_index>22
        attempted=Set((only(r["parents"]),r["ablation_module"]) for r in records if haskey(r,"ablation_module"))
        for parent in viable
            get(parent,"edit_level","") in ("N2","N3") || continue
            any(c->c["comparison"]=="dominates",get(parent,"parent_comparisons",[])) || continue
            id=parent["id"]
            for entry in get(designs[id],"mechanism_modules",[])
                module_id=entry["id"]
                (id,module_id) in attempted && continue
                trial=stage65_try_edit("detach_mechanism_module",[id],rejections) do
                    detach_mechanism_module(designs[id],module_id)
                end
                trial===nothing && continue
                stage65_seen_ablation!(rejections,trial,parent,module_id,records,designs,committed_inputs) && continue
                return Dict{String,Any}("generation"=>generation,"parents"=>[id],"parent_indices"=>[parent["index"]],
                    "parent_pool"=>"mechanism_ablation","action"=>"explore","operation"=>"detach_mechanism_module",
                    "search_budget"=>"exploration","search_arm"=>"mechanism_ablation",
                    "ablation_module"=>module_id,"proposal_rejections"=>rejections),trial
            end
        end
    end
    visits=Dict{String,Int}()
    parent_visits=Dict{String,Int}()
    niche_visits=Dict{String,Int}()
    by_id=Dict(r["id"]=>r for r in records)
    key_for(r)=get(r,"niche_key",join(get(r,"topology",String[]),"/"))
    for r in records, id in r["parents"]
        parent=by_id[id]
        key=get(parent,"fingerprint",id)
        visits[key]=get(visits,key,0)+1
        parent_visits[id]=get(parent_visits,id,0)+1
        niche=key_for(parent)
        niche_visits[niche]=get(niche_visits,niche,0)+1
    end
    schedule=mod1(pair_index,10)
    move=(:compose,:repair,:explore,:climb,:repair,:compose,:climb,:explore,:repair,:climb)[schedule]
    if retry>0
        move=move in (:compose,:explore) ? :explore : (isodd(retry) ? :climb : :explore)
    end
    frontier_slot=schedule in (5,7,9,10) && iseven(retry)
    pool=viable
    source="viable"
    if !adaptive && frontier_slot && !(isempty(front["A"]) && isempty(front["B"]))
        source=isempty(front["A"]) || (!isempty(front["B"]) && schedule in (5,9)) ? "B" : "A"
        pool=front[source]
    elseif !adaptive && !isempty(niches)
        least=minimum(key->get(niche_visits,key,0),keys(niches))
        sparse=sort!([key for key in keys(niches) if get(niche_visits,key,0)==least])
        pool=niches[rand(rng,sparse)]
        source="niche"
    end
    # Rejected rows supply measured conditions, never niche or progress leaders.
    # After six failed progress draws, use the remaining draws for exploration.
    escape_turn=stage10c_exploration(pair_index) ? retry : retry-6
    if fair && failure_feedback && 0<=escape_turn<2
        operation="escape_necessary_condition"
        failed=filter(records) do r
            r["bucket"] in ("hard_reject","outside_frontiers") && haskey(r,"features") &&
                FusionConceptStage01.necessary_escape_conditions(r;exhaust=r["bucket"]=="outside_frontiers")!==nothing && !cooled(operation,[r["id"]])
        end
        # After the progress draws are exhausted, a cooled feedback arm
        # must not keep replaying the same invalid installation edits.
        if isempty(failed) && retry>=6 && any(x->x["retry"]==retry,cooldowns)
            alternate=stage105_parent(records,designs,niches,front,viable,1,niche_visits,parent_visits,rng,reservations)
            parent=alternate.parent
            id=parent["id"]
            eligible(r)=r["bucket"]!="hard_reject" && haskey(designs[r["id"]],"rf") &&
                !cooled("edit_heating_deposition",[r["id"]])
            # Do not spend the final draw on a cooled or absent operator.
            if retry==7 && !eligible(parent)
                remaining=filter(eligible,viable)
                if !isempty(remaining)
                    groups=Dict(k=>filter(eligible,v) for (k,v) in niches if any(eligible,v))
                    alternate=stage105_parent(records,designs,groups,front,remaining,1,niche_visits,parent_visits,rng,reservations)
                    parent=alternate.parent
                    id=parent["id"]
                end
            end
            if eligible(parent)
                # Removing the fraction just introduced by this very edit
                # would retrace an archived edge. Draw a different deposition
                # from the ordinary exploration distribution instead.
                ancestry=get(parent,"parents",String[])
                redistribute=get(parent,"operation","")=="edit_heating_deposition" &&
                    haskey(designs[id]["rf"],"outside_core_fraction") && length(ancestry)==1 &&
                    haskey(designs,only(ancestry))
                child=stage65_try_edit("edit_heating_deposition",[id],rejections) do
                    stage65_heating_profile(designs[id],rng;redistribute)
                end
                if child!==nothing
                    return Dict{String,Any}("generation"=>generation,"parents"=>[id],"parent_indices"=>[parent["index"]],
                        "parent_pool"=>"niche","search_arm"=>alternate.arm,"search_budget"=>alternate.budget,
                        "search_objective"=>alternate.metric,"action"=>"explore","operation"=>"edit_heating_deposition",
                        "feedback_available"=>0,"feedback_attempt"=>retry,"proposal_rejections"=>rejections),child
                end
            end
        end
        if !isempty(failed)
            turns(r)=get(parent_visits,r["id"],0)+count(x->x isa AbstractDict &&
                get(x,"parents",[])==[r["id"]],reservations)
            sort!(failed;by=r->(turns(r),-r["generation"],r["index"]))
            parent=failed[mod1(escape_turn+1,length(failed))]
            id=parent["id"]
            trial=stage65_try_edit(operation,[id],rejections) do
                FusionConceptStage01.necessary_escape_edit(designs[id],parent,turns(parent)+escape_turn;exhaust=parent["bucket"]=="outside_frontiers")
            end
            if trial!==nothing
                metadata=Dict{String,Any}("generation"=>generation,"parents"=>[id],"parent_indices"=>[parent["index"]],
                    "parent_pool"=>"failure_feedback","search_arm"=>"failure_feedback","search_budget"=>"exploration",
                    "action"=>"repair","operation"=>operation,"feedback_available"=>length(failed),
                    "feedback_reasons"=>get(parent,"hard_reasons",String[]),"feedback_attempt"=>retry,
                    "proposal_rejections"=>rejections)
                merge!(metadata,trial.info)
                metadata["proposed_change"]=pop!(metadata,"change")
                return metadata,trial.child
            end
        end
    end
    selected=fair ? stage105_parent(records,designs,niches,front,viable,pair_index,niche_visits,parent_visits,rng,reservations) :
        adaptive ? stage10c_parent(records,niches,front,viable,pair_index,niche_visits,parent_visits,rng) : nothing
    if adaptive
        parent=selected.parent
        source=startswith(selected.arm,"niche:") ? "niche" : selected.arm
        move=if selected.budget=="exploration"
            :explore
        elseif fair && source=="engineering_gain"
            :climb
        elseif fair && source=="near_feasible" && retry==0
            :repair
        elseif source in ("burning_axis_leaders","frontier_repair") || startswith(source,"family_axis_leaders:")
            :climb
        elseif source=="near_feasible"
            mod(pair_index+retry,3)==0 ? :repair : :climb
        else
            mod(pair_index+retry,5)==0 ? :repair : :climb
        end
    else
        least=minimum(r->get(visits,get(r,"fingerprint",r["id"]),0),pool)
        parent=rand(rng,filter(r->get(visits,get(r,"fingerprint",r["id"]),0)==least,pool))
    end
    cfg=designs[parent["id"]]
    parents=[parent["id"]]
    parent_indices=[parent["index"]]
    metadata=Dict{String,Any}("generation"=>generation,"parents"=>parents,"parent_indices"=>parent_indices,
        "parent_pool"=>source)
    adaptive && merge!(metadata,Dict("search_arm"=>selected.arm,"search_budget"=>selected.budget,
        "search_objective"=>selected.metric))
    fair && selected.budget=="progress" && (metadata["progress_family"]=selected.family)
    before_escape=length(rejections)
    escape=if failure_feedback && !(fair && (parent["bucket"]=="hard_reject" ||
            retry>=2 || cooled("escape_necessary_condition",parents)))
        stage65_try_edit("escape_necessary_condition",parents,rejections) do
            FusionConceptStage01.necessary_escape_edit(cfg,parent,retry+get(parent_visits,parent["id"],0))
        end
    end
    if length(rejections)>before_escape
        merge!(metadata,Dict("action"=>"repair","operation"=>"no_compatible_escape","proposal_rejections"=>rejections))
        return metadata,cfg
    end
    if escape!==nothing
        merge!(metadata,escape.info,Dict("action"=>"repair","operation"=>"escape_necessary_condition"))
        metadata["proposed_change"]=pop!(metadata,"change")
        return metadata,escape.child
    end
    operation=""; child=cfg
    hot_sol=fair && selected.budget=="progress" && !(source in ("frontier_repair","engineering_gain","near_feasible")) && !stage105_cold(parent) &&
        get(get(get(parent,"constraints",Dict()),"divertor_detachment_temperature",Dict()),"status","")=="not_met"
    sol_interval=hot_sol ? stage106_sol_interval(records,designs,selected.family) : 0
    if hot_sol
        metadata["sol_attempt_interval"]=sol_interval
        metadata["sol_opportunity"]=stage106_family_turn(records,reservations,selected.family,"sol_attempt_interval")
    end
    if hot_sol && mod(metadata["sol_opportunity"],sol_interval)==0
        label="continuous_coupled_sol_detachment"
        previous=count(r->get(r,"parents",[])==parents && get(r,"operation","")==label,records)
        trial=stage65_try_edit(label,parents,rejections) do
            stage106_detachment_edit(cfg,parent,previous+retry,metadata)
        end
        trial===nothing || ((operation,child)=(label,trial))
    end
    if isempty(operation) && move==:repair && haskey(parent,"constraints")
        excluded=cooled("improve_sol_detachment",parents) ? ("improve_sol_detachment",) : ()
        repair=stage65_try_edit("gap_guided_repair",parents,rejections) do
            gap_guided_concept(cfg,parent;excluded_operations=excluded)
        end
        repair===nothing || ((operation,child)=repair)
        if operation=="improve_sol_detachment" && !cooled("reinforce_winding_and_exhaust",parents)
            combined=stage65_try_edit("reinforce_winding_and_exhaust",parents,rejections) do
                FusionConceptStage01.coupled_winding_repair(child,parent)
            end
            if combined!==nothing
                operation,child="reinforce_winding_and_exhaust",combined
            end
        end
    elseif isempty(operation) && move==:climb && parent["bucket"]!="hard_reject" && !isempty(concept_coordinates(cfg))
        warm=fair && !stage105_cold(parent)
        direction,local_step=if source=="engineering_gain"
            nothing,stage10c_burning_direction(cfg,parent,records,selected.metric,retry)
        elseif warm
            turn=source=="frontier_repair" ? pair_index : stage106_family_turn(records,reservations,selected.family,"warm_climb_turn")
            source=="frontier_repair" || (metadata["warm_climb_turn"]=turn)
            stage106_warm_climb(cfg,parent,records,source,selected.metric,turn,retry)
        elseif fair
            stage105_cold_climb(cfg,parent,records,retry),nothing
        elseif source=="burning_axis_leaders"
            nothing,stage10c_burning_direction(cfg,parent,records,selected.metric,retry)
        elseif adaptive
            stage10c_climb(cfg,parent,records,pair_index,retry),nothing
        else
            nothing,nothing
        end
        if direction!==nothing
            label,steps=direction
            for scale in (1.0,0.5,0.25)
                scaled=[coordinate=>step*scale*0.72^retry for (coordinate,step) in steps]
                trial=stage65_try_edit(label,parents,rejections) do
                    step_concept_coordinates(cfg,scaled;preserve_engineering_limits=fair)
                end
                trial===nothing && continue
                operation,child=label,trial
                metadata["coordinate_steps"]=[Dict("coordinate"=>string(coordinate),"log_step"=>step) for (coordinate,step) in scaled]
                break
            end
        end
        if isempty(operation)
            coordinate,step=local_step===nothing ? stage65_direction(cfg,parent,records,rng) : local_step
            label="continuous_log_coordinate_step"
            trial=stage65_try_edit(label,parents,rejections) do
                step_concept_coordinate(cfg,coordinate,step;preserve_engineering_limits=fair)
            end
            if trial!==nothing
                operation,child=label,trial
                merge!(metadata,Dict("coordinate"=>string(coordinate),"log_step"=>step,"change"=>"non_structural"))
                local_step===nothing || (metadata["local_burning_step"]=true)
            end
        end
    elseif move==:compose
        donor_pool=filter(r->compatible_ends(parent,r),viable)
        if !isempty(donor_pool)
            donor=rand(rng,donor_pool)
            label="compose_core_and_open_region"
            trial=stage65_try_edit(label,[parents;donor["id"]],rejections) do
                compose_plasma_concepts(cfg,designs[donor["id"]])
            end
            if trial!==nothing
                push!(parents,donor["id"])
                push!(parent_indices,donor["index"])
                operation,child=label,trial
            end
        end
    end
    if isempty(operation)
        move=:explore
        trial=stage65_try_edit("explore",parents,rejections) do
            stage65_explore(cfg,rng;pulse_duration)
        end
        if trial===nothing
            coordinates=concept_coordinates(cfg)
            if isempty(coordinates)
                operation="no_compatible_edit"
            else
                coordinate=:field in coordinates ? :field : rand(rng,coordinates)
                operation="vary_$(coordinate)_after_proposal_rejection"
                child=step_concept_coordinate(cfg,coordinate,0.07+0.10rand(rng))
            end
        else
            operation,child=trial
        end
    end
    isempty(rejections) || (metadata["proposal_rejections"]=rejections)
    merge!(metadata,Dict("action"=>string(move),"operation"=>operation))
    metadata,child
end

function stage65_input_digest(config)
    input=FusionConceptStage01.hifi_physical_config(config)
    # Observations can change an assessment, even for an identical solve.
    haskey(config,"hifi_observations") && (input["hifi_observations"]=config["hifi_observations"])
    attachments=get(config,"mechanism_modules",[])
    if isempty(attachments)
        delete!(input,"mechanism_modules")
    else
        input["mechanism_modules"]=[Dict("id"=>entry["id"],
            "parameters"=>merge(Dict(k=>p.value for (k,p) in mechanism_registry()[entry["id"]].parameters),
                get(entry,"parameters",Dict()))) for entry in sort(attachments;by=e->e["id"])]
    end
    discovery_contract_digest(input)
end

# A campaign registry is scoped to one executable deployment. Claims hold
# scheduling ownership, never a reusable assessment or a feasibility verdict.
# This only invalidates numerical work across implementations. It does not
# decide physical applicability or rank designs.
const STAGE6_SOLVER_BUILD=FusionConceptStage01.concept_solver_build()

function stage65_reservation_key(config,task,models,attachments)
    discovery_contract_digest(Dict("proposal"=>stage65_input_digest(config),
        "task"=>FusionConceptStage01.concept_task_digest(task,config),
        "model_cards"=>models,"attachments"=>attachments,"solver"=>STAGE6_SOLVER_BUILD))
end

function stage65_claim_path(root,key)
    folder=mkpath(joinpath(root,first(key,2)))
    path=joinpath(folder,key*".toml")
    attempt=1
    while isfile(path*".retry")
        previous=TOML.parsefile(path)
        release=TOML.parsefile(path*".retry")
        previous["key"]==key && release["owner"]==previous["owner"] ||
            throw(ArgumentError("retry does not belong to the reserved proposal"))
        attempt+=1
        path=joinpath(folder,key*"-"*string(attempt)*".toml")
    end
    path
end

# Descriptor ownership survives a slow solve but ends even on a process kill.
# Use a stable inode across retries. The claim itself is an immutable receipt.
function stage65_try_lock(io)
    if Sys.iswindows()
        ccall(:_locking,Cint,(Cint,Cint,Clong),fd(io),2,1)==0 && return true
        Base.Libc.errno()==Base.Libc.EACCES || Base.systemerror("_locking",true)
    else
        ccall(:flock,Cint,(Cint,Cint),fd(io),2|4)==0 && return true
        Base.Libc.errno()==Base.Libc.EAGAIN || Base.systemerror("flock",true)
    end
    false
end

function stage65_reserve!(root,key,directory,id;leases=nothing)
    owner=relpath(joinpath(abspath(directory),id),abspath(root))
    path=stage65_claim_path(root,key)
    leases===nothing && return stage65_claim!(path,key,owner,false)
    # Cohort prefetch and subsequent publication visit the same pending
    # proposal twice. Keep its lock, but reject a different slot or pool.
    if haskey(leases,key)
        io=leases[key]
        lockfile=joinpath(dirname(path),key*".lock")
        isopen(io) && samefile(stat(io),stat(lockfile)) ||
            throw(ArgumentError("lost proposal lease"))
        # A closed or unlocked descriptor must not authorize publication.
        open(lockfile,"a") do probe
            stage65_try_lock(probe) && throw(ArgumentError("inactive proposal lease"))
        end
        claim=TOML.parsefile(path)
        claim["key"]==key && claim["leased"]===true && claim["owner"] isa String &&
            !isempty(claim["owner"]) || throw(ArgumentError("invalid leased proposal claim"))
        return claim["owner"]==owner ? nothing : claim["owner"]
    end
    io=open(joinpath(dirname(path),key*".lock"),"a")
    try
        stage65_try_lock(io) || return isfile(path) ? TOML.parsefile(path)["owner"] : "pending"
        path=stage65_claim_path(root,key)
        if isfile(path)
            old=TOML.parsefile(path)
            old["key"]==key || throw(ArgumentError("proposal reservation key mismatch"))
            if old["owner"]!=owner && get(old,"leased",false)
                # Crash between publication and release is still a publication.
                prior=normpath(joinpath(root,old["owner"]))
                receipt=joinpath(prior,"assessment.toml")
                if isfile(receipt)
                    row=stage65_verified_assessment(TOML.parsefile(receipt),
                        TOML.parsefile(joinpath(prior,"proposal.toml")),
                        TOML.parsefile(joinpath(dirname(prior),"mission.toml")))
                    stage65_timed_out(row) || return old["owner"]
                end
                FusionConceptStage01.write_model_toml(path*".retry",Dict("owner"=>old["owner"],
                    "successor"=>owner,"reason"=>isfile(receipt) ? "candidate_timeout" : "unpublished"))
                path=stage65_claim_path(root,key)
            end
        end
        prior=stage65_claim!(path,key,owner,true)
        prior===nothing && (leases[key]=io)
        prior
    finally
        haskey(leases,key) || close(io)
    end
end

function stage65_claim!(path,key,owner,leased)
    if !isfile(path)
        # Publish a complete claim atomically, even on a shared filesystem.
        mktemp(dirname(path)) do tmp,io
            TOML.print(io,Dict("owner"=>owner,"key"=>key,"leased"=>leased))
            close(io)
            try
                hardlink(tmp,path)
            catch err
                err isa Base.IOError && isfile(path) || rethrow()
            end
        end
    end
    claim=TOML.parsefile(path)
    claim["key"]==key || throw(ArgumentError("proposal reservation key mismatch"))
    # A paused owner may return long after the job's wall limit.
    claim["owner"]==owner ? nothing : claim["owner"]
end

stage65_timed_out(row)="candidate_timeout" in get(row,"hard_reasons",[]) ||
    any(s->get(s,"status","")=="candidate_timeout",get(row,"support",[]))

function stage65_finish_claim!(root,key,directory,id,row)
    # Only a published timeout ends ownership without a physical outcome.
    # Failed solves remain observations and still count against prior attempts.
    if !stage65_timed_out(row)
        get(row,"solver_build",nothing)==STAGE6_SOLVER_BUILD && stage65_reserve!(root,key,directory,id)
        return
    end
    path=stage65_claim_path(root,key)
    isfile(path) || return
    claim=TOML.parsefile(path)
    owner=relpath(joinpath(abspath(directory),id),abspath(root))
    claim["owner"]==owner && claim["key"]==key || return
    FusionConceptStage01.write_model_toml(path*".retry",Dict("owner"=>owner,"binding"=>row["assessment_binding"]))
end

function stage65_stale_installation(config)
    installed=get(get(config,"l5_verification",Dict()),"design_basis",Dict())
    get(installed,"schema","")=="axial_installed_engineering_v1" &&
        get(installed,"installation_sha256",nothing)!=FusionConceptStage01.axial_installation_digest(config)
end

function stage65_distinct_proposal(records,designs,seen_inputs,seed,index,generation;require_engineering_bounds,
        niches=plasma_niche_elites(records),pulse_duration=nothing,search_schedule="legacy",reservations=String[],
        engineering_duration_s=nothing,failure_feedback=true,reserve=nothing)
    rejections=Dict{String,Any}[]
    cooldowns=Dict{String,Any}[]
    for retry in 0:7
        proposal,config=stage65_proposal(records,designs,seed,index,generation;
            require_engineering_bounds,retry,niches,pulse_duration,search_schedule,reservations,engineering_duration_s,
            committed_inputs=seen_inputs,failure_feedback,cooldowns)
        append!(rejections,get(proposal,"proposal_rejections",[]))
        proposal["operation"]=="no_compatible_escape" && continue
        if stage65_stale_installation(config)
            push!(rejections,Dict("operation"=>proposal["operation"],"parents"=>copy(proposal["parents"]),
                "reason"=>"edit changes the installation geometry or operating loads; propose new engineering hardware"))
            continue
        end
        prior=get(seen_inputs,stage65_input_digest(config),nothing)
        if prior===nothing && reserve!==nothing
            prior=reserve(config)
        end
        if prior===nothing
            isempty(rejections) || (proposal["proposal_rejections"]=rejections)
            isempty(cooldowns) || (proposal["feedback_cooldown"]=cooldowns)
            return (proposal,config),rejections
        end
        push!(rejections,Dict("operation"=>proposal["operation"],"parents"=>copy(proposal["parents"]),
            "reason"=>"identical proposal input after removing lineage labels","duplicate_of"=>prior,"retry"=>retry))
    end
    append!(rejections,[merge(x,Dict("reason"=>"feedback cooldown")) for x in cooldowns])
    nothing,rejections
end

function stage65_card_reuse_proposal(records,designs,seen_inputs,generation,task,card_hashes;reserve=nothing)
    required=sort!(collect(keys(card_hashes)))
    rejections=Dict{String,Any}[]
    operation="continuous_log_coordinate_step"
    for parent in records
        all(in(get(parent,"active_model_cards",[])),required) &&
            any(s->s["status"]=="computed",get(parent,"support",[])) || continue
        id=parent["id"]
        cfg=designs[id]
        for coordinate in sort!(collect(concept_coordinates(cfg))),step in (-0.025,0.025)
            child=stage65_try_edit(operation,[id],rejections) do
                step_concept_coordinate(cfg,coordinate,step)
            end
            child===nothing && continue
            prior=get(seen_inputs,stage65_input_digest(child),nothing)
            if prior!==nothing
                push!(rejections,Dict("operation"=>operation,"parents"=>[id],"duplicate_of"=>prior,
                    "coordinate"=>string(coordinate),"log_step"=>step,"reason"=>"identical candidate input"))
                continue
            end
            failure=try
                prepared=plasma_concept(child,task)
                selected=plasma_model_card_usage(prepared.compilation,Dict())
                all(in(selected),required) ? nothing : "the assembled proposal does not select all requested process cards"
            catch err
                err isa Union{ArgumentError,SemanticAssemblyError,DomainError,DimensionMismatch} || rethrow()
                sprint(showerror,err)
            end
            if failure!==nothing
                push!(rejections,Dict("operation"=>operation,"parents"=>[id],"coordinate"=>string(coordinate),
                    "log_step"=>step,"reason"=>failure))
                continue
            end
            if reserve!==nothing
                owner=reserve(child)
                if owner!==nothing
                    push!(rejections,Dict("operation"=>operation,"parents"=>[id],"duplicate_of"=>owner,
                        "reason"=>"reserved by another pool"))
                    continue
                end
            end
            proposal=Dict{String,Any}("generation"=>generation,"parents"=>[id],"parent_indices"=>[parent["index"]],
                "parent_pool"=>"model_card_reuse","action"=>"climb","operation"=>operation,
                "coordinate"=>string(coordinate),"log_step"=>step,"change"=>"non_structural",
                "reuse_process_cards"=>card_hashes)
            isempty(rejections) || (proposal["proposal_rejections"]=rejections)
            return (proposal,child),rejections
        end
    end
    nothing,rejections
end

const STAGE6_CANDIDATE_ERRORS=Union{ArgumentError,SemanticAssemblyError,DomainError,DimensionMismatch,
    ConceptDeadlineExceeded,ConceptStepBudgetExceeded}

function stage65_failure(err,phase)
    failure=classify_concept_error(err)
    row=Dict{String,Any}("bucket"=>"hard_reject","hard_reasons"=>[failure.status],
        "reason"=>failure.reason,"candidate_failure"=>Dict("phase"=>phase,
            "exception"=>string(nameof(typeof(err))),"message"=>failure.reason),
        "model_scope_net_gain"=>false,"full_physics_verified_net_gain"=>false,"verified_net_gain"=>false)
    err isa SemanticAssemblyError && (row["candidate_failure"]["error_code"]=err.code)
    if err isa SemanticAssemblyError && err.code in ("missing_closure","closure_domain_uncovered") &&
            haskey(err.details,"category")
        row["process_model_gaps"]=Dict(err.details["category"]=>Dict("missing_physics"=>err.message,
            "required_validation"=>"Independent reference output and executable applicability for the typed binding"))
    end
    row
end

function stage65_publish_assessment(path,row,request,mission)
    binding=discovery_assessment_binding(request,mission)
    row["assessment_binding"]=binding
    try
        write_stage6_toml(path,row)
        row
    catch err
        err isa STAGE6_CANDIDATE_ERRORS || rethrow()
        rejection=merge(request["proposal"],stage65_failure(err,"serialize"),Dict("assessment_binding"=>binding))
        write_stage6_toml(path,rejection)
        rejection
    end
end

# A worker always rebuilds its own graph, assessment and lineage.
function stage65_seed_lock(f,path,remaining;on_wait=nothing)
    open(path,"a") do io
        while remaining()>0
            stage65_try_lock(io) && return f()
            if on_wait!==nothing
                on_wait()
                on_wait=nothing
            end
            sleep(0.1)
        end
        nothing
    end
end

function stage65_seed_trial(calculate,registry,key,remaining,owner,limit;on_wait=nothing,on_saved=nothing)
    folder=mkpath(joinpath(registry,"seeds",first(key,2)))
    path=joinpath(folder,key*".toml")
    stage65_seed_lock(path*".lock",remaining;on_wait) do
        snapshot=isfile(path) ? TOML.parsefile(path) : Dict{String,Any}("key"=>key)
        snapshot["key"]==key || throw(ArgumentError("solve reservation key mismatch"))
        source=get(snapshot,"source",nothing)
        attempts=get!(snapshot,"attempts",Any[])
        prior=0.
        if !isempty(attempts)
            last_run=last(attempts)
            if last_run["status"]=="running"
                # No terminal timestamp after process loss. Charge through
                # reacquisition (including possible idle time), capped at grant.
                elapsed=time()-last_run["started_s"]
                elapsed>=0 || throw(ArgumentError("worker clock moved backwards"))
                last_run["charged_s"]=min(elapsed,last_run["grant_s"])
                last_run["status"]="interrupted"
                FusionConceptStage01.write_model_toml(path,snapshot)
            end
            if last_run["status"]=="interrupted"
                prior=last_run["prior_s"]+last_run["charged_s"]
                limit=min(limit,last_run["limit_s"])
            end
        end
        grant=min(remaining(),limit-prior)
        grant>0 || return nothing
        attempt=Dict{String,Any}("owner"=>owner,"pid"=>getpid(),"started_s"=>time(),
            "limit_s"=>limit,"prior_s"=>prior,"grant_s"=>grant,"status"=>"running")
        push!(attempts,attempt)
        FusionConceptStage01.write_model_toml(path,snapshot)
        seconds=min(remaining(),grant-(time()-attempt["started_s"]))
        seconds>0 || return nothing
        result=calculate(source,seconds)
        row=result.row
        reused=haskey(row,"reused_support_binding")
        if !reused && haskey(row,"review_binding") &&
                result.structure!==nothing && get(row["effective_evidence"],"active_dependencies_known",false)
            snapshot["source"]=merge(row,Dict("fingerprint"=>result.structure.fingerprint))
        end
        attempt["charged_s"]=time()-attempt["started_s"]
        attempt["status"]=reused ? "review" : haskey(row,"review_binding") ? "solved" : "incomplete"
        attempt["outcome"]=get(row,"hard_reasons",String[])
        reused && (attempt["source_binding"]=row["reused_support_binding"])
        haskey(row,"review_binding") && (attempt["binding"]=row["review_binding"])
        FusionConceptStage01.write_model_toml(path,snapshot)
        on_saved===nothing || on_saved(attempt["status"])
        result
    end
end

function stage65_review_binding(row)
    fields=("support","support_plan","support_constraints","review_reports","effective_evidence")
    discovery_contract_digest(Dict("solver"=>STAGE6_SOLVER_BUILD,
        "inputs"=>Dict(k=>row[k] for k in fields)))
end

function stage65_review_supports(original,config,concept,structure,task)
    F=FusionConceptStage01
    original===nothing && return nothing
    evidence=get(original,"effective_evidence",Dict())
    get(original,"solver_build",nothing)==STAGE6_SOLVER_BUILD &&
        get(evidence,"active_dependencies_known",false)===true &&
        get(evidence,"evaluated_model_library",nothing)==model_library_fingerprint() &&
        get(evidence,"physical_input",nothing)==F.hifi_physical_digest(config) &&
        get(evidence,"task",nothing)==F.concept_task_digest(task,config) &&
        get(original,"fingerprint",nothing)==structure.fingerprint &&
        F.concept_dependency_support_complete(original;task,config,compilation=concept.compilation,require_bound=true) || return nothing
    active=plasma_model_card_usage(concept.compilation,original)
    loaded=loaded_model_cards()
    all(id->haskey(loaded,id),active) &&
        Dict(id=>loaded[id] for id in active)==get(evidence,"active_dependencies",nothing) || return nothing
    haskey(original,"review_binding") || return nothing
    F.concept_review_support.(original["support"],original["review_reports"],original["support_constraints"])
end

function stage6_library_trial(config,task,attachments;time_limit_s=Inf,kwargs...)
    started=time_ns()
    attached=FusionConceptStage01.apply_hifi_attachments(config,attachments;task)
    result=stage65_calculation(attached.config,task;kwargs...,
        time_limit_s=time_limit_s-(time_ns()-started)/1e9,
        authenticated_hifi_review=attached.authenticated_hifi_review)
    isempty(attached.applied) || (result.row["hifi_attachments"]=attached.applied)
    active=get(result.row,"active_model_cards",String[])
    loaded=loaded_model_cards()
    bound=Dict(id=>loaded[id] for id in active if haskey(loaded,id))
    # Assembly can reject before the evaluator has emitted its task or card usage.
    # Keep the requested task reproducible without claiming a completed binding.
    get!(result.row,"task") do
        collect(string.(FusionConceptStage01.concept_task_key(task,config)))
    end
    result.row["effective_evidence"]=Dict("evaluated_model_library"=>model_library_fingerprint(),
        "physical_input"=>FusionConceptStage01.hifi_physical_digest(attached.config),
        "active_dependencies"=>bound,
        "active_dependencies_known"=>!haskey(result.row,"candidate_failure") && length(bound)==length(active) &&
            FusionConceptStage01.concept_dependency_support_complete(result.row),
        "duration_s"=>task.duration_s,"step_s"=>task.step_s,"input"=>discovery_contract_digest(config),
        "task"=>FusionConceptStage01.concept_task_digest(task,config),
        "effective_input"=>discovery_contract_digest(attached.config),
        "attachments"=>Dict(a.id=>a.digest for a in attachments if a.id in attached.applied))
    result.row["solver_build"]=STAGE6_SOLVER_BUILD
    if haskey(result.row,"compiled_support_sha256")
        result.row["support_binding"]=FusionConceptStage01.concept_support_binding(result.row)
    end
    if haskey(result.row,"review_reports")
        result.row["review_binding"]=stage65_review_binding(result.row)
    end
    result
end

function stage65_calculation(config,task;time_limit_s=Inf,jacobian_workers=1,request_signatures=false,replay_source=nothing,
        authenticated_hifi_review=nothing,review_source=nothing)
    started=time_ns()
    phase="assembly"
    FusionConceptStage01.concept_execution_event("trial",config,task)
    try
        concept=plasma_concept(config,task;authenticated_hifi_review)
        phase="structure"
        structure=plasma_structure(concept)
        phase="evaluation"
        supports=request_signatures ? stage65_review_supports(review_source,config,concept,structure,task) : nothing
        remaining=time_limit_s-(time_ns()-started)/1e9
        row=if supports===nothing
            assess_plasma_concept(concept,task;time_limit_s=remaining,jacobian_workers,
                record_starts=request_signatures,replay_source)
        else
            FusionConceptStage01.concept_execution_event("review",config,task)
            reviewed=FusionConceptStage01.evaluate_plasma_concept(concept,task;novelty=0.,time_limit_s=remaining,
                jacobian_workers,record_starts=true,review_supports=supports)
            reviewed["reused_support_binding"]=review_source["review_binding"]
            reviewed
        end
        row["l5_orbit_geometry_sha256"]=FusionConceptStage01.discovery_contract_digest(config["geometry"])
        support=get(row,"support",[])
        if haskey(config,"l5_verification") && !isempty(support) && first(support)["status"]=="computed"
            row["declared_l5_hardware"]=true
        end
        phase="card_usage"
        isempty(loaded_model_cards()) || (row["active_model_cards"]=plasma_model_card_usage(concept.compilation,row))
        if get(get(row,"joint_support_evidence",Dict()),"all_computed",false)
            # Live solves precede the library receipt. Check actual positions here,
            # then bind the installed solver and effective inputs in stage6_library_trial.
            haskey(row,"sampled_process_errors") &&
                FusionConceptStage01.concept_dependency_support_complete(row;task,config=concept.config,
                    compilation=concept.compilation) ||
                throw(ArgumentError("actual solves differ from the compiled support plan"))
            row["compiled_support_sha256"]=FusionConceptStage01.concept_compiled_support(concept.compilation)
        end
        if request_signatures
            try
                row["model_contract_snapshot"]=FusionConceptStage01.model_contract_snapshot(
                    concept.data["semantic"],concept.compilation)
            catch err
                err isa STAGE6_CANDIDATE_ERRORS || rethrow()
                row["model_contract_snapshot_error"]=sprint(showerror,err)
            end
        end
        FusionConceptStage01.concept_execution_event("result",config,task;status=row["bucket"])
        (;row,structure)
    catch err
        err isa STAGE6_CANDIDATE_ERRORS || rethrow()
        row=stage65_failure(err,phase)
        FusionConceptStage01.concept_execution_event("failure",config,task;status=phase)
        if request_signatures && phase=="assembly" && err isa Union{SemanticAssemblyError,ArgumentError,DomainError,DimensionMismatch}
            try
                row["model_contract_failure_snapshot"]=FusionConceptStage01.failed_model_contract_snapshot(config,task)
            catch diagnostic
                diagnostic isa STAGE6_CANDIDATE_ERRORS || rethrow()
                row["model_contract_snapshot_error"]=sprint(showerror,diagnostic)
            end
        end
        (;row,structure=nothing)
    end
end

function stage65_record(calculation,proposal,records;resolve_parent=nothing,ablation_inputs=nothing)
    try
        stage65_lineage_record(calculation,proposal,records;resolve_parent,ablation_inputs)
    catch err
        err isa STAGE6_CANDIDATE_ERRORS || rethrow()
        merge(proposal,stage65_failure(err,"lineage"))
    end
end

function stage65_lineage_record(calculation,proposal,records;resolve_parent,ablation_inputs)
    (;row,structure)=calculation
    structure===nothing && return merge(proposal,row)
    historical=[r["features"] for r in records if haskey(r,"features")]
    novelty=proposal["generation"]==0 ? 0.0 :
        minimum((concept_novelty_distance(s,structure.counts) for s in historical);init=1.0)
    parents=[get(r,"structure_schema","")!="physical_graph_v3" && resolve_parent!==nothing ? resolve_parent(r["id"]) :
        (counts=r["features"],fingerprint=r["fingerprint"])
        for r in records[proposal["parent_indices"]] if haskey(r,"features")]
    lineage=concept_lineage(structure,parents)
    lineage["parent_comparisons"]=[Dict("id"=>p["id"],"bucket"=>p["bucket"],
        "comparison"=>compare_plasma_concepts(row,p),"hard_reasons"=>get(p,"hard_reasons",String[]))
        for p in records[proposal["parent_indices"]] if haskey(p,"task") && haskey(row,"task")]
    if haskey(proposal,"ablation_module")
        original=records[only(proposal["parent_indices"])]
        inputs=ablation_inputs===nothing ? nothing : ablation_inputs()
        result=stage65_ablation_comparison(original,row;mechanism=proposal["ablation_module"],inputs)
        lineage["full_vs_control"]=result
        lineage["ablation_comparison"]=result=="not_comparable" ? result : compare_plasma_concepts(row,original)
    end
    if get(proposal,"structural_edit","")=="switch_open_end_closure" && get(proposal,"operation","")=="escape_necessary_condition"
        length(parents)==1 && lineage["change"]=="structure_edit" ||
            throw(ArgumentError("escape closure switch lacks an observed graph change"))
    elseif haskey(proposal,"coordinate") || haskey(proposal,"coordinate_steps")
        lineage["change"]=="non_structural" ||
            throw(ArgumentError("continuous coordinate changed the executable structure"))
    end
    merge(row,Dict("novelty"=>novelty),proposal,lineage,Dict("fingerprint"=>structure.fingerprint,"features"=>structure.counts,
        "winding_fingerprint"=>structure.winding_fingerprint,"structure_schema"=>"physical_graph_v3",
        "niche_key"=>structure.niche,
        "topology"=>collect(string.(structure.topology)),"closed_shells"=>structure.partition.closed_shells,
        "open_shells"=>structure.partition.open_shells,"coil_family"=>structure.coil_family,
        "new_structure"=>!any(r->get(r,"fingerprint","")==structure.fingerprint,records)))
end

# Size new engineering missions before any arm starts. Include every
# support regime through full mixed corners and a second pass for retries.
# Explicit tasks and checkpoints retain their exact cap.
function discovery_family_task(;factor_limit=5,settings...)
    task=ConceptTask(;require_engineering_bounds=true,joint_support_samples=4,settings...)
    haskey(settings,:max_step_attempts) && return task
    samples=task.joint_support_samples
    factor_limit>=0 || throw(ArgumentError("negative error-axis limit"))
    points=maximum(0:factor_limit) do n
        factors=Dict(string(j)=>(-1.,1.) for j in 1:n)
        plan=FusionConceptStage01.joint_concept_support_plan(task.radial_support,factors;samples)
        length(plan)+(n>3 && (samples==0 || n>5) ? 4 : 0)
    end
    fields=(;(k=>getproperty(task,k) for k in fieldnames(ConceptTask))...)
    ConceptTask(;fields...,max_step_attempts=2points*ceil(Int,task.duration_s/task.step_s))
end

function stage65_mission(task,budget,generations,seed)
    Dict("schema"=>"stage66_discovery","budget"=>budget,"generations"=>generations,"seed"=>seed,
        "boundary"=>task.boundary,"duration_s"=>task.duration_s,"step_s"=>task.step_s,
        "max_step_attempts"=>task.max_step_attempts,"max_iterations"=>task.max_iterations,
        "radial_support"=>collect(task.radial_support),"joint_support_samples"=>task.joint_support_samples,
        "target_rating_W_m2"=>task.target_rating_W_m2,
        "meter_relative_error"=>task.meter_relative_error,"require_engineering_bounds"=>task.require_engineering_bounds)
end

function stage6_budget_segments(mission)
    get(mission,"budget_segments",[Dict("budget"=>mission["budget"],"generations"=>mission["generations"])])
end

function stage6_generation(mission,index,seed_count)
    previous_budget,previous_generation=seed_count,0
    for segment in stage6_budget_segments(mission)
        budget,generations=segment["budget"],segment["generations"]
        if index<=budget
            added=generations-previous_generation
            return added==0 ? previous_generation :
                previous_generation+1+fld((index-previous_budget-1)*added,budget-previous_budget)
        end
        previous_budget,previous_generation=budget,generations
    end
    throw(ArgumentError("candidate exceeds discovery budget"))
end

function discovery_trial_priority(config)
    haskey(config,"radial_dynamics") && return 0
    g=get(config,"geometry",Dict())
    get(g,"metric","")=="toroidal" && haskey(g,"toroidal_equilibrium") &&
        iszero(get(g,"plasma_current_A",0)) ? 1 : 2
end

function dispatch_discovery_cohort!(prepare,pending,jobs,workers)
    slots=Base.Semaphore(workers)
    ready=Base.Event()
    notify(ready)
    for (index,config) in sort!(jobs;by=p->(discovery_trial_priority(last(p)),first(p)))
        let predecessor=ready, admitted=Base.Event(), run_trial=prepare(config)
            ready=admitted
            pending[index]=Threads.@spawn begin
                wait(predecessor)
                Base.acquire(slots) do
                    notify(admitted)
                    run_trial()
                end
            end
        end
    end
end

function run_stage6_discovery(directory;resume=false,task=nothing,budget=nothing,generations=nothing,seed=nothing,
        stop_after=nothing,segment_limit=nothing,seeds=nothing,model_library=nothing,
        wall_clock_limit=Inf,candidate_timeout=Inf,seed_workers::Int=1,proposal_width=nothing,
        candidate_workers::Int=Threads.nthreads(),reuse_process_cards=nothing,search_schedule=nothing,
        failure_feedback=nothing,proposal_registry=nothing)
    0<wall_clock_limit && 0<candidate_timeout || throw(ArgumentError("time limits must be positive"))
    segment_limit===nothing || segment_limit>0 || throw(ArgumentError("segment limit must be positive"))
    1<=seed_workers<=Threads.nthreads() || throw(ArgumentError("seed workers exceed available Julia threads"))
    1<=candidate_workers<=Threads.nthreads() || throw(ArgumentError("candidate workers exceed available Julia threads"))
    started=time_ns()
    mkpath(directory)
    manifest=joinpath(directory,"mission.toml")
    mission=resume ? TOML.parsefile(manifest) : nothing
    width=something(proposal_width,resume ? get(mission,"proposal_width",1) : 1)
    width isa Int && 1<=width<=12 || throw(ArgumentError("proposal width must be an integer from 1 to 12"))
    model_library===nothing || load_model_library!(model_library)
    models=loaded_model_cards()
    fingerprint=model_library_fingerprint(models)
    attachments=model_library===nothing ? [] : FusionConceptStage01.load_hifi_attachments(model_library)
    attachment_index=Dict{String,String}(a.id=>a.digest for a in attachments)
    if resume
        get(mission,"model_library_fingerprint",model_library_fingerprint(Dict()))==fingerprint &&
            get(mission,"model_library_cards",Dict())==models &&
            get(mission,"hifi_attachment_index",Dict())==attachment_index ||
            throw(ArgumentError("checkpoint model library changed; run targeted reevaluation or start a new discovery round"))
    end
    task=something(task,resume ? discovery_concept_task(mission) : discovery_family_task())
    search_schedule=something(search_schedule,resume ? get(mission,"search_schedule","legacy") :
        task.require_engineering_bounds && width==1 ? "stage105" : task.require_engineering_bounds ? "adaptive" : "legacy")
    search_schedule in ("stage105","adaptive","legacy") || throw(ArgumentError("unknown search schedule"))
    if seeds===nothing
        seeds=if resume
            mission["seeds"]
        elseif search_schedule=="stage105"
            stage105_seed_profile("heterogeneous")
        elseif search_schedule=="adaptive"
            stage10c_seed_profile("steady")
        else
            task.require_engineering_bounds ? stage76_burn_seeds() : stage65_burn_seeds()
        end
    end
    seeds=collect(seeds)
    pulse_preparations=Set(c["preparation"] for seed_config in seeds
        for c in (get(FusionConceptStage01.concept_engineering_contract(seed_config),"radial_cycle",Dict()),)
        if get(c,"cycles",0)==2 && get(c,"step_method","")=="implicit_trapezoid")
    pulse_duration=length(pulse_preparations)==2 ? task.duration_s : nothing
    budget=something(budget,resume ? mission["budget"] : 48)
    generations=something(generations,resume ? mission["generations"] : 6)
    seed=something(seed,resume ? mission["seed"] : 20261123)
    expected=merge(stage65_mission(task,budget,generations,seed),Dict("seeds"=>seeds,
        "model_library_fingerprint"=>fingerprint,"model_library_cards"=>models,
        "seed_engineering_contracts"=>FusionConceptStage01.concept_engineering_contract.(seeds)))
    isempty(attachment_index) || (expected["hifi_attachment_index"]=attachment_index)
    search_schedule!="legacy" && (expected["search_schedule"]=search_schedule)
    failure_feedback=something(failure_feedback,resume ? get(mission,"failure_feedback",true) : true)
    failure_feedback || (expected["failure_feedback"]=false)
    if proposal_registry!==nothing && !failure_feedback
        proposal_registry=joinpath(proposal_registry,"control")
    end
    reuse_policy=resume ? get(mission,"reuse_process_cards",nothing) : nothing
    add_reuse_policy=reuse_process_cards!==nothing && reuse_policy===nothing
    if reuse_process_cards!==nothing
        resume && haskey(mission,"base_checkpoint") || throw(ArgumentError("card reuse requires a reevaluated checkpoint"))
        ids=sort!(unique(String.(collect(reuse_process_cards))))
        !isempty(ids) && all(in(keys(models)),ids) || throw(ArgumentError("card reuse requires mounted model cards"))
        card_hashes=Dict(id=>models[id] for id in ids)
        if add_reuse_policy
            next=1+length(TOML.parsefile(joinpath(directory,"summary.toml"))["candidate_lineage"])
            next<=budget || throw(ArgumentError("card reuse requires a new candidate slot"))
            next_id="candidate-"*lpad(next,3,'0')
            isfile(discovery_checkpoint_file(directory,next_id,"proposal.toml")) &&
                throw(ArgumentError("card reuse requires an unallocated candidate slot"))
            reuse_policy=Dict("candidate_index"=>next,"cards"=>card_hashes)
        elseif reuse_policy["cards"]!=card_hashes
            throw(ArgumentError("checkpoint card reuse request changed"))
        end
    end
    if reuse_policy!==nothing
        hashes=reuse_policy["cards"]
        !isempty(hashes) && all(pair->get(models,first(pair),nothing)==last(pair),hashes) &&
            1<=reuse_policy["candidate_index"]<=budget || throw(ArgumentError("checkpoint card reuse policy is invalid"))
        expected["reuse_process_cards"]=reuse_policy
    end
    width>1 && (expected["proposal_width"]=width)
    any(FusionConceptStage01.uses_cycle_budget,seeds) && (expected["max_pulse_step_attempts"]=task.max_pulse_step_attempts)
    0<generations<=budget-length(seeds) && seed>=0 || throw(ArgumentError("budget must hold seeds and all generations"))
    if resume
        for key in ("base_checkpoint","base_checkpoint_files","budget_segments")
            haskey(mission,key) && (expected[key]=mission[key])
        end
        legacy=!haskey(mission,"model_library_fingerprint")
        compare=legacy ? merge(mission,Dict("model_library_fingerprint"=>fingerprint,"model_library_cards"=>models)) : mission
        add_reuse_policy && (compare=merge(compare,Dict("reuse_process_cards"=>reuse_policy)))
        if !haskey(compare,"require_engineering_bounds")
            compare=merge(compare,Dict("require_engineering_bounds"=>false))
        end
        old_budget,old_generations=mission["budget"],mission["generations"]
        budget>=old_budget && 0<=generations-old_generations<=budget-old_budget ||
            throw(ArgumentError("capacity and generations may only increase; new generations need new candidate slots"))
        merge(compare,Dict("budget"=>budget,"generations"=>generations))==expected ||
            throw(ArgumentError("checkpoint physical mission differs from requested search"))
        expanded=budget>old_budget
        if expanded
            expected["budget_segments"]=[stage6_budget_segments(mission);
                Dict("budget"=>budget,"generations"=>generations)]
        end
        mission=expected
        (legacy || expanded || add_reuse_policy) && write_stage6_toml(manifest,mission)
    else
        isfile(manifest) && throw(ArgumentError("existing discovery directory requires --resume"))
        mission=expected
        write_stage6_toml(manifest,mission)
    end
    records=Dict{String,Any}[]
    niches=Dict{String,Vector{Dict{String,Any}}}()
    designs=Dict{String,Any}()
    parent_structures=Dict{String,Any}()
    resolve_parent(id)=get!(parent_structures,id) do
        plasma_structure(plasma_concept(designs[id],task))
    end
    seen_inputs=Dict{String,String}()
    unfilled_slot=nothing
    dispatched=0
    pending=Dict{Int,Task}()
    dispatched_requests=Dict{Int,String}()
    leases=Dict{String,IOStream}()
    context=current_registry_context()
    last_slot=min(budget,something(stop_after,budget))
    remaining_seconds()=wall_clock_limit-(time_ns()-started)/1e9
    candidate_id(index)="candidate-"*lpad(index,3,'0')
    steady_workers(workers)=min(4,Threads.nthreads()÷workers)
    geometry_cache=active_shell_geometry_cache()
    calculate(config,workers,is_seed)=with_shell_geometry_cache(;cache=geometry_cache) do
        trial(source,seconds)=stage6_library_trial(config,task,attachments;time_limit_s=seconds,
            jacobian_workers=steady_workers(workers),request_signatures=search_schedule=="stage105",review_source=source)
        if proposal_registry!==nothing && search_schedule=="stage105"
            effective=FusionConceptStage01.apply_hifi_attachments(config,attachments;task).config
            key=stage65_reservation_key(FusionConceptStage01.hifi_physical_config(effective),task,models,Dict())
            label=is_seed ? "seed" : "proposal"
            owner=relpath(joinpath(abspath(directory),config["case"]["id"]),abspath(proposal_registry))
            FusionConceptStage01.concept_execution_event(label*"_request",config,task)
            stage65_seed_trial(trial,proposal_registry,key,remaining_seconds,owner,candidate_timeout;
                on_wait=()->FusionConceptStage01.concept_execution_event(label*"_blocked",config,task),
                on_saved=status->FusionConceptStage01.concept_execution_event("trial_saved",config,task;status))
        else
            trial(nothing,min(candidate_timeout,remaining_seconds()))
        end
    end
    function root_request(index,id)
        proposal=Dict{String,Any}("operation"=>"seed","generation"=>0,"action"=>"seed",
            "parents"=>String[],"parent_indices"=>Int[],"parent_pool"=>"root","id"=>id,"index"=>index)
        config=deepcopy(seeds[index])
        config["case"]["id"]=id
        Dict("proposal"=>proposal,"concept"=>config)
    end
    function reserve_candidate(config,id)
        key=stage65_reservation_key(config,task,models,attachment_index)
        stage65_reserve!(proposal_registry,key,directory,id;leases)
    end
    function proposal_request(index,generation,prefix,prefix_niches,used)
        id=candidate_id(index)
        focused=reuse_policy!==nothing && index==reuse_policy["candidate_index"]
        input_path=discovery_checkpoint_file(directory,id,"proposal.toml")
        if isfile(input_path)
            request=TOML.parsefile(input_path)
            if index>length(seeds)
                # Preserve historical receipts. Pending legacy proposals must
                # still satisfy today's installation and duplicate checks.
                completed=isfile(discovery_checkpoint_file(directory,id,"assessment.toml"))
                if !completed && stage65_stale_installation(request["concept"])
                    throw(ArgumentError("pending proposal installation differs for "*id))
                end
                if !completed && haskey(used,stage65_input_digest(request["concept"]))
                    return nothing,[Dict("operation"=>request["proposal"]["operation"],
                        "parents"=>request["proposal"]["parents"],"reason"=>"duplicate pending checkpoint input",
                        "duplicate_of"=>used[stage65_input_digest(request["concept"])])]
                end
                if !completed && proposal_registry!==nothing
                    prior=reserve_candidate(request["concept"],id)
                    prior===nothing || return nothing,[Dict("operation"=>request["proposal"]["operation"],
                        "parents"=>request["proposal"]["parents"],"reason"=>"reserved by another pool","duplicate_of"=>prior)]
                end
            end
        elseif index<=length(seeds)
            request=root_request(index,id)
        else
            generated,rejections=if focused
                stage65_card_reuse_proposal(prefix,designs,used,generation,task,reuse_policy["cards"];
                    reserve=proposal_registry===nothing ? nothing : c->reserve_candidate(c,id))
            else
                # Sibling outcomes never influence the current cohort. Its
                # already committed reservations do count against family quotas.
                reservations=Dict{String,Any}[]
                if search_schedule=="stage105"
                    for j in (length(prefix)+1):(index-1)
                        path=discovery_checkpoint_file(directory,candidate_id(j),"proposal.toml")
                        earlier=TOML.parsefile(path)["proposal"]
                        push!(reservations,earlier)
                    end
                end
                stage65_distinct_proposal(prefix,designs,used,seed,index,generation;
                    require_engineering_bounds=task.require_engineering_bounds,niches=prefix_niches,
                    pulse_duration,search_schedule,reservations,engineering_duration_s=task.duration_s,
                    failure_feedback,reserve=proposal_registry===nothing ? nothing : c->reserve_candidate(c,id))
            end
            generated===nothing && return nothing,rejections
            proposal,config=generated
            merge!(proposal,Dict("id"=>id,"index"=>index))
            config["case"]["id"]=id
            request=Dict("proposal"=>proposal,"concept"=>config)
        end
        proposal=request["proposal"]
        if focused
            get(proposal,"reuse_process_cards",nothing)==reuse_policy["cards"] &&
                get(proposal,"parent_pool","")=="model_card_reuse" ||
                throw(ArgumentError("checkpoint card reuse proposal differs for "*id))
        end
        proposal["id"]==id && proposal["index"]==index &&
            all(i->1<=i<=length(prefix),proposal["parent_indices"]) &&
            proposal["parents"]==[prefix[i]["id"] for i in proposal["parent_indices"]] ||
            throw(ArgumentError("checkpoint lineage differs for "*id))
        if !isfile(input_path)
            path=mkpath(joinpath(directory,id))
            write_stage6_toml(joinpath(path,"proposal.toml"),request)
        end
        request,nothing
    end
    cohort_start=1
    prefix_niches=niches
    previous_generation=-1
    try
        for index in 1:last_slot
            id=candidate_id(index)
            path=joinpath(directory,id)
            receipt=discovery_checkpoint_file(directory,id,"assessment.toml")
            if !isfile(receipt) && !haskey(pending,index) &&
                    (dispatched>=something(segment_limit,budget) || remaining_seconds()<=0)
                break
            end
            generation=index<=length(seeds) ? 0 : stage6_generation(mission,index,length(seeds))
            if generation==0 || generation!=previous_generation || index-cohort_start==width
                cohort_start=index
                prefix_niches=width==1 || generation==0 ? niches : Dict(k=>copy(pool) for (k,pool) in niches)
            end
            previous_generation=generation
            prefix=view(records,1:cohort_start-1)
            request,rejections=proposal_request(index,generation,prefix,prefix_niches,seen_inputs)
            if request===nothing
                pending_input=isfile(discovery_checkpoint_file(directory,id,"proposal.toml"))
                reason=pending_input ? "pending proposal already reserved" : "no distinct candidate input in eight draws"
                unfilled_slot=Dict("id"=>id,"reason"=>reason,"proposal_rejections"=>rejections)
                break
            end
            proposal,config=request["proposal"],request["concept"]
            designs[id]=config
            if isfile(receipt)
                row=stage65_verified_assessment(TOML.parsefile(receipt),request,mission)
            else
                println(id," ",proposal["operation"]," generation ",proposal["generation"])
                flush(stdout)
                workers=generation==0 ? seed_workers : candidate_workers
                if isempty(pending) && workers>1 && (generation==0 || width>1)
                    last_peer=generation==0 ? length(seeds) : cohort_start+width-1
                    finish=min(last_slot,last_peer,index+something(segment_limit,budget)-dispatched-1)
                    reserved=copy(seen_inputs)
                    get!(reserved,stage65_input_digest(config),id)
                    jobs=[index=>config]
                    dispatched_requests[index]=discovery_contract_digest(request)
                    for j in index+1:finish
                        generation==0 || stage6_generation(mission,j,length(seeds))==generation || break
                        remaining_seconds()>0 || break
                        future_id=candidate_id(j)
                        isfile(discovery_checkpoint_file(directory,future_id,"assessment.toml")) && break
                        future,_=proposal_request(j,generation,prefix,prefix_niches,reserved)
                        future===nothing && break
                        job=future["concept"]
                        get!(reserved,stage65_input_digest(job),future_id)
                        dispatched_requests[j]=discovery_contract_digest(future)
                        push!(jobs,j=>job)
                    end
                    dispatch_discovery_cohort!(pending,jobs,workers) do job
                        isolated=copy(context)
                        ()->with_registry_context(isolated) do
                            remaining_seconds()>0 ? calculate(job,workers,generation==0) : nothing
                        end
                    end
                end
                calculation=if haskey(pending,index)
                    pop!(dispatched_requests,index)==discovery_contract_digest(request) ||
                        throw(ArgumentError("prefetched proposal differs for "*id))
                    fetch(pop!(pending,index))
                else
                    calculate(config,workers,generation==0)
                end
                calculation===nothing && break
                mkpath(path)
                row=stage65_publish_assessment(joinpath(path,"assessment.toml"),
                    stage65_record(calculation,proposal,records;resolve_parent,
                        ablation_inputs=()->(designs[only(proposal["parents"])],config)),request,mission)
                dispatched+=1
                println("  ",row["bucket"]," ",get(row,"hard_reasons",[]))
                flush(stdout)
            end
            if proposal_registry!==nothing && generation>0
                key=stage65_reservation_key(config,task,models,attachment_index)
                stage65_finish_claim!(proposal_registry,key,directory,id,row)
                haskey(leases,key) && close(pop!(leases,key))
            end
            push!(records,row)
            update_niche_elites!(niches,row)
            get!(seen_inputs,stage65_input_digest(config),id)
        end
    finally
        # Drain only unpublished tasks. Retaining every finished task until
        # the end of a segment would also retain all of its solver results.
        try
            @sync for job in values(pending)
                @async wait(job)
            end
        finally
            foreach(close,values(leases))
        end
    end
    summary=stage6_summary(records,filter(p->first(p) ∉ ("seeds","base_checkpoint_files"),mission))
    unfilled_slot===nothing || (summary["unfilled_slot"]=unfilled_slot)
    write_stage6_toml(joinpath(directory,"summary.toml"),summary)
    println("Frontier A ",length(summary["frontier_A"])," | B ",length(summary["frontier_B"]),
        " | original structures ",summary["unique_original_archived_structures"])
    println("Discovery acceptance ",all(values(summary["discovery_acceptance"])) ? "PASS" : "INCOMPLETE")
    println("Report ",joinpath(directory,"summary.toml"))
    summary
end

if abspath(PROGRAM_FILE)==@__FILE__
    options=Dict{String,String}()
    iseven(length(ARGS)) || throw(ArgumentError("discovery options require flag/value pairs"))
    for index in 1:2:length(ARGS)
        key=ARGS[index]
        key in ("--budget","--generations","--seed","--resume","--run-dir","--model-library","--stop-after",
            "--wall-clock-limit","--candidate-timeout","--seeds","--seed-profile","--seed-workers","--proposal-width",
            "--candidate-workers","--search-schedule") && !haskey(options,key) ||
            throw(ArgumentError("unknown or duplicate option "*key))
        options[key]=ARGS[index+1]
    end
    resume=haskey(options,"--resume")
    resume && haskey(options,"--run-dir") && throw(ArgumentError("--resume and --run-dir are mutually exclusive"))
    directory=resume ? abspath(options["--resume"]) :
        haskey(options,"--run-dir") ? abspath(options["--run-dir"]) :
        mktempdir(mkpath(joinpath(STAGE6_ROOT,"runs"));prefix="stage66-",cleanup=false)
    number(key)=haskey(options,key) ? parse(Int,options[key]) : nothing
    seeds=nothing
    haskey(options,"--seeds") && haskey(options,"--seed-profile") &&
        throw(ArgumentError("--seeds and --seed-profile are mutually exclusive"))
    if haskey(options,"--seeds")
        seeds=get(TOML.parsefile(options["--seeds"]),"seeds",nothing)
        seeds isa AbstractVector && !isempty(seeds) && all(s->s isa AbstractDict,seeds) ||
            throw(ArgumentError("--seeds needs a TOML file with a nonempty array of concept configurations"))
    elseif haskey(options,"--seed-profile")
        profile=options["--seed-profile"]
        seeds=startswith(profile,"stage105-") ? stage105_seed_profile(chopprefix(profile,"stage105-")) :
            startswith(profile,"stage10c-") ? stage10c_seed_profile(chopprefix(profile,"stage10c-")) :
            stage92_seed_profile(profile)
    end
    report=with_shell_geometry_cache() do
        run_stage6_discovery(directory;resume,budget=number("--budget"),
        generations=number("--generations"),seed=number("--seed"),model_library=get(options,"--model-library",nothing),
        seeds,segment_limit=number("--stop-after"),wall_clock_limit=parse(Float64,get(options,"--wall-clock-limit","Inf")),
        candidate_timeout=parse(Float64,get(options,"--candidate-timeout","Inf")),
        seed_workers=something(number("--seed-workers"),1),proposal_width=number("--proposal-width"),
        candidate_workers=something(number("--candidate-workers"),Threads.nthreads()),
        search_schedule=get(options,"--search-schedule",nothing))
    end
    exit(all(values(report["discovery_acceptance"])) ? 0 : 1)
end
