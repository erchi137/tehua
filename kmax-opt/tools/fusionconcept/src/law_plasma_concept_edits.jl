using Random: AbstractRNG, Xoshiro, rand, randperm
using SHA: sha256

const CONCEPT_NOMINAL = Dict("density"=>1.0,"radial"=>1.0,"shine_delta"=>0.0,"neutrals"=>1.0)
const CONCEPT_SUPPORT = (1.0,0.95,1.05)
const SHELL_NUCLEAR_GAPS = (
    "neutron_wall_load"=>("The first-wall area and peaking envelope omit 3D neutron transport and local shielding.",
        "Calculate peak first-wall loading for the actual neutron source, wall and port geometry.",
        "https://doi.org/10.1080/15361055.2022.2151818"),
    "helium_ash_dilution"=>("The global pumping time and sonic exhaust omit radial ash transport and wall recycling.",
        "Resolve helium exhaust and core dilution with coupled transport, recycling and pumping evidence.",
        "https://doi.org/10.1103/PhysRevLett.75.3689"),
    "tritium_breeding_ratio"=>("Reduced blanket coverage omits 3D neutron multiplication, penetration and fuel-cycle inventory.",
        "Validate delivered breeding and tritium inventory against the actual blanket and open apertures.",
        "https://doi.org/10.1088/1741-4326/ABBF35"))

"""Shared comparison boundary, window, and uncertainty support for a discovery run."""
Base.@kwdef struct ConceptTask
    boundary::String = "metered DT plasma and plant conversions"
    duration_s::Float64 = 0.04
    step_s::Float64 = 0.01
    radial_support::Tuple{Vararg{Float64}} = CONCEPT_SUPPORT
    joint_support_samples::Int = 0
    meter_relative_error::Float64 = 0.02
    target_rating_W_m2::Float64 = 1e7
    max_step_attempts::Int = 48
    max_pulse_step_attempts::Int = 30000
    max_iterations::Int = 40
    require_engineering_bounds::Bool = false
end

function concept_pulse_step_method(dynamics)
    method=get(dynamics,"step_method","backward_euler")
    method isa AbstractString || throw(ArgumentError("pulse step_method must be a string"))
    Solvers.require_implicit_step_method(Symbol(method))
end

function concept_engineering_contract(config)
    geometry=get(config,"geometry",Dict())
    contract=Dict{String,Any}()
    for (section,table,fields) in (
            ("neutron_transport",get(geometry,"neutron_transport",Dict()),("irradiation_time_s",)),
            ("magnet_engineering",get(geometry,"magnet_engineering",Dict()),
                ("allowable_stress_Pa","maximum_critical_current_fraction","maximum_dump_voltage_V",
                    "maximum_hotspot_temperature_K","maximum_winding_heat_rejection_W_m3",
                    "minimum_temperature_margin_K","detection_time_s")),
            ("radial_build",get(geometry,"radial_build",Dict()),("minimum_bore_radius_m",)),
            ("sol_two_zone",get(config,"sol_two_zone",Dict()),("maximum_detached_temperature_eV",)),
            ("target",get(config,"target",Dict()),("rating_W_m2",)))
        limits=Dict(key=>Float64(table[key]) for key in fields if haskey(table,key))
        isempty(limits) || (contract[section]=limits)
    end
    if haskey(config,"radial_dynamics")
        dynamics=config["radial_dynamics"]
        preparation=get(dynamics,"frozen_axial_flux",false) ? "periodic_shooting_reference_displacement_and_axial_energy" :
            "periodic_shooting_reference_displacement"
        contract["radial_cycle"]=Dict("period_s"=>dynamics["period_s"],"cycles"=>dynamics["cycles"],
            "volume_model"=>"homologous_current_volume","preparation"=>preparation,
            "step_method"=>string(concept_pulse_step_method(dynamics)))
    end
    for key in ("system_cycle","operating_cycle","cycle_evaluation")
        haskey(config,key) && (contract[key]=config[key])
    end
    contract
end

uses_cycle_budget(config)=any(k->haskey(config,k),("radial_dynamics","system_cycle","operating_cycle","cycle_evaluation"))

function concept_task_key(task::ConceptTask,config=Dict())
    key=(task.boundary, :steady_or_closed_cycle, task.duration_s, task.step_s, task.radial_support,
        task.meter_relative_error,task.target_rating_W_m2,task.require_engineering_bounds,
        task.max_step_attempts,task.max_iterations,discovery_contract_digest(concept_engineering_contract(config)))
    task.joint_support_samples>0 && (key=(key...,:latin_hypercube,task.joint_support_samples))
    uses_cycle_budget(config) ? (key...,task.max_pulse_step_attempts) : key
end

"""Recover the exact mainline task from its portable key and physical contract."""
function concept_task_from_key(key,config)
    key isa AbstractVector && length(key)>=2 && string(key[2])=="steady_or_closed_cycle" || return nothing
    length(key)>=11 || throw(ArgumentError("incomplete mainline verification task"))
    fields=string.(key)
    support=fields[5]
    startswith(support,"(") && endswith(support,")") || throw(ArgumentError("invalid mainline radial support"))
    radial=Tuple(parse.(Float64,strip.(split(chop(support;head=1,tail=1),',';keepempty=false))))
    joint=length(fields)>=13 && fields[12]=="latin_hypercube" ? parse(Int,fields[13]) : 0
    pulse=uses_cycle_budget(config) ? parse(Int,last(fields)) : ConceptTask().max_pulse_step_attempts
    task=ConceptTask(boundary=fields[1],duration_s=parse(Float64,fields[3]),step_s=parse(Float64,fields[4]),
        radial_support=radial,joint_support_samples=joint,meter_relative_error=parse(Float64,fields[6]),
        target_rating_W_m2=parse(Float64,fields[7]),require_engineering_bounds=parse(Bool,fields[8]),
        max_step_attempts=parse(Int,fields[9]),max_iterations=parse(Int,fields[10]),max_pulse_step_attempts=pulse)
    collect(string.(concept_task_key(task,config)))==fields ||
        throw(ArgumentError("mainline verification task differs from its candidate engineering contract"))
    task
end

# A finite review changes only the horizon and clips its mainline step.
function concept_review_task(mission::ConceptTask,duration_s)
    settings=(;(k=>getproperty(mission,k) for k in fieldnames(ConceptTask))...)
    ConceptTask(;settings...,duration_s,step_s=min(mission.step_s,duration_s))
end

concept_task_digest(key::AbstractVector)=discovery_contract_digest(Dict("mainline_task"=>collect(string.(key))))
concept_task_digest(task::ConceptTask,config)=concept_task_digest(collect(concept_task_key(task,config)))

function concept_parallel_bulk(geometry,transport)
    if haskey(transport,"parallel_boundary")
        boundary=transport["parallel_boundary"]
        boundary=="closed" && return "closed_field_core"
        if boundary=="axial_exhaust" && geometry["metric"]=="cylindrical"
            return haskey(geometry,"closed_radius_m") ? "open_shell_gas_dynamic" : "gas_dynamic"
        end
        throw(ArgumentError("parallel boundary and shell region capabilities are incompatible"))
    end
    bulk=get(transport,"bulk","")
    bulk in ("closed_field_core","gas_dynamic","open_shell_gas_dynamic","ipb98y2") ||
        throw(ArgumentError("declare a physical parallel boundary or a supported saved transport closure"))
    bulk
end

function concept_config(config,task::ConceptTask)
    support=task.radial_support
    0<task.step_s<=task.duration_s && length(support)>=3 && first(support)==1.0 &&
        0<minimum(support)<1<maximum(support) && all(isfinite,support) && allunique(support) && task.joint_support_samples>=0 &&
        task.max_step_attempts>0 && task.max_pulse_step_attempts>0 && task.max_iterations>0 ||
        throw(ArgumentError("invalid concept window or finite support"))
    cfg=deepcopy(config)
    g=cfg["geometry"]
    fuel_key=haskey(cfg,"fuel_mixture") ? "fuel_mixture" : "dt_fuel"
    haskey(cfg,"plant") && haskey(cfg,fuel_key) ||
        throw(ArgumentError("concepts require the shared plant and an explicit fusion material task"))
    if task.require_engineering_bounds
        missing=[key for key in ("curve_coils","radial_build","magnet_engineering") if !haskey(g,key)]
        neutron_source=fuel_key=="dt_fuel" || shell_mixture_has_neutrons(shell_fuel_mixture(cfg[fuel_key]))
        (!neutron_source || haskey(g,"neutron_transport")) || push!(missing,"neutron_transport")
        haskey(cfg,"sol_two_zone") || push!(missing,"sol_two_zone")
        g["metric"]!="toroidal" || haskey(g,"toroidal_equilibrium") || push!(missing,"toroidal_equilibrium")
        isempty(missing) || throw(ArgumentError("required engineering boundaries missing: "*join(missing,", ")))
    end
    if get(cfg["transport"],"radial_model","")=="critical_gradient"
        while cfg["run"]["shells"]<8
            refine_concept_shells!(cfg)
        end
    end
    transport=cfg["transport"]
    transport["bulk"]=concept_parallel_bulk(g,transport)
    haskey(cfg,"sol_screen") && throw(ArgumentError("open concepts require an explicit collector footprint"))
    cfg[fuel_key]["q_design"]=1.0
    cfg["plant"]["meter_relative_error"]=task.meter_relative_error
    sol=get(cfg,"sol_two_zone",nothing)
    if sol!==nothing && haskey(g,"toroidal_equilibrium") && iszero(get(g,"plasma_current_A",0)) &&
            !haskey(sol,"vacuum_open_connection")
        model_gaps=get!(cfg["case"],"model_gaps",String[])
        NATIVE_VACUUM_SOL_GAP in model_gaps || push!(model_gaps,NATIVE_VACUUM_SOL_GAP)
    end
    gaps=get!(cfg["case"],"constraint_model_gaps",Dict{String,Any}())
    if fuel_key=="dt_fuel" || haskey(g,"neutron_transport")
        for (id,(missing,validation,source)) in SHELL_NUCLEAR_GAPS
            id=="tritium_breeding_ratio" && fuel_key!="dt_fuel" && continue
            get!(gaps,id,Dict("missing_physics"=>missing,"required_validation"=>validation,"source"=>source))
        end
    end
    cfg["concept_boundary"]=task.boundary
    if haskey(cfg,"target")
        cfg["target"]["rating_W_m2"]==task.target_rating_W_m2 ||
            throw(ArgumentError("collector rating differs from the common mission contract"))
    end
    cfg["run"]["duration_s"]=task.duration_s
    step=task.step_s
    if haskey(cfg,"radial_dynamics")
        phase_width=shell_cycle_period(cfg["radial_dynamics"],task.duration_s)/4
        step=phase_width/ceil(phase_width/task.step_s)
        step>0 || throw(ArgumentError("the radial cycle step is not representable"))
    end
    cfg["run"]["step_s"]=step
    cfg
end

function refine_concept_shells!(config)
    run=config["run"]
    n=run["shells"]
    n>0 || throw(ArgumentError("shell count must be positive"))
    edges=get(run,"shell_edges_m",range(0.0,config["geometry"]["radius_m"];length=n+1))
    run["shell_edges_m"]=[first(edges);collect(Iterators.flatten(((a+b)/2,b)
        for (a,b) in zip(edges[1:end-1],edges[2:end])))]
    run["shells"]=2n
end

function compile_plasma_concept(data)
    compilation=lower_semantic_model(data)
    validate_candidate!(compilation.candidate)
    compilation
end

function replace_concept_mechanism(data,donor,region)
    function view(raw)
        decl=findfirst(d->d["id"]==region,raw["semantic"]["mechanism_subgraphs"])
        decl===nothing && throw(ArgumentError("missing shell mechanism $region"))
        declared_mechanism(compile_plasma_concept(raw),raw["semantic"]["mechanism_subgraphs"][decl])
    end
    recipient,source=view(data),view(donor)
    edit=IR.semantic_replace_mechanism(recipient,source;child_id=data["candidate"]["id"])
    child=serialize_mechanism_replacement(data,donor,recipient,source,edit;validate=false)
    sem=child["semantic"]
    replacement=only(d for d in donor["semantic"]["mechanism_subgraphs"] if d["id"]==region)
    regions=[(d["id"],d["basis"],d["id"]==region ?
        Dict(key=>[edit.names[id] for id in replacement[key]] for key in SHELL_MECHANISM_MEMBERS) :
        Dict(key=>d[key] for key in SHELL_MECHANISM_MEMBERS))
        for d in sem["mechanism_subgraphs"] if d["id"]!="plasma_core"]
    sem["mechanism_subgraphs"]=shell_mechanism_declarations(sem,regions)
    child
end

function concept_shell_input(cfg,scenario;geometry_reference=Ref{Any}(),module_error_sample=Dict{String,Float64}(),startup_moments=nothing)
    data,geometry=plasma_shell_input(cfg,scenario;geometry_reference,module_error_sample,startup_moments)
    recipe=get(cfg,"mechanism_rewrite",nothing)
    recipe===nothing && return data,geometry
    recipe=="series_utility_cooling" || throw(ArgumentError("unknown shell mechanism rewrite $recipe"))
    donor=copy(cfg)
    donor["plant"]=merge(cfg["plant"],Dict("auxiliary_cooling_stages"=>2))
    declared,_=plasma_shell_input(donor,scenario;geometry_reference,module_error_sample)
    replace_concept_mechanism(data,declared,"plant_utilities"),geometry
end

function plasma_concept(config,task::ConceptTask;registry_context=current_registry_context(),
        authenticated_hifi_review::Union{Nothing,AuthenticatedHiFiReview}=nothing)
    with_registry_context(registry_context) do
        prepare_plasma_concept(config,task,registry_context;authenticated_hifi_review)
    end
end

function prepare_plasma_concept(config,task::ConceptTask,registry_context::RegistryContext;
        authenticated_hifi_review::Union{Nothing,AuthenticatedHiFiReview}=nothing)
    haskey(config,"authenticated_hifi_review") && card_fail("hifi_scope","review must come from the published attachment index")
    authenticated_hifi_review===nothing || authenticate_hifi_review(config,authenticated_hifi_review;task)
    cfg=concept_config(config,task)
    reference=Ref{Any}()
    data,geometry=concept_shell_input(cfg,CONCEPT_NOMINAL;geometry_reference=reference)
    (;config=cfg,data,geometry,coil=reference[].coil,prepared_geometry=reference[],compilation=compile_plasma_concept(data),
        registry_context,authenticated_hifi_review)
end

concept_topology(g,t)=(g["metric"],concept_parallel_bulk(g,t),get(g,"reversed_topology",false))

function set_concept_equilibrium!(g)
    a=g["radius_m"]
    get!(g,"toroidal_equilibrium",Dict{String,Any}(
        "ballooning_energy_error"=>[-0.01,0.01],"conducting_wall_radius_m"=>1.1a,
        "current_profile_exponent"=>1.0,"feedback_gamma_tau"=>1.5,"ripple_relative_error"=>[-0.15,0.15]))
end

function vacuum_concept_winding!(g)
    a=g["radius_m"]
    # Tilted toroidal coils and an independent symmetric PF compensation
    # pair provide the vacuum reference on conversion to an open bore.
    scale=a/0.24
    g["major_radius_m"]=9.01scale
    g["elongation"]=0.6
    g["triangularity"]=0.0
    g["toroidal_equilibrium"]["vacuum_launch_angle_rad"]=π/2
    g["curve_coils"]=Dict{String,Any}(
        "clearance_m"=>2.4scale-a,"count"=>12,"mode"=>1,"helical_pitch_m"=>0.0,
        "tilt_rad"=>0.25,"center_radius_m"=>8.0scale,"wire_radius_m"=>0.055scale,
        "current_A"=>2π*g["major_radius_m"]*g["external_field_T"]/(12BENCHMARK_MU0),
        "poloidal_field_coils"=>[Dict("radius_m"=>5.0scale,"height_m"=>2.8scale,
            "relative_current"=>2.137489933912606)])
end

function set_cylindrical_aperture!(g)
    transport=get(g,"neutron_transport",nothing)
    transport===nothing || get!(transport,"end_aperture_radius_m",g["radius_m"]/sqrt(g["mirror_ratio"]))
end

function winding_clearance_floor(g,wire)
    build=g["radial_build"]
    layers=[build[key] for key in ("sol_m","first_wall_m","blanket_m","shield_m","vessel_and_gap_m","support_m")]
    shape=g["metric"]=="toroidal" ? max(1.0,g["elongation"])*(1+abs(asin(g["triangularity"]))) : 1.0
    # Generated rings are circular in the unscaled poloidal plane. Apply
    # the shaped-shell factor to both the build and interpolation allowance.
    shape*(g["radius_m"]+sum(layers)+wire+minimum(layers)/2)/cos(π/32)-g["radius_m"]
end

function keep_concept_winding_clear!(g)
    haskey(g,"radial_build") && haskey(g,"curve_coils") || return
    w=g["curve_coils"]
    haskey(w,"paths_m") && return
    w["clearance_m"]=max(w["clearance_m"],winding_clearance_floor(g,w["wire_radius_m"]))
end

function clear_vacuum_sol_connection!(config)
    haskey(config,"sol_two_zone") && delete!(config["sol_two_zone"],"vacuum_open_connection")
    config
end

function axial_installation_digest(cfg;legacy=false)
    g=cfg["geometry"]
    physical=Dict{String,Any}(k=>g[k] for k in ("metric","radius_m","length_m","external_field_T",
        "closed_radius_m","axial_exhaust_radius_m","radial_build","curve_coils","magnet_engineering") if haskey(g,k))
    physical["aperture_m"]=get(get(g,"neutron_transport",Dict()),"end_aperture_radius_m",0.)
    physical["target"]=cfg["target"]
    fuel=get(cfg,"dt_fuel",Dict())
    if haskey(fuel,"external_SOL_neutral_particles_s")
        physical["external_SOL_neutral_particles_s"]=fuel["external_SOL_neutral_particles_s"]
        if haskey(fuel,"external_SOL_neutral_source")
            physical["external_SOL_neutral_source"]=fuel["external_SOL_neutral_source"]
            haskey(fuel,"inlet_temperature_K") || throw(ArgumentError("gas valve requires an inlet temperature"))
            physical["inlet_temperature_K"]=fuel["inlet_temperature_K"]
        end
        sol=get(cfg,"sol_two_zone",Dict())
        physical["prescribed_SOL_background"]=Dict(k=>sol[k] for k in ("neutral_density_m3","impurity_fraction","core_penetration") if haskey(sol,k))
    end
    for k in ("rf","end_rf","beam")
        haskey(cfg,k) && (physical[k]=cfg[k])
    end
    physical["plant"]=filter(p->first(p)!="meter_relative_error",cfg["plant"])
    if !legacy && haskey(cfg,"l5_verification")
        data=cfg["l5_verification"]
        # Bind all actual equipment and service inputs, including future ports.
        # Parent identity and the digest itself are provenance, not equipment.
        physical["installation"]=filter(p->first(p)!="design_basis",data)
        physical["sol_two_zone"]=get(cfg,"sol_two_zone",Dict())
        physical["controls"]=get(cfg,"l5_controls",Dict())
    end
    discovery_contract_digest(physical)
end

"""Repartition magnetic shells and reconnect paired radial/end flows."""
function mutate_concept_topology(config,topology::Symbol)
    child=deepcopy(config)
    g,t,p=child["geometry"],child["transport"],child["plasma"]
    radius=g["radius_m"]
    length_m=get(g,"length_m",6radius)
    old_metric=get(g,"metric",nothing)
    old_current=get(g,"plasma_current_A",0.0)
    old_equilibrium=pop!(g,"toroidal_equilibrium",nothing)
    winding=get(g,"curve_coils",nothing)
    opened=concept_parallel_bulk(g,t)!="closed_field_core"
    ratio=get(g,"mirror_ratio",18.0)
    open_line=get(g,"paraxial_open_line",nothing)
    for key in ("closed_radius_m","axial_exhaust_radius_m","conserver_flux_Wb","conserver_radius_m","reversed_topology",
            "plasma_current_A","q95","paraxial_open_line","mirror_ratio","curve_coils")
        delete!(g,key)
    end
    for key in ("initial_closed_pressure_shape","open_shell_profile")
        delete!(p,key)
    end
    delete!(child,"reversal_screen")
    if haskey(child,"beam")
        delete!(child["beam"],"orbit_residence")
    end
    if topology in (:closed_torus,:vacuum_torus)
        merge!(g,Dict("metric"=>"toroidal","major_radius_m"=>get(g,"major_radius_m",3radius),
            "elongation"=>get(g,"elongation",1.3),"triangularity"=>get(g,"triangularity",0.2)))
        t["bulk"]="closed_field_core"
        delete!(t,"end_loss_closure")
        t["outer"]="conducting_reservoir"
        if haskey(g,"radial_build")
            old_equilibrium===nothing || (g["toroidal_equilibrium"]=old_equilibrium)
            set_concept_equilibrium!(g)
            get!(g["radial_build"],"minimum_bore_radius_m",radius/3)
            if topology==:closed_torus
                g["elongation"]=max(1.0,g["elongation"])
                delete!(g["toroidal_equilibrium"],"vacuum_launch_angle_rad")
                # Reference poloidal field inside the Eich support, for a
                # new inductive connection.
                g["plasma_current_A"]=old_current>0 ? old_current :
                    0.475*2π*radius*sqrt((1+g["elongation"]^2)/2)/BENCHMARK_MU0
            end
        end
    elseif topology in (:open_mirror,:closed_open,:reversed_open)
        merge!(g,Dict("metric"=>"cylindrical","length_m"=>length_m,"mirror_ratio"=>ratio))
        open_line===nothing || (g["paraxial_open_line"]=open_line)
        t["bulk"]=topology==:open_mirror ? "gas_dynamic" : "open_shell_gas_dynamic"
        haskey(g,"radial_build") && get!(t,"end_loss_closure","pitch_angle_scattering")
        if get(t,"radial_model","")=="critical_gradient"
            t["radial_model"]="local_gyro_bohm"
        end
        set_cylindrical_aperture!(g)
        merge!(t,Dict("electron_end_energy_kTe"=>2.5,"ion_end_energy_kTi"=>2.5))
        if topology!=:open_mirror
            g["closed_radius_m"]=radius/2
            p["open_shell_profile"]=Dict("reference_wall_density_m3"=>0.25p["axis_density_m3"],"temperature_floor_eV"=>200.0)
        end
        if topology==:reversed_open
            g["reversed_topology"]=true
            g["conserver_radius_m"]=1.3radius
            child["reversal_screen"]=Dict{String,Any}(
                "basis"=>"Prescribed conserver and reduced axisymmetric kinetic screens",
                "separatrix_length_m"=>length_m,"frc_s_over_e_relative_error"=>[-0.2,0.2],
                "frc_elongation_relative_error"=>[-0.1,0.1],"frc_diamagnetic_speed_relative_error"=>[-0.5,0.5])
        end
    else
        throw(ArgumentError("unknown shell topology $topology"))
    end
    if haskey(t,"parallel_boundary")
        t["parallel_boundary"]=t["bulk"]=="closed_field_core" ? "closed" : "axial_exhaust"
    end
    if haskey(g,"closed_radius_m") && !(g["closed_radius_m"] in
            get(child["run"],"shell_edges_m",range(0,radius;length=child["run"]["shells"]+1)))
        edges=collect(range(0,radius;length=child["run"]["shells"]+1))
        insert!(edges,searchsortedfirst(edges,g["closed_radius_m"]),g["closed_radius_m"])
        child["run"]["shell_edges_m"]=edges
        child["run"]["shells"]=length(edges)-1
    end
    # End heating needs an open annulus. The component remains available
    # when that region is reopened.
    if opened && haskey(child,"end_rf") && topology in (:closed_torus,:vacuum_torus,:open_mirror)
        child["inactive_end_rf"]=pop!(child,"end_rf")
    elseif haskey(child,"inactive_end_rf") && topology in (:closed_open,:reversed_open)
        child["end_rf"]=pop!(child,"inactive_end_rf")
    end
    if topology==:vacuum_torus && haskey(g,"toroidal_equilibrium")
        vacuum_concept_winding!(g)
        clear_vacuum_sol_connection!(child)
    elseif winding!==nothing
        if g["metric"]==old_metric && !haskey(winding,"tilt_rad")
            g["curve_coils"]=winding
        else
            child=mutate_concept_coils(child;count=get(winding,"count",length(get(winding,"paths_m",[]))),
                mode=get(winding,"mode",1),clearance_fraction=get(winding,"clearance_m",radius)/radius,
                helical_pitch_fraction=get(winding,"helical_pitch_m",0.0)/radius,
                wire_radius_m=winding["wire_radius_m"],stations=get(winding,"stations",2),
                spacing_fraction=get(winding,"spacing_fraction",0.4))
        end
    end
    retain_compatible_mechanism_modules!(child)
end

"""Continuous coordinates whose changes leave all physical connections in place."""
const SOL_NEUTRAL_DENSITY_MAX_M3=1.0e20

function concept_coordinates(config)
    g=config["geometry"]
    bulk=concept_parallel_bulk(g,config["transport"])
    result=[:size,:field]
    dynamics=get(config,"radial_dynamics",nothing)
    if dynamics!==nothing
        !iszero(dynamics["pulse_force_N"]) && push!(result,:compression_force)
        if haskey(dynamics,"coaxial_circuit") && !iszero(dynamics["coaxial_circuit"]["pulse_voltage_V"])
            push!(result,:pulse_voltage)
        end
    end
    get(g,"plasma_current_A",0)>0 && push!(result,:plasma_current)
    if haskey(g,"radial_build")
        push!(result,:blanket_thickness,:shield_thickness)
    end
    w=get(g,"curve_coils",nothing)
    w!==nothing && !haskey(w,"paths_m") && push!(result,:winding_clearance,:winding_section)
    haskey(config,"sol_two_zone") && config["sol_two_zone"]["impurity_fraction"]>0 && push!(result,:sol_seeding)
    if haskey(config,"sol_two_zone") && 0<config["sol_two_zone"]["neutral_density_m3"]<SOL_NEUTRAL_DENSITY_MAX_M3
        push!(result,:sol_neutral_density)
    end
    bulk!="gas_dynamic" && push!(result,:fuel)
    haskey(config,"rf") && push!(result,:heating)
    haskey(config,"target") && (!haskey(config,"sol_two_zone") ||
        config["target"]["flux_expansion"]>1.0) && push!(result,:collector)
    if bulk!="closed_field_core"
        haskey(config,"fuel_mixture") || push!(result,:open_fuel)
        coil=get(config["geometry"],"curve_coils",nothing)
        coil!==nothing && !haskey(coil,"paths_m") && push!(result,:mirror_spacing)
    end
    append!(result,concept_module_coordinates(config))
end

function step_concept_coordinate(config,coordinate,log_step;preserve_engineering_limits=false)
    coordinate in concept_coordinates(config) && 0<abs(log_step)<=0.25 ||
        throw(ArgumentError("invalid continuous proposal coordinate or step"))
    child=deepcopy(config)
    g,p=child["geometry"],child["plasma"]
    f=get(child,"dt_fuel",nothing)
    mix=get(child,"fuel_mixture",nothing)
    coil=get(g,"curve_coils",nothing)
    x=exp(log_step)
    startswith(string(coordinate),"mechanism_module:") && return step_module_coordinate!(child,coordinate,x)
    dynamics=get(child,"radial_dynamics",nothing)
    if coordinate==:size
        for key in ("radius_m","major_radius_m","closed_radius_m","axial_exhaust_radius_m","conserver_radius_m","length_m","first_wall_radius_m")
            haskey(g,key) && (g[key]*=x)
        end
        haskey(g,"plasma_current_A") && (g["plasma_current_A"]*=x)
        if haskey(g,"radial_build")
            for key in keys(g["radial_build"])
                # A progress trial changes the machine geometry within its
                # prescribed minimum bore. Seed families may be scaled together.
                preserve_engineering_limits && key=="minimum_bore_radius_m" && continue
                g["radial_build"][key]*=x
            end
            g["magnet_engineering"]["support_span_m"]*=x
            g["magnet_engineering"]["support_section_m2"]*=x^2
        end
        if haskey(g,"toroidal_equilibrium")
            g["toroidal_equilibrium"]["conducting_wall_radius_m"]*=x
        end
        neutron=get(g,"neutron_transport",Dict())
        haskey(neutron,"end_aperture_radius_m") && (neutron["end_aperture_radius_m"]*=x)
        if haskey(child,"sol_two_zone")
            sol=child["sol_two_zone"]
            haskey(sol,"upstream_area_m2") && (sol["upstream_area_m2"]*=x^2)
        end
        if haskey(child["run"],"shell_edges_m")
            child["run"]["shell_edges_m"].*=x
        end
        haskey(g,"conserver_flux_Wb") && (g["conserver_flux_Wb"]*=x^2)
        haskey(child,"reversal_screen") && (child["reversal_screen"]["separatrix_length_m"]*=x)
        if mix===nothing
            for key in ("particles_per_species_s","open_particles_per_species_s")
                f[key]*=x^3
            end
        else
            mix["particles_s"]*=x^3
        end
        for key in ("rf","end_rf")
            haskey(child,key) || continue
            driver=child[key]
            for dim in ("center_m","footprint_m")
                haskey(driver,dim) && (driver[dim]*=x)
            end
            driver["power_W"]*=x^3
        end
        if haskey(child,"radial_shear")
            for dim in ("shear_width_m","pressure_length_m","curvature_radius_m")
                child["radial_shear"][dim]*=x
            end
        end
        if dynamics!==nothing
            dynamics["pulse_force_N"]*=x^2
            dynamics["bias_force_N"]*=x^2
            haskey(dynamics,"coaxial_circuit") && (dynamics["coaxial_circuit"]["return_radius_m"]*=x)
        end
        if coil!==nothing
            engineering=get(g,"magnet_engineering",Dict())
            haskey(engineering,"winding_pack_radius_m") && (engineering["winding_pack_radius_m"]*=x)
            for dim in ("wire_radius_m","clearance_m","helical_pitch_m","center_radius_m")
                haskey(coil,dim) && (coil[dim]*=x)
            end
            if haskey(coil,"paths_m")
                for path in coil["paths_m"], point in path
                    point .*= x
                end
            end
            for row in get(coil,"poloidal_field_coils",[])
                row["radius_m"]*=x
                row["height_m"]*=x
            end
            coil["current_A"]*=x
        end
    elseif coordinate==:plasma_current
        g["plasma_current_A"]*=x
    elseif coordinate in (:blanket_thickness,:shield_thickness)
        key=coordinate==:blanket_thickness ? "blanket_m" : "shield_m"
        g["radial_build"][key]*=x
    elseif coordinate==:winding_clearance
        coil["clearance_m"]*=x
    elseif coordinate==:winding_section
        engineering=get(g,"magnet_engineering",Dict())
        if haskey(engineering,"winding_pack_radius_m")
            engineering["winding_pack_radius_m"]*=sqrt(x)
        else
            coil["wire_radius_m"]*=sqrt(x)
        end
    elseif coordinate==:sol_seeding
        sol=child["sol_two_zone"]
        limit=min(1.0,0.15/(sol["mean_charge"]*sol["core_penetration"]))
        seed=sol["impurity_fraction"]
        sol["impurity_fraction"]=seed*x/(1+seed*(x-1)/limit)
    elseif coordinate==:sol_neutral_density
        sol=child["sol_two_zone"]
        neutral=sol["neutral_density_m3"]
        sol["neutral_density_m3"]=neutral*x/(1+neutral*(x-1)/SOL_NEUTRAL_DENSITY_MAX_M3)
    elseif coordinate==:compression_force
        original=dynamics["pulse_force_N"]
        dynamics["pulse_force_N"]=original*x
        dynamics["bias_force_N"]+=(original-dynamics["pulse_force_N"])/2
    elseif coordinate==:pulse_voltage
        circuit=dynamics["coaxial_circuit"]
        original=circuit["pulse_voltage_V"]
        circuit["pulse_voltage_V"]=original*x
        circuit["bias_voltage_V"]+=(original-circuit["pulse_voltage_V"])/2
        min(circuit["bias_voltage_V"],circuit["bias_voltage_V"]+circuit["pulse_voltage_V"])>=0 ||
            throw(DomainError(x,"pulse voltage step would reverse the unipolar supply"))
    elseif coordinate==:field
        g["external_field_T"]*=x
        haskey(g,"conserver_flux_Wb") && (g["conserver_flux_Wb"]*=x)
        coil===nothing || (coil["current_A"]*=x)
    elseif coordinate==:fuel
        p["axis_density_m3"]*=x
        if mix===nothing
            f["particles_per_species_s"]*=x
        else
            mix["particles_s"]*=x
        end
        if g["metric"]=="cylindrical" && haskey(p,"open_shell_profile")
            p["open_shell_profile"]["reference_wall_density_m3"]*=x
        end
    elseif coordinate==:open_fuel
        f["open_particles_per_species_s"]*=x
        if concept_parallel_bulk(g,child["transport"])=="gas_dynamic"
            p["axis_density_m3"]*=x
        end
    elseif coordinate==:heating
        child["rf"]["power_W"]*=x
    elseif coordinate==:collector
        target=child["target"]
        if haskey(child,"sol_two_zone")
            target["flux_expansion"]=1+(target["flux_expansion"]-1)*x
        else
            target["base_area_m2"]*=x
        end
    else
        # Log-odds retains a clearance between coil packs and axial ends.
        s=get(coil,"spacing_fraction",0.4)
        coil["spacing_fraction"]=0.5/(1+(0.5/s-1)/x)
    end
    keep_concept_winding_clear!(g)
    child
end

"""Apply ordered coordinate changes through the existing engineering geometry checks."""
function step_concept_coordinates(config,steps;preserve_engineering_limits=false)
    length(steps)>=2 || throw(ArgumentError("a coupled move needs multiple coordinates"))
    foldl(steps;init=config) do child,(coordinate,step)
        step_concept_coordinate(child,Symbol(coordinate),step;preserve_engineering_limits)
    end
end

"""Coupled design directions derived from the parent's connected physical ports."""
function coupled_concept_directions(config)
    coords=Set(concept_coordinates(config))
    g=config["geometry"]
    result=Pair{String,Vector{Pair{Symbol,Float64}}}[]
    function add(label,steps)
        available=filter(step->first(step) in coords,steps)
        length(available)>=2 && push!(result,label=>available)
    end
    if all(haskey(g,key) for key in ("major_radius_m","external_field_T","plasma_current_A"))
        add("compact_high_field",[:size=>-0.065,:field=>0.085,:plasma_current=>-0.035,
            :fuel=>0.035,:heating=>-0.025])
    end
    if :field in coords && :heating in coords && any(in(coords),(:fuel,:open_fuel))
        if :plasma_current in coords
            add("fuel_current_balance",[:fuel=>0.006,:plasma_current=>-0.006])
        else
            add("warm_confinement_trim",[:size=>0.04,:field=>0.06,:fuel=>0.05,:open_fuel=>0.04,:heating=>-0.05])
        end
    end
    modules=sort!([c for c in coords if startswith(string(c),"mechanism_module:")];by=string)
    if haskey(config,"sol_two_zone")
        add("sol_detachment",[:open_fuel=>0.12,:fuel=>0.045,:sol_seeding=>0.16,
            :sol_neutral_density=>0.13,:collector=>0.18,:heating=>-0.035])
    end
    if any(in(coords),(:mirror_spacing,:open_fuel,:compression_force,:pulse_voltage))
        add("open_end_or_pulse",[:field=>0.07,:mirror_spacing=>0.08,:open_fuel=>0.06,
            :compression_force=>0.045,:pulse_voltage=>0.045])
    end
    for module_coordinate in modules
        support=filter(in(coords),[:field,:open_fuel,:sol_seeding,:collector,:pulse_voltage,:compression_force])
        isempty(support) && continue
        coupled=first(support)
        add("mechanism_parameter",[module_coordinate=>0.09,coupled=>0.045])
    end
    result
end

"""Correlated search moves for cold transport and attachment-limited exhaust."""
function concept_cold_directions(config)
    available=Set(concept_coordinates(config))
    candidates=(
        "scale_field_heat"=>[:size=>0.09,:field=>0.12,:heating=>0.14],
        "confinement_fueling"=>[:field=>0.13,:fuel=>0.09,:open_fuel=>0.09,:heating=>0.07],
        "end_drive"=>[:field=>0.10,:open_fuel=>-0.08,:mirror_spacing=>0.10,:heating=>0.15],
        "compression"=>[:compression_force=>0.10,:pulse_voltage=>0.12,:field=>0.06],
    )
    moves=[label=>filter(step->first(step) in available,steps) for (label,steps) in candidates]
    filter(move->length(last(move))>=2,moves)
end

function concept_hot_low_q_directions(config)
    available=Set(concept_coordinates(config))
    candidates=(
        "confinement_over_heating"=>[:size=>0.08,:field=>0.10,:fuel=>0.09,:heating=>-0.07],
        "open_gain_trim"=>[:field=>0.10,:mirror_spacing=>0.10,:open_fuel=>0.07,:heating=>-0.07],
        "density_field_boost"=>[:field=>0.12,:fuel=>0.10,:open_fuel=>0.08,:size=>0.05],
    )
    moves=[label=>filter(step->first(step) in available,steps) for (label,steps) in candidates]
    filter(move->length(last(move))>=2,moves)
end

function concept_overheated_low_q_directions(config)
    available=Set(concept_coordinates(config))
    :heating in available || return Pair{String,Vector{Pair{Symbol,Float64}}}[]
    candidates=(
        "cool_densify_gain"=>[:heating=>-0.14,:fuel=>0.10,:field=>0.08,:size=>0.04],
        "cool_open_densify"=>[:heating=>-0.13,:open_fuel=>0.10,:field=>0.08,:mirror_spacing=>0.08],
        "cool_field_trim"=>[:heating=>-0.15,:fuel=>0.08,:field=>0.06],
    )
    moves=[label=>filter(step->first(step) in available,steps) for (label,steps) in candidates]
    filter(move->length(last(move))>=2,moves)
end

function concept_detachment_step(config,variant)
    available=Set(concept_coordinates(config))
    # Vary exhaust redistribution and drive together. Neither this edit nor
    # attachment changes the target temperature acceptance threshold.
    moves=if mod(variant,3)==0
        # Start with collector geometry and balance the particle and
        # radiating load without a large change to the thermal fixed point.
        [:collector=>0.18,:fuel=>0.008,:sol_seeding=>0.013,:open_fuel=>0.008]
    else
        [:open_fuel=>0.12,:fuel=>0.04,:sol_seeding=>0.17,:sol_neutral_density=>0.15,
            :collector=>0.18,:heating=>(isodd(variant) ? -0.025 : 0.015)]
    end
    for entry in get(config,"mechanism_modules",[])
        card=mechanism_registry()[entry["id"]]
        card.category=="vapor_shielding" || continue
        for (name,limits) in sort!(collect(card.parameters);by=first)
            coordinate=mechanism_coordinate(card.id,name)
            value=get(get(entry,"parameters",Dict()),name,limits.value)
            step=name=="entrained_share" ? -0.12 : 0.12
            value>0 && limits.lo<value*exp(step)<limits.hi && push!(moves,coordinate=>step)
        end
    end
    filter!(step->first(step) in available,moves)
end

function switch_radial_transport_regime(config,regime)
    g=config["geometry"]
    r=g["radius_m"]
    if regime=="classical_shear"
        return mutate_concept_mechanism(config,:shear,get(config,"radial_shear",
            Dict("shear_width_m"=>0.15r,"electric_field_V_m"=>2e3,
                "curvature_radius_m"=>get(g,"length_m",get(g,"major_radius_m",r)),"pressure_length_m"=>r)))
    end
    child=mutate_concept_mechanism(config,:shear,nothing)
    if regime=="critical_gradient"
        haskey(g,"toroidal_equilibrium") || throw(ArgumentError("critical gradient needs a toroidal equilibrium profile"))
        get!(child,"critical_gradient",Dict{String,Any}("critical_R_over_LT"=>5.0,"stiffness"=>0.6,
            "transition_width"=>0.3,"electromagnetic_response"=>1.0,"electric_field_gradient_V_m2"=>500.0,
            "relative_error"=>[-0.2,0.2],"source"=>"https://doi.org/10.1038/s41598-023-29168-w"))
    elseif regime!="local_gyro_bohm"
        throw(ArgumentError("unrecognized radial transport regime $regime"))
    end
    child["transport"]["radial_model"]=regime
    child
end

function switch_open_end_closure(config,closure)
    concept_parallel_bulk(config["geometry"],config["transport"]) in ("gas_dynamic","open_shell_gas_dynamic") &&
        closure in ("gas_dynamic","pitch_angle_scattering") ||
        throw(ArgumentError("end closure requires a resolved open shell region"))
    child=deepcopy(config)
    child["transport"]["end_loss_closure"]=closure
    child
end

function switch_fuel_channels(config,channels::Symbol)
    child=deepcopy(config)
    g=child["geometry"]
    haskey(child,"beam") && throw(ArgumentError("fuel channel conversion needs a compatible injection model"))
    concept_parallel_bulk(g,child["transport"])=="closed_field_core" ||
        throw(ArgumentError("general fuel channels require a closed field core"))
    transport=pop!(g,"neutron_transport",nothing)
    if transport!==nothing && haskey(child,"fuel_mixture")
        births=shell_mixture_neutron_births(shell_fuel_mixture(child["fuel_mixture"]))
        if length(births)==1
            channel,energy=only(births)
            if neutron_response_matches(transport,channel,energy)
                get!(g,"neutron_transport_by_channel",Dict{String,Any}())[String(channel)]=transport
            end
        end
    end
    if channels==:dt
        mixture=pop!(child,"fuel_mixture",nothing)
        mixture===nothing && throw(ArgumentError("a D–T material channel is already bound"))
        transport=pop!(child,"inactive_neutron_transport",nothing)
        transport===nothing || (g["neutron_transport"]=transport)
        (!haskey(g,"magnet_engineering") || haskey(g,"neutron_transport")) ||
            throw(ArgumentError("D–T conversion requires a matching neutron transport declaration"))
        child["dt_fuel"]=Dict("particles_per_species_s"=>mixture["particles_s"]/2,
            "closed_fuel_residence_s"=>mixture["fuel_residence_s"],"open_particles_per_species_s"=>0.0,
            "initial_ash_density_fraction"=>1e-6)
        return child
    end
    source=pop!(child,"dt_fuel",nothing)
    previous=pop!(child,"fuel_mixture",nothing)
    feed=source===nothing ? previous["particles_s"] : 2source["particles_per_species_s"]
    residence=source===nothing ? previous["fuel_residence_s"] : source["closed_fuel_residence_s"]
    ids,fractions=if channels==:dd
        ["dd_neutron","dd_proton"],Dict("2_1"=>1.0)
    elseif channels==:dhe3
        ["d_he3"],Dict("2_1"=>0.5,"3_2"=>0.5)
    else
        throw(ArgumentError("unrecognized fuel channel set $channels"))
    end
    source===nothing || transport===nothing || (child["inactive_neutron_transport"]=transport)
    if channels==:dd
        response=get(get(g,"neutron_transport_by_channel",Dict()),"dd_neutron",nothing)
        response===nothing || (g["neutron_transport"]=deepcopy(response))
    end
    child["fuel_mixture"]=Dict("channels"=>ids,"number_fractions"=>fractions,
        "fuel_residence_s"=>residence,"particles_s"=>feed,"inlet_temperature_K"=>300.0,
        "ionization_eV_per_fuel_ion"=>25.0,"charged_product_representation_time_s"=>0.01)
    child
end

function switch_pulse_drive(config,kind::Symbol;duration_s=0.04)
    child=deepcopy(config)
    pop!(child,"radial_dynamics",nothing)
    kind==:stationary && return retain_compatible_mechanism_modules!(child)
    g=child["geometry"]
    g["metric"]=="cylindrical" && kind in (:frozen_axial_flux,:coaxial_circuit) ||
        throw(ArgumentError("pulse conversion requires a cylindrical shell and a supported radial drive"))
    task=ConceptTask(;duration_s,step_s=min(0.01,duration_s))
    cfg=concept_config(child,task)
    prepared=Ref{Any}()
    data,geometry=concept_shell_input(cfg,CONCEPT_NOMINAL;geometry_reference=prepared)
    semantic=data["semantic"]
    radius=g["radius_m"]
    v=geometry.volumes_m3
    thermal_stores=("electron_energy","ion_energy")
    thermal=sum(dot(v,s["initial_value"]) for s in semantic["stores"] if s["id"] in thermal_stores)
    if kind==:coaxial_circuit
        # Balance the DC pinch against the stationary thermal pressure at the
        # reference bore. A declared initial profile can differ from that root.
        candidate=compile_plasma_concept(data).candidate
        plan=build_execution_plan(candidate)
        stationary=solve_steady(candidate;plan,tolerance=1e-10,max_iterations=task.max_iterations)
        if stationary.status==:converged
            thermal=sum(dot(v,stationary.y[plan.state_blocks_by_id["semantic_state_"*id].value_range])
                for id in thermal_stores)
        end
    end
    pressure_force=4thermal/(3radius)
    coil=prepared[].coil
    vacuum=coil===nothing ? shell_vacuum_field(g,geometry) : coil.vacuum
    field=norm(vacuum[:,end])
    major_force=field^2*sum(v)/(BENCHMARK_MU0*radius)
    spec=Dict{String,Any}("liner_thermal_inventory_J"=>1e4,"period_s"=>duration_s/2,
        "cycles"=>2,"step_method"=>"implicit_trapezoid","actuator_efficiency"=>0.8)
    force_scale=max(pressure_force,major_force)
    spec["drag_N_s_m"]=force_scale*duration_s/(2radius)
    if kind==:frozen_axial_flux
        spec["frozen_axial_flux"]=true
        spec["pulse_force_N"]=-0.2force_scale
        spec["bias_force_N"]=-(pressure_force+major_force+spec["pulse_force_N"]/2)
    else
        K=BENCHMARK_MU0*g["length_m"]/(2π)
        current=sqrt(2radius*pressure_force/K)
        resistance=2e-4
        # The automatic coaxial drive supplies work through its metered voltage.
        spec["bias_force_N"]=0.0
        spec["pulse_force_N"]=0.0
        spec["coaxial_circuit"]=Dict("initial_current_A"=>current,"return_radius_m"=>max(2radius,
            get(g,"conserver_radius_m",2radius)),"resistance_ohm"=>resistance,
            "bias_voltage_V"=>0.95current*resistance,"pulse_voltage_V"=>0.10current*resistance)
    end
    child["radial_dynamics"]=spec
    retain_compatible_mechanism_modules!(child)
end

function mutate_concept_coils(config;count=8,mode=2,helical_pitch_fraction=0.15,clearance_fraction=0.6,
        stations=2,spacing_fraction=0.4,wire_radius_m=nothing)
    child=deepcopy(config)
    g=child["geometry"]
    radius=g["radius_m"]
    wire=something(wire_radius_m,0.02radius)
    clearance=max(clearance_fraction*radius,1.01wire)
    if haskey(g,"radial_build")
        clearance=max(clearance,winding_clearance_floor(g,wire))
    end
    major=get(g,"major_radius_m",3radius)
    if g["metric"]=="toroidal" && haskey(g,"radial_build")
        major=max(major,radius+clearance+wire+1.05g["radial_build"]["minimum_bore_radius_m"])
        g["major_radius_m"]=major
    end
    # Ampere's-law current scale for the toroidal set. A mirror pair uses
    # the finite loop on-axis scale. Biot–Savart computes the actual field.
    I=if g["metric"]=="toroidal"
        2π*major*g["external_field_T"]/(BENCHMARK_MU0*count)
    else
        r=radius+clearance
        locations=cylindrical_winding_positions(g["length_m"],count,stations,spacing_fraction,wire,
            helical_pitch_fraction*radius;separate_packs=haskey(g,"radial_build"))
        amplitude=sum((r^2+z^2)^(-1.5) for z in locations)
        2g["external_field_T"]/(BENCHMARK_MU0*r^2*amplitude)
    end
    g["curve_coils"]=Dict("wire_radius_m"=>wire,"clearance_m"=>clearance,
        "helical_pitch_m"=>helical_pitch_fraction*radius,"count"=>count,"mode"=>mode,"current_A"=>I,
        "stations"=>stations,"spacing_fraction"=>spacing_fraction)
    clear_vacuum_sol_connection!(child)
end

function mutate_concept_mechanism(config,name::Symbol,component)
    child=deepcopy(config)
    if name==:shear
        child["transport"]["radial_model"]=component===nothing ? "local_gyro_bohm" : "classical_shear"
        component===nothing ? delete!(child,"radial_shear") : (child["radial_shear"]=deepcopy(component))
    elseif name in (:heat_engine,:direct_recovery_fraction)
        key=String(name)
        component===nothing ? delete!(child["plant"],key) : (child["plant"][key]=deepcopy(component))
    elseif name==:end_barrier
        component===nothing ? delete!(child["transport"],"end_barrier_V") :
            (child["transport"]["end_barrier_V"]=component)
    elseif name in (:beam,:rf,:impurity_lines)
        key=String(name)
        component===nothing ? delete!(child,key) : (child[key]=deepcopy(component))
    else
        throw(ArgumentError("unknown shell mechanism $name"))
    end
    retain_compatible_mechanism_modules!(child)
end

function concept_throat_transmission(config)
    g,run=config["geometry"],config["run"]
    if !haskey(g,"curve_coils")
        ratio=g["mirror_ratio"]
        return benchmark_throat_density_ratio(ratio)/ratio
    end
    geometry=benchmark_shell_geometry(g,get(run,"shell_edges_m",range(0,g["radius_m"];length=run["shells"]+1)))
    coil=shell_coil_coupling(g,geometry,concept_parallel_bulk(g,config["transport"]))
    open=coil.throat_per_speed .> 0
    # The normalized rate equals d/R for the symmetric straight flux tube.
    g["length_m"]*dot(geometry.volumes_m3,coil.throat_per_speed)/(2sum(geometry.volumes_m3[open]))
end

function concept_open_end_parents(recipient,donor)
    all(c->haskey(c,"dt_fuel") && !haskey(c,"radial_dynamics"),(recipient,donor)) || return nothing
    function roles(config)
        g=config["geometry"]
        bulk=concept_parallel_bulk(g,config["transport"])
        if g["metric"]=="toroidal"
            sol=get(config,"sol_two_zone",Dict())
            connected=bulk=="closed_field_core" && !isempty(sol) && haskey(config,"target") &&
                (get(g,"plasma_current_A",0)>0 || haskey(sol,"vacuum_open_connection") ||
                    (haskey(g,"curve_coils") && haskey(g,"toroidal_equilibrium") && vacuum_first_wall_radius(g)>g["radius_m"]))
            return (core=connected,end_zone=false)
        end
        g["metric"]=="cylindrical" || return (core=false,end_zone=false)
        core_radius=get(g,"closed_radius_m",0.0)
        open=bulk in ("gas_dynamic","open_shell_gas_dynamic") && 0<=core_radius<g["radius_m"]
        wall=get(g,"conserver_radius_m",0.0)
        flux=get(g,"conserver_flux_Wb",π*(wall^2-core_radius^2)*g["external_field_T"])
        reversed=get(g,"reversed_topology",false)===true && 0<core_radius &&
            haskey(config,"reversal_screen") && wall>g["radius_m"] && isfinite(flux) && flux>0
        (;core=open && reversed,end_zone=open)
    end
    a,b=roles(recipient),roles(donor)
    a.core && b.end_zone && return (recipient,donor)
    b.core && a.end_zone && return (donor,recipient)
    nothing
end

function mirror_flux_tube_profile(donor)
    g=donor["geometry"]
    n=64
    if !haskey(g,"curve_coils")
        ratio=g["mirror_ratio"]
        isfinite(ratio) && ratio>=1 || throw(DomainError(ratio,"invalid mirror throat ratio"))
        return [1+(ratio-1)*z^2 for z in range(-1.0,1.0;length=n+1)]
    end
    segments=Physics.prepare_coil_point_field(shell_curve_coils(g))
    field=[norm(Physics.coil_point_magnetic_field(segments,(0.0,0.0,z)))
        for z in range(-g["length_m"]/2,g["length_m"]/2;length=n+1)]
    all(b->isfinite(b) && b>0,field) || throw(DomainError(field,"mirror flux tube has a field null"))
    mid=field[n÷2+1]
    min(maximum(view(field,1:n÷2)),maximum(view(field,n÷2+2:n+1)))>mid ||
        throw(DomainError(mid,"mirror donor needs two throats around the upstream section"))
    field./mid
end

function compose_toroidal_open_region(core,donor)
    child=deepcopy(core)
    # Normalized donor field shape is transported, while the toroidal core
    # supplies the upstream flux, pressure and collector connection length.
    # The host continues to meter the entire SOL power at its own boundaries.
    child["sol_two_zone"]["mirror_flux_tube"]=mirror_flux_tube_profile(donor)
    gap="The open mirror flux tube is a reduced parallel conduction model. Independently trace the coupled field and check pressure, momentum and strike footprints."
    gaps=get!(child["case"],"model_gaps",String[])
    gap in gaps || push!(gaps,gap)
    child
end

function compose_plasma_concepts(recipient,donor)
    parents=concept_open_end_parents(recipient,donor)
    parents===nothing && throw(ArgumentError("open-end composition needs a connected closed core and compatible stationary mirror end"))
    core,end_region=parents
    cg=core["geometry"]
    if cg["metric"]=="toroidal"
        child=compose_toroidal_open_region(core,end_region)
        return retain_compatible_mechanism_modules!(child;inherited=get(end_region,"mechanism_modules",[]))
    end
    eg,et=end_region["geometry"],end_region["transport"]
    child=mutate_concept_topology(core,:reversed_open)
    g,t=child["geometry"],child["transport"]
    g["closed_radius_m"]=get(cg,"closed_radius_m",cg["radius_m"])
    g["radius_m"]=g["closed_radius_m"]+0.5eg["radius_m"]
    g["length_m"]=max(get(cg,"length_m",0.0),eg["length_m"])
    g["mirror_ratio"]=get(eg,"mirror_ratio",18.0)
    # Preserve the closed-core flux at the separatrix and regenerate donor
    # windings at that field scale through the ordinary coil constructor.
    g["external_field_T"]=cg["external_field_T"]
    # At matched sound speed and mirror ratio the sonic loss frequency
    # scales as 1/L. Integrated fuel and enthalpy loads then scale with
    # the upstream annular area, not the entire end-zone volume.
    donor_inner=get(eg,"closed_radius_m",0.0)
    annulus=g["radius_m"]^2-g["closed_radius_m"]^2
    ratio=annulus/(eg["radius_m"]^2-donor_inner^2)
    donor_feed=end_region["dt_fuel"]["open_particles_per_species_s"]
    # Transfer the existing upstream density scale using the new end's
    # sonic throughput per area. Meter donor heat at its own energy per pair.
    if donor_feed>0
        old_annulus=cg["radius_m"]^2-g["closed_radius_m"]^2
        transmission=concept_throat_transmission(end_region)/concept_throat_transmission(core)
        feed_limit=core["dt_fuel"]["open_particles_per_species_s"]*annulus/old_annulus*transmission
        ratio=min(ratio,feed_limit/donor_feed)
    end
    child["dt_fuel"]["open_particles_per_species_s"]=ratio*donor_feed
    p,ep=child["plasma"],end_region["plasma"]
    donor_wall=get(get(ep,"open_shell_profile",Dict()),"reference_wall_density_m3",
        ep["axis_density_m3"]*ep["edge_density_fraction"])
    interface_density=get(p,"closed_mean_density_m3",p["axis_density_m3"])*p["edge_density_fraction"]
    # Continue the core edge values through the separatrix and relax toward
    # the donor's dilute end state over the new annulus, in the existing
    # continuous exponential profile. The vacuum field is shared across it.
    wall_density=min(donor_wall,0.95interface_density)
    p["open_shell_profile"]=Dict("reference_wall_density_m3"=>wall_density,
        "temperature_floor_eV"=>min(p["initial_electron_edge_eV"],p["initial_ion_edge_eV"],
            ep["initial_electron_edge_eV"],ep["initial_ion_edge_eV"]))
    inner,outer=g["closed_radius_m"],g["radius_m"]
    # Keep one open shell across the initial density scale height so the
    # core-to-end thermal resistance resolves the transition.
    interface_width=(outer-inner)/max(2,log(interface_density/wall_density))
    child["run"]["shells"]=4
    child["run"]["shell_edges_m"]=[0.0,0.5inner,inner,inner+interface_width,outer]
    core_edges=[0.0,g["closed_radius_m"]]
    core_scale=sum(benchmark_shell_geometry(g,core_edges).volumes_m3)/
        sum(benchmark_shell_geometry(cg,core_edges).volumes_m3)
    child["dt_fuel"]["particles_per_species_s"]*=core_scale
    if haskey(child,"rf")
        child["rf"]["power_W"]*=core_scale
    end
    donor_rf=get(end_region,"end_rf",iszero(donor_inner) ? get(end_region,"rf",nothing) : nothing)
    if donor_rf!==nothing
        child["end_rf"]=deepcopy(donor_rf)
        child["end_rf"]["power_W"]*=ratio
        child["end_rf"]["center_m"]=(g["radius_m"]+g["closed_radius_m"])/2
        child["end_rf"]["footprint_m"]*=(g["radius_m"]-g["closed_radius_m"])/(eg["radius_m"]-donor_inner)
    end
    if haskey(end_region,"target")
        child["target"]=deepcopy(end_region["target"])
    end
    old_wall=cg["conserver_radius_m"]
    core_radius=g["closed_radius_m"]
    wall=max(old_wall,g["radius_m"]+old_wall-cg["radius_m"])
    old_ring=old_wall^2-core_radius^2
    old_flux=get(cg,"conserver_flux_Wb",π*old_ring*cg["external_field_T"])
    g["conserver_radius_m"]=wall
    g["conserver_flux_Wb"]=old_flux*(wall^2-core_radius^2)/old_ring
    child["reversal_screen"]=deepcopy(core["reversal_screen"])
    child["reversal_screen"]["separatrix_length_m"]=g["length_m"]
    for key in ("electron_end_energy_kTe","ion_end_energy_kTi","end_barrier_V","end_loss_closure")
        haskey(et,key) && (t[key]=et[key])
    end
    for key in ("radial_build","magnet_engineering","neutron_transport")
        haskey(eg,key) && !haskey(g,key) && (g[key]=deepcopy(eg[key]))
    end
    if haskey(end_region,"sol_two_zone")
        child["sol_two_zone"]=deepcopy(end_region["sol_two_zone"])
    end
    set_cylindrical_aperture!(g)
    for key in ("curve_coils","paraxial_open_line")
        haskey(eg,key) && (g[key]=deepcopy(eg[key]))
    end
    if haskey(eg,"curve_coils") && !haskey(eg["curve_coils"],"paths_m")
        winding=eg["curve_coils"]
        child=mutate_concept_coils(child;count=winding["count"],mode=winding["mode"],
            clearance_fraction=winding["clearance_m"]/eg["radius_m"],
            helical_pitch_fraction=winding["helical_pitch_m"]/eg["radius_m"],
            stations=get(winding,"stations",2),spacing_fraction=get(winding,"spacing_fraction",0.4),
            wire_radius_m=winding["wire_radius_m"])
    end
    haskey(end_region,"radial_shear") &&
        (child=mutate_concept_mechanism(child,:shear,end_region["radial_shear"]))
    for key in ("heat_engine","direct_recovery_fraction")
        haskey(end_region["plant"],key) && (child["plant"][key]=deepcopy(end_region["plant"][key]))
    end
    merge!(get!(child["case"],"constraint_model_gaps",Dict()),get(end_region["case"],"constraint_model_gaps",Dict()))
    retain_compatible_mechanism_modules!(child;inherited=[get(core,"mechanism_modules",[]);get(end_region,"mechanism_modules",[])])
end

"""Continuous design evolution in logarithmic SI coordinates, with topology fixed."""
function perturb_plasma_concept(config,rng::AbstractRNG;radius=0.12)
    0<radius<=0.25 || throw(ArgumentError("logarithmic proposal radius must lie in (0, 0.25]"))
    child=deepcopy(config)
    sample()=exp(radius*(2rand(rng)-1))
    g,p=child["geometry"],child["plasma"]
    scale=sample()
    for key in ("radius_m","major_radius_m","closed_radius_m","axial_exhaust_radius_m","conserver_radius_m","length_m")
        haskey(g,key) && (g[key]*=scale)
    end
    if haskey(child["run"],"shell_edges_m")
        child["run"]["shell_edges_m"].*=scale
    end
    g["external_field_T"]*=sample()
    p["axis_density_m3"]*=sample()
    if haskey(child,"dt_fuel")
        child["dt_fuel"]["particles_per_species_s"]*=sample()
    else
        child["fuel_mixture"]["particles_s"]*=sample()
    end
    for (driver,key) in (("rf","power_W"),("end_rf","power_W"),("beam","injected_power_W"))
        haskey(child,driver) && (child[driver][key]*=sample())
    end
    if haskey(g,"curve_coils")
        coil=g["curve_coils"]
        for key in ("clearance_m","helical_pitch_m","wire_radius_m")
            haskey(coil,key) && (coil[key]*=scale)
        end
        coil["current_A"]*=sample()
        if haskey(coil,"paths_m")
            for path in coil["paths_m"], vertex in path
                vertex .*= scale
            end
        end
    end
    child
end

"""Optimistic periodic limits. All isotope counts and shaft energies cover one period."""
function periodic_necessary_conditions(;feed_atoms,burn_atoms,pumped_atoms,recovery_upper,
        tbr_upper,turbomachinery_J,motor_shaft_J,generator_load_J)
    all(x->card_number(x) && x>=0,(feed_atoms,burn_atoms,pumped_atoms,tbr_upper,
        turbomachinery_J,motor_shaft_J,generator_load_J)) && card_number(recovery_upper) &&
        0<=recovery_upper<=1 || throw(ArgumentError("invalid periodic ports"))
    Dict("tritium_shortfall_atoms"=>feed_atoms-recovery_upper*pumped_atoms-tbr_upper*burn_atoms,
        "shaft_shortfall_J"=>generator_load_J-turbomachinery_J-motor_shaft_J)
end

function measured_period_limits(e)
    result=Dict{String,Float64}()
    upper=get(get(e,"joint_breeding",Dict()),"upper_bred_atoms_by_period",[])
    fuel=get(get(e,"tritium_cycle",Dict()),"phases",[])
    thermal=get(get(e,"thermal_cycle",Dict()),"phases",[])
    function periods(rows)
        [r for i in unique([p["cycle"] for p in rows])
            for r in ([p for p in rows if p["cycle"]==i],)
            if length(r)==4 && length(unique([p["phase"] for p in r]))==4 &&
            all(p["end_s"]>p["start_s"] for p in r) &&
            all(r[j]["end_s"]==r[j+1]["start_s"] for j in 1:3)]
    end
    for r in periods(fuel)
        i=first(r)["cycle"]
        1<=i<=length(upper) || continue
        demand=sum(p["feed_atoms"]-p["pumped_atoms"] for p in r)-upper[i]
        demand>get(result,"tritium_shortfall_atoms",-Inf) || continue
        result["tritium_shortfall_atoms"]=demand
        # Optimistic bound: even instantaneous full pump recovery leaves
        # this demand. Never infer actual processing yield from this bound.
        for key in ("feed_atoms","pumped_atoms","lost_atoms","burned_atoms","bred_atoms")
            delete!(result,key)
        end
        if all(p->all(k->haskey(p,k),("burned_atoms","lost_atoms","bred_atoms")),r)
            for key in ("feed_atoms","pumped_atoms","lost_atoms","burned_atoms","bred_atoms")
                result[key]=sum(p[key] for p in r)
            end
        end
    end
    for r in periods(thermal)
        services=[get(p,"services",Dict()) for p in r]
        all(s->haskey(s,"shaft_meters_J"),services) || continue
        for key in keys(first(services)["outputs_J"])
            startswith(key,"rotor/") || continue
            name=chopprefix(key,"rotor/")
            demand=sum(s["outputs_J"][key]-s["shaft_meters_J"]["motor_shaft/"*name]-
                s["shaft_meters_J"]["turbomachinery/"*name] for s in services)
            result["shaft_shortfall_J"]=max(get(result,"shaft_shortfall_J",-Inf),demand)
        end
    end
    result
end

# Keep measured violations separate from missing models and solver failures.
function exhaust_violations(parent)
    points=get(parent,"support",[])
    !isempty(points) && length(points)==length(get(parent,"support_plan",[])) &&
        all(s->s["status"]=="computed" && get(s,"relative_conservation_defect",Inf)<CONCEPT_CONSERVATION_LIMIT,points) ||
        return Dict{String,Any}()
    gaps=Dict{String,Any}()
    for (name,unit) in (("divertor_detachment_temperature","K"),("partially_detached_target_load","W/m^2"))
        row=get(get(parent,"constraints",Dict()),name,Dict())
        get(row,"status","")=="not_met" && get(row,"unit","")==unit &&
            get(row,"comparison","")=="<=" || continue
        span=get(row,"support_margin_span",[])
        limit=get(row,"threshold",nothing)
        finite_concept_value(limit) && limit>0 && !isempty(span) &&
            all(finite_concept_value,span) && minimum(span)<0 || continue
        gaps[name]=Dict("unit"=>unit,"excess"=>-minimum(span),"limit"=>limit,
            "scope"=>get(row,"support_scope","unknown"),"margin_lower"=>get(row,"margin_lower","unknown"),
            "margin_upper"=>get(row,"margin_upper","unknown"))
    end
    gaps
end

function exhaust_feedback_edit(cfg,parent,gaps,attempt)
    # Retain the physical support which actually sets the load, not a
    # synthetic combination of nominal area and worst-case temperature.
    samples=parent["support"]
    load="partially_detached_target_load"
    quantity=haskey(gaps,load) ? "peak_heat_flux_W_m2" : "target_temperature_K"
    all(s->finite_concept_value(get(get(s,"sol",Dict()),quantity,nothing)),samples) ||
        throw(ArgumentError("missing exhaust support measurement"))
    index=argmax([s["sol"][quantity] for s in samples])
    sol=samples[index]["sol"]
    all(k->finite_concept_value(get(sol,k,nothing)),("exhaust_power_W","radiated_fraction",
        "target_area_m2","peak_heat_flux_W_m2","target_temperature_K")) &&
        sol["exhaust_power_W"]>0 && sol["target_area_m2"]>0 && haskey(cfg,"sol_two_zone") ||
        throw(ArgumentError("no resolved exhaust power and footprint"))
    coords=concept_coordinates(cfg)
    child=deepcopy(cfg)
    steps=Dict{String,Any}[]
    for name in sort!(collect(keys(gaps)))
        gap=gaps[name]
        # For the untraced toroidal Eich footprint, lambda_q scales as
        # Bp^-1.19. Change Ip through the common editor, not the area or
        # expansion factor. The re-solve must pay current drive and recheck
        # the field, Eich domain, q, beta, density and engineering limits.
        step=min(.25,log1p(gap["excess"]/gap["limit"]))
        if gap["unit"]=="W/m^2" && :plasma_current in coords &&
                cfg["geometry"]["metric"]=="toroidal" && cfg["transport"]["bulk"]=="closed_field_core" &&
                haskey(cfg,"current_drive") && !haskey(cfg,"current_free_transport") &&
                haskey(cfg,"target") && all(in(coords),(:field,:fuel)) &&
                !haskey(cfg,"l5_verification") && !haskey(cfg["target"],"open_field_surface")
            # Preserve the geometric q scale (Bt/Ip) and the nominal
            # Greenwald fraction (n/Ip). Actual equilibrated profiles,
            # coil burden and beta still come from a fresh coupled solve.
            for key in (:plasma_current,:field,:fuel)
                child=step_concept_coordinate(child,key,-step;preserve_engineering_limits=true)
                push!(steps,Dict("coordinate"=>string(key),"log_step"=>-step))
            end
        else
            choices=filter(in(coords),[:sol_seeding,:heating,:sol_neutral_density])
            isempty(choices) && continue
            key=choices[mod1(attempt+1,length(choices))]
            any(s->s["coordinate"]==string(key),steps) && continue
            key==:heating && (step=-step)
            child=step_concept_coordinate(child,key,step;preserve_engineering_limits=true)
            push!(steps,Dict("coordinate"=>string(key),"log_step"=>step))
        end
    end
    isempty(steps) && throw(ArgumentError("no compatible exhaust design coordinate"))
    child=rebuild_sol_installation(cfg,child)
    info=Dict{String,Any}("change"=>"non_structural","coordinate_steps"=>steps,
        "feedback_reasons"=>sort!(collect(keys(gaps))),"feedback_gaps"=>gaps,
        "parent_exhaust"=>sol,"parent_support_index"=>index,"parent_meters"=>samples[index]["metered"])
    if haskey(gaps,load)
        # With the installed footprint held fixed, at least this much
        # arriving power must take a different path. Never book it as lost.
        info["fixed_footprint_relief_W"]=max(0.,sol["peak_heat_flux_W_m2"]-gaps[load]["limit"])*sol["target_area_m2"]
    end
    (;child,info)
end

function necessary_escape_conditions(parent;exhaust=false)
    ratio=0.
    for row in get(parent,"support",[])
        get(row,"status","")=="solve_failed" || continue
        for reason in get(row,"sol_rejected_trials",String[])
            hit=match(r"SOL sheath floor: lower_W=([0-9.eE+-]+) input_W=([0-9.eE+-]+)",reason)
            hit===nothing && continue
            floor,power=tryparse.(Float64,hit.captures)
            if floor!==nothing && power!==nothing && isfinite(floor) && 0<power<floor
                ratio=max(ratio,floor/power)
            end
        end
    end
    limits=haskey(parent,"reactor_operation_evidence") ?
        measured_period_limits(parent["reactor_operation_evidence"]) :
        get(parent,"periodic_necessary_conditions",Dict())
    inventory=get(limits,"tritium_shortfall_atoms",0.)>0
    shaft=get(limits,"shaft_shortfall_J",0.)>0
    gaps=exhaust && !(ratio>1 || inventory || shaft) ? exhaust_violations(parent) : nothing
    ratio>1 || inventory || shaft || (gaps!==nothing && !isempty(gaps)) || return nothing
    (;ratio,limits,inventory,shaft,gaps)
end

# For a fully open D/T column the source feeds two ions and roughly two
# electrons per pair. Price their end enthalpies at the existing reservoir
# temperature. This proposes an operating point only: the coupled solve
# still measures both radial signs, radiation, domain and detachment.
function open_end_drive_proposal(cfg,required,attempt)
    t=cfg["transport"]
    get(t,"end_loss_closure","")=="pitch_angle_scattering" &&
        t["bulk"]=="gas_dynamic" && get(t,"outer","")=="conducting_reservoir" &&
        haskey(cfg,"rf") && !haskey(cfg,"end_rf") && !haskey(cfg,"beam") &&
        !haskey(cfg,"radial_dynamics") && isempty(get(cfg,"mechanism_modules",[])) || return nothing
    rf=cfg["rf"]
    f=get(rf,"ion_power_fraction",0.)
    coupled=1-get(rf,"outside_core_fraction",0.)
    source=cfg["dt_fuel"]["open_particles_per_species_s"]
    T=cfg["plasma"]["reservoir_eV"]
    0<f<1 && 0<coupled<=1 && min(T,source,rf["power_W"])>0 || return nothing
    # Probe beyond the local single-coordinate radius without changing the
    # initial density scale or a hardware limit. Keep this redesign explicit.
    fuel_step=clamp(2required,.5,1.)-.05mod(attempt,5)
    feed=source*exp(fuel_step)
    share=max(t["ion_end_energy_kTi"]/f,t["electron_end_energy_kTe"]/(1-f))
    estimate=2feed*BENCHMARK_EV*T*share/coupled
    power=max(rf["power_W"],estimate*exp(.1+.025mod(attempt,6)))
    all(isfinite,(feed,power)) || throw(ArgumentError("invalid open-end feed or installed RF proposal"))
    child=deepcopy(cfg)
    child["dt_fuel"]["open_particles_per_species_s"]=feed
    child["rf"]["power_W"]=power
    (;child,feed,power,estimate)
end

function necessary_escape_edit(cfg,parent,attempt;exhaust=false)
    conditions=necessary_escape_conditions(parent;exhaust)
    conditions===nothing && return nothing
    conditions.gaps===nothing || return exhaust_feedback_edit(cfg,parent,conditions.gaps,attempt)
    (;ratio,limits,inventory,shaft)=conditions
    delta=.10+.025mod(attempt,6)
    coords=concept_coordinates(cfg)
    steps=Pair{Symbol,Float64}[]
    installed=get(get(get(cfg,"l5_verification",Dict()),"design_basis",Dict()),"schema","")=="axial_installed_engineering_v1"
    # The open source also powers the sheath. On the installed scattering
    # branch, paired log perturbations gave -d log(floor/input)/d log(S)
    # near 0.17. This is a proposal scale only, never a feasibility test.
    opened=ratio>1 && :open_fuel in coords && haskey(cfg,"sol_two_zone") &&
        concept_parallel_bulk(cfg["geometry"],cfg["transport"]) in ("gas_dynamic","open_shell_gas_dynamic")
    required=opened ? log(ratio)/.17 : 0.
    # A sheath power deficit provides no lower bound on collisionality.
    # Preserve the loss model and its domain. Distinct retries trade paid RF
    # against feed within the same coordinate limits.
    loaded=opened && installed && required>.25 && !inventory
    drive=loaded && !shaft ? open_end_drive_proposal(cfg,required,attempt) : nothing
    if drive!==nothing
        child=rebuild_sol_installation(cfg,drive.child)
        info=Dict{String,Any}("change"=>"non_structural","parent_periodic_necessary_conditions"=>limits,
            "sheath_excess_ratio"=>ratio,"end_loss_closure"=>child["transport"]["end_loss_closure"],
            "open_end_drive"=>Dict("feed_per_species_s"=>drive.feed,"rf_power_W"=>drive.power,
                "reservoir_enthalpy_rf_estimate_W"=>drive.estimate))
        return (;child,info)
    end
    if inventory || (ratio>1 && !opened)
        for key in (:open_fuel,:fuel)
            key in coords && push!(steps,key=>-delta)
        end
    elseif opened
        fuel_step=loaded ? .25-.025mod(attempt,6) : clamp(1.1required,.05,.25)
        push!(steps,:open_fuel=>fuel_step)
    end
    if ratio>1
        :heating in coords && push!(steps,:heating=>(loaded ? .25 : clamp(log(ratio),delta,.25)))
        !installed && :collector in coords && haskey(cfg,"sol_two_zone") &&
            !haskey(cfg["sol_two_zone"],"vacuum_open_connection") && push!(steps,:collector=>delta)
    end
    child=if isempty(steps)
        deepcopy(cfg)
    elseif length(steps)==1
        step_concept_coordinate(cfg,first(steps)...;preserve_engineering_limits=true)
    else
        step_concept_coordinates(cfg,steps;preserve_engineering_limits=true)
    end
    if installed
        child=rebuild_sol_installation(cfg,child)
    else
        delete!(child,"hifi_observations")
    end
    if shaft
        loops=get(get(get(child,"l5_verification",Dict()),"service_initialization",Dict()),"loops",Dict())
        for loop in values(loops)
            loop["generator_shaft_load_W"]*=exp(-delta)
        end
        if isempty(loops) && :heating in coords && ratio<=1
            push!(steps,:heating=>delta)
            child=step_concept_coordinate(child,:heating,delta;preserve_engineering_limits=true)
            installed && (child=rebuild_sol_installation(cfg,child))
        elseif !isempty(loops)
            if installed
                controls=get(child,"l5_controls",Dict())
                if haskey(controls,"service_initialization")
                    controls["service_initialization"]=deepcopy(child["l5_verification"]["service_initialization"])
                end
                child["l5_verification"]["design_basis"]["installation_sha256"]=axial_installation_digest(child)
            end
            push!(steps,:generator_shaft_load=>-delta)
        end
    end
    child==cfg && throw(ArgumentError("no compatible escape from violated necessary condition"))
    info=Dict{String,Any}("change"=>"non_structural","parent_periodic_necessary_conditions"=>limits,
        "coordinate_steps"=>[Dict("coordinate"=>string(k),"log_step"=>v) for (k,v) in steps])
    ratio>1 && (info["sheath_excess_ratio"]=ratio)
    opened && (info["end_loss_closure"]=get(child["transport"],"end_loss_closure","gas_dynamic"))
    (;child,info)
end
