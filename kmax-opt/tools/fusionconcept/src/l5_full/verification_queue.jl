const VERIFICATION_SOURCE_DIGEST=Ref{String}()
function verification_environment_digest()
    F=FusionConceptStage01
    if !isassigned(VERIFICATION_SOURCE_DIGEST)
        sources=convergence_code_hashes(dirname(dirname(@__DIR__)))
        VERIFICATION_SOURCE_DIGEST[]=F.discovery_contract_digest(sources)
    end
    F.discovery_contract_digest(Dict("julia_version"=>string(VERSION),"sources"=>VERIFICATION_SOURCE_DIGEST[],
        "manifest"=>bytes2hex(open(sha256,F.HIFI_REVIEW_MANIFEST)),
        "nuclear_index"=>bytes2hex(open(sha256,joinpath(Neutronics.processed_library_directory(),"library.toml")))))
end

function from_hifi_verification_bundle(bundle::AbstractDict;fidelity::Int=1)
    F=FusionConceptStage01
    fidelity>=1 || throw(ArgumentError("positive verification fidelity required"))
    get(bundle,"schema","")=="fusionconcept-hifi-verification/1" && get(bundle,"units","")=="SI" ||
        throw(ArgumentError("unsupported mainline verification bundle"))
    geometry=get(bundle,"geometry",Dict())
    paths=get(geometry,"winding_paths",[])
    coils=F.CurveCoil[]
    for path in paths
        vertices=stack(path["vertices_m"])
        push!(coils,F.CurveCoil(vertices;current_A=path["current_A"],radius_m=path["winding_core_radius_m"]))
    end
    missing=String.(get(bundle,"missing_inputs",[]))
    isempty(coils) && push!(missing,"winding_paths")
    config=get(bundle,"candidate_configuration",nothing)
    fingerprint=get(bundle,"concept_fingerprint",nothing)
    fuel=get(bundle,"fuel_reactions",Dict())
    if config!==nothing
        F.discovery_contract_digest(config)==fingerprint || throw(ArgumentError("bundle candidate configuration digest differs"))
        declared=Dict(k=>v for (k,v) in config["geometry"] if k!="curve_coils")
        exported=Dict(k=>v for (k,v) in geometry if k!="winding_paths")
        declared==exported || throw(ArgumentError("bundle geometry differs from its candidate declaration"))
        haskey(config,"fuel_mixture") && haskey(config,"dt_fuel") &&
            throw(ArgumentError("ambiguous candidate fuel declarations"))
        fuel_key=haskey(config,"fuel_mixture") ? "fuel_mixture" : "dt_fuel"
        haskey(config,fuel_key) && get(fuel,fuel_key,nothing)==config[fuel_key] &&
            !haskey(fuel,fuel_key=="dt_fuel" ? "fuel_mixture" : "dt_fuel") ||
            throw(ArgumentError("bundle fuel differs from its candidate declaration"))
        if !isempty(coils)
            original=F.shell_curve_coils(config["geometry"])
            F.winding_geometry_identity(F.canonical_winding.(original))==F.winding_geometry_identity(F.canonical_winding.(coils)) ||
                throw(ArgumentError("bundle winding paths differ from the candidate configuration"))
        end
    else
        fingerprint===nothing || throw(ArgumentError("a scoped bundle needs its candidate configuration"))
        push!(missing,"candidate_configuration")
    end
    fuel_data=get(fuel,"fuel_mixture",get(fuel,"dt_fuel",nothing))
    fuel_data===nothing && throw(ArgumentError("bundle has no fuel declaration"))
    if haskey(fuel,"fuel_mixture")
        fuel_data isa AbstractDict && haskey(fuel_data,"channels") && haskey(fuel_data,"number_fractions") ||
            throw(ArgumentError("mixture requires declared channels and number fractions"))
        !haskey(fuel,"dt_fuel") || throw(ArgumentError("ambiguous fuel declarations"))
    end
    applicable=fuel_applicability(fuel_data)
    applicable.applicable && get(fuel,"neutron_source_in_declared_channels",true)!==true &&
        throw(ArgumentError("D–T verification requires its neutron source"))
    metric=get(geometry,"metric","")
    metric in ("cylindrical","toroidal") || push!(missing,"confinement_topology")
    haskey(geometry,"radius_m") || push!(missing,"confinement_radius")
    haskey(geometry,metric=="toroidal" ? "major_radius_m" : "length_m") || push!(missing,"confinement_length")
    task_key=get(bundle,"task",nothing)
    comparison_task=config===nothing ? nothing : F.concept_task_from_key(task_key,config)
    (;applicable=applicable.applicable,reason=applicable.reason,fuel=applicable.fuel,
        id=String(bundle["candidate_id"]),fingerprint,config,task_key,comparison_task,fidelity,geometry,coils,
        equilibrium=get(bundle,"equilibrium",Dict()),profiles=get(bundle,"terminal_profiles",Dict()),
        temperatures=get(bundle,"temperatures",Dict()),sol=get(bundle,"sol",Dict()),winding_loads=get(bundle,"winding_loads",Dict()),missing=unique(missing))
end

function sample_l5_oracle(request::AbstractDict;deadline::Real=Inf)
    budget_error()=ArgumentError("L5 verification budget exceeded during oracle sampling")
    time()<deadline || throw(budget_error())
    F=FusionConceptStage01
    id=request["oracle_id"]
    oracle=F.registered_oracle_record(id)
    sol=id=="l5_edge_burn_sol" && request["target"]=="shell_sol_radiated_fraction"
    gk=id=="l5_gyrokinetic_transport" && request["target"]=="shell_shear_suppressed_diffusivity"
    sol || gk ||
        throw(ArgumentError("this L5 Oracle supplies physical attachments or needs a declared solver profile"))
    cases=get(request,"l5_calibration_cases",[])
    holdouts=get(request,"l5_holdout_cases",[])
    length(cases)>=(gk ? 4 : 2) && length(holdouts)>=(gk ? 4 : 3) ||
        throw(ArgumentError("independent L5 calibration and holdout cases are required"))
    control_key=gk ? "l5_gk_controls" : "l5_sol_controls"
    # Validate physical disjointness before executing any expensive samples.
    function physical_digest(row)
        controls=row[control_key]
        relevant=deepcopy(controls)
        for key in ("si_ports",)
            ports=get(relevant,key,nothing)
            ports===nothing && continue
            if sol
                filter!(p->first(p) in ("mass","fz","rad_length","T","L"),ports)
            else
                delete!(ports,"gb") # Fit scale does not change the GK solve.
            end
        end
        F.discovery_contract_digest(relevant)
    end
    allunique(physical_digest(row) for row in [cases;holdouts]) ||
        throw(ArgumentError("L5 calibration and holdout reuse physical inputs"))
    started=time_ns()
    function run_case(row)
        time()<deadline || throw(budget_error())
        sample=sol ? l5_sol_sample(row) : l5_gk_sample(row)
        result=Dict("inputs"=>row["inputs"],"expected"=>sample.expected,"solver_residual"=>sample.residual,
            "physical_input_sha256"=>physical_digest(row))
        if gk
            result["neoclassical_diffusivity_m2_s"]=sample.neoclassical
            result["turbulent_diffusivity_m2_s"]=sample.turbulent
        end
        result
    end
    inputs=[cases;holdouts]
    rows=if Threads.nthreads()>1
        results=Vector{Dict{String,Any}}(undef,length(inputs))
        errors=Vector{Any}(nothing,length(inputs))
        expired=Threads.Atomic{Bool}(false)
        Threads.@threads for i in eachindex(inputs)
            expired[] && continue
            if time()>=deadline
                expired[]=true
                continue
            end
            try
                results[i]=run_case(inputs[i])
            catch err
                errors[i]=err
            end
        end
        expired[] && throw(budget_error())
        failure=findfirst(!isnothing,errors)
        failure===nothing || throw(errors[failure])
        results
    else
        run_case.(inputs)
    end
    time()<deadline || throw(budget_error())
    calibration=rows[1:length(cases)]
    holdout=rows[length(cases)+1:end]
    allunique(r["physical_input_sha256"] for r in rows) || throw(ArgumentError("L5 calibration and holdout reuse physical inputs"))
    certificate=Dict("solver"=>id,"oracle_code_sha256"=>oracle["code_sha256"],
        "rows_sha256"=>F.discovery_contract_digest(Dict("calibration"=>calibration,"holdout"=>holdout)),
        "request_sha256"=>F.discovery_contract_digest(request))
    Dict("schema"=>"fusionconcept_oracle_truth_v1","status"=>"computed","oracle_id"=>id,"oracle"=>oracle,
        "target"=>request["target"],"sampling_profile"=>get(request,"sampling_profile",""),
        "benchmark"=>Dict("status"=>"passed","scope"=>"Independent conservation residual on every declared L5 sample"),
        "certificate"=>certificate,"calibration"=>calibration,"holdout"=>holdout,"seconds"=>(time_ns()-started)/1e9)
end

function orbit_screen_dimension(g)
    metric=get(g,"metric",nothing)
    metric in ("cylindrical","toroidal") || throw(ArgumentError("unsupported orbit topology"))
    r=g["radius_m"]
    dimension=g[metric=="toroidal" ? "major_radius_m" : "length_m"]
    all(FusionConceptStage01.card_number,(r,dimension)) && r>0 &&
        dimension>(metric=="toroidal" ? r : 0) || throw(ArgumentError("invalid orbit domain"))
    dimension
end

function orbit_screen_input_digest(design,orbit_steps)
    g=design.geometry
    dimension=orbit_screen_dimension(g)
    windings=[(;vertices_m=collect.(eachcol(c.vertices_m)),c.current_A,c.radius_m) for c in design.coils]
    FusionConceptStage01.discovery_contract_digest(Receipts.portable_mhd((;metric=g["metric"],radius_m=g["radius_m"],
        dimension_m=dimension,prompt_loss_limit=get(g,"prompt_loss_limit",.5),orbit_steps,windings)))
end

function screening_orbits(design;orbit_steps::Int=64)
    C=GK.Coils
    g=design.geometry
    radius=g["radius_m"]
    toroidal=g["metric"]=="toroidal"
    dimension=orbit_screen_dimension(g)
    region=toroidal ? C.TorusRegion(dimension,radius) : C.CylinderRegion(radius,dimension/2)
    winding=[C.Winding(c.vertices_m,c.current_A,c.radius_m) for c in design.coils]
    native=C.prepare_field(winding)
    field_min,field_max=Inf,0.0
    function field(x)
        B=GK.magnetic_field_only(native,x)
        strength=norm(B)
        field_min=min(field_min,strength)
        field_max=max(field_max,strength)
        B
    end
    species=C.ALPHA_3P5MEV
    speed=C.particle_speed(species)
    launches=C.ParticleState[]
    for r in (0.25radius,0.55radius), azimuth in (0.,π/2), (i,pitch) in pairs((-0.85,-0.45,0.,0.45,0.85))
        ρ=toroidal ? g["major_radius_m"]+r : r
        source=(ρ*cos(azimuth),ρ*sin(azimuth),0.)
        B=collect(field(source))
        direction=norm(B)>0 ? normalize(B) : [0.,0.,1.]
        axis=zeros(3);axis[argmin(abs.(direction))]=1.
        perpendicular=normalize(cross(direction,axis))
        phase=2π*mod(i*(sqrt(5.)-1)/2+azimuth/(2π),1.)
        velocity=speed*(pitch*direction+sqrt(1-pitch^2)*
            (cos(phase)*perpendicular+sin(phase)*cross(direction,perpendicular)))
        push!(launches,C.ParticleState(source,Tuple(velocity)))
    end
    # Common transit window, even in weak fields. Increase numerical work with
    # the measured launch gyrofrequency instead of shortening that physical window.
    duration=3radius/speed
    steps=clamp(ceil(Int,min(8192.,duration*species.charge_C*field_max/(0.035species.mass_kg))),orbit_steps,max(8192,orbit_steps))
    step=duration/steps
    coarse_lost=fine_lost=paired=unresolved=0
    drift=gyro=0.
    pairs_lost=Vector{Bool}[]
    for launch in launches
        coarse=C.boris_orbit(field,species,launch,region;dt=step,steps,sphere_tracing=true)
        fine=C.boris_orbit(field,species,launch,region;dt=step/2,steps=2steps,sphere_tracing=true)
        push!(pairs_lost,[coarse.lost,fine.lost,coarse.unresolved || fine.unresolved])
        coarse_lost+=coarse.lost
        fine_lost+=fine.lost
        paired+=coarse.lost!=fine.lost
        unresolved+=coarse.unresolved || fine.unresolved
        drift=max(drift,coarse.max_energy_drift,fine.max_energy_drift)
        gyro=max(gyro,coarse.max_gyro_step,fine.max_gyro_step)
    end
    n=length(launches)
    lower=first(C.boris_wilson(min(coarse_lost,fine_lost),n))
    upper=last(C.boris_wilson(min(n,max(coarse_lost,fine_lost)+unresolved),n))
    threshold=get(g,"prompt_loss_limit",0.50)
    isfinite(threshold) && 0<threshold<1 || throw(ArgumentError("prompt alpha loss limit must lie in (0,1)"))
    Dict{String,Any}("particles_launched"=>n,"duration_s"=>duration,
        "coarse_steps"=>steps,"paired_loss_flags"=>pairs_lost,
        "orbit_domain"=>toroidal ? "circular_torus" : "cylinder",
        "launch_position_m"=>[collect(p.position) for p in launches],
        "launch_velocity_m_s"=>[collect(p.velocity) for p in launches],
        "sampled_field_min_T"=>field_min,"sampled_field_max_T"=>field_max,
        "maximum_energy_drift"=>drift,"energy_drift_margin"=>1e-10-drift,
        "coarse_lost_count"=>coarse_lost,"fine_lost_count"=>fine_lost,
        "loss_count_disagreement"=>abs(coarse_lost-fine_lost),"paired_disagreements"=>paired,
        "unresolved_pairs"=>unresolved,"maximum_gyro_step"=>gyro,
        "resolved"=>unresolved==0 && drift<1e-10 && paired<=1 && gyro<=0.08,
        "prompt_loss_limit"=>threshold,"prompt_loss_fraction"=>fine_lost/n,
        "prompt_loss_lower"=>lower,"prompt_loss_upper"=>upper)
end

function l5_attachment_record(design,oracle_id,target,evidence,error)
    F=FusionConceptStage01
    digest=F.discovery_contract_digest(evidence)
    record=Dict{String,Any}("schema"=>F.HIFI_ATTACHMENT_SCHEMA,"id"=>oracle_id*"_"*first(design.fingerprint,12)*"_"*first(digest,8),
        "kind"=>"hifi_attachment_record","category"=>target,"candidate_id"=>design.id,
        "l5_fidelity"=>(target=="alpha_orbit_confinement" ? 1 : get(design,:fidelity,0)),
        "concept_fingerprint"=>design.fingerprint,"oracle"=>F.registered_oracle_record(oracle_id),
        "model_error"=>error,"evidence"=>evidence,"evidence_sha256"=>digest)
    label=get(get(get(design,:config,Dict()),"case",Dict()),"id",nothing)
    label isa String && (record["input_case_label"]=label)
    mission=get(design,:comparison_task,nothing)
    if mission!==nothing
        record["mainline_task_sha256"]=F.concept_task_digest(mission,design.config)
        record["id"]*="_"*first(record["mainline_task_sha256"],12)
    end
    record
end

function l5_winding_engineering_evidence(plant)
    stress_row=argmin(w->w.support_yield_margin,plant.windings)
    strain_row=argmin(w->w.strain_margin/(w.winding_elastic_strain_peak+w.strain_margin),plant.windings)
    material=findfirst(==(:support),stress_row.sweep.region)
    stress=stress_row.support_peak_von_mises_Pa
    strain=strain_row.winding_elastic_strain_peak
    Dict("magnet_support_von_mises_Pa"=>Dict("unit"=>"Pa","worst_value"=>stress,
            "threshold"=>stress_row.materials[material].yield_Pa),
        "magnet_winding_elastic_strain"=>Dict("unit"=>"1","worst_value"=>strain,
            "threshold"=>strain+strain_row.strain_margin))
end

function l5_plant_engineering_evidence(checked,coupled,design)
    plant=checked.plant
    bounds=l5_winding_engineering_evidence(plant)
    cells=coupled.plant.thermal_cell_regions
    is_wall(i)=checked.assembly.region_roles[cells[i]]==:first_wall
    wall=plant.wall
    points=filter(p->is_wall(wall.solid.thermal_cells[p.element]),wall.stress.points)
    isempty(points) && throw(ArgumentError("no first-wall HEX8 stress points were recorded"))
    wall_point=argmax(p->p.von_mises_Pa/coupled.plant.parameters.wall_model.materials[p.element].yield_Pa,points)
    wall_material=coupled.plant.parameters.wall_model.materials[wall_point.element]
    wall_material_name(i)=checked.assembly.geometry.regions[cells[i]].material
    bounds["l5_first_wall_von_mises_Pa"]=Dict("unit"=>"Pa","worst_value"=>wall_point.von_mises_Pa,
        "threshold"=>wall_material.yield_Pa,"material"=>wall_material_name(wall.solid.thermal_cells[wall_point.element]))
    wall_cells=findall(is_wall,eachindex(cells))
    limits=Dict(w.name=>last(w.bounds_K) for w in plant.temperature_windows)
    wall_limit(i)=limits[wall_material_name(i)]
    peak=argmax(i->plant.thermal.temperature_K[i]/wall_limit(i),wall_cells)
    bounds["l5_first_wall_peak_temperature_K"]=Dict("unit"=>"K",
        "worst_value"=>plant.thermal.temperature_K[peak],"threshold"=>wall_limit(peak),"material"=>wall_material_name(peak))
    reference=hasproperty(coupled,:envelope_provenance)
    bounds["l5_divertor_peak_heat_flux"]=Dict("unit"=>"W/m^2","worst_value"=>checked.burn.target_heat_flux_W_m2,
        "threshold"=>design.config["target"]["rating_W_m2"])
    if reference
        for name in (FusionConceptStage01.HIFI_REFERENCE_WALL_BOUNDS...,
                     "magnet_support_von_mises_Pa","magnet_winding_elastic_strain")
            bounds[name]["envelope_sha256"]=coupled.envelope_sha256
            bounds[name]["envelope_provenance"]=coupled.envelope_provenance
        end
        for name in FusionConceptStage01.HIFI_REFERENCE_WALL_BOUNDS
            bounds[name]["reference_envelope"]=true
        end
    end
    refinement=checked.winding_refinement
    refined=design.fidelity==3 && refinement!==nothing && !reference
    if refined
        bounds["magnet_support_von_mises_Pa"]["maximum_grid_difference"]=maximum(r->r.support_stress_grid_delta_Pa,refinement)
        bounds["magnet_winding_elastic_strain"]["maximum_grid_difference"]=maximum(r->r.elastic_strain_grid_delta,refinement)
    end
    error=Dict{String,Any}("status"=>"unknown",
        "basis"=>(refined ? "Two winding grids measure discretization sensitivity; the physical model error is unquantified" :
            "Same-case finite-window HEX8, thermal and target values with unquantified model error"))
    bounds,error
end

function neutral_review_observation(comparison)
    input=get(comparison,"original_shell_fuel_input",nothing)
    input===nothing && return nothing
    drives=get(input,"drives",Dict())
    haskey(drives,"declared_external_SOL_neutral_particles_s") || return nothing
    diff=comparison["window_differences"]
    window=diff["l5_window"]
    gas=get(drives,"atomic_gas",nothing)
    closed=drives["closed_valve"]
    !closed && (gas===nothing || get(gas,"model",nothing)!="finite_neutral_inventory") && return nothing
    input["same_task_inputs_verified"]===true || throw(ArgumentError("unverified neutral inputs"))
    out=Dict{String,Any}("start_s"=>window["start_s"],"end_s"=>window["end_s"],
        "closed_valve"=>closed,"peak_atoms_s"=>drives["declared_external_SOL_neutral_particles_s"],
        "edge_neutral_gas_particles_s"=>input["edge_neutral_gas_particles_s"],
        "edge_neutral_gas_J"=>window["boundary_J"]["edge_neutral_gas"])
    out["meter_steps"]=map(input["step_observations"]) do step
        ports=step["particle_ports"]
        meter=Dict{String,Any}("start_s"=>step["time_start_s"],"end_s"=>step["time_end_s"],
            "ionized_atoms"=>ports["edge_neutral_gas"][1:2],"enthalpy_J"=>step["boundary_J"]["edge_neutral_gas"])
        if !closed
            meter["cx_net_ions"]=ports["neutral_cx_transfer"][1:2]
            meter["ion_J"]=[r["ion_J"] for r in last(step["shell_observations"])["neutral"]]
        end
        meter
    end
    closed && return out
    pair=diff["neutral_inventory"]
    pair["passed"]===true && pair["same_admission"]===true || throw(ArgumentError("unmatched valve history"))
    main=pair["mainline"]; l5=pair["l5"]
    l5["species"]==["D","T"] || throw(ArgumentError("wrong valve isotope order"))
    out["initial_pairs"]=input["atomic_gas"]["initial_pairs"]
    out["remaining_pairs"]=input["atomic_gas"]["remaining_pairs"]
    out["admitted_pairs"]=l5["admitted"]
    out["mainline_admitted_pairs"]=main["admitted_pairs"]
    rows=pair["common_intervals_mainline_minus_l5_atoms"]
    length(rows)==length(input["step_observations"]) || throw(ArgumentError("unmatched neutral meter intervals"))
    out["intervals"]=map(rows,input["step_observations"]) do row,step
        row["l5_steps"]==1 || throw(ArgumentError("ambiguous neutral meter interval"))
        shell=last(step["shell_observations"])["neutral"]
        interval=Dict{String,Any}(k=>row[k] for k in ("start_s","end_s","mainline_admitted_pairs","l5_admitted_pairs"))
        interval["shell_ionized_atoms"]=[r["ionized"] for r in shell]
        interval["shell_cx_net_ions"]=[r["cx_gain"]-r["cx_donor"] for r in shell]
        interval
    end
    for (i,key) in enumerate(l5["species"])
        m=main[key]
        out[key]=Dict("mainline"=>Dict("initial"=>m["initial_atoms"],"mobile"=>m["final_mobile_atoms"],
            "wall"=>m["final_wall_atoms"],"ionized"=>m["ionized_atoms"],"cx"=>m["cx_net_ions"],
            "effective"=>m["effective_ions"],"pump"=>m["pump_atoms"],"escape"=>m["escape_atoms"]),
            "l5"=>Dict("initial"=>sum(l5["initial"][i][1:3]),"mobile"=>sum(l5["final"][i][1:2]),
            "wall"=>l5["final"][i][3],"ionized"=>l5["ionized"][i],"cx"=>l5["cx_net_ions"][i],
            "effective"=>l5["effective_ions"][i],"pump"=>l5["pumped"][i],"escape"=>l5["escaped"][i]))
    end
    out
end

function l5_hifi_review_record(design,checked,manifest_path)
    F=FusionConceptStage01
    bundle=checked.mainline_hifi.bundle
    review=bundle["hifi_review"]
    digest=bytes2hex(open(sha256,manifest_path))
    bundle["l5_full_oracle_manifest_sha256"]==digest ||
        throw(ArgumentError("the L5 manifest changed after the live review"))
    # Keep the authenticated subject on the candidate's declared run. The
    # separate bundle digest binds the independently solved finite window.
    reviewed=checked.mainline_hifi.config
    subject=deepcopy(design.config)
    if haskey(get(reviewed,"geometry",Dict()),"neutron_transport")
        subject["geometry"]["neutron_transport"]=reviewed["geometry"]["neutron_transport"]
    end
    topology=get(checked.mainline_hifi,:topology_evidence,Dict())
    haskey(topology,"toroidal_equilibrium") && (subject["geometry"]["toroidal_equilibrium"]=topology["toroidal_equilibrium"])
    haskey(topology,"vacuum_open_connection") && (subject["sol_two_zone"]["vacuum_open_connection"]=topology["vacuum_open_connection"])
    fingerprint=F.review_subject_fingerprint(subject)
    mission=get(design,:comparison_task,nothing)
    declared_duration=mission===nothing ? get(design.config["run"],"duration_s",nothing) : mission.duration_s
    solved_duration=get(reviewed["run"],"duration_s",nothing)
    same_window=iszero(checked.burn.time_start_s) && F.card_number(declared_duration) && F.card_number(solved_duration) &&
        declared_duration>0 && isapprox(solved_duration,declared_duration;atol=0,rtol=1e-12)
    task_sha=mission===nothing ? nothing : F.concept_task_digest(mission,subject)
    requested_sha=mission===nothing ? nothing : F.concept_task_digest(mission,design.config)
    same_task=task_sha!==nothing && requested_sha==task_sha && get(review,"mainline_task_sha256",nothing)==task_sha
    roundtrip=review["mainline_l5_roundtrip_passed"]===true && same_window && same_task
    closed=checked.l5_full_all_physics_pillars_closed && roundtrip &&
        reactor_review_bound_to_request((;comparison_task=mission,config=design.config),checked.burn,bundle)
    evidence=Dict{String,Any}("concept_fingerprint"=>fingerprint,"input_concept_fingerprint"=>design.fingerprint,
        "bundle_concept_fingerprint"=>bundle["concept_fingerprint"],
        "l5_full_oracle_manifest_sha256"=>digest,"assessment_mode"=>review["assessment_mode"],
        "declared_window_matches_review"=>same_window,"declared_task_matches_review"=>same_task,
        "l5_Q_eng_lower"=>(closed ? get(review,"l5_Q_eng_lower","unknown") : "unknown"),
        "l5_operating_regime"=>get(review,"l5_operating_regime","unverified"),
        "mainline_l5_roundtrip_passed"=>roundtrip,"l5_full_all_physics_pillars_closed"=>closed)
    if roundtrip
        observation=neutral_review_observation(get(bundle,"coupled_burn_source_comparison",Dict()))
        if observation!==nothing
            F.check_neutral_observation(observation,subject,declared_duration)
            evidence["neutral_inventory"]=observation
        end
    end
    stability=get(get(bundle,"capabilities",Dict()),"perturbation_stability",nothing)
    stability===nothing || (evidence["mainline_perturbation_window"]=stability)
    operation=get(get(checked,:reactor_energy,(;)),:operation_evidence,nothing)
    if operation!==nothing && same_window && same_task
        limits=F.measured_period_limits(operation)
        isempty(limits) || (evidence["periodic_necessary_conditions"]=limits)
    end
    if operation!==nothing && haskey(operation,"hybrid_perturbation_window")
        evidence["hybrid_perturbation_window"]=operation["hybrid_perturbation_window"]
    end
    if operation!==nothing && haskey(operation,"plant_services")
        evidence["plant_services"]=operation["plant_services"]
    end
    label=get(get(design.config,"case",Dict()),"id",nothing)
    label isa String && (evidence["input_case_label"]=label)
    if task_sha!==nothing
        evidence["mainline_task_sha256"]=task_sha
        evidence["requested_mainline_task_sha256"]=requested_sha
    end
    hash=F.discovery_contract_digest(evidence)
    Dict("schema"=>F.HIFI_REVIEW_SCHEMA,"id"=>"l5_review_"*first(fingerprint,12)*"_"*first(hash,8),
        "kind"=>"hifi_review_record","category"=>F.HIFI_REVIEW_SLOT,"candidate_id"=>design.id,
        "concept_fingerprint"=>fingerprint,"evidence"=>evidence,"evidence_sha256"=>hash)
end

struct L5VerificationDeadlineExceeded <: Exception
    stage::String
end

Base.showerror(io::IO,error::L5VerificationDeadlineExceeded) =
    print(io,"L5 verification budget exceeded during ",error.stage)

function verification_failures(err)
    if err isa TaskFailedException
        return verification_failures(err.task.exception)
    elseif err isa CompositeException
        return reduce(vcat,verification_failures.(err.exceptions);init=Any[])
    end
    Any[err]
end

recoverable_verification_failure(err)=
    err isa Union{DomainError,ArgumentError,DimensionMismatch,KeyError,L5VerificationDeadlineExceeded,
        PosDefException,SingularException,ZeroPivotException} ||
    (err isa ErrorException && startswith(err.msg,"elasticity PCG did not converge: relative residual "))

function record_kinetic_rejection(design,row,phase)
    prior=get(design,:on_flux_rejection,nothing)
    function record(data)
        observation=Dict("phase"=>phase,"face"=>Receipts.portable_mhd(data))
        row["last_rejected_kinetic_interface"]=observation
        get!(row,"rejected_kinetic_interfaces",Dict{String,Any}())[phase]=observation
        prior===nothing || prior(data)
    end
    merge(design,(;on_flux_rejection=record))
end

function run_tracked_reactor(design,row,phase,check_deadline;kwargs...)
    row["evaluation_phase"]=phase
    timings=get!(row,phase=="coarse_refinement" ? "coarse_stage_elapsed_s" : "stage_elapsed_s",Dict{String,Float64}())
    trace=get(ENV,"FUSIONCONCEPT_L5_PROGRESS","")=="1"
    function entering(stage="verification")
        if stage!="verification" && stage!=get(row,"last_physics_stage",nothing)
            row["last_physics_stage"]=stage
            if trace
                println("L5_BEGIN ",phase," ",stage," time=",time())
                flush(stdout)
            end
        end
        check_deadline(stage)
    end
    function finished(stage,seconds)
        timings[stage]=get(timings,stage,0.)+seconds
        if trace
            println("L5_END ",phase," ",stage," seconds=",seconds)
            flush(stdout)
        end
    end
    prior=get(design,:case_evidence,nothing)
    function record(stage,data)
        if stage=="neutron_photon_transport" && get(data,:time_basis,false)
            row[phase=="coarse_refinement" ? "coarse_transport_basis" : "transport_basis"]=Receipts.portable_mhd(data)
            if trace
                println("L5_MC ",phase," sources=",data.independent_sources," histories=",data.total_histories,
                    " TBR=",data.TBR," SE=",data.TBR_standard_error," lower=",data.TBR_sampling_lower,
                    " defect=",data.maximum_conservation_defect)
                flush(stdout)
            end
        elseif stage=="tritium_demand"
            row[phase=="coarse_refinement" ? "coarse_tritium_demand" : "tritium_demand"]=Receipts.portable_mhd(data)
        elseif stage=="periodic_wall_rejection"
            row[phase=="coarse_refinement" ? "coarse_periodic_rejection" : "periodic_rejection"]=Receipts.portable_mhd(data)
        elseif stage=="wall_HEX8"
            row[phase=="coarse_refinement" ? "coarse_wall_force_balance" : "wall_force_balance"]=Receipts.portable_mhd(data)
        elseif startswith(stage,"finite_beta_iteration_") || startswith(stage,"finite_beta_backtrack_")
            key=phase=="coarse_refinement" ? "coarse_finite_beta_history" : "finite_beta_history"
            get!(row,key,Dict{String,Any}())[stage]=Receipts.portable_mhd(data)
        end
        prior===nothing || prior(stage,data)
    end
    tracked=merge(design,(;case_evidence=record))
    slot=get(task_local_storage(),:l5_review_slot,nothing)
    if slot!==nothing && slot.owner===current_task() && slot.pending[]!==nothing
        return finish_reactor_review(slot.pending[],tracked,entering,finished)
    end
    evaluate_l5_full_reactor(tracked;kwargs...,check_deadline=entering,progress=finished)
end

# Charge actual work to the candidate that consumed it. An interrupted slot
# does not own the rest of the queue. A cold process still pays for setup
# and compilation within the enclosing phase deadline.
function begin_verification_slot!(timing,id,deadline,caps)
    log=timing.log
    now=time()
    used=sum(e->max(0.,get(e,"wall_s",min(now,e["candidate_deadline"])-e["started"])),
        filter(e->e["candidate"]==id,log["dispatches"]);init=0.)
    until=min(deadline,now+max(0.,timing.budget_s-used))
    event=Dict{String,Any}("candidate"=>id,"candidate_deadline"=>until,
        "prior_s"=>used,"candidate_budget_s"=>timing.budget_s,"started"=>now,
        "remaining_s"=>max(0.,until-now),"status"=>"running")
    isempty(caps) || (event["stage_budgets_s"]=copy(caps))
    if until<=now
        event["status"]="budget_exhausted"
        event["wall_s"]=0.
        event["compile_s"]=0.
    end
    push!(log["dispatches"],event)
    FusionConceptStage01.write_model_toml(timing.path,log)
    event
end

function finish_verification_slot!(timing,event,before,interrupted)
    finished=time()
    event["wall_s"]=max(0.,finished-event["started"])
    event["compile_s"]=(first(Base.cumulative_compile_time_ns())-before)/1e9
    event["remaining_s"]=max(0.,event["candidate_deadline"]-finished)
    expired=finished>=event["candidate_deadline"]
    event["status"]=interrupted || expired ? "interrupted" : "finished"
    FusionConceptStage01.write_model_toml(timing.path,timing.log)
    expired
end

function enforce_verification_deadline!(row)
    row["status"] in ("computed","screened") || return false
    row["status"]="incomplete"
    row["reason"]=sprint(showerror,L5VerificationDeadlineExceeded("verification finalization"))
    row["failure_kinds"]=["L5VerificationDeadlineExceeded"]
    row["mainline_l5_roundtrip_passed"]=false
    row["full_physics_verified_net_gain"]=false
    true
end

# Only the outer owner may supply anchors. A file written next to the
# result is export material, never an implicit trust source on resume.
function preheat_requested(card)
    cfg=get(card,"l5_verification",Dict())
    haskey(get(cfg,"steady_overlap",Dict()),"preheat_end_s") ||
        any(k->get(get(card,k,Dict()),"preheat_cycles",0)>0,("cycle_evaluation","operating_cycle","system_cycle"))
end

function preheat_resume_matches(row,bundle,anchors)
    try
        id=row["id"]
        status=row["status"]
        operation=get(row,"reactor_operation_evidence",Dict())
        card=get(TOML.parsefile(bundle),"candidate_configuration",Dict())
        requested=preheat_requested(card)
        if !haskey(anchors,id)
            if status!="computed"
                # Orbit-only screens and genuine failures have no reactor result.
                # Keep stage diagnostics, never a partially written assessment.
                status in ("screened","incomplete") || return false
                get(row,"mainline_l5_roundtrip_passed",false)===false &&
                    get(row,"full_physics_verified_net_gain",false)===false || return false
                allowed=("id","status","bundle_sha256","concept_fingerprint","missing_inputs",
                    "orbit_screen_input_sha256","orbit_solve_reused","orbit_screen","orbit_vetoed",
                    "attachment_ids","evidence_files_sha256","elapsed_s","mainline_l5_roundtrip_passed",
                    "full_physics_verified_net_gain","reason","failure_kinds","evaluation_phase",
                    "last_physics_stage","stage_elapsed_s","coarse_stage_elapsed_s","envelope_provenance",
                    "envelope_sha256","last_rejected_kinetic_interface","rejected_kinetic_interfaces",
                    "refinement_source_bundle_sha256","refinement_gap","periodic_plasma_rejections")
                if haskey(row,"periodic_plasma_rejections")
                    status=="incomplete" && "DomainError" in get(row,"failure_kinds",()) &&
                        !isempty(row["periodic_plasma_rejections"]) || return false
                end
                # A late review timeout can carry an already measured
                # wall balance. Retain the failure for ordering/accounting
                # only. Physical reuse requires the sealed live checkpoint.
                if haskey(row,"wall_force_balance")
                    status=="incomplete" && get(row,"last_physics_stage","")=="mainline_hifi" &&
                        get(row,"failure_kinds",[])==["L5VerificationDeadlineExceeded"] &&
                        get(row,"reason","")==sprint(showerror,L5VerificationDeadlineExceeded("mainline_hifi")) ||
                        return false
                    wall=row["wall_force_balance"]
                    wall isa AbstractDict && get(wall,"free_dofs",0)>0 &&
                        occursin(r"^[0-9a-f]{64}$",get(wall,"geometry_sha256","")) &&
                        all(k->0<=get(wall,k,Inf)<1e-12,
                            ("free_equilibrium_relative_defect","net_force_relative_defect")) || return false
                    allowed=(allowed...,"wall_force_balance")
                end
                all(k->k in allowed,keys(row)) && length(get(row,"attachment_ids",[]))<=1 || return false
                return status=="screened" ? haskey(row,"orbit_screen") && !haskey(row,"evaluation_phase") :
                    !isempty(get(row,"reason","")) && !isempty(get(row,"failure_kinds",[]))
            end
            return !requested && !haskey(operation,"preheat_account")
        end
        anchor=get(anchors,id,nothing)
        anchor===nothing && return false
        dir=anchor["checkpoint_dir"]
        p=preheat_replay_source(anchor,dir)
        status=="computed" && isequal(p.row,row) && row["bundle_sha256"]==bytes2hex(open(sha256,bundle)) || return false
        requests=reactor_cycle_requests(p.card)
        if isempty(requests)
            warm=p.card["l5_verification"]["steady_overlap"]["preheat_end_s"]
            records=checked_preheat_originals(operation["preheat_account"]["checkpoints"],warm,dir,p.originals)
            dt=records["kinetic"]["step_s"]
            rows=operation["thermal_window"]["phases"]
            times=operation["direct_inventory"]["times_s"]
            all(k->records[k]["step_s"]==dt,("thermal_service","fuel")) &&
                length(times)==p.n+1 && all(i->preheat_meter_equal(times[i],(i-1)*dt),eachindex(times)) &&
                0<preheat_integer_steps(warm,dt)<p.n &&
                0<preheat_integer_steps(warm,records["hybrid"]["step_s"])<p.nh &&
                length(rows)==2 && iszero(rows[1]["start_s"]) &&
                rows[1]["end_s"]==rows[2]["start_s"] && preheat_meter_equal(rows[2]["start_s"],warm) &&
                preheat_meter_equal(rows[2]["end_s"],operation["end_s"]) &&
                all(haskey(r,"grid_steps") for r in rows) || return false
            foreach(r->check_preheat_grid(r,dt),rows)
            return true
        end
        reactor_preheat_account(operation,first(requests);checkpoint_dir=dir,anchor)
        true
    catch err
        err isa Union{ArgumentError,DomainError,KeyError,DimensionMismatch,BoundsError,SystemError,TOML.ParserError,TypeError,MethodError} || rethrow()
        false
    end
end

function run_preheat_candidate(f,card,output_dir,row,registrations)
    card isa AbstractDict && preheat_requested(card) || return f()
    dir=get(task_local_storage(),:reactor_checkpoint_directory,nothing)
    if dir===nothing
        # Separate different tasks, including different bundles with the same display ID.
        root=joinpath(output_dir,"preheat",row["bundle_sha256"])
        dir=mkpath(joinpath(root,"checkpoints"))
        FusionConceptStage01.write_model_toml(joinpath(root,"registered.toml"),card)
    end
    path=joinpath(dirname(abspath(dir)),"registered.toml")
    if isfile(path)
        registered=read(path)
        original=TOML.parse(String(copy(registered)))
        original["case"]["id"]==row["id"] && all(k->isequal(get(original,k,nothing),get(card,k,nothing)),
            ("run","cycle_evaluation","operating_cycle","system_cycle","l5_verification")) ||
            throw(ArgumentError("preheat registration differs from verification input"))
        registrations[row["id"]]=Dict("registered_sha256"=>bytes2hex(sha256(registered)),
            "checkpoint_dir"=>abspath(dir),"candidate_id"=>row["id"])
    end
    reactor_checkpoint_directory(f,dir)
end

function export_preheat_pins(path,receipt,registrations,publish)
    pins=Dict{String,Any}()
    for row in receipt["records"]
        id=row["id"]
        haskey(registrations,id) && row["status"]=="computed" &&
            haskey(get(row,"reactor_operation_evidence",Dict()),"preheat_account") || continue
        pins[id]=copy(registrations[id])
    end
    isempty(pins) && return
    bytes=read(path)
    digest=bytes2hex(sha256(bytes))
    digest==FusionConceptStage01.discovery_contract_digest(receipt) ||
        throw(ArgumentError("preheat result changed on write"))
    for entry in values(pins)
        entry["results_path"]=abspath(path)
        entry["results_sha256"]=digest
    end
    FusionConceptStage01.write_model_toml(joinpath(dirname(path),"preheat_pins.toml"),pins)
    publish===nothing || publish(pins)
end

function run_verification_queue(queue_path,bundles_dir,output_dir;fidelity::Int=1,kwargs...)
    fidelity in (1,2,3) || throw(ArgumentError("L5 fidelity must be 1, 2, or 3"))
    # Specialize the same queue on the physical tier. Compiling a coupled
    # reactor for the first orbit-only screen consumes the screening budget.
    # Keep a declared empty export immutable. Missing bundles must produce
    # individual failures without inferring an unreachable reactor solve.
    exports=get(kwargs,:exported_ids,nothing)
    if exports!==nothing && isempty(exports)
        return Base.invokelatest(run_verification_queue_at_tier,Val(fidelity),queue_path,bundles_dir,output_dir;
            kwargs...,exported_ids=())
    end
    Base.invokelatest(run_verification_queue_at_tier,Val(fidelity),queue_path,bundles_dir,output_dir;kwargs...)
end

# Single-use, worker-local checkpoint. A fresh process has no trusted
# physical arrays, so it retains finished rows only and must recompute.
# No serialized solver state or attachment from another queue is accepted.
function with_review_checkpoint(f,key,row,previous,prior)
    key===nothing && return f()
    cache=get(task_local_storage(),:l5_interrupted_review,nothing)
    pending=Ref{Any}(nothing)
    if cache!==nothing && cache.owner===current_task() && cache.key==key
        delete!(task_local_storage(),:l5_interrupted_review)
        if prior>0 && previous!==nothing && previous["status"]=="incomplete" &&
                get(previous,"last_physics_stage","")=="mainline_hifi" &&
                get(previous,"bundle_sha256",nothing)==row["bundle_sha256"] &&
                FusionConceptStage01.discovery_contract_digest(previous)==cache.receipt
            pending[]=cache.pending
            merge!(row,deepcopy(cache.evidence))
            row["resumed_at"]="mainline_hifi"
        end
    end
    slot=(;owner=current_task(),pending)
    try
        task_local_storage(f,:l5_review_slot,slot)
    catch err
        if err isa L5VerificationDeadlineExceeded && err.stage=="mainline_hifi" && pending[]!==nothing
            # Keep the row reference only until its final receipt has
            # included the failure, elapsed time and attachment hashes.
            evidence=Dict(k=>deepcopy(row[k]) for k in ("wall_force_balance","transport_basis",
                "finite_beta_history","rejected_kinetic_interfaces","last_rejected_kinetic_interface") if haskey(row,k))
            task_local_storage(:l5_unsealed_review,(;owner=current_task(),key,pending=pending[],evidence,row))
        end
        rethrow()
    end
end

function seal_review_checkpoint!(row)
    draft=get(task_local_storage(),:l5_unsealed_review,nothing)
    draft===nothing && return
    draft.owner===current_task() && draft.row===row || return
    delete!(task_local_storage(),:l5_unsealed_review)
    receipt=FusionConceptStage01.discovery_contract_digest(row)
    task_local_storage(:l5_interrupted_review,(;draft.owner,draft.key,draft.pending,draft.evidence,receipt))
end

function run_verification_queue_at_tier(::Val{fidelity},queue_path,bundles_dir,output_dir;max_candidates::Int=8,
        budget_s::Real=45,orbit_steps::Int=64,design_builder=nothing,full_fidelity=nothing,requests_path=nothing,
        refinement_reference=nothing,max_computed::Union{Int,Nothing}=nothing,deadline::Real=Inf,
        resume_key::Union{String,Nothing}=nothing,exported_ids=nothing,stage_budgets_s=[],
        candidate_timing=nothing,preheat_anchors=Dict(),publish_preheat_pins=nothing) where {fidelity}
    if fidelity>=2 && design_builder===nothing
        design_builder=mainline_bundle_design_builder
    end
    settings=full_fidelity===nothing && fidelity>=2 && design_builder!==mainline_bundle_design_builder ?
        l5_verification_fidelity_preset(fidelity) :
        something(full_fidelity,NamedTuple())
    F=FusionConceptStage01
    max_candidates>0 && isfinite(budget_s) && 0<budget_s && orbit_steps>0 || throw(ArgumentError("invalid verification budget"))
    max_computed===nothing || max_computed>=0 || throw(ArgumentError("nonnegative computed result limit required"))
    queue=TOML.parsefile(queue_path)
    requests=get(queue,"requests",get(queue,"gaps",[]))
    priority=get(queue,"priority_candidates",String[])
    ids=isempty(priority) ? sort!(unique!(String[id for row in requests for id in get(row,"affected_candidates",[])])) :
        unique(String.(priority))
    results=Dict{String,Any}[]
    mkpath(output_dir)
    attachment_dir=joinpath(output_dir,"attachments")
    mkpath(attachment_dir)
    start=time_ns()
    slot_deadline=Ref(Float64(deadline))
    remaining()=min(deadline-time(),budget_s-(time_ns()-start)/1e9)
    # Optional per-stage caps narrow only the work budget. They never alter the
    # requested physical time, accepted step count or validity of a solved case.
    isempty(stage_budgets_s) || (length(stage_budgets_s)==length(ids) &&
        all(t->t isa AbstractDict && all(x->x isa Real && isfinite(x) && x>0,values(t)),stage_budgets_s)) ||
        throw(ArgumentError("invalid per-slot stage budgets"))
    stage_deadlines=Dict{String,Float64}()
    caps=Dict{String,Float64}()
    function check_deadline(stage)
        remaining()>0 && time()<slot_deadline[] || throw(L5VerificationDeadlineExceeded(stage))
        if startswith(stage,"thermal_FEA_fuel_electric/")
            time()<get(stage_deadlines,"thermal_FEA_fuel_electric",Inf) || throw(L5VerificationDeadlineExceeded(stage))
        end
        haskey(caps,stage) || return
        until=get!(stage_deadlines,stage) do
            time()+caps[stage]
        end
        time()<until || throw(L5VerificationDeadlineExceeded(stage))
    end
    samples=Dict{String,Any}[]
    path_receipt=joinpath(output_dir,"l5_verification_results.toml")
    saved=resume_key!==nothing && isfile(path_receipt) ? TOML.parsefile(path_receipt) : Dict()
    environment=resume_key===nothing ? nothing : verification_environment_digest()
    same_run=resume_key!==nothing && get(saved,"resume_key",nothing)==resume_key &&
        get(saved,"verification_environment",nothing)==environment &&
        get(saved,"fidelity",nothing)==fidelity && get(saved,"orbit_steps",nothing)==orbit_steps
    expected=first(ids,min(max_candidates,length(ids)))
    jobs=requests_path!==nothing && isfile(requests_path) ?
        filter(r->get(r,"oracle_id",nothing) in ("l5_edge_burn_sol","l5_gyrokinetic_transport"),
            get(TOML.parsefile(requests_path),"requests",[])) : []
    jobs=unique(F.discovery_contract_digest,jobs)
    timed_out(row)=occursin("budget exceeded",lowercase(get(row,"reason","")))
    function evidence_files(row)
        files=["attachments/"*a*".toml" for a in get(row,"attachment_ids",String[])]
        haskey(row,"review_id") && push!(files,"reviews/"*row["review_id"]*".toml")
        files
    end
    job_digests=Set(F.discovery_contract_digest(r) for r in jobs)
    registrations=Dict{String,Any}()
    if same_run
        for row in get(saved,"records",[])
            id=row["id"]
            id in expected && (exported_ids===nothing || id in exported_ids) || continue
            timed_out(row) && candidate_timing===nothing && continue
            path=joinpath(bundles_dir,id*".toml")
            isfile(path) && get(row,"bundle_sha256","")==bytes2hex(open(sha256,path)) || continue
            preheat_resume_matches(row,path,preheat_anchors) || continue
            haskey(preheat_anchors,id) && (registrations[id]=preheat_anchors[id])
            hashes=get(row,"evidence_files_sha256",Dict())
            all(evidence_files(row)) do file
                artifact_path=joinpath(output_dir,file)
                isfile(artifact_path) && get(hashes,file,nothing)==bytes2hex(open(sha256,artifact_path))
            end || continue
            push!(results,row)
        end
        for sample in get(saved,"oracle_samples",[])
            timed_out(sample) && continue
            get(sample,"request_sha256",nothing) in job_digests || continue
            if sample["status"]=="computed"
                file=joinpath(output_dir,"oracle_samples",sample["file"])
                isfile(file) && bytes2hex(open(sha256,file))==get(sample,"file_sha256","") || continue
            end
            push!(samples,sample)
        end
    end
    # Keep interrupted rows until a new attempt has an actual replacement.
    # A later successful slot must survive an earlier slot's retry.
    completed_ids=Set(row["id"] for row in results if !timed_out(row))
    completed_jobs=Set(get(row,"request_sha256","") for row in samples)
    function write_receipt()
        receipt=Dict{String,Any}("schema"=>"fusionconcept_l5_verification_results_v1","records"=>results,"oracle_samples"=>samples,
            "queued_count"=>length(ids),"evaluated_count"=>length(results),"elapsed_s"=>(time_ns()-start)/1e9)
        receipt["complete"]=(length(results)==length(expected) ||
            (max_computed!==nothing && count(r->r["status"]=="computed",results)>=max_computed)) &&
            all(r->!timed_out(r),results) && length(samples)==length(jobs) && all(r->!timed_out(r),samples)
        receipt["fidelity"]=fidelity
        receipt["orbit_steps"]=orbit_steps
        if resume_key!==nothing
            receipt["resume_key"]=resume_key
            receipt["verification_environment"]=environment
        end
        F.write_model_toml(path_receipt,receipt)
        isempty(registrations) || export_preheat_pins(path_receipt,receipt,registrations,publish_preheat_pins)
        receipt
    end
    computed=count(r->r["status"]=="computed",results)
    orbit_cache=Dict{String,Dict{String,Any}}()
    missing_exports=exported_ids!==nothing && isempty(exported_ids)
    grouped_event=nothing
    grouped_compile=0
    for (slot,id) in enumerate(expected)
        id in completed_ids && continue
        empty!(stage_deadlines)
        empty!(caps)
        isempty(stage_budgets_s) || merge!(caps,stage_budgets_s[slot])
        max_computed!==nothing && computed>=max_computed && break
        remaining()>0 || break
        occursin(r"^[a-zA-Z0-9_-]+$",id) || throw(ArgumentError("nonportable verification candidate ID"))
        event=nothing
        before=0
        if candidate_timing!==nothing && grouped_event===nothing
            before=first(Base.cumulative_compile_time_ns())
            event=begin_verification_slot!(candidate_timing,id,deadline,caps)
            if event["status"]=="budget_exhausted"
                missing_exports && break
                continue
            end
            slot_deadline[]=event["candidate_deadline"]
            if missing_exports
                # A single negative export check, with no physical solve.
                event["missing_exports"]=copy(expected)
                grouped_event=event
                grouped_compile=before
            end
        end
        row=Dict{String,Any}("id"=>id,"status"=>"incomplete","mainline_l5_roundtrip_passed"=>false)
        path=joinpath(bundles_dir,id*".toml")
        candidate_start=time_ns()
        try
            (exported_ids===nothing || id in exported_ids) && isfile(path) ||
                throw(ArgumentError("exported Stage 7.5 bundle is missing"))
            input=read(path)
            row["bundle_sha256"]=bytes2hex(sha256(input))
            design=from_hifi_verification_bundle(TOML.parse(String(input));fidelity)
            design.id==id || throw(ArgumentError("bundle candidate differs from the verification queue"))
            design.fingerprint===nothing || (row["concept_fingerprint"]=design.fingerprint)
            row["missing_inputs"]=design.missing
            design.applicable || throw(ArgumentError(design.reason))
            if isempty(design.coils) || any(k->k in design.missing,("confinement_radius","confinement_length","confinement_topology"))
                throw(ArgumentError("physical orbit screening needs the declared coil and confinement geometry"))
            end
            input_key=orbit_screen_input_digest(design,orbit_steps)
            row["orbit_screen_input_sha256"]=input_key
            row["orbit_solve_reused"]=haskey(orbit_cache,input_key)
            orbit=get!(orbit_cache,input_key) do
                screening_orbits(design;orbit_steps)
            end
            row["orbit_screen"]=orbit
            row["status"]="screened"
            row["orbit_vetoed"]=orbit["resolved"] && orbit["prompt_loss_lower"]>orbit["prompt_loss_limit"]
            if design.fingerprint!==nothing
                evidence=Dict("alpha_orbit_confinement"=>orbit)
                attachment=l5_attachment_record(design,"l5_alpha_orbits","alpha_orbit_confinement",evidence,
                    Dict("status"=>"unknown","basis"=>"Paired deterministic 3.5 MeV vacuum orbit ensemble with a Wilson interval"))
                F.prepare_hifi_attachment(attachment,F.discovery_contract_digest(attachment))
                F.write_model_toml(joinpath(attachment_dir,attachment["id"]*".toml"),attachment)
                row["attachment_ids"]=[attachment["id"]]
            end
            if design_builder!==nothing && fidelity>1
                check_deadline("design assembly")
                if design_builder===mainline_bundle_design_builder && design.config!==nothing
                    row["envelope_provenance"]=haskey(design.config,"l5_verification") ?
                        "explicit_l5_verification" : REFERENCE_ENVELOPE_PROVENANCE
                end
                coupled=design_builder===mainline_bundle_design_builder ? design_builder(design;fidelity) : design_builder(design)
                coupled=record_kinetic_rejection(coupled,row,"candidate")
                if hasproperty(coupled,:envelope_provenance)
                    row["envelope_provenance"]=coupled.envelope_provenance
                    row["envelope_sha256"]=coupled.envelope_sha256
                end
                check_deadline("coupled review")
                reference=refinement_reference
                if fidelity==3 && design_builder===mainline_bundle_design_builder &&
                        haskey(design.config,"l5_verification")
                    # A geometry hash alone cannot bind different currents, loads, or burn inputs.
                    reference=nothing
                    coarse=mainline_bundle_design_builder(design;fidelity=2,geometry_fidelity=3,
                        allow_reference_envelope=false,qualification_window=true)
                    coarse=record_kinetic_rejection(coarse,row,"coarse_refinement")
                    geometry=coupled.assembly.geometry_sha256
                    coarse.assembly.geometry_sha256==geometry || throw(ArgumentError("refinement changed the physical assembly"))
                    check_deadline("coarse refinement")
                    row["refinement_source_bundle_sha256"]=row["bundle_sha256"]
                    observed=try
                        run_tracked_reactor(coarse,row,"coarse_refinement",check_deadline;fidelity=(;),finite_beta_feedback=true)
                    catch err
                        # This grid measured a physical interface failure. The fine grid has its own transport solve.
                        rejected=get(row,"last_rejected_kinetic_interface",nothing)
                        err isa DomainError || rethrow()
                        kinetic=rejected!==nothing && rejected["phase"]=="coarse_refinement" &&
                            get(rejected["face"],"rejection_reason",nothing)==err.msg
                        wall=get(row,"coarse_periodic_rejection",nothing)
                        over_limit=wall!==nothing && err.msg=="periodic wall outside limits" &&
                            wall["periodic_wall_range_K"]==err.val
                        # Either rejection invalidates the reference. Only the
                        # independent finite-window diagnostic below may run.
                        kinetic || over_limit || rethrow()
                        row["refinement_gap"]=sprint(showerror,err)
                        nothing
                    end
                    if observed!==nothing
                        row["coarse_finite_beta"]=Receipts.portable_mhd(observed.beta_feedback)
                        row["coarse_five_domain_balances_passed"]=observed.five_domain_balances_passed
                    end
                    if observed!==nothing && observed.five_domain_balances_passed && observed.finite_beta_equilibrium_feedback_converged
                        reference=observed.refinement_observations
                        row["refinement_reference"]=Receipts.portable_mhd(reference)
                    else
                        observed===nothing || (row["refinement_gap"]=observed.five_domain_balances_passed ?
                            "coarse finite-beta pressure and field feedback did not converge" :
                            "coarse refinement did not close the five-domain balances")
                        verification=merge(coupled.mainline_verification,(;force_finite_window=true))
                        coupled=merge(coupled,(;mainline_verification=verification))
                    end
                    check_deadline("fine refinement")
                end
                resumable=fidelity==2 && design_builder===mainline_bundle_design_builder &&
                    resume_key!==nothing && event!==nothing && full_fidelity===nothing &&
                    refinement_reference===nothing && isempty(preheat_anchors) && !preheat_requested(design.config)
                key=resumable ? (abspath(output_dir),resume_key,environment,id,row["bundle_sha256"],
                    coupled.assembly.geometry_sha256,orbit_steps,Threads.nthreads()) : nothing
                prior=resumable ? event["prior_s"] : 0.
                prev=resumable && same_run ? findfirst(r->r["id"]==id && timed_out(r),results) : nothing
                checked=with_review_checkpoint(key,row,prev===nothing ? nothing : results[prev],prior) do
                    run_preheat_candidate(design.config,output_dir,row,registrations) do
                        run_tracked_reactor(coupled,row,"candidate",ReactorCheckpoint(check_deadline);fidelity=settings,refinement_reference=reference)
                    end
                end
                row["stage_elapsed_s"]=checked.stage_elapsed_s
                row["finite_beta_equilibrium_feedback_converged"]=checked.finite_beta_equilibrium_feedback_converged
                # A finite set of measured Hybrid responses cannot certify all modes.
                row["perturbation_stability"]="unknown"
                hasproperty(checked,:beta_feedback) && (row["finite_beta_feedback"]=Receipts.portable_mhd(checked.beta_feedback))
                radial=get(get(checked,:burn,(;)),:radial_boundary_transfer,nothing)
                radial===nothing || (row["radial_boundary_transfer"]=Receipts.portable_mhd(radial))
                if get(checked,:closed_refinement,nothing)!==nothing
                    row["closed_radial_refinement"]=checked.closed_refinement
                    row["fine_radial_exchange_sha256"]=checked.fine_exchange_sha256
                end
                fuel=get(checked.plant,:fuel,(;))
                get(fuel,:finite_inventory,nothing)===nothing ||
                    (row["window_tritium_inventory"]=Receipts.portable_mhd(fuel.finite_inventory))
                hasproperty(fuel,:reason) && (row["tritium_projection_gap"]=fuel.reason)
                hasproperty(fuel,:stationary) && (row["stationary_tritium"]=Receipts.portable_mhd(fuel.stationary))
                if hasproperty(checked,:tritium_at_sampling_lower)
                    row["stationary_tritium_scope"]="full_window"
                    checked.tritium_plasma_projection===nothing ||
                        (row["tritium_plasma_projection"]=Receipts.portable_mhd(checked.tritium_plasma_projection))
                    row["tritium_TBR_sampling_lower"]=checked.TBR_sampling_lower
                    row["stationary_tritium_at_sampling_lower"]=if checked.tritium_at_sampling_lower!==nothing
                        Receipts.portable_mhd(checked.tritium_at_sampling_lower)
                    elseif checked.TBR_sampling_lower<0
                        "outside_nonnegative_TBR_domain"
                    else
                        "unavailable_full_window_projection"
                    end
                end
                checked.all_seven_components_computed ||
                    throw(ArgumentError("the coupled evaluation did not compute all seven components"))
                row["five_domain_relative_defects"]=checked.five_domain_relative_defects
                row["all_seven_components_computed"]=true
                reactor_defect=checked.reactor_energy.balance.relative_defect
                row["reactor_energy_ledger"]=checked.reactor_energy.ledger
                row["reactor_energy_relative_defect"]=isfinite(reactor_defect) ? reactor_defect : "unknown"
                checked.five_domain_balances_passed && Set(keys(checked.five_domain_relative_defects))==Set(L5_FULL_BALANCE_DOMAINS) &&
                    all(x->F.card_number(x) && 0<=x<1e-6,values(checked.five_domain_relative_defects)) &&
                    F.card_number(reactor_defect) && 0<=reactor_defect<1e-6 && reactor_ledger_conserves(checked.reactor_energy.ledger) ||
                    throw(ArgumentError("the coupled evaluation did not close five-domain and whole-reactor conservation"))
                verification=get(coupled,:mainline_verification,nothing)
                if design.fingerprint!==nothing && verification!==nothing && !isempty(checked.plant.windings)
                    F.discovery_contract_digest(verification.config)==design.fingerprint ||
                        throw(ArgumentError("the coupled engineering declaration differs from the candidate configuration"))
                    F.winding_geometry_identity(F.canonical_winding.(checked.assembly.mainline_coils))==
                        F.winding_geometry_identity(F.canonical_winding.(design.coils)) ||
                        throw(ArgumentError("the coupled engineering solve uses different physical coils"))
                    bounds,error=l5_plant_engineering_evidence(checked,coupled,design)
                    for bound in values(bounds)
                        bound["time_start_s"]=checked.burn.time_start_s
                        bound["time_end_s"]=checked.burn.time_end_s
                    end
                    mission=get(design,:comparison_task,nothing)
                    if mission!==nothing && haskey(design.config,"l5_verification")
                        task=F.concept_task_digest(mission,design.config)
                        bounds,error=F.bind_engineering_enclosures(bounds,error,design.fingerprint,task)
                    end
                    row["engineering_margins"]=Dict(k=>v["threshold"]-v["worst_value"] for (k,v) in bounds)
                    violations=sort!([k for (k,v) in row["engineering_margins"] if v<0])
                    row["engineering_vetoes"]=filter(k->!haskey(bounds[k],"envelope_provenance") &&
                        !get(bounds[k],"reference_envelope",false),violations)
                    row["reference_installation_violations"]=filter(k->haskey(bounds[k],"envelope_provenance"),violations)
                    row["reference_wall_warnings"]=filter(k->get(bounds[k],"reference_envelope",false),violations)
                    if hasproperty(coupled,:envelope_provenance)
                        row["reference_warm_steel_peak_K"]=only(w.maximum_K for w in checked.plant.temperature_windows if w.name=="steel")
                    end
                    row["Q_eng_status"]=checked.Q_eng["status"]
                    row["Q_eng"]=get(checked.Q_eng,"value","unknown")
                    row["Q_eng_account"]=Receipts.portable_mhd(checked.Q_eng)
                    hasproperty(checked,:loss_routing) && (row["loss_routing"]=checked.loss_routing)
                    operation=get(checked.reactor_energy,:operation_evidence,nothing)
                    operation===nothing || (row["reactor_operation_evidence"]=operation)
                    row["reactor_operating_regime"]=get(checked.reactor_energy,:operating_regime,"unverified")
                    row["steady_or_cycle_closure_established"]=get(checked.reactor_energy,:steady_or_cycle_closure_established,false)
                    row["Q_eng_diagnostic"]=something(checked.Q_eng_diagnostic,"unknown")
                    record=l5_attachment_record(design,"l5_plant_3d_fea_bop","plant_engineering",Dict("engineering_bounds"=>bounds),error)
                    F.prepare_hifi_attachment(record,F.discovery_contract_digest(record))
                    F.write_model_toml(joinpath(attachment_dir,record["id"]*".toml"),record)
                    push!(get!(row,"attachment_ids",String[]),record["id"])
                end
                if checked.mainline_hifi!==nothing
                    bundle=checked.mainline_hifi.bundle
                    row["assessment_mode"]=bundle["assessment_mode"]
                    if haskey(bundle,"coupled_burn_source_comparison")
                        row["coupled_burn_source_comparison"]=bundle["coupled_burn_source_comparison"]
                        row["mainline_independent_conservation_defect"]=bundle["mainline_finite_window"]["independent_conservation_defect"]
                    end
                    response=checked.mainline_hifi.config["geometry"]["neutron_transport"]
                    record=l5_attachment_record(design,"l5_neutronics_mc","neutron_transport",
                        Dict("neutron_transport"=>response),Dict("status"=>"unknown",
                            "basis"=>"Measured neutron response with the uncertainty carried in the response map"))
                    F.prepare_hifi_attachment(record,F.discovery_contract_digest(record))
                    F.write_model_toml(joinpath(attachment_dir,record["id"]*".toml"),record)
                    push!(get!(row,"attachment_ids",String[]),record["id"])
                    topology=get(checked.mainline_hifi,:topology_evidence,Dict())
                    if !isempty(topology)
                        record=l5_attachment_record(design,"l5_mhd3d_equilibrium_stability","toroidal_equilibrium",
                            topology,Dict("status"=>"unknown","basis"=>"Scoped paired field-line observations; global topology uncertainty remains"))
                        F.prepare_hifi_attachment(record,F.discovery_contract_digest(record))
                        F.write_model_toml(joinpath(attachment_dir,record["id"]*".toml"),record)
                        push!(row["attachment_ids"],record["id"])
                    end
                    review=l5_hifi_review_record(design,checked,verification.oracle_manifest_path)
                    if haskey(review["evidence"],"mainline_perturbation_window")
                        # This is a mainline DAE tangent. It cannot establish
                        # independent kinetic or nonlinear L5 stability.
                        row["mainline_perturbation_window"]=review["evidence"]["mainline_perturbation_window"]
                    end
                    row["declared_window_matches_review"]=review["evidence"]["declared_window_matches_review"]
                    row["reviewed_window_duration_s"]=get(checked.mainline_hifi.config["run"],"duration_s","unknown")
                    row["mainline_l5_roundtrip_passed"]=review["evidence"]["mainline_l5_roundtrip_passed"]
                    row["l5_full_all_physics_pillars_closed"]=review["evidence"]["l5_full_all_physics_pillars_closed"]
                    folder=mkpath(joinpath(output_dir,"reviews"))
                    F.write_model_toml(joinpath(folder,review["id"]*".toml"),review)
                    row["review_id"]=review["id"]
                    row["full_physics_verified_net_gain"]=row["l5_full_all_physics_pillars_closed"] && checked.full_physics_verified_net_gain
                end
                if verification!==nothing && checked.mainline_hifi===nothing
                    reasons=filter(startswith("mainline export:"),checked.limitations)
                    throw(ArgumentError(isempty(reasons) ? "the live mainline review is incomplete" : last(reasons)))
                end
                row["status"]="computed"
            end
        catch err
            failures=verification_failures(err)
            !isempty(failures) && all(recoverable_verification_failure,failures) || rethrow()
            row["status"]="incomplete"
            row["failure_kinds"]=unique(string.(nameof.(typeof.(failures))))
            messages=map(failures) do failure
                if failure isa DomainError && failure.val isa NamedTuple &&
                        hasproperty(failure.val,:periodic_plasma_rejection)
                    # Save trial powers as structured failure evidence only.
                    # Keep the short reason stable for failure classification.
                    trials=get!(row,"periodic_plasma_rejections",Any[])
                    push!(trials,Receipts.portable_mhd(failure.val.periodic_plasma_rejection))
                    compact=Base.structdiff(failure.val,NamedTuple{(:periodic_plasma_rejection,)})
                    return sprint(showerror,DomainError(compact,failure.msg))
                end
                sprint(showerror,failure)
            end
            row["reason"]=join(unique(messages),"\n")
        end
        row["elapsed_s"]=(time_ns()-candidate_start)/1e9
        if resume_key!==nothing
            row["evidence_files_sha256"]=Dict(file=>bytes2hex(open(sha256,joinpath(output_dir,file)))
                for file in evidence_files(row))
        end
        (time()>=slot_deadline[] || remaining()<=0) && enforce_verification_deadline!(row)
        old=findfirst(r->r["id"]==id,results)
        old===nothing ? push!(results,row) : (results[old]=row)
        write_receipt()
        if event!==nothing && !missing_exports
            expired=finish_verification_slot!(candidate_timing,event,before,timed_out(row))
            expired && enforce_verification_deadline!(row) && write_receipt()
            seal_review_checkpoint!(row)
        end
        computed+=row["status"]=="computed"
    end
    grouped_event===nothing || finish_verification_slot!(candidate_timing,grouped_event,grouped_compile,false)
    if requests_path!==nothing && isfile(requests_path)
        profile_dir=joinpath(output_dir,"oracle_samples")
        mkpath(profile_dir)
        for request in jobs
            digest=F.discovery_contract_digest(request)
            digest in completed_jobs && continue
            remaining()>0 || break
            id=get(request,"oracle_id",nothing)
            name=id*"_"*first(digest,12)*".toml"
            try
                # Sampling is optional and may bring in the entire kinetic
                # library. Compile it on an actual request, never on an orbit-only queue.
                data=Base.invokelatest(sample_l5_oracle,request;deadline=time()+max(0.0,remaining()))
                F.write_model_toml(joinpath(profile_dir,name),data)
                push!(samples,Dict("status"=>"computed","oracle_id"=>id,"file"=>name,
                    "request_sha256"=>digest,"file_sha256"=>bytes2hex(open(sha256,joinpath(profile_dir,name)))))
            catch err
                err isa Union{ArgumentError,DomainError,KeyError} || rethrow()
                push!(samples,Dict("status"=>"incomplete","oracle_id"=>id,"request_sha256"=>digest,"reason"=>sprint(showerror,err)))
            end
            write_receipt()
        end
    end
    write_receipt()
end
