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
    if config!==nothing
        F.discovery_contract_digest(config)==fingerprint || throw(ArgumentError("bundle candidate configuration digest differs"))
        if !isempty(coils)
            original=F.shell_curve_coils(config["geometry"])
            F.winding_geometry_identity(F.canonical_winding.(original))==F.winding_geometry_identity(F.canonical_winding.(coils)) ||
                throw(ArgumentError("bundle winding paths differ from the candidate configuration"))
        end
    else
        push!(missing,"candidate_configuration")
    end
    fuel=get(bundle,"fuel_reactions",Dict())
    applicable=fuel_applicability(get(fuel,"fuel_mixture",get(fuel,"dt_fuel",nothing)))
    metric=get(geometry,"metric","")
    metric in ("cylindrical","toroidal") || push!(missing,"confinement_topology")
    haskey(geometry,"radius_m") || push!(missing,"confinement_radius")
    haskey(geometry,metric=="toroidal" ? "major_radius_m" : "length_m") || push!(missing,"confinement_length")
    (;applicable=applicable.applicable,reason=applicable.reason,fuel=applicable.fuel,
        id=String(bundle["candidate_id"]),fingerprint,config,fidelity,geometry,coils,
        equilibrium=get(bundle,"equilibrium",Dict()),profiles=get(bundle,"terminal_profiles",Dict()),
        temperatures=get(bundle,"temperatures",Dict()),sol=get(bundle,"sol",Dict()),winding_loads=get(bundle,"winding_loads",Dict()),missing=unique(missing))
end

function sample_l5_oracle(request::AbstractDict)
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
        sample=sol ? l5_sol_sample(row) : l5_gk_sample(row)
        result=Dict("inputs"=>row["inputs"],"expected"=>sample.expected,"solver_residual"=>sample.residual,
            "physical_input_sha256"=>physical_digest(row))
        if gk
            result["neoclassical_diffusivity_m2_s"]=sample.neoclassical
            result["turbulent_diffusivity_m2_s"]=sample.turbulent
        end
        result
    end
    calibration=run_case.(cases)
    holdout=run_case.(holdouts)
    rows=[calibration;holdout]
    allunique(r["physical_input_sha256"] for r in rows) || throw(ArgumentError("L5 calibration and holdout reuse physical inputs"))
    certificate=Dict("solver"=>id,"oracle_code_sha256"=>oracle["code_sha256"],
        "rows_sha256"=>F.discovery_contract_digest(Dict("calibration"=>calibration,"holdout"=>holdout)),
        "request_sha256"=>F.discovery_contract_digest(request))
    Dict("schema"=>"fusionconcept_oracle_truth_v1","status"=>"computed","oracle_id"=>id,"oracle"=>oracle,
        "target"=>request["target"],"sampling_profile"=>get(request,"sampling_profile",""),
        "benchmark"=>Dict("status"=>"passed","scope"=>"Independent conservation residual on every declared L5 sample"),
        "certificate"=>certificate,"calibration"=>calibration,"holdout"=>holdout,"seconds"=>(time_ns()-started)/1e9)
end

function screening_orbits(design;orbit_steps::Int=64)
    C=GK.Coils
    g=design.geometry
    radius=g["radius_m"]
    toroidal=g["metric"]=="toroidal"
    region=toroidal ? C.TorusRegion(g["major_radius_m"],radius) : C.CylinderRegion(radius,g["length_m"]/2)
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
    for launch in launches
        coarse=C.boris_orbit(field,species,launch,region;dt=step,steps,sphere_tracing=true)
        fine=C.boris_orbit(field,species,launch,region;dt=step/2,steps=2steps,sphere_tracing=true)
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
    Dict{String,Any}("schema"=>F.HIFI_ATTACHMENT_SCHEMA,"id"=>oracle_id*"_"*first(design.fingerprint,12)*"_"*first(digest,8),
        "kind"=>"hifi_attachment_record","category"=>target,"candidate_id"=>design.id,
        "l5_fidelity"=>(target=="alpha_orbit_confinement" ? 1 : get(design,:fidelity,0)),
        "concept_fingerprint"=>design.fingerprint,"oracle"=>F.registered_oracle_record(oracle_id),
        "model_error"=>error,"evidence"=>evidence,"evidence_sha256"=>digest)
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
    wall_point=argmax(p->p.von_mises_Pa,points)
    wall_material=coupled.plant.parameters.wall_model.materials[wall_point.element]
    bounds["l5_first_wall_von_mises_Pa"]=Dict("unit"=>"Pa","worst_value"=>wall_point.von_mises_Pa,
        "threshold"=>wall_material.yield_Pa)
    wall_cells=findall(is_wall,eachindex(cells))
    wall_regions=Set(cells[i] for i in wall_cells)
    material_names=Set(checked.assembly.geometry.regions[i].material for i in wall_regions)
    temperatures=filter(w->w.name in material_names || w.name=="steel",plant.temperature_windows)
    hottest=argmax(w->w.maximum_K/last(w.bounds_K),temperatures)
    reference=hasproperty(coupled,:envelope_provenance)
    if reference
        peak=argmax(i->plant.thermal.temperature_K[i],wall_cells)
        material=checked.assembly.geometry.regions[cells[peak]].material
        limit=last(only(w.bounds_K for w in temperatures if w.name==material))
        bounds["l5_first_wall_peak_temperature_K"]=Dict("unit"=>"K",
            "worst_value"=>plant.thermal.temperature_K[peak],"threshold"=>limit)
    else
        bounds["l5_first_wall_peak_temperature_K"]=Dict("unit"=>"K","worst_value"=>hottest.maximum_K,
            "threshold"=>last(hottest.bounds_K))
    end
    bounds["l5_divertor_peak_heat_flux"]=Dict("unit"=>"W/m^2","worst_value"=>checked.burn.target_heat_flux_W_m2,
        "threshold"=>design.config["target"]["rating_W_m2"])
    if reference
        for name in FusionConceptStage01.HIFI_REFERENCE_WALL_BOUNDS
            bounds[name]["reference_envelope"]=true
        end
    end
    refinement=checked.winding_refinement
    bounded=design.fidelity==3 && refinement!==nothing && !reference
    if bounded
        refined_stress=maximum(r->r.support_stress_upper_Pa,refinement)
        refined_strain=maximum(r->r.elastic_strain_upper,refinement)
        stress=bounds["magnet_support_von_mises_Pa"]
        strain=bounds["magnet_winding_elastic_strain"]
        stress["upper_bound"]=max(stress["worst_value"],refined_stress)
        strain["upper_bound"]=max(strain["worst_value"],refined_strain)
    end
    error=Dict{String,Any}("status"=>(bounded ? "bounded" : "unknown"),"partial"=>bounded,
        "basis"=>(bounded ? "Same-case winding grid differences only; wall and target model error is unknown" :
            "Same-case finite-window HEX8, thermal and target values with unquantified model error"))
    bounds,error
end

function l5_hifi_review_record(design,checked,manifest_path)
    F=FusionConceptStage01
    bundle=checked.mainline_hifi.bundle
    review=bundle["hifi_review"]
    digest=bytes2hex(open(sha256,manifest_path))
    bundle["l5_full_oracle_manifest_sha256"]==digest ||
        throw(ArgumentError("the L5 manifest changed after the live review"))
    fingerprint=F.review_subject_fingerprint(checked.mainline_hifi.config)
    evidence=Dict{String,Any}("concept_fingerprint"=>fingerprint,"input_concept_fingerprint"=>design.fingerprint,
        "bundle_concept_fingerprint"=>bundle["concept_fingerprint"],
        "l5_full_oracle_manifest_sha256"=>digest,"assessment_mode"=>review["assessment_mode"],
        "mainline_l5_roundtrip_passed"=>review["mainline_l5_roundtrip_passed"],
        "l5_full_all_physics_pillars_closed"=>review["l5_full_all_physics_pillars_closed"])
    hash=F.discovery_contract_digest(evidence)
    Dict("schema"=>F.HIFI_REVIEW_SCHEMA,"id"=>"l5_review_"*first(fingerprint,12)*"_"*first(hash,8),
        "kind"=>"hifi_review_record","category"=>F.HIFI_REVIEW_SLOT,"candidate_id"=>design.id,
        "concept_fingerprint"=>fingerprint,"evidence"=>evidence,"evidence_sha256"=>hash)
end

function run_verification_queue(queue_path,bundles_dir,output_dir;fidelity::Int=1,max_candidates::Int=8,
        budget_s::Real=45,orbit_steps::Int=64,design_builder=nothing,full_fidelity=nothing,requests_path=nothing,
        refinement_reference=nothing)
    fidelity in (1,2,3) || throw(ArgumentError("L5 fidelity must be 1, 2, or 3"))
    if fidelity>=2 && design_builder===nothing
        design_builder=mainline_bundle_design_builder
    end
    settings=full_fidelity===nothing && fidelity>=2 ? l5_verification_fidelity_preset(fidelity) :
        something(full_fidelity,NamedTuple())
    F=FusionConceptStage01
    max_candidates>0 && isfinite(budget_s) && 0<budget_s && orbit_steps>0 || throw(ArgumentError("invalid verification budget"))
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
    remaining()=budget_s-(time_ns()-start)/1e9
    samples=Dict{String,Any}[]
    function write_receipt()
        receipt=Dict("schema"=>"fusionconcept_l5_verification_results_v1","records"=>results,"oracle_samples"=>samples,
            "queued_count"=>length(ids),"evaluated_count"=>length(results),"elapsed_s"=>(time_ns()-start)/1e9)
        F.write_model_toml(joinpath(output_dir,"l5_verification_results.toml"),receipt)
        receipt
    end
    for id in Iterators.take(ids,max_candidates)
        remaining()>0 || break
        occursin(r"^[a-zA-Z0-9_-]+$",id) || throw(ArgumentError("nonportable verification candidate ID"))
        row=Dict{String,Any}("id"=>id,"status"=>"incomplete","mainline_l5_roundtrip_passed"=>false)
        path=joinpath(bundles_dir,id*".toml")
        candidate_start=time_ns()
        try
            isfile(path) || throw(ArgumentError("exported Stage 7.5 bundle is missing"))
            design=from_hifi_verification_bundle(TOML.parsefile(path);fidelity)
            design.id==id || throw(ArgumentError("bundle candidate differs from the verification queue"))
            row["bundle_sha256"]=bytes2hex(open(sha256,path))
            design.fingerprint===nothing || (row["concept_fingerprint"]=design.fingerprint)
            row["missing_inputs"]=design.missing
            design.applicable || throw(ArgumentError(design.reason))
            if isempty(design.coils) || any(k->k in design.missing,("confinement_radius","confinement_length","confinement_topology"))
                throw(ArgumentError("physical orbit screening needs the declared coil and confinement geometry"))
            end
            orbit=screening_orbits(design;orbit_steps)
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
                remaining()>0 || throw(ArgumentError("L5 verification budget exceeded during screening"))
                coupled=design_builder===mainline_bundle_design_builder ? design_builder(design;fidelity) : design_builder(design)
                if hasproperty(coupled,:envelope_provenance)
                    row["envelope_provenance"]=coupled.envelope_provenance
                    row["envelope_sha256"]=coupled.envelope_sha256
                end
                remaining()>0 || throw(ArgumentError("L5 verification budget exceeded during design assembly"))
                checked=evaluate_l5_full_reactor(coupled;fidelity=settings,refinement_reference,
                    progress=(stage,_)->remaining()>0 || throw(ArgumentError("L5 verification budget exceeded during $stage")))
                remaining()>0 || throw(ArgumentError("L5 verification budget exceeded during coupled review"))
                row["stage_elapsed_s"]=checked.stage_elapsed_s
                checked.all_seven_components_computed ||
                    throw(ArgumentError("the coupled evaluation did not compute all seven components"))
                row["five_domain_relative_defects"]=checked.five_domain_relative_defects
                row["all_seven_components_computed"]=true
                length(checked.five_domain_relative_defects)==5 &&
                    all(x->x isa Real && isfinite(x) && 0<=x<1e-6,values(checked.five_domain_relative_defects)) ||
                    throw(ArgumentError("the coupled evaluation did not close five-domain conservation"))
                verification=get(coupled,:mainline_verification,nothing)
                if design.fingerprint!==nothing && verification!==nothing && !isempty(checked.plant.windings)
                    F.discovery_contract_digest(verification.config)==design.fingerprint ||
                        throw(ArgumentError("the coupled engineering declaration differs from the candidate configuration"))
                    F.winding_geometry_identity(F.canonical_winding.(checked.assembly.mainline_coils))==
                        F.winding_geometry_identity(F.canonical_winding.(design.coils)) ||
                        throw(ArgumentError("the coupled engineering solve uses different physical coils"))
                    bounds,error=l5_plant_engineering_evidence(checked,coupled,design)
                    row["engineering_margins"]=Dict(k=>v["threshold"]-v["worst_value"] for (k,v) in bounds)
                    violations=sort!([k for (k,v) in row["engineering_margins"] if v<0])
                    row["engineering_vetoes"]=filter(k->!get(bounds[k],"reference_envelope",false),violations)
                    row["reference_wall_warnings"]=filter(k->get(bounds[k],"reference_envelope",false),violations)
                    if hasproperty(coupled,:envelope_provenance)
                        row["reference_warm_steel_peak_K"]=only(w.maximum_K for w in checked.plant.temperature_windows if w.name=="steel")
                    end
                    row["Q_eng_status"]=checked.Q_eng["status"]
                    row["Q_eng"]=get(checked.Q_eng,"value","unknown")
                    row["Q_eng_diagnostic"]=something(checked.Q_eng_diagnostic,"unknown")
                    record=l5_attachment_record(design,"l5_plant_3d_fea_bop","plant_engineering",Dict("engineering_bounds"=>bounds),error)
                    F.prepare_hifi_attachment(record,F.discovery_contract_digest(record))
                    F.write_model_toml(joinpath(attachment_dir,record["id"]*".toml"),record)
                    push!(get!(row,"attachment_ids",String[]),record["id"])
                end
                if checked.mainline_hifi!==nothing
                    bundle=checked.mainline_hifi.bundle
                    row["mainline_l5_roundtrip_passed"]=get(bundle["hifi_review"],"mainline_l5_roundtrip_passed",false)
                    row["assessment_mode"]=bundle["assessment_mode"]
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
                    folder=mkpath(joinpath(output_dir,"reviews"))
                    F.write_model_toml(joinpath(folder,review["id"]*".toml"),review)
                    row["review_id"]=review["id"]
                    row["full_physics_verified_net_gain"]=bundle["full_physics_verified_net_gain"]
                end
                if verification!==nothing && checked.mainline_hifi===nothing
                    reasons=filter(startswith("mainline export:"),checked.limitations)
                    throw(ArgumentError(isempty(reasons) ? "the live mainline review is incomplete" : last(reasons)))
                end
                row["status"]="computed"
            end
        catch err
            if err isa TaskFailedException && err.task.exception isa Union{DomainError,ArgumentError,DimensionMismatch,KeyError}
                err=err.task.exception
            end
            err isa Union{DomainError,ArgumentError,DimensionMismatch,KeyError} || rethrow()
            row["status"]="incomplete"
            row["reason"]=sprint(showerror,err)
        end
        row["elapsed_s"]=(time_ns()-candidate_start)/1e9
        push!(results,row)
        write_receipt()
    end
    if requests_path!==nothing && isfile(requests_path)
        profile_dir=joinpath(output_dir,"oracle_samples")
        mkpath(profile_dir)
        for request in get(TOML.parsefile(requests_path),"requests",[])
            remaining()>0 || break
            id=get(request,"oracle_id",nothing)
            id in ("l5_edge_burn_sol","l5_gyrokinetic_transport") || continue
            name=id*"_"*first(F.discovery_contract_digest(request),12)*".toml"
            try
                data=sample_l5_oracle(request)
                F.write_model_toml(joinpath(profile_dir,name),data)
                push!(samples,Dict("status"=>"computed","oracle_id"=>id,"file"=>name))
            catch err
                err isa Union{ArgumentError,DomainError,KeyError} || rethrow()
                push!(samples,Dict("status"=>"incomplete","oracle_id"=>id,"reason"=>sprint(showerror,err)))
            end
            write_receipt()
        end
    end
    write_receipt()
end
