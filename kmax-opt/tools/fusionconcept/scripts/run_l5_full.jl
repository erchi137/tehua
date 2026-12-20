using SHA,TOML,LinearAlgebra
using FusionConceptStage01
using L5Full

const FULL_ROOT=dirname(@__DIR__)
const FULL_OUT=joinpath(FULL_ROOT,"runs","l5-full-validation")
const FULL_REQUIRE_LSF=Ref(false)
full_job_id()=get(ENV,"LSB_JOBID","local-"*string(getpid()))
function require_full_lsf()
    FULL_REQUIRE_LSF[] && !haskey(ENV,"LSB_JOBID") && error("an allocated LSF job is required")
    nothing
end
const K_SCHEMA="l5_benchmark_k_discovery_v1"
const FULL_CODE=["src/law_shell_magnet_engineering.jl","src/l5_full", "src/l5_neutronics", "src/l5_plant_3d", "src/l5_edge_burn", "src/l5_gyrokinetic",
    "src/l5_hybrid", "src/l5_3d", "src/l5_mhd", "src/l5", "src/law_shell_neutronics.jl",
    "src/law_plasma_shell_dt.jl", "src/law_plasma_shell_plant_input.jl", "scripts/run_l5_full.jl", "scripts/validate_l5_full.jl"]

function write_benchmark_k_receipt(path,payload)
    L5Full.Neutronics.write_experiment_receipt(path,L5Full.Receipts.portable_mhd(payload))
end

function benchmark_k_input_hashes(environment=ENV)
    names=["L5_BENCHMARK_K_SEEDS","L5_BENCHMARK_K_WINDINGS"]
    optional="L5_BENCHMARK_K_CLOSED_INSTALLATION"
    isempty(get(environment,optional,"")) || push!(names,optional)
    inputs=Dict(name=>bytes2hex(open(sha256,environment[name])) for name in names)
    key="L5_BENCHMARK_K_REFRIGERATOR"
    inputs[key]=bytes2hex(sha256(get(environment,key,"legacy_295")))
    inputs
end

function run_benchmark_k(seeds; inputs_sha256=Dict{String,String}(), fidelities, oracle_manifest_path, output=joinpath(FULL_OUT,"benchmark_k.toml"), observations,
    generations=2, proposals_per_family=4, workers=Threads.nthreads(),final_workers=workers)
    require_full_lsf()
    BLAS.set_num_threads(1)
    oracle_manifest=validate_l5_full_oracle_manifest(oracle_manifest_path)
    stage_path=joinpath(FULL_ROOT,"stage_manifest.toml")
    stage=isfile(stage_path) ? TOML.parsefile(stage_path) : Dict()
    source_tree=get(stage,"source_tree","")
    staged=occursin(r"^[0-9a-f]{40}$",source_tree)
    (haskey(ENV,"LSB_JOBID") || FULL_REQUIRE_LSF[]) && !staged && error("Benchmark K requires a staged Git source tree on LSF")
    staged_sources=get(stage,"source_sha256",Dict())
    bound_seeds=map(seeds) do seed
        physical_design(coordinates)=begin
            design=seed.design(coordinates)
            supplied=get(design,:mainline_verification,nothing)
            mode=get(seed,:refrigerator,"explicit")
            if hasproperty(seed,:refrigerator)
                mode==design.plant.refrigerator && inputs_sha256["L5_BENCHMARK_K_REFRIGERATOR"]==bytes2hex(sha256(mode)) ||
                    error("refrigerator differs from Benchmark K inputs")
            end
            id=string(seed.family,"-",bytes2hex(sha256(mode*":"*join(coordinates,",")))[1:12])
            config=L5Full.benchmark_k_mainline_shell_config(design,id)
            verification=merge(supplied===nothing ? (;) : supplied,
                (;config,oracle_manifest_path,oracle_manifest,synthetic_projection=false,bind_burn_window=true))
            merge(design,(;mainline_verification=L5Full.benchmark_k_request(design,verification),finite_beta_feedback=true))
        end
        merge(seed,(;design=physical_design))
    end
    work=joinpath(dirname(output),"benchmark-k-candidates");mkpath(work)
    sources=L5Full.Neutronics.experiment_source_hashes(FULL_ROOT,FULL_CODE)
    function print_progress(id,tier,family,stage,seconds)
        println("K candidate=",id," tier=",tier," family=",family," stage=",stage," wall_s=",round(seconds;digits=2))
        flush(stdout)
    end
    publish(row)=write_benchmark_k_receipt(joinpath(work,"candidate-$(row["id"])-$(row["fidelity"]).toml"),
        merge(row,Dict("schema"=>K_SCHEMA*"_candidate","source_sha256"=>sources,"inputs_sha256"=>inputs_sha256)))
    discovery=async_discovery(bound_seeds; fidelities,observations,generations,proposals_per_family,workers,final_workers,
        on_progress=print_progress,on_checkpoint=publish,on_result=publish)
    completed=staged && discovery.production_search_qualified
    receipt=Dict("schema"=>K_SCHEMA,"inputs_sha256"=>inputs_sha256,"source_sha256"=>sources,"staged_source_sha256"=>staged_sources,"source_tree"=>source_tree,
        "julia_version"=>string(VERSION),"job_id"=>full_job_id(),
        "front_indices"=>discovery.front_indices,"engineering_front_indices"=>discovery.engineering_front_indices,
        "records"=>discovery.records,"objectives"=>discovery.objective_names,
        "discovery_workers"=>workers,"final_workers"=>final_workers,
        "represented_families"=>discovery.families_represented,"requested_final_fidelity"=>length(fidelities),
        "requires_same_case_hifi"=>true,
        "wall_elastic_yield_is_pareto_objective"=>true,"wall_elastic_yield_is_hard_gate"=>true,
        "wall_structural_limitation"=>L5Full.K_WALL_STRUCTURAL_LIMITATION,
        "production_search_qualified"=>completed,
        "l5_full_all_physics_pillars_closed"=>completed)
    witness=completed ? discovery.net_gain_witness : nothing
    witness===nothing || (receipt["net_gain_witness"]=witness)
    receipt["full_physics_verified_net_gain"]=completed && discovery.full_physics_verified_net_gain
    write_benchmark_k_receipt(output,receipt)
end

function benchmark_k_declared_input(path)
    require_full_lsf()
    source=realpath(path)
    relative=replace(relpath(source,FULL_ROOT),'\\'=>'/')
    startswith(relative,"src/l5_full/") && endswith(relative,".jl") ||
        throw(ArgumentError("Benchmark K design declarations must be within staged src/l5_full"))
    stage_path=joinpath(FULL_ROOT,"stage_manifest.toml")
    if isfile(stage_path)
        manifest=TOML.parsefile(stage_path)
        get(manifest["source_sha256"],relative,nothing)==bytes2hex(open(sha256,source)) ||
            throw(ArgumentError("Benchmark K design declaration is missing from the verified source manifest"))
    elseif FULL_REQUIRE_LSF[] || haskey(ENV,"LSB_JOBID")
        throw(ArgumentError("Benchmark K design declaration requires staged sources on LSF"))
    end
    declaration=Base.include(@__MODULE__,source)
    declaration isa Function ? Base.invokelatest(declaration) : declaration
end

"""Carry verified component designs into the typed K declaration stage."""
function benchmark_k_seed_evidence(irradiation_path,plant_path)
    N=L5Full.Neutronics
    function verified_payload(path,schema)
        envelope=TOML.parsefile(path)
        payload=envelope["payload"]
        digest=bytes2hex(sha256(N.experiment_payload_bytes(payload)))
        payload["schema"]==schema && digest==envelope["sha256"] ||
            throw(ArgumentError("invalid signed component receipt"))
        payload,digest
    end
    irradiation,irradiation_hash=verified_payload(irradiation_path,N.BENCHMARK_I_SCHEMA)
    plant,plant_hash=verified_payload(plant_path,"l5_benchmark_j_plant_v1")
    irradiation["whole_gamma1_validated"] && plant["whole_gamma2_validated"] ||
        throw(ArgumentError("K seed evidence requires both qualified component fronts"))
    plant["irradiation_receipt_payload_sha256"]==irradiation_hash ||
        throw(ArgumentError("Benchmark J does not bind the supplied Benchmark I payload"))
    front=plant["acceptance_front_indices"]
    length(front)>=3 && allunique(front) || throw(ArgumentError("invalid Benchmark J front indices"))
    seeds=map(front) do index
        row=plant["rows"][index]
        fine=row["fine"];coarse=row["coarse"]
        source=row["irradiation_audit_index"]
        source in irradiation["acceptance_front_indices"] || throw(ArgumentError("K seed irradiation did not qualify"))
        audit=irradiation["independent_audits"][source]
        audit["acceptance_qualified"] || throw(ArgumentError("K seed irradiation row failed acceptance"))
        topology=fine["topology"]
        topology==coarse["topology"]==audit["topology"] &&
            fine["irradiation_mesh_sha256"]==coarse["irradiation_mesh_sha256"]==audit["geometry_sha256"] ||
            throw(ArgumentError("component front rows belong to different irradiation geometries"))
        fine["controls"]==coarse["controls"] && fine["wall_FEA_elements"]==8coarse["wall_FEA_elements"] &&
            length(fine["controls"])==6 && all(isfinite,fine["controls"]) && isfinite(fine["Q_eng_lower"]) ||
            throw(ArgumentError("K seed controls lack a matching refined Benchmark J result"))
        mapped=audit["mapped_response"]
        mapped["transport_mesh_sha256"]==audit["geometry_sha256"] ||
            throw(ArgumentError("mapped neutron inventory belongs to a different transport mesh"))
        inventory=mapped["initial_nuclear_mass_energy_J"]
        !isempty(inventory) && all(x->isfinite(x) && x>0,inventory) ||
            throw(ArgumentError("qualified irradiation row lacks a physical nuclear inventory"))
        Dict("topology"=>topology,"benchmark_I_audit_index"=>source,"benchmark_J_front_index"=>index,
            "irradiation_mesh_sha256"=>audit["geometry_sha256"],"geometry_variables"=>audit["variables"],
            "uses_fine_irradiation_geometry"=>audit["fine_geometry"],"plant_controls"=>fine["controls"],
            "initial_nuclear_mass_energy_J"=>inventory,
            "benchmark_I_TBR_sampling_lower"=>audit["TBR_sampling_lower"],
            "benchmark_J_coupon_Q_eng_lower"=>fine["Q_eng_lower"])
    end
    Set(s["topology"] for s in seeds)==Set(("toroidal","cylindrical")) ||
        throw(ArgumentError("both topology families are required for the K handoff"))
    Dict("schema"=>"l5_benchmark_k_component_seeds_v1", "irradiation_payload_sha256"=>irradiation_hash,
        "plant_payload_sha256"=>plant_hash,
        "plant_control_order"=>["velocity_m_s","channel_width_m","wall_thickness_m","inlet_K","support_radius_ratio","processing_s"],
        "seeds"=>seeds,"component_boundary_scope"=>"Benchmark I irradiated geometry and Benchmark J imposed-load coupon controls",
        "full_physics_verified_net_gain"=>false)
end

function verify_benchmark_k_neutronic_seeds(seed_path,output;preflight=:none)
    require_full_lsf()
    schemas=Dict(:none=>"l5_benchmark_k_neutronic_seed_preflight_v1",:warm=>"l5_benchmark_k_warm_mesh_preflight_v1",
        :wall=>"l5_benchmark_k_wall_mesh_preflight_v1",:connections=>"l5_benchmark_k_connections_preflight_v1")
    schema=schemas[preflight]
    N=L5Full.Neutronics
    evidence=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")
    unique_geometry=Dict((seed["irradiation_mesh_sha256"],Tuple(seed["geometry_variables"]),
        Tuple(seed["initial_nuclear_mass_energy_J"]))=>seed for seed in evidence["seeds"])
    library=N.load_processed_library()
    verified=map(sort!(collect(keys(unique_geometry)))) do key
        seed=unique_geometry[key]
        binding=L5Full.benchmark_k_neutronic_seed(seed,library;settings=NamedTuple(),seed_number=0)
        region_names=sort!(collect(keys(binding.neutronics.materials)))
        record=Dict{String,Any}("topology"=>seed["topology"],"irradiation_mesh_sha256"=>first(key),
            "plasma_volume_m3"=>binding.burn_geometry.volume_m3,"radial_area_m2"=>binding.burn_geometry.radial_area_m2,
            "material_names"=>region_names,"initial_nuclear_mass_energy_J"=>binding.neutronics.initial_nuclear_mass_energy_J)
        if preflight==:warm
            record["mesh_levels"]=[begin
                mesh=L5Full.benchmark_k_warm_mesh(binding.assembly;maximum_cell_m=spacing)
                println(seed["topology"], " warm cells=",length(mesh.grid.volumes_m3)," spacing m=",mesh.spacing_m)
                flush(stdout)
                Dict("maximum_spacing_m"=>spacing,"actual_spacing_m"=>collect(mesh.spacing_m),
                    "warm_cells"=>length(mesh.grid.volumes_m3),"cold_winding_regions"=>mesh.cold_regions,
                    "region_coverage"=>[Dict(string(k)=>v for (k,v) in pairs(row)) for row in mesh.regions])
            end for spacing in (.16,.08)]
        elseif preflight==:wall
            record["mesh_levels"]=[begin
                fit=L5Full.benchmark_k_wall_mesh(binding.assembly;refinement)
                retained=size(fit.mesh.cells,2)
                println(seed["topology"], " retained HEX8=",retained," port-cut HEX8=",fit.port_cut_elements)
                flush(stdout)
                Dict("refinement"=>refinement,"original_elements"=>fit.original_elements,"retained_elements"=>retained,
                    "port_interior_elements"=>fit.port_interior_elements,"port_cut_elements"=>fit.port_cut_elements,
                    "port_cut_volume_m3"=>fit.port_cut_volume_m3,"minimum_scaled_jacobian"=>fit.minimum_scaled_jacobian,
                    "uncut_volume_m3"=>fit.uncut_volume_m3,"uncut_relative_volume_defect"=>fit.uncut_relative_volume_defect,
                    "wall_volume_interval_m3"=>collect(fit.wall_volume_interval_m3))
            end for refinement in 0:1]
        elseif preflight==:connections
            assembly=binding.assembly;geometry=binding.mapping.geometry
            cylinder=geometry["metric"]=="cylindrical"
            arc_limit_m=cylinder ? 2geometry["length_m"] : 4pi*geometry["major_radius_m"]
            volumes=L5Full.reactor_source_volumes(assembly)
            source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,reshape(volumes,:,1),[14.1e6])
            rng=L5Full.MersenneTwister(199331)
            launches=[source(rng).position for _ in 1:12]
            field=shared_reactor_field(assembly)
            record["connection_field_scope"]=field.scope
            record["arc_limit_m"]=arc_limit_m
            record["connection_levels"]=[begin
                lines=L5Full.shared_wall_connections(assembly,launches;field,arc_limit_m,maximum_step_m,
                    trace_end_apertures=cylinder)
                results=[Dict("launch_m"=>line.launch_m,
                    "forward"=>Dict("status"=>string(line.forward.status),"arc_m"=>line.forward.arc_m,"position_m"=>line.forward.position_m),
                    "backward"=>Dict("status"=>string(line.backward.status),"arc_m"=>line.backward.arc_m,"position_m"=>line.backward.position_m))
                    for line in lines]
                outward=[finish.status for line in lines for finish in (line.forward,line.backward)]
                println(seed["topology"], " field step m=",maximum_step_m," wall strikes=",count(==(:material_wall),outward),
                    " aperture crossings=",count(==(:end_aperture),outward)," survived=",count(==(:within_finite_arc),outward))
                flush(stdout)
                Dict("maximum_step_m"=>maximum_step_m,"lines"=>results)
            end for maximum_step_m in (.08,.04)]
        end
        record
    end
    payload=Dict{String,Any}("schema"=>schema,
        "seed_file_sha256"=>bytes2hex(open(sha256,seed_path)),"verified_neutronic_geometries"=>verified,
        "transport_simulated"=>false,"full_physics_verified_net_gain"=>false)
    if preflight in (:warm,:wall)
        payload["thermal_solved"]=false
        payload["grid_model"]=preflight==:warm ?
            "Cartesian centre ownership; physical coverage estimated by four offset CSG chords per column" :
            "paired irradiation triangles extruded to HEX8; potentially port-cut cells excluded and bounded by volume"
        payload["source_sha256"]=N.experiment_source_hashes(FULL_ROOT,FULL_CODE)
    end
    preflight==:wall && (payload["mechanical_solved"]=false)
    if preflight==:connections
        payload["finite_arc_survival_certifies_closed_surface"]=false
        payload["burn_or_kinetics_solved"]=false
        payload["source_sha256"]=N.experiment_source_hashes(FULL_ROOT,FULL_CODE)
    end
    N.write_experiment_receipt(output,payload)
end

function verify_benchmark_k_dec_apertures(seed_path,output)
    require_full_lsf()
    N=L5Full.Neutronics
    evidence=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")
    seeds=filter(row->row["topology"]=="cylindrical",evidence["seeds"])
    seed=first(seeds)
    all(row->row["irradiation_mesh_sha256"]==seed["irradiation_mesh_sha256"],seeds) ||
        throw(ArgumentError("preflight requires one shared cylindrical geometry"))
    case=N.benchmark_i_geometry("cylindrical",seed["geometry_variables"];fine=seed["uses_fine_irradiation_geometry"])
    assembly=case.assembly
    assembly.geometry_sha256==seed["irradiation_mesh_sha256"] || throw(ArgumentError("DEC aperture geometry differs from Benchmark I"))
    volumes=L5Full.reactor_source_volumes(assembly)
    source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,reshape(volumes,:,1),[14.1e6])
    field=L5Full.shared_reactor_field(assembly)
    eV_J=L5Full.FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    levels=map([5e-10,2.5e-10]) do dt
        orbit=shared_geometry_orbit_support(assembly,source;field,trace_end_apertures=true,
            energies_keV=[3500.],durations_s=[3e-7],maximum_steps_s=[dt],particles_per_energy=96,seed=173104)
        row=only(orbit.rows)
        hits=filter(o->o.entrance==:end_aperture,row.outcomes)
        println("DEC aperture step s=",row.dt_s," crossings=",length(hits)," losses=",row.lost)
        flush(stdout)
        Dict("dt_s"=>row.dt_s,"measurement_duration_s"=>row.duration_s,"launched"=>row.n,"lost"=>row.lost,
            "unresolved"=>row.unresolved,"end_aperture_crossings"=>length(hits),
            "other_wall_hits"=>count(o->o.entrance==:other_wall,row.outcomes),
            "unresolved_wall_crossings"=>count(o->o.entrance==:unresolved,row.outcomes),
            "maximum_relative_energy_drift"=>row.max_energy_drift,"maximum_gyro_step"=>row.max_gyro_step,
            "aperture_parallel_energy_eV"=>[o.parallel_energy_J/eV_J for o in hits])
    end
    N.write_experiment_receipt(output,Dict("schema"=>"l5_benchmark_k_dec_aperture_preflight_v1",
        "seed_file_sha256"=>bytes2hex(open(sha256,seed_path)),"geometry_sha256"=>assembly.geometry_sha256,
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"field_scope"=>field.scope,
        "burn_or_collector_solved"=>false,"full_physics_verified_net_gain"=>false,"levels"=>levels))
end

function benchmark_k_neutron_screen(design,source;winding_exposure=nothing)
    N=L5Full.Neutronics
    assembly=design.assembly;deck=design.neutronics
    receiver=N.benchmark_i_receivers(assembly)
    tally=winding_exposure===nothing ? nothing : N.winding_tally_partition(assembly;segments_per_winding=16)
    winding_settings=tally===nothing ? NamedTuple() : (;voxel_index=tally.voxel_index,voxel_tracks=tally.voxel_tracks,
        winding_nextflight_regions=assembly.winding_regions,nextflight_voxel_tracks=tally.nextflight_tracks)
    raw=N.run_neutron_photon_transport(assembly.geometry,deck.materials,source;deck.settings...,seed=deck.seed,
        receiver_count=length(assembly.region_roles),primary_receiver=(point,region,direction)->region,winding_settings...)
    audit=Dict{String,Any}("histories"=>deck.settings.histories,"TBR"=>raw.mean[7],
        "TBR_sampling_lower"=>raw.mean[7]-3raw.standard_error[7],
        "receiver_area_quadrature_relative_error"=>receiver.quadrature_relative_error,"mapped_transport_computed"=>false)
    if tally!==nothing
        rate,exposure=winding_exposure
        winding=N.winding_radiation_metrics([raw],[rate],tally;irradiation_time_s=exposure)
        defect=raw.known_energy_mean_defect_eV;σ=raw.known_energy_standard_error_eV
        raw_z=σ>0 ? abs(defect)/σ : (iszero(defect) ? 0. : Inf)
        merge!(audit,Dict("pointwise_winding_heat_upper_W_m3"=>winding.peak_pointwise_heat_upper_W_m3,
            "pointwise_winding_fluence_upper_m2"=>winding.peak_pointwise_fluence_upper_m2,
            "winding_volume_average_heat_W_m3"=>winding.total_winding_heat_W/sum(tally.volumes_m3),
            "winding_estimator"=>raw.winding_estimator,"exposure_s"=>exposure,
            "winding_radiation_gate"=>N.benchmark_i_winding_screen(winding.peak_pointwise_heat_upper_W_m3,
                winding.peak_pointwise_fluence_upper_m2),
            "raw_energy_defect_eV"=>defect,"raw_energy_standard_error_eV"=>σ,"raw_energy_z"=>raw_z,
            "unresolved_Q_events_per_source"=>raw.mean[11],
            "MT5_events_by_nuclide"=>Dict(nuclide=>count for ((nuclide,mt),count) in raw.event_counts if mt==5),
            "limitations"=>raw.limitations))
    end
    try
        isempty(setdiff(findall(>(0),raw.primary_incidence_per_source),receiver.regions)) ||
            throw(ArgumentError("observed primary incidence has no resolved receiver area"))
        weighted=merge(raw,(;primary_incidence_per_source=raw.primary_incidence_per_source[receiver.regions],
            primary_incidence_standard_error=raw.primary_incidence_standard_error[receiver.regions]))
        reaction=N.transport_reaction_evidence([weighted],deck.materials;
            initial_nuclear_mass_energy_J=deck.initial_nuclear_mass_energy_J,bounded_inclusive=true)
        if tally!==nothing
            audit["aggregate_MT5_basis"]=get(reaction.row,"aggregate_MT5_basis","not_bounded")
            audit["evaluation_kerma_bound_eV"]=only(reaction.evaluation_kerma_bound)
            audit["aggregate_Q_interval_eV_per_source"]=[only(reaction.aggregate_lower),only(reaction.aggregate_upper)]
        end
        conditioned=N.conservation_conditioned_transport(weighted;
            maximum_raw_z=N.BENCHMARK_I_RAW_ENERGY_Z_LIMIT,reaction_evidence=reaction)
        roles=map(r->r==:first_wall ? :wall : r in (:blanket,:winding) ? r : :other,assembly.region_roles)
        m=design.mapping
        mapped=N.mapped_transport_response(m.geometry,m.shell_geometry,m.magnet,m.surfaces,assembly.geometry,
            [conditioned],deck.materials;region_roles=roles,receiver_area_m2=receiver.area_m2,
            winding_regions=assembly.winding_regions,initial_nuclear_mass_energy_J=deck.initial_nuclear_mass_energy_J,
            bounded_inclusive=true)
        audit["mapped_transport_computed"]=true
        audit["mapped_independent_balance"]=maximum(b.relative_defect for b in mapped.balances)
        if tally!==nothing
            audit["mapped_response"]=mapped.row
            audit["mapped_transport_declaration"]=mapped.declaration
            audit["regional_heat_eV_per_source"]=vec(sum(conditioned.regional_mean[1:2,:];dims=1))
            audit["mainline_neutron_map_passed"]=audit["mapped_independent_balance"]<1e-12 &&
                receiver.quadrature_relative_error<=.01
        end
    catch err
        (err isa ArgumentError || err isa DomainError) || rethrow()
        audit["mapping_reason"]=sprint(showerror,err)
    end
    audit
end

function verify_benchmark_k_open_neutron_window(seed_path,burn_path,state_path,output;spatial_reference_path=nothing)
    require_full_lsf()
    N=L5Full.Neutronics
    seed_hash=bytes2hex(open(sha256,seed_path))
    state_hash=bytes2hex(open(sha256,state_path))
    burn=N.read_experiment_receipt(burn_path,"l5_benchmark_k_open_burn_sol_v1")
    burn["seed_file_sha256"]==seed_hash && burn["state_file_sha256"]==state_hash ||
        throw(ArgumentError("neutron source must come from the signed open burn and field"))
    finest=only(filter(row->row["level"]==2,burn["rows"]))
    finest["status"]=="computed" && finest["quasi_stationary_burn_window"] &&
        finest["independent_balance"]<1e-6 && iszero(finest["numerical_floor_injection_J"]) ||
        throw(ArgumentError("neutron source requires the qualified finite burn window"))
    seed=first(filter(r->r["topology"]=="cylindrical",
        N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")["seeds"]))
    state=N.read_experiment_receipt(state_path,L5Full.K_TERMINAL_STATE_SCHEMA)
    state["geometry_sha256"]==burn["geometry_sha256"] || throw(ArgumentError("state and burn candidate geometry differ"))
    settings=(;histories=204_800,batch_size=256,retain_events=true,regional_covariance=true)
    library=N.load_processed_library()
    design=only(filter(d->d.assembly.geometry_sha256==state["geometry_sha256"],
        [L5Full.benchmark_k_open_aperture(seed,library,r;settings,seed_number=714280) for r in (.56,.64)]))
    assembly=design.assembly
    rate=finest["source_rate_s"]
    source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,reshape([rate],1,1),[finest["mean_neutron_energy_eV"]])
    if spatial_reference_path!==nothing
        response=N.read_experiment_receipt(spatial_reference_path,"l5_benchmark_k_open_neutron_window_v1")
        burn_hash=bytes2hex(open(sha256,burn_path))
        response["geometry_sha256"]==assembly.geometry_sha256 && response["state_file_sha256"]==state_hash &&
            response["burn_file_sha256"]==burn_hash && response["mean_neutron_energy_eV"]==finest["mean_neutron_energy_eV"] &&
            response["source_rate_s"]==rate && response["raw_neutronics"]["mainline_shell_response_matches"] ||
            throw(ArgumentError("spatial heat transfer requires the audited same-candidate mainline neutron response"))
        return verify_open_spatial_heat(design,source,rate,output;burn_hash,state_hash,
            reference_hash=bytes2hex(open(sha256,spatial_reference_path)))
    end
    println("K open same-window neutron audit histories=",settings.histories);flush(stdout)
    audit=benchmark_k_neutron_screen(design,source;winding_exposure=(rate,5*31_557_600.))
    magnet=N.benchmark_i_magnet_screen(design.case)
    if audit["mapped_transport_computed"]
        F=L5Full.FusionConceptStage01
        mapped_response=(;row=audit["mapped_response"],declaration=audit["mapped_transport_declaration"])
        window=(;mean_neutron_energy_eV=finest["mean_neutron_energy_eV"],source_rate_s=rate,
            duration_s=finest["window_duration_s"])
        geometry=deepcopy(design.mapping.geometry)
        geometry["neutron_transport"]=L5Full.reactor_burn_neutron_declaration(mapped_response,window;
            irradiation_time_s=audit["exposure_s"])
        normal=F.shell_neutron_transport(geometry,design.mapping.shell_geometry,design.mapping.magnet)
        audit["mainline_shell_birth_energy_eV"]=normal.source_neutron_energy_eV
        audit["mainline_shell_energy_balance"]=normal.energy_balance_relative_defect
        audit["mainline_shell_response_matches"]=normal.source_neutron_energy_eV==window.mean_neutron_energy_eV &&
            normal.energy_balance_relative_defect<1e-12
    end
    println("K open same-window neutron TBR sampling lower=",audit["TBR_sampling_lower"],
        " map=",audit["mapped_transport_computed"]);flush(stdout)
    N.write_experiment_receipt(output,Dict("schema"=>"l5_benchmark_k_open_neutron_window_v1",
        "geometry_sha256"=>assembly.geometry_sha256,"seed_file_sha256"=>seed_hash,"state_file_sha256"=>state_hash,
        "burn_file_sha256"=>bytes2hex(open(sha256,burn_path)),"source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),
        "mean_neutron_energy_eV"=>finest["mean_neutron_energy_eV"],"source_rate_s"=>rate,
        "source_scope"=>"uniform spatial source with the measured mean neutron energy from the finite burn window",
        "fluence_scope"=>"five full power years at the measured finite-window mean source rate",
        "mainline_magnet_passed"=>magnet.passed,"raw_neutronics"=>audit,"full_physics_verified_net_gain"=>false))
end

function verify_benchmark_k_open_mainline(seed_path,source_path,state_path,neutron_path,output;
    finite_window_only=false,replay_path=nothing,project_window_start=false,project_fuel_inlet=false)
    require_full_lsf()
    F=L5Full.FusionConceptStage01;N=L5Full.Neutronics;C=L5Full.GK.Coils
    source=N.read_experiment_receipt(source_path,"l5_benchmark_k_open_burn_sol_v1")
    neutron=N.read_experiment_receipt(neutron_path,"l5_benchmark_k_open_neutron_window_v1")
    seeds=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")
    seed_hash=bytes2hex(open(sha256,seed_path));state_hash=bytes2hex(open(sha256,state_path))
    source["seed_file_sha256"]==neutron["seed_file_sha256"]==seed_hash &&
        source["state_file_sha256"]==neutron["state_file_sha256"]==state_hash &&
        source["geometry_sha256"]==neutron["geometry_sha256"] ||
        throw(ArgumentError("mainline probe needs a single source, field, and mapped geometry"))
    load=only(filter(r->r["level"]==2,source["rows"]))
    load["status"]=="computed" &&
        load["quasi_stationary_burn_window"] && load["independent_balance"]<1e-6 &&
        iszero(load["numerical_floor_injection_J"]) || throw(ArgumentError("mainline probe needs an audited burn window"))
    neutron_window,source_difference=benchmark_k_mapped_burn_window(load,source,neutron;project_window_start)
    seed=first(filter(r->r["topology"]=="cylindrical",seeds["seeds"]))
    candidates=map((.56,.64)) do radius
        controls=Float64.(seed["geometry_variables"]);controls[6]=radius
        N.benchmark_i_geometry("cylindrical",controls;fine=seed["uses_fine_irradiation_geometry"])
    end
    case=only(filter(c->c.assembly.geometry_sha256==source["geometry_sha256"],candidates))
    state=L5Full.read_k_terminal_state(state_path,case.assembly)
    _,ion,electron=L5Full.benchmark_k_kinetic_species(state,(0.,0.,0.))
    raw=neutron["raw_neutronics"]
    raw["mainline_shell_response_matches"] && raw["mainline_shell_energy_balance"]<1e-12 ||
        throw(ArgumentError("signed source has no accepted ordinary mainline transport"))
    config=C.default_bridge_reference()
    geometry=deepcopy(case.g)
    config["geometry"]=geometry
    geometry["neutron_transport"]=Dict{String,Any}()
    C.bridge_configure_transport!(config,geometry,C.CylinderRegion(geometry["radius_m"],geometry["length_m"]/2),case.magnet.coils)
    mapping=(;row=raw["mapped_response"],declaration=raw["mapped_transport_declaration"])
    geometry["neutron_transport"]=L5Full.reactor_burn_neutron_declaration(mapping,neutron_window;
        irradiation_time_s=raw["exposure_s"])
    config["case"]["id"]=finite_window_only ? "l5_benchmark_k_open_mainline_finite_window" : "l5_benchmark_k_open_mainline"
    project_window_start && (config["case"]["id"]="l5_benchmark_k_open_mainline_projected_window_start")
    project_fuel_inlet && (config["case"]["id"]="l5_benchmark_k_open_mainline_metered_feed")
    config["case"]["name"]="Benchmark K matched open-mirror nominal mainline assessment"
    push!(config["case"]["model_gaps"],"Mainline nominal shell trajectory with the matched geometry and source card; separate from the seven-pillar production assessment.")
    config["run"]["shells"]=length(case.shells.centers)
    config["run"]["shell_edges_m"]=copy(case.shells.edges)
    config["rf"]["power_W"]=load["plant_source"]["measured_auxiliary_deposition_W"]
    config["rf"]["footprint_m"]=.55geometry["radius_m"]
    config["dt_fuel"]["particles_per_species_s"]=load["plant_source"]["injected_tritium_atoms_s"]
    config["plasma"]["axis_density_m3"]=electron.density_m3
    config["plasma"]["edge_density_fraction"]=1.
    e=F.Types.SI_ELEMENTARY_CHARGE_C
    for (label,s) in (("electron",electron),("ion",ion))
        config["plasma"]["initial_$(label)_axis_eV"]=s.temperature_J/e
        config["plasma"]["initial_$(label)_edge_eV"]=s.temperature_J/e
    end
    task=F.ConceptTask(;duration_s=neutron_window.duration_s,step_s=neutron_window.duration_s/10,
        require_engineering_bounds=true)
    result=Dict{String,Any}("schema"=>"l5_benchmark_k_open_mainline_assessment_v1",
        "geometry_sha256"=>case.assembly.geometry_sha256,"seed_file_sha256"=>seed_hash,"state_file_sha256"=>state_hash,
        "source_file_sha256"=>bytes2hex(open(sha256,source_path)),"neutron_file_sha256"=>bytes2hex(open(sha256,neutron_path)),
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"status"=>"uncomputed",
        "finite_window_only"=>finite_window_only,
        "full_physics_verified_net_gain"=>false,"l5_full_all_physics_pillars_closed"=>false)
    try
        if project_window_start
            result["initial_state_projection"]=L5Full.project_open_burn_shell_start!(config,
                load["initial_inventory_moments"],sum(case.shells.volumes_m3))
            result["upstream_window_s"]=[load["window_start_s"],load["window_start_s"]+load["window_duration_s"]]
            result["burn_to_frozen_mapping_maximum_relative_difference"]=source_difference
            result["burn_window_replay_maximum_relative_difference"]=load["window_replay_maximum_relative_difference"]
            push!(config["case"]["model_gaps"],"Uniform shell initial thermal moments are projected from the upstream window; fast-alpha and radial profiles remain unresolved.")
        end
        if project_fuel_inlet
            charge=result["initial_state_projection"]["native_fuel_displaced_charge_fraction"]
            result["fuel_inlet_projection"]=L5Full.project_open_burn_fuel_inlet!(config,load["plant_source"],charge)
            append!(config["case"]["model_gaps"],result["fuel_inlet_projection"]["limitations"])
        end
        prepared=F.shell_geometry_inputs(config,case.shells)
        throat=2π*sum(diff(case.shells.edges.^2)./prepared.coil.ratios)
        area=source["target_area_m2"]
        # Use the measured collector projection with the nominal mainline throat.
        0<throat<=area || throw(DomainError((throat,area),"measured collector projection cannot enclose the nominal shell throat"))
        config["target"]["incidence_angle_rad"]=π/2
        config["target"]["flux_expansion"]=area/throat
        config["target"]["base_area_m2"]=area
        result["nominal_throat_area_m2"]=throat
        result["declared_collector_area_m2"]=area
        result["irradiation_time_s"]=geometry["neutron_transport"]["irradiation_time_s"]
        result["status"]="inputs_bound"
        N.write_experiment_receipt(output,result)
        model=F.plasma_concept(config,task)
        result["status"]="compiled"
        N.write_experiment_receipt(output,result)
        assessed=if finite_window_only
            checkpoint_path=joinpath(dirname(output),"benchmark_k_open_mainline_finite_checkpoint.toml")
            replay=L5Full.mainline_finite_window_assessment(model,task;checkpoint_path,replay_path)
            result["finite_window"]=replay.snapshot
            account=get(replay.snapshot,"account_evidence",nothing)
            if project_window_start && account!==nothing && haskey(account["energy"],"release_terms")
                window=(;fusion_power_W=load["fusion_power_W"],duration_s=load["window_duration_s"],
                    window_port_drift_W=load["window_port_drift_W"])
                reference=(;fusion_power_W=load["previous_fidelity_fusion_power_W"])
                result["burn_source_comparison"]=L5Full.mainline_burn_release_evidence(
                    account["energy"],window,reference)
            end
            if project_fuel_inlet && account!==nothing && haskey(account["boundaries"],"cold_fuel_in") &&
                    haskey(account["boundaries"]["cold_fuel_in"],"energy_input_J")
                recorded=account["boundaries"]["cold_fuel_in"]["energy_input_J"]
                fuel=result["fuel_inlet_projection"]
                expected=fuel["expected_feed_enthalpy_W"]*load["window_duration_s"]
                fuel["recorded_feed_enthalpy_J"]=recorded
                fuel["expected_feed_enthalpy_J"]=expected
                fuel["feed_enthalpy_relative_difference"]=abs(expected-recorded)/expected
            end
            replay.assessment
        else
            nominal=F.assess_plasma_concept(model,task)
            result["hard_reasons"]=nominal["hard_reasons"]
            nominal
        end
        if assessed!==nothing
            result["support"]=[Dict(k=>row[k] for k in ("status","reason","relative_conservation_defect") if haskey(row,k))
                for row in assessed["support"]]
        end
        result["status"]=assessed===nothing ? "assessment_unavailable" : "assessed"
        if assessed===nothing && finite_window_only
            result["reason"]=result["finite_window"]["reason"]
        end
        solved=assessed!==nothing && !isempty(assessed["support"]) && first(assessed["support"])["status"]=="computed"
        if solved
            name=finite_window_only ? "benchmark_k_open_mainline_finite_hifi.toml" : "benchmark_k_open_mainline_hifi.toml"
            path=joinpath(dirname(output),name)
            bundle=F.export_hifi_verification_bundle(config,assessed,path)
            result["mainline_bundle_file"]=name
            result["mainline_bundle_sha256"]=bytes2hex(open(sha256,path))
            result["missing_inputs"]=bundle["missing_inputs"]
            result["status"]=isempty(bundle["missing_inputs"]) ? "exported_complete_inputs" : "exported_incomplete_inputs"
        end
    catch err
        err isa Union{ArgumentError,DomainError,DimensionMismatch,F.SemanticAssemblyError} || rethrow()
        replay_path===nothing || (result["status"]="checkpoint_replay_failed")
        result["reason"]=sprint(showerror,err)
    end
    N.write_experiment_receipt(output,result)
end

function benchmark_k_mapped_burn_window(load,source,neutron;project_window_start=false)
    keys=("mean_neutron_energy_eV","source_rate_s")
    mapped=(;mean_neutron_energy_eV=neutron[first(keys)],source_rate_s=neutron[last(keys)],
        duration_s=load["window_duration_s"])
    all(x->isfinite(x) && x>0,values(mapped)) && all(k->isfinite(load[k]) && load[k]>0,keys) ||
        throw(ArgumentError("mainline probe needs positive measured and mapped source moments"))
    difference=maximum(abs(load[k]-neutron[k])/neutron[k] for k in keys)
    replay_difference=load["window_replay_maximum_relative_difference"]
    if project_window_start
        reference=get(source,"dec_reference_burn_file_sha256",nothing)
        reference isa String && reference==get(neutron,"burn_file_sha256",nothing) &&
            0<=replay_difference<=1e-12 && difference<=1e-12 ||
            throw(ArgumentError("replayed start state does not bind the archived mapped burn source"))
    else
        iszero(replay_difference) && iszero(difference) ||
            throw(ArgumentError("mainline probe needs the measured and mapped burn source"))
    end
    mapped,difference
end

function write_benchmark_k_warm_field(receipt_path,indices,heat_W,error_W)
    name=splitext(basename(receipt_path))[1]*"_field.toml"
    folder=dirname(abspath(receipt_path))
    mkpath(folder)
    temporary,io=mktemp(folder)
    try
        # The parent receipt hashes the physical arrays as streamed bytes. This
        # avoids repeated TOML parsing of the large deposition field on CPU.
        TOML.print(io,Dict("warm_cell_indices"=>indices,"warm_cell_heat_W"=>heat_W,
            "warm_cell_standard_error_W"=>error_W);sorted=true)
        close(io)
        digest=bytes2hex(open(sha256,temporary))
        Base.Filesystem.rename(temporary,joinpath(folder,name))
        return name,digest
    finally
        isopen(io) && close(io)
        isfile(temporary) && rm(temporary)
    end
end

function verify_open_spatial_heat(design,source,rate,output;burn_hash,state_hash,reference_hash)
    N=L5Full.Neutronics;P=L5Full.Plant;assembly=design.assembly
    warm=L5Full.benchmark_k_warm_mesh(assembly;maximum_cell_m=.035)
    grid=warm.grid;n=length(grid.volumes_m3)
    voxels=L5Full.reactor_heat_voxels(assembly,grid;cell_regions=warm.cell_regions)
    deck=design.neutronics
    println("K open spatial transport histories=",deck.settings.histories," warm cells=",n);flush(stdout)
    raw=N.run_neutron_photon_transport(assembly.geometry,deck.materials,source;deck.settings...,seed=deck.seed,
        voxel_index=voxels.voxel_index)
    payload=Dict{String,Any}("schema"=>"l5_benchmark_k_open_spatial_heat_v1","geometry_sha256"=>assembly.geometry_sha256,
        "burn_file_sha256"=>burn_hash,"state_file_sha256"=>state_hash,"mainline_neutron_file_sha256"=>reference_hash,
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"source_rate_s"=>rate,
        "histories"=>deck.settings.histories,"warm_cells"=>n,"spacing_m"=>collect(warm.spacing_m),
        "region_mesh_audit"=>[Dict(string(k)=>v for (k,v) in pairs(r)) for r in warm.regions],
        "raster_unassigned_heat_eV_per_source"=>sum(raw.mean[3:4])-sum(values(raw.voxel_heat_eV_per_source)),
        "spatial_heat_transfer_passed"=>false,"full_physics_verified_net_gain"=>false)
    try
        transfer=L5Full.bounded_reactor_transport(raw,deck.materials,only(deck.initial_nuclear_mass_energy_J),
            voxels.cell_count;voxels.relocated_tag_offset)
        cell_map=Dict(i=>(i<=n ? i : 0) for i in 1:voxels.cell_count)
        volume=P.transport_heat_source(transfer,grid,rate;require_full_coverage=false,cell_map)
        eV_J=L5Full.FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
        cold=sum(transfer.regional_mean[1:2,assembly.winding_regions])*rate*eV_J
        defect=abs(volume.mapped_heat_W+cold-volume.total_transport_heat_W)/max(volume.total_transport_heat_W,floatmin())
        nonzero=findall(>(0),volume.heat_W)
        field_name,field_digest=write_benchmark_k_warm_field(output,nonzero,volume.heat_W[nonzero],
            volume.cell_standard_error_W[nonzero])
        adjacent_bound=iszero(transfer.largest_heat_relocation_ring) ? 0. :
            (transfer.largest_heat_relocation_ring+.5)*norm(collect(warm.spacing_m))
        physical_bound=transfer.physical_receiver_heat_eV_per_source>0 ? voxels.physical_receiver_radius_m : 0.
        merge!(payload,Dict("warm_heat_W"=>volume.mapped_heat_W,"cold_winding_heat_W"=>cold,
            "total_transport_heat_W"=>volume.total_transport_heat_W,"coverage_relative_defect"=>defect,
            "relocated_warm_heat_W"=>transfer.relocated_heat_eV_per_source*rate*eV_J,
            "physically_located_fallback_W"=>transfer.physical_receiver_heat_eV_per_source*rate*eV_J,
            "largest_heat_relocation_ring"=>transfer.largest_heat_relocation_ring,
            "relocation_distance_upper_m"=>max(adjacent_bound,physical_bound),
            "spatial_heat_transfer_passed"=>defect<1e-12,
            "warm_cell_count_with_heat"=>length(nonzero),"warm_cell_field_file"=>field_name,
            "warm_cell_field_sha256"=>field_digest,
            "receiver_scope"=>"finite volumes with same-region cut-cell projection and separate cold winding tallies"))
    catch err
        (err isa ArgumentError || err isa DomainError) || rethrow()
        payload["reason"]=sprint(showerror,err)
    end
    println("K open spatial transport coverage passed=",payload["spatial_heat_transfer_passed"]);flush(stdout)
    N.write_experiment_receipt(output,payload)
end

function verify_benchmark_k_open_winding_support(seed_path,burn_path,output)
    require_full_lsf()
    N=L5Full.Neutronics;P=L5Full.Plant
    input=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")
    burn=N.read_experiment_receipt(burn_path,"l5_benchmark_k_open_burn_sol_v1")
    seed_hash=bytes2hex(open(sha256,seed_path))
    burn["seed_file_sha256"]==seed_hash ||
        throw(ArgumentError("open burn receipt uses a different seed declaration"))
    seed=first(filter(row->row["topology"]=="cylindrical",input["seeds"]))
    variables=Float64.(seed["geometry_variables"])
    candidates=map((.56,.64)) do radius
        controls=copy(variables)
        controls[6]=radius
        (;radius,case=N.benchmark_i_geometry("cylindrical",controls;fine=seed["uses_fine_irradiation_geometry"]))
    end
    matched=filter(c->c.case.assembly.geometry_sha256==burn["geometry_sha256"],candidates)
    length(matched)==1 || throw(ArgumentError("open winding structures must match exactly one burn-window geometry"))
    case=only(matched).case
    assembly=case.assembly
    coils=assembly.mainline_coils
    mapping=(;geometry=case.g,shell_geometry=case.shells)
    cases=map((.095,.105)) do width
        support=L5Full.benchmark_k_cooled_winding_support(assembly,mapping;support_half_width_m=width)
        per_winding=Vector{Dict{String,Any}}(undef,length(coils))
        Threads.@threads for i in eachindex(coils)
            grids=map(((4,2),(8,4))) do (cells,layers)
                model=L5Full.benchmark_k_winding_model(coils[i],support.cards[i];core_cells=cells,support_layers=layers)
                solved=P.evaluate_winding_fea(model.sweep,coils,model.winding_material,model.support_material;model.settings...)
                Dict("hex8_elements"=>size(model.sweep.mesh.cells,2),"support_area_m2"=>model.sweep.support_area_m2,
                    "support_peak_von_mises_Pa"=>solved.support_peak_von_mises_Pa,
                    "winding_elastic_strain_peak"=>solved.winding_elastic_strain_peak,
                    "force_balance_relative_defect"=>solved.net_force_relative_defect,
                    "mainline_0d_stress_Pa"=>solved.mainline_0d.max_stress)
            end
            coarse,fine=grids
            stress=fine["support_peak_von_mises_Pa"];strain=fine["winding_elastic_strain_peak"]
            stress_upper=stress+abs(stress-coarse["support_peak_von_mises_Pa"])
            strain_upper=strain+abs(strain-coarse["winding_elastic_strain_peak"])
            per_winding[i]=Dict("winding_index"=>i,"coarse"=>coarse,"fine"=>fine,
                "support_stress_upper_Pa"=>stress_upper,"winding_strain_upper"=>strain_upper,
                "support_screen_passed"=>stress_upper<=7e8 && strain_upper<=.004 &&
                    maximum(row["force_balance_relative_defect"] for row in grids)<1e-6)
        end
        Dict("support_half_width_m"=>width,"radial_clearance_m"=>support.evidence.radial_clearance_m,
            "axial_bore_clearance_m"=>support.evidence.port_envelope_clearance_m,
            "windings"=>per_winding,"all_windings_passed"=>all(r->r["support_screen_passed"],per_winding))
    end
    N.write_experiment_receipt(output,Dict("schema"=>"l5_benchmark_k_open_winding_support_v1",
        "geometry_sha256"=>assembly.geometry_sha256,"burn_file_sha256"=>bytes2hex(open(sha256,burn_path)),
        "seed_file_sha256"=>seed_hash,"rows"=>collect(cases),
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),
        "limitations"=>["four co-cooled prescribed support pads per winding, derived from Benchmark J",
            "elastic isotropic material model without contact slip, pre-stress or strand-scale redistribution",
            "upper screen adds the observed section refinement difference; not an interval proof"],
        "full_physics_verified_net_gain"=>false))
end

function replay_benchmark_k_open_fuel(plant_source_path,neutron_path,seed_path,output)
    N=L5Full.Neutronics;P=L5Full.Plant
    source=N.read_experiment_receipt(plant_source_path,"l5_benchmark_k_open_burn_sol_v1")
    neutron=N.read_experiment_receipt(neutron_path,"l5_benchmark_k_open_neutron_window_v1")
    seeds=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")
    seed_hash=bytes2hex(open(sha256,seed_path))
    source["geometry_sha256"]==neutron["geometry_sha256"] &&
        source["state_file_sha256"]==neutron["state_file_sha256"] &&
        source["seed_file_sha256"]==neutron["seed_file_sha256"]==seed_hash &&
        source["dec_reference_burn_file_sha256"]==neutron["burn_file_sha256"] ||
        throw(ArgumentError("fuel replay needs matched burn, breeding and engineering declarations"))
    window=only(source["rows"]);ports=window["plant_source"];response=neutron["raw_neutronics"]
    window["source_rate_s"]==neutron["source_rate_s"] && window["window_replay_maximum_relative_difference"]==0. &&
        ports["signed_boundary_relative_defect"]<1e-6 && response["mainline_shell_response_matches"] ||
        throw(ArgumentError("fuel replay needs the audited same-window source rate and breeding response"))
    rates=(response["TBR"],response["TBR_sampling_lower"])
    fraction=ports["tritium_burn_fraction"]
    counts=get(ports,"signed_particle_ports_s",Dict())
    all(k->haskey(counts,k),("quasineutral_fuel","edge_neutral_gas","neutral_pump","cx_neutrals")) ||
        throw(ArgumentError("fuel replay requires the original isotope-resolved signed gas and exhaust ports"))
    neutral=-counts["neutral_pump"][2]
    split=get(ports,"neutral_exhaust_particles_s",nothing)
    pump_cases=if split===nothing
        (("unresolved_pump_none",0.),("unresolved_pump_all",neutral))
    else
        pumped=split["pumped"]["tritium_atoms_s"]
        isapprox(pumped+split["cold_escape"]["tritium_atoms_s"],neutral;rtol=1e-12,atol=0) ||
            throw(ArgumentError("tritium exhaust decomposition differs from the signed port"))
        (("measured_pump",pumped),)
    end
    processing=findfirst(==("processing_s"),seeds["plant_control_order"])
    @assert processing!==nothing "Benchmark J fuel declaration must identify its processing residence time"
    rows=Dict{String,Any}[]
    for seed in seeds["seeds"]
        seed["topology"]=="cylindrical" || continue
        residence=(.1,600.,1800.,seed["plant_controls"][processing])
        for (kind,tbr) in zip(("nominal","sampling_lower"),rates), (collection,pumped) in pump_cases
            rate=window["source_rate_s"]
            source_ports=(;burn_atoms_s=rate,core_feed_atoms_s=counts["quasineutral_fuel"][2],
                edge_feed_atoms_s=counts["edge_neutral_gas"][2],charge_exchange_tritium_atoms_s=-counts["cx_neutrals"][2],
                pumped_tritium_atoms_s=pumped,escaped_cold_tritium_atoms_s=neutral-pumped)
            params=L5Full.reactor_fuel_cycle_parameters(source_ports,(;residence_s=residence,permeation_s_inv=ntuple(_->1e-8,5)))
            if params===nothing || tbr<0
                push!(rows,Dict("benchmark_J_front_index"=>seed["benchmark_J_front_index"],"breeding_basis"=>kind,
                    "collection"=>collection,"TBR"=>tbr,"status"=>"steady_projection_unavailable"))
                continue
            end
            model=P.TritiumFuelCycle(;burn_atoms_s=rate,TBR=tbr,params...)
            fuel=P.tritium_startup_inventory(model;horizon_s=31_557_600.)
            @assert fuel.trajectory.maximum_atomic_relative_defect<1e-12
            push!(rows,Dict("benchmark_J_front_index"=>seed["benchmark_J_front_index"],"breeding_basis"=>kind,
                "TBR"=>tbr,"residence_s"=>collect(residence),"startup_inventory_kg"=>fuel.startup_inventory_kg,
                "collection"=>collection,"stationary"=>L5Full.Receipts.portable_mhd(fuel.stationary),
                "doubling_time_s"=>something(fuel.doubling_time_s,"not_reached"),
                "one_year_reserve_kg"=>last(fuel.trajectory.inventory_kg[5,:]),
                "steady_available_surplus_kg_s"=>fuel.steady_available_surplus_kg_s,
                "injection_demand_kg_s"=>fuel.injection_demand_kg_s,"fuel_inventory_defect"=>fuel.trajectory.maximum_atomic_relative_defect,
                "numerical_floor_injection_J"=>fuel.trajectory.numerical_floor_injection_J))
        end
    end
    !isempty(rows) || throw(ArgumentError("no open engineering fuel declarations are available"))
    N.write_experiment_receipt(output,Dict("schema"=>"l5_benchmark_k_open_fuel_window_v1",
        "geometry_sha256"=>source["geometry_sha256"],"plant_source_file_sha256"=>bytes2hex(open(sha256,plant_source_path)),
        "mainline_neutron_file_sha256"=>bytes2hex(open(sha256,neutron_path)),"seed_file_sha256"=>seed_hash,
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),
        "burn_atoms_s"=>window["source_rate_s"],"measured_tritium_burn_fraction"=>fraction,
        "model_scope"=>"Benchmark J open fuel-loop residence times and loss coefficients at the measured constant K burn duty",
        "permeation_s_inv"=>fill(1e-8,5),"horizon_s"=>31_557_600.,"rows"=>rows,"full_physics_verified_net_gain"=>false))
end

function verify_benchmark_k_open_apertures(seed_path,output)
    require_full_lsf()
    N=L5Full.Neutronics
    evidence=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")
    seeds=filter(row->row["topology"]=="cylindrical",evidence["seeds"])
    seed=first(seeds)
    all(row->row["irradiation_mesh_sha256"]==seed["irradiation_mesh_sha256"],seeds) ||
        throw(ArgumentError("aperture comparison needs one shared cylindrical basis"))
    library=N.load_processed_library()
    settings=(;histories=4096,batch_size=128,retain_events=true,regional_covariance=true)
    rows=map([.56,.64]) do radius
        design=L5Full.benchmark_k_open_aperture(seed,library,radius;settings,seed_number=174209)
        assembly=design.assembly;geometry=design.mapping.geometry
        volumes=L5Full.reactor_source_volumes(assembly)
        source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,reshape(volumes,:,1),[14.1e6])
        rng=L5Full.MersenneTwister(199331)
        launches=[source(rng).position for _ in 1:12]
        lines=L5Full.shared_wall_connections(assembly,launches;arc_limit_m=2geometry["length_m"],
            maximum_step_m=.04,trace_end_apertures=true)
        outcomes=[exit for line in lines for exit in (line.forward,line.backward)]
        hits=filter(o->o.status==:end_aperture,outcomes)
        deck=design.neutronics
        magnet=N.benchmark_i_magnet_screen(design.case)
        audit=Dict{String,Any}("port_radius_m"=>radius,"geometry_variables"=>design.variables,
            "uses_fine_irradiation_geometry"=>seed["uses_fine_irradiation_geometry"],
            "geometry_sha256"=>assembly.geometry_sha256,"basis_geometry_sha256"=>design.basis_geometry_sha256,
            "launched_directions"=>length(outcomes),"aperture_crossings"=>length(hits),
            "aperture_connection_lengths_m"=>[o.arc_m for o in hits],
            "material_wall_hits"=>count(o->o.status==:material_wall,outcomes),
            "straight_port_clearance_m"=>design.case.port_gap,"radial_clearance_m"=>design.mapping.magnet.build.clearance,
            "mainline_magnet_passed"=>magnet.passed,"quench_hotspot_index"=>magnet.hotspot,
            "first_wall_remaining_volume_m3"=>design.wall_volume.remaining_m3,
            "first_wall_removed_volume_m3"=>design.wall_volume.removed_m3,
            "initial_nuclear_mass_energy_J"=>deck.initial_nuclear_mass_energy_J)
        merge!(audit,benchmark_k_neutron_screen(design,source))
        println("K axial bore m=",radius," wall outlets=",length(hits),"/",length(outcomes),
            " TBR sampling lower=",audit["TBR_sampling_lower"]," mainline mapped=",audit["mapped_transport_computed"])
        flush(stdout)
        audit
    end
    N.write_experiment_receipt(output,Dict("schema"=>"l5_benchmark_k_open_aperture_comparison_v1",
        "seed_file_sha256"=>bytes2hex(open(sha256,seed_path)),"source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),
        "field_scope"=>"vacuum coil field", "coupled_candidate_solved"=>false,
        "full_physics_verified_net_gain"=>false,"rows"=>rows))
end

function verify_benchmark_k_closed_excitation(seed_path,winding_path,output)
    require_full_lsf()
    N=L5Full.Neutronics
    seed=first(filter(row->row["topology"]=="toroidal",
        N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")["seeds"]))
    archived=TOML.parsefile(winding_path)
    library=N.load_processed_library()
    settings=(;histories=4096,batch_size=128,retain_events=true,regional_covariance=true)
    rows=map([.40,.44]) do factor
        design=L5Full.benchmark_k_closed_excitation(seed,archived,library,factor;settings,seed_number=174401)
        assembly=design.assembly;geometry=design.mapping.geometry
        magnet=N.benchmark_i_magnet_screen(design.case)
        volumes=L5Full.reactor_source_volumes(assembly)
        source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,reshape(volumes,:,1),[14.1e6])
        rng=L5Full.MersenneTwister(199331)
        launches=[source(rng).position for _ in 1:12]
        field=L5Full.shared_reactor_field(assembly)
        axis=design.axis_seed_RZ_m
        arc_limit_m=4pi*geometry["major_radius_m"]
        lines=L5Full.shared_wall_connections(assembly,launches;field,arc_limit_m,maximum_step_m=.04)
        outcomes=[last for line in lines for last in (line.forward,line.backward)]
        audit=Dict{String,Any}("current_scale"=>factor,"geometry_sha256"=>assembly.geometry_sha256,
            "parent_winding_sha256"=>design.winding_record_sha256,"port_phase_rad"=>design.port_phase_rad,
            "mainline_magnet_passed"=>magnet.passed,"quench_hotspot_index"=>magnet.hotspot,
            "coil_peak_field_T"=>design.mapping.magnet.loads.max_field,
            "archived_axis_sample_field_T"=>norm(first(field.sample((axis[1],0.,axis[2])))),
            "radial_clearance_m"=>design.mapping.magnet.build.clearance,"straight_port_clearance_m"=>design.case.port_gap,
            "shield_m"=>geometry["radial_build"]["shield_m"],"arc_limit_m"=>arc_limit_m,
            "initial_nuclear_mass_energy_J"=>design.neutronics.initial_nuclear_mass_energy_J,
            "launched_directions"=>length(outcomes),"stayed_inside_sampled_arc"=>count(o->o.status==:within_finite_arc,outcomes),
            "material_wall_hits"=>count(o->o.status==:material_wall,outcomes),
            "unresolved_connections"=>count(o->o.status==:unresolved,outcomes))
        println("K closed excitation factor=",factor," magnet=",magnet.passed," finite line survival=",audit["stayed_inside_sampled_arc"])
        flush(stdout)
        if magnet.passed
            merge!(audit,benchmark_k_neutron_screen(design,source))
            println("K closed excitation factor=",factor," TBR sampling lower=",audit["TBR_sampling_lower"],
                " mainline mapped=",audit["mapped_transport_computed"])
            flush(stdout)
        end
        audit
    end
    N.write_experiment_receipt(output,Dict("schema"=>"l5_benchmark_k_closed_excitation_comparison_v1",
        "seed_file_sha256"=>bytes2hex(open(sha256,seed_path)),"winding_file_sha256"=>bytes2hex(open(sha256,winding_path)),
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"field_scope"=>"vacuum coil field",
        "coupled_candidate_solved"=>false,"full_physics_verified_net_gain"=>false,"rows"=>rows))
end

function verify_benchmark_k_archived_g_windings(seed_path,oracle_path,output,alpha_archives...)
    require_full_lsf()
    N=L5Full.Neutronics;GK=L5Full.GK;C=GK.Coils
    seed=first(filter(row->row["topology"]=="toroidal",
        N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")["seeds"]))
    oracle=TOML.parsefile(oracle_path)
    payload=oracle["payload"]
    payload["schema"]==GK.GK_ORACLE_SCHEMA && payload["julia_version"]==string(VERSION) &&
        payload["full_physics_verified_net_gain"]===false &&
        oracle["sha256"]==GK.GK_RECEIPTS.payload_sha256(payload) ||
        throw(ArgumentError("archived Benchmark G winding oracle hash or contract mismatch"))
    case=GK.benchmark_g_start(seed=payload["seed"])
    library=N.load_processed_library()
    oracle_hash=bytes2hex(open(sha256,oracle_path))
    candidates=NamedTuple[]
    if isempty(alpha_archives)
        append!(candidates,[(;origin="Benchmark G",windings=C.windings(case.layout,Float64.(row["parameters"])),
            region=case.region,observations=row["refined"],input_sha256=oracle_hash) for row in payload["rows"]])
    end
    for path in alpha_archives
        archived=TOML.parsefile(path)
        region=C.parse_bridge_region(archived["mainline_audit"]["region"])
        region isa C.TorusRegion || throw(ArgumentError("archived winding choice must be toroidal"))
        push!(candidates,(;origin="L5 Alpha",windings=C.import_seed(path),region,
            observations=Dict{String,Any}(),input_sha256=bytes2hex(open(sha256,path))))
    end
    rows=Vector{Dict{String,Any}}(undef,length(candidates))
    Threads.@threads for i in eachindex(rows)
        candidate=candidates[i]
        (;windings,region)=candidate
        core=C.bridge_closed_core(windings,region)
        audit=C.engineering_audit(windings,region;closed_core=core)
        audit["closed_core"]=core
        row=Dict{String,Any}("archive_row"=>i,"origin"=>candidate.origin,"input_file_sha256"=>candidate.input_sha256,
            "winding_sha256"=>audit["winding_sha256"],"archived_transport"=>candidate.observations,"mainline_closed_core"=>core,
            "engineering_violations"=>audit["engineering_violations"],"K_geometry_screen_passed"=>false)
        if core["status"]=="met"
            seed_file=joinpath(dirname(output),"benchmark_k_archived_winding_$i.toml")
            mkpath(dirname(seed_file))
            C.export_seed(seed_file,windings,audit)
            row["winding_seed_file"]=basename(seed_file)
            row["winding_seed_sha256"]=bytes2hex(open(sha256,seed_file))
            trials=map(candidate.origin=="Benchmark G" ? (1.,) : (.40,.44)) do scale
                attempt=Dict{String,Any}("current_scale"=>scale,"mainline_magnet_passed"=>false)
                try
                    design=L5Full.benchmark_k_closed_excitation(seed,TOML.parsefile(seed_file),library,scale;
                        settings=NamedTuple(),seed_number=174401)
                    magnet=N.benchmark_i_magnet_screen(design.case)
                    merge!(attempt,Dict("mainline_magnet_passed"=>magnet.passed,
                        "radial_clearance_m"=>design.mapping.magnet.build.clearance,
                        "straight_port_clearance_m"=>design.case.port_gap,"geometry_sha256"=>design.assembly.geometry_sha256))
                catch err
                    (err isa ArgumentError || err isa DomainError) || rethrow()
                    attempt["K_geometry_limitation"]=sprint(showerror,err)
                end
                attempt
            end
            row["K_magnet_trials"]=collect(trials)
            row["K_geometry_screen_passed"]=any(r->r["mainline_magnet_passed"],trials)
        end
        rows[i]=row
        println("Archived winding ",i," closed core=",core["status"]," K clearance/magnet=",row["K_geometry_screen_passed"])
        flush(stdout)
    end
    N.write_experiment_receipt(output,Dict("schema"=>"l5_benchmark_k_archived_windings_v1",
        "oracle_file_sha256"=>oracle_hash,"seed_file_sha256"=>bytes2hex(open(sha256,seed_path)),
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"rows"=>rows,
        "coupled_candidate_solved"=>false,"full_physics_verified_net_gain"=>false))
end

function verify_benchmark_k_hybrid_candidates(seed_path,winding_path,open_path,closed_path,output;
    earlier_path=nothing,kinetic_followon=false,extended_window=false)
    require_full_lsf()
    N=L5Full.Neutronics;H=L5Full.GK.L5Hybrid
    seed_hash=bytes2hex(open(sha256,seed_path));winding_hash=bytes2hex(open(sha256,winding_path))
    seeds=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")["seeds"]
    open_study=N.read_experiment_receipt(open_path,"l5_benchmark_k_open_aperture_comparison_v1")
    closed_study=N.read_experiment_receipt(closed_path,"l5_benchmark_k_closed_excitation_comparison_v1")
    open_study["seed_file_sha256"]==closed_study["seed_file_sha256"]==seed_hash &&
        closed_study["winding_file_sha256"]==winding_hash || throw(ArgumentError("K candidate history differs from the staged inputs"))
    viable(r)=r["mainline_magnet_passed"] && r["mapped_transport_computed"] &&
        r["mapped_independent_balance"]<1e-12 && r["TBR_sampling_lower"]>=1.05
    opened=argmax(r->r["TBR_sampling_lower"],filter(r->viable(r) && r["aperture_crossings"]==r["launched_directions"],open_study["rows"]))
    closed=argmax(r->r["archived_axis_sample_field_T"],filter(r->viable(r) && r["stayed_inside_sampled_arc"]==r["launched_directions"],closed_study["rows"]))
    library=N.load_processed_library()
    settings=NamedTuple()
    source_seed(topology)=first(filter(s->s["topology"]==topology,seeds))
    open_design=L5Full.benchmark_k_open_aperture(source_seed("cylindrical"),library,opened["port_radius_m"];settings,seed_number=174209)
    closed_design=L5Full.benchmark_k_closed_excitation(source_seed("toroidal"),TOML.parsefile(winding_path),library,
        closed["current_scale"];settings,seed_number=174401)
    plasma=TOML.parsefile(joinpath(FULL_ROOT,"models","baseline","inductive_engineering_seed.toml"))["plasma"]
    rows=Dict{String,Any}[]
    schema=kinetic_followon ? "l5_benchmark_k_terminal_kinetics_v1" : "l5_benchmark_k_hybrid_candidates_v1"
    payload=Dict("schema"=>schema,"seed_file_sha256"=>seed_hash,
        "winding_file_sha256"=>winding_hash,"first_stage_receipt_sha256"=>[bytes2hex(open(sha256,p)) for p in (open_path,closed_path)],
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"rows"=>rows,
        "steady_state_established"=>false,"burn_window_solved"=>false,"full_physics_verified_net_gain"=>false)
    if earlier_path!==nothing
        earlier=N.read_experiment_receipt(earlier_path,payload["schema"])
        all(k->earlier[k]==payload[k],("seed_file_sha256","winding_file_sha256","first_stage_receipt_sha256")) ||
            throw(ArgumentError("saved Hybrid measurements belong to different benchmark inputs"))
        open_rows=filter(r->r["topology"]=="cylindrical",earlier["rows"])
        length(open_rows)==2 || throw(ArgumentError("expected both saved open-cylinder trajectories"))
        for saved in open_rows
            saved["geometry_sha256"]==opened["geometry_sha256"] &&
                occursin("Cartesian Jacobian of the frozen cylindrical interpolant",saved["reason"]) &&
                length(saved["ledger"])==4 && all(r->0<=r["relative_defect"]<1e-6,saved["ledger"]) &&
                saved["relative_inventory_defect"]==maximum(r->r["relative_defect"],saved["ledger"]) &&
                iszero(saved["numerical_floor_injection_J"]) &&
                isapprox(saved["initial_alpha_count"],saved["alpha_retained_count"]+saved["alpha_absorbed_count"];rtol=1e-12) ||
                throw(ArgumentError("saved open Hybrid evidence did not establish a completed trajectory"))
            row=deepcopy(saved)
            row["status"]="computed"
            row["exterior_temperature_eV"]=20.
            row["trajectory_reused"]=true
            row["field_diagnostic_unavailable_reason"]=pop!(row,"reason")
            push!(rows,row)
        end
        payload["reused_trajectory_receipt_sha256"]=bytes2hex(open(sha256,earlier_path))
        N.write_experiment_receipt(output,payload)
    end
    for (design,receipt) in ((open_design,opened),(closed_design,closed))
        assembly=design.assembly;topology=design.mapping.geometry["metric"]
        assembly.geometry_sha256==receipt["geometry_sha256"] || throw(ArgumentError("K Hybrid geometry differs from screened candidate"))
        topology=="cylindrical" && earlier_path!==nothing && continue
        exterior_temperature_eV=topology=="toroidal" && (earlier_path!==nothing || kinetic_followon) ? plasma["reservoir_eV"] : 20.
        levels=kinetic_followon ? (((12,12,24),96),) : (((8,8,16),64),((12,12,24),96))
        for (cells,steps) in levels
            row=Dict{String,Any}("topology"=>topology,"geometry_sha256"=>assembly.geometry_sha256,
                "cells"=>collect(cells),"steps"=>steps,"duration_s"=>3e-7,"marker_count"=>96,"status"=>"started",
                "exterior_temperature_eV"=>exterior_temperature_eV)
            for key in ("port_radius_m","current_scale")
                haskey(receipt,key) && (row[key]=receipt[key])
            end
            push!(rows,row)
            println("K Hybrid topology=",topology," cells=",cells," steps=",steps);flush(stdout)
            try
                inputs=L5Full.benchmark_k_hybrid_inputs(design,plasma;cells,steps,duration_s=row["duration_s"],markers=96,seed=218373,
                    exterior_temperature_eV)
                result=shared_hybrid_trajectory(assembly;inputs.parameters...)
                a=result.audit
                row["status"]="computed"
                row["relative_inventory_defect"]=a.maximum_error
                row["numerical_floor_injection_J"]=a.numerical_floor_injection_J
                row["ledger"]=[Dict("unit"=>r.unit,"initial"=>r.initial,"final"=>r.final,
                    "terms"=>r.transfers,"relative_defect"=>r.relative_defect) for r in a.receipts]
                row["initial_alpha_count"]=inputs.initial_alpha_count
                row["alpha_retained_count"]=sum(result.final_particles.weight[findall(==(1),result.final_particles.active)])
                row["alpha_absorbed_count"]=sum(r.number for r in result.losses;init=0.)
                row["alpha_absorbed_J"]=result.absorbed_energy_J
                row["alpha_to_electrons_J"]=result.ledger.electron_heat_J
                row["alpha_to_ions_J"]=result.ledger.ion_heat_J
                vacuum=shared_reactor_field(assembly)
                evolved=shared_reactor_field(assembly;hybrid_run=result)
                axis=topology=="cylindrical" ? (first(inputs.parameters.grid.r),0.,0.) :
                    (design.axis_seed_RZ_m[1],0.,design.axis_seed_RZ_m[2])
                B0=L5Full.shared_magnetic_field(vacuum,axis);B1=L5Full.shared_magnetic_field(evolved,axis)
                row["field_sample_position_m"]=collect(axis)
                row["axis_vacuum_field_T"]=norm(B0)
                row["axis_terminal_field_T"]=norm(B1)
                row["axis_field_change_T"]=norm(B1.-B0)
                μ=L5Full.FusionConceptStage01.Types.SI_VACUUM_PERMEABILITY_H_M
                row["startup_beta_at_sampled_axis"]=2μ*inputs.initial_core_pressure_Pa/norm(B0)^2
                row["startup_profile"]=Dict(string(k)=>v for (k,v) in pairs(inputs.plasma_card))
                row["limitations"]=unique(vcat(inputs.limitations,result.omitted_physics))
                if kinetic_followon
                    if extended_window
                        name="benchmark_k_terminal_state_"*topology*".toml"
                        state_path=joinpath(dirname(output),name)
                        L5Full.write_k_terminal_state(state_path,assembly,result)
                        snapshot=L5Full.read_k_terminal_state(state_path,assembly)
                        row["terminal_state_checkpoint"]=Dict("file"=>name,"file_sha256"=>bytes2hex(open(sha256,state_path)))
                        N.write_experiment_receipt(output,payload)
                        row["terminal_kinetics"]=L5Full.benchmark_k_terminal_transport(design,snapshot;
                            extended_window,field=snapshot.field)
                    else
                        N.write_experiment_receipt(output,payload)
                        row["terminal_kinetics"]=L5Full.benchmark_k_terminal_transport(design,result)
                    end
                    println("K GK topology=",topology," status=",row["terminal_kinetics"]["status"]);flush(stdout)
                end
            catch err
                (err isa ArgumentError || err isa DomainError) || rethrow()
                if kinetic_followon && row["status"]=="computed"
                    row["terminal_kinetics"]=Dict("status"=>"diagnostic_failed","reason"=>sprint(showerror,err))
                else
                    row["status"]="failed"
                    row["reason"]=sprint(showerror,err)
                end
            end
            println("K Hybrid topology=",topology," status=",row["status"]);flush(stdout)
            N.write_experiment_receipt(output,payload)
        end
    end
    output
end

function benchmark_k_closed_state_inputs(seed_path,winding_path,kinetic_path,state_path)
    N=L5Full.Neutronics
    seed_hash=bytes2hex(open(sha256,seed_path));winding_hash=bytes2hex(open(sha256,winding_path))
    prior=N.read_experiment_receipt(kinetic_path,"l5_benchmark_k_terminal_kinetics_v1")
    prior["seed_file_sha256"]==seed_hash && prior["winding_file_sha256"]==winding_hash ||
        throw(ArgumentError("periodic replay did not receive the original physical inputs"))
    record=only(filter(r->r["topology"]=="toroidal",prior["rows"]))
    state_hash=bytes2hex(open(sha256,state_path))
    record["terminal_state_checkpoint"]["file_sha256"]==state_hash ||
        throw(ArgumentError("periodic replay did not receive the matching Hybrid state"))
    seed=first(filter(r->r["topology"]=="toroidal",
        N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")["seeds"]))
    design=L5Full.benchmark_k_closed_excitation(seed,TOML.parsefile(winding_path),N.load_processed_library(),
        record["current_scale"];settings=NamedTuple(),seed_number=174401)
    assembly=design.assembly
    assembly.geometry_sha256==record["geometry_sha256"] || throw(ArgumentError("periodic replay geometry differs from Hybrid"))
    state=L5Full.read_k_terminal_state(state_path,assembly)
    (;record,design,assembly,state,state_hash)
end

function verify_benchmark_k_closed_nested(seed_path,winding_path,kinetic_path,state_path,output;
    padding_reference_path=nothing)
    require_full_lsf()
    N=L5Full.Neutronics
    (;record,design,assembly,state,state_hash)=benchmark_k_closed_state_inputs(seed_path,winding_path,kinetic_path,state_path)
    padding=nothing
    if padding_reference_path!==nothing
        previous=N.read_experiment_receipt(padding_reference_path,"l5_benchmark_k_closed_finite_beta_core_v1")
        previous["geometry_sha256"]==assembly.geometry_sha256 && previous["state_file_sha256"]==state_hash &&
            !previous["usable_at_declared_core_radius"] &&
            occursin("magnetic reconstruction stencil reaches the MHD boundary",first(previous["trials"])["reason"]) ||
            throw(ArgumentError("mesh extension requires the same-state finite-beta coverage failure"))
        plasma=TOML.parsefile(joinpath(FULL_ROOT,"models","baseline","inductive_engineering_seed.toml"))["plasma"]
        inputs=L5Full.benchmark_k_hybrid_inputs(design,plasma;cells=Tuple(record["cells"]),duration_s=record["duration_s"],
            steps=record["steps"],markers=record["marker_count"],seed=218373,
            exterior_temperature_eV=record["exterior_temperature_eV"],exterior_padding_cells=1)
        initial_profile=Dict(string(k)=>v for (k,v) in pairs(inputs.plasma_card))
        initial_profile==record["startup_profile"] &&
            isapprox(inputs.initial_alpha_count,record["initial_alpha_count"];rtol=1e-12,atol=0) ||
            throw(ArgumentError("exterior mesh change altered the physical startup or alpha source"))
        old=state.model.mhd.grid;new=inputs.parameters.grid
        all(isapprox(new_step,old_step;rtol=1e-12,atol=0) for (new_step,old_step) in
            ((new.dr,old.dr),(new.dz,old.dz),(new.dφ,old.dφ))) ||
            throw(ArgumentError("exterior mesh change altered existing grid spacing"))
        R=design.mapping.geometry["major_radius_m"];wall=design.mapping.geometry["first_wall_radius_m"]
        first(new.rf)+new.dr<R-wall<R+wall<last(new.rf)-new.dr &&
            first(new.zf)+new.dz< -wall<wall<last(new.zf)-new.dz ||
            throw(ArgumentError("the expanded reconstruction stencil still cannot cover the physical wall"))
        println("K closed Hybrid exterior extension cells=",new.cells);flush(stdout)
        evolved=shared_hybrid_trajectory(assembly;inputs.parameters...)
        name="benchmark_k_closed_padded_terminal_state.toml"
        new_state_path=joinpath(dirname(output),name)
        L5Full.write_k_terminal_state(new_state_path,assembly,evolved)
        padding=Dict("reference_contour_receipt_sha256"=>bytes2hex(open(sha256,padding_reference_path)),
            "prior_state_file_sha256"=>state_hash,"extended_terminal_state_file"=>name,
            "prior_cells"=>collect(old.cells),"extended_cells"=>collect(new.cells),
            "extended_r_bounds_m"=>[first(new.rf),last(new.rf)],"extended_z_bounds_m"=>[first(new.zf),last(new.zf)],
            "dr_m"=>new.dr,"dz_m"=>new.dz,"hybrid_inventory_defect"=>evolved.audit.maximum_error,
            "numerical_floor_injection_J"=>evolved.audit.numerical_floor_injection_J)
        state=L5Full.read_k_terminal_state(new_state_path,assembly)
        state_hash=bytes2hex(open(sha256,new_state_path))
    end
    field=L5Full.conservative_terminal_field(state)
    result=L5Full.closed_finite_beta_core(design,field)
    evidence=merge(result,Dict("schema"=>"l5_benchmark_k_closed_finite_beta_core_v1",
        "geometry_sha256"=>assembly.geometry_sha256,"state_file_sha256"=>state_hash,
        "kinetic_file_sha256"=>bytes2hex(open(sha256,kinetic_path)),"winding_file_sha256"=>bytes2hex(open(sha256,winding_path)),
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),
        "finite_beta_equilibrium_feedback_converged"=>false,"whole_closed_toroidal_burn_validated"=>false,
        "full_physics_verified_net_gain"=>false))
    padding===nothing || (evidence["exterior_mesh_extension"]=padding)
    println("K finite-beta nested core: ",result["status"],", usable at declared core radius=",result["usable_at_declared_core_radius"])
    N.write_experiment_receipt(output,evidence)
end

function verify_benchmark_k_closed_periodic(seed_path,winding_path,kinetic_path,state_path,output;
    maximum_turns=24,half_steps=128,previous_path=nothing,section_map_search=false,conservative_field_search=false,
    normalized_duration=48.,kinetic_levels=(1,2),profile_audit_only=false)
    require_full_lsf()
    N=L5Full.Neutronics
    (;record,design,assembly,state,state_hash)=benchmark_k_closed_state_inputs(seed_path,winding_path,kinetic_path,state_path)
    axis_record=record["terminal_kinetics"]["closed_axis"]
    original_axis_position=axis_record["position_m"]
    original_field=state.field
    if conservative_field_search
        state=merge(state,(;field=L5Full.conservative_terminal_field(state)))
        rebuilt=L5Full.closed_terminal_axis(design,state.field)
        axis_record=Dict("position_m"=>collect(rebuilt.position),"periodic_length_m"=>rebuilt.length_m,
            "position_mesh_discrepancy_m"=>rebuilt.mesh_discrepancy_m)
    end
    axis=(;position=Tuple(axis_record["position_m"]),length_m=axis_record["periodic_length_m"])
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    previous_hash=""
    reference_turns=nothing
    if previous_path!==nothing
        previous=N.read_experiment_receipt(previous_path,"l5_benchmark_k_closed_periodic_v1")
        previous["geometry_sha256"]==assembly.geometry_sha256 &&
            previous["state_file_sha256"]==state_hash ||
            throw(ArgumentError("earlier trace used a different physical field"))
        previous_hash=bytes2hex(open(sha256,previous_path))
        if normalized_duration>48. || profile_audit_only
            reference_turns=previous["accepted_turns"]
            previous_axis=previous["axis"]
            mesh_tolerance=2max(axis_record["position_mesh_discrepancy_m"],previous_axis["position_mesh_discrepancy_m"])
            get(previous,"status","")=="computed" &&
                all(s->s["passed"],last(previous["trace_attempts"])["seams"]) &&
                norm(previous_axis["position_m"]-axis_record["position_m"])<=mesh_tolerance &&
                abs(previous_axis["periodic_length_m"]-axis_record["periodic_length_m"])<=mesh_tolerance ||
                throw(ArgumentError("extended GK integration requires the audited conservative-field seam"))
        end
    end
    schema=profile_audit_only ? "l5_benchmark_k_closed_profile_audit_v1" : "l5_benchmark_k_closed_periodic_v1"
    evidence=Dict{String,Any}("schema"=>schema,"geometry_sha256"=>assembly.geometry_sha256,
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"state_file_sha256"=>state_hash,
        "kinetic_file_sha256"=>bytes2hex(open(sha256,kinetic_path)),"field_scope"=>state.field.scope,
        "axis"=>axis_record,"spatial_scope"=>"periodic magnetic-axis local response from the audited finite-beta field",
        "maximum_turns"=>maximum_turns,"initial_half_steps_per_turn"=>half_steps,
        "normalized_gyrokinetic_window"=>normalized_duration,
        "transport_rows"=>Dict{String,Any}[],"status"=>"incomplete_trace",
        "full_physics_verified_net_gain"=>false,"whole_closed_toroidal_burn_validated"=>false)
    isempty(previous_hash) || (evidence["previous_return_search_file_sha256"]=previous_hash)
    profile_audit_only && delete!(evidence,"normalized_gyrokinetic_window")
    if conservative_field_search
        g=state.model.mhd.grid
        original_B=first(original_field.sample(original_axis_position))
        rebuilt_B=first(state.field.sample(original_axis_position))
        evidence["face_flux_maximum_divergence_T_m"]=L5Full.GK.MHD3D.M.max_divergence(state.state.field,g)
        evidence["reconstructed_axis_shift_m"]=norm(axis_record["position_m"]-original_axis_position)
        evidence["magnetic_field_change_at_original_axis_T"]=norm(rebuilt_B-original_B)
    end
    result=section_map_search ? L5Full.benchmark_k_section_candidate(state,wall,axis,evidence;maximum_turns,half_steps) :
        L5Full.multi_turn_kinetic_trace(state.field,wall,axis;maximum_turns,half_steps)
    evidence["trace_attempts"]=result.attempts
    if result.tube===nothing
        evidence["reason"]=result.reason
    else
        evidence["accepted_turns"]=last(result.attempts)["turns"]
        (reference_turns===nothing || reference_turns==evidence["accepted_turns"]) ||
            throw(ArgumentError("extended GK integration selected a different physical return"))
        # Keep the response spacing after the seam has passed at both independent tracing grids.
        response_stride=half_steps÷64
        response_tube=L5Full.GK.sample_tube(result.tube,response_stride)
        evidence["tracing_points"]=length(result.tube.arc_m)
        evidence["response_points"]=length(response_tube.arc_m)
        println("K closed periodic turns=",evidence["accepted_turns"]," response points=",length(response_tube.arc_m));flush(stdout)
        N.write_experiment_receipt(output,evidence)
        if profile_audit_only
            evidence["closed_profile_audit"]=L5Full.benchmark_k_closed_profile_audit(design,state,response_tube,axis.position)
            evidence["status"]="computed"
        else
            L5Full.benchmark_k_transport_rows!(evidence,design,state,state.field,response_tube,axis.position;
                normalized_duration,strides=(8,4),levels=kinetic_levels,on_result=()->N.write_experiment_receipt(output,evidence))
        end
    end
    println("K closed periodic search status=",evidence["status"]);flush(stdout)
    N.write_experiment_receipt(output,evidence)
end

function benchmark_k_open_dec_case(window,orbit)
    declaration=(;collector_voltage_V=[25e3,125e3,400e3,900e3,1.5e6],
        stage_transmission=ones(5),secondary_loss_eV_per_ion=zeros(5),dc_ac_efficiency=1.)
    result=L5Full.burn_window_dec(window,declaration,orbit)
    result===nothing && throw(ArgumentError("the audited window has no energy-resolved alpha losses"))
    spectrum=window.fast_alpha_loss_spectrum
    Dict("collector_declaration"=>Dict(string(k)=>v for (k,v) in pairs(declaration)),
        "collector_scope"=>"ideal five-stage design envelope without a collector acceptance measurement",
        "alpha_energy_eV"=>spectrum.energy_eV,"alpha_rate_s"=>spectrum.rate_s,"alpha_mechanism"=>spectrum.mechanism,
        "source_alpha_power_W"=>spectrum.power_W,"gross_electric_interval_W"=>collect(result.gross_electric_interval_W),
        "upper_incident_power_W"=>result.upper.incident_ion_power_W,
        "upper_waste_heat_W"=>result.upper.waste_heat_W,"upper_energy_defect"=>result.upper.relative_energy_defect,
        "aperture_prompt_crossings"=>result.aperture_prompt_crossings,
        "prompt_loss_cohort"=>result.prompt_loss_cohort,
        "prompt_aperture_fraction_upper_wilson95"=>result.prompt_aperture_fraction_upper_wilson95,
        "collector_acceptance_resolved"=>result.angular_acceptance_resolved,
        "limitations"=>["idealized collection envelope under declared stage voltages",
            "collector trajectory, sheath, space charge and scattered alpha directions unresolved"])
end

function verify_benchmark_k_open_burn(seed_path,kinetic_path,state_path,output;dec_reference_path=nothing,
    archive_plant_source=false)
    require_full_lsf()
    N=L5Full.Neutronics;F=L5Full.FusionConceptStage01;E=L5Full.Edge
    seed_hash=bytes2hex(open(sha256,seed_path))
    seeds=N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")["seeds"]
    seed=first(filter(r->r["topology"]=="cylindrical",seeds))
    upstream=N.read_experiment_receipt(kinetic_path,"l5_benchmark_k_terminal_kinetics_v1")
    upstream["seed_file_sha256"]==seed_hash || throw(ArgumentError("burn seed differs from the kinetic declaration"))
    row=only(filter(r->r["topology"]=="cylindrical",upstream["rows"]))
    state_hash=bytes2hex(open(sha256,state_path))
    row["terminal_state_checkpoint"]["file_sha256"]==state_hash || throw(ArgumentError("burn Hybrid state differs from the qualified field"))
    measured=row["terminal_kinetics"]
    grid=last(measured["transport_rows"])
    grid["qualified"] && grid["independent_balance"]<1e-6 && iszero(grid["numerical_floor_injection_J"]) ||
        throw(ArgumentError("open burn requires qualified same-case kinetic transport"))
    design=L5Full.benchmark_k_open_aperture(seed,N.load_processed_library(),row["port_radius_m"];
        settings=NamedTuple(),seed_number=174209)
    assembly=design.assembly
    assembly.geometry_sha256==row["geometry_sha256"] || throw(ArgumentError("burn and kinetic geometry differ"))
    state=L5Full.read_k_terminal_state(state_path,assembly)
    species=L5Full.benchmark_k_kinetic_species(state,measured["seed_position_m"])
    transport=(;physical_species=species,total_conductive_heat_W_m2=grid["conductive_heat_W_m2"],
        total_particle_flux_m2_s=grid["particle_flux_m2_s"],loss_cone=grid["loss_cone"],Jbs_A_m2=grid["bootstrap_A_m2"])
    volume=sum(L5Full.reactor_source_volumes(assembly))
    source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,reshape([volume],1,1),[F.BENCHMARK_DT_NEUTRON_EV])
    footprint=L5Full.open_bore_footprint(assembly)
    connections=measured["physical_wall_connections"]
    length(connections)==2 && all(c->c["status"]=="end_aperture",connections) || throw(ArgumentError("missing physical SOL connection lengths"))
    connection_length=sum(c["arc_m"] for c in connections)/2
    energies=[80.,600.,3500.]
    alpha_mass=L5Full.GK.Coils.ALPHA_3P5MEV.mass_kg
    speed=sqrt.(2E.keV_J.*energies./alpha_mass)
    orbit=shared_geometry_orbit_support(assembly,source;field=state.field,energies_keV=energies,
        durations_s=4connection_length./speed,maximum_steps_s=fill(5e-10,length(energies)),particles_per_energy=64,
        seed=653817,trace_end_apertures=true)
    controls_path=joinpath(FULL_ROOT,"src","l5_full","data","kinetic_convergence_inputs.toml")
    controls=Float64.(read_convergence_inputs(controls_path)["edge"]["initial_controls"])
    iszero(controls[4]) || throw(ArgumentError("fixed SOL footprint needs a constant-area declaration"))
    reference=nothing
    kinetic_hash=bytes2hex(open(sha256,kinetic_path))
    if dec_reference_path!==nothing
        archived=N.read_experiment_receipt(dec_reference_path,"l5_benchmark_k_open_burn_sol_v1")
        archived["geometry_sha256"]==assembly.geometry_sha256 && archived["state_file_sha256"]==state_hash &&
            archived["kinetic_file_sha256"]==kinetic_hash && archived["burn_controls"]==controls ||
            throw(ArgumentError("DEC replay needs the identical open burn field, geometry and controls"))
        reference=only(filter(r->r["level"]==2,archived["rows"]))
        reference["status"]=="computed" && reference["quasi_stationary_burn_window"] ||
            throw(ArgumentError("DEC replay requires the audited finest burn window"))
    end
    radial_area=L5Full.axisymmetric_side_area(assembly.geometry.solids[assembly.plasma_boundary])
    rows=Dict{String,Any}[]
    payload=Dict("schema"=>"l5_benchmark_k_open_burn_sol_v1","geometry_sha256"=>assembly.geometry_sha256,
        "seed_file_sha256"=>seed_hash,"kinetic_file_sha256"=>kinetic_hash,"state_file_sha256"=>state_hash,
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"rows"=>rows,"burn_controls"=>controls,
        "fuel_ash_fraction"=>1e-6,"tungsten_density_fraction_per_charge"=>1e-8,
        "target_area_m2"=>footprint.area_m2,"sol_connection_length_m"=>connection_length,
        "orbit"=>[Dict("energy_keV"=>r.energy_keV,"launched"=>r.n,"lost"=>r.lost,"unresolved"=>r.unresolved,
            "duration_s"=>r.duration_s,"end_aperture_crossings"=>count(o->o.entrance==:end_aperture,r.outcomes)) for r in orbit.rows],
        "whole_plant_solved"=>false,"full_physics_verified_net_gain"=>false,
        "limitations"=>["fixed local GK/Hybrid response shared by all burn levels",
            "declared uniform thermal interface across the two geometric aperture areas; no target material or collector calculation",
            "finite orbit observation; burn initial ash and tungsten contents are declared trace populations"])
    duration=.12;measurement_start=.08
    reference===nothing || (payload["dec_reference_burn_file_sha256"]=bytes2hex(open(sha256,dec_reference_path)))
    for level in (reference===nothing ? (1:3) : (3:3))
        step_count=(60,90,120)[level]
        resolution=edge_refinement(level-1)
        result=Dict{String,Any}("level"=>level-1,"burn_energy_cells"=>resolution.burn_energy_cells,
            "sol_cells"=>resolution.sol_cells,"time_steps"=>step_count,"status"=>"started")
        push!(rows,result)
        println("K open burn level=",level-1," steps=",step_count);flush(stdout)
        try
            support=kinetic_burn_support(transport,orbit;volume_m3=volume,radial_area_m2=radial_area,
                target_area_m2=footprint.area_m2,connection_length_m=connection_length,
                burn_energy_cells=resolution.burn_energy_cells,
                fast_energy_keV=exp.(range(log(4.),log(4100.);length=resolution.fast_alpha_energy_cells)),
                sol_cells=resolution.sol_cells,dt_s=duration/(step_count-.25))
            support=merge(support,(;g=E.burn_grid(resolution.burn_energy_cells;angles=resolution.collision_angle_nodes)))
            initial=L5Full.k_open_burn_population(support.g,species)
            first_window_step=1+round(Int,measurement_start*step_count/duration)
            window=burn_operating_window(support,controls;duration,first_window_step,initial_population=initial)
            audit=L5Full.quasi_stationary_burn_evidence(window)
            ports=map(footprint.patches) do patch
                Dict("z_m"=>patch.z_m,"area_m2"=>patch.area_m2,
                    "target_power_W"=>window.target_heat_flux_W_m2*patch.area_m2)
            end
            isapprox(sum(p["target_power_W"] for p in ports),window.target_heat_W;rtol=1e-12) ||
                throw(ArgumentError("downstream target areas do not close the kinetic surface power"))
            merge!(result,Dict("status"=>"computed","independent_balance"=>window.balance.independent_balance,
                "numerical_floor_injection_J"=>window.balance.numerical_floor_injection_J,
                "domains"=>Dict(d.domain=>d.maximum_error for d in window.balance.domains),
                "target_heat_W"=>window.target_heat_W,"target_heat_flux_W_m2"=>window.target_heat_flux_W_m2,
                "target_temperature_eV"=>window.final_edge.target_eV,"target_ports"=>ports,
                "source_rate_s"=>window.source_rate_s,"mean_neutron_energy_eV"=>window.mean_neutron_energy_eV,
                "fusion_power_W"=>window.fusion_power_W,"neutron_power_W"=>window.neutron_power_W,
                "auxiliary_power_W"=>window.signed_boundary_powers_W["auxiliary_heating"],
                "stored_energy_drift_W"=>window.stored_energy_drift_W,"window_port_drift_W"=>window.window_port_drift_W,
                "window_throughput_W"=>window.window_throughput_W,"window_start_s"=>window.time_start_s,
                "window_duration_s"=>window.duration_s,"quasi_stationary_burn_window"=>audit!==nothing))
            audit===nothing || (result["operating_evidence"]=audit)
            if reference!==nothing
                replay_keys=("fusion_power_W","target_heat_W","source_rate_s","window_start_s","window_duration_s")
                all(k->isapprox(result[k],reference[k];rtol=1e-12,atol=0),replay_keys) && audit!==nothing ||
                    throw(ArgumentError("finest burn window differs from the signed DEC reference"))
                result["window_replay_maximum_relative_difference"]=maximum(
                    abs(result[k]-reference[k])/max(abs(reference[k]),floatmin(Float64)) for k in replay_keys)
                result["dec"]=benchmark_k_open_dec_case(window,orbit)
                if archive_plant_source
                    result["initial_inventory_moments"]=window.initial_moments
                    coarser=filter(r->r["level"]==level-2 && r["status"]=="computed",archived["rows"])
                    if length(coarser)==1
                        previous=only(coarser)
                        previous["window_start_s"]==window.time_start_s && previous["window_duration_s"]==window.duration_s ||
                            throw(ArgumentError("previous burn grid used a different measurement window"))
                        result["previous_fidelity_fusion_power_W"]=previous["fusion_power_W"]
                    end
                    physical=L5Full.reactor_burn_plant_source(window)
                    net_stored=(window.final_stored_energy_J-window.initial_stored_energy_J)/window.duration_s
                    signed_ports=window.signed_boundary_powers_W
                    signed_defect=abs(sum(values(signed_ports))-net_stored)/window.window_throughput_W
                    signed_defect<1e-6 || throw(ArgumentError("burn-window plant-source ports do not close"))
                    result["plant_source"]=Dict("signed_boundary_powers_W"=>signed_ports,
                        "signed_particle_port_columns"=>["deuterium","tritium","helium","tungsten","baryon_number","charge_number"],
                        "signed_particle_ports_s"=>window.signed_particle_ports_s,
                        "measured_auxiliary_deposition_W"=>physical.auxiliary_deposited_W,
                        "measured_fuel_feed_enthalpy_W"=>physical.fuel_feed_enthalpy_W,
                        "injected_tritium_atoms_s"=>physical.injected_tritium_atoms_s,
                        "tritium_burn_fraction"=>something(physical.burn_fraction,"no_injection"),
                        "neutral_exhaust_particles_s"=>L5Full.Receipts.portable_mhd(window.neutral_exhaust_particles_s),
                        "finite_tritium_inventory"=>L5Full.Receipts.portable_mhd(physical.inventory),
                        "plasma_stored_energy_change_W"=>net_stored,"signed_boundary_relative_defect"=>signed_defect,
                        "port_scope"=>"actual finite burn window; charged-particle and radiation footprints require separate transfer")
                end
            end
        catch err
            (err isa ArgumentError || err isa DomainError || err isa ErrorException) || rethrow()
            result["status"]="failed"
            result["reason"]=sprint(showerror,err)
        end
        println("K open burn level=",level-1," status=",result["status"]);flush(stdout)
        N.write_experiment_receipt(output,payload)
    end
    output
end

function verify_benchmark_k_open_target(seed_path,burn_path,state_path,output;
    previous_target_path=nothing,external_pipes=false)
    require_full_lsf()
    N=L5Full.Neutronics;P=L5Full.Plant
    seed_hash=bytes2hex(open(sha256,seed_path))
    burn=N.read_experiment_receipt(burn_path,"l5_benchmark_k_open_burn_sol_v1")
    burn["seed_file_sha256"]==seed_hash && burn["state_file_sha256"]==bytes2hex(open(sha256,state_path)) ||
        throw(ArgumentError("burn load, target seed and terminal field differ"))
    levels=burn["rows"]
    finest=argmax(r->r["level"],levels)
    finest["status"]=="computed" && finest["quasi_stationary_burn_window"] && finest["independent_balance"]<1e-6 ||
        throw(ArgumentError("target load requires an audited quasi-stationary burn window"))
    seed=first(filter(r->r["topology"]=="cylindrical",
        N.read_experiment_receipt(seed_path,"l5_benchmark_k_component_seeds_v1")["seeds"]))
    state_payload=N.read_experiment_receipt(state_path,L5Full.K_TERMINAL_STATE_SCHEMA)
    library=N.load_processed_library()
    # The actual accepted optical bore is recovered by its transport fingerprint.
    deck=only(filter(d->d.assembly.geometry_sha256==state_payload["geometry_sha256"],
        [L5Full.benchmark_k_open_aperture(seed,library,r;settings=NamedTuple(),seed_number=0) for r in (.56,.64)]))
    assembly=deck.assembly
    assembly.geometry_sha256==burn["geometry_sha256"] || throw(ArgumentError("target load comes from a different open candidate"))
    checkpoint=L5Full.read_k_terminal_state(state_path,assembly)
    footprint=L5Full.open_bore_footprint(assembly)
    ports=finest["target_ports"]
    length(ports)==length(footprint.patches) &&
        all(isapprox(p["area_m2"],f.area_m2;rtol=1e-12)&&p["z_m"]==f.z_m for (p,f) in zip(ports,footprint.patches)) ||
        throw(ArgumentError("SOL heat footprint differs from actual target projections"))
    q=finest["target_heat_flux_W_m2"]
    radius=deck.variables[6]
    reference=(;channel_width_m=.006,channel_depth_m=.006,armor_m=.001,roof_m=.001,rib_m=.001,
        length_m=.06,velocity_m_s=6.5,inlet_K=630.,tilt_rad=0.)
    designs=[reference,merge(reference,(;channel_width_m=.004,channel_depth_m=.003,roof_m=.00065,
        length_m=.045,velocity_m_s=8.,tilt_rad=π/6))]
    folds=(1,);angles=(π/2,)
    compact=previous_target_path!==nothing
    burn_hash=bytes2hex(open(sha256,burn_path))
    state_hash=bytes2hex(open(sha256,state_path))
    if compact
        previous=N.read_experiment_receipt(previous_target_path,"l5_benchmark_k_open_target_cooling_v1")
        previous["geometry_sha256"]==assembly.geometry_sha256 && previous["burn_file_sha256"]==burn_hash &&
            previous["state_file_sha256"]==state_hash ||
            throw(ArgumentError("compact targets must use the signed baseline target load and field"))
        compact_design=(;channel_width_m=.0005,channel_depth_m=.00035,armor_m=.00035,roof_m=.00018,rib_m=.00011,
            length_m=.0036,velocity_m_s=.47,inlet_K=627.,tilt_rad=π/3)
        designs=[compact_design,merge(compact_design,(;tilt_rad=deg2rad(70.))),
            merge(compact_design,(;tilt_rad=deg2rad(70.),length_m=.0028,roof_m=.00015)),
            merge(compact_design,(;tilt_rad=deg2rad(70.),channel_depth_m=.00043,length_m=.0028,roof_m=.00015))]
        folds=(-1,1);angles=Tuple(range(0.;step=π/2,length=4))
    end
    external_pipes && !compact && throw(ArgumentError("external pipe screen needs the folded target receipt"))
    rows=Dict{String,Any}[]
    payload=Dict("schema"=>"l5_benchmark_k_open_target_cooling_v1","geometry_sha256"=>assembly.geometry_sha256,
        "burn_file_sha256"=>burn_hash,"state_file_sha256"=>state_hash,
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"axial_flux_W_m2"=>q,
        "axial_target_power_W"=>finest["target_heat_W"],"rows"=>rows,"entire_plant_solved"=>false,
        "tungsten_properties_source"=>"https://ntrs.nasa.gov/citations/20240004217",
        "comparison_surface_load_W_m2"=>1e7,"comparison_source"=>"https://www.iter.org/machine/divertor",
        "limitations"=>["repeated straight channel modules sampled over the real projected area; headers, joints and inter-module shadowing are unresolved",
            "existing laminar inductionless LiPb closure; reported Reynolds numbers must be considered when judging the heat-transfer model",
            "constant unirradiated tungsten and steel properties and ideally bonded interfaces; tungsten brittle failure is unqualified",
            "SOL heat is transferred from the same burn window; nuclear deposition and direct converter heat on these modules are uncomputed"],
        "full_physics_verified_net_gain"=>false)
    if compact
        payload["previous_target_file_sha256"]=bytes2hex(open(sha256,previous_target_path))
        payload["target_layout"]="paired opposing facets covering the axial aperture projection"
        payload["limitations"]=[payload["limitations"][3:4];
            "developed channel profiles applied over the short heated footprint; inlet development, headers and total pump load unresolved";
            "axially incident SOL flux on projected facets; off-axis incidence, manifold integration and solid joints unresolved"]
    end
    if external_pipes
        payload["limitations"]=[payload["limitations"][1:2];
            "axially incident SOL flux on projected facets; distribution plates and inter-module joints unresolved";
            "external pipes use vacuum fields outside the Hybrid domain and sampled transverse fields for the inductionless magnetic allowance";
            "declared velocity ceiling and local loss coefficients are pipe design inputs; no resolved bend or heat exchanger integration"]
        payload["external_pipe_design"]=Dict("pipes_per_bank"=>36,"inside_diameter_m"=>.10,
            "supply_radius_m"=>1.18,"return_radius_m"=>1.30,"external_z_m"=>5.4,
            "roughness_m"=>3e-5,"minor_loss_coefficient_each_pipe"=>4.,"velocity_ceiling_factor"=>1.3,
            "cold_receiver_pressure_Pa"=>1e5)
    end
    vacuum=external_pipes ? L5Full.shared_reactor_field(assembly) : nothing
    for (candidate,design) in enumerate(designs), refinement in 1:2
        samples=Dict{String,Any}[]
        result=Dict{String,Any}("candidate"=>candidate,"resolution"=>refinement,"status"=>"started","samples"=>samples,
            "controls"=>Dict(string(k)=>v for (k,v) in pairs(design)))
        push!(rows,result)
        println("K target candidate=",candidate," refinement=",refinement);flush(stdout)
        try
            pipes=nothing
            if external_pipes
                matching=only(filter(r->r["candidate"]==candidate && r["resolution"]==refinement,previous["rows"]))
                matching["status"]=="computed" && all(matching["controls"][string(k)]==v for (k,v) in pairs(design)) ||
                    throw(ArgumentError("external pipes need the exact converged folded module dimensions"))
                mass_by_port=[sum(s["coolant_mass_flow_kg_s"]*s["physical_module_multiplicity"]
                    for s in matching["samples"] if s["sample_plane_z_m"]==port["z_m"]) for port in ports]
                card=payload["external_pipe_design"]
                pipes=L5Full.open_target_external_pipes(vacuum,assembly,ports,mass_by_port;diameter_m=card["inside_diameter_m"],
                    pipes_per_port=card["pipes_per_bank"],supply_radius_m=card["supply_radius_m"],
                    return_radius_m=card["return_radius_m"],external_z_m=card["external_z_m"],roughness_m=card["roughness_m"],
                    minor_loss_coefficient=card["minor_loss_coefficient_each_pipe"],velocity_ceiling_factor=card["velocity_ceiling_factor"])
            end
            for port in ports, (lo,hi) in ((0.,.5),(.5,.8),(.8,1.)),azimuth_rad in angles,fold_direction in folds
                representative_radius=radius*sqrt((lo^2+hi^2)/2)
                area=port["area_m2"]*(hi^2-lo^2)/(length(angles)*length(folds))
                upstream_return=pipes===nothing ? 1e5 :
                    payload["external_pipe_design"]["cold_receiver_pressure_Pa"]+
                    only(filter(p->p.port_z_m==port["z_m"],pipes)).return_pipe.declared_pressure_drop_Pa
                sample=L5Full.open_target_module(checkpoint.field,q,port["z_m"],representative_radius,design;
                    refinement,azimuth_rad,fold_direction,resolved_profile=compact,outlet_pressure_Pa=upstream_return)
                scale=area/sample.projected_area_m2
                push!(samples,merge(Dict(string(k)=>v for (k,v) in pairs(sample)),
                    Dict("sample_radius_m"=>representative_radius,"sample_plane_z_m"=>port["z_m"],"projected_area_weight_m2"=>area,
                        "physical_module_multiplicity"=>scale,"azimuth_rad"=>azimuth_rad,"fold_direction"=>fold_direction)))
            end
            extensive(key)=sum(s[key]*s["physical_module_multiplicity"] for s in samples)
            absorbed=extensive("incident_W");heat=extensive("coolant_heat_W");pump=extensive("hydraulic_W")
            mass=extensive("coolant_mass_flow_kg_s")
            isapprox(absorbed,finest["target_heat_W"];rtol=1e-12) || error("target design does not absorb the full measured heat")
            balance=abs(absorbed+pump-heat)/absorbed
            outlet=design.inlet_K+heat/(190mass)
            merge!(result,Dict("status"=>"computed","full_target_absorbed_W"=>absorbed,"coolant_heat_W"=>heat,
                "hydraulic_power_W"=>pump,"coolant_mass_flow_kg_s"=>mass,"mixed_coolant_outlet_K"=>outlet,
                "full_target_energy_defect"=>balance,"real_surface_area_m2"=>extensive("real_area_m2"),
                "incident_surface_flux_W_m2"=>maximum(s["incident_flux_W_m2"] for s in samples),
                "steel_window_margin_K"=>minimum(s["steel_window_margin_K"] for s in samples),
                "steel_yield_margin_Pa"=>minimum(s["steel_yield_margin_Pa"] for s in samples),
                "maximum_hydraulic_Re"=>maximum(s["liquid_metal_hydraulic_Re"] for s in samples),
                "maximum_magnetic_Re"=>maximum(s["liquid_metal_Rm"] for s in samples)))
            if pipes!==nothing
                external_nominal=sum(p.supply.nominal_hydraulic_W+p.return_pipe.nominal_hydraulic_W for p in pipes)
                external_declared=sum(p.supply.declared_hydraulic_W+p.return_pipe.declared_hydraulic_W for p in pipes)
                balance_mass=abs(sum(p.bank_mass_flow_kg_s for p in pipes)-mass)/mass
                balance_mass<1e-12 || error("external pipes do not match the actual target flow")
                banks=[Dict(string(k)=>(v isa NamedTuple ? Dict(string(n)=>x for (n,x) in pairs(v)) : v)
                    for (k,v) in pairs(p)) for p in pipes]
                merge!(result,Dict("external_pipe_banks"=>banks,"pipe_mass_relative_defect"=>balance_mass,
                    "external_pipe_nominal_hydraulic_W"=>external_nominal,
                    "external_pipe_declared_hydraulic_W"=>external_declared,
                    "declared_module_and_external_hydraulic_W"=>pump+external_declared,
                    "target_and_external_pipe_screen_passed"=>balance<1e-12 &&
                        result["steel_window_margin_K"]>=0 && result["steel_yield_margin_Pa"]>=0))
            end
            try
                cycle=P.co2_brayton_cycle(;heat_input_W=heat,source_hot_K=outlet,source_return_K=design.inlet_K,
                    L5Full.open_target_cycle_parameters()...)
                result["CO2_cycle_feasible"]=cycle.feasible
                result["CO2_cycle_nominal_gross_W"]=cycle.gross_electric_W
            catch err
                (err isa DomainError || err isa ArgumentError) || rethrow()
                result["CO2_cycle_feasible"]=false
                result["CO2_cycle_reason"]=sprint(showerror,err)
            end
        catch err
            (err isa ArgumentError || err isa DomainError || err isa ErrorException) || rethrow()
            result["status"]="failed"
            result["reason"]=sprint(showerror,err)
        end
        println("K target candidate=",candidate," status=",result["status"]);flush(stdout)
        N.write_experiment_receipt(output,payload)
    end
    output
end

function verify_benchmark_k_open_electrical(source_path,reference_path,neutron_path,target_path,output)
    N=L5Full.Neutronics;P=L5Full.Plant
    role_hash(path)=bytes2hex(open(sha256,path))
    source,reference=[N.read_experiment_receipt(path,"l5_benchmark_k_open_burn_sol_v1") for path in (source_path,reference_path)]
    neutron=N.read_experiment_receipt(neutron_path,"l5_benchmark_k_open_neutron_window_v1")
    target=N.read_experiment_receipt(target_path,"l5_benchmark_k_open_target_cooling_v1")
    burn_sha=role_hash(reference_path)
    geometry=source["geometry_sha256"];state=source["state_file_sha256"]
    all(p->p["geometry_sha256"]==geometry && p["state_file_sha256"]==state,(reference,neutron,target)) &&
        source["dec_reference_burn_file_sha256"]==neutron["burn_file_sha256"]==target["burn_file_sha256"]==burn_sha ||
        throw(ArgumentError("electrical audit requires source, cooling and neutron transport from one physical case"))
    window=only(filter(r->r["level"]==2,source["rows"]))
    coarser=only(filter(r->r["level"]==1,reference["rows"]))
    all(r->r["status"]=="computed" && r["quasi_stationary_burn_window"] && r["independent_balance"]<1e-6 &&
        iszero(r["numerical_floor_injection_J"]),(window,coarser)) &&
        window["window_start_s"]==coarser["window_start_s"] && window["window_duration_s"]==coarser["window_duration_s"] ||
        throw(ArgumentError("electrical audit requires two qualified grids over the same source window"))
    mapped,_=benchmark_k_mapped_burn_window(window,source,neutron;project_window_start=true)
    raw=neutron["raw_neutronics"]
    raw["mainline_shell_response_matches"] && raw["mainline_shell_energy_balance"]<1e-12 ||
        throw(ArgumentError("electrical audit needs the independently balanced frozen neutron map"))
    response=raw["mapped_response"]
    positive_Q=sum(max(r["Q_eV"],0.)*only(r["events_per_source"]) for r in response["nuclear_reactions"])
    Q_uncertainty=response["nuclear_data_uncertainty_eV"]+max(0.,only(response["aggregate_Q_upper_eV_per_source"]))
    e=L5Full.FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    rate_band=abs(window["source_rate_s"]-coarser["source_rate_s"])+
        window["window_port_drift_W"]["escaping_neutrons"]/(e*mapped.mean_neutron_energy_eV)
    nuclear_ceiling=(mapped.source_rate_s+rate_band)*e*(positive_Q+Q_uncertainty)
    parameters=L5Full.open_target_cycle_parameters()
    isapprox(target["axial_target_power_W"],window["target_heat_W"];rtol=1e-12,atol=0) ||
        throw(ArgumentError("target cycle load differs from the measured burn target port"))
    rows=filter(r->r["resolution"]==2 && r["status"]=="computed" && r["target_and_external_pipe_screen_passed"],target["rows"])
    !isempty(rows) && allunique([r["candidate"] for r in rows]) || throw(ArgumentError("no independently refined target cooling designs"))
    target_hot_limit_K=823.15
    cycles=map(rows) do row
        hot=row["mixed_coolant_outlet_K"];cold=row["controls"]["inlet_K"]
        cold<hot<=target_hot_limit_K || throw(ArgumentError("target loop exceeds the declared hot-side limit"))
        cycle=P.co2_brayton_cycle(;heat_input_W=row["coolant_heat_W"],source_hot_K=hot,source_return_K=cold,parameters...)
        cycle.feasible && row["CO2_cycle_feasible"] || throw(ArgumentError("target cycle does not close its exchanger pinches"))
        Dict("target_candidate"=>row["candidate"],"target_gross_electric_W"=>cycle.gross_electric_W,
            "target_heat_rejection_W"=>cycle.heat_rejection_W,"target_coolant_heat_W"=>cycle.heat_input_W,
            "replayed_target_gross_absolute_difference_W"=>abs(cycle.gross_electric_W-row["CO2_cycle_nominal_gross_W"]),
            "target_loop_mechanical_hydraulic_W"=>row["declared_module_and_external_hydraulic_W"],
            "cycle_independent_balance"=>cycle.balance.relative_defect)
    end
    bound=L5Full.open_target_net_export_ceiling(window,coarser,nuclear_ceiling,target_hot_limit_K,parameters.sink_K)
    for row in cycles
        row["covered_net_before_other_services_W"]=row["target_gross_electric_W"]-
            bound["electrical_heat_deposition_W"]-row["target_loop_mechanical_hydraulic_W"]
    end
    payload=Dict("schema"=>"l5_benchmark_k_open_electrical_v1","geometry_sha256"=>geometry,"state_file_sha256"=>state,
        "burn_window_s"=>[window["window_start_s"],window["window_start_s"]+window["window_duration_s"]],
        "input_file_sha256"=>Dict(basename(path)=>role_hash(path) for path in (source_path,reference_path,neutron_path,target_path)),
        "source_sha256"=>N.experiment_source_hashes(FULL_ROOT,FULL_CODE),"target_cycles"=>cycles,
        "net_export_ceiling"=>bound,"nuclear_Q_positive_eV_per_source"=>positive_Q,
        "nuclear_Q_admitted_uncertainty_eV_per_source"=>Q_uncertainty,"declared_source_rate_band_s"=>rate_band,
        "scope"=>"electrically driven fuel and auxiliary heat, conditional on the frozen burn, evaluated nuclear response and target temperature limit",
        "limitations"=>["unresolved in-vessel and particle/radiation recovery receive ideal electricity credit in the export ceiling",
            "the electrical ceiling is conditional on the recorded drift and adjacent-grid bands and admits lossless service recovery",
            "full warm cooling, tritium services, cryogenic and other plant self loads are needed for a Q_eng_lower value"],
        "Q_eng_lower_status"=>"unresolved_full_plant_electric_loads",
        "l5_full_all_physics_pillars_closed"=>false,"full_physics_verified_net_gain"=>false)
    N.write_experiment_receipt(output,payload)
end

function assemble_full_oracles(paths::AbstractDict, base, output=joinpath(FULL_OUT,"portable-oracles"))
    function carry(row)
        result=Dict{String,String}()
        for (role,relative) in row
            isabspath(relative) && throw(ArgumentError("portable relative input reference required"))
            file=abspath(joinpath(base,relative));name=basename(file)
            L5Full.portable_l5_oracle_name(name) || throw(ArgumentError("expected a portable receipt basename"))
            destination=abspath(joinpath(output,name))
            file==destination || cp(file,destination;force=true)
            result[role]=name
        end
        result
    end
    expected=vcat(collect(values(paths["oracles"])),collect(values(get(paths,"attachments",Dict()))))
    allunique(basename.(expected)) || throw(ArgumentError("receipt basenames collide"))
    missing=[p for p in expected if !isfile(joinpath(base,p))]
    isempty(missing) || throw(ArgumentError("receipt inputs are missing: "*join(missing,", ")))
    mkpath(output)
    manifest=joinpath(output,"l5_full_oracle_manifest.toml")
    files=carry(paths["oracles"])
    attachments=carry(get(paths,"attachments",Dict()))
    write_l5_full_oracle_manifest(manifest,files;attachments)
    if haskey(paths,"mainline")
        inputs=paths["mainline"]
        config=TOML.parsefile(joinpath(base,inputs["config"]))
        assessment=TOML.parsefile(joinpath(base,inputs["assessment"]))
        export_l5_full_bundle(config,assessment,manifest,joinpath(output,"l5_full_hifi_verification.toml"))
    elseif validate_l5_full_oracle_manifest(manifest)["production_attachment_gates"]["benchmark_k"]
        L5Full.export_l5_full_frontier_review(manifest,joinpath(output,"l5_full_hifi_verification.toml"))
    end
    manifest
end

function assemble_full_oracles(input_path::AbstractString, output=joinpath(FULL_OUT,"portable-oracles"))
    assemble_full_oracles(TOML.parsefile(input_path),dirname(abspath(input_path)),output)
end

function default_full_oracle_inputs()
    runs=joinpath(FULL_ROOT,"runs")
    kinetic="l5-full-validation/kinetic-convergence"
    attachments=Dict("orbit_windings"=>"l5-alpha-validation/toroidal-113-paths.toml",
        "edge_refinement"=>"$kinetic/edge_convergence.toml")
    for (role,path) in (("gk_refinement","$kinetic/gk_convergence.toml"),
        ("gk_refinement_pending","$kinetic/gk_refinement_pending.toml"),
        ("benchmark_k","l5-full-validation/benchmark_k.toml"),
        ("regressions","l5-full-validation/regressions/regressions.toml"))
        isfile(joinpath(runs,path)) && (attachments[role]=path)
    end
    Dict("oracles"=>Dict("orbits"=>"l5-alpha-validation/toroidal-113-alpha-loss.toml",
        "mhd3d"=>"l5-alpha2b-validation/mhd3d_oracle_truth.toml", "hybrid_alpha"=>"l5-beta1-validation/hybrid_alpha_oracle_truth.toml",
        "gyrokinetic"=>"l5-beta2-validation/gyrokinetic_transport_oracle_truth.toml",
        "burn_sol"=>"l5-beta-complete-validation/kinetic_edge_burn_oracle_truth.toml",
        "neutronics"=>"l5-gamma1-validation/neutronics_oracle_truth.toml", "plant_fea"=>"l5-gamma2-validation/plant_fea_oracle_truth.toml"),
        "attachments"=>attachments)
end

if abspath(PROGRAM_FILE)==@__FILE__
    FULL_REQUIRE_LSF[]=any(==("--require-lsf"),ARGS)
    filter!(!=("--require-lsf"),ARGS)
    require_full_lsf()
    if length(ARGS)==3 && first(ARGS)=="--benchmark-k"
        inputs=benchmark_k_declared_input(ARGS[2])
        input_hashes=benchmark_k_input_hashes()
        observe=(result,_)->l5_full_discovery_observations(result)
        workers=parse(Int,get(ENV,"L5_BENCHMARK_K_WORKERS",string(min(2,Threads.nthreads()))))
        final_workers=parse(Int,get(ENV,"L5_BENCHMARK_K_FINAL_WORKERS",string(workers)))
        output=joinpath(get(ENV,"L5_BENCHMARK_K_OUTPUT_DIR",FULL_OUT),"benchmark_k.toml")
        result=Base.invokelatest(run_benchmark_k,inputs.seeds;inputs_sha256=input_hashes,fidelities=inputs.fidelities,observations=observe,
            oracle_manifest_path=ARGS[3],output,generations=2,proposals_per_family=4,workers,final_workers)
        println(result)
        L5Full.Neutronics.read_experiment_receipt(output,K_SCHEMA)["production_search_qualified"] || exit(1)
    elseif length(ARGS)==4 && first(ARGS)=="--benchmark-k-seeds"
        evidence=benchmark_k_seed_evidence(ARGS[2],ARGS[3])
        println(L5Full.Neutronics.write_experiment_receipt(ARGS[4],evidence))
    elseif length(ARGS)==3 && first(ARGS)=="--benchmark-k-neutronic-preflight"
        println(verify_benchmark_k_neutronic_seeds(ARGS[2],ARGS[3]))
    elseif length(ARGS)==3 && first(ARGS)=="--benchmark-k-warm-mesh-preflight"
        println(verify_benchmark_k_neutronic_seeds(ARGS[2],ARGS[3];preflight=:warm))
    elseif length(ARGS)==3 && first(ARGS)=="--benchmark-k-wall-mesh-preflight"
        println(verify_benchmark_k_neutronic_seeds(ARGS[2],ARGS[3];preflight=:wall))
    elseif length(ARGS)==3 && first(ARGS)=="--benchmark-k-connections-preflight"
        println(verify_benchmark_k_neutronic_seeds(ARGS[2],ARGS[3];preflight=:connections))
    elseif length(ARGS)==3 && first(ARGS)=="--benchmark-k-dec-aperture-preflight"
        println(verify_benchmark_k_dec_apertures(ARGS[2],ARGS[3]))
    elseif length(ARGS)==3 && first(ARGS)=="--benchmark-k-open-aperture-preflight"
        println(verify_benchmark_k_open_apertures(ARGS[2],ARGS[3]))
    elseif length(ARGS)==4 && first(ARGS)=="--benchmark-k-closed-excitation-preflight"
        println(verify_benchmark_k_closed_excitation(ARGS[2],ARGS[3],ARGS[4]))
    elseif length(ARGS)>=4 && first(ARGS)=="--benchmark-k-archived-g-windings"
        println(verify_benchmark_k_archived_g_windings(ARGS[2:end]...))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-hybrid-preflight"
        println(verify_benchmark_k_hybrid_candidates(ARGS[2:end]...))
    elseif length(ARGS)==7 && first(ARGS)=="--benchmark-k-hybrid-preflight"
        println(verify_benchmark_k_hybrid_candidates(ARGS[2:6]...;earlier_path=ARGS[7]))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-terminal-kinetics"
        println(verify_benchmark_k_hybrid_candidates(ARGS[2:end]...;kinetic_followon=true))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-terminal-kinetics-extended"
        println(verify_benchmark_k_hybrid_candidates(ARGS[2:end]...;kinetic_followon=true,extended_window=true))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-closed-periodic"
        println(verify_benchmark_k_closed_periodic(ARGS[2:end]...))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-closed-nested"
        println(verify_benchmark_k_closed_nested(ARGS[2:end]...))
    elseif length(ARGS)==7 && first(ARGS)=="--benchmark-k-closed-nested"
        println(verify_benchmark_k_closed_nested(ARGS[2:6]...;padding_reference_path=ARGS[7]))
    elseif length(ARGS)==7 && first(ARGS)=="--benchmark-k-closed-periodic-refined"
        println(verify_benchmark_k_closed_periodic(ARGS[2:6]...;
            maximum_turns=52,half_steps=256,previous_path=ARGS[7]))
    elseif length(ARGS)==7 && first(ARGS)=="--benchmark-k-closed-section-map"
        println(verify_benchmark_k_closed_periodic(ARGS[2:6]...;
            maximum_turns=52,half_steps=256,previous_path=ARGS[7],section_map_search=true))
    elseif length(ARGS)==7 && first(ARGS)=="--benchmark-k-closed-conservative-field"
        println(verify_benchmark_k_closed_periodic(ARGS[2:6]...;
            maximum_turns=52,half_steps=256,previous_path=ARGS[7],
            section_map_search=true,conservative_field_search=true))
    elseif length(ARGS)==8 && first(ARGS)=="--benchmark-k-closed-long-gk"
        level=parse(Int,ARGS[8])
        level in (1,2) || throw(ArgumentError("the periodic GK level must be 1 or 2"))
        println(verify_benchmark_k_closed_periodic(ARGS[2:6]...;
            maximum_turns=52,half_steps=256,previous_path=ARGS[7],section_map_search=true,
            conservative_field_search=true,normalized_duration=192.,kinetic_levels=(level,)))
    elseif length(ARGS)==7 && first(ARGS)=="--benchmark-k-closed-profile-audit"
        println(verify_benchmark_k_closed_periodic(ARGS[2:6]...;maximum_turns=52,half_steps=256,
            previous_path=ARGS[7],section_map_search=true,conservative_field_search=true,profile_audit_only=true))
    elseif length(ARGS)==5 && first(ARGS)=="--benchmark-k-open-burn-sol"
        println(verify_benchmark_k_open_burn(ARGS[2:end]...))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-dec"
        println(verify_benchmark_k_open_burn(ARGS[2:5]...;dec_reference_path=ARGS[6]))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-plant-source"
        println(verify_benchmark_k_open_burn(ARGS[2:5]...;dec_reference_path=ARGS[6],archive_plant_source=true))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-mainline"
        println(verify_benchmark_k_open_mainline(ARGS[2:end]...))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-mainline-finite"
        println(verify_benchmark_k_open_mainline(ARGS[2:end]...;finite_window_only=true))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-mainline-window-start"
        println(verify_benchmark_k_open_mainline(ARGS[2:end]...;finite_window_only=true,project_window_start=true))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-mainline-metered-feed"
        println(verify_benchmark_k_open_mainline(ARGS[2:end]...;finite_window_only=true,project_window_start=true,project_fuel_inlet=true))
    elseif length(ARGS)==7 && first(ARGS)=="--benchmark-k-open-mainline-finite"
        println(verify_benchmark_k_open_mainline(ARGS[2:6]...;finite_window_only=true,replay_path=ARGS[7]))
    elseif length(ARGS)==5 && first(ARGS)=="--benchmark-k-open-target"
        println(verify_benchmark_k_open_target(ARGS[2:end]...))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-compact-target"
        println(verify_benchmark_k_open_target(ARGS[2:5]...;previous_target_path=ARGS[6]))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-external-pipes"
        println(verify_benchmark_k_open_target(ARGS[2:5]...;previous_target_path=ARGS[6],external_pipes=true))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-electrical"
        println(verify_benchmark_k_open_electrical(ARGS[2:end]...))
    elseif length(ARGS)==5 && first(ARGS)=="--benchmark-k-open-neutron-window"
        println(verify_benchmark_k_open_neutron_window(ARGS[2:end]...))
    elseif length(ARGS)==6 && first(ARGS)=="--benchmark-k-open-spatial-heat"
        println(verify_benchmark_k_open_neutron_window(ARGS[2:5]...;spatial_reference_path=ARGS[6]))
    elseif length(ARGS)==4 && first(ARGS)=="--benchmark-k-open-winding-support"
        println(verify_benchmark_k_open_winding_support(ARGS[2:end]...))
    elseif length(ARGS)==5 && first(ARGS)=="--benchmark-k-open-fuel-window"
        println(replay_benchmark_k_open_fuel(ARGS[2:end]...))
    else
        length(ARGS)<=2 || error("usage: run_l5_full.jl [RECEIPT_INPUTS [OUTPUT_DIR]] | --benchmark-k DECLARATIONS | --benchmark-k-seeds IRRADIATION PLANT OUTPUT | --benchmark-k-*-preflight SEEDS OUTPUT")
        output=length(ARGS)==2 ? last(ARGS) : joinpath(FULL_OUT,"portable-oracles")
        println(isempty(ARGS) ? assemble_full_oracles(default_full_oracle_inputs(),joinpath(FULL_ROOT,"runs"),output) :
            assemble_full_oracles(first(ARGS),output))
    end
end
