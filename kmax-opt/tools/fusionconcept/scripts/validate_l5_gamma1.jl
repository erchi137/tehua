include(joinpath(@__DIR__, "run_l5_gamma1.jl"))

function replay_gamma1_mapping(row)
    response=get(row,"mapped_response",nothing)
    if response===nothing
        row["mapping_status"]!="computed" && row["independent_balance_relative_defect"]==Inf ||
            error("mapped response is missing")
        return false
    end

    N=L5Neutronics
    F=N.FusionConceptStage01
    row["mapping_status"]=="computed" && row["mapping_estimator"]=="conservation_conditioned" ||
        error("mapped response estimator differs")
    defect=row["raw_energy_defect_eV"]
    sigma=row["raw_energy_standard_error_eV"]
    isfinite(defect) && isfinite(sigma) && sigma>=0 || error("invalid raw energy statistics")
    raw_z=sigma>0 ? abs(defect)/sigma : (iszero(defect) ? 0. : Inf)
    observables=row["source_observables"]
    scale=max(abs(observables[1]),abs(observables[2]),sum(abs,observables[3:6]))
    evaluation=get(row,"evaluation_kerma_bound_eV",0.)
    aggregate=get(row,"aggregate_MT5_Q_bound_eV",0.)
    all(x->isfinite(x)&&x>=0,(evaluation,aggregate)) && raw_z==row["raw_energy_z"] &&
        abs(defect)<=N.BENCHMARK_I_RAW_ENERGY_Z_LIMIT*sigma+evaluation+aggregate+64eps(Float64)*scale ||
        error("raw independent-KERMA replay differs")
    case=N.benchmark_i_geometry(row["topology"],row["variables"];fine=row["fine_geometry"])
    response["transport_mesh_sha256"]==row["geometry_sha256"]==case.assembly.geometry_sha256 ||
        error("mapped transport mesh differs")
    response["wall_area_m2"]==row["receiver_area_m2"] || error("mapped receiver areas differ")
    magnet=N.benchmark_i_magnet_screen(case)
    expected_magnet=(case.port_gap,magnet.dump_time,magnet.hotspot)
    saved_magnet=(row["straight_port_clearance_m"],row["winding_dump_time_s"],row["winding_quench_hotspot_index"])
    magnet.passed==row["mainline_magnet_passed"] && all(isapprox.(expected_magnet,saved_magnet;rtol=1e-12,atol=0)) ||
        error("magnet replay differs")

    birth=response["source_neutron_energy_eV"]
    birth==first(observables) || error("mapped birth energy differs")
    relative_error=row["mapped_response_relative_error"]
    interval=row["aggregate_Q_interval_eV_per_source"]
    aggregate==maximum(abs,interval) && row["nuclear_data_uncertainty_eV"]==evaluation+(last(interval)-first(interval))/2 &&
        response["nuclear_data_uncertainty_eV"]==row["nuclear_data_uncertainty_eV"] &&
        last(relative_error)>=response["nuclear_data_uncertainty_eV"]/birth || error("nuclear data interval replay differs")
    declaration=Dict("source"=>row["mapped_response_source"],
        "relative_error"=>relative_error,"mapped_responses"=>[response])
    mapped=F.mapped_shell_neutron_transport(case.g,case.shells,case.magnet,case.assembly.surfaces,declaration;birth_energy_eV=birth)
    mapped.coupled_neutron_gamma && mapped.non_fusion_reaction_evidence.channel_kind=="non_fusion" ||
        error("mapped neutron reaction evidence differs")
    heat_keys=("first_wall_heat_fraction","blanket_heat_fraction","winding_heat_fraction","other_heat_fraction")
    heat=[birth*only(response[key]) for key in heat_keys]
    balance=N.neutron_energy_balance(birth,mapped.non_fusion_reaction_evidence.release_eV,heat;
        escaped_neutron_eV=birth*only(mapped.neutron_escape_fraction),
        escaped_photon_eV=birth*only(mapped.photon_escape_fraction))
    saved_defect=row["independent_balance_relative_defect"]
    0<=saved_defect<1e-12 && balance.relative_defect<1e-12 &&
        isapprox(saved_defect,balance.relative_defect;rtol=0,atol=32eps(Float64)) ||
        error("independent mapped energy balance differs")
    isempty(row["receiver_regions_without_resolved_area"]) && row["receiver_area_relative_quadrature_difference"]<=0.01
end

function replay_gamma1_candidate(row)
    N=L5Neutronics
    winding=N.benchmark_i_winding_screen(row["pointwise_winding_heat_upper_W_m3"],row["pointwise_winding_fluence_upper_m2"])
    winding==row["winding_pointwise_screen"] || error("winding qualification replay differs")
    mapped=replay_gamma1_mapping(row)
    mapped==row["mainline_energy_map_passed"] || error("mainline mapping qualification replay differs")
    tbr=row["TBR_sampling_lower"]>=1.05
    tbr==row["TBR_sampling_gate"] || error("TBR qualification replay differs")
    row["fine_geometry"] && row["histories"]>=200_000 && tbr && winding && row["mainline_magnet_passed"] && mapped
end

function validate_l5_gamma1(path; recompute=false)
    N = L5Neutronics
    receipt = read_experiment_receipt(path, N.BENCHMARK_I_SCHEMA; root=GAMMA1_ROOT)
    receipt["julia_version"] == string(VERSION) || error("Julia runtime differs")
    rows = receipt["independent_audits"]
    !isempty(rows) && all(r -> r["histories"] >= 200_000, rows) || error("independent audits are missing")
    Set(r["topology"] for r in rows) == Set(["toroidal", "cylindrical"]) || error("both physical geometries are required")
    all(r -> r["TBR_sampling_lower"] == max(0., r["TBR"] - 3r["TBR_standard_error"]), rows) || error("TBR replay differs")
    receipt["diagnostic_front_indices"] == N.benchmark_i_topology_fronts(rows) || error("front replay differs")
    for r in rows
        replay_gamma1_candidate(r)==r["acceptance_qualified"] || error("candidate qualification replay differs")
    end
    acceptance=N.benchmark_i_acceptance(rows)
    all(get(receipt,key,nothing)==value for (key,value) in acceptance) ||
        error("acceptance front replay differs")
    if recompute
        haskey(ENV, "LSB_JOBID") || error("numerical replay belongs on an allocated CPU node")
        library = load_processed_library()
        for row in rows
            actual = N.benchmark_i_case(library, row["topology"], row["variables"], row["histories"], row["seed"];
                fine=true,aggregate_reactions=receipt["aggregate_evidence"])
            N.experiment_payload_bytes(actual) == N.experiment_payload_bytes(row) || error("transport replay differs")
        end
    end
    receipt["full_physics_verified_net_gain"] == false || error("invalid external verification flag")
    println("Benchmark I replay: records=", length(rows), ", difference=0, numerical_recompute=", recompute,
        ", production_qualified=", receipt["whole_gamma1_validated"])
    receipt
end

if abspath(PROGRAM_FILE) == @__FILE__
    paths = filter(!=("--recompute"), ARGS)
    length(paths) <= 1 || error("usage: validate_l5_gamma1.jl [oracle] [--recompute]")
    validate_l5_gamma1(isempty(paths) ? GAMMA1_OUT : only(paths); recompute="--recompute" in ARGS)
end
