include(joinpath(@__DIR__, "run_l5_gamma2.jl"))

function validate_l5_gamma2(path; irradiation_path=nothing, edge_path=nothing, recompute=false)
    payload = N.read_experiment_receipt(path, GAMMA2_SCHEMA; root=GAMMA1_ROOT)
    payload["julia_version"] == string(VERSION) || error("Julia runtime differs")
    rows = payload["rows"]
    !isempty(rows) || error("Benchmark J has no paired numerical results; inspect retained failures")
    payload["diagnostic_front_indices"] == N.benchmark_i_front(rows) || error("front differs on replay")
    front=benchmark_j_front(rows)
    front==payload["acceptance_front_indices"] &&
        payload["whole_gamma2_validated"]==(length(front)>=3 && length(Set(rows[i]["fine"]["topology"] for i in front))==2) ||
        error("Benchmark J acceptance front differs")
    cases=payload["irradiation_cases"]
    payload["missing_irradiation_topologies"]==setdiff(["toroidal","cylindrical"],keys(cases)) ||
        error("irradiation topology coverage differs")
    inputs=nothing
    if irradiation_path!==nothing || edge_path!==nothing
        irradiation_path!==nothing && edge_path!==nothing || error("replay requires both upstream receipts")
        inputs=load_benchmark_j_inputs(irradiation_path,edge_path)
        inputs.irradiation_sha256==payload["irradiation_receipt_payload_sha256"] || error("upstream irradiation receipt differs")
        inputs.edge_sha256==payload["edge_receipt_payload_sha256"] || error("upstream edge receipt differs")
        inputs.edge_level_sha256==payload["coarser_edge_payload_sha256"] || error("upstream edge grid bands differ")
        benchmark_j_irradiation_cases(inputs.irradiation)==cases || error("upstream irradiation cases differ")
    end
    for row in rows
        coarse, fine = row["coarse"], row["fine"]
        fine["controls"] == coarse["controls"] && fine["wall_FEA_elements"] == 8coarse["wall_FEA_elements"] ||
            error("the same physical candidate requires a twofold refined wall mesh")
        geometry=cases[fine["topology"]]
        coarse["topology"]==fine["topology"] && row["irradiation_audit_index"]==geometry["audit_index"] &&
            coarse["irradiation_mesh_sha256"]==fine["irradiation_mesh_sha256"]==geometry["geometry_sha256"] ||
            error("paired results do not use the same qualified irradiation mesh")
        fine["thermal_relative_defect"] < 1e-12 && fine["electric_relative_defect"] < 1e-6 || error("coupled budget defect")
        stress = ["wall_peak_von_mises_Pa", "support_peak_von_mises_Pa", "winding_strain_peak"]
        delta = maximum(abs(coarse[k]-fine[k])/max(abs(fine[k]),floatmin(Float64)) for k in stress)
        delta == row["fea_grid_relative_change"] || error("grid comparison differs on replay")
        bound=row["power_bound"]
        fine["refrigerator"]==payload["refrigerator"] &&
            benchmark_j_cold_factor(coarse,fine)==bound["refrigeration_ratio"] || error("J refrigerator identity differs")
        audit=P.plant_electric_interval([bound["gross_interval_W"]],[bound["recirculating_interval_W"]])
        audit.Q_eng_lower==bound["Q_eng_lower"]==fine["Q_eng_lower"] && audit.Q_eng_upper==bound["Q_eng_upper"] ||
            error("plant power interval differs")
        if inputs!==nothing
            irradiation=inputs.irradiation["independent_audits"][row["irradiation_audit_index"]]
            coil=N.benchmark_i_geometry(fine["topology"],irradiation["variables"];fine=irradiation["fine_geometry"])
            width=fine["controls"][2]/2+fine["controls"][3]
            fine["irradiated_wall_fraction"]==2width*.22/irradiation["first_wall_uncut_inner_area_m2"] ||
                error("J coupon load fraction differs from geometry")
            expected=benchmark_j_cooling(coil,payload["refrigerator"],fine["irradiated_wall_fraction"])
            Dict(string(k)=>v for (k,v) in pairs(expected))==fine["cooling"] || error("J magnet rating differs")
            benchmark_j_gain_bound(coarse,fine,irradiation,inputs.edge)==bound || error("propagated power interval differs")
        end
        row["objectives"]==[fine["Q_eng_lower"],fine["worst_FEA_margin"],fine["temperature_margin"],
            -fine["start_tritium_kg"],-delta] || error("recorded Pareto objectives differ")
    end
    if recompute
        haskey(ENV,"LSB_JOBID") || error("numerical replay belongs on an allocated CPU node")
        inputs!==nothing || error("numeric replay requires both upstream receipts")
        results=benchmark_j(inputs.irradiation,inputs.edge;refrigerator=payload["refrigerator"])
        N.experiment_payload_bytes(Dict("rows"=>results["rows"])) == N.experiment_payload_bytes(Dict("rows"=>rows)) ||
            error("Benchmark J numerical solve differs on replay")
    end
    payload["full_physics_verified_net_gain"] == false || error("invalid external verification flag")
    println("Benchmark J replay: records=",length(rows),", difference=0, numerical_recompute=",recompute,
        ", production_qualified=",payload["whole_gamma2_validated"])
    payload
end

if abspath(PROGRAM_FILE) == @__FILE__
    paths = filter(!=("--recompute"),ARGS)
    length(paths) in (0,1,3) || error("usage: validate_l5_gamma2.jl [oracle [gamma1 oracle and edge receipt]] [--recompute]")
    validate_l5_gamma2(isempty(paths) ? GAMMA2_OUT : paths[1]; recompute="--recompute" in ARGS,
        irradiation_path=length(paths)==3 ? paths[2] : nothing, edge_path=length(paths)==3 ? paths[3] : nothing)
end
