"""Independent small hand-reference cases used by the Phase 01 input path."""
function _phase01_close(actual::Real, expected::Real, rtol::Real)
    isfinite(actual) && isfinite(expected) &&
        abs(Float64(actual) - Float64(expected)) <= Float64(rtol) * max(abs(Float64(expected)), 1.0)
end

function phase01_reference_results(raw_config::AbstractDict)
    cfg = get(raw_config, "phase01_reference", nothing)
    cfg isa AbstractDict || throw(ArgumentError("missing [phase01_reference] section"))
    tol = Float64(get(cfg, "relative_tolerance", 1e-3))
    isfinite(tol) && 0 < tol <= 0.01 || throw(ArgumentError("reference tolerance must be in (0, 1e-2]"))

    energy = cfg["energy_partition"]
    model = DTFusionModel(alpha_deposition_fraction=Float64(energy["alpha_deposition_fraction"]),
                          neutron_deposition_fraction=Float64(energy["neutron_deposition_fraction"]))
    rate, diag = fusion_dt_rate(model, [1e20], [1e20], [1.0], [1e20];
        reaction_temperature_K=[Float64(energy["reaction_temperature_K"])])
    only(rate) > 0 || throw(ArgumentError("energy reference requires a positive reaction rate"))
    alpha_inventory_fraction = Float64(energy["alpha_inventory_fraction"])
    wall_capture = Float64(energy["wall_capture_fraction"])
    0 <= alpha_inventory_fraction <= 1 && 0 <= wall_capture <= 1 ||
        throw(ArgumentError("energy-reference fractions must lie in [0,1]"))
    released_MeV = DT_RELEASE_ENERGY_J / _LAW_KEV_J / 1e3
    plasma_MeV = only(diag.deposition_power_density_W_m3) / only(rate) /
                 _LAW_KEV_J / 1e3
    alpha_inventory_MeV = DT_ALPHA_ENERGY_J * alpha_inventory_fraction / _LAW_KEV_J / 1e3
    unassigned_MeV = only(diag.escaped_power_density_W_m3) / only(rate) /
                     _LAW_KEV_J / 1e3 - alpha_inventory_MeV
    wall_MeV = unassigned_MeV * wall_capture
    outside_MeV = unassigned_MeV * (1.0 - wall_capture)
    energy_values = Dict("released_MeV"=>released_MeV, "plasma_deposition_MeV"=>plasma_MeV,
        "fast_alpha_inventory_MeV"=>alpha_inventory_MeV, "wall_deposition_MeV"=>wall_MeV,
        "system_escape_MeV"=>outside_MeV,
        "channel_sum_MeV"=>plasma_MeV + alpha_inventory_MeV + wall_MeV + outside_MeV)
    energy_expected = Dict{String,Float64}(String(k)=>Float64(v) for (k,v) in energy["expected_MeV"])
    energy_checks = Dict(k=>_phase01_close(v, get(energy_expected,k,NaN), tol)
                         for (k,v) in energy_values)
    energy_passed = all(values(energy_checks))

    temperature = Float64(energy["reaction_temperature_K"])
    ti = Float64[temperature]
    base_rate, _ = dt_fusion_event_rate_at_time(model, [1e20], [1e20], [1.0], [1e20];
        reaction_temperature_K=ti, time_s=0.0)
    late_rate, _ = dt_fusion_event_rate_at_time(model, [1e20], [1e20], [1.0], [1e20];
        reaction_temperature_K=ti, time_s=Float64(energy["late_time_s"]))
    half_fuel_rate, _ = dt_fusion_event_rate_at_time(model, [0.5e20], [1e20], [1.0], [1e20];
        reaction_temperature_K=ti, time_s=Float64(energy["late_time_s"]))
    hotter_rate, _ = dt_fusion_event_rate_at_time(model, [1e20], [1e20], [1.0], [1e20];
        reaction_temperature_K=[Float64(energy["hotter_temperature_K"])], time_s=0.0)
    legacy_clock_rejected = false
    try
        validate_state_driven_reaction_metadata(Dict("birth_stop_s"=>Float64(energy["late_time_s"])))
    catch err
        legacy_clock_rejected = err isa ArgumentError
    end
    causality = Dict("same_state_late_to_initial_rate_ratio"=>only(late_rate)/only(base_rate),
        "half_fuel_to_base_rate_ratio"=>only(half_fuel_rate)/only(base_rate),
        "hotter_state_rate_ratio"=>only(hotter_rate)/only(base_rate),
        "legacy_birth_stop_metadata_rejected"=>legacy_clock_rejected)
    causality_checks = Dict(
        "time_does_not_gate_reaction"=>_phase01_close(causality["same_state_late_to_initial_rate_ratio"],1.0,tol),
        "fuel_change_changes_rate"=>_phase01_close(causality["half_fuel_to_base_rate_ratio"],0.5,tol),
        "temperature_change_changes_rate"=>(causality["hotter_state_rate_ratio"] > 1.0),
        "legacy_clock_rejected"=>legacy_clock_rejected)

    pressure = cfg["magnetic_pressure"]
    μ0 = 4 * π * 1e-7
    p_mag = Float64(pressure["B_T"])^2 / (2 * μ0)
    beta = Float64(pressure["plasma_pressure_Pa"]) / p_mag
    pressure_expected = Dict{String,Float64}(String(k)=>Float64(v) for (k,v) in pressure["expected"])
    pressure_values = Dict("magnetic_pressure_Pa"=>p_mag, "beta"=>beta)
    pressure_checks = Dict(k=>_phase01_close(v,get(pressure_expected,k,NaN),tol)
                           for (k,v) in pressure_values)

    adiabat = cfg["adiabatic_compression"]
    gamma = Float64(adiabat["gamma"])
    u1 = Float64(adiabat["initial_internal_energy_J"])
    v1 = Float64(adiabat["initial_volume_m3"])
    v2 = Float64(adiabat["final_volume_m3"])
    gamma > 1 && u1 > 0 && v1 > v2 > 0 ||
        throw(ArgumentError("adiabatic reference requires gamma>1 and a positive compression"))
    u2 = u1 * (v1/v2)^(gamma-1)
    compression = Dict("final_internal_energy_J"=>u2,
        "reversible_work_on_gas_J"=>u2-u1,
        "final_to_initial_temperature_ratio"=>(v1/v2)^(gamma-1),
        "final_to_initial_density_ratio"=>v1/v2)
    adiabat_expected = Dict{String,Float64}(String(k)=>Float64(v) for (k,v) in adiabat["expected"])
    adiabat_checks = Dict(k=>_phase01_close(v,get(adiabat_expected,k,NaN),tol)
                          for (k,v) in compression)

    Dict{String,Any}(
        "status"=>(energy_passed && all(values(causality_checks)) && all(values(pressure_checks)) &&
                   all(values(adiabat_checks))) ? "passed" : "failed",
        "relative_tolerance"=>tol,
        "energy_partition"=>Dict("assumptions"=>String(energy["assumptions"]),
            "actual_MeV"=>energy_values,"expected_MeV"=>energy_expected,
            "checks"=>energy_checks,"passed"=>energy_passed),
        "reaction_causality"=>Dict("actual"=>causality,"checks"=>causality_checks,
            "passed"=>all(values(causality_checks))),
        "magnetic_pressure"=>Dict("assumptions"=>String(pressure["assumptions"]),
            "actual"=>pressure_values,"expected"=>pressure_expected,
            "checks"=>pressure_checks,"passed"=>all(values(pressure_checks))),
        "adiabatic_compression"=>Dict("assumptions"=>String(adiabat["assumptions"]),
            "actual"=>compression,"expected"=>adiabat_expected,
            "checks"=>adiabat_checks,"passed"=>all(values(adiabat_checks))))
end
