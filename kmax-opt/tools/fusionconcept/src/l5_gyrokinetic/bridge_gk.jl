const GK_RECEIPTS = MHD3D.M
const GK_ORACLE_SCHEMA = "fusionconcept_l5_beta2_transport_oracle_v1"

function gk_oracle_observations(receipt)
    (; receipt.ripple_3_2, receipt.ion_heat_W_m2, receipt.electron_heat_W_m2,
        receipt.ion_particles_m2_s, receipt.electron_particles_m2_s,
        receipt.independent_balance, receipt.numerical_floor_injection_J,
        ion_turbulent_chi_m2_s=receipt.heat_diffusivity_m2_s[1],
        electron_turbulent_chi_m2_s=receipt.heat_diffusivity_m2_s[2],
        ion_neoclassical_chi_m2_s=receipt.neoclassical.heat_diffusivity_m2_s[1],
        electron_neoclassical_chi_m2_s=receipt.neoclassical.heat_diffusivity_m2_s[2],
        bootstrap_current_A_m2=receipt.neoclassical.current_A_m2,
        electric_field_V_m=receipt.neoclassical.electric_field_V_m,
        receipt.density_m3, receipt.temperature_J, receipt.field_T)
end

"""Export qualified Pareto rows with reproducible input and two-grid differences."""
function export_gk_oracle(path, benchmark)
    benchmark.passed ||
        throw(ArgumentError("a transport oracle requires a passed Benchmark G"))
    rows = [begin
        row = benchmark.rows[i]
        fine, coarse = gk_oracle_observations(row.refined), gk_oracle_observations(row.coarse)
        band = Dict(string(k)=>abs(fine[k]-coarse[k]) for k in keys(fine))
        (;row.parameters, error_band=band, refined=fine)
    end for i in benchmark.pareto]
    payload = (; schema=GK_ORACLE_SCHEMA, julia_version=string(VERSION),
        benchmark.seed, benchmark.duration, benchmark.amplitude,
        full_physics_verified_net_gain=false, rows)
    GK_RECEIPTS.write_mhd_receipt(path, (;payload, sha256=GK_RECEIPTS.payload_sha256(payload)))
end

function replay_gk_oracle(path)
    receipt = TOML.parsefile(path)
    payload = receipt["payload"]
    payload["schema"] == GK_ORACLE_SCHEMA && payload["julia_version"] == string(VERSION) &&
        payload["full_physics_verified_net_gain"] === false &&
        receipt["sha256"] == GK_RECEIPTS.payload_sha256(payload) ||
        throw(ArgumentError("transport oracle contract or SHA-256 mismatch"))
    case = benchmark_g_start(seed=payload["seed"])
    scales = benchmark_g_scales(case)
    rows = Vector{NamedTuple}(undef,length(payload["rows"]))
    Threads.@threads for i in eachindex(rows)
        row = payload["rows"][i]
        expected = row["refined"]
        error_band = row["error_band"]
        all(v -> v isa Real && isfinite(v) && v >= 0, values(error_band)) ||
            throw(ArgumentError("invalid transport oracle grid-error band"))
        result = benchmark_g_measure(case, Float64.(row["parameters"]), scales; fine=true,
            duration=payload["duration"], amplitude=payload["amplitude"])
        observations = gk_oracle_observations(result)
        difference = Dict(string(key) => abs(value - expected[string(key)]) for (key, value) in pairs(observations))
        passed = result.quasi_stationary && result.independent_balance < 1e-6 &&
            result.numerical_floor_injection_J == 0
        for (key, value) in pairs(observations)
            id = string(key)
            # Balance has an absolute bound because its scale is roundoff.
            tolerance = key == :independent_balance ? 1e-10 :
                key == :numerical_floor_injection_J ? 0.0 : 1e-8 * abs(expected[id])
            passed &= isfinite(value) && difference[id] <= tolerance
        end
        rows[i] = (;passed, difference)
    end
    (;passed=length(rows) >= 2 && all(row -> row.passed, rows), rows,
        sha256=receipt["sha256"])
end
