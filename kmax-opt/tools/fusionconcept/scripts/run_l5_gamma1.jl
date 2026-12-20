using TOML
if !isdefined(@__MODULE__, :L5Neutronics)
    include(joinpath(@__DIR__, "..", "src", "l5_neutronics", "L5Neutronics.jl"))
end
using .L5Neutronics

const GAMMA1_ROOT = dirname(@__DIR__)
const GAMMA1_CODE = ["src/l5_neutronics", "src/law_shell_neutronics.jl", "src/law_plasma_shell_dt.jl",
    "src/law_plasma_shell_plant_input.jl", "models/baseline/inductive_engineering_seed.toml",
    "scripts/run_l5_gamma1.jl", "scripts/validate_l5_gamma1.jl"]
const GAMMA1_OUT = joinpath(GAMMA1_ROOT, "runs", "l5-gamma1-validation", "neutronics_oracle_truth.toml")

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || error("usage: run_l5_gamma1.jl [oracle output]")
    result = benchmark_i(; progress=s -> (println(s); flush(stdout)))
    payload = merge(result, Dict("schema" => L5Neutronics.BENCHMARK_I_SCHEMA,
        "julia_version" => string(VERSION), "source_sha256" => experiment_source_hashes(GAMMA1_ROOT, GAMMA1_CODE),
        "energy_verification" => "raw KERMA with evaluation and bounded MT5 uncertainty, followed by nominal independent mainline balance"))
    println(write_experiment_receipt(isempty(ARGS) ? GAMMA1_OUT : only(ARGS), payload))
end
