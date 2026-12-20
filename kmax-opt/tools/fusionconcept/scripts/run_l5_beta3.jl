using LinearAlgebra
using TOML

isdefined(@__MODULE__,:L5EdgeBurn) || include(joinpath(@__DIR__,"..","src","l5_edge_burn","L5EdgeBurn.jl"))
const EdgeBurn=L5EdgeBurn
const BURN_ROOT=normpath(joinpath(@__DIR__,".."))
const BURN_OUTPUT=joinpath(BURN_ROOT,"runs","l5-beta-complete-validation")
const G_OUTPUT=joinpath(BURN_ROOT,"runs","l5-beta2-validation")

function h_upstream()
    oracle=joinpath(G_OUTPUT,"gyrokinetic_transport_oracle_truth.toml")
    validation=joinpath(G_OUTPUT,"validation.toml")
    if !isfile(validation) || !isfile(oracle)
        cmd=Cmd(`$(Base.julia_cmd()) --project=. --threads=auto scripts/validate_l5_beta2.jl`;dir=BURN_ROOT)
        run(cmd)
    end
    TOML.parsefile(validation)["passed"] || error("the upstream beta2 validation failed")
    receipt=EdgeBurn.upstream_oracle(oracle)
    replay=TOML.parsefile(joinpath(G_OUTPUT,"oracle_replay.toml"))
    replay["passed"] && replay["sha256"]==receipt["sha256"] || error("missing upstream transport replay")
    receipt
end

function run_l5_beta3(output=BURN_OUTPUT)
    VERSION==v"1.10.5" || throw(ArgumentError("Julia 1.10.5 required"))
    BLAS.set_num_threads(1)
    began=time_ns()
    mkpath(output)
    records=EdgeBurn.prepare_support(output,h_upstream())
    training=EdgeBurn.prepare_h_training(output,first(records))
    measured=EdgeBurn.benchmark_h(records,training)
    selection_start=time_ns()
    magnet=EdgeBurn.burn_field()
    parameter_error=maximum(norm(magnet.parameters-r.winding_parameters)/max(norm(magnet.parameters),1.) for r in records)
    same_winding=parameter_error<1e-12 && all(r->r.field_trial==magnet.trial &&
        isapprox(r.magnet_margin,magnet.magnet_margin;rtol=1e-10,atol=1e-12),records)
    selection=(;passed=same_winding,parameter_error,trial=magnet.trial,training_markers=40,
        selected_retained=magnet.retained,axis_peak_T=magnet.field_T,magnet.magnet_margin,
        trials=magnet.trials,elapsed_seconds=(time_ns()-selection_start)*1e-9)
    benchmark=(;measured...,passed=measured.passed && same_winding,selection)
    R=EdgeBurn.Receipts
    intervals=[EdgeBurn.read_signed(joinpath(output,"mirror_kinetic_"*l*".toml"),EdgeBurn.SUPPORT_SCHEMA)["elapsed_seconds"]
        for l in ("coarse","refined")]
    R.write_mhd_receipt(joinpath(output,"benchmark_h.toml"),(;benchmark...,
        training_elapsed_seconds=training.elapsed_seconds,mirror_elapsed_seconds=intervals))
    println("Benchmark H passed=",benchmark.passed," refined front=",benchmark.pareto)
    flush(stdout)
    replay=if benchmark.passed
        path=joinpath(output,"kinetic_edge_burn_oracle_truth.toml")
        EdgeBurn.export_h_oracle(path,benchmark,records)
        start=time_ns()
        result=EdgeBurn.replay_h_oracle(path)
        (;result...,elapsed_seconds=(time_ns()-start)*1e-9)
    else
        (;passed=false,reason="Benchmark H has no qualified front")
    end
    R.write_mhd_receipt(joinpath(output,"oracle_replay.toml"),replay)
    (;passed=benchmark.passed && replay.passed,benchmark,replay,records,elapsed_seconds=(time_ns()-began)*1e-9)
end

if abspath(PROGRAM_FILE)==@__FILE__
    result=if isempty(ARGS)
        run_l5_beta3()
    elseif length(ARGS)==2 && first(ARGS)=="--replay"
        BLAS.set_num_threads(1)
        EdgeBurn.replay_h_oracle(last(ARGS))
    else
        throw(ArgumentError("expected no arguments or --replay <oracle>"))
    end
    println("L5 beta3 passed=",result.passed)
    exit(result.passed ? 0 : 1)
end
