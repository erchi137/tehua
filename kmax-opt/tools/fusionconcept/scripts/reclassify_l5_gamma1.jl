using SHA
include(joinpath(@__DIR__, "validate_l5_gamma1.jl"))

function reclassify_l5_gamma1(input, expected_file_sha256, output)
    N = L5Neutronics
    abspath(input) != abspath(output) || throw(ArgumentError("preserve the original audit receipt"))
    bytes2hex(open(sha256, input)) == expected_file_sha256 || error("archived audit file hash differs")
    original = N.read_experiment_receipt(input, N.BENCHMARK_I_SCHEMA)
    haskey(original, "acceptance_front_by_topology") && error("expected a legacy combined-front receipt")
    original_sources = original["source_sha256"]
    sources = N.experiment_source_hashes(GAMMA1_ROOT, GAMMA1_CODE)
    keys(original_sources) == keys(sources) || error("legacy audit source inventory differs")
    front_only_sources = Set(["src/l5_neutronics/experiments_neutronics.jl", "scripts/validate_l5_gamma1.jl"])
    all(file in front_only_sources || digest == sources[file] for (file, digest) in original_sources) ||
        error("a source outside the front policy changed since the measurements")
    rows = original["independent_audits"]
    feasible = findall(row -> row["acceptance_qualified"], rows)
    original["acceptance_front_indices"] == feasible[N.benchmark_i_front(rows[feasible])] ||
        error("legacy front differs from the archived measurements")

    payload = merge(original, N.benchmark_i_acceptance(rows), Dict(
        "source_sha256" => sources,
        "front_reclassification" => Dict(
            "scheme" => "independent_topology_fronts",
            "original_file_sha256" => expected_file_sha256,
            "original_payload_sha256" => bytes2hex(sha256(N.experiment_payload_bytes(original))),
            "original_acceptance_front_indices" => original["acceptance_front_indices"],
            "measurement_source_sha256" => original_sources,
            "numerical_recompute" => false)))
    directory = dirname(abspath(output))
    mkpath(directory)
    temporary, io = mktemp(directory)
    close(io)
    try
        N.write_experiment_receipt(temporary, payload)
        replay = validate_l5_gamma1(temporary)
        isequal(replay["training"], original["training"]) && isequal(replay["independent_audits"], rows) ||
            error("saved physical measurements differ from the original audit")
        Base.Filesystem.rename(temporary, output)
        println("Benchmark I measurements unchanged. Accepted fronts: ", replay["acceptance_front_by_topology"])
    finally
        isfile(temporary) && rm(temporary)
    end
    output
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 3 || error("usage: reclassify_l5_gamma1.jl ARCHIVED_RECEIPT ARCHIVED_SHA256 OUTPUT")
    reclassify_l5_gamma1(ARGS...)
end
