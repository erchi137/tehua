using TOML, SHA
include("semantic_spectral_alpha_registration.jl")

function main(input, output, receipt)
    samples = TOML.parsefile(input)
    reference = Dict(row["id"] => row for row in TOML.parsefile(output)["rows"] if row["order"] == 128)
    names = ("Ufast", "nfast", "ne", "Te", "Ti", "nD", "nT", "nHe", "nNe")
    maximum_relative = [0., 0.]
    outside = String[]
    computed = 0
    for row in samples["samples"]
        values = Float64[row[name] for name in names]
        values[4:5] .*= IterSpectralTrial.BOLTZMANN
        expected = reference[row["id"]]
        IterSpectralTrial.in_domain(values...) == (expected["status"] == "computed") ||
            error("trial applicability disagrees with the independent reference at " * row["id"])
        trial = try
            IterSpectralTrial.powers(values...)
        catch error
            error isa ArgumentError || rethrow()
            expected["status"] == "outside_domain" || rethrow()
            push!(outside, row["id"])
            continue
        end
        expected["status"] == "computed" || error("trial accepted out-of-domain sample " * row["id"])
        for (index, key) in enumerate(("electron_W_m3", "ion_W_m3"))
            difference = abs(trial[index] - expected[key])
            relative = difference / max(abs(expected[key]), 1e-15)
            maximum_relative[index] = max(maximum_relative[index], relative)
        end
        computed += 1
    end
    maximum(maximum_relative) <= 1e-3 || error("declared midpoint trial exceeds the preset numerical error bound")
    computed > 150 && length(outside) == 4 || error("incomplete independent spectral reference sample set")
    baseline = only(filter(row->row["id"]=="new-base",samples["samples"]))
    inside_birth_outside_spectrum = Float64[baseline[name] for name in names]
    inside_birth_outside_spectrum[4:5] .*= IterSpectralTrial.BOLTZMANN
    inside_birth_outside_spectrum[1] = .995 * IterSpectralTrial.BIRTH_J * inside_birth_outside_spectrum[2]
    !IterSpectralTrial.in_domain(inside_birth_outside_spectrum...) ||
        error("applicability accepted an unrealizable spectrum within the birth interval")
    isfile(receipt) && error("previous trial receipt exists")
    open(receipt, "w") do io
        TOML.print(io, Dict("status"=>"tested_numerical_reference",
            "sample_sha256"=>bytes2hex(sha256(read(input))), "reference_sha256"=>bytes2hex(sha256(read(output))),
            "trial_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"semantic_spectral_alpha_registration.jl")))),
            "relative_tolerance"=>1e-3, "computed_samples"=>computed,
            "max_relative_difference_electron_and_ion"=>maximum_relative, "domain_rejections"=>sort!(outside),
            "scope"=>"Separate quadrature implementations using the same Coulomb collision kernel and spectral family"))
    end
end

length(ARGS)==3 || error("expected spectral samples, independent results and output receipt")
main(ARGS...)
