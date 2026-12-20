include("semantic_spectral_alpha_registration.jl")
using TOML

length(ARGS) >= 3 || error("provide the trial key and ordinary semantic solve arguments")
const TRIAL_KEY = popfirst!(ARGS)
const INPUT_INDEX = findfirst(==("--semantic-input"), ARGS)
INPUT_INDEX !== nothing && INPUT_INDEX < length(ARGS) || error("missing --semantic-input")
IterSpectralTrial.register!(TOML.parsefile(ARGS[INPUT_INDEX+1]); publication_key=TRIAL_KEY) ||
    error("trial input lacks the coupled alpha deposition categories")
include(joinpath(@__DIR__, "run.jl"))
main(ARGS)
