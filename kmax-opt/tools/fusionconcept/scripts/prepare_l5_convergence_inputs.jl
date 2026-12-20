using FusionConceptStage01
using L5Full
root=dirname(@__DIR__)
L5Full.prepare_convergence_inputs(
    joinpath(root,"runs","l5-beta2-validation","gyrokinetic_transport_oracle_truth.toml"),
    joinpath(root,"runs","l5-beta-complete-validation","kinetic_edge_burn_oracle_truth.toml"),
    joinpath(root,"src","l5_full","data","kinetic_convergence_inputs.toml"))
println("Verified and extracted the preserved beta convergence inputs.")
