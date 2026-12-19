module L5Full

using LinearAlgebra,Random,SHA,TOML
using PrecompileTools: @compile_workload
import FusionConceptStage01
include(joinpath(@__DIR__,"..","l5_edge_burn","L5EdgeBurn.jl"))
const Edge=L5EdgeBurn
const GK=Edge.GK
const Receipts=Edge.Receipts
include(joinpath(@__DIR__,"..","l5_neutronics","L5Neutronics.jl"))
const Neutronics=L5Neutronics
include(joinpath(@__DIR__,"..","l5_plant_3d","L5Plant3D.jl"))
const Plant=L5Plant3D

include("convergence_hpc.jl")
include("burn_loss_spectrum.jl")
include("kinetic_operating_window.jl")
include("conservative_magnetic_field.jl")
include("shared_field_orbits.jl")
include("shared_hybrid_response.jl")
include("shared_kinetic_response.jl")
include("reactor_accounting.jl")
include("benchmark_k_neutronic_seed.jl")
include("benchmark_k_warm_mesh.jl")
include("benchmark_k_coolant_passages.jl")
include("benchmark_k_warm_cooling.jl")
include("benchmark_k_plant_inputs.jl")
include("benchmark_k_wall_mesh.jl")
include("benchmark_k_hybrid_inputs.jl")
include("benchmark_k_kinetic_inputs.jl")
include("benchmark_k_open_burn.jl")
include("benchmark_k_open_target.jl")
include("benchmark_k_closed_target.jl")
include("coupled_reactor.jl")
include("closed_burn_convergence.jl")
include("async_discovery.jl")
include("bridge_mainline.jl")
include("reference_engineering_envelope.jl")
include("mainline_design_builder.jl")
include("oracle_sampling.jl")
include("verification_queue.jl")

const MAINLINE_PRECOMPILE_INPUT = joinpath(@__DIR__,"..","..","models","baseline","inductive_engineering_seed.toml")
include_dependency(MAINLINE_PRECOMPILE_INPUT)

function precompile_mainline_assessments()
    F=FusionConceptStage01
    config=TOML.parsefile(MAINLINE_PRECOMPILE_INPUT)
    config["transport"]["radial_model"]="local_gyro_bohm"
    config["run"]["shells"]=2
    task=F.ConceptTask(duration_s=2e-4,step_s=1e-4)
    F.with_registry_context(F.RegistryContext()) do
        model=F.plasma_concept(config,task)
        F.assess_plasma_concept(model,task)
        mainline_finite_window_assessment(model,task)
    end
    nothing
end

@compile_workload begin
    precompile_mainline_assessments()
    fuel_applicability(Dict("channels"=>["dt"]))
    Neutronics.experiment_payload_sha256(Dict("schema"=>"l5_full_precompile_fixture"))
end

function l5_backend_request(operation::AbstractString,args...;kwargs...)
    operation=="verify_bundle" && return run_verification_queue(args...;kwargs...)
    operation=="sample_oracle" && return sample_l5_oracle(args...;kwargs...)
    operation=="attach_physics" && return FusionConceptStage01.apply_hifi_attachments(args...;kwargs...)
    throw(ArgumentError("unknown L5 high-fidelity backend operation $operation"))
end

function __init__()
    FusionConceptStage01.register_hifi_backend!("l5_full",l5_backend_request)
end

export refinement_evidence,gk_refinement,edge_refinement
export gk_convergence_measure,edge_convergence_measure
export prepare_convergence_inputs,read_convergence_inputs,run_kinetic_convergence
export SOLDiscretization,burn_operating_window,burn_target_surface_fluxes
export shared_reactor_field,shared_geometry_orbit_support
export reactor_alpha_particles,reactor_alpha_injection,shared_hybrid_trajectory
export shared_mhd_trajectory,shared_kinetic_transport,kinetic_burn_support
export reactor_source_volumes,burn_neutron_sources,reactor_surface_heat,evaluate_l5_full_reactor
export benchmark_k_neutronic_seed
export reactor_energy_audit
export async_discovery, full_pareto_indices, l5_full_discovery_observations
export export_l5_full_bundle, write_l5_full_oracle_manifest, validate_l5_full_oracle_manifest
export from_hifi_verification_bundle, run_verification_queue, sample_l5_oracle
export mainline_bundle_design_builder, l5_verification_fidelity_preset, synthesize_l5_reference_envelope

end
