module L5Full

using LinearAlgebra,Random,SHA,SparseArrays,TOML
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

include("regression_contract.jl")
include("convergence_hpc.jl")
include("burn_loss_spectrum.jl")
include("atomic_drive_inventory.jl")
include("shell_burn_exchange.jl")
include("kinetic_operating_window.jl")
include("conservative_magnetic_field.jl")
include("shared_field_orbits.jl")
include("shared_hybrid_response.jl")
include("hybrid_perturbation.jl")
include("hybrid_phase_history.jl")
include("closed_radial_exchange.jl")
include("closed_surface_transport.jl")
include("closed_surface_replay.jl")
include("shared_kinetic_response.jl")
include("service_phase_history.jl")
include("service_reset_diagnostics.jl")
include("thermal_phase_history.jl")
include("reactor_accounting.jl")
include("preheat_replay_audit.jl")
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
        solved=mainline_finite_window_assessment(model,task)
        if solved.assessment!==nothing
            # Cache the actual TOML dispatch types used by the bundle reader.
            # No plant solve, file export or review is performed during loading.
            bundle=F.export_hifi_verification_bundle(model.config,solved.assessment)
            design=from_hifi_verification_bundle(TOML.parse(sprint(TOML.print,bundle));fidelity=2)
            precompile(Core.kwcall,(typeof((;fidelity=2)),typeof(mainline_bundle_design_builder),typeof(design)))
            precompile(orbit_screen_input_digest,(typeof(design),Int))
            precompile(Core.kwcall,(typeof((;orbit_steps=64)),typeof(screening_orbits),typeof(design)))
            precompile(l5_attachment_record,(typeof(design),String,String,Dict{String,Any},Dict{String,String}))
            precompile(F.prepare_hifi_attachment,(Dict{String,Any},String))
            precompile(F.write_model_toml,(String,Dict{String,Any}))
            precompile(Neutronics.load_processed_library,())
            precompile(Plant.elastic_cholesky,(SparseMatrixCSC{Float64,Int},))
        end
    end
    nothing
end

# A single cell supplies the same sparse and grid types as the coupled plant.
# Assemble only. No transport histories, thermal solve or wall solve are run.
function precompile_reactor_kernels()
    P=Plant
    grid=P.thermal_grid([0.,1.],[0.,1.],[0.,1.])
    system=P.assemble_thermal(grid,[1.];heat_W=[0.],boundaries=[(1,1.,300.)],
        flows=Tuple[],inlets=Tuple[],outlets=Tuple[])
    precompile(Core.kwcall,(typeof((;reduce_fill=false)),typeof(P.solve_thermal),typeof(system)))
    precompile(P.thermal_power_terms,(typeof(system),Vector{Float64},Float64))
    precompile(Core.kwcall,(typeof((;budget_bytes=0,equilibrate=true)),
        typeof(P.elastic_cholesky),SparseMatrixCSC{Float64,Int}))
    solid=P.solid_thermal_mesh(grid,[true])
    audit=P.thermal_energy_audit(0.,0.,0.)
    V=Vector{Float64}
    Thermal=NamedTuple{(:temperature_K,:relative_temperature_K,:outlet_enthalpy_rise_W,
        :boundary_heat_loss_W,:external_heat_W,:face_conduction_W,:balance,:balance_refinements,
        :relative_linear_residual,:system,:factor),Tuple{V,V,Float64,Float64,Float64,V,typeof(audit),
        Int,Float64,typeof(system),SparseArrays.UMFPACK.UmfpackLU{Float64,Int}}}
    wall=(;retain_stress_points=true,checkpoint=ReactorCheckpoint(identity),
        reference_temperature_K=300.,dirichlet=Dict{Int,Float64}(),direct_factor_budget_bytes=0,
        equilibrate_direct=true,pressure_faces=Tuple[],pressure_directions=Float64[])
    precompile(Core.kwcall,(typeof(wall),typeof(P.evaluate_wall_fea),typeof(solid),Thermal,Vector{P.ElasticMaterial}))

    N=Neutronics
    box=N.box_solid((0.,0.,0.),(1.,1.,1.))
    world=N.box_solid((-1.,-1.,-1.),(2.,2.,2.))
    geometry=N.TransportGeometry3([box,world],[N.MaterialRegion3("wall","steel",1,Int[])])
    voxels=reactor_heat_voxels((;geometry,winding_regions=Int[],region_roles=[:wall]),grid)
    options=(;parameters=String[],threaded=true,histories=1,batch_size=1,receiver_count=1,
        primary_receiver=reactor_primary_region,seed=1,voxel_index=voxels.voxel_index,retain_events=true,
        regional_covariance=:energy_conditioning,spatial_covariance=true,check_deadline=ReactorCheckpoint(identity))
    inputs=(N.TransportGeometry3,Dict{String,N.TransportMaterial},N.VolumeNeutronSource)
    precompile(Core.kwcall,(typeof(options),typeof(N.run_neutron_photon_transport),inputs...))
    history=NamedTuple{(:parameters,:primary_receiver,:receiver_count,:winding_nextflight_regions,
        :nextflight_rng,:workspace,:voxel_index,:retain_events),Tuple{Vector{String},typeof(reactor_primary_region),
        Int,Vector{Int},Nothing,N.MCThreadWorkspace,typeof(voxels.voxel_index),Bool}}
    precompile(Core.kwcall,(history,typeof(N.transport_history),inputs...,MersenneTwister))
    nothing
end

# Assemble the installed open-field design through the same TOML boundary
# as the queue. Trace the two-shell fixture through the dynamic dispatch
# between kinetic transport and the short burn. The production queue, plant,
# neutron histories and customer inputs are never executed by this workload.
function precompile_installed_review()
    F=FusionConceptStage01
    config=F.mutate_concept_topology(TOML.parsefile(MAINLINE_PRECOMPILE_INPUT),:open_mirror)
    config=F.mutate_concept_coils(config;mode=1,helical_pitch_fraction=0.,
        clearance_fraction=1.6,wire_radius_m=.13)
    config["run"]["shells"]=2
    config=propose_axial_engineering(config;qualification_duration_s=2e-6)
    task=F.ConceptTask(duration_s=2e-6,step_s=1e-6)
    F.with_registry_context(F.RegistryContext()) do
        model=F.plasma_concept(config,task)
        solved=mainline_finite_window_assessment(model,task)
        bundle=F.export_hifi_verification_bundle(model.config,solved.assessment)
        design=from_hifi_verification_bundle(TOML.parse(sprint(TOML.print,bundle));fidelity=2)
        coupled=mainline_bundle_design_builder(design;fidelity=2)
        tracked=record_kinetic_rejection(coupled,Dict{String,Any}(),"candidate")
        # Static precompile alone stops at the runtime-selected parallel
        # boundary and burn input types. Use the package fixture only and
        # retain no states, evidence, timing data or candidate identifiers.
        fuel=fuel_applicability(get(coupled,:fuel,get(model.config,"dt_fuel",nothing)))
        if fuel.applicable
            try
                reactor_coupled_burn(tracked,(;),fuel.fuel;
                    trace_end_apertures=get(coupled.plant,:dec_stages,nothing)!==nothing,
                    progress=(stage,seconds)->nothing,measured=(work,stage)->work(),
                    finite_beta_feedback=false,max_beta_iters=1,beta_damping=0.5,beta_rtol=1e-2)
            catch err
                # A physical refusal is also a valid dispatch path to cache.
                err isa DomainError || rethrow()
                @debug "Open compilation fixture left its physical domain" exception=err
            end
        end
        options=(;fidelity=(;),refinement_reference=nothing)
        precompile(Core.kwcall,(typeof(options),typeof(run_tracked_reactor),
            typeof(tracked),Dict{String,Any},String,ReactorCheckpoint))
    end
    nothing
end

# Do not lower a force-compiled assessment workload in an explicitly
# uncached process. Cached builds still compile the same production paths.
@static if Base.JLOptions().use_compiled_modules != 0
    @compile_workload begin
        precompile_mainline_assessments()
        precompile_installed_review()
        precompile_reactor_kernels()
        fuel_applicability(Dict("channels"=>["dt"]))
        Neutronics.experiment_payload_sha256(Dict("schema"=>"l5_full_precompile_fixture"))
        # Cache the dispatch shapes used by verify_stage75_queue. No queue,
        # synthetic receipt or filesystem input is consumed by precompile.
        for tier in (1,2)
            # Keyword order and types are part of Julia's dispatch cache.
            # Match the preheat-aware production queue, including its empty
            # pin callback. No slot or timed work is run by this request.
            options=(;preheat_anchors=Dict(),publish_preheat_pins=nothing,
                stage_budgets_s=Any[],budget_s=1.,max_candidates=1,
                max_computed=tier==1 ? nothing : 1,requests_path="",deadline=1.,
                resume_key="",exported_ids=Set{String}())
            if tier==2
                timing=(;path="",log=Dict{String,Any}(),budget_s=1.)
                options=merge(options,(;candidate_timing=timing))
            end
            precompile(Core.kwcall,(typeof(options),typeof(run_verification_queue_at_tier),
                Val{tier},String,String,String))
            kw=typeof((;fidelity=tier,options...))
            precompile(Core.kwcall,(kw,typeof(run_verification_queue),String,String,String))

        end
    end
end

function l5_backend_request(operation::AbstractString,args...;kwargs...)
    operation=="propose_axial_engineering" && return propose_axial_engineering(args...;kwargs...)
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
