using SHA,TOML,LinearAlgebra
include(joinpath(@__DIR__,"run_l5_full.jl"))
include(joinpath(FULL_ROOT,"src","l5_full","benchmark_k_production_designs.jl"))

const DIRECTED_K_CASES=Dict("closed2"=>2,"open1"=>1,"open7"=>7)
const DIRECTED_K_SCHEMA="l5_benchmark_k_directed_physical_validation_v1"
const DIRECTED_LIMITERS=(
    (;minor_radius_bounds_m=(.48,.75),half_height_m=.24),
    (;minor_radius_bounds_m=(.48,.745),half_height_m=.23),
    (;minor_radius_bounds_m=(.48,.74),half_height_m=.22),
    (;minor_radius_bounds_m=(.48,.73),half_height_m=.21),
    (;minor_radius_bounds_m=(.48,.73),half_height_m=.202)
)

function directed_design(label,screen,anchor,receipt)
    screen["id"]==DIRECTED_K_CASES[label] && screen["fidelity"]==1 ||
        error("expected the declared signed screening case")
    L=L5Full
    choices=Any[]
    function prepare(built,library,open;kwargs...)
        if open
            return k_prepare_hardware(built,library,open;kwargs...,expansion_mounts=true)
        end
        for geometry in DIRECTED_LIMITERS
            try
                # Check clearance before building passages and expensive dependent meshes.
                half_thickness_m=kwargs[:backing_m]/2+kwargs[:armor_m]
                L.benchmark_k_sector_limiter_bays(built;geometry.minor_radius_bounds_m,geometry.half_height_m,
                    launch_minor_radius_m=.55,plane_offset_m=.26,half_thickness_m,armor_m=kwargs[:armor_m])
            catch err
                err isa DomainError || rethrow()
                push!(choices,(;geometry,status="geometry_rejected",reason=sprint(showerror,err)))
                continue
            end
            push!(choices,(;geometry,status="geometry_admitted"))
            return k_prepare_hardware(built,library,false;kwargs...,closed_limiter=geometry)
        end
        throw(DomainError(choices,"none of the predeclared enlarged limiter geometries passed physical clearance"))
    end
    refrigerator=get(ENV,"L5_BENCHMARK_K_REFRIGERATOR","legacy_295")
    key="L5_BENCHMARK_K_REFRIGERATOR"
    get(get(screen,"inputs_sha256",Dict()),key,bytes2hex(sha256("legacy_295")))==bytes2hex(sha256(refrigerator)) &&
        get(anchor,"refrigerator",refrigerator)==refrigerator || error("directed K refrigerator differs from screening inputs")
    receipt["refrigerator"]=refrigerator
    refinement=get(anchor,"axial_vessel_endpoint_refinement_m",nothing)
    cap_radii=Tuple(get(anchor,"axial_vessel_cap_radii_m",Float64[]))
    declarations=Base.invokelatest(k_production_declarations,ENV["L5_BENCHMARK_K_SEEDS"],ENV["L5_BENCHMARK_K_WINDINGS"];
        prepare_hardware=prepare,refrigerator,
        open_vessel_search=true,axial_source_cooling=get(anchor,"axial_source_cooling",false),
        open_vessel_maximum_length_m=get(anchor,"open_vessel_maximum_length_m",.65),
        axial_vessel_endpoint_refinement_m=refinement isa AbstractString ? (isempty(refinement) ? nothing : parse(Float64,refinement)) : refinement,
        axial_vessel_cap_radii_m=cap_radii)
    seed=only(s for s in declarations.seeds if s.family==screen["family"])
    coordinates=Float64.(screen["coordinates"])
    closed=label=="closed2"
    closed==(seed.family=="toroidal") || error("the declared case topology differs")
    if closed
        for (name,value) in ((:channels,12.),(:backing_m,.0025),(:roof_m,.00025))
            index=findfirst(==(name),seed.coordinate_names)
            coordinates[index]=value
        end
    end
    all(seed.lower .<= coordinates .<= seed.upper) || error("a directed coordinate left the declared physical bounds")
    receipt["proposal_coordinates"]=Dict(string(k)=>v for (k,v) in zip(seed.coordinate_names,coordinates))
    receipt["geometry_admission"]=choices
    design=Base.invokelatest(seed.design,coordinates)
    if closed
        old_target=screen["toroidal_limiter_geometry"]
        design.assembly.closed_target.area_m2>old_target["area_m2"] ||
            error("qualified clearance did not enlarge the physical limiter area")
        receipt["original_limiter_area_m2"]=old_target["area_m2"]
        receipt["directed_limiter_area_m2"]=design.assembly.closed_target.area_m2
        receipt["target_passages"]=count(p->p.primary_loop=="target",design.plant.warm_layout.layout.passages)
    else
        design.assembly.geometry_sha256==screen["geometry_sha256"] ||
            error("the expansion-mount trial changed the previous physical transport geometry")
        receipt["mounts"]="three cold bearing facets; normal-only target seating with a transverse datum and guide"
    end
    old=first(declarations.fidelities);review=last(declarations.fidelities)
    screen_plant=merge(old.plant,(;maximum_cell_m=anchor["warm_mesh"]["used_maximum_cell_m"],
        review.plant.target_endcap_cells,review.plant.target_rib_cells,
        closed_wall_direct_factor_budget_bytes=48*1024^3))
    review_plant=merge(review.plant,(;closed_wall_direct_factor_budget_bytes=64*1024^3))
    design,merge(old,(;plant=screen_plant)),merge(review,(;plant=review_plant))
end

function directed_gates(phase,result)
    L=L5Full
    measurements=L.l5_full_discovery_observations(result)
    plant=result.plant
    steel=filter(c->c.name=="steel",plant.temperature_windows)
    wall=plant.wall
    flows=result.burn
    domain=L.full_floor_evidence(result)
    magnet=get(measurements.observations,"worst_magnet_margin",NaN)
    face_residual=get(wall,:free_equilibrium_relative_defect,nothing)
    if face_residual===nothing
        face_residual=max(wall.solution.relative_equilibrium_residual,wall.stress_equilibrium_relative_defect)
    end
    checks=Dict(
        "steel"=>!isempty(steel) && all(c->623.15<c.minimum_K<=c.maximum_K<823.15,steel),
        "wall_yield"=>isfinite(wall.worst_yield_margin) && wall.worst_yield_margin>0,
        "wall_equilibrium"=>all(x->0<=x<1e-12,(wall.net_force_relative_defect,face_residual)),
        "TBR_sampling_lower"=>isfinite(result.TBR_sampling_lower) && result.TBR_sampling_lower>=1.05,
        "target_heat_flux"=>0<=flows.target_heat_flux_W_m2<=15e6,
        "magnets"=>isfinite(magnet) && magnet>0,
        "five_domain_audits"=>result.five_domain_balances_passed,
        "no_floor_injection"=>Set(keys(domain))==Set(L.L5_FULL_FLOOR_STAGES) && all(iszero,values(domain)))
    quality=Dict("minimum_neutron_histories"=>get(get(phase,"neutron_photon_transport",NamedTuple()),:minimum_histories,0),
        "physical_topology"=>result.physical_topology,"geometry_sha256"=>result.assembly.geometry_sha256,
        "measurements"=>measurements.observations,"engineering_limits"=>Dict(
            "temperature_windows"=>L.Receipts.portable_mhd(plant.temperature_windows),
            "wall_net_force_relative_defect"=>wall.net_force_relative_defect,
            "wall_free_equilibrium_relative_defect"=>face_residual),
        "warm_plant_discretization"=>L.Receipts.portable_mhd(get(result,:spatial_discretization,NamedTuple())),
        "all_pillars_closed"=>measurements.all_pillars_closed,"five_domain_balances_passed"=>result.five_domain_balances_passed,
        "known_domain_relative_defects"=>measurements.balances,"numerical_floor_injection_by_stage_J"=>domain,
        "numerical_floor_injection_J"=>sum(values(domain)))
    bundle=result.mainline_hifi
    bundle===nothing || (quality["mainline_hifi"]=bundle.bundle)
    record=Dict("screening_checks"=>checks,"engineering_pass"=>L.benchmark_k_engineering_pass(quality),
        "target_heat_flux_W_m2"=>flows.target_heat_flux_W_m2,"TBR_sampling_lower"=>result.TBR_sampling_lower,
        "wall_yield_margin"=>wall.worst_yield_margin,"steel_windows"=>L.Receipts.portable_mhd(steel),
        "wall_free_equilibrium_relative_defect"=>face_residual,
        "wall_net_force_relative_defect"=>wall.net_force_relative_defect,"quality"=>quality)
    record,all(values(checks))
end

function directed_k_trial(label,candidate_path,anchor_path,output)
    require_full_lsf()
    BLAS.set_num_threads(1)
    N=L5Full.Neutronics
    staged=TOML.parsefile(joinpath(FULL_ROOT,"stage_manifest.toml"))
    screen=N.read_experiment_receipt(candidate_path,K_SCHEMA*"_candidate")
    anchor_env=TOML.parsefile(anchor_path)
    anchor=anchor_env["payload"]
    N.experiment_payload_sha256(anchor)==anchor_env["sha256"] || error("vessel anchor signature differs")
    manifest_path=joinpath(FULL_ROOT,"models","oracles","l5_full","l5_full_oracle_manifest.toml")
    manifest=validate_l5_full_oracle_manifest(manifest_path)
    root_output=Dict{String,Any}("schema"=>DIRECTED_K_SCHEMA,"label"=>label,"status"=>"running",
        "physical_topology"=>screen["family"],"anchor_candidate_id"=>screen["id"],
        "round"=>1,"additional_proposals"=>0,
        "source_tree"=>staged["source_tree"],"source_sha256"=>staged["source_sha256"],"job_id"=>full_job_id(),
        "screen_candidate_sha256"=>bytes2hex(open(sha256,candidate_path)),"open_vessel_anchor_sha256"=>anchor_env["sha256"],
        "whole_closed_toroidal_burn_validated"=>false,"full_physics_verified_net_gain"=>false,
        "l5_full_all_physics_pillars_closed"=>false)
    start=time_ns()
    write_benchmark_k_receipt(output,root_output)
    try
        design,screen_fidelity,review_fidelity=directed_design(label,screen,anchor,root_output)
        config=L5Full.benchmark_k_mainline_shell_config(design,"directed-k-$(label)")
        verification=(;config,oracle_manifest_path=manifest_path,oracle_manifest=manifest,bind_burn_window=true)
        design=merge(design,(;mainline_verification=L5Full.benchmark_k_request(design,verification),finite_beta_feedback=true))
        for (tier,fidelity) in (("screen",screen_fidelity),("review",review_fidelity))
            phases=Dict{String,Any}()
            tier_record=Dict{String,Any}("phase_evidence"=>phases,"stage_elapsed_s"=>Dict{String,Float64}())
            root_output[tier]=tier_record
            function case_evidence(stage,value)
                phases[stage]=value
                write_benchmark_k_receipt(output,root_output)
            end
            function progress(stage,seconds)
                tier_record["stage_elapsed_s"][stage]=seconds
                println("directed_k case=",label," tier=",tier," stage=",stage," wall_s=",round(seconds;digits=2))
                flush(stdout)
            end
            scoped=merge(design,(;case_evidence))
            reference=get(root_output,"screen_refinement_reference",nothing)
            result=reference===nothing ? evaluate_l5_full_reactor(scoped;fidelity,progress) :
                evaluate_l5_full_reactor(scoped;fidelity,progress,refinement_reference=reference)
            record,eligible=directed_gates(phases,result)
            merge!(tier_record,record)
            if tier=="screen"
                root_output["screen_refinement_reference"]=result.refinement_observations
                if !eligible
                    root_output["status"]="screening_gates_failed"
                    break
                end
            else
                root_output["status"]=record["engineering_pass"] ? "engineering_review_passed" : "engineering_review_failed"
                if result.mainline_hifi!==nothing
                    bundle=result.mainline_hifi.bundle
                    for key in ("task","model_scope_net_gain","capabilities","hifi_review")
                        root_output[key]=bundle[key]
                    end
                    root_output["l5_full_all_physics_pillars_closed"]=bundle["l5_full_all_physics_pillars_closed"]
                end
            end
        end
    catch err
        err isa InterruptException && rethrow()
        root_output["status"]="evaluation_failed"
        root_output["error"]=replace(sprint(showerror,err),FULL_ROOT=>"{source}")
        showerror(stderr,err,catch_backtrace());println(stderr)
    end
    root_output["full_physics_verified_net_gain"]=FusionConceptStage01.compute_expected_manifest_net_gain(root_output)
    root_output["elapsed_s"]=(time_ns()-start)*1e-9
    write_benchmark_k_receipt(output,root_output)
    println("directed_k case=",label," status=",root_output["status"]," elapsed_s=",root_output["elapsed_s"])
    root_output
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==4 && haskey(DIRECTED_K_CASES,first(ARGS)) ||
        error("usage: validate_l5_benchmark_k_directed.jl CASE SIGNED_CANDIDATE SIGNED_OPEN_ANCHOR OUTPUT")
    FULL_REQUIRE_LSF[]=true
    result=directed_k_trial(ARGS...)
    result["status"]=="engineering_review_passed" || exit(1)
end

