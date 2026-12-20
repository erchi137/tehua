include("run_stage75_campaign.jl")
include("validate_stage75a_grid.jl")
using FusionConceptStage01: concept_parallel_bulk, finite_concept_value, concept_candidate_engineering_screens
function validate_stage75(campaign,grid_proposal,library,output)
    ispath(output) && throw(ArgumentError("choose a new Stage 7.5 validation output"))
    campaign_summary=TOML.parsefile(joinpath(campaign,"summary.toml"))
    segments=campaign_summary["segments"]
    campaign_summary["status"]=="complete" && !isempty(segments) ||
        throw(ArgumentError("validation needs a completed Stage 7.5 campaign"))
    checkpoint=discovery_checkpoint_path(campaign,last(segments)["checkpoint"])
    stage=stage7_checkpoint(checkpoint)
    load_model_library!(library)
    loaded_model_cards()==stage.models || throw(ArgumentError("validation uses a different model library"))
    task=discovery_concept_task(stage.mission)
    design=TOML.parsefile(grid_proposal)["concept"]
    mkpath(output)
    grid=stage75_grid_run(design,task)
    write_stage6_toml(joinpath(output,"grid.toml"),grid)
    outputs=stage75_export_frontiers(checkpoint,joinpath(output,"hifi"))
    expected=("troyon_beta_n","greenwald_density","kruskal_shafranov_q95","ballooning_s_alpha",
        "vertical_elongation_stability","field_ripple_island_screen","divertor_detachment_temperature",
        "neutron_wall_load","tritium_breeding_ratio","magnet_nuclear_heating","coil_fast_neutron_fluence",
        "sudo_density_limit","mercier_local_interchange",
        "magnet_critical_surface","magnet_structural_stress","magnet_quench_protection")
    activation=Dict(id=>count(row->haskey(get(row,"constraints",Dict()),id),stage.records) for id in expected)
    intercepts=Dict(id=>count(row->get(get(get(row,"constraints",Dict()),id,Dict()),"status","")=="not_met",
        stage.records) for id in expected)
    complete_review=!isempty(outputs) && all(row->row["complete_inputs"],outputs)
    successful=filter(row->row["bucket"]!="hard_reject",stage.records)
    topology(g,t)=g["metric"]=="toroidal" ? (get(g,"plasma_current_A",0)>0 ? "inductive_torus" : "vacuum_torus") :
        concept_parallel_bulk(g,t)=="gas_dynamic" ? "open_mirror" : get(g,"reversed_topology",false) ? "reversed_open" : "closed_open"
    counts=Dict{String,Any}()
    bypasses=String[]
    toroidal_bindings=Dict{String,Any}[]
    for row in stage.records
        id=row["id"]
        proposal=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))["concept"]
        g=proposal["geometry"]
        kind=topology(g,proposal["transport"])
        group=get!(counts,kind,Dict("solved"=>0,"hard_reject"=>0,
            "activation"=>Dict{String,Int}(),"not_met"=>Dict{String,Int}()))
        if row["bucket"]=="hard_reject"
            group["hard_reject"]+=1
            continue
        end
        group["solved"]+=1
        screens=concept_candidate_engineering_screens(proposal)
        supports=row["support_constraints"]
        for screen in screens
            if isempty(supports) || !all(c->finite_concept_value(get(get(c,screen,Dict()),"worst_value",nothing)),supports)
                push!(bypasses,id*"/"*screen)
            end
        end
        for (screen,detail) in row["constraints"]
            group["activation"][screen]=get(group["activation"],screen,0)+1
            if detail["status"]=="not_met"
                group["not_met"][screen]=get(group["not_met"],screen,0)+1
            end
        end
        if g["metric"]=="toroidal" && haskey(g,"curve_coils")
            bound=stage75_joint_corners_verified(row,task.radial_support)
            push!(toroidal_bindings,Dict("id"=>id,"generation"=>row["generation"],"bound"=>bound))
        end
    end
    roots=("inductive_torus","vacuum_torus","open_mirror","reversed_open")
    all_roots=all(kind->get(get(counts,kind,Dict()),"solved",0)>0,roots)
    three_d_bound=all(r->r["bound"],toroidal_bindings) && count(r->r["generation"]>0,toroidal_bindings)>=2
    grid_pass=all(key->get(get(grid["metrics"],key,Dict()),"relative_to_16",Inf)<0.08,("Q_sci_lower","Q_eng_lower"))
    conservation=[step["relative_conservation_defect"] for r in successful for step in get(r,"support",[])
        if step["status"]=="computed"]
    contract=TOML.parsefile(joinpath(campaign,"campaign.toml"))
    baseline=stage7_checkpoint(discovery_checkpoint_path(campaign,contract["source"]))
    before=length(baseline.ids)
    added=length(stage.ids)-before
    admission_rounds=filter(row->row["accepted_cards"]>0 && row["reevaluated_count"]>0,segments)
    added_after_admission=isempty(admission_rounds) ? 0 : length(stage.ids)-last(admission_rounds)["candidates"]
    hard_pass=task.require_engineering_bounds && 48<=length(stage.ids)<=60 && all_roots &&
        isempty(bypasses) && three_d_bound && grid_pass && !isempty(conservation) && maximum(conservation)<1e-6 &&
        length(admission_rounds)>=1 && added_after_admission>0 && complete_review &&
        all(row->!get(row,"full_physics_verified_net_gain",false),stage.records)
    report=Dict("passed"=>hard_pass,"constraint_activation"=>activation,"constraint_intercepts"=>intercepts,
        "frontier_A_before"=>baseline.summary["frontier_A"],"frontier_A_after"=>stage.summary["frontier_A"],
        "frontier_B_before"=>baseline.summary["frontier_B"],"frontier_B_after"=>stage.summary["frontier_B"],
        "max_relative_conservation_defect"=>isempty(conservation) ? "unavailable" : maximum(conservation),
        "added_candidates"=>added,"admission_rounds"=>length(admission_rounds),
        "added_after_last_admission"=>added_after_admission,"hifi_exports"=>outputs,
        "engineering_bypasses"=>bypasses,"topologies"=>counts,"toroidal_3d_bindings"=>toroidal_bindings,
        "frontier_complete_inputs"=>count(r->r["complete_inputs"],outputs),
        "frontier_export_count"=>length(outputs),
        "grid_passed"=>grid_pass,"eligible_candidates"=>length(successful),
        "best_burning_gains"=>stage.summary["best_burning_gains"],
        "best_archived_burning_gains"=>stage.summary["best_archived_burning_gains"],
        "model_scope_net_gain_count"=>stage.summary["model_scope_net_gain_count"],
        "full_physics_verified_net_gain"=>false)
    write_stage6_toml(joinpath(output,"acceptance.toml"),report)
    println("Stage 7.6 preview ",hard_pass ? "PASS" : "INCOMPLETE"," · ",joinpath(output,"acceptance.toml"))
    hard_pass ? 0 : 1
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==4 || throw(ArgumentError("usage: validate_stage75.jl CAMPAIGN GRID_PROPOSAL LIBRARY OUTPUT"))
    exit(validate_stage75(ARGS...))
end
