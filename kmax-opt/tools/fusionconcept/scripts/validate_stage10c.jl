isdefined(@__MODULE__,:STAGE10B_CARDS) || include("validate_stage10b.jl")
using LinearAlgebra: BLAS

const STAGE10C_ORACLE_CARDS=("oracle_radial_shear_quench","oracle_sol_impurity_radiation")
const STAGE10C_HISTORICAL_GAIN=-0.8250733154125072

function stage10c_prepare(oracle_library,output)
    mkpath(output)
    with_registry_context(RegistryContext()) do
        load_model_library!(oracle_library)
        all(haskey(loaded_model_cards(),id) for id in STAGE10C_ORACLE_CARDS) ||
            throw(ArgumentError("supply the released Stage 10A library with both oracle cards"))
    end
    library=joinpath(output,"library")
    admission=with_registry_context(RegistryContext()) do
        stage10b_admit(library;base=oracle_library)
    end
    write_stage6_toml(joinpath(output,"admission.toml"),admission)
    admission["accepted_count"]==4 || throw(ArgumentError("Stage 10B mechanism admission rejected"))
    library
end

function stage10c_preflight_seeds()
    seeds=stage10c_seed_profile("heterogeneous")
    filter!(seed->!haskey(seed,"radial_dynamics"),seeds)
    reference=stage76_burn_seeds()[3]
    # Isolate periodic reset and mechanism attachment in the bounded search.
    # Strong-pulse amplitudes are tested separately in the unfiltered suite.
    seed=stage10b_pulse_host(reference)
    append!(seeds,[stage10b_pulse_host(reference;circuit=false),seed])
    for card in eligible_mechanism_modules(seed)
        card.role=="pulsed_magnetic_energy" || continue
        push!(seeds,attach_mechanism_module(seed,card.id))
    end
    seeds
end

function stage10c_read_receipts(checkpoint,summary)
    mission=TOML.parsefile(joinpath(checkpoint,"mission.toml"))
    map(summary["candidate_lineage"]) do item
        id=item["id"]
        request=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))
        row=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"assessment.toml"))
        verify_discovery_assessment(row,request,mission)
        (;config=request["concept"],row)
    end
end

function stage10c_progress_report(pairs,summary,seconds)
    rows=[p.row for p in pairs]
    defects=[s["relative_conservation_defect"] for r in rows for s in get(r,"support",[])
        if s["status"]=="computed"]
    niche_progress=Dict{String,Dict{String,Any}}()
    mechanisms=Dict{String,Int}()
    pulsed=Dict{String,Any}[]
    active_oracles=Set{String}()
    for (;config,row) in pairs
        key=get(row,"niche_key","unassembled")
        niche=get!(niche_progress,key) do
            Dict{String,Any}("trials"=>0,"computed"=>0)
        end
        niche["trials"]+=1
        complete=stage10b_closed_support(row)
        if complete
            niche["computed"]+=1
            for metric in STAGE10C_OBJECTIVES
                value=stage10c_metric(row,metric)
                finite_concept_value(value) || continue
                niche[metric]=max(get(niche,metric,-Inf),value)
            end
            union!(active_oracles,intersect(get(row,"active_model_cards",[]),STAGE10C_ORACLE_CARDS))
        end
        module_ids=sort!([m["id"] for m in get(config,"mechanism_modules",[])])
        isempty(module_ids) && continue
        if complete && row["generation"]>0
            combo=join((config["geometry"]["metric"],concept_macro_confinement(config),
                haskey(config,"radial_dynamics") ? "pulsed" : "stationary",join(module_ids,"+")),"|")
            mechanisms[combo]=get(mechanisms,combo,0)+1
        end
        haskey(config,"radial_dynamics") || continue
        support=get(row,"support",[])
        push!(pulsed,Dict{String,Any}("id"=>row["id"],"mechanisms"=>module_ids,"complete_support"=>complete,
            "planned_supports"=>length(get(row,"support_plan",[])),
            "computed_supports"=>count(s->s["status"]=="computed",support),
            "closed_cycle_supports"=>count(s->get(s,"operating_regime","")=="closed_cycle",support),
            "max_step_attempts"=>maximum((get(s,"step_attempts",0) for s in support);init=0),
            "failure_reasons"=>get(row,"hard_reasons",[])))
    end
    Dict("candidates"=>length(rows),"seconds"=>seconds,"seconds_per_candidate"=>seconds/length(rows),
        "best_burning_gains"=>summary["best_burning_gains"],
        "best_archived_burning_gains"=>summary["best_archived_burning_gains"],
        "best_burning_min_sol_target_temperature_K"=>summary["best_burning_min_sol_target_temperature_K"],
        "active_oracle_cards"=>sort!(collect(active_oracles)),
        "niches"=>niche_progress,"mechanism_combinations"=>mechanisms,"mechanism_pulses"=>pulsed,
        "max_relative_conservation_defect"=>isempty(defects) ? "unknown" : maximum(defects))
end

function stage10c_preflight_arm(output,schedule;candidate_count=150,workers=min(4,Threads.nthreads()))
    150<=candidate_count<=200 || throw(ArgumentError("preflight needs 150 to 200 candidates per arm"))
    schedule in ("adaptive","legacy") || throw(ArgumentError("expected adaptive or legacy schedule"))
    library=joinpath(output,"library")
    with_registry_context(RegistryContext()) do
        load_model_library!(library)
        length(mechanism_registry())==4 && all(haskey(loaded_model_cards(),k) for k in STAGE10C_ORACLE_CARDS) ||
            throw(ArgumentError("prepare the combined library before starting the preflight"))
        directory=mkpath(joinpath(output,schedule))
        checkpoint=joinpath(directory,"discovery")
        seeds=stage10c_preflight_seeds()
        tasks=ConceptTask(require_engineering_bounds=true,max_step_attempts=200)
        stats_file=joinpath(directory,"progress.toml")
        milestones=isfile(stats_file) ? TOML.parsefile(stats_file)["milestones"] : Dict{String,Any}[]
        seconds=isempty(milestones) ? 0.0 : Float64(last(milestones)["seconds"])
        stops=sort!(unique!([collect(25:25:candidate_count);candidate_count]))
        for stop in stops
            any(m->m["candidates"]==stop,milestones) && continue
            resume=isfile(joinpath(checkpoint,"mission.toml"))
            seconds+=@elapsed summary=with_shell_geometry_cache() do
                run_stage6_discovery(checkpoint;resume,task=tasks,seeds,budget=candidate_count,
                    generations=8,stop_after=stop,search_schedule=schedule,
                    seed_workers=workers,candidate_workers=workers,proposal_width=workers,candidate_timeout=300.0)
            end
            pairs=stage10c_read_receipts(checkpoint,summary)
            length(pairs)==stop || error("search stopped before candidate $stop")
            milestone=stage10c_progress_report(pairs,summary,seconds)
            push!(milestones,milestone)
            write_stage6_toml(stats_file,Dict("milestones"=>milestones))
            println("Stage 10C ",schedule," · ",stop," · ",milestone["best_burning_gains"],
                " · ",round(milestone["seconds_per_candidate"];digits=2)," s/candidate")
        end
        summary=TOML.parsefile(joinpath(checkpoint,"summary.toml"))
        pairs=stage10c_read_receipts(checkpoint,summary)
        frontiers=stage75_export_frontiers(checkpoint,mkpath(joinpath(directory,"frontiers")))
        full_physics=any(p->get(p.row,"full_physics_verified_net_gain",false),pairs)
        max_defect=last(milestones)["max_relative_conservation_defect"]
        complete_fraction=isempty(frontiers) ? 0.0 : count(r->r["complete_inputs"],frontiers)/length(frontiers)
        report=merge(last(milestones),Dict("search_schedule"=>schedule,"full_physics_verified_net_gain"=>full_physics,
            "complete_inputs_fraction"=>complete_fraction,"frontiers"=>length(frontiers),
            "hard_rejections"=>length(summary["hard_reject"]),
            "exploration_slots"=>count(p->get(p.row,"search_budget","")=="exploration",pairs),
            "progress_slots"=>count(p->get(p.row,"search_budget","")=="progress",pairs),
            "near_feasible_parents"=>count(p->get(p.row,"parent_pool","")=="near_feasible",pairs),
            "local_burning_steps"=>count(p->get(p.row,"local_burning_step",false),pairs),
            "coupled_moves"=>count(p->startswith(p.row["operation"],"continuous_coupled_"),pairs),
            "pattern_moves"=>count(p->p.row["operation"]=="continuous_lineage_pattern",pairs),
            "conservation_pass"=>finite_concept_value(max_defect) && max_defect<1e-6 &&
                !any(p->"conservation" in get(p.row,"hard_reasons",[]),pairs)))
        write_stage6_toml(joinpath(directory,"acceptance.toml"),report)
        report
    end
end

function stage10c_compare(output)
    load(schedule)=TOML.parsefile(joinpath(output,schedule,"acceptance.toml"))
    mission(schedule)=TOML.parsefile(joinpath(output,schedule,"discovery","mission.toml"))
    adaptive,legacy=load("adaptive"),load("legacy")
    adaptive_mission,legacy_mission=mission("adaptive"),mission("legacy")
    gain(row)=get(get(row["best_burning_gains"],"Q_eng_lower",Dict()),"value",-Inf)
    history=TOML.parsefile(joinpath(output,"adaptive","progress.toml"))["milestones"]
    advances=count(i->gain(history[i])>gain(history[i-1])+1e-5,2:length(history))
    gates=Dict("equal_candidate_budget"=>adaptive["candidates"]==legacy["candidates"],
        "identical_library_and_seed_contracts"=>all(adaptive_mission[key]==legacy_mission[key]
            for key in ("model_library_fingerprint","seeds","seed_engineering_contracts","seed","proposal_width")) &&
            adaptive_mission["require_engineering_bounds"] && legacy_mission["require_engineering_bounds"],
        "strict_conservation"=>adaptive["conservation_pass"] && legacy["conservation_pass"],
        "complete_frontier_inputs"=>adaptive["frontiers"]>0 && adaptive["complete_inputs_fraction"]==1.0 &&
            (legacy["frontiers"]==0 || legacy["complete_inputs_fraction"]==1.0),
        "oracles_and_mechanisms_used"=>length(adaptive["active_oracle_cards"])==2 &&
            !isempty(adaptive["mechanism_combinations"]),
        "pulse_cycle_closed"=>any(p->p["complete_support"] &&
            p["closed_cycle_supports"]==p["planned_supports"],adaptive["mechanism_pulses"]),
        "full_physics_flag"=>!adaptive["full_physics_verified_net_gain"] && !legacy["full_physics_verified_net_gain"],
        "multi_milestone_gain_progress"=>advances>=2,
        "plateau_or_same_library_improvement"=>gain(adaptive)>STAGE10C_HISTORICAL_GAIN ||
            gain(adaptive)>gain(legacy)+0.01)
    report=Dict("passed"=>all(values(gates)),"gates"=>gates,"adaptive"=>adaptive,"legacy"=>legacy,
        "historical_Q_eng_lower"=>STAGE10C_HISTORICAL_GAIN,"adaptive_advancing_milestones"=>advances)
    write_stage6_toml(joinpath(output,"acceptance.toml"),report)
    report
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    output=joinpath(dirname(@__DIR__),"runs","stage10c-preflight")
    BLAS.set_num_threads(1)
    if length(ARGS)==2 && first(ARGS)=="--prepare"
        stage10c_prepare(abspath(ARGS[2]),output)
    elseif length(ARGS) in (1,2) && first(ARGS) in ("adaptive","legacy")
        stage10c_preflight_arm(output,first(ARGS);candidate_count=length(ARGS)==2 ? parse(Int,ARGS[2]) : 150)
    elseif ARGS==["--compare"]
        exit(stage10c_compare(output)["passed"] ? 0 : 1)
    elseif length(ARGS)==1
        stage10c_prepare(abspath(only(ARGS)),output)
        for schedule in ("adaptive","legacy")
            stage10c_preflight_arm(output,schedule)
        end
        exit(stage10c_compare(output)["passed"] ? 0 : 1)
    else
        throw(ArgumentError("usage: validate_stage10c.jl ORACLE_LIBRARY, --prepare ORACLE_LIBRARY, adaptive|legacy [COUNT], or --compare"))
    end
end
