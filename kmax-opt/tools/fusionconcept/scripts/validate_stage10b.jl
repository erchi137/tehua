using FusionConceptStage01
using TOML
using FusionConceptStage01: current_registry_context, loaded_model_cards, mechanism_registry,
    discovery_checkpoint_file, verify_discovery_assessment, concept_macro_confinement

isdefined(@__MODULE__,:stage6_summary) || include("run_stage6_discovery.jl")
isdefined(@__MODULE__,:stage75_export_frontiers) || include("export_stage75_hifi.jl")

const STAGE10B_CARDS=joinpath(dirname(@__DIR__),"models","staged","stage10b")
const STAGE10B_BASE_LIBRARY=joinpath(dirname(@__DIR__),"models","library")

function stage10b_admit(output;staged=STAGE10B_CARDS,base=STAGE10B_BASE_LIBRARY)
    cp(base,output)
    requests=map(filter(endswith(".toml"),readdir(staged;join=true))) do path
        raw=TOML.parsefile(path)
        ModelContractRequest("mechanism_module",raw["category"],String[],
            Dict{String,Any}("attempt_budget"=>1,"replenishment_route"=>"card_replaceable"))
    end
    replenish_model_library!(requests,staged,output;attempt_budget=length(requests))
end

function stage10b_binding_audit(proposal,assessment,mission)
    verify_discovery_assessment(assessment,proposal,mission)
    function rejected(request,row,contract)
        try
            verify_discovery_assessment(row,request,contract)
            false
        catch err
            err isa ArgumentError || rethrow()
            occursin("assessment binding differs",sprint(showerror,err))
        end
    end
    changed=deepcopy(proposal)
    module_rows=changed["concept"]["mechanism_modules"]
    entry=first(module_rows)
    id=entry["id"]
    card=mechanism_registry()[id]
    name=first(sort!(collect(keys(card.parameters))))
    parameter=card.parameters[name]
    get!(Dict{String,Any},entry,"parameters")[name]=nextfloat(parameter.value)
    changed_mission=merge(mission,Dict("boundary"=>mission["boundary"]*" changed"))
    changed_library=merge(mission,Dict("model_library_fingerprint"=>repeat("0",64)))
    Dict("proposal"=>rejected(changed,assessment,mission),"mission"=>rejected(proposal,assessment,changed_mission),
        "library"=>rejected(proposal,assessment,changed_library))
end

function stage10b_pulse_host(reference;circuit=true)
    config=stage9_preloaded_pulse(reference;circuit)
    dynamics=config["radial_dynamics"]
    dynamics["step_method"]="implicit_trapezoid"
    # A small excitation isolates recovery and storage reset from the
    # large-displacement liner benchmark. Preserve the reference mean load.
    force=dynamics["pulse_force_N"]
    dynamics["pulse_force_N"]=force*5e-3
    dynamics["bias_force_N"]+=(force-dynamics["pulse_force_N"])/2
    if circuit
        driver=dynamics["coaxial_circuit"]
        voltage=driver["pulse_voltage_V"]
        driver["pulse_voltage_V"]=voltage*5e-3
        driver["bias_voltage_V"]+=(voltage-driver["pulse_voltage_V"])/2
    end
    config
end

function stage10b_preflight(output;candidate_count=32)
    32<=candidate_count<=48 || throw(ArgumentError("Stage 10B preflight needs 32 to 48 candidate slots"))
    mkdir(output)
    library=joinpath(output,"library")
    admission=stage10b_admit(library)
    write_stage6_toml(joinpath(output,"admission.toml"),admission)
    admission["accepted_count"]==4 || throw(ArgumentError("mechanism admission rejected; see admission.toml"))
    checkpoint=joinpath(output,"discovery")
    widths=min(Threads.nthreads(),3)
    task=ConceptTask(require_engineering_bounds=true,max_step_attempts=200)
    seeds=stage92_seed_profile("heterogeneous")
    # Use the existing preloaded reference to exercise real circuit reset.
    # Large-displacement pulse acceptance belongs to the separate Stage 9.1 run.
    circuit_host=stage10b_pulse_host(stage76_burn_seeds()[3])
    filter!(seed->!haskey(seed,"radial_dynamics"),seeds)
    push!(seeds,circuit_host)
    load_model_library!(library)
    # An additional root checks the joint support path on real coupled equations.
    # Discovery combinations below are counted only for generated descendants.
    stacked=findfirst(seed->length(eligible_mechanism_modules(seed))>=4,seeds)
    if stacked!==nothing
        seed=seeds[stacked]
        push!(seeds,foldl((cfg,c)->attach_mechanism_module(cfg,c.id),eligible_mechanism_modules(seed);init=seed))
    end
    run_stage6_discovery(checkpoint;task,seeds,budget=candidate_count,
        generations=4,search_schedule="legacy",seed_workers=widths,candidate_workers=widths,proposal_width=widths)
    stage10b_closeout(output)
end

function stage10b_closed_support(row)
    samples=get(row,"support",[])
    !isempty(samples) && length(samples)==length(row["support_plan"]) &&
        all(s->s["status"]=="computed" && 0<=s["relative_conservation_defect"]<1e-6,samples)
end

function stage10b_closeout(output;joint_checkpoint=nothing)
    library=joinpath(output,"library")
    isempty(mechanism_registry()) && load_model_library!(library)
    admission=TOML.parsefile(joinpath(output,"admission.toml"))
    checkpoint=joinpath(output,"discovery")
    summary=TOML.parsefile(joinpath(checkpoint,"summary.toml"))
    mission=TOML.parsefile(joinpath(checkpoint,"mission.toml"))
    candidate_count=mission["budget"]
    model_library_fingerprint(loaded_model_cards())==mission["model_library_fingerprint"] ||
        throw(ArgumentError("Stage 10B closeout requires the original published card contents"))
    pairs=map(summary["candidate_lineage"]) do row
        id=row["id"]
        (TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml")),
            TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"assessment.toml")))
    end
    computed=filter(p->stage10b_closed_support(last(p)),pairs)
    modules=filter(p->!isempty(get(last(p),"mechanism_modules",[])),computed)
    combinations=Set{Tuple{String,String}}()
    for (proposal,row) in modules
        row["generation"]>0 && row["bucket"]!="hard_reject" || continue
        config=proposal["concept"]
        family=join((config["geometry"]["metric"],concept_macro_confinement(config),
            haskey(config,"radial_dynamics") ? "pulsed" : "stationary"),"|")
        union!(combinations,[(family,m["category"]) for m in row["mechanism_modules"]])
    end
    receipts=stage75_export_frontiers(checkpoint,joinpath(output,"frontiers"))
    defects=[s["relative_conservation_defect"] for (_,row) in computed for s in row["support"]]
    binding=isempty(modules) ? Dict("status"=>"no_solved_attachment") :
        stage10b_binding_audit(first(modules)...,mission)
    niches=Set(row["niche_key"] for (_,row) in computed)
    macro_niches=Set(join(split(key,'|')[1:4],'|') for key in niches)
    function audited_signed(row)
        row["sampling_mode"]=="signed_worst_corners" || return false
        requires_cycle=any(m->m["connection"]=="pulsed_magnetic_energy",get(row,"mechanism_modules",[]))
        all(s->s["operating_regime"] in (requires_cycle ? ("closed_cycle",) : ("steady","closed_cycle")),row["support"])
    end
    signed=[row for (_,row) in computed if audited_signed(row)]
    supplemental=Dict{String,Any}[]
    if joint_checkpoint!==nothing
        audit_mission=TOML.parsefile(joinpath(joint_checkpoint,"mission.toml"))
        audit_task,task=discovery_concept_task(audit_mission),discovery_concept_task(mission)
        audit_mission["model_library_fingerprint"]==mission["model_library_fingerprint"] &&
            all(name->getfield(audit_task,name)==getfield(task,name),fieldnames(ConceptTask)) ||
            throw(ArgumentError("joint support audit must use the same library and task"))
        audit_summary=TOML.parsefile(joinpath(joint_checkpoint,"summary.toml"))
        for receipt in audit_summary["candidate_lineage"]
            id=receipt["id"]
            load_row(file)=TOML.parsefile(discovery_checkpoint_file(joint_checkpoint,id,file))
            proposal,row=load_row("proposal.toml"),load_row("assessment.toml")
            verify_discovery_assessment(row,proposal,audit_mission)
            stage10b_closed_support(row) && row["sampling_mode"]=="signed_worst_corners" &&
                all(s->s["operating_regime"]=="closed_cycle",row["support"]) ||
                throw(ArgumentError("joint support audit needs all signed trajectories and measured cycle reset"))
            push!(signed,row)
            append!(defects,[s["relative_conservation_defect"] for s in row["support"]])
            push!(supplemental,Dict("id"=>id,"support_count"=>length(row["support"]),
                "maximum_relative_conservation_defect"=>maximum(s["relative_conservation_defect"] for s in row["support"]),
                "closed_cycle"=>true,"assessment_binding"=>row["assessment_binding"]))
        end
    end
    function controlled(row)
        factors=Set(k for item in row["support_plan"] for k in keys(item["error_sample"]))
        k=length(factors)
        mode=row["sampling_mode"]
        n=length(row["support_plan"])
        mode=="full_corners" ? n==(k==0 ? 3 : 3+2*2^k) : 3+2k<=n<=3+2k+4
    end
    gates=Dict(
        "four_cards_mounted"=>length(mechanism_registry())==4,
        "candidate_budget"=>32<=length(pairs)<=candidate_count,
        "cross_principle_combinations"=>length(combinations)>=4 && length(Set(first.(combinations)))>=2,
        "support_budget"=>!isempty(signed) && all(controlled,signed) && all(p->controlled(last(p)),computed),
        "bounded_niches"=>0<length(macro_niches)<=24 && 0<length(niches)<=45,
        "closed_conservation"=>!isempty(defects) && all(d->isfinite(d) && 0<=d<1e-6,defects) &&
            !any(p->"conservation" in get(last(p),"hard_reasons",[]),pairs),
        "portable_frontier_inputs"=>!isempty(receipts) && all(r->r["complete_inputs"],receipts),
        "assessment_binding"=>!isempty(modules) && all(==(true),values(binding)),
        "full_physics_flag"=>all(p->get(last(p),"full_physics_verified_net_gain",false)===false,pairs))
    report=Dict{String,Any}("status"=>all(values(gates)) ? "passed" : "failed","gates"=>gates,
        "candidates"=>length(pairs),"computed"=>length(computed),"computed_mechanism_candidates"=>length(modules),
        "unavailable"=>[Dict("id"=>row["id"],"operation"=>row["operation"],
            "hard_reasons"=>get(row,"hard_reasons",[])) for (_,row) in setdiff(pairs,computed)],
        "niches"=>length(niches),"macro_niches"=>length(macro_niches),
        "signed_support_sizes"=>sort!(unique(length(row["support_plan"]) for row in signed)),
        "targeted_joint_support_audits"=>supplemental,
        "combinations"=>[collect(pair) for pair in sort!(collect(combinations))],
        "max_relative_conservation_defect"=>isempty(defects) ? "unknown" : maximum(defects),
        "frontiers"=>receipts,"complete_inputs_fraction"=>isempty(receipts) ? 0.0 : count(r->r["complete_inputs"],receipts)/length(receipts),
        "binding"=>binding,"admission"=>admission,"full_physics_verified_net_gain"=>false)
    write_stage6_toml(joinpath(output,"preflight.toml"),report)
    println("Stage 10B ",report["status"]," · ",report["computed"],"/",report["candidates"]," computed · ",joinpath(output,"preflight.toml"))
    report
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    closeout=!isempty(ARGS) && first(ARGS)=="--closeout"
    (closeout ? 2<=length(ARGS)<=3 : length(ARGS)<=1) ||
        throw(ArgumentError("usage: validate_stage10b.jl [NEW_OUTPUT] or --closeout OUTPUT [JOINT_CHECKPOINT]"))
    output=closeout ? abspath(ARGS[2]) : isempty(ARGS) ?
        joinpath(dirname(@__DIR__),"runs","stage10b-preflight") : abspath(only(ARGS))
    started=time_ns()
    report=with_registry_context(RegistryContext()) do
        closeout ? stage10b_closeout(output;joint_checkpoint=length(ARGS)==3 ? abspath(ARGS[3]) : nothing) :
            stage10b_preflight(output)
    end
    println("Elapsed seconds ",(time_ns()-started)/1e9)
    exit(report["status"]=="passed" ? 0 : 1)
end
