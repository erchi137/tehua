using FusionConceptStage01
using TOML
import SHA

l5_macro_family(row)=join(first(split(get(row,"niche_key","unknown"),'|'),2),'|')

function l5_hardware_trial(row)
    get(row,"declared_l5_hardware",false)===true && get(row,"bucket","")!="hard_reject" &&
        isempty(get(row,"hard_reasons",String[]))
end

# Eligibility for an independent finite-window measurement is separate
# from eligibility for a sustained gain claim. Keep the original rejection.
function l5_transient_subject(row)
    get(row,"declared_l5_hardware",false)===true && get(row,"bucket","")=="hard_reject" &&
        get(row,"hard_reasons",[])==["non_steady_transient"]
end

function l5_transient_measurement(row,cfg)
    F=FusionConceptStage01
    cfg isa AbstractDict && l5_transient_subject(row) && F.finite_drive_window(cfg) || return false
    windows=get(get(cfg,"l5_verification",Dict()),"burn_windows",Dict())
    screen=get(windows,"screening_duration_s",nothing)
    duration=get(windows,"qualification_duration_s",nothing)
    all(F.card_number,(screen,duration)) && 0<screen<duration &&
        duration==get(get(cfg,"run",Dict()),"duration_s",nothing) || return false
    evidence=get(row,"effective_evidence",Dict())
    get(evidence,"input",nothing)==F.discovery_contract_digest(cfg) &&
        get(evidence,"duration_s",nothing)==duration &&
        get(evidence,"active_dependencies_known",false)===true &&
        F.concept_dependency_support_complete(row) &&
        get(row,"support_binding",nothing)==F.concept_support_binding(row) || return false
    all(row["support"]) do s
        defect=get(s,"relative_conservation_defect",nothing)
        electric=get(get(s,"metered",Dict()),"finite_electric",Dict())
        get(s,"cold_status","") in ("declared_drive_initial_state","declared_reaction_inventory") &&
            get(s,"operating_regime","")=="non_steady_transient" &&
            F.card_number(defect) && 0<=defect<F.CONCEPT_CONSERVATION_LIMIT &&
            all(k->F.card_number(get(electric,k,nothing)),
                ("net_electric_output_J","gross_electric_output_J","recirculating_input_J"))
    end
end

function rank_l5_candidates(summary,existing_attachments;max_candidates, fidelity=1,
        fingerprint_for=row->get(row,"concept_fingerprint",get(row,"fingerprint","")),
        assessment_for=identity,config_for=row->get(row,"candidate_configuration",nothing),
        candidates=nothing,excluded_fingerprints=Set{String}(),already_reviewed=row->false,orbit_geometry_for=nothing,
        hardware_slot=min(2,max_candidates))
    F=FusionConceptStage01
    frontier=Set([summary["frontier_A"];summary["frontier_B"]])
    covered=Dict{String,Vector{Any}}()
    category=fidelity==1 ? "alpha_orbit_confinement" : "plant_engineering"
    for raw in existing_attachments
        raw isa AbstractDict && get(raw,"category","")==category || continue
        get(raw,"l5_fidelity",0)>=fidelity || continue
        push!(get!(covered,get(raw,"mainline_task_sha256",""),Any[]),raw)
    end
    function covered_for(row)
        isempty(covered) && return false
        task=get(get(row,"effective_evidence",Dict()),"task","")
        matches=get(covered,task,nothing)
        isnothing(matches) && return false
        config=config_for(row)
        fp=fingerprint_for(row)
        any(matches) do raw
            config===nothing ? (isempty(get(raw,"domain_box",Dict())) && raw["concept_fingerprint"]==fp) :
                F.hifi_attachment_applies(raw,config,task;fingerprint=fp)
        end
    end
    rows=filter(summary["candidate_lineage"]) do row
        (candidates===nothing || row["id"] in candidates) &&
            (get(row,"bucket","")!="hard_reject" ||
                (l5_transient_subject(row) && l5_transient_measurement(assessment_for(row),config_for(row)))) &&
            (isempty(excluded_fingerprints) || !(fingerprint_for(row) in excluded_fingerprints)) &&
            !covered_for(row) && !already_reviewed(row)
    end
    gain(row,k)=get(get(row,"gains",Dict()),k,nothing)
    descending(x)=F.finite_concept_value(x) ? -Float64(x) : Inf
    function tier(r)
        original=r["id"] in frontier && get(r,"generation",0)>0 && get(r,"burn_eligible",false)
        original && return 0
        q=gain(r,"Q_sci_lower")
        promising=get(r,"burn_eligible",false) || (F.finite_concept_value(q) && q>=1)
        promising && get(r,"bucket","")=="outside_frontiers" && isempty(get(r,"hard_reasons",[])) &&
            F.near_feasible_plasma_concept(assessment_for(r)) && return 1
        r["id"] in frontier && return 2
        3
    end
    sort!(rows;by=r->(tier(r),descending(gain(r,"Q_eng_lower")),descending(gain(r,"Q_sci_lower")),
        descending(get(r,"worst_normalized_margin",nothing)),r["id"]))
    occurrences=Dict{String,Int}()
    ranked=map(rows) do row
        family=l5_macro_family(row)
        position=get(occurrences,family,0)+1
        occurrences[family]=position
        (;row,position)
    end
    sort!(ranked;by=r->r.position,alg=Base.Sort.MergeSort)
    # Give one installed concept a chance to obtain a physical measurement
    # inside the existing candidate budget, after coverage and veto filtering.
    index=findfirst(r->l5_hardware_trial(r.row) || l5_transient_subject(r.row),ranked)
    installed=index===nothing || !(1<=hardware_slot<=max_candidates) ? nothing : ranked[index].row["id"]
    if index!==nothing && 1<=hardware_slot<index
        insert!(ranked,hardware_slot,popat!(ranked,index))
    end
    if fidelity==1 && orbit_geometry_for!==nothing && length(ranked)>max_candidates
        # Heating-only variants run the same vacuum orbit experiment. Screen
        # a representative of each geometry before spending slots on repeats.
        seen=Set{String}();distinct=String[];repeats=String[]
        for choice in ranked
            geometry=orbit_geometry_for(choice.row)
            if geometry in seen && choice.row["id"]!=installed
                push!(repeats,choice.row["id"])
            else
                push!(seen,geometry);push!(distinct,choice.row["id"])
                length(distinct)==max_candidates && break
            end
        end
        return collect(Iterators.take(Iterators.flatten((distinct,repeats)),max_candidates))
    end
    [r.row["id"] for r in Iterators.take(ranked,max_candidates)]
end

function stage75_export_frontiers(checkpoint,output;candidates=nothing)
    summary=TOML.parsefile(joinpath(checkpoint,"summary.toml"))
    frontiers=union(get(summary,"frontier_A",[]),get(summary,"frontier_B",[]))
    if candidates===nothing
        candidates=frontiers
    else
        archived=Set(row["id"] for row in get(summary,"candidate_lineage",[]))
        union!(archived,frontiers)
        candidates=intersect(candidates,archived)
    end
    receipts=Dict{String,Any}[]
    for id in candidates
        proposal=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))
        assessment=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"assessment.toml"))
        support=get(assessment,"support",[])
        !isempty(support) && first(support)["status"]=="computed" || continue
        path=joinpath(output,id*".toml")
        row=export_hifi_verification_bundle(proposal["concept"],assessment,path)
        push!(receipts,Dict("id"=>id,"file"=>basename(path),"complete_inputs"=>row["complete_inputs"],
            "missing_inputs"=>row["missing_inputs"]))
    end
    receipts
end

function verify_stage75_queue(checkpoint,queue,output;backend="off",fidelity::Int=1,
        budget_s::Real=45,max_candidates::Int=8,max_computed=nothing,requests_path=joinpath(dirname(queue),"requests.toml"),
        deadline::Real=Inf,resume_key=nothing,candidate_budget_s::Real=budget_s,stage_budgets_s=[],
        preheat_anchors=Dict(),publish_preheat_pins=nothing)
    fidelity in (1,2,3) || throw(ArgumentError("L5 fidelity must be 1, 2, or 3"))
    isfinite(budget_s) && budget_s>0 && max_candidates>0 ||
        throw(ArgumentError("positive finite L5 verification budget and candidate limit required"))
    backend in ("off","auto","local","hpc") || throw(ArgumentError("unknown L5 backend $backend"))
    backend=="off" && return nothing
    backend=="hpc" && !haskey(ENV,"LSB_JOBID") && throw(ArgumentError("the HPC L5 backend needs an allocated LSF job"))
    isfile(queue) || (backend=="auto" ? (return nothing) : throw(ArgumentError("Stage 7 verification queue is missing")))
    bundles=joinpath(output,"bundles")
    records=TOML.parsefile(queue)
    requests=get(records,"requests",get(records,"gaps",[]))
    priority=get(records,"priority_candidates",String[])
    candidates=isempty(priority) ? sort!(unique!(String[id for request in requests for id in get(request,"affected_candidates",[])])) :
        unique(String.(priority))
    isfinite(candidate_budget_s) && candidate_budget_s>0 || throw(ArgumentError("finite positive candidate budget required"))
    deadline=min(deadline,time()+budget_s)
    prepared=time_ns()
    exported=stage75_export_frontiers(checkpoint,bundles;candidates)
    FusionConceptStage01.ensure_l5_backend!()
    isempty(stage_budgets_s) || length(stage_budgets_s)==length(candidates) ||
        throw(ArgumentError("provide one stage budget table per dispatch slot"))
    common=(;preheat_anchors,publish_preheat_pins,stage_budgets_s,budget_s,max_candidates,max_computed,requests_path,deadline,resume_key,
        exported_ids=Set{String}(r["id"] for r in exported))
    if fidelity!=2 || max_computed===nothing || isempty(candidates) || resume_key===nothing
        return run_hifi_backend("l5_full","verify_bundle",queue,bundles,output;fidelity,common...)
    end
    notes=joinpath(dirname(output),"dispatch.toml")
    environment=Base.invokelatest(Base.require(@__MODULE__,:L5Full).verification_environment_digest)
    costs=Dict{String,Any}("preparation_s"=>(time_ns()-prepared)/1e9,"stage_deadline"=>deadline,
        "resume_key"=>resume_key,"dispatches"=>Any[],"verification_environment"=>environment)
    if isfile(notes)
        old=TOML.parsefile(notes)
        if get(old,"resume_key",nothing)==resume_key && get(old,"verification_environment",nothing)==environment
            costs["dispatches"]=Any[old["dispatches"]...]
        else
            archived=joinpath(dirname(notes),"dispatch-"*bytes2hex(open(SHA.sha256,notes))*".toml")
            isfile(archived) || cp(notes,archived)
        end
    end
    timing=(;path=notes,log=costs,budget_s=Float64(candidate_budget_s))
    FusionConceptStage01.write_model_toml(notes,costs)
    Base.cumulative_compile_timing(true)
    before=first(Base.cumulative_compile_time_ns())
    try
        # One queue pass validates every retained artifact before scheduling
        # unresolved slots. Never infer the next slot from a prefix length.
        result=run_hifi_backend("l5_full","verify_bundle",queue,bundles,output;fidelity,common...,candidate_timing=timing)
        costs["queue_compile_s"]=(first(Base.cumulative_compile_time_ns())-before)/1e9
        FusionConceptStage01.write_model_toml(notes,costs)
        return result
    finally
        Base.cumulative_compile_timing(false)
    end
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__) && length(ARGS)==1 && startswith(only(ARGS),"--adaptive-spec=")
    using LinearAlgebra: BLAS
    # Keep BLAS single threaded during Julia parallel regions. Only the
    # serial task in this isolated process may use its cores for a factor.
    BLAS.set_num_threads(1)
    spec=TOML.parsefile(last(split(only(ARGS),'=';limit=2)))
    isempty(spec["requests"]) || include(joinpath(@__DIR__,"run_stage7_model_library.jl"))
    include(joinpath(@__DIR__,"hpc","l5_collaboration.jl"))
    allocated=parse(Int,get(ENV,"LSB_DJOB_NUMPROC",string(Threads.nthreads())))
    scope=(;owner=current_task(),threads=min(allocated,Threads.nthreads()))
    task_local_storage(:fusionconcept_isolated_factor,scope) do
        Base.invokelatest(run_l5_adaptive_worker,spec)
    end
elseif abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)>=2 || throw(ArgumentError("usage: export_stage75_hifi.jl CHECKPOINT OUTPUT [--l5-backend=MODE] [--queue=FILE] [--l5-fidelity=1|2|3] [--l5-budget-s=N] [--l5-max-candidates=N]"))
    checkpoint,output=ARGS[1:2]
    options=Dict(split(arg,'=';limit=2) |> Tuple for arg in ARGS[3:end])
    backend=get(options,"--l5-backend","off")
    if backend=="off"
        results=stage75_export_frontiers(checkpoint,output)
        println("Exported ",length(results)," frontier handoffs in ",output)
    else
        queue=get(options,"--queue",joinpath(checkpoint,"verification_queue.toml"))
        if haskey(options,"--auto-l5-sampling")
            include(joinpath(@__DIR__,"run_stage7_model_library.jl"))
            request_file=joinpath(dirname(queue),"requests.toml")
            requests=[FusionConceptStage01.ModelContractRequest(r["kind"],r["target"],String.(r["affected_candidates"]),r)
                for r in TOML.parsefile(request_file)["requests"]]
            library=options["--auto-l5-sampling"]
            latest=get(options,"--newest-library",library)
            FusionConceptStage01.with_registry_context(FusionConceptStage01.RegistryContext()) do
                load_model_library!(library)
                Base.invokelatest(stage7_auto_l5_sampling!,requests,checkpoint,[library,latest])
            end
            F=FusionConceptStage01
            F.write_model_toml(request_file,Dict("requests"=>F.model_request_record.(requests)))
        end
        result=verify_stage75_queue(checkpoint,queue,output;backend,
            fidelity=parse(Int,get(options,"--l5-fidelity","1")),
            budget_s=parse(Float64,get(options,"--l5-budget-s","45")),
            max_candidates=parse(Int,get(options,"--l5-max-candidates","8")))
        if haskey(options,"--compile-l5-samples")
            isdefined(@__MODULE__,:stage7_compile_l5_samples!) || include(joinpath(@__DIR__,"run_stage7_model_library.jl"))
            request_file=joinpath(dirname(options["--queue"]),"requests.toml")
            requests=[FusionConceptStage01.ModelContractRequest(r["kind"],r["target"],String.(r["affected_candidates"]),r)
                for r in TOML.parsefile(request_file)["requests"]]
            Base.invokelatest(stage7_compile_l5_samples!,mkpath(joinpath(output,"compiled")),output,requests,
                options["--compile-l5-samples"];allow_rejection=true)
        end
        result===nothing || println("Evaluated ",result["evaluated_count"]," L5 queue candidates in ",output)
    end
end
