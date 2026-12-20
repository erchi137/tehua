using SHA: sha256

function campaign_l5_context(library)
    backend=Base.require(@__MODULE__,:L5Full)
    Dict("scoped_dependencies"=>true,"model_cards"=>l5_model_index_digest([library]),"verification_environment"=>Base.invokelatest(backend.verification_environment_digest),
        "library_index_sha256"=>bytes2hex(open(sha256,joinpath(library,"library.toml"))))
end

# Full snapshot stays in the phase key. Pool labels are not physical inputs.
function l5_review_scope(context)
    FusionConceptStage01.discovery_contract_digest(Dict("fidelity"=>2,
        "verification_environment"=>context["verification_environment"],
        "model_cards"=>get(context,"scoped_dependencies",false) ? "active_dependencies_v1" : context["model_cards"]))
end

function l5_solve_identity(bundle,effective)
    # W05 from_hifi_verification_bundle consumes the declaration and fields.
    # Only remove assessment outputs. Keep unknown future inputs by default.
    input=copy(bundle)
    for key in ("candidate_id","physical_constraints","capabilities","hifi_review",
                "model_scope_net_gain","full_physics_verified_net_gain","model_gaps")
        delete!(input,key)
    end
    F=FusionConceptStage01
    if haskey(input,"candidate_configuration")
        config=F.hifi_physical_config(input["candidate_configuration"])
        input["candidate_configuration"]=config
        input["concept_fingerprint"]=F.discovery_contract_digest(config)
    end
    closure=effective["effective_input"]
    if haskey(effective,"physical_input")
        closure=effective["physical_input"]
    elseif haskey(bundle,"candidate_configuration") &&
            closure==F.discovery_contract_digest(bundle["candidate_configuration"])
        # An old receipt without the effective configuration cannot certify an alias.
        closure=input["concept_fingerprint"]
    end
    F.discovery_contract_digest(Dict("bundle"=>input,"task"=>effective["task"],
        "effective_input"=>closure,
        "dependencies"=>get(effective,"active_dependencies",get(effective,"evaluated_model_library","legacy"))))
end

l5_export_identity(bundle,effective)=FusionConceptStage01.discovery_contract_digest(
    Dict("export"=>filter(p->first(p)!="candidate_id",bundle),"task"=>effective["task"],
        "effective_input"=>effective["effective_input"],"attachments"=>effective["attachments"]))

function l5_archive_matches(entry,identity)
    path=entry["bundle"]
    isfile(path) || return false
    bytes=read(path)
    bytes2hex(sha256(bytes))==entry["bundle_sha256"] || return false
    bundle=TOML.parse(String(bytes))
    effective=entry["effective_evidence"]
    l5_solve_identity(bundle,effective)==identity &&
        l5_export_identity(bundle,effective)==entry["export_sha256"] || return false
    all(entry["evidence_files_sha256"]) do (name,digest)
        file=joinpath(dirname(dirname(path)),name)
        isfile(file) && bytes2hex(open(sha256,file))==digest
    end
end

function campaign_l5_attachments(state)
    F=FusionConceptStage01
    libraries=unique([state["library"],library_pointer()])
    attachments=Dict{String,Any}[]
    for path in libraries, record in F.load_hifi_attachments(path)
        hasproperty(record,:raw) && push!(attachments,record.raw)
    end
    attachments
end

function campaign_l5_rank(state,summary,attachments;max_candidates,fidelity,candidates=nothing,
        excluded_fingerprints=Set{String}(),reviewed_bundles=Dict(),hardware_slot=min(2,max_candidates))
    F=FusionConceptStage01
    fingerprints=Dict{String,String}()
    assessments=Dict{String,Any}()
    dir=state["directory"]
    paths(row,name)=discovery_checkpoint_file(dir,row["id"],name)
    fingerprint_for(row)=get!(fingerprints,row["id"]) do
        F.discovery_contract_digest(TOML.parsefile(paths(row,"proposal.toml"))["concept"])
    end
    assessment_for(row)=get!(assessments,row["id"]) do
        TOML.parsefile(paths(row,"assessment.toml"))
    end
    function orbit_geometry_for(row)
        get(row,"l5_orbit_geometry_sha256",nothing)===nothing || return row["l5_orbit_geometry_sha256"]
        F.discovery_contract_digest(TOML.parsefile(paths(row,"proposal.toml"))["concept"]["geometry"])
    end
    config_for(row)=TOML.parsefile(paths(row,"proposal.toml"))["concept"]
    function already_reviewed(row)
        isempty(reviewed_bundles) && return false
        config=config_for(row)
        digests=get(reviewed_bundles,F.hifi_physical_digest(config),get(reviewed_bundles,fingerprint_for(row),nothing))
        digests===nothing && return false
        assessment=assessment_for(row)
        support=get(assessment,"support",[])
        !isempty(support) && first(support)["status"]=="computed" || return false
        bundle=F.export_hifi_verification_bundle(config,assessment)
        digest=bytes2hex(sha256(sprint(io->TOML.print(io,bundle;sorted=true))))
        effective=get(assessment,"effective_evidence",nothing)
        if effective!==nothing
            identity=l5_solve_identity(bundle,effective)
            entry=get(digests,identity,nothing)
            if entry isa AbstractDict && !get(entry,"diagnostic_only",true) && l5_archive_matches(entry,identity)
                # The current W07 assessment owns any changed judgment.
                # No prior review is attached or promoted by this scheduling hit.
                return true
            end
        end
        archived=get(digests,digest,nothing)
        archived===nothing && return false
        isempty(archived) || (isfile(archived) && bytes2hex(open(sha256,archived))==digest)
    end
    rank_l5_candidates(summary,attachments;max_candidates,fidelity,candidates,fingerprint_for,assessment_for,config_for,
        excluded_fingerprints,already_reviewed,hardware_slot,orbit_geometry_for)
end

function campaign_l5_prior(attachments)
    # A mission can contain many independently reviewed physical inputs.
    # Keep every applicable opinion, including vetoes on the same subject.
    prior=Dict{Tuple{String,String},Vector{Any}}()
    for raw in attachments
        raw["category"]=="alpha_orbit_confinement" || continue
        orbit=get(raw["evidence"],"alpha_orbit_confinement",Dict())
        haskey(orbit,"particles_launched") || continue
        key=(get(raw,"mainline_task_sha256",""),raw["concept_fingerprint"])
        push!(get!(prior,key,Any[]),raw)
    end
    prior
end

function campaign_l5_previous_pass(state,summary,prior)
    passed=Set{String}()
    isempty(prior) && return passed
    labels=Dict{String,Set{String}}()
    for ((task,_),opinions) in prior, raw in opinions
        label=get(raw,"input_case_label",nothing)
        label isa AbstractString && push!(get!(labels,task,Set{String}()),label)
    end
    checkpoint=state["directory"]
    for row in summary["candidate_lineage"]
        id=row["id"]
        config=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))["concept"]
        task=get(get(row,"effective_evidence",Dict()),"task","")
        fp=FusionConceptStage01.discovery_contract_digest(config)
        targets=Set([fp])
        for label in get(labels,task,())
            original=FusionConceptStage01.original_hifi_subject(config,label)
            push!(targets,FusionConceptStage01.discovery_contract_digest(original))
        end
        seen=false
        for target in targets, raw in get(prior,(task,target),())
            FusionConceptStage01.hifi_attachment_applies(raw,config,task;fingerprint=fp) || continue
            orbit=raw["evidence"]["alpha_orbit_confinement"]
            if orbit["resolved"] && orbit["prompt_loss_lower"]>orbit["prompt_loss_limit"]
                seen=false
                break
            end
            seen=true
        end
        seen && push!(passed,id)
    end
    passed
end

function campaign_l5_phase_receipt(dir)
    path=joinpath(dir,"phase_receipt.toml")
    saved=isfile(path) ? TOML.parsefile(path) : nothing
    saved!==nothing && saved["complete"] && return saved
    verified=joinpath(dir,"verified","l5_verification_results.toml")
    if saved!==nothing
        if haskey(saved,"resume_key") && isfile(verified)
            latest=TOML.parsefile(verified)
            if get(latest,"resume_key",nothing)==saved["resume_key"]
                saved["records"]=latest["records"]
                saved["oracle_samples"]=latest["oracle_samples"]
            end
        end
        return saved
    end
    receipt=isfile(verified) ? TOML.parsefile(verified) :
        Dict{String,Any}("records"=>Any[],"oracle_samples"=>Any[])
    receipt["complete"]=false
    receipt["timed_out"]=false
    receipt
end

function campaign_l5_phase_evidence_present(dir,saved;preheat_anchors=nothing)
    verified=joinpath(dir,"verified")
    for row in saved["records"]
        row["status"] in ("screened","computed","incomplete") || return false
        bundle=joinpath(verified,"bundles",row["id"]*".toml")
        isfile(bundle) && bytes2hex(open(sha256,bundle))==get(row,"bundle_sha256","") || return false
        if preheat_anchors!==nothing
            backend=Base.require(@__MODULE__,:L5Full)
            Base.invokelatest(backend.preheat_resume_matches,row,bundle,preheat_anchors) || return false
        end
        files=["attachments/"*id*".toml" for id in get(row,"attachment_ids",[])]
        haskey(row,"review_id") && push!(files,"reviews/"*row["review_id"]*".toml")
        hashes=get(row,"evidence_files_sha256",Dict())
        for file in files
            path=joinpath(verified,file)
            isfile(path) && bytes2hex(open(sha256,path))==get(hashes,file,nothing) || return false
        end
    end
    for row in saved["oracle_samples"]
        row["status"]=="computed" || continue
        file=joinpath(verified,"oracle_samples",row["file"])
        isfile(file) && bytes2hex(open(sha256,file))==get(row,"file_sha256","") || return false
    end
    true
end

function campaign_l5_candidate_budget(spec,seconds,ids,max_computed)
    slots=max(1,min(length(ids),something(max_computed,length(ids))))
    # Charge earlier attempts once per candidate in verify_stage75_queue.
    # The phase deadline separately bounds their aggregate wall time.
    min(seconds/slots,get(spec,"candidate_budget_s",Inf))
end

function campaign_l5_worker_phase(spec,phase,ids,requests,seconds;fidelity,max_computed=nothing,preparation=nothing,
        diagnostic_candidates=String[])
    dir=mkpath(joinpath(spec["output"],phase))
    saved=campaign_l5_phase_receipt(dir)
    request_rows=model_request_record.(requests)
    key=FusionConceptStage01.discovery_contract_digest(Dict("phase"=>phase,"ids"=>ids,"fidelity"=>fidelity,
        "context"=>get(spec,"verification_context",Dict()),"requests"=>request_rows,
        "max_computed"=>something(max_computed,"all"),"diagnostic_candidates"=>diagnostic_candidates))
    preheat_anchors=get(get(spec,"preheat_anchors",Dict()),phase,Dict())
    reusable=get(saved,"resume_key",nothing)==key && campaign_l5_phase_evidence_present(dir,saved;preheat_anchors) &&
        get(saved,"priority_candidates",ids)==ids && all(r->r["id"] in ids,saved["records"])
    get(saved,"complete",false) && reusable && return saved
    started=time_ns()
    prior_cost=get(saved,"resume_key",nothing)==key ? get(saved,"spent_s",get(saved,"wall_seconds",0.)) : 0.
    if get(saved,"resume_key",nothing)==key && haskey(saved,"started_epoch")
        prior_cost+=max(0.,min(time(),saved["deadline"])-saved["started_epoch"])
    end
    allowance=phase=="tier2" ? max(0.,seconds-prior_cost) : seconds
    deadline=min(spec["deadline"],time()+allowance)
    output=joinpath(dir,"verified")
    queue=joinpath(dir,"verification_queue.toml")
    request_file=joinpath(dir,"requests.toml")
    still_current=isfile(queue) && get(TOML.parsefile(queue),"priority_candidates",[])==ids
    recovered=phase=="tier2" && still_current && reusable && max_computed!==nothing &&
        count(r->r["status"]=="computed",saved["records"])>=max_computed
    FusionConceptStage01.write_model_toml(queue,Dict("priority_candidates"=>ids))
    FusionConceptStage01.write_model_toml(request_file,Dict("requests"=>request_rows))
    empty_job=isempty(ids) && isempty(requests)
    result=reusable ? saved : Dict("records"=>Any[],"oracle_samples"=>Any[])
    phase_path=joinpath(dir,"phase_receipt.toml")
    if phase=="tier2" && !recovered && !empty_job && time()<deadline
        pending=Dict{String,Any}("complete"=>false,"timed_out"=>false,"priority_candidates"=>ids,
            "diagnostic_candidates"=>diagnostic_candidates,"resume_key"=>key,"deadline"=>deadline,
            "previous_failures"=>get(saved,"previous_failures",Any[]),
            "spent_s"=>prior_cost,"started_epoch"=>time(),"records"=>result["records"],"oracle_samples"=>[])
        FusionConceptStage01.write_model_toml(phase_path,pending)
    end
    if recovered
        result=saved
    elseif !empty_job && time()<deadline
        result=verify_stage75_queue(spec["checkpoint"],queue,output;backend=spec["backend"],fidelity,
            candidate_budget_s=phase=="tier2" ? campaign_l5_candidate_budget(spec,seconds,ids,max_computed) : allowance,
            stage_budgets_s=phase=="tier2" ? get(spec,"tier2_stage_budgets_s",[]) : [],
            budget_s=allowance,deadline,max_candidates=max(1,length(ids)),max_computed,requests_path=request_file,resume_key=key,preheat_anchors)
    end
    records=result["records"]
    samples=result["oracle_samples"]
    computed_target=max_computed!==nothing && count(r->r["status"]=="computed",records)>=max_computed
    timed_out=!empty_job && ((!computed_target && length(records)<length(ids)) || length(samples)<length(requests) ||
        any(r->occursin("budget exceeded",get(r,"reason","")),Iterators.flatten((records,samples))))
    prepared=preparation===nothing || preparation["status"]=="complete"
    receipt=Dict{String,Any}("complete"=>!timed_out && prepared,"timed_out"=>timed_out,
        "records"=>records,"oracle_samples"=>samples,"pid"=>getpid(),"priority_candidates"=>ids,"resume_key"=>key)
    phase=="tier2" && (receipt["diagnostic_candidates"]=diagnostic_candidates)
    preparation===nothing || (receipt["preparation"]=preparation)
    if phase=="sampling" && !timed_out && !isempty(samples)
        stage7_compile_l5_samples!(mkpath(joinpath(output,"compiled")),output,requests,spec["libraries"][1];
            allow_rejection=true,sampled_files=[r["file"] for r in samples if r["status"]=="computed"])
    end
    receipt["wall_seconds"]=(time_ns()-started)/1e9
    if phase=="tier2"
        old=reusable ? saved["records"] : []
        receipt["retained_count"]=count(r->any(isequal(r),old),records)
        receipt["attempted_count"]=length(records)-receipt["retained_count"]
        receipt["previous_failures"]=Any[get(saved,"previous_failures",Any[])...]
        # Retain rejected partial rows only as history, never as completion.
        for r in (get(saved,"resume_key",nothing)==key ? saved["records"] : [])
            if r["status"]=="incomplete" && !any(isequal(r),records)
                push!(receipt["previous_failures"],r)
            end
        end
    end
    receipt["spent_s"]=prior_cost+receipt["wall_seconds"]
    receipt["deadline"]=deadline
    receipt["remaining_s"]=max(0.,deadline-time())
    receipt["fidelity"]=fidelity
    receipt["verification_context"]=get(spec,"verification_context",Dict())
    FusionConceptStage01.write_model_toml(phase_path,receipt)
    receipt
end

function campaign_l5_review_queue(state,summary,passed,fresh,limit,reviewed_bundles)
    limit>=0 || throw(ArgumentError("negative Tier 2 candidate limit"))
    iszero(limit) && return (;ids=String[],diagnostics=String[])
    eligible=Set(union(summary["frontier_A"],summary["frontier_B"],
        [r["id"] for r in summary["candidate_lineage"] if get(r,"burn_eligible",false) ||
            l5_hardware_trial(r) || l5_transient_subject(r)]))
    attempts=min(4,max(3,3limit))
    rank(ids,count)=campaign_l5_rank(state,summary,[];max_candidates=count,fidelity=2,candidates=ids,
        hardware_slot=1,reviewed_bundles)
    primary=rank(intersect(passed,eligible),attempts)
    # A clean, newly screened candidate outside the reduced-model frontier can
    # supply an independent engineering observation within the same work budget.
    candidates=Set(r["id"] for r in summary["candidate_lineage"] if r["id"] in fresh && r["id"] in passed && !(r["id"] in eligible) &&
        get(r,"bucket","")=="outside_frontiers" && isempty(get(r,"hard_reasons",[])))
    additional=rank(candidates,min(2,attempts))
    if !isempty(additional)
        slot=min(length(primary)+1,min(2,limit)+1)
        insert!(primary,slot,first(additional))
        append!(primary,Iterators.drop(additional,1))
        resize!(primary,min(length(primary),attempts))
    end
    (;ids=primary,diagnostics=intersect(additional,primary))
end

function run_l5_adaptive_worker(spec)
    budget=spec["budget_s"]
    remaining()=max(0.,spec["deadline"]-time())
    state=Dict("directory"=>spec["checkpoint"],"library"=>first(spec["libraries"]))
    summary=TOML.parsefile(joinpath(spec["checkpoint"],"summary.toml"))
    prior=campaign_l5_prior(spec["attachments"])
    demand=[ModelContractRequest(r["kind"],r["target"],String.(r["affected_candidates"]),r) for r in spec["requests"]]
    α=campaign_l5_worker_phase(spec,"tier1",spec["tier1"],ModelContractRequest[],
        min(.2budget,remaining());fidelity=1)
    passed=campaign_l5_previous_pass(state,summary,prior)
    setdiff!(passed,(r["id"] for r in α["records"] if r["status"]=="screened" && r["orbit_vetoed"]))
    fresh=Set(r["id"] for r in α["records"] if r["status"]=="screened" && !r["orbit_vetoed"])
    union!(passed,fresh)
    limit=spec["tier2_limit"]
    reviewed=campaign_l5_review_queue(state,summary,passed,fresh,limit,get(spec,"tier2_reviewed_bundles",Dict()))
    # Resume the original bounded queue even when its first result has since
    # entered the shared ledger. Changing the prefix invalidates W05 resume.
    saved_phase=campaign_l5_phase_receipt(joinpath(spec["output"],"tier2"))
    if haskey(saved_phase,"priority_candidates") && haskey(saved_phase,"resume_key")
        reviewed=(ids=String.(saved_phase["priority_candidates"]),
            diagnostics=String.(get(saved_phase,"diagnostic_candidates",String[])))
    end
    reserve=isempty(demand) ? 0. : .2budget
    with_registry_context(RegistryContext()) do
        saved=campaign_l5_phase_receipt(joinpath(spec["output"],"sampling"))
        sampling_ready=get(saved,"complete",false) && campaign_l5_phase_evidence_present(joinpath(spec["output"],"sampling"),saved)
        auto=!sampling_ready && !isempty(demand) && spec["automatic"]
        if remaining()>0 && (!isempty(reviewed.ids) || auto)
            load_model_library!(state["library"])
        end
        campaign_l5_worker_phase(spec,"tier2",reviewed.ids,ModelContractRequest[],
            max(0.,min(.6budget,remaining()-reserve));fidelity=2,max_computed=limit,diagnostic_candidates=reviewed.diagnostics)

        sampling_ready && return
        preparation=nothing
        if auto
            started=time()
            seconds=min(60.,.4remaining())
            preparation=Dict{String,Any}("status"=>"complete","budget_s"=>seconds)
            try
                # Each target's first authenticated witness supplies both
                # startup/nominal ports and the independent holdout grid.
                stage7_auto_l5_sampling!(demand,spec["checkpoint"],spec["libraries"];
                    rejected=spec["rejected"],deadline=started+seconds,candidate_limit=1)
            catch err
                err isa FusionConceptStage01.ConceptDeadlineExceeded || rethrow()
                preparation["status"]="deferred"
                preparation["reason"]="sampling witness preparation reached its deadline"
            end
            preparation["wall_seconds"]=time()-started
        end
        sampled=filter(r->haskey(r.details,"l5_calibration_cases"),demand)
        campaign_l5_worker_phase(spec,"sampling",String[],sampled,remaining();fidelity=1,preparation)
    end
end

isdefined(@__MODULE__,:l5_saved_source_matches) || include("l5_nomination_source.jl")

function campaign_l5_nominations!(root,summary,phase,rows;library=nothing,context=nothing,diagnostics=String[])
    links=Dict(r["id"]=>r for r in summary["candidate_lineage"])
    path=joinpath(root,"l5_fidelity3_nominations.toml")
    mkpidlock(path*".lock";stale_age=30) do
        schema="fusionconcept_l5_fidelity3_nominations_v2"
        previous=isfile(path) ? TOML.parsefile(path) : Dict{String,Any}("schema"=>schema)
        if get(previous,"schema","")=="fusionconcept_l5_fidelity3_nominations_v1"
            previous["legacy_unverified"]=pop!(previous,"candidates",Dict())
            previous["schema"]=schema
        end
        previous["schema"]==schema || throw(ArgumentError("unknown L5 nomination ledger format"))
        entries=Dict{String,Any}(get(previous,"candidates",Dict()))
        diagnostic=Dict{String,Any}(get(previous,"diagnostic_candidates",Dict()))
        history=get!(previous,"verified_inputs",Dict{String,Any}())
        scope=context===nothing ? nothing : get!(history,FusionConceptStage01.discovery_contract_digest(context),Dict{String,Any}())
        domains=Base.require(@__MODULE__,:L5Full).L5_FULL_BALANCE_DOMAINS
        conserved(x)=x isa Real && !(x isa Bool) && 0<=x<1e-6
        published=String[]
        for r in rows
            r["status"]=="computed" && get(r,"all_seven_components_computed",false) || continue
            defects=get(r,"five_domain_relative_defects",Dict())
            Set(keys(defects))==Set(domains) && all(conserved,values(defects)) || continue
            margins=get(r,"engineering_margins",Dict())
            keys(margins)==keys(FusionConceptStage01.HIFI_ENGINEERING_UNITS) &&
                all(FusionConceptStage01.finite_concept_value,values(margins)) || continue
            id=r["id"]
            bundle=joinpath(phase,"verified","bundles",id*".toml")
            isfile(bundle) || continue
            fingerprint=r["concept_fingerprint"]
            bytes=read(bundle)
            bytes2hex(sha256(bytes))==r["bundle_sha256"] || throw(ArgumentError("nomination bundle digest differs for $id"))
            input=TOML.parse(String(bytes))
            get(input,"candidate_id",nothing)==id && get(input,"concept_fingerprint",nothing)==fingerprint &&
                FusionConceptStage01.discovery_contract_digest(input["candidate_configuration"])==fingerprint ||
                throw(ArgumentError("nomination bundle subject differs for $id"))
            task_key=get(input,"task",nothing)
            task_sha=task_key===nothing ? nothing : FusionConceptStage01.concept_task_digest(task_key)
            nomination=FusionConceptStage01.hifi_nomination_key(fingerprint,task_sha)
            warnings=get(r,"reference_wall_warnings",String[])
            all(in(FusionConceptStage01.HIFI_REFERENCE_WALL_BOUNDS),warnings) ||
                throw(ArgumentError("unexpected reference wall warning for $id"))
            reference=get(r,"reference_installation_violations",warnings)
            allowed_reference=(FusionConceptStage01.HIFI_REFERENCE_WALL_BOUNDS...,
                "magnet_support_von_mises_Pa","magnet_winding_elastic_strain")
            all(k->k in allowed_reference && margins[k]<0,reference) && issubset(warnings,reference) &&
                (isempty(reference) || !haskey(input["candidate_configuration"],"l5_verification")) ||
                throw(ArgumentError("reference violations differ from declared equipment"))
            vetoes=sort!([k for (k,v) in margins if v<0 && k ∉ reference])
            vetoes==sort(r["engineering_vetoes"]) || throw(ArgumentError("nomination margins and vetoes differ for $id"))
            comparison=get(r,"coupled_burn_source_comparison",Dict())
            roundtrip=get(r,"mainline_l5_roundtrip_passed",false)===true &&
                get(comparison,"status","")=="computed" && get(comparison,"passed",false)===true &&
                conserved(get(r,"mainline_independent_conservation_defect",nothing)) &&
                l5_roundtrip_source_matches(r,input["candidate_configuration"],fingerprint,task_sha) &&
                (!(haskey(input["candidate_configuration"],"dt_fuel") || haskey(comparison,"original_shell_fuel_input") ||
                   haskey(comparison,"forward_initial_state_projection")) ||
                 l5_review_task_matches(comparison,input["candidate_configuration"],task_key,
                    get(r,"reviewed_window_duration_s",nothing);screening=false))
            reactor_defect=get(r,"reactor_energy_relative_defect","unknown")
            record=Dict("id"=>id,"fingerprint"=>fingerprint,
                "bundle"=>abspath(bundle),"bundle_sha256"=>r["bundle_sha256"],"Q_eng"=>r["Q_eng"],
                "Q_eng_status"=>get(r,"Q_eng_status","unknown"),"Q_eng_diagnostic"=>get(r,"Q_eng_diagnostic","unknown"),
                "assessment_mode"=>r["assessment_mode"],"engineering_margins"=>r["engineering_margins"],
                "reference_wall_warnings"=>warnings,"reference_installation_violations"=>reference,"engineering_vetoes"=>vetoes,
                "reactor_energy_relative_defect"=>reactor_defect,
                "mainline_l5_roundtrip_passed"=>roundtrip,"burn_source_comparison"=>comparison,
                "mainline_independent_conservation_defect"=>get(r,"mainline_independent_conservation_defect","unknown"),
                "niche_key"=>get(links[id],"niche_key","unknown"))
            isnothing(task_sha) || (record["mainline_task_sha256"]=task_sha)
            if l5_transient_subject(links[id])
                record["review_scope"]="finite_window_measurement"
                record["mainline_hard_reasons"]=links[id]["hard_reasons"]
            end
            if library!==nothing
                record["library"]=abspath(library)
                record["library_index_sha256"]=bytes2hex(open(sha256,joinpath(library,"library.toml")))
            end
            context===nothing || (record["verification_context"]=context)
            scope===nothing || (get!(scope,fingerprint,Dict{String,String}())[r["bundle_sha256"]]=abspath(bundle))
            short_window=l5_short_window_eligible(r,input["candidate_configuration"],fingerprint,task_key) &&
                conserved(get(r,"mainline_independent_conservation_defect",nothing))
            effective=get(links[id],"effective_evidence",nothing)
            if effective!==nothing && context!==nothing && haskey(context,"model_cards") &&
                    haskey(r,"evidence_files_sha256") && campaign_l5_phase_evidence_present(phase,
                        Dict("records"=>[r],"oracle_samples"=>[]))
                index=get!(previous,"reviewed_exports",Dict{String,Any}())
                group=get!(index,l5_review_scope(context),Dict{String,Any}())
                physical=FusionConceptStage01.hifi_physical_digest(input["candidate_configuration"])
                archives=get!(group,physical,Dict{String,Any}())
                record["effective_evidence"]=effective
                record["evidence_files_sha256"]=r["evidence_files_sha256"]
                record["export_sha256"]=l5_export_identity(input,effective)
                record["diagnostic_only"]=id in diagnostics
                identity=l5_solve_identity(input,effective)
                prior=get(archives,identity,Dict())
                executions=Dict{String,Any}(get(prior,"executions",Dict()))
                # The sealed receipt is stable across restarts. Count another
                # execution only for an independently recorded physical solve.
                occurrence=FusionConceptStage01.discovery_contract_digest(r)
                executions[occurrence]=Dict("bundle_sha256"=>r["bundle_sha256"],"id"=>id,
                    "elapsed_s"=>get(r,"elapsed_s","unmeasured"),"diagnostic_only"=>id in diagnostics)
                record["executions"]=executions
                if get(record,"diagnostic_only",false) && get(prior,"diagnostic_only",true)==false &&
                        l5_archive_matches(prior,identity)
                    prior["executions"]=executions
                else
                    archives[identity]=copy(record)
                end
            end
            explicit=get(r,"envelope_provenance","explicit_l5_verification")=="explicit_l5_verification"
            if id ∉ diagnostics && (roundtrip || short_window) && conserved(reactor_defect) &&
                    isempty(vetoes) && isempty(reference) && explicit
                record["nomination_basis"]=roundtrip ? "full_window_roundtrip" : "short_window_pending_full_review"
                if short_window
                    record["reviewed_window_duration_s"]=r["reviewed_window_duration_s"]
                    record["requested_window_duration_s"]=input["candidate_configuration"]["run"]["duration_s"]
                end
                entries[nomination]=record
                delete!(diagnostic,nomination)
                push!(published,id)
            else
                diagnostic[nomination]=record
                id in diagnostics || delete!(entries,nomination)
            end
        end
        previous["candidates"]=entries
        previous["diagnostic_candidates"]=diagnostic
        atomic_toml(path,previous)
        published
    end
end

function l5_tier2_failed(root)
    path=joinpath(root,"l5_tier2_failed.toml")
    isfile(path) ? get(TOML.parsefile(path),"candidates",Dict{String,Any}()) : Dict{String,Any}()
end

function l5_tier2_excluded_fingerprints(failed;context=nothing,
        provenance=Base.require(@__MODULE__,:L5Full).REFERENCE_ENVELOPE_PROVENANCE)
    Set{String}(fp for (fp,entry) in failed if get(entry,"envelope_provenance","") in
        ("explicit_l5_verification",provenance) && !l5_tier2_missing_module(entry) &&
        (context===nothing || get(entry,"verification_context",nothing)==context))
end

l5_tier2_missing_module(entry)=occursin("missing_mechanism_module:",get(entry,"reason",""))

function campaign_l5_record_tier2_failures!(root,rows;context=nothing)
    isempty(rows) && return
    path=joinpath(root,"l5_tier2_failed.toml")
    mkpidlock(path*".lock";stale_age=30) do
        failed=l5_tier2_failed(root)
        for row in rows
            fp=get(row,"concept_fingerprint","")
            isempty(fp) && continue
            status=row["status"]
            reason=get(row,"reason","")
            if status=="computed"
                delete!(failed,fp)
            elseif status=="incomplete" && !isempty(reason) && !occursin("budget exceeded",lowercase(reason))
                failed[fp]=Dict("id"=>row["id"],"fingerprint"=>fp,"reason"=>reason,"recorded_at"=>time(),
                    "envelope_provenance"=>get(row,"envelope_provenance",""),
                    "envelope_sha256"=>get(row,"envelope_sha256",""))
                failed[fp]["bundle_sha256"]=get(row,"bundle_sha256","")
                context===nothing || (failed[fp]["verification_context"]=context)
            end
        end
        (isfile(path) || !isempty(failed)) && atomic_toml(path,Dict("candidates"=>failed))
    end
end

function campaign_l5_adaptive(state,summary,demand,backend,budget_s;on_wait=nothing,search_seconds=nothing,preheat_anchors=Dict())
    started=time_ns()
    elapsed()=(time_ns()-started)/1e9
    F=FusionConceptStage01
    attachments=campaign_l5_attachments(state)
    libraries=unique([state["library"],library_pointer()])
    ids=campaign_l5_rank(state,summary,attachments;
        max_candidates=parse(Int,get(ENV,"FUSIONCONCEPT_L5_TIER1_MAX","8")),fidelity=1)
    automatic=get(ENV,"FUSIONCONCEPT_L5_AUTO_SAMPLING","1")=="1"
    sampled=filter(r->haskey(r.details,"l5_calibration_cases") || (automatic &&
        get(r.details,"replenishment_tier","")=="oracle_backed" &&
        r.target in ("shell_sol_radiated_fraction","shell_shear_suppressed_diffusivity")),demand)
    root=campaign_root()
    rejected=l5_rejected_cards(root)
    failed=l5_tier2_failed(root)
    context=campaign_l5_context(state["library"])
    # New observational attachments do not change the equations that caused
    # a recorded assembly failure. A different model card or solver can.
    failure_context=Dict("verification_environment"=>context["verification_environment"],
        "model_cards"=>l5_model_index_digest([state["library"]]))
    excluded=sort!(collect(l5_tier2_excluded_fingerprints(failed;context=failure_context)))
    reviewed_bundles=Dict{String,Dict{String,Any}}()
    for fp in excluded
        digest=get(failed[fp],"bundle_sha256","")
        isempty(digest) || (get!(reviewed_bundles,fp,Dict{String,Any}())[digest]="")
    end
    ledger=joinpath(root,"l5_fidelity3_nominations.toml")
    if isfile(ledger)
        records=TOML.parsefile(ledger)
        scope=get(get(records,"reviewed_exports",Dict()),l5_review_scope(context),Dict())
        for (fp,archives) in scope
            merge!(get!(reviewed_bundles,fp,Dict{String,Any}()),archives)
        end
    end
    spec=Dict{String,Any}("schema"=>1,"checkpoint"=>state["directory"],"libraries"=>libraries,
        "requests"=>model_request_record.(sampled),"tier1"=>ids,"automatic"=>automatic,"backend"=>backend,
        "rejected"=>rejected,"tier2_contract_version"=>6,
        "verification_context"=>context,
        "tier2_limit"=>parse(Int,get(ENV,"FUSIONCONCEPT_L5_TIER2_MAX","2")))
    phase_cap=.6budget_s
    cap=parse(Float64,get(ENV,"FUSIONCONCEPT_L5_CANDIDATE_BUDGET_S",string(phase_cap)))
    isfinite(cap) && cap>0 || throw(ArgumentError("finite positive Tier 2 candidate budget required"))
    # A retry may have a different wall budget. Bind the directory to the
    # scientific inputs, and charge prior time to the new per-slot limits.
    snapshot=F.discovery_contract_digest(merge(spec,Dict("lineage"=>summary["candidate_lineage"])))
    spec["candidate_budget_s"]=min(cap,phase_cap)
    output=mkpath(joinpath(state["directory"],"l5_verification",first(snapshot,16)))
    saved=joinpath(output,"collaboration.toml")
    previous=isfile(saved) ? TOML.parsefile(saved) : Dict()
    reused=get(previous,"complete",false) && all(("tier1","tier2","sampling")) do name
        dir=joinpath(output,name)
        saved_phase=campaign_l5_phase_receipt(dir)
        saved_phase["complete"] && campaign_l5_phase_evidence_present(dir,saved_phase;preheat_anchors=get(preheat_anchors,name,Dict()))
    end
    timed_out=false
    wait_s=0.
    worker_exit=0
    if !reused
        specification=joinpath(output,"adaptive-spec.toml")
        atomic_toml(specification,merge(spec,Dict("preheat_anchors"=>preheat_anchors,"output"=>output,"budget_s"=>budget_s,"tier2_reviewed_bundles"=>reviewed_bundles,
            "deadline"=>time()+max(0.,budget_s-elapsed()),"attachments"=>attachments)))
        script=joinpath(@__DIR__,"..","export_stage75_hifi.jl")
        project=dirname(dirname(@__DIR__))
        # Cold, offline workers cannot amortize LLVM optimization across
        # invocations. Keep the same arithmetic and charge all JIT time.
        opt=Base.JLOptions().use_compiled_modules==0 ? "-O0" : "-O1"
        command=`$(Base.julia_cmd()) --project=$project --startup-file=no --threads=$(Threads.nthreads()) $opt $script --adaptive-spec=$specification`
        command=addenv(command,"OPENBLAS_NUM_THREADS"=>"1")
        open(joinpath(output,"backend.log"),"a") do io
            process=run(pipeline(ignorestatus(command);stdout=io,stderr=io);wait=false)
            waiting=time_ns()
            while process_running(process)
                remaining_wait=budget_s-elapsed()
                remaining_wait>0 || break
                interval=min(60.0,max(.01,remaining_wait))
                timedwait(()->process_exited(process),interval;pollint=min(.05,interval))==:ok && break
                on_wait===nothing || on_wait()
            end
            wait_s=(time_ns()-waiting)/1e9
            timed_out=process_running(process)
            if timed_out
                kill(process,Base.SIGTERM)
                if timedwait(()->process_exited(process),10.0;pollint=.05)==:timed_out
                    kill(process,Base.SIGKILL)
                    timedwait(()->process_exited(process),10.0;pollint=.05)
                end
            end
            worker_exit=-9
            if process_exited(process)
                wait(process)
                worker_exit=process.exitcode
            end
        end
    end
    phase1=joinpath(output,"tier1")
    phase2=joinpath(output,"tier2")
    phase_sample=joinpath(output,"sampling")
    α,hifi,sampling=campaign_l5_phase_receipt.((phase1,phase2,phase_sample))
    campaign_l5_context(first(libraries))==context || throw(ArgumentError("library changed during verification"))
    campaign_l5_phase_evidence_present(phase2,hifi) || throw(ArgumentError("Tier 2 evidence changed"))
    nominations=campaign_l5_nominations!(root,summary,phase2,hifi["records"];library=first(libraries),context,diagnostics=get(hifi,"diagnostic_candidates",String[]))
    campaign_l5_record_tier2_failures!(root,hifi["records"];context=failure_context)
    compiled=joinpath(phase_sample,"verified","compiled")
    folder=mkpath(joinpath(output,"attachments"))
    for (phase,result) in ((phase1,α),(phase2,hifi)), row in result["records"], id in get(row,"attachment_ids",[])
        source=joinpath(phase,"verified","attachments",id*".toml")
        target=joinpath(folder,id*".toml")
        isfile(source) || continue
        isfile(target) && read(target)!=read(source) && throw(ArgumentError("conflicting tier attachment $id"))
        isfile(target) || cp(source,target)
    end
    atomic_toml(joinpath(output,"l5_verification_results.toml"),
        Dict("records"=>[α["records"];hifi["records"]],"oracle_samples"=>Any[]))
    available=sampling["complete"] && isdir(compiled) ? filter(endswith(".toml"),readdir(compiled;join=true)) : String[]
    staged=get(ENV,"FUSIONCONCEPT_L5_AUTO_STAGE","1")=="0" ? String[] :
        stage_l5_drafts(state,output,snapshot,demand;compiled_files=available,
            compile_report=joinpath(phase_sample,"verified","l5_oracle_compile_report.toml"))
    coverage=l5_gain_coverage(summary,hifi["records"])
    if reused
        metrics=previous
        metrics["l5_subprocesses"]=0
    else
        rows=hifi["records"]
        seconds_l5=elapsed()
        pool_seconds=search_seconds!==nothing && search_seconds>0 ? Float64(search_seconds) :
            max(0.,time()-mtime(joinpath(state["directory"],"mission.toml"))-seconds_l5)
        timeouts=max(Int(timed_out),count(r->r["timed_out"],(α,hifi,sampling)))
        metrics=Dict{String,Any}("l5_mode"=>"adaptive","l5_subprocesses"=>1,
            "l5_worker_exit_code"=>worker_exit,
            "complete"=>worker_exit==0 && !timed_out && all(r->r["complete"],(α,hifi,sampling)),
            "l5_tier1_screened"=>count(r->r["status"]=="screened",α["records"]),
            "l5_tier1_vetoed"=>count(r->get(r,"orbit_vetoed",false),α["records"]),
            "l5_tier2_reviewed"=>count(r->r["status"]=="computed",rows),
            "l5_tier2_reference_envelope_used"=>count(r->r["status"]=="computed" && haskey(r,"envelope_sha256"),rows),
            "l5_tier2_engineering_vetoes"=>count(r->!isempty(get(r,"engineering_vetoes",[])),rows),
            "l5_tier3_nominated_count"=>length(nominations),"l5_tier3_nominated_ids"=>nominations,
            "l5_total_wall_seconds"=>seconds_l5,"l5_wall_time_fraction"=>seconds_l5/(seconds_l5+pool_seconds),
            "tier1_candidates"=>ids,"tier2_candidates"=>get(hifi,"priority_candidates",String[]),
            "l5_phase_timeouts"=>timeouts)
    end
    metrics["l5_gain_coverage"]=coverage
    metrics["l5_tier2_best_Q_eng"]=l5_single_task_max(coverage,"formal")
    metrics["l5_tier2_best_Q_eng_diagnostic"]=l5_single_task_max(coverage,"diagnostic")
    metrics["l5_worker_wait_s"]=wait_s
    metrics["l5_tier2_counts"]=l5_cost_counts(hifi;reused)
    metrics["l5_comparison"]=l5_comparison_metrics(hifi)
    book=joinpath(root,"l5_fidelity3_nominations.toml")
    if isfile(book)
        exports=get(TOML.parsefile(book),"reviewed_exports",Dict())
        metrics["l5_repetition"]=l5_repetition_metrics(get(exports,l5_review_scope(context),Dict()))
    end
    for (key,prefix) in (("l5_auto_sol_cards_staged","l5_edge_burn_sol"),
            ("l5_auto_gk_cards_staged","l5_gyrokinetic_transport"))
        metrics[key]=max(get(metrics,key,0),count(f->startswith(f,prefix),staged))
    end
    atomic_toml(saved,metrics)
    (;metrics,output,snapshot)
end

"""Report actual review coverage separately from the registered target cohort."""
function l5_gain_coverage(summary,rows)
    F=FusionConceptStage01
    lineage=Dict(r["id"]=>r for r in summary["candidate_lineage"])
    targets=get(get(summary,"mission",Dict()),"budget",length(lineage))
    targets>=length(lineage) || throw(ArgumentError("fewer registered targets than candidate rows"))
    applicability=count(l5_hardware_trial,values(lineage))
    by_task=Dict{String,Any}()
    formal=full=0
    for r in rows
        response=get(get(r,"coupled_burn_source_comparison",Dict()),"window_differences",Dict())
        key=get(response,"mainline_task_sha256","unknown")
        group=get!(by_task,key,Dict("formal"=>Dict{String,Float64}(),"diagnostic"=>Dict{String,Float64}()))
        get(r,"status","")=="computed" || continue
        id=r["id"]
        d=get(r,"Q_eng_diagnostic",nothing)
        F.finite_concept_value(d) && (group["diagnostic"][id]=d)
        key!="unknown" && haskey(lineage,id) && l5_hardware_trial(lineage[id]) &&
            get(r,"envelope_provenance","")=="explicit_l5_verification" &&
            get(r,"declared_window_matches_review",false) && get(r,"mainline_l5_roundtrip_passed",false) &&
            get(r,"all_seven_components_computed",false) || continue
        full+=1
        q=get(r,"Q_eng",nothing)
        get(r,"steady_or_cycle_closure_established",false) &&
            get(r,"reactor_operating_regime","") in ("steady","closed_cycle") &&
            get(r,"Q_eng_status","")=="computed" && F.finite_concept_value(q) || continue
        m=get(get(r,"reactor_operation_evidence",Dict()),"electric_inventory",Dict())
        all(k->F.finite_concept_value(get(m,k,nothing)),("gross_J","recirculating_J","finite_net_J")) || continue
        loads=get(m,"loads_J",Dict())
        isempty(loads) && continue
        g,l=m["gross_J"],m["recirculating_J"]
        g>=0 && l>0 && all(x->F.finite_concept_value(x)&&x>=0,values(loads)) &&
            isapprox(l,sum(values(loads));rtol=1e-12) &&
            isapprox(m["finite_net_J"],g-l;rtol=1e-12,atol=16eps(max(l,g))) &&
            isapprox(q,(g-l)/l;rtol=1e-12,atol=16eps(max(1.,abs(q)))) || continue
        group["formal"][id]=q
        formal+=1
    end
    ratio(n,d)=iszero(d) ? "unavailable" : n/d
    Dict("registered_targets"=>targets,"declared_eligible"=>applicability,"entered"=>length(rows),
        "matched_full_window"=>full,"closed_and_metered"=>formal,
        "per_target"=>ratio(formal,targets),"per_declared_eligible"=>ratio(formal,applicability),
        "per_entered"=>ratio(formal,length(rows)),"by_observed_task"=>by_task,
        "scope"=>"explicit hardware with no recorded hard obstacle; no assumption of model validity outside reviewed cases")
end

function l5_single_task_max(coverage,kind)
    groups=coverage["by_observed_task"]
    length(groups)==1 && !haskey(groups,"unknown") || return "unknown"
    observed=only(values(groups))[kind]
    isempty(observed) ? "unknown" : maximum(values(observed))
end

function l5_repetition_metrics(scope)
    total=unique_solves=diagnostics=legacy=0
    for group in values(scope),entry in values(group)
        events=get(entry,"executions",Dict())
        if isempty(events)
            legacy+=1
            continue
        end
        total+=length(events)
        diagnostics+=count(e->get(e,"diagnostic_only",false),values(events))
        unique_solves+=1
    end
    Dict("scope"=>"archived Tier 2 solves in the current solver environment, by effective physics and task",
        "completed"=>total,"unique"=>unique_solves,"duplicate"=>total-unique_solves,
        "duplicate_fraction"=>total>0 ? (total-unique_solves)/total : "unavailable",
        "diagnostic_only"=>diagnostics,"unmetered_legacy_keys"=>legacy)
end

"""Signed differences for the observed interval, grouped by actual mission and window.
Keep finite electric meters separate from certified engineering gains."""
function l5_paired_meters(r,c)
    diff=get(c,"window_differences",Dict())
    window=get(diff,"l5_window",Dict())
    duration=get(c,"window_duration_s",nothing)
    task=get(diff,"mainline_task_sha256",nothing)
    start,stop=get(window,"start_s",nothing),get(window,"end_s",nothing)
    number(x)=x isa Real && !(x isa Bool) && isfinite(x)
    gap(msg)=Dict{String,Any}("status"=>"unavailable","reason"=>msg)
    get(get(c,"original_shell_fuel_input",Dict()),"same_task_inputs_verified",false)===true ||
        return gap("unmatched inputs")
    task isa String && !isempty(task) && all(number,(duration,start,stop)) && duration>0 &&
        isapprox(stop-start,duration;rtol=1e-12,atol=4eps(max(abs(start),abs(stop)))) ||
        return gap("missing common task or clocks")
    values=Dict{String,Any}()
    function record(name,unit,delta)
        xs=delta isa AbstractVector ? delta : [delta]
        isempty(xs) || !all(number,xs) || (values[name]=Dict("unit"=>unit,"signed"=>xs,"maximum_absolute"=>maximum(abs,xs)))
    end
    record("release","J",get(c,"mainline_minus_l5_release_J",nothing))
    record("neutron_rate","1/s",get(c,"mainline_minus_l5_neutron_s",nothing))
    profile=get(diff,"reaction_profile",Dict())
    get(profile,"status","")=="computed" && record("shell_reaction_rate","1/s",profile["mainline_minus_l5"])
    alpha=get(diff,"alpha_profile",Dict())
    if get(alpha,"status","")=="computed"
        for (channel,energy) in alpha["mainline_minus_l5"]
            record("alpha_"*channel,"J",energy)
        end
    end
    for (key,f) in get(get(diff,"dynamic_inventory",Dict()),"fields",Dict())
        record(key*"_change",f["unit"],f["mainline_minus_l5_change"])
    end
    for key in ("rf","end_rf")
        port=get(diff,key,nothing)
        port isa AbstractDict && record(key*"_incident","J",get(port,"mainline_minus_l5_incident_J",nothing))
    end
    for (k,v) in get(diff,"declared_mainline_minus_l5_W",Dict())
        record(k,"W",v)
    end
    services=get(diff,"service_comparison",Dict())
    unpaired=Dict{String,Any}()
    if get(services,"status","") in ("paired","partial")
        for (k,v) in services["mainline_minus_l5_J"]
            record("service_"*k,"J",v)
        end
        for k in ("mainline_only_J","l5_only_J")
            unpaired[k]=services[k]
        end
    end
    a=get(diff,"mainline_finite_electric",Dict())
    b=get(get(r,"reactor_operation_evidence",Dict()),"electric_inventory",Dict())
    for (x,y) in (("gross_electric_output_J","gross_J"),("recirculating_input_J","recirculating_J"),
            ("net_electric_output_J","finite_net_J"))
        if number(get(a,x,nothing)) && number(get(b,y,nothing))
            record("window_"*x,"J",a[x]-b[y])
        end
    end
    main=get(diff,"mainline_Q_eng",Dict())
    if get(main,"status","")=="computed" && get(r,"Q_eng_status","")=="computed" &&
            get(r,"declared_window_matches_review",false) && get(r,"steady_or_cycle_closure_established",false) &&
            number(get(main,"value",nothing)) && number(get(r,"Q_eng",nothing))
        record("Q_eng","1",main["value"]-r["Q_eng"])
    end
    Dict{String,Any}("status"=>"paired","task_sha256"=>task,"start_s"=>start,"end_s"=>stop,
        "convention"=>"mainline minus L5; finite electric differences are diagnostic", "differences"=>values,
        "unpaired_services"=>unpaired,"service_status"=>get(services,"status","unavailable"))
end

function l5_error_distributions(observations)
    groups=Dict{String,Any}()
    for r in values(observations)
        p=r["paired"]
        get(p,"status","")=="paired" || continue
        key=join((p["task_sha256"],p["start_s"],p["end_s"]),"@")
        group=get!(groups,key,Dict{String,Any}())
        for (id,v) in p["differences"]
            d=get!(group,id,Dict{String,Any}("unit"=>v["unit"],"absolute"=>Float64[]))
            d["unit"]==v["unit"] || throw(ArgumentError("inconsistent paired meter units"))
            append!(d["absolute"],abs.(v["signed"]))
        end
    end
    for group in values(groups),d in values(group)
        sample=sort!(d["absolute"])
        n=length(sample)
        d["count"]=n
        d["maximum"]=last(sample)
        d["p50_nearest_rank"]=sample[cld(n,2)]
        d["p95_nearest_rank"]=sample[cld(95n,100)]
    end
    groups
end

function l5_comparison_metrics(phase)
    measured=Dict{String,Any}()
    for r in phase["records"]
        r["status"]=="computed" || continue
        c=get(r,"coupled_burn_source_comparison",Dict())
        get(c,"status","")=="computed" || continue
        inv=get(get(c,"window_differences",Dict()),"dynamic_inventory",Dict())
        source=get(c,"original_shell_fuel_input",Dict())
        haskey(measured,r["id"]) && throw(ArgumentError("repeated candidate id in one L5 phase"))
        measured[r["id"]]=Dict("bundle"=>get(r,"bundle_sha256","unavailable"),"paired"=>l5_paired_meters(r,c),
            "same_task_inputs"=>get(source,"same_task_inputs_verified",false),
            "window_s"=>get(c,"window_duration_s","unavailable"),
            "power_error"=>get(c,"relative_fusion_power_difference","unavailable"),
            "inventory_error"=>get(inv,"relative_inventory_error","unavailable"),
            "matched"=>get(c,"passed",false),"full_review"=>get(r,"mainline_l5_roundtrip_passed",false))
    end
    Dict("matched_windows"=>count(r->r["matched"],values(measured)),
        "full_reviews"=>count(r->r["full_review"],values(measured)),"observations"=>measured,
        "absolute_error_by_task_window"=>l5_error_distributions(measured))
end

function l5_cost_counts(phase;reused=false)
    rows=phase["records"]
    timeout(r)=occursin("budget exceeded",lowercase(get(r,"reason","")))
    veto(r)=!isempty(get(r,"engineering_vetoes",[]))
    history=get(phase,"previous_failures",[])
    Dict("computed"=>count(r->r["status"]=="computed",rows),
        "timed_out"=>count(timeout,rows),"prior_timeouts"=>count(timeout,history),
        "attempts_with_known_timeout"=>count(timeout,rows)+count(timeout,history),
        "physical_failure"=>count(r->veto(r) || get(r,"orbit_vetoed",false) ||
            !isempty(get(r,"reference_installation_violations",[])),rows),
        "engineering_veto"=>count(veto,rows),
        "evidence_gap"=>count(r->!timeout(r) && !veto(r) && !get(r,"mainline_l5_roundtrip_passed",false),rows),
        "retained"=>reused ? length(rows) : get(phase,"retained_count","unknown"),
        "attempted"=>reused ? 0 : get(phase,"attempted_count","unknown"))
end
