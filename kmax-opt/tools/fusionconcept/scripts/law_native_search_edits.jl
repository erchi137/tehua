# The retained graph uses the same typed Candidate as the conserved semantic
# editor. Its physical task and solver settings live alongside the hypergraph.
function constructed_native_edit_parent_equal(parent,saved,prior)
    semantic_edit_graph_equal(saved,parent) && return true
    construction=get(prior,"construction",Dict())
    solver=prior["solver"]
    init=get(construction,"consistent_initialization",Dict())
    get(construction,"status","")=="constructed" && get(init,"status","")=="converged" &&
        get(solver,"trajectory_initial_rate_known",false)===true || return false
    F.initial_state(saved)==get(solver,"trajectory_initial_state",nothing) &&
        F.initial_rate(saved)==get(solver,"trajectory_initial_rate",nothing) || return false
    # Construction updates only named state ports in place. Verify their
    # actual values against the solve and compare the rest of the graph.
    derived=Set{String}(get(construction,"reinitialized_constrained_initial_value_states",[]))
    projected=Set{String}(get(init,"projected_differential_state_ids",[]))
    current=get(construction,"initial_current_continuity_compatible_construction",Dict())
    if get(current,"status","")=="constructed"
        push!(projected,current["current_state_id"])
    end
    initialized=deepcopy(parent)
    for block in F.state_index(parent).blocks
        id=block.operator_id
        solved_value=id in derived || id in projected ||
            (block.role==:algebraic && id in init["algebraic_state_values_solved"])
        solved_rate=block.role==:differential && id in init["differential_state_values_held_fixed"]
        for (port,permitted) in (("value",solved_value),("rate",solved_rate))
            permitted || continue
            node=get(saved.operators,id,nothing)
            node!==nothing && haskey(node.outputs,port) && node.outputs[port].value!==nothing || return false
            F.Solvers.set_construction_state_port!(initialized,id,port,node.outputs[port].value)
        end
    end
    semantic_edit_graph_equal(saved,initialized)
end

function native_edit_parent_scope(raw, prior, compiled)
    get(prior,"input_declaration_snapshot",nothing)==raw ||
        throw(ArgumentError("native parent declaration differs from the evaluated input"))
    expected=compiled.report["input_dependency_sha256"]["base_config"]
    get(get(prior,"input_dependency_sha256",Dict()),"base_config",nothing)==expected ||
        throw(ArgumentError("native parent lacks a matching evaluated base configuration digest"))
    parent=compiled.candidate
    saved=F.IR.candidate_from_dict(prior["candidate_graph"])
    saved.id==parent.id && constructed_native_edit_parent_equal(parent,saved,prior) ||
        throw(ArgumentError("native parent differs from the evaluated typed graph"))
    account=prior["native_spatial_account"]
    complete=account["capabilities"]["full_evaluation"]
    objective=get(ENV,"FUSIONCONCEPT_DIAGNOSTIC_OBJECTIVE","")
    if isempty(objective)
        complete["status"]=="computed_for_declared_task" ||
            throw(ArgumentError("native parent lacks complete declared task evaluation: "*join(complete["gaps"],", ")))
        return Dict("evaluation_scope"=>"complete_declared_task","diagnostic_only"=>false)
    end
    objective=="fusion_Q" || throw(ArgumentError("unsupported native diagnostic objective $objective"))
    tasks=[op.metadata["native_objective_task"] for op in values(parent.operators)
           if haskey(op.metadata,"native_objective_task")]
    length(tasks)==1 || throw(ArgumentError("native parent needs exactly one declared objective task"))
    task=only(tasks)
    get(task,"search_metric",nothing)==objective || throw(ArgumentError("native diagnostic metric differs from declared task"))
    contract=task["fusion_q"]
    goal=get(account["objectives"]["objectives"],objective,Dict())
    q=get(account["system_energy"],"fusion_q",Dict())
    get(q,"status","")=="computed" || throw(ArgumentError(
        "native diagnostic Q is unavailable: "*get(q,"reason","no computed fusion energy account")))
    solver=prior["solver"]
    steps=get(solver,"requested_steps",0)
    window=get(q,"window",Dict())
    start,dt=solver["trajectory_initial_time_s"],solver["dt_s"]
    same_time(a,b)=isapprox(a,b;rtol=1e-10,atol=1e-15)
    get(solver,"status","")=="converged" && steps>0 && get(solver,"completed_steps",0)==steps &&
        get(window,"accepted_steps",0)==steps && length(prior["implicit_trajectory"])==steps && dt>0 &&
        all(same_time(measured[key],value) for measured in (window,contract)
            for (key,value) in (("start_s",start),("end_s",start+dt*steps))) ||
        throw(ArgumentError("native diagnostic needs the complete declared time window"))
    get(goal,"required",false)===true && get(goal,"metric",nothing)==objective &&
        goal["threshold"]==contract["target"] && goal["comparison"]==">=" && goal["unit"]=="1" &&
        get(goal,"status","") in ("met","not_met","borderline") &&
        !isempty(get(q,"drive_contributions",[])) && !isempty(get(q,"reactions",Dict())) &&
        isfinite(q["value"]) && isapprox(goal["value"],q["value"];rtol=16eps(Float64),atol=0) &&
        isfinite(q["fusion_yield_J"]) && q["fusion_yield_J"]>=0 &&
        isfinite(q["external_drive_J"]) && q["external_drive_J"]>get(q,"effective_input_resolution_J",0) &&
        isapprox(q["value"],q["fusion_yield_J"]/q["external_drive_J"]) ||
        throw(ArgumentError("native diagnostic objective lacks a finite resolved fusion energy account"))
    Dict("evaluation_scope"=>"diagnostic_objective_only","diagnostic_only"=>true,
         "diagnostic_objective"=>objective,"parent_objective_value"=>q["value"],
         "parent_full_evaluation"=>complete["status"],"parent_full_evaluation_gaps"=>complete["gaps"])
end

function native_choice(match)
    # The physical sites include typed endpoints, cell indices or control states.
    # Arrays of parameter alternatives and descriptive evidence do not identify a site.
    fields=[(String(k),getproperty(match,k)) for k in propertynames(match)
            if k!=:evidence && !startswith(String(k),"choices_")]
    signature=repr(fields)
    Dict("layer"=>match.layer,"process"=>match.rule,"port"=>match.rule,
         "new_source"=>bytes2hex(sha256(signature)),"matched_site"=>signature,"compute_lane"=>"structure")
end

function persist_native_graph(path, declaration)
    # A cancelled attempt can leave its companion graph behind. Only reuse
    # an identical declaration. Publish a completely written file atomically.
    if ispath(path)
        TOML.parsefile(path)==declaration || error("conflicting native edit artifact at $path")
        return
    end
    mktemp(dirname(abspath(path))) do temporary,io
        TOML.print(io,declaration;sorted=true)
        close(io)
        mv(temporary,path)
    end
end

function edit_native_search_graph(input,raw,prior,out,decision,seed,usage,suppressed,visited)
    compiled=F.load_semantic_candidate(input)
    parent=compiled.candidate
    scope=native_edit_parent_scope(raw,prior,compiled)
    choices=[(match=m,info=native_choice(m)) for m in F.part05_rule_matches(parent) if !(m.layer in suppressed)]
    filter!(choices) do c
        info=c.info
        !((info["process"],info["port"],info["new_source"]) in visited)
    end
    sort!(choices;by=c->(c.info["layer"],c.info["process"],c.info["new_source"]))
    available=[c.info for c in choices]
    excluded=Dict{String,Any}[]
    id=splitext(basename(out))[1]
    rng=MersenneTwister(parse(Int,seed))
    edit_counts=completed_edit_counts()
    coverage(c)=(usage[c.match.layer],get(edit_counts,c.info["port"],0))
    while !isempty(choices)
        lowest=minimum(coverage,choices)
        eligible=findall(c->coverage(c)==lowest,choices)
        chosen=popat!(choices,rand(rng,eligible))
        child=try
            candidate=F.part05_apply_rule(parent,chosen.match;rng,child_id=id)
            F.IR.attached_closure_contracts(candidate)
            candidate
        catch err
            err isa Union{ArgumentError,F.SemanticAssemblyError} || rethrow()
            code=err isa F.SemanticAssemblyError ? err.code : "incompatible_native_edit"
            push!(excluded,merge(chosen.info,Dict("code"=>code,"reason"=>sprint(showerror,err))))
            continue
        end
        base=splitext(out)[1]*".native.toml"
        # Preserve every non-graph table, including the task's meters and
        # constraints. The emitted base already contains the compiled overlays.
        graph=merge(compiled.configuration,F.IR.candidate_dict(child))
        wrapper=merge(raw,Dict("semantic_graph"=>Dict("candidate_id"=>id,"candidate_name"=>child.name,
            "edit_description"=>child.edit_description,"base_config"=>basename(base),
            "retain_attached_closure_contracts"=>true)))
        restored=mktempdir(dirname(abspath(out))) do stage
            persist_native_graph(joinpath(stage,basename(base)),graph)
            staged=joinpath(stage,basename(out))
            persist_native_graph(staged,wrapper)
            restored=F.load_semantic_candidate(staged)
            semantic_edit_graph_equal(child,restored.candidate) ||
                error("serialized native edit differs from the typed candidate")
            restored
        end
        persist_native_graph(base,graph)
        persist_native_graph(out,wrapper)
        choice=chosen.info
        selection=Dict("selected"=>choice,"opportunities"=>available,"excluded"=>excluded,
            "basis"=>"least attempted eligible layer and rule, seeded choice of a typed native graph site")
        persist_native_graph(splitext(out)[1]*".selection.toml",selection)
        details=merge(scope,choice,Dict("rule"=>chosen.match.rule,"old_source"=>"parent graph","rejected_edits"=>excluded,
            "task_scope"=>"verify_physical_scope","physical_edit"=>child.edit_description,
            "native_base"=>basename(base),"native_base_sha256"=>bytes2hex(sha256(read(base))),
            "parent_structure"=>F.IR.structural_identity(parent),"child_structure"=>F.IR.structural_identity(restored.candidate)))
        persist_native_graph(decision,details)
        return
    end
    throw(F.SemanticAssemblyError("no_legal_semantic_edit","search",
        "no untried native graph edit with executable closure contracts",Dict{String,Any}("rejected"=>excluded)))
end
