"""Check a requested diagnostic against the evaluated parent and its declared task."""
function evaluated_diagnostic_parent(task, report, prior, raw, objective_id)
    isempty(objective_id) && return false
    get(task,"diagnostic_objective","")==objective_id || return false
    F.IR.system_uses_fusion_q(task) && return false
    get(prior,"input_declaration_snapshot",nothing)==raw || return false
    objective_id in get(task,"required_objectives",[]) || return false
    objective=get(get(get(report,"objectives",Dict()),"objectives",Dict()),objective_id,Dict())
    get(objective,"required",false)===true && get(objective,"status","") in ("met","not_met","borderline") || return false
    all(k->get(objective,k,nothing) isa Real && !(objective[k] isa Bool) && isfinite(objective[k]),
        ("value","margin","threshold")) || return false
    evidence=get(get(get(report,"capabilities",Dict()),"full_evaluation",Dict()),"checked_evidence",Dict())
    all(k->get(evidence,k,false)===true, ("cycle","engineering","assumptions_uncertainty","boundary_ownership",
        "account_coverage","objectives","attribution","provenance","material","stability","applicability")) || return false
    evaluation=get(report["capabilities"],"full_evaluation",Dict())
    allowed_gaps=("no defined energy gain task","defined gain or useful net boundary accounting is unavailable")
    all(gap->gap in allowed_gaps,get(evaluation,"gaps",[])) || return false
    energy=get(report,"system_energy",Dict())
    get(energy,"status","")=="computed" && get(get(energy,"useful_boundary",Dict()),"status","")=="computed"
end

"""Generate channel-off counterfactuals only for declared, direct prescribed heat deposits."""
function prescribed_deposition_shutoffs(raw)
    sem=raw["semantic"]
    task=sem["physical_task"]
    ids=get(task,"controlled_deposition_boundaries",[])
    isempty(ids) && return NamedTuple[]
    variants=NamedTuple[]
    boundaries=Dict(b["id"]=>b for b in sem["boundaries"])
    parameters=Dict(p["id"]=>p for p in sem["parameters"])
    stores=Dict(s["id"]=>s for s in sem["stores"])
    processes=get(sem,"conserved_processes",[])
    for (i,p) in enumerate(processes)
        id=get(p,"boundary_id","")
        id in ids && get(p,"balance_kind","")=="external_boundary" || continue
        count(process->get(process,"boundary_id","")==id,processes)==1 || continue
        contributions=get(p,"contributions",[])
        length(contributions)==1 || continue
        sink=only(contributions)
        store=get(stores,get(sink,"store",""),Dict())
        get(sink,"unit","")=="1" && get(sink,"coefficient",0)==1 &&
            get(store,"quantity","")=="energy" && get(store,"unit","")=="J" || continue
        get(get(task,"boundary_categories",Dict()),id,"")=="heat" &&
            get(get(task,"boundary_uses",Dict()),id,"")=="input" || continue
        boundary=get(boundaries,id,Dict())
        get(boundary,"exchange_type","")=="power" && get(boundary,"sign",0)<0 || continue
        expr=get(p,"expression",Dict())
        nodes=get(expr,"nodes",Dict())
        length(nodes)==1 || continue
        node=get(nodes,get(expr,"root",""),Dict())
        get(node,"op","")=="scale" && get(node,"unit","")=="W" && get(node,"shape","")=="scalar" &&
            get(node,"factor",1)==1 || continue
        args=get(node,"args",[])
        length(args)==1 && startswith(only(args),"\$") || continue
        ref=get(get(p,"inputs",Dict()),only(args)[2:end],"")
        startswith(ref,"parameter:") || continue
        parameter=get(parameters,ref[11:end],Dict())
        get(parameter,"unit","")=="W" && get(parameter,"shape","")=="scalar" || continue
        value=get(parameter,"value",nothing)
        value isa Real && !(value isa Bool) && isfinite(value) && value>0 || continue
        child=deepcopy(raw)
        child_process=child["semantic"]["conserved_processes"][i]
        child_process["expression"]["nodes"][expr["root"]]["factor"]=0.0
        push!(variants,(child=child,process=String(p["id"]),port="prescribed_deposition_shutoff",
                        source=String(id)*"=off"))
    end
    variants
end
