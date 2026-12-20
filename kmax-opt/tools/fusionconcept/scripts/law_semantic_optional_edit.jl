using FusionConceptStage01, TOML, Random
isdefined(@__MODULE__, :F) || (const F=FusionConceptStage01)
isdefined(@__MODULE__, :save_rejected_thermal) || include("law_semantic_rejected_transfer.jl")

function optional_transfer_choices(root,raw,comp,affected,visited,out; rejected_offset=0)
    orig=Dict(String(x["id"])=>x for x in get(root["semantic"],"conserved_processes",[]))
    actual=Dict(String(x["id"])=>x for x in get(raw["semantic"],"conserved_processes",[]))
    isempty(setdiff(keys(actual),keys(orig))) && return NamedTuple[],Dict{String,Any}[]
    all(id->haskey(actual,id) && actual[id]==orig[id],keys(orig)) || return NamedTuple[],Dict{String,Any}[]
    base_required=root["semantic"]["physical_task"]["system_energy_contract"]["required_contributions"]
    required=raw["semantic"]["physical_task"]["system_energy_contract"]["required_contributions"]
    all(x->x in required,base_required) || return NamedTuple[],Dict{String,Any}[]
    function otherinputs(p)
        Dict(k=>v for (k,v) in p.inputs if !(k in ("temperature_from","temperature_to")))
    end
    function inputvalues(p,model)
        Dict(k=>(startswith(v,"parameter:") && haskey(model.parameters,v[11:end]) ? model.parameters[v[11:end]].value : v)
             for (k,v) in otherinputs(p))
    end
    choices=NamedTuple[];rejected=Dict{String,Any}[]
    for id in sort!(collect(setdiff(Set(keys(actual)),Set(keys(orig)))))
        p=comp.model.conserved_processes[id]
        p.balance_kind=="internal_exchange" && isempty(p.expression) && length(p.contributions)==2 || continue
        sort([x.coefficient for x in p.contributions])==[-1.0,1.0] || continue
        all(x->haskey(comp.model.stores,x.store_id) && comp.model.stores[x.store_id].thermal,p.contributions) || continue
        removed=[id*":"*x.store_id for x in p.contributions]
        all(x->x in required && !(x in base_required),removed) || continue
        oldpair=Set(x.store_id for x in p.contributions)
        midraw=deepcopy(raw);sem=midraw["semantic"]
        filter!(x->x["id"]!=id,sem["conserved_processes"])
        sem["physical_task"]["system_energy_contract"]["required_contributions"]=[x for x in required if !(x in removed)]
        mid=F.lower_semantic_model(midraw)
        relevant=any(x->x in affected,oldpair)
        if !((id,"remove_optional_transfer","absent") in visited)
            push!(choices,(kind="remove",old=id,source="absent",midraw=midraw,mid=mid,match=nothing,relevant=relevant))
        end
        oldvalues=inputvalues(p,comp.model)
        for match in F.IR.semantic_thermal_transfer_matches(mid)
            replacement=mid.model.conserved_processes[match.donor]
            same=Set((match.from_store,match.to_store))==oldpair
            same && inputvalues(replacement,mid.model)==oldvalues && continue
            source=match.donor*":"*match.from_store*"->"*match.to_store
            (id,"replace_optional_transfer",source) in visited && continue
            try
                F.IR.semantic_insert_thermal_transfer(mid,match;child_id="optional_compatibility_probe")
            catch err
                err isa Union{ArgumentError,F.SemanticAssemblyError,DimensionMismatch} || rethrow()
                rejected_path=splitext(out)[1]*".rejected-$(rejected_offset+length(rejected)+1).toml"
                save_rejected_thermal(midraw,mid.model,match,rejected_path)
                failure=Dict{String,Any}("process"=>id,"source"=>source,
                    "input_path"=>abspath(rejected_path),
                    "code"=>(err isa F.SemanticAssemblyError ? err.code : "incompatible_structure"),
                    "reason"=>sprint(showerror,err))
                if err isa F.SemanticAssemblyError && haskey(err.details,"observations")
                    failure["selection_diagnostics"]=Dict("observations"=>err.details["observations"])
                end
                push!(rejected,failure)
                continue
            end
            isrelevant=relevant || match.from_store in affected || match.to_store in affected
            push!(choices,(kind="replace",old=id,source=source,midraw=midraw,mid=mid,match=match,relevant=isrelevant))
        end
    end
    return choices,rejected
end

function materialize_optional_transfer(chosen,comp,out)
    newraw=chosen.midraw;sem=newraw["semantic"];added=""
    if chosen.kind=="replace"
        mid=chosen.mid;match=chosen.match;child=F.IR.semantic_insert_thermal_transfer(mid,match;child_id=splitext(basename(out))[1])
        ids=setdiff(Set(keys(child.conserved_processes)),Set(keys(mid.model.conserved_processes)))
        length(ids)==1 || error("replacement did not add one compatible transfer")
        added=only(ids);process=child.conserved_processes[added]
        donor=only(filter(x->x["id"]==match.donor,sem["conserved_processes"]))
        entry=deepcopy(donor);entry["id"]=added;entry["inputs"]=copy(process.inputs)
        entry["contributions"]=[Dict("store"=>c.store_id,"coefficient"=>c.coefficient,"unit"=>c.coefficient_unit) for c in process.contributions]
        push!(sem["conserved_processes"],entry)
        sem["physical_task"]["system_energy_contract"]["required_contributions"]=child.physical_task["system_energy_contract"]["required_contributions"]
    end
    childid=splitext(basename(out))[1];newraw["candidate"]["id"]=childid;sem["model_id"]=childid
    rebuilt=F.lower_semantic_model(newraw);key=F.IR.structural_identity(rebuilt.candidate);parentkey=F.IR.structural_identity(comp.candidate)
    key!=parentkey || error("optional operation did not change the physical graph")
    port=chosen.kind=="remove" ? "remove_optional_transfer" : "replace_optional_transfer"
    return newraw,Dict("rule"=>(chosen.kind=="remove" ? "remove_optional_thermal_transfer" : "replace_optional_thermal_transfer"),
        "layer"=>"G1","process"=>chosen.old,"port"=>port,"new_source"=>chosen.source,"added_process"=>added,
        "parent_structure"=>parentkey,"child_structure"=>key,
        "scope"=>"only typed optional links added after unchanged ancestor")
end

function optional_transfer_main(args)
    length(args)>=8 && (length(args)-8)%3==0 || error("usage: ANCESTOR PARENT RESULT OUTPUT REPORT SEED REMOVED_COUNT REPLACED_COUNT [PROCESS PORT SOURCE]...")
    ancestor,parent,result,out,report,seed,removed_count,replaced_count=args[1:8]
    ispath(out) && error("output exists")
    root=TOML.parsefile(ancestor);raw=TOML.parsefile(parent);comp=F.load_semantic_candidate(parent)
    visited=Set((args[i],args[i+1],args[i+2]) for i in 9:3:length(args))
    prior=TOML.parsefile(result);ref=prior["semantic_reference"]
    get(get(ref["capabilities"],"full_evaluation",Dict()),"status","")=="computed_for_declared_task" ||
        error("parent evaluation is incomplete")
    affected=Set{String}()
    for cause in get(get(ref,"failure_feedback",Dict()),"causes",Any[])
        id=String(get(cause,"editable_source",""));isempty(id)||push!(affected,id)
        inventories=get(cause,"editable_inventories",Dict());inventories isa AbstractDict && union!(affected,String.(keys(inventories)))
    end
    choices,rejected=optional_transfer_choices(root,raw,comp,affected,visited,out)
    if isempty(choices)
        gap=findfirst(r->r["code"] in ("missing_closure","closure_domain_uncovered",
                                        "applicability_unknown","ambiguous_closure"),rejected)
        code=gap===nothing ? "structural_or_generation_failure" : String(rejected[gap]["code"])
        ispath(report) && error("refusing to overwrite failed decision")
        open(report,"w") do io
            TOML.print(io,Dict("status"=>"failed","code"=>code,
                "reason"=>"no ancestor-safe optional thermal operation",
                "rejected_incompatible_choices"=>rejected))
        end
        error("no ancestor-safe optional thermal operation")
    end
    usage=Dict("remove"=>parse(Int,removed_count),"replace"=>parse(Int,replaced_count))
    fewest=minimum(usage[x.kind] for x in choices);pool=filter(x->usage[x.kind]==fewest,choices)
    associated=filter(x->x.relevant,pool)
    sort!(pool;by=x->(x.kind,x.old,x.source));sort!(associated;by=x->(x.kind,x.old,x.source))
    rng=MersenneTwister(parse(Int,seed));counterfactual=rand(deepcopy(rng),pool)
    chosen=rand(rng,isempty(associated) ? pool : associated)
    newraw,details=materialize_optional_transfer(chosen,comp,out)
    merge!(details,Dict("status"=>"ancestor_safe_optional_transfer_edit","ancestor"=>abspath(ancestor),
        "chosen_relevant"=>chosen.relevant,"feedback_relevant_choices"=>length(associated),
        "all_legal_choices"=>length(choices),"rejected_incompatible_choices"=>rejected))
    open(out,"w") do io;TOML.print(io,newraw);end
    open(report,"w") do io;TOML.print(io,details);end
end
!isdefined(@__MODULE__, :SEARCH_EDIT_INCLUDES) && optional_transfer_main(ARGS)
