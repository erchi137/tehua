using FusionConceptStage01, TOML
isdefined(@__MODULE__, :F) || (const F=FusionConceptStage01)

function context(raw)
    d=deepcopy(raw);pop!(d,"candidate",nothing);sem=d["semantic"];pop!(sem,"model_id",nothing)
    pop!(sem,"conserved_processes",nothing)
    delete!(sem["physical_task"]["system_energy_contract"],"required_contributions")
    d
end

function edit_transfer_crossover(args)
    length(args)==5 || error("usage: ANCESTOR PARENT_A PARENT_B OUTPUT REPORT")
    basepath,apath,bpath,out,report=args
    ispath(out) && error("output exists")
    br=TOML.parsefile(basepath);ar=TOML.parsefile(apath);cr=TOML.parsefile(bpath)
    context(br)==context(ar)==context(cr) || error("parents have incompatible task, boundary, state or parameter declarations")
    processes(raw)=Dict(String(x["id"])=>x for x in raw["semantic"]["conserved_processes"])
    bp,ap,cp=processes(br),processes(ar),processes(cr)
    all(id->haskey(ap,id) && haskey(cp,id) && ap[id]==bp[id] && cp[id]==bp[id],keys(bp)) ||
        error("a parent changed or removed an ancestor process")
    base=F.load_semantic_candidate(basepath);a=F.load_semantic_candidate(apath);b=F.load_semantic_candidate(bpath)
    extra=setdiff(Set(keys(b.model.conserved_processes)),Set(keys(base.model.conserved_processes)))
    length(extra)==1 || error("this bounded crossover requires one donor-added thermal process")
    donor=b.model.conserved_processes[only(extra)]
    donor.balance_kind=="internal_exchange" && isempty(donor.expression) || error("donor is not a registered internal transfer")
    from=get(donor.inputs,"temperature_from","");to=get(donor.inputs,"temperature_to","")
    startswith(from,"temperature:") && startswith(to,"temperature:") || error("donor does not bind two thermal inventories")
    aid=from[length("temperature:")+1:end];bid=to[length("temperature:")+1:end]
    otherinputs(d)=Dict(k=>v for (k,v) in d if !(k in ("temperature_from","temperature_to")))
    matches=filter(F.IR.semantic_thermal_transfer_matches(a)) do m
        m.from_store==aid && m.to_store==bid && m.category==donor.required_closure_category &&
            otherinputs(a.model.conserved_processes[m.donor].inputs)==otherinputs(donor.inputs)
    end
    isempty(matches) && error("donor thermal link is not independently compatible with parent A")
    match=first(matches);child=F.IR.semantic_insert_thermal_transfer(a,match;child_id=splitext(basename(out))[1])
    ids=setdiff(Set(keys(child.conserved_processes)),Set(keys(a.model.conserved_processes)))
    length(ids)==1 || error("crossover must add exactly one process")
    id=only(ids);p=child.conserved_processes[id]
    entry=deepcopy(ap[match.donor]);entry["id"]=id;entry["inputs"]=copy(p.inputs)
    entry["contributions"]=[Dict("store"=>x.store_id,"coefficient"=>x.coefficient,"unit"=>x.coefficient_unit) for x in p.contributions]
    push!(ar["semantic"]["conserved_processes"],entry)
    ar["semantic"]["physical_task"]["system_energy_contract"]["required_contributions"]=
        child.physical_task["system_energy_contract"]["required_contributions"]
    ar["candidate"]["id"]=child.candidate_id;ar["semantic"]["model_id"]=child.candidate_id
    built=F.lower_semantic_model(ar);key=F.IR.structural_identity(built.candidate)
    key!=F.IR.structural_identity(a.candidate) && key!=F.IR.structural_identity(b.candidate) || error("crossover duplicated a parent")
    open(out,"w") do io;TOML.print(io,ar);end
    open(report,"w") do io
        TOML.print(io,Dict("status"=>"typed_transfer_crossover_constructed","layer"=>"G1",
            "rule"=>"typed_thermal_transfer_crossover","process"=>match.donor,
            "port"=>"crossover_thermal_transfer","new_source"=>aid*"->"*bid,
            "ancestor"=>abspath(basepath),"parent_a"=>abspath(apath),"parent_b"=>abspath(bpath),
            "added_process"=>id,"from_store"=>aid,"to_store"=>bid,"category"=>p.required_closure_category,
            "parent_structure"=>F.IR.structural_identity(a.candidate),"child_structure"=>key,
            "scope"=>"same initial task and explicit conservative thermal link; full solve required"))
    end
end
!isdefined(@__MODULE__, :SEARCH_EDIT_INCLUDES) && edit_transfer_crossover(ARGS)
