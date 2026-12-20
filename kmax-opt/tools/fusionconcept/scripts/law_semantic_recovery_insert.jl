using FusionConceptStage01, TOML
isdefined(@__MODULE__, :F) || (const F=FusionConceptStage01)
const SOURCE="DOE-HDBK-1012/1-92, thermodynamics, second-law summary, https://www.energy.gov/sites/default/files/2026-04/DOE-HDBK-1012-92_VOL1.pdf"
function edit_recovery(args)
    length(args)==3 || error("usage: PARENT OUTPUT REPORT")
    parent,out,report=args;ispath(out) && error("output exists")
    raw=TOML.parsefile(parent);s=raw["semantic"];comp=F.load_semantic_candidate(parent)
    stores=s["stores"]
    thermal=sort(filter(st->get(st,"thermal",false) && get(st,"energy_role","")=="inventory" &&
        get(st,"heat_capacity",0)>0 && get(st,"initial_value",0)>0,stores);by=x->-x["initial_value"]/x["heat_capacity"])
    electric=sort(filter(st->get(st,"account_class","")=="electrical_resource_inventory" &&
        get(st,"energy_role","")=="inventory",stores);by=x->x["id"])
    length(thermal)>=2 && !isempty(electric) || error("no typed hot/cold thermal and electrical inventory combination")
    hot=first(thermal);cold=last(thermal)
    hot["initial_value"]/hot["heat_capacity"] > cold["initial_value"]/cold["heat_capacity"] ||
        error("no initially ordered thermal reservoirs")
    parameters=Dict(String(p["id"])=>p for p in s["parameters"])
    scales=String[]
    for process in s["conserved_processes"]
        get(process,"balance_kind","")=="external_boundary" || continue
        for ref in values(get(process,"inputs",Dict()))
            startswith(ref,"parameter:") || continue
            id=ref[length("parameter:")+1:end];p=get(parameters,id,nothing)
            p isa AbstractDict && get(p,"unit","")=="W" && get(p,"value",0)>0 && push!(scales,id)
        end
    end
    isempty(scales) && error("no predeclared positive boundary power scale")
    scale=first(sort(unique(scales)))
    used=Set(vcat([String(x["id"]) for x in s["parameters"]],[String(x["id"]) for x in s["conserved_processes"]]))
    function fresh(base)
        id=base;i=2
        while id in used;id=base*"_"*string(i);i+=1;end
        push!(used,id);id
    end
    one=fresh("ideal_recovery_one");zero=fresh("ideal_recovery_zero")
    for (id,value) in ((one,1.0),(zero,0.0))
        push!(s["parameters"],Dict("id"=>id,"unit"=>"1","shape"=>"scalar","value"=>value))
    end
    hotid=String(hot["id"]);coldid=String(cold["id"]);eid=String(first(electric)["id"])
    inputs=Dict("hot"=>"temperature:"*hotid,"cold"=>"temperature:"*coldid,
        "rated"=>"parameter:"*scale,"one"=>"parameter:"*one,"zero"=>"parameter:"*zero)
    nodes=Dict{String,Any}(
        "ratio"=>Dict("op"=>"divide","args"=>["\$cold","\$hot"],"unit"=>"1","shape"=>"scalar"),
        "difference"=>Dict("op"=>"subtract","args"=>["\$one","ratio"],"unit"=>"1","shape"=>"scalar"),
        "eta"=>Dict("op"=>"maximum","args"=>["\$zero","difference"],"unit"=>"1","shape"=>"scalar"),
        "heat_in"=>Dict("op"=>"multiply","args"=>["\$rated","eta"],"unit"=>"W","shape"=>"scalar"),
        "work"=>Dict("op"=>"multiply","args"=>["heat_in","eta"],"unit"=>"W","shape"=>"scalar"),
        "rejected"=>Dict("op"=>"subtract","args"=>["heat_in","work"],"unit"=>"W","shape"=>"scalar"))
    required=s["physical_task"]["system_energy_contract"]["required_contributions"]
    for (kind,destination) in (("work",eid),("rejected",coldid))
        id=fresh("ideal_recovery_"*kind)
        process=Dict("id"=>id,"balance_kind"=>"internal_exchange","account_role"=>"ideal_recovery",
            "inputs"=>copy(inputs),"expression"=>Dict("root"=>kind,"nodes"=>deepcopy(nodes)),
            "contributions"=>[Dict("store"=>hotid,"coefficient"=>-1.0,"unit"=>"1"),
                Dict("store"=>destination,"coefficient"=>1.0,"unit"=>"1")])
        push!(s["conserved_processes"],process)
        append!(required,[id*":"*hotid,id*":"*destination])
    end
    push!(s["physical_task"]["missing_physics"],"ideal instantaneous reversible heat-engine upper bound; heat-flow scale is a declared task parameter, real conversion losses, machinery and finite-time effects are not modeled; "*SOURCE)
    raw["candidate"]["id"]=splitext(basename(out))[1];s["model_id"]=raw["candidate"]["id"]
    child=F.lower_semantic_model(raw);key=F.IR.structural_identity(child.candidate)
    key!=F.IR.structural_identity(comp.candidate) || error("recovery insertion did not change graph")
    open(out,"w") do io;TOML.print(io,raw);end
    open(report,"w") do io
        TOML.print(io,Dict("status"=>"ideal_recovery_constructed","rule"=>"insert_ideal_carnot_recovery",
            "layer"=>"G1","parent"=>abspath(parent),"hot_store"=>hotid,"cold_store"=>coldid,
            "electrical_store"=>eid,"rated_power_parameter"=>scale,"model_source"=>SOURCE,
            "parent_structure"=>F.IR.structural_identity(comp.candidate),"child_structure"=>key,
            "law"=>"eta=max(0,1-Tcold/Thot), Qhot=rated*eta, work=Qhot*eta, rejected=Qhot-work",
            "scope"=>"ideal upper-bound fixture with explicit cold reservoir; not a physical engine validation or cycle-net claim"))
    end
end
!isdefined(@__MODULE__, :SEARCH_EDIT_INCLUDES) && edit_recovery(ARGS)
