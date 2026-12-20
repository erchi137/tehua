"""Persist the attempted typed thermal insertion even when assembly rejects it."""
function save_rejected_thermal(raw, model, match, path)
    ispath(path) && error("refusing to overwrite rejected candidate")
    proposal=deepcopy(raw)
    sem=proposal["semantic"]
    used=union(Set(keys(model.stores)),Set(keys(model.conserved_processes)),
        Set(keys(model.computed_processes)),Set(keys(model.parameters)),Set(keys(model.boundaries)))
    id=F.IR.unique_operator_id(used,"semantic_thermal_transfer")
    donor=only(filter(p->p["id"]==match.donor,sem["conserved_processes"]))
    entry=deepcopy(donor);entry["id"]=id
    entry["inputs"]["temperature_from"]="temperature:"*match.from_store
    entry["inputs"]["temperature_to"]="temperature:"*match.to_store
    entry["contributions"]=[Dict("store"=>match.from_store,"coefficient"=>-1.0,"unit"=>"1"),
                            Dict("store"=>match.to_store,"coefficient"=>1.0,"unit"=>"1")]
    push!(sem["conserved_processes"],entry)
    task=get(sem,"physical_task",Dict())
    contract=get(task,"system_energy_contract",nothing)
    required=contract isa AbstractDict ? get(contract,"required_contributions",nothing) : nothing
    if required isa AbstractVector
        append!(required,[id*":"*match.from_store,id*":"*match.to_store])
    end
    proposal["candidate"]["id"]=splitext(basename(path))[1]
    sem["model_id"]=proposal["candidate"]["id"]
    open(path,"w") do io;TOML.print(io,proposal);end
end
