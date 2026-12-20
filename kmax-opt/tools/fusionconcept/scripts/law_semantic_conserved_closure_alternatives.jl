"""Offer a declared group of alternative closures with the same conserved destinations."""
function semantic_conserved_closure_alternatives(compilation, raw, visited, affected)
    choices=NamedTuple[]
    semantic=raw["semantic"]
    for declaration in get(semantic,"mechanism_subgraphs",[])
        haskey(declaration,"closure_alternative") || continue
        alternative=declaration["closure_alternative"]
        id=String(declaration["id"]);rule="replace_conserved_closure"
        categories=String[port["category"] for port in alternative]
        source=join(sort(categories),"+")
        (id,rule,source) in visited && continue
        process_ids=String[port["process"] for port in alternative]
        isempty(process_ids) && throw(ArgumentError("closure alternative must name at least one process"))
        length(unique(process_ids))==length(process_ids) ||
            throw(ArgumentError("closure alternative repeats a process"))
        child=deepcopy(raw)
        processes=Dict(p["id"]=>p for p in child["semantic"]["conserved_processes"])
        for closure in alternative
            process=processes[closure["process"]]
            process["balance_kind"]=="internal_exchange" ||
                throw(ArgumentError("closure alternative must retain a local internal exchange"))
            pop!(process,"expression",nothing)
            pop!(process,"model_error",nothing)
            process["required_closure_category"]=closure["category"]
            process["inputs"]=deepcopy(closure["inputs"])
        end
        filter!(child["semantic"]["mechanism_subgraphs"]) do item
            item["id"]!=id && isempty(intersect(process_ids,get(item,"conserved_processes",String[])))
        end
        relevant=any(c.store_id in affected for process in process_ids
            for c in compilation.model.conserved_processes[process].contributions)
        receipt=Dict("replaced_processes"=>process_ids,"required_categories"=>categories,
            "scope"=>"retained input-independent inventories and signed conserved contributions")
        push!(choices,(kind="G1",process=id,port=rule,old="existing_conserved_closures",source,
            relevant,child,match=rule,subkind="scenario",composition=receipt,compute_lane="structure"))
    end
    choices
end
