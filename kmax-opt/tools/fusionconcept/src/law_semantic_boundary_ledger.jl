function _sem_step_quadrature(samples,k,step_method)
    previous,current=samples[k-1],samples[k]
    dt=current.time-previous.time
    isfinite(dt) && dt>0 || throw(ArgumentError("trajectory interval must be finite and positive"))
    step_method===:backward_euler && return ((current,dt),)
    require_implicit_step_method(step_method)
    ((previous,dt/2),(current,dt/2))
end

"""Integrate the direct outward power from a reaction's compiled escape edge."""
function _sem_prompt_escape_channel(compilation::SemanticCompilation,p::SemanticConservedProcess,samples;step_method=:backward_euler)
    op=String(compilation.source_map["processes"][p.id]["prompt_escape_operator"])
    length(samples)>=2 || throw(ArgumentError("prompt escape window is empty"))
    amount=0.0
    for k in 2:length(samples), (sample,dt) in _sem_step_quadrature(samples,k,step_method)
        power=sample.operator_traces[op]["root"]
        power isa Real && isfinite(power) && power>=0 ||
            throw(ArgumentError("prompt escape requires increasing times and finite outward power"))
        amount+=dt*power
    end
    isfinite(amount) || throw(ArgumentError("prompt escape energy is nonfinite"))
    Dict{String,Any}("quantity"=>"energy","unit"=>"J","input"=>0.0,"output"=>amount,
        "net_outward"=>amount,"processes"=>[p.id])
end

"""Integrate actual declared boundary contributions by physical domain.

The sign is outward-positive; input and output are integrated separately per
accepted step, so reversals are not cancelled. A domain absent from the task is
unknown, not zero. Cell fields require explicit shape-checked volume measures.
"""
function semantic_boundary_ledger(compilation::SemanticCompilation,samples;step_method=:backward_euler,
        spatial_face_account=semantic_spatial_face_account(compilation,samples;step_method))
    model=compilation.model
    mapping=get(model.physical_task,"boundary_categories",Dict{String,Any}())
    absent=get(model.physical_task,"absent_boundary_categories",Dict{String,Any}())
    mapping isa AbstractDict || throw(ArgumentError("boundary_categories must be a table"))
    absent isa AbstractDict || throw(ArgumentError("absent_boundary_categories must be a table"))
    domains=("electric","heat","mechanical","material")
    records=Dict{String,Any}()
    spatial_requests=get(model.physical_task,"spatial_face_accounts",Dict{String,Any}())
    spatial_requests isa AbstractDict || throw(ArgumentError("spatial face accounts must be a table"))
    spatial_ids=Set(String(get(x,"boundary_id","")) for x in values(spatial_requests) if x isa AbstractDict && !isempty(String(get(x,"boundary_id",""))))
    for config in values(spatial_requests)
        config isa AbstractDict || continue
        pieces=get(config,"split_components",nothing)
        pieces isa AbstractVector || continue
        for piece in pieces
            piece isa AbstractDict || continue
            boundary=String(get(piece,"boundary_id",""));isempty(boundary) || push!(spatial_ids,boundary)
        end
    end
    extras=setdiff(Set(String.(collect(keys(mapping)))),union(Set(keys(model.boundaries)),spatial_ids))
    issues=String[]
    isempty(extras) || push!(issues,"category mapping contains undeclared boundaries: $(join(sort!(collect(extras)), ", "))")
    for bid in sort!(collect(keys(model.boundaries)))
        domain=get(mapping,bid,nothing)
        record=Dict{String,Any}("domain"=>(domain isa AbstractString ? String(domain) : "unknown"),
            "status"=>"incomplete")
        try
            domain in domains || throw(ArgumentError("boundary requires explicit electric, heat, mechanical or material category"))
            processes=[p for p in values(model.conserved_processes) if p.boundary_id==bid]
            isempty(processes) && throw(ArgumentError("boundary has no declared contribution"))
            channels=Dict{String,Any}()
            for p in processes
                if p.balance_kind=="reaction"
                    domain=="heat" || throw(ArgumentError("prompt reaction escape requires a heat boundary category"))
                    channels["prompt_escape:"*p.id]=_sem_prompt_escape_channel(compilation,p,samples;step_method)
                    continue
                end
                for contribution in p.contributions
                    store=model.stores[contribution.store_id]
                    channel=get!(channels,contribution.store_id) do
                        Dict{String,Any}("quantity"=>store.quantity,"input"=>0.0,"output"=>0.0,"processes"=>String[])
                    end
                    push!(channel["processes"],p.id)
                    op=String(compilation.source_map["contributions"]["$(p.id):$(contribution.store_id)"]["operator"])
                    for k in 2:length(samples), (sample,dt) in _sem_step_quadrature(samples,k,step_method)
                        value=sample.operator_traces[op]["root"]
                        parts,label=_sem_integrated_store_parts(compilation,contribution.store_id,value)
                        haskey(channel,"unit") && channel["unit"]!=label && throw(ArgumentError("inconsistent units in boundary channel"))
                        channel["unit"]=label
                        accumulate_boundary_parts!(channel,parts,dt)
                    end
                end
            end
            length(samples)>=2 || throw(ArgumentError("boundary window is empty"))
            for channel in values(channels);channel["net_outward"]=channel["output"]-channel["input"];end
            units=Set(channel["unit"] for channel in values(channels))
            record["status"]="computed";record["channels"]=channels
            if length(units)==1
                record["unit"]=only(units)
                record["input"]=sum(ch["input"] for ch in values(channels))
                record["output"]=sum(ch["output"] for ch in values(channels))
                record["net_outward"]=record["output"]-record["input"]
            else
                record["unit"]="multiple_channels"
            end
            energy_channels=[ch for ch in values(channels) if ch["unit"]=="J"]
            if !isempty(energy_channels)
                record["energy_input_J"]=sum(ch["input"] for ch in energy_channels)
                record["energy_output_J"]=sum(ch["output"] for ch in energy_channels)
            end
            record["processes"]=sort!([p.id for p in processes])
        catch err
            record["reason"]=sprint(showerror,err)
            push!(issues,"boundary $bid: $(record["reason"])")
        end
        records[bid]=record
    end
    # Every spatial process must have a separately declared external grouping.
    # Face flow already has outward orientation; never count a vector as energy.
    for (pid,face) in get(spatial_face_account,"processes",Dict{String,Any}())
        config=get(spatial_requests,pid,nothing)
        if config isa AbstractDict && haskey(config,"split_components")
            pieces=get(face,"split_components",nothing)
            if get(face,"status","")!="computed" || !(pieces isa AbstractDict) || isempty(pieces)
                push!(issues,"spatial process $pid has an incomplete face partition")
                continue
            end
            sid=String(face["store_id"]);store=model.stores[sid]
            for (component,piece) in pieces
                bid=String(piece["boundary_id"]);domain=get(mapping,bid,nothing)
                if haskey(records,bid)
                    push!(issues,"spatial boundary $bid is duplicated or collides with a declared boundary")
                    continue
                end
                record=Dict{String,Any}("domain"=>(domain isa AbstractString ? String(domain) : "unknown"),"status"=>"incomplete")
                records[bid]=record
                if domain ∉ domains
                    record["reason"]="boundary category missing";push!(issues,"spatial boundary $bid: boundary category missing")
                    continue
                end
                unit=String(piece["unit"])
                channel=Dict{String,Any}("quantity"=>store.quantity,"unit"=>unit,"processes"=>[pid])
                for key in ("input","output","net_outward");channel[key]=piece[key];record[key]=piece[key];end
                record["unit"]=unit
                if unit=="J"
                    record["energy_input_J"]=piece["input"];record["energy_output_J"]=piece["output"]
                end
                record["channels"]=Dict(sid=>channel);record["processes"]=[pid]
                record["spatial_face_process"]=pid;record["split_component"]=String(component)
                record["component_basis"]=piece["basis"];record["status"]="computed"
            end
            continue
        end
        if !(config isa AbstractDict) || isempty(String(get(config,"boundary_id","")))
            push!(issues,"spatial process $pid has no external boundary grouping")
            continue
        end
        bid=String(config["boundary_id"]);domain=get(mapping,bid,nothing)
        if haskey(records,bid)
            push!(issues,"spatial boundary $bid is duplicated or collides with a declared boundary")
            continue
        end
        record=Dict{String,Any}("domain"=>(domain isa AbstractString ? String(domain) : "unknown"),"status"=>"incomplete")
        records[bid]=record
        if domain ∉ domains || get(face,"status","")!="computed"
            record["reason"]=domain ∉ domains ? "boundary category missing" : get(face,"reason","face account incomplete")
            push!(issues,"spatial boundary $bid: $(record["reason"])")
            continue
        end
        sid=String(face["store_id"]);store=model.stores[sid];unit=String(face["unit"])
        channel=Dict{String,Any}("quantity"=>store.quantity,"unit"=>unit,"processes"=>[pid])
        if haskey(face,"net_outward_components")
            channel["net_outward_components"]=face["net_outward_components"]
            channel["positive_component_integral"]=face["positive_component_integral"]
            channel["negative_component_integral"]=face["negative_component_integral"]
            channel["component_note"]=face["component_note"]
            record["unit"]=unit
        else
            for key in ("input","output","net_outward");channel[key]=face[key];record[key]=face[key];end
            record["unit"]=unit
            if unit=="J"
                record["energy_input_J"]=face["input"];record["energy_output_J"]=face["output"]
            end
        end
        record["channels"]=Dict(sid=>channel);record["processes"]=[pid]
        record["spatial_face_process"]=pid;record["status"]="computed"
    end
    spatial_status=get(spatial_face_account,"status","incomplete")
    spatial_status in ("computed","not_applicable") || push!(issues,"one or more spatial face accounts are incomplete")
    category_status=Dict{String,Any}()
    for domain in domains
        entries=[r for r in values(records) if r["domain"]==domain]
        declared_absent=get(absent,domain,nothing)
        if !isempty(entries)
            if declared_absent!==nothing
                category_status[domain]="incomplete"; push!(issues,"$domain is both present and declared absent")
            else
                category_status[domain]=all(r->r["status"]=="computed",entries) ? "computed" : "incomplete"
            end
        elseif declared_absent isa AbstractString && !isempty(strip(declared_absent))
            category_status[domain]="declared_absent"
        else
            category_status[domain]="unknown"
        end
    end
    status=isempty(issues) && all(v->v in ("computed","declared_absent"),values(category_status)) ? "computed" : "incomplete"
    Dict{String,Any}("status"=>status,"categories"=>category_status,"boundaries"=>records,
        "issues"=>issues,"scope"=>"declared boundaries only; no inferred omitted losses, inventory ownership, net output or cycle")
end

"""Distinguish externally supplied energy, useful output and waste losses."""
function semantic_useful_boundary_summary(compilation::SemanticCompilation,ledger)
    system_useful_boundary_summary(get(ledger,"status","incomplete"),get(ledger,"boundaries",Dict()),
        get(compilation.model.physical_task,"boundary_uses",nothing))
end
