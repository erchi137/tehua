"""Compose a declared carrier loss with the geometry of an active heat receiver."""
function semantic_capture_module(compilation,raw,declaration,path)
    compilation isa F.SemanticCompilation || throw(ArgumentError("capture module needs an executable source graph"))
    view=declared_mechanism(compilation,declaration)
    length(view.dependencies)==1 && length(view.conserved)==1 && isempty(view.stores) ||
        throw(ArgumentError("capture module must declare a single conserved interface"))
    id=only(view.conserved); process=view.model.conserved_processes[id]
    side=String(declaration["capture_module"])
    basis=String(declaration["basis"])
    isempty(strip(basis)) && throw(ArgumentError("capture module needs a physical basis"))
    if side=="outflow"
        carrier=String(declaration["carrier_role"]);class=String(get(declaration,"carrier_class",carrier))
        all(x->!isempty(strip(x)),(carrier,class)) || throw(ArgumentError("capture source needs a carrier role and class"))
        process.balance_kind=="external_boundary" && length(process.contributions)==1 &&
            length(view.parameters)==1 && length(view.boundaries)==1 ||
            throw(ArgumentError("capture source needs a single external loss and its rate coefficient"))
        boundary=get(view.model.physical_task,"boundary_uses",Dict())
        get(boundary,process.boundary_id,"")=="loss" || throw(ArgumentError("capture source must be a declared loss"))
        effect=only(process.contributions)
        inventory=view.model.stores[effect.store_id]
        effect.coefficient==-1.0 && effect.coefficient_unit=="1" && inventory.quantity=="energy_density" &&
            inventory.type.unit=="J/m^3" && inventory.ownership==declaration["source_inventory_role"] ||
            throw(ArgumentError("capture loss does not act on the declared carrier energy inventory"))
        storage_port=only(filter(p->p.direction==:input,view.ports))
        storage_port.source=="store:"*inventory.id && length(process.inputs)==2 ||
            throw(ArgumentError("capture loss must read the depleted inventory"))
        rate_port=only(setdiff(keys(process.inputs),[storage_port.port]))
        rate_id=only(view.parameters); rate=view.model.parameters[rate_id]
        node=get(process.expression,process.root,nothing)
        length(process.expression)==1 && node!==nothing && node.op==:multiply && node.shape==:cells &&
            node.unit=="W/m^3" && sort(node.args)==sort(["\$"*storage_port.port,"\$"*rate_port]) &&
            process.inputs[rate_port]=="parameter:"*rate_id && rate.type.unit=="1/s" &&
            rate.type.shape==:scalar && isfinite(rate.value) && rate.value>0 &&
            get(process.model_error,"status","unknown")=="unknown" ||
            throw(ArgumentError("capture loss requires an executable local first-order outflow with positive fixed frequency"))
        sem=raw["semantic"]
        return (side=side,carrier=carrier,carrier_class=class,basis=basis,id=String(declaration["id"]),path=path,
            required=view.required_conditions,inventory_role=String(declaration["inventory_role"]),
            storage_port=storage_port.port,rate_port=rate_port,
            process=only(filter(x->x["id"]==id,sem["conserved_processes"])),
            rate=only(filter(x->x["id"]==rate_id,sem["parameters"])))
    elseif side=="receiver"
        process.balance_kind=="integrated_exchange" && length(process.contributions)==2 ||
            throw(ArgumentError("capture receiver must demonstrate cell-volume deposition"))
        wall=only([view.model.stores[c.store_id] for c in process.contributions if c.coefficient==1.0])
        wall.quantity=="energy" && wall.energy_role=="inventory" && wall.type.unit=="J" &&
            wall.type.shape==:scalar || throw(ArgumentError("capture receiver must demonstrate a lumped energy inventory"))
        assumption=String(declaration["capture_assumption"])
        isempty(strip(assumption)) && throw(ArgumentError("capture receiver needs a physical interception assumption"))
        classes=haskey(declaration,"accepted_carrier_classes") ? String.(declaration["accepted_carrier_classes"]) :
            [String(declaration["carrier_role"])]
        !isempty(classes) && all(x->!isempty(strip(x)),classes) || throw(ArgumentError("receiver must specify accepted carrier classes"))
        return (side=side,accepted_classes=Set(classes),basis=basis,id=String(declaration["id"]),path=path,
            required=view.required_conditions,ownership=wall.ownership,assumption=assumption)
    end
    throw(ArgumentError("unknown capture module side $side"))
end

function semantic_capture_choices(compilation,raw,modules,childid,conditions,visited,affected_stores)
    result=NamedTuple[]; rejected=Dict{String,Any}[]
    model=compilation.model;task=model.physical_task
    conserved=values(model.conserved_processes)
    uses=get(task,"boundary_uses",Dict())
    categories=get(task,"boundary_categories",Dict())
    measures=get(task,"cell_volume_measures",Dict())
    field(s)=s.quantity=="energy_density" && s.energy_role=="inventory" && s.type.unit=="J/m^3" &&
        s.type.physical.shape.location==:cells && isempty(s.type.physical.shape.component_extents) &&
        s.state_role=="differential" && s.physical_domain in ("positive","nonnegative")
    effect(process,id,coefficient)=any(c->c.store_id==id && c.coefficient==coefficient,process.contributions)
    for loss in filter(m->m.side=="outflow",modules), receiver in filter(m->m.side=="receiver",modules)
        missing=setdiff(union(loss.required,receiver.required),conditions)
        reject(code,reason)=push!(rejected,Dict("rule"=>"compose_integrated_capture","process"=>loss.id,
            "donor"=>loss.path,"receiver"=>receiver.path,"code"=>code,"reason"=>reason))
        if !(loss.carrier_class in receiver.accepted_classes)
            reject("incompatible_structure","receiver does not accept the source carrier class "*loss.carrier_class)
            continue
        end
        if !isempty(missing)
            reject("applicability_unknown","required conditions are absent: "*join(sort!(collect(missing)),", "))
            continue
        end
        found=false
        for from in sort!(collect(values(model.stores));by=s->s.id), wall in sort!(collect(values(model.stores));by=s->s.id)
            field(from) && from.ownership==loss.inventory_role || continue
            wall.ownership==receiver.ownership && wall.quantity=="energy" && wall.type.unit=="J" &&
                wall.type.shape==:scalar && wall.energy_role=="inventory" && wall.state_role=="differential" &&
                wall.physical_domain in ("positive","nonnegative") || continue
            births=sort!([p.id for p in conserved if p.balance_kind=="reaction" &&
                any(c->c.store_id==from.id && c.coefficient>0 && c.coefficient_unit=="J",p.contributions)])
            cooling=sort!([p.id for p in conserved if p.balance_kind=="external_boundary" &&
                get(uses,p.boundary_id,"")=="loss" && get(categories,p.boundary_id,"")=="heat" && effect(p,wall.id,-1.0)])
            existing=sort!([p.id for p in conserved if p.balance_kind=="integrated_exchange" && effect(p,wall.id,1.0) &&
                any(c->c.coefficient==-1.0 && field(model.stores[c.store_id]) &&
                    model.stores[c.store_id].region_id==from.region_id,p.contributions)])
            (isempty(births) || isempty(cooling) || isempty(existing)) && continue
            volume=get(measures,from.id,nothing)
            volume isa AbstractString && haskey(model.parameters,volume) || continue
            parameter=model.parameters[volume]
            parameter.type.unit=="m^3" && parameter.type.physical.shape==from.type.physical.shape &&
                all(x->isfinite(x) && x>0,parameter.value) || continue
            found=true
            # This operator uses the full declared outflow. Without a physical
            # partition contract an existing drain could already consume it,
            # irrespective of the receiver or how the drain was named.
            drains=sort!([p.id for p in conserved if
                any(c->c.store_id==from.id && c.coefficient<0,p.contributions)])
            if !isempty(drains)
                reject("outflow_already_accounted",from.id*" already has a drain: "*join(drains,", "))
                continue
            end
            source=loss.path*"#"*loss.id*"+"*receiver.path*"#"*receiver.id*"@"*from.id*"->"*wall.id
            (loss.id,"compose_integrated_capture",source) in visited && continue
            child=deepcopy(raw);sem=child["semantic"]
            used=Set(keys(model.parameters));union!(used,keys(model.conserved_processes))
            process=deepcopy(loss.process);parameter_row=deepcopy(loss.rate)
            process["id"]=F.IR.unique_operator_id(used,"capture_"*String(loss.process["id"]))
            push!(used,process["id"])
            parameter_row["id"]=F.IR.unique_operator_id(used,"capture_"*String(loss.rate["id"]))
            process["balance_kind"]="integrated_exchange";delete!(process,"boundary_id")
            process["inputs"]=Dict(loss.storage_port=>"store:"*from.id,loss.rate_port=>"parameter:"*parameter_row["id"],
                "integration_volume"=>"parameter:"*volume)
            process["spatial_relation"]=Dict("volume_input"=>"integration_volume")
            process["contributions"]=[Dict("store"=>s,"coefficient"=>sign,"unit"=>"1")
                for (s,sign) in ((from.id,-1.0),(wall.id,1.0))]
            push!(sem["parameters"],parameter_row);push!(sem["conserved_processes"],process)
            childtask=sem["physical_task"]
            contract=childtask["system_energy_contract"]
            append!(contract["required_contributions"],[process["id"]*":"*id for id in (from.id,wall.id)])
            contract["required_contributions_basis"] *= ". Paired outflow and integrated capture terms from the composed modules."
            push!(get!(childtask,"missing_physics",String[]),receiver.assumption)
            child["candidate"]["id"]=childid;sem["model_id"]=childid
            try
                F.lower_semantic_model(child)
            catch err
                err isa Union{ArgumentError,F.SemanticAssemblyError,DimensionMismatch,KeyError} || rethrow()
                reject(err isa F.SemanticAssemblyError ? err.code : "incompatible_structure",sprint(showerror,err))
                continue
            end
            receipt=Dict("carrier_role"=>loss.carrier,"carrier_class"=>loss.carrier_class,
                "outflow_source"=>loss.path,"outflow_module"=>loss.id,
                "outflow_basis"=>loss.basis,"receiver_source"=>receiver.path,"receiver_module"=>receiver.id,
                "receiver_basis"=>receiver.basis,"capture_assumption"=>receiver.assumption,
                "from"=>from.id,"to"=>wall.id,"process"=>process["id"],"rate_parameter"=>parameter_row["id"],
                "from_region"=>from.region_id,"to_region"=>wall.region_id,"volume_parameter"=>volume,
                "birth_processes"=>births,"cooling_processes"=>cooling,
                "retained_wall_deposition"=>existing)
            push!(result,(kind="G1",process=loss.id,port="compose_integrated_capture",old="absent",source=source,
                relevant=from.id in affected_stores || wall.id in affected_stores,child=child,
                match="compose_integrated_capture",subkind="scenario",composition=receipt,new_connection=true))
        end
        found || reject("applicability_unknown","no active carrier birth and cooled receiver satisfy the volume and region path contract")
    end
    result,rejected
end
