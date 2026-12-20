# A passive series resistor contributes to the winding equation and transfers
# the corresponding magnetic work into a declared thermal contact.
function resistor_expression(row)
    expr = row["expression"]
    get(get(row,"model_error",Dict()),"status","")=="bounded" && return nothing
    # A structural match only proves the SI identity for these scalar,
    # unscaled primitives. Both multiply and divide execute their factor.
    for node in values(expr["nodes"])
        get(node,"shape","scalar")=="scalar" && F.Types.parse_si_unit(node["unit"]).scale==1 || return nothing
        node["op"]=="scale" || get(node,"factor",1)==1 || return nothing
    end
    function tree(term)
        startswith(term,"\$") && return row["inputs"][term[2:end]]
        node = expr["nodes"][term]
        args = [tree(x) for x in node["args"]]
        op = node["op"]
        op == "multiply" && sort!(args; by=repr)
        op == "scale" && return (op, only(args), get(node,"factor",1))
        (op, args...)
    end
    tree(expr["root"])
end

resistor_product(a,b) = ("multiply", sort([a,b]; by=repr)...)

function resistor_winding(sem, model, port)
    current, midpoint, magnetic, inductance = (String(port[k]) for k in
        ("current_store","interval_current_process","magnetic_energy_store","inductance_parameter"))
    state = get(model.stores, current, nothing)
    field = get(model.stores, magnetic, nothing)
    l = get(model.parameters, inductance, nothing)
    matches_unit(x,u) = x !== nothing && x.type.shape == :scalar &&
        F.Types.unit_compatible(x.type.physical.unit, F.Types.parse_si_unit(u)) && x.type.physical.unit.scale==1
    matches_unit(state,"A") && state.quantity == "current" && state.state_role == "differential" ||
        throw(ArgumentError("the series port requires a differential scalar winding current"))
    matches_unit(field,"J") && field.account_class == "magnetic_inventory" &&
        field.energy_role == "derived_inventory" && field.state_role == "algebraic" && field.region_id==state.region_id ||
        throw(ArgumentError("the winding port requires its derived magnetic inventory"))
    matches_unit(l,"H") && isfinite(l.value) && l.value>0 ||
        throw(ArgumentError("the winding port requires a positive fixed scalar self-inductance"))
    computed = Dict(row["id"]=>row for row in get(sem,"computed_processes",[]))
    mid = get(computed,midpoint,nothing)
    steps = get(model.physical_task,"numerical_step_inputs",Dict())
    step_port = get(steps,midpoint,"")
    mid !== nothing && haskey(mid,"expression") && haskey(mid["inputs"],step_port) ||
        throw(ArgumentError("interval current must consume the declared solver step"))
    step = mid["inputs"][step_port]
    i, rate, ii, ll = "store:"*current, "rate:"*current, "process:"*midpoint, "parameter:"*inductance
    expected = ("subtract",i,("scale",resistor_product(rate,step),0.5))
    startswith(step,"parameter:") && matches_unit(get(model.parameters,step[11:end],nothing),"s") &&
        resistor_expression(mid) == expected ||
        throw(ArgumentError("interval current must equal I - dt*dI/dt/2"))
    energy = ("scale",resistor_product(ll,resistor_product(i,i)),0.5)
    relations = filter(x->x["state"]==magnetic,get(sem,"derived_relations",[]))
    length(relations)==1 || throw(ArgumentError("the winding energy must have exactly one owner"))
    source = only(relations)["source"]
    formula = startswith(source,"process:") ? get(computed,source[9:end],nothing) : nothing
    formula !== nothing && haskey(formula,"expression") && resistor_expression(formula)==energy ||
        throw(ArgumentError("magnetic energy must be L*I^2/2 for the declared current and inductance"))

    # Prove that the same current and L carry a series voltage drop in this
    # winding and that the pre-existing resistor already has its own heat term.
    processes = get(sem,"conserved_processes",[])
    for p in processes
        haskey(p,"expression") && get(p,"balance_kind","")=="source" || continue
        c = p["contributions"]
        length(c)==1 && c[1]["store"]==current && c[1]["coefficient"]==1 && c[1]["unit"]=="1" || continue
        law = resistor_expression(p)
        law isa Tuple && length(law)==3 && law[1]=="divide" && law[3]==ll || continue
        net = law[2]
        net isa Tuple && length(net)==3 && net[1]=="subtract" || continue
        for r in values(p["inputs"])
            startswith(r,"parameter:") && matches_unit(get(model.parameters,r[11:end],nothing),"Ohm") || continue
            original_r = model.parameters[r[11:end]].value
            isfinite(original_r) && original_r>=0 || continue
            net[3] == resistor_product(ii,r) || continue
            heat = resistor_product(resistor_product(ii,ii),r)
            for loss in processes
                get(loss,"balance_kind","")=="internal_exchange" && haskey(loss,"expression") || continue
                terms = loss["contributions"]
                length(terms)==2 && any(t->t["store"]==magnetic && t["coefficient"] == -1 && t["unit"]=="1",terms) &&
                    any(t->model.stores[t["store"]].thermal && t["coefficient"] == 1 && t["unit"]=="1",terms) || continue
                resistor_expression(loss)==heat && return (current=current,midpoint=midpoint,
                    magnetic=magnetic,inductance=inductance,original_loss=String(loss["id"]))
            end
        end
    end
    throw(ArgumentError("no matching series voltage drop and original Joule loss on this winding"))
end

function resistor_members(id, winding, contact, ohms)
    node(op,args,unit) = Dict("op"=>op,"args"=>args,"unit"=>unit,"shape"=>"scalar")
    term(target,coefficient) = Dict("store"=>target,"coefficient"=>coefficient,"unit"=>"1")
    rid = id*"_resistance"
    parameter = Dict("id"=>rid,"unit"=>"Ohm","shape"=>"scalar","value"=>ohms)
    inputs = Dict("current"=>"process:"*winding.midpoint,"resistance"=>"parameter:"*rid)
    voltage = node("multiply",["\$current","\$resistance"],"V")
    rate = Dict("id"=>id*"_winding_drop","balance_kind"=>"source",
        "inputs"=>merge(inputs,Dict("inductance"=>"parameter:"*winding.inductance)),
        "contributions"=>[term(winding.current,-1.0)],
        "expression"=>Dict("root"=>"rate","nodes"=>Dict("voltage"=>voltage,
            "rate"=>node("divide",["voltage","\$inductance"],"A/s"))))
    heat = Dict("id"=>id*"_joule_heat","balance_kind"=>"internal_exchange","account_role"=>"resistive_dissipation",
        "inputs"=>inputs,"contributions"=>[term(winding.magnetic,-1.0),term(contact,1.0)],
        "expression"=>Dict("root"=>"power","nodes"=>Dict("voltage"=>voltage,
            "power"=>node("multiply",["voltage","\$current"],"W"))))
    (("parameters",parameter),("conserved_processes",rate),("conserved_processes",heat))
end

function series_resistor_choices(comp, raw, decl, instances, childid, visited, affected)
    choices, rejected = NamedTuple[], Dict{String,Any}[]
    reject(reason,endpoint="") = push!(rejected,Dict("rule"=>"series_resistor",
        "process"=>String(decl["id"]),"endpoint"=>endpoint,"code"=>"incompatible_component","reason"=>reason))
    ohms = get(decl,"resistance_ohm",nothing)
    if !(ohms isa Real && !(ohms isa Bool) && isfinite(ohms) && ohms>0)
        reject("series resistance must be a positive finite resistance in ohms")
        return choices,rejected
    end
    sem = raw["semantic"]
    owned = filter(x->x["catalog_id"]==decl["id"] && x["family"]=="series_resistor",instances)
    windings = Dict{String,NamedTuple}()
    for port in get(decl,"windings",[])
        try
            w = resistor_winding(sem,comp.model,port)
            haskey(windings,w.current) && throw(ArgumentError("duplicate winding current port"))
            windings[w.current] = w
        catch err
            err isa Union{ArgumentError,KeyError} || rethrow()
            reject(sprint(showerror,err),String(get(port,"current_store","")))
        end
    end
    contacts = String[]
    for id in unique(String.(get(decl,"thermal_contacts",[])))
        s = get(comp.model.stores,id,nothing)
        if s !== nothing && s.thermal && s.quantity=="energy" && s.type.shape==:scalar &&
                F.Types.unit_compatible(s.type.physical.unit,F.Types.parse_si_unit("J")) && s.type.physical.unit.scale==1 &&
                s.energy_role=="inventory" && s.state_role=="differential"
            push!(contacts,id)
        else
            reject("thermal contact must own an independent scalar thermal energy inventory",id)
        end
    end
    function option!(action,id,w,contact; previous=nothing)
        comp.model.stores[w.current].region_id == comp.model.stores[contact].region_id ||
            return reject("thermal contact lies outside the declared local winding region",contact)
        endpoints = [w.current,contact]
        members = resistor_members(id,w,contact,ohms)
        child = deepcopy(raw)
        s = child["semantic"]
        rows = get!(s,"component_instances",Any[])
        if action == "install_series_resistor"
            member_ids = Set(row["id"] for list in ("stores","parameters","computed_processes","conserved_processes")
                for row in get(s,list,[]))
            any(row["id"] in member_ids for (_,row) in members) && return reject("component member ID already exists",id)
            for (group,row) in members
                push!(s[group],row)
            end
            push!(rows,Dict("instance_id"=>id,"catalog_id"=>decl["id"],"family"=>"series_resistor","endpoints"=>endpoints))
        elseif action == "rewire_series_resistor"
            old = resistor_members(id,w,previous,ohms)
            all(any(==(row),s[group]) for (group,row) in old) ||
                return reject("installed member changed; its prior wiring cannot be verified",id)
            group, oldheat = last(old)
            s[group][findfirst(==(oldheat),s[group])] = last(members)[2]
            only(filter(row->row["instance_id"]==id,rows))["endpoints"] = endpoints
        else
            for (group,row) in members
                entries = s[group]
                pos = findfirst(==(row),entries)
                pos === nothing && return reject("installed member changed; its inverse is unavailable",id)
                deleteat!(entries,pos)
            end
            filter!(x->x["instance_id"]!=id,rows)
            # A child may still depend on the resistor's calibrated parameter:
            # a coupled edit must not leave that consumer with a dangling port.
            for group in ("computed_processes","conserved_processes","residual_relations","algebraic_relations")
                any(("parameter:"*id*"_resistance") in values(get(x,"inputs",Dict())) for x in get(s,group,[])) &&
                    return reject("another component consumes this resistor's parameter",id)
            end
        end
        delta = action=="install_series_resistor" ? 1 : action=="remove_series_resistor" ? -1 : 0
        receipt = Dict("basis"=>decl["basis"],"winding_current"=>w.current,"interval_current"=>w.midpoint,
            "self_inductance"=>w.inductance,"magnetic_inventory"=>w.magnetic,"thermal_contact"=>contact,
            "resistance_ohm"=>ohms,"original_joule_process"=>w.original_loss,
            "members"=>[r["id"] for (_,r) in members],"resources"=>Dict(
                "stock_units"=>decl["max_units"],"installed_units_before"=>length(owned),
                "installed_units_after"=>length(owned)+delta),
            "previous_endpoints"=>isnothing(previous) ? String[] : [w.current,previous])
        choice = component_edit_choice(comp,raw,childid,visited,affected,decl; action,instance_id=id,endpoints,
            child,receipt,layer="G1",affected_ids=[w.current,w.magnetic,contact])
        choice === nothing || push!(choices,choice)
    end
    if length(owned)<decl["max_units"]
        installed = Set(x["instance_id"] for x in instances)
        slot = first(i for i in 1:(length(installed)+1) if !("$(decl["id"])_$i" in installed))
        for winding in values(windings), contact in contacts
            option!("install_series_resistor","$(decl["id"])_$slot",winding,contact)
        end
    end
    for unit in owned
        ends = unit["endpoints"]
        length(ends)==2 && haskey(windings,ends[1]) && ends[2] in contacts || continue
        for contact in contacts
            contact==ends[2] && continue
            option!("rewire_series_resistor",unit["instance_id"],windings[ends[1]],contact;previous=ends[2])
        end
        option!("remove_series_resistor",unit["instance_id"],windings[ends[1]],ends[2];previous=ends[2])
    end
    choices,rejected
end

"""Relabel an installed resistor only when its executed members prove the wiring."""
function series_resistor_identity(sem,instance)
    id=get(instance,"instance_id",nothing)
    id isa String && !isempty(id) && get(instance,"family","")=="series_resistor" || return nothing
    # The instance is a handle, not a physical row. Never rename a coincident
    # external object or a private member with another owner.
    names=Dict(id=>"", id*"_resistance"=>"_resistance",id*"_winding_drop"=>"_winding_drop",
        id*"_joule_heat"=>"_joule_heat")
    rows=Dict{String,Any}()
    for (section,entries) in sem
        entries isa AbstractVector || continue
        for row in entries
            row isa AbstractDict || continue
            key=get(row,"id",nothing)
            haskey(names,key) || continue
            (key==id || haskey(rows,key)) && return nothing
            rows[key]=(section,row)
        end
    end
    length(rows)==3 || return nothing
    parameter=rows[id*"_resistance"][2]
    ohms=get(parameter,"value",nothing)
    ohms isa Real && !(ohms isa Bool) && isfinite(ohms) && ohms>0 || return nothing
    rate,heat=rows[id*"_winding_drop"][2],rows[id*"_joule_heat"][2]
    inputs=get(rate,"inputs",Dict())
    inputs isa AbstractDict || return nothing
    mid=get(inputs,"current",""); l=get(inputs,"inductance","")
    mid isa String && l isa String && startswith(mid,"process:") && startswith(l,"parameter:") || return nothing
    current_terms=get(rate,"contributions",[])
    energy_terms=get(heat,"contributions",[])
    length(current_terms)==1 && length(energy_terms)==2 || return nothing
    current=get(only(current_terms),"store","")
    magnetic=get(energy_terms[1],"store",""); contact=get(energy_terms[2],"store","")
    w=(current=current,midpoint=mid[9:end],magnetic=magnetic,inductance=l[11:end])
    get(instance,"endpoints",nothing)==[current,contact] || return nothing
    members=resistor_members(id,w,contact,ohms)
    all(rows[row["id"]]==(group,row) for (group,row) in members) || return nothing
    (signature=(w.current,w.midpoint,w.magnetic,w.inductance,contact,Float64(ohms)),names=names)
end

register_semantic_component_family!("series_resistor",series_resistor_choices;identity=series_resistor_identity)
