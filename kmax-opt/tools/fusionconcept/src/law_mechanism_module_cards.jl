# Each attachment owns a physical connection. Cards supply its bounded SI
# constitutive laws. The connection owns debit signs, boundary roles and stores.
const MODULE_CONNECTIONS=Dict(
    "charged_end_exhaust"=>(unit="W/m^3",context=Dict("collector_area"=>"m^2"),
        outputs=Dict("conversion_fraction"=>("1",0.0,1.0),"bias_fraction"=>("1",0.0,1.0),"intercept_fraction"=>("1",0.0,1.0),
            "collector_voltage"=>("V",0.0,Inf)),
        flows=Dict("recovered"=>("ion_thermal_inventory","electric","useful_output"),
            "rejected"=>("ion_thermal_inventory","heat","loss"),
            "bias_drive"=>("utility_thermal_inventory","electric","input")),
        limits=Dict("collector_voltage"=>"V","collector_heat_flux"=>"W/m^2")),
    "open_end_escape_frequency"=>(unit="1/s",context=Dict("antenna_area"=>"m^2"),
        outputs=Dict("wall_power"=>("W",0.0,Inf),"coupled_power"=>("W",0.0,Inf),
            "barrier_voltage"=>("V",0.0,Inf)),
        flows=Dict("wall_drive"=>("utility_thermal_inventory","electric","input"),
            "rejected"=>("utility_thermal_inventory","heat","loss")),
        limits=Dict("coupled_power_density"=>"W/m^2")),
    "seeded_sol_exhaust"=>(unit="W",context=Dict("core_penetration"=>"1","base_concentration"=>"1","mean_charge"=>"1"),
        outputs=Dict("seed_increment"=>("1",0.0,1.0)),
        flows=Dict("cavity_radiation"=>("plasma_thermal_inventory","heat","loss"),
            "target_conduction"=>("plasma_thermal_inventory","heat","loss"),
            "core_radiation"=>("electron_thermal_inventory","heat","loss")),
        limits=Dict("core_impurity_charge_fraction"=>"1")),
    "pulsed_magnetic_energy"=>(unit="J",context=Dict("period"=>"s","winding_resistance"=>"Ohm"),
        outputs=Dict("conversion_fraction"=>("1",0.0,1.0),"load_resistance"=>("Ohm",0.0,Inf),
            "capacitor_time"=>("s",0.0,Inf)),
        flows=Dict("to_capacitor"=>("magnetic_inventory","capacitor_inventory","internal_exchange"),
            "switch_loss"=>("magnetic_inventory","utility_thermal_inventory","integrated_exchange"),
            "bus_output"=>("capacitor_inventory","electric","useful_output")),
        limits=Dict("commutation_voltage"=>"V")))

mechanism_registry()=current_registry_context().mechanisms

function module_flow_contract(raw,spec,boundaries)
    flows=Dict{String,Tuple{String,String,String}}()
    bound=Set{String}()
    for p in raw
        Set(keys(p))==Set(("id","balance_kind","contributions","boundary")) ||
            (get(p,"balance_kind","")!="external_boundary" && Set(keys(p))==Set(("id","balance_kind","contributions"))) ||
            card_fail("unphysical_open_reservoir","every mechanism process needs an explicit connector and balance")
        terms=p["contributions"]
        length(terms)==2 && terms[1]["coefficient"]==-1 && terms[2]["coefficient"]==1 ||
            card_fail("unphysical_open_reservoir","mechanism flows must have an equal debit and credit")
        debit,credit=(x["role"] for x in terms)
        boundary=get(p,"boundary",Dict())
        balance=p["balance_kind"]
        flow=if balance=="external_boundary"
            if boundary isa AbstractString
                boundary in bound && card_fail("boundary_classification","duplicate boundary declaration use")
                push!(bound,boundary)
                boundary=boundaries[boundary]
            end
            use,class=boundary["use"],boundary["category"]
            reservoir=use=="input" ? credit : debit
            other=use=="input" ? debit : credit
            other=="external_boundary" || card_fail("unphysical_open_reservoir","a boundary needs one external term")
            (reservoir,class,use)
        else
            isempty(boundary) || card_fail("unphysical_open_reservoir","internal pathways cannot be metered as boundaries")
            (debit,credit,balance)
        end
        haskey(flows,p["id"]) && card_fail("unphysical_open_reservoir","duplicate mechanism process")
        flows[p["id"]]=flow
    end
    bound==Set(keys(boundaries)) || card_fail("boundary_classification","unbound module boundary")
    flows==spec.flows || card_fail("boundary_classification","required conserved debits, losses, and electric boundaries must match the connection")
end

function module_box_values(laws,domain)
    box=Dict(k=>ModelInterval(bound...) for (k,bound) in domain)
    Dict(name=>law.evaluate(box) for (name,law) in laws)
end

function module_values(card,host,configured=Dict();sample=0.0,strict=true)
    Set(keys(configured)) ⊆ Set(keys(card.parameters)) ||
        card_fail("interface_parameter","unknown mechanism parameter")
    x=Dict{String,Float64}()
    for (name,p) in card.parameters
        v=get(configured,name,p.value)
        card_number(v) && p.lo<=v<=p.hi ||
            card_fail("interface_parameter","$name outside its declared SI tuning interval")
        x[name]=name==card.error_parameter ? v*(1+sample) : v
    end
    merge!(x,host)
    if !all(k->haskey(x,k) && first(card.domain[k])<=x[k]<=last(card.domain[k]),keys(card.domain))
        strict && throw(DomainError(x,"mechanism $(card.id) outside the declared static domain"))
        return nothing
    end
    Dict(name=>Float64(law.evaluate(x)) for (name,law) in card.laws)
end

function prepare_mechanism_module(raw,digest;request=nothing)
    common=("id","kind","category","priority","fidelity","source","assumptions","verification_tier",
        "domain","uncertainty","holdout","checks","calibration","calibration_sources","oracle","interface","subgraph")
    Set(keys(raw)) ⊆ Set(common) || card_fail("unsupported_subgraph","unknown mechanism card field")
    id,category,tier=String(raw["id"]),String(raw["category"]),String(raw["verification_tier"])
    valid_card_id(category) || card_fail("invalid_category","mechanism category must be portable")
    (haskey(mechanism_registry(),id) || haskey(IR.semantic_model_registry(),id) ||
        haskey(IR.physical_constraint_registry(),id)) && card_fail("duplicate_id",id)
    card_source(raw["source"]) && card_text(raw["fidelity"]) && !isempty(raw["assumptions"]) &&
        all(card_text,raw["assumptions"]) || card_fail("missing_source","literature and physical assumptions required")
    priority=raw["priority"]
    priority isa Integer && !(priority isa Bool) && priority>0 || card_fail("invalid_priority","positive integer priority required")
    tier in ("analytic_identity","independent_reference","oracle_calibrated") ||
        card_fail("verification_tier","unknown mechanism evidence tier")
    tier=="oracle_calibrated" && validate_oracle_provenance(raw)
    interface=raw["interface"]
    Set(keys(interface))==Set(("required_host_ports","optional_host_ports","tunable_parameters")) ||
        card_fail("input_signature","declare required, optional, and tunable interface ports")
    required,optional,tunable=(interface[k] for k in ("required_host_ports","optional_host_ports","tunable_parameters"))
    all(k->!Accounting.constraint_limit_port(k),[collect(keys(required));collect(keys(optional));collect(keys(tunable))]) ||
        card_fail("constraint_limit_input","mechanism ports cannot bind ratings or limits")
    anchor=intersect(keys(required),keys(MODULE_CONNECTIONS))
    length(anchor)==1 || card_fail("input_signature","a mechanism must bind one typed physical connection")
    role=only(anchor)
    spec=MODULE_CONNECTIONS[role]
    expected=merge(spec.context,Dict(role=>spec.unit))
    haskey(required,role) && isempty(intersect(keys(required),keys(optional))) &&
        union(keys(required),keys(optional))==Set(keys(expected)) ||
        card_fail("input_signature","unsupported or incomplete physical connection signature")
    for (k,unit) in expected
        shape=endswith(unit,"/m^3") || role==k=="open_end_escape_frequency" ? "cells" : "scalar"
        port=haskey(required,k) ? required[k] : optional[k]
        port["unit"]==unit && port["shape"]==shape &&
            Set(keys(port))==Set(("unit","shape")) ||
            card_fail("input_signature","wrong SI unit or shape at $k")
    end
    parameters=Dict{String,Any}()
    types=Dict(name=>TypeSpec(unit,:scalar) for (name,unit) in spec.context)
    sub=raw["subgraph"]
    required_sections=Set(("computed_processes","conserved_processes","constraints","evidence_output"))
    sections=Set(keys(sub))
    required_sections ⊆ sections && sections ⊆ union(required_sections,("parameters","stores","boundaries")) ||
        card_fail("unphysical_open_reservoir","unsupported releases or unmetered subgraph declarations")
    fixed=get(sub,"parameters",Dict())
    isempty(intersect(keys(fixed),keys(tunable))) ||
        card_fail("interface_parameter","fixed and tunable parameters overlap")
    for (name,value) in fixed
        Set(keys(value))==Set(("unit","value")) ||
            card_fail("interface_parameter","fixed parameters require a unit and value")
        Accounting.constraint_limit_port(name) &&
            card_fail("constraint_limit_input","engineering limits cannot drive a mechanism")
    end
    settings=merge(Dict(k=>merge(v,Dict("lo"=>v["value"],"hi"=>v["value"])) for (k,v) in fixed),tunable)
    for (name,p) in settings
        valid_card_id(name) && !haskey(types,name) && Set(keys(p))==Set(("unit","value","lo","hi")) ||
            card_fail("interface_parameter","invalid mechanism parameter $name")
        all(card_number,(p["lo"],p["hi"],p["value"])) && 0<p["lo"]<=p["value"]<=p["hi"] ||
            card_fail("interface_parameter","$name needs a positive SI interval")
        types[name]=card_type(Dict("unit"=>p["unit"],"shape"=>"scalar"))
        parameters[name]=(;lo=p["lo"],hi=p["hi"],value=p["value"],unit=p["unit"])
    end
    domain=card_domain(raw["domain"],types)
    un=raw["uncertainty"]
    uncertainty=card_error(un,domain.conditions,id)
    error_parameter=String(un["parameter"])
    haskey(tunable,error_parameter) || card_fail("invalid_uncertainty","sampled mechanism parameter is missing")
    for (name,p) in parameters
        lo,hi=domain.bounds[name]
        factors=name==error_parameter ? (1+un["lower"],1+un["upper"]) : (1,1)
        lo<=p.lo*factors[1]<=p.hi*factors[2]<=hi ||
            card_fail("invalid_domain","$name tuning and uncertainty exceed its verified domain")
    end

    store_spec=Dict("unit"=>"J","shape"=>"scalar","initial_value"=>0.0)
    stores=get(sub,"stores",Dict())
    allowed_stores=role=="pulsed_magnetic_energy" ? Dict("capacitor_inventory"=>store_spec) : Dict()
    all(k->haskey(allowed_stores,k) && stores[k]==allowed_stores[k] && card_number(stores[k]["initial_value"]),keys(stores)) ||
        card_fail("unphysical_open_reservoir","only zero-initial-energy owned stores can be attached")
    module_flow_contract(sub["conserved_processes"],spec,get(sub,"boundaries",Dict()))
    declared=sub["computed_processes"]
    Set(keys(declared))==Set(keys(spec.outputs)) || card_fail("output_contract","physical connection requires all bounded outputs")
    laws=Dict{String,Any}()
    for (name,row) in declared
        Set(keys(row))==Set(("inputs","expression")) ||
            card_fail("unsupported_subgraph","computed mechanism process accepts a typed expression and inputs")
        refs=String.(row["inputs"])
        allunique(refs) && all(in(keys(types)),refs) || card_fail("input_signature","undeclared or repeated computed process input")
        output=TypeSpec(first(spec.outputs[name]),:scalar)
        laws[name]=compile_card_expression(id*"_"*name,row["expression"],
            Dict(k=>types[k] for k in refs),output)
    end
    box=module_box_values(laws,domain.bounds)
    for (name,interval) in box
        _,lo,hi=spec.outputs[name]
        isfinite(interval) && lo<interval.lo<=interval.hi<hi ||
            card_fail("nonpassive_conversion","$name leaves its strictly dissipative physical range")
    end
    if role=="open_end_escape_frequency"
        box["coupled_power"].hi<box["wall_power"].lo ||
            card_fail("nonpassive_conversion","coupled power must be strictly below wall input across the supported domain")
    end
    if role=="charged_end_exhaust"
        box["bias_fraction"].hi<box["conversion_fraction"].lo ||
            card_fail("nonpassive_conversion","bias overhead must be tracked separately inside the supported conversion range")
    end
    constraints=sub["constraints"]
    keys(constraints)==keys(spec.limits) || card_fail("missing_constraints","declare the connection's engineering constraints")
    for (id_limit,row) in constraints
        Set(keys(row))==Set(("unit","upper","basis")) && row["unit"]==spec.limits[id_limit] &&
            card_number(row["upper"]) && row["upper"]>0 && card_text(row["basis"]) ||
            card_fail("constraint_contract","invalid $id_limit boundary limit")
    end

    measured=String(sub["evidence_output"])
    evidence_law=laws[measured]
    evidence_inputs=Dict(k=>types[k] for k in declared[measured]["inputs"])
    evidence_bounds=Dict(k=>domain.bounds[k] for k in keys(evidence_inputs))
    evidence=validate_card_evidence(raw,evidence_inputs,TypeSpec(first(spec.outputs[measured]),:scalar),
        evidence_law.evaluate,evidence_bounds,uncertainty.factor)
    request===nothing || (request.kind==raw["kind"] && request.target==category) ||
        card_fail("request_mismatch","mechanism card does not supply the requested mechanism category")
    form_status=tier=="analytic_identity" ? "sensitivity_band_only" :
        tier=="oracle_calibrated" ? "oracle_calibrated_reference" : "independent_reference_checked"
    error=merge(uncertainty.error,Dict("verification_tier"=>tier,"model_form_status"=>form_status,
        "effect"=>"relative_parameter","parameter"=>error_parameter))
    card=(;id,category,kind="mechanism_module",target=category,digest,role,
        contract=(;priority),tier,form_status,domain=domain.bounds,parameters,error_parameter,error,laws,
        identity=(role,sort!([name=>law.identity for (name,law) in laws];by=first)),
        evidence=evidence.evidence,constraints,raw,stores=merge(allowed_stores,stores))
    audit=audit_mechanism_module(card)
    (;card...,audit)
end

# Ports appear only where the checked host actually supplies the associated
# conserved source. Design names and the order of cards play no part.
function shell_module_ports(config)
    g,t=config["geometry"],config["transport"]
    host=Dict{String,Dict{String,Float64}}()
    haskey(config,"plant") || return host
    target=get(config,"target",nothing)
    bulk=concept_parallel_bulk(g,t)
    if bulk in ("gas_dynamic","open_shell_gas_dynamic") && g["metric"]=="cylindrical"
        if target!==nothing && !haskey(config["plant"],"direct_recovery_fraction")
            host["charged_end_exhaust"]=Dict("collector_area"=>Float64(target["base_area_m2"]))
        end
        if !haskey(t,"end_barrier_V")
            area=2π*g["radius_m"]^2/get(g,"mirror_ratio",1.0)
            area>0 && (host["open_end_escape_frequency"]=Dict("antenna_area"=>area))
        end
    end
    sol=get(config,"sol_two_zone",nothing)
    if sol!==nothing && target!==nothing &&
            (haskey(config,"dt_fuel") || haskey(config,"fuel_mixture"))
        host["seeded_sol_exhaust"]=Dict("core_penetration"=>sol["core_penetration"],
            "base_concentration"=>sol["impurity_fraction"],"mean_charge"=>sol["mean_charge"])
    end
    dynamics=get(config,"radial_dynamics",Dict())
    circuit=get(dynamics,"coaxial_circuit",nothing)
    if circuit!==nothing && g["metric"]=="cylindrical"
        host["pulsed_magnetic_energy"]=Dict("period"=>dynamics["period_s"],"winding_resistance"=>circuit["resistance_ohm"])
    end
    host
end

function shell_module_bindings(config;error_sample=Dict{String,Float64}())
    entries=get(config,"mechanism_modules",[])
    result=Dict{String,Any}()
    isempty(entries) && return result
    ports=shell_module_ports(config)
    for entry in entries
        Set(keys(entry)) ⊆ Set(("id","parameters")) || card_fail("input_signature","unknown mechanism attachment field")
        id=entry["id"]
        card=get(mechanism_registry(),id,nothing)
        card===nothing && card_fail("missing_mechanism_module","$id is not mounted in the active model library")
        haskey(result,card.role) && card_fail("occupied_mechanism_port","the conserved connection already has an attachment")
        host=get(ports,card.role,nothing)
        host===nothing && card_fail("incompatible_mechanism_port","$id needs $(card.role) on the host")
        v=module_values(card,host,get(entry,"parameters",Dict());sample=get(error_sample,id,0.0))
        result[card.role]=(;card,host,values=v)
    end
    result
end

function shell_module_metadata(modules)
    [Dict{String,Any}("id"=>m.card.id,"category"=>m.card.category,"sha256"=>m.card.digest,"connection"=>k,
        "fidelity"=>m.card.raw["fidelity"],"source"=>m.card.raw["source"],"parameters"=>m.values,
        "uncertainty"=>m.card.error,"verification_tier"=>m.card.tier,"constraints"=>m.card.constraints)
        for (k,m) in sort!(collect(modules);by=first)]
end

module_name(m,suffix)=m.card.id*"__"*suffix

function retain_compatible_mechanism_modules!(config;inherited=[])
    entries=[get(config,"mechanism_modules",[]);inherited]
    isempty(entries) && return config
    ports=shell_module_ports(config)
    used=Set{String}()
    kept=Dict{String,Any}[]
    for entry in entries
        card=get(mechanism_registry(),entry["id"],nothing)
        card===nothing && card_fail("missing_mechanism_module",entry["id"])
        haskey(ports,card.role) && card.role ∉ used || continue
        module_values(card,ports[card.role],get(entry,"parameters",Dict());strict=false)===nothing && continue
        push!(kept,deepcopy(entry))
        push!(used,card.role)
    end
    if isempty(kept)
        delete!(config,"mechanism_modules")
    else
        config["mechanism_modules"]=sort!(kept;by=e->e["id"])
    end
    config
end

function attach_mechanism_module(config,id::AbstractString;parameters=Dict())
    child=deepcopy(config)
    entry=Dict{String,Any}("id"=>String(id))
    isempty(parameters) || (entry["parameters"]=Dict{String,Any}(parameters))
    child["mechanism_modules"]=sort!([get(child,"mechanism_modules",Dict{String,Any}[]);entry];by=e->e["id"])
    shell_module_bindings(child)
    child
end

function detach_mechanism_module(config,id::AbstractString)
    child=deepcopy(config)
    entries=get(child,"mechanism_modules",[])
    kept=filter(e->e["id"]!=id,entries)
    length(kept)<length(entries) || card_fail("missing_mechanism_module",String(id))
    isempty(kept) ? delete!(child,"mechanism_modules") : (child["mechanism_modules"]=kept)
    child
end

function swap_mechanism_module(config,from::AbstractString,to::AbstractString;parameters=Dict())
    cards=mechanism_registry()
    from!=to && haskey(cards,from) && haskey(cards,to) && cards[from].role==cards[to].role ||
        card_fail("incompatible_mechanism_port","replacement must use the same conserved connection")
    attach_mechanism_module(detach_mechanism_module(config,from),to;parameters)
end

function eligible_mechanism_modules(config)
    isempty(mechanism_registry()) && return []
    ports=shell_module_ports(config)
    occupied=Set(mechanism_registry()[e["id"]].role for e in get(config,"mechanism_modules",[]))
    sort!([card for card in values(mechanism_registry()) if haskey(ports,card.role) &&
        card.role ∉ occupied && module_values(card,ports[card.role];strict=false)!==nothing];
        by=card->(-card.contract.priority,card.id))
end

mechanism_coordinate(id,param)=Symbol("mechanism_module:"*id*":"*param)

function concept_module_coordinates(config)
    Symbol[mechanism_coordinate(entry["id"],name)
        for entry in get(config,"mechanism_modules",[])
        for (name,limits) in sort!(collect(mechanism_registry()[entry["id"]].parameters);by=first)
        if limits.lo<limits.hi]
end

function step_module_coordinate!(config,coordinate,ratio)
    _,id,name=split(string(coordinate),':')
    entry=only(e for e in config["mechanism_modules"] if e["id"]==id)
    pars=get!(Dict{String,Any},entry,"parameters")
    limits=mechanism_registry()[id].parameters[name]
    current=get(pars,name,limits.value)
    candidate=clamp(current*ratio,limits.lo,limits.hi)
    candidate!=current || card_fail("interface_parameter","mechanism parameter is at its tuning boundary")
    pars[name]=candidate
    shell_module_bindings(config)
    config
end

function module_support_errors(compilation)
    Dict("module:"*m["id"]=>m["uncertainty"]
        for m in get(compilation.model.physical_task,"mechanism_modules",[]))
end

"""Reconcile a small isolated host through the same typed lowerer, DAE and system ledger."""
function audit_mechanism_module(card)
    # This fixture exposes controlled ports and meters at matched nominal SI
    # conditions. Literature holdouts and full-shell replay are separate gates.
    host=Dict(k=>(lo+hi)/2 for (k,(lo,hi)) in card.domain if !haskey(card.parameters,k))
    values=module_values(card,host)
    role=card.role
    drive=100.0
    incident=100.0
    gross,loss,aux=if role=="charged_end_exhaust"
        captured=incident*values["intercept_fraction"]
        converted=captured*values["conversion_fraction"]
        converted,incident-converted,captured*values["bias_fraction"]
    elseif role=="open_end_escape_frequency"
        # The rate is reduced with the same Boltzmann attenuation law.
        loss=incident*exp(-values["barrier_voltage"]/1000)
        0.0,loss,values["wall_power"]
    elseif role=="seeded_sol_exhaust"
        charge=values["seed_increment"]*host["core_penetration"]*host["mean_charge"]
        charge>0 || card_fail("unphysical_open_reservoir","seed penetration must penalize the core")
        0.0,incident+charge*incident,0.0
    else
        recovered=incident*values["conversion_fraction"]
        recovered,incident-recovered,0.0
    end
    loss>0 && gross<incident && aux>=0 ||
        card_fail("nonpassive_conversion","isolated host needs explicit positive heat loss and bounded electrical recovery")
    id="isolated_module_host"
    stores=Dict{String,Any}[]
    parameters=Dict{String,Any}[]
    processes=Dict{String,Any}[]
    boundaries=Dict{String,Any}[]
    categories=Dict{String,String}()
    uses=Dict{String,String}()
    owners=Dict{String,String}()
    inventories=String[]
    function store(name,initial)
        owners[name]=name
        push!(stores,Dict("id"=>name,"quantity"=>"energy","unit"=>"J","shape"=>"scalar",
            "region_id"=>"test_host","ownership"=>name,"energy_role"=>"inventory","initial_value"=>initial,
            "reference_scale"=>max(initial,1.0),"reference_rate_scale"=>max(initial,1.0),
            "thermal"=>false,"physical_domain"=>"positive","initial_role"=>"independent"))
    end
    function transfer(name,reservoir,power,category,use)
        iszero(power) && return
        coefficient=use=="input" ? 1.0 : -1.0
        categories[name]=category
        uses[name]=use
        input="power_"*name
        process=name*"_port"
        push!(parameters,Dict("id"=>input,"unit"=>"W","shape"=>"scalar","value"=>power))
        push!(boundaries,Dict("id"=>name,"exchange_type"=>"power","external_medium"=>name,
            "category"=>use,"side"=>"system_boundary_exchange","sign"=>-coefficient))
        push!(processes,Dict("id"=>process,"balance_kind"=>"external_boundary","boundary_id"=>name,
            "inputs"=>Dict("p"=>"parameter:"*input),"expression"=>Dict("root"=>"out",
                "nodes"=>Dict("out"=>benchmark_node("scale","W","scalar","\$p"))),
            "contributions"=>[Dict("store"=>reservoir,"coefficient"=>coefficient,"unit"=>"1")]))
        push!(inventories,process*":"*reservoir)
    end
    store("source_inventory",1000.0)
    transfer("host_input","source_inventory",drive,"heat","input")
    transfer("recovered_electric","source_inventory",gross,"electric","useful_output")
    transfer("explicit_heat_loss","source_inventory",loss,"heat","loss")
    if aux>0
        store("utility_inventory",1000.0)
        transfer("wall_electric","utility_inventory",aux,"electric","input")
        transfer("utility_rejection","utility_inventory",aux,"heat","loss")
    end
    task=Dict{String,Any}("scope"=>"Isolated physical mechanism port audit",
        "energy_boundary"=>"Conserved module ports and utility meter","initial_time_s"=>0.0,
        "missing_physics"=>[card.error["unquantified"]],
        "require_step_balance"=>true,"boundary_categories"=>categories,"boundary_uses"=>uses,
        "absent_boundary_categories"=>Dict(k=>"No $k crosses this fixture" for k in
            setdiff(["heat","material","electric","mechanical"],collect(Base.values(categories)))),
        "system_energy_contract"=>Dict("complete_boundary"=>true,"scope"=>"isolated mechanism port audit",
            "required_contributions"=>inventories,"required_contributions_basis"=>"All measured fixture ports",
            "inventory_owners"=>owners,"release_processes"=>String[]))
    bind_shell_plant!(task,Dict("wall_plug_efficiency"=>[1.0,1.0,1.0],"meter_relative_error"=>0.0),
        ["host_input"],categories,uses,processes,String[])
    basin=Dict("candidate"=>Dict("id"=>id,"name"=>id,"format_version"=>1),
        "semantic"=>Dict("version"=>1,"model_id"=>id,"regions"=>[Dict("id"=>"test_host",
            "owner"=>"isolated module port","geometry_kind"=>"lumped")],"stores"=>stores,"parameters"=>parameters,
            "conserved_processes"=>processes,"boundaries"=>boundaries,"physical_task"=>task))
    compilation=with_registry_context(RegistryContext()) do
        lower_semantic_model(basin)
    end
    candidate=compilation.candidate
    validate_candidate!(candidate)
    IR._validate_unbound_conserved_rates(candidate)
    plan=build_execution_plan(candidate)
    initial=Solvers.consistent_initialize(candidate,plan;tolerance=1e-10)
    initial.status==:converged || card_fail("isolated_host_dae","consistent module initialization failed")
    solved=solve_trajectory(candidate;plan,y0=initial.evaluation.y,initial_evaluation=initial.evaluation,
        dt=0.01,end_time=0.03,tolerance=1e-10)
    solved.status==:converged || card_fail("isolated_host_dae","isolated module trajectory did not converge")
    report=Accounting.semantic_conserved_report(compilation,initial.evaluation,solved.trajectory;balance_tolerance=1e-6)
    residual=maximum(concept_conservation(report))
    residual<1e-6 || card_fail("isolated_host_conservation","independent residual $residual exceeds 1e-6")
    energy=report["system_energy"]
    ledger=report["classified_boundary_ledger"]["boundaries"]
    measured(bid,key)=get(get(ledger,bid,Dict()),key,0.0)
    wanted_loss=(loss+aux)*0.03
    actual_loss=energy["useful_boundary"]["loss_J"]
    gross_J=measured("recovered_electric","energy_output_J")
    electric_J=measured("wall_electric","energy_input_J")
    all(isapprox(a,b;rtol=1e-9,atol=1e-10) for (a,b) in
        ((actual_loss,wanted_loss),(gross_J,gross*0.03),(electric_J,aux*0.03))) ||
        card_fail("isolated_host_meter","physical loss or electric boundary is missing from the accepted trajectory")
    Dict("status"=>"computed","maximum_relative_conservation_defect"=>residual,"loss_J"=>actual_loss,
        "gross_electric_output_J"=>gross_J,"auxiliary_electric_input_J"=>electric_J,
        "inventory_depletion_J"=>energy["inventory_depletion_J"],"solved_steps"=>length(solved.trajectory))
end
