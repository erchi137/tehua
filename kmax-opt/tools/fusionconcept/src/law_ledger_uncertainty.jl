# Error declarations for saved ledger meters bound the integrated quantity,
# including upstream feedback. A local rate error is reusable only for a
# state-independent executable rate on the entire metered path.
function _ledger_meter_interval(value, declarations, id; direct_errors=Any[])
    _q_number(value) && value>=0 || throw(ArgumentError("ledger meter $id is not a nonnegative measured energy"))
    if haskey(declarations,id)
        error=declarations[id]
        error isa AbstractDict && get(error,"scope","")=="integrated_meter" &&
            all(k->_q_basis(get(error,k,nothing)),("source","fidelity","validation")) ||
            throw(ArgumentError("ledger meter $id needs a sourced and independently validated integrated-meter envelope"))
        bounded=only(_model_observation_bounds([value],error,"J"))
    elseif length(direct_errors)==1
        bounds=_direct_relative_bounds([value],only(direct_errors))
        bounds===nothing && throw(ArgumentError("ledger meter $id has no applicable integrated bound"))
        bounded=only(bounds)
    else
        throw(ArgumentError("ledger meter $id has no applicable integrated bound"))
    end
    bounded.lo>=0 || throw(DomainError(bounded,"meter $id uncertainty extends below zero energy"))
    bounded
end

function _ledger_direct_errors(compilation,process_ids,samples)
    compilation===nothing && return Any[]
    ids=unique(process_ids)
    length(ids)==1 || return Any[]
    id=only(ids)
    row=get(compilation.source_map["processes"],id,Dict())
    op=get(compilation.candidate.operators,get(row,"model_operator",""),nothing)
    op===nothing && return Any[]
    error=get(op.metadata,"semantic_model_error",nothing)
    error isa AbstractDict || return Any[]
    all(e->e.target.operator!=op.id || compilation.candidate.operators[e.source.operator].kind in (:input_data,:time),
        compilation.candidate.connections) || return Any[]
    all(s->get(get(get(s.operator_traces,op.id,Dict()),"model_output_uncertainty",Dict()),"status","")=="bounded",samples) ||
        return Any[]
    Any[error]
end

function _plant_efficiency(definition,key)
    specification=get(definition,key,nothing)
    specification isa AbstractDict && _q_basis(get(specification,"basis",nothing)) ||
        throw(ArgumentError("$key requires an efficiency and basis"))
    nominal=get(specification,"value",nothing)
    _q_number(nominal) && 0<nominal<=1 || throw(ArgumentError("$key must be in (0,1]"))
    error=get(specification,"uncertainty",nothing)
    bounds=error isa AbstractDict ? only(_model_observation_bounds([nominal],error,"1")) : nothing
    bounds===nothing || 0<bounds.lo<=bounds.hi<=1 || throw(ArgumentError("$key bounds must be in (0,1]"))
    (;nominal,bounds)
end

"""Integrated meter components only. Does not certify a regime or an engineering gain."""
function plant_conversion_meters(energy,boundaries,definition,uses)
    drive=_q_ids(definition,"delivered_drive_inputs";allow_empty=false)
    heat=_q_ids(definition,"thermal_outputs";allow_empty=_q_basis(get(definition,"absent_thermal_recovery_basis",nothing)))
    auxiliary=_q_ids(definition,"auxiliary_inputs";allow_empty=true)
    direct=haskey(definition,"gross_electric_outputs") ?
        _q_ids(definition,"gross_electric_outputs";allow_empty=true) : String[]
    allunique(vcat(drive,heat,auxiliary,direct)) || throw(ArgumentError("plant meter ports overlap"))
    uses isa AbstractDict && get(energy["useful_boundary"],"status","")=="computed" ||
        throw(ArgumentError("plant conversion requires classified, measured system boundary roles"))
    function meter(id,key,domain,allowed_roles)
        b=boundaries[id]
        get(b,"status","")=="computed" && get(b,"domain",get(b,"category",nothing))==domain &&
            get(uses,id,nothing) in allowed_roles ||
            throw(ArgumentError("meter $id is missing or has an incompatible plant boundary role"))
        value=b[key]
        _q_number(value) && value>=0 || throw(ArgumentError("meter $id has invalid energy"))
        value
    end
    for (id,b) in boundaries
        haskey(b,"energy_input_J") || continue
        if b["energy_input_J"]>0 && !(id in drive || id in auxiliary)
            throw(ArgumentError("plant input $id has no recirculating consumption classification"))
        end
        if get(b,"domain",get(b,"category",nothing))=="electric" && b["energy_output_J"]>0 && !(id in direct)
            throw(ArgumentError("plant electric output $id is unclassified"))
        end
        if get(b,"domain",get(b,"category",nothing))=="heat" && b["energy_output_J"]>0 &&
                get(uses,id,nothing)=="useful_output" && !(id in heat)
            throw(ArgumentError("useful heat output $id is unclassified"))
        end
    end
    isempty(auxiliary) && !_q_basis(get(definition,"absent_auxiliary_basis",nothing)) &&
        throw(ArgumentError("lack of auxiliary draw requires evidence"))
    conditioned=haskey(definition,"conditioned_fuel_enthalpy_inputs") ?
        _q_ids(definition,"conditioned_fuel_enthalpy_inputs";allow_empty=true) : String[]
    issubset(Set(conditioned),Set(drive)) || throw(ArgumentError("conditioned fuel needs a declared drive meter"))
    delivered=Dict(id=>meter(id,"energy_input_J",id in conditioned ? "material" : "heat",("input",)) for id in drive)
    recovered=Dict(id=>meter(id,"energy_output_J","heat",("useful_output",)) for id in heat)
    aux=Dict(id=>meter(id,"energy_input_J","electric",("input",)) for id in auxiliary)
    out=Dict(id=>meter(id,"energy_output_J","electric",("useful_output",)) for id in direct)
    wall=_plant_efficiency(definition,"wall_plug_efficiency")
    delivered_total=sum(values(delivered))
    thermal_total=sum(values(recovered);init=0.0)
    wall_draw=delivered_total/wall.nominal
    converted=isempty(heat) ? 0.0 : thermal_total*_plant_efficiency(definition,"thermal_efficiency").nominal
    aux_total=sum(values(aux);init=0.0)
    gross=converted+sum(values(out);init=0.0)
    recirc=wall_draw+aux_total
    meters=Dict("drive"=>delivered,"thermal"=>recovered,"auxiliary"=>aux,"electric_output"=>out)
    Dict{String,Any}("meters"=>meters,"delivered_drive_J"=>delivered_total,"wall_plug_draw_J"=>wall_draw,
        "driver_conversion_loss_J"=>wall_draw-delivered_total,
        "recoverable_thermal_J"=>thermal_total,"thermal_conversion_loss_J"=>thermal_total-converted,
        "auxiliary_draw_J"=>aux_total,"gross_electric_output_J"=>gross,"recirculating_input_J"=>recirc,
        "net_electric_output_J"=>gross-recirc,"basis"=>definition["basis"],"metering"=>"plant_conversions")
end

"""Read the existing boundary meters without assigning an operating regime."""
function finite_electric_observation(report,task)
    ledger=report["system_energy"]
    def=get(get(task,"system_energy_contract",Dict()),"engineering_gain",nothing)
    def isa AbstractDict && get(def,"complete_electric_boundary",false)===true &&
        haskey(def,"wall_plug_efficiency") && get(ledger,"status","")=="computed" || return nothing
    try
        boundaries=report["classified_boundary_ledger"]["boundaries"]
        meters=plant_conversion_meters(ledger,boundaries,def,task["boundary_uses"])
        merge(meters,Dict("scope"=>"finite window at the declared conversion factors"))
    catch err
        err isa Union{ArgumentError,KeyError,DimensionMismatch,DomainError} || rethrow()
        Dict("status"=>"unavailable","reason"=>sprint(showerror,err))
    end
end

function _plant_conversion_account!(result,energy,boundaries,definition,uses)
    merge!(result,plant_conversion_meters(energy,boundaries,definition,uses))
    gross,recirc=result["gross_electric_output_J"],result["recirculating_input_J"]
    if recirc<=max(abs(energy["balance_defect_J"]),64eps(Float64)*max(recirc,gross))
        return merge!(result,Dict("status"=>"undefined","reason"=>"recirculating input is unresolved"))
    end
    merge!(result,Dict("status"=>"computed","value"=>gross/recirc-1))
end

function _bounded_quotient(top,bottom;offset=0.0,resolution=0.0)
    bottom.lo>resolution || throw(DomainError(bottom,"recirculating or delivered drive lower bound is unresolved"))
    top/bottom-ModelInterval(offset)
end

function _ledger_gain_interval(energy,boundaries,task,samples;compilation=nothing,
        contract=get(task,"system_energy_contract",nothing))
    meters=get(task,"ledger_uncertainty",Dict())
    meters isa AbstractDict || throw(ArgumentError("ledger_uncertainty must be a table"))
    function boundary_bound(id,value,direction)
        errors=_ledger_direct_errors(compilation,get(boundaries[id],"processes",String[]),samples)
        _ledger_meter_interval(value,meters,"$direction:$id";direct_errors=errors)
    end
    boundary_sum(items,direction)=sum((boundary_bound(id,v,direction) for (id,v) in items);init=ModelInterval(0))
    result=Dict{String,Any}("method"=>"deterministic_interval_enclosure",
        "scope"=>"declared model and meter uncertainty over the saved trajectory window")
    for name in ("Q_sci","Q_eng")
        report=get(energy,name=="Q_sci" ? "fusion_q" : name,Dict())
        row=Dict{String,Any}("status"=>"unknown","nominal"=>get(report,"value","unknown"),"lower"=>"unknown")
        result[name]=row
        energy[name*"_lower"]="unknown"
        if get(report,"status","")!="computed"
            row["reason"]=get(report,"reason","nominal gain is unavailable")
            continue
        end
        try
            if name=="Q_sci"
                top=sum((_ledger_meter_interval(p["release_J"],meters,"release:$id";
                        direct_errors=_ledger_direct_errors(compilation,[id],samples)) for (id,p) in report["reactions"]);init=ModelInterval(0))
                bottom=sum((begin
                        processes=get(p,"processes",String[])
                        ids=sort!(String.(processes))
                        # Contributions with multiple meters can have different bounds.
                        id=get(p,"boundary",join(ids,","))
                        store=get(p,"receiving_store","")
                        key="q_drive:$id:$store"
                        if !haskey(meters,key) && haskey(p,"boundary") &&
                                boundaries[id]["energy_input_J"]==p["input_J"]
                            boundary_bound(id,p["input_J"],"input")
                        else
                            _ledger_meter_interval(p["input_J"],meters,key;
                                direct_errors=_ledger_direct_errors(compilation,processes,samples))
                        end
                    end for p in report["drive_contributions"]);init=ModelInterval(0))
                bound=_bounded_quotient(top,bottom;resolution=report["effective_input_resolution_J"])
            else
                definition=contract["engineering_gain"]
                if get(report,"metering","")=="plant_conversions"
                    p=report["meters"]
                    wall=_plant_efficiency(definition,"wall_plug_efficiency").bounds
                    eta=isempty(p["thermal"]) ? ModelInterval(0.0) : _plant_efficiency(definition,"thermal_efficiency").bounds
                    wall!==nothing && eta!==nothing || throw(ArgumentError("plant efficiencies lack uncertainty bounds"))
                    top=boundary_sum(p["thermal"],"output")*eta + boundary_sum(p["electric_output"],"output")
                    bottom=boundary_sum(p["drive"],"input")/wall + boundary_sum(p["auxiliary"],"input")
                else
                    top=boundary_sum(Dict(id=>boundaries[id]["energy_output_J"] for id in definition["gross_electric_outputs"]),"output")
                    bottom=boundary_sum(Dict(id=>boundaries[id]["energy_input_J"] for id in definition["recirculating_inputs"]),"input")
                end
                bound=_bounded_quotient(top,bottom;offset=1.0,resolution=abs(energy["balance_defect_J"]))
                # Direct interval subtraction preserves the shared electric
                # meters. A ratio lower bound times nominal draw does not.
                if haskey(report,"net_electric_output_J")
                    net=top-bottom
                    report["net_electric_lower_J"]=min(net.lo,report["net_electric_output_J"])
                    report["net_electric_upper_J"]=max(net.hi,report["net_electric_output_J"])
                end
            end
            lower=min(bound.lo,report["value"])
            upper=max(bound.hi,report["value"])
            merge!(row,Dict("status"=>"bounded","lower"=>lower,"upper"=>upper,
                "numerator_bounds_J"=>_bounds(top),"denominator_bounds_J"=>_bounds(bottom)))
            energy[name*"_lower"]=lower
            report["lower"]=lower
            report["upper"]=upper
        catch err
            err isa Union{ArgumentError,KeyError,DomainError,DimensionMismatch} || rethrow()
            row["reason"]=sprint(showerror,err)
        end
    end
    result["status"]=any(get(result[name],"status","")=="bounded" for name in ("Q_sci","Q_eng")) ? "bounded_where_supported" : "unknown"
    result
end
