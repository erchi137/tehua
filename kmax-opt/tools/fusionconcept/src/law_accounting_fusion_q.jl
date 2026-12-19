function _q_ids(contract,key;allow_empty=false)
    ids=get(contract,key,nothing)
    ids isa AbstractVector && (allow_empty || !isempty(ids)) && all(_q_basis,ids) && allunique(ids) ||
        throw(ArgumentError("fusion Q needs an explicit, unique $key list"))
    String.(ids)
end

function _nuclear_inventory(rows)
    rows isa AbstractVector && !isempty(rows) || throw(ArgumentError("a nuclear channel stage needs typed participants"))
    inventory=Dict{Tuple{Int,Int},Int}()
    for row in rows
        a=get(row,"nucleon_number",nothing);z=get(row,"charge_number",nothing);n=get(row,"count",nothing)
        all(x->_q_number(x) && isinteger(x),(a,z,n)) && a>=1 && 0<=z<=a && n>0 ||
            throw(ArgumentError("invalid nuclear stage participant"))
        key=(Int(a),Int(z));inventory[key]=get(inventory,key,0)+Int(n)
    end
    inventory
end

_nuclear_totals(inventory)=ntuple(i->sum(key[i]*count for (key,count) in inventory;init=0),2)

function verify_nuclear_mass_defect(reactants,products,event_energy)
    reactants!=products || throw(ArgumentError("a nuclear release requires net conversion of nuclides"))
    all(k->haskey(NUCLEAR_ATOMIC_MASS_U,k),union(keys(reactants),keys(products))) ||
        throw(ArgumentError("evaluated ground-state mass missing for a nuclear participant"))
    defect=nuclear_mass_defect_J(reactants,products)
    # The declared D–T partition is rounded to 0.1 MeV per product.
    defect>0 && isapprox(event_energy,defect;rtol=1e-3,atol=0.0) ||
        throw(ArgumentError("declared nuclear release disagrees with the evaluated mass defect"))
    defect
end

"""Check a source-backed reaction mechanism against the executed event endpoints."""
function system_nuclear_channel(channel,participants,event_energy)
    channel isa AbstractDict && _q_basis(get(channel,"source",nothing)) ||
        throw(ArgumentError("executed event has no source-backed nuclear channel model"))
    kind=get(channel,"mechanism","")
    stages=get(channel,"stages",nothing)
    stages isa AbstractVector && length(stages)>=2 && all(s->s isa AbstractDict,stages) ||
        throw(ArgumentError("channel needs a resolved sequence of nuclear stages"))
    table(key)=[_nuclear_inventory(get(stage,key,nothing)) for stage in stages]
    consumed,produced=table("consumed"),table("produced")
    inventory(sign)=_nuclear_inventory([Dict("nucleon_number"=>x.nucleons,"charge_number"=>x.charge,
        "count"=>sign*x.coefficient) for x in participants if sign*x.coefficient>0])
    reactants,products=inventory(-1),inventory(1)
    verify_nuclear_mass_defect(reactants,products,event_energy)
    available=copy(reactants)
    for (left,right) in zip(consumed,produced)
        _nuclear_totals(left)==_nuclear_totals(right) || throw(ArgumentError("nuclear channel stage does not conserve nucleons and charge"))
        for (key,n) in left
            rest=get(available,key,0)-n
            rest>=0 || throw(ArgumentError("nuclear channel stage consumes an unavailable participant"))
            rest==0 ? delete!(available,key) : (available[key]=rest)
        end
        for (key,n) in right;available[key]=get(available,key,0)+n;end
    end
    available==products || throw(ArgumentError("nuclear channel stages differ from the executed products"))
    nominal=get(channel,"event_energy_J",nothing)
    _q_number(nominal) && nominal>0 && isapprox(event_energy,nominal;rtol=1e-10) ||
        throw(ArgumentError("channel release differs from the event model"))
    if kind=="compound_nucleus"
        consumed[1]==reactants && sum(values(consumed[1]))>=2 && sum(values(produced[1]))==1 ||
            throw(ArgumentError("compound-formation stage must bind the complete entrance channel"))
        all(key->key[2]>0,keys(reactants)) && return "fusion"
        # Neutron-induced capture can form and decay through a compound
        # nucleus too. The incident neutron is not charged fusion fuel.
        haskey(reactants,(1,0)) && any(key->key[2]>0,keys(reactants)) &&
            all(key->key[2]>0 || key==(1,0),keys(reactants)) && return "non_fusion"
        throw(ArgumentError("compound entrance contains an unclassified nuclear participant"))
    elseif kind=="direct_transfer"
        length(stages)==2 && sum(values(consumed[1]))==1 && sum(values(produced[1]))==2 &&
            sum(values(consumed[2]))==2 && sum(values(produced[2]))==1 ||
            throw(ArgumentError("direct transfer must resolve a donor, transferred particle, and acceptor"))
        # The transferred fragment is an actual intermediate carried from
        # donor breakup into capture. An unresolvable donor/acceptor assignment
        # cannot establish direct-transfer provenance.
        possibilities=0
        for transferred in keys(produced[1])
            remaining=copy(reactants)
            donor=only(keys(consumed[1]))
            remaining[donor]-=1
            remaining[donor]==0 && delete!(remaining,donor)
            remaining[transferred]=get(remaining,transferred,0)+1
            remaining==consumed[2] && (possibilities+=1)
        end
        possibilities==1 || throw(ArgumentError("transferred intermediate does not have a unique donor and acceptor"))
        return "non_fusion"
    end
    throw(ArgumentError("unsupported nuclear channel mechanism"))
end

"""Verify event count, energy and nuclear mechanism independently of fuel names."""
function system_verify_fusion_event(participants,counts,release,event_energy,channel)
    length(participants)==length(counts)>=2 || throw(ArgumentError("incomplete reaction stoichiometry"))
    all(x->all(_q_number,(x.coefficient,x.nucleons,x.charge)) && !iszero(x.coefficient) &&
        isinteger(x.coefficient) && isinteger(x.nucleons) && isinteger(x.charge) &&
        x.nucleons>=1 && 0<=x.charge<=x.nucleons,participants) ||
        throw(ArgumentError("reaction lacks physical nuclear participant data"))
    iszero(sum(x.coefficient*x.nucleons for x in participants)) &&
        iszero(sum(x.coefficient*x.charge for x in participants)) ||
        throw(ArgumentError("release lacks conserved nuclear event stoichiometry"))
    events=first(counts)
    all(x->_q_number(x) && x>=0 && isapprox(x,events;rtol=1e-10),counts) &&
        _q_number(event_energy) && event_energy>0 && _q_number(release) &&
        isapprox(release,events*event_energy;rtol=1e-10) ||
        throw(ArgumentError("fusion release does not match actual events and energy per event"))
    (events=events,kind=system_nuclear_channel(channel,participants,event_energy))
end

"""Apply one Q contract to actual balance outputs from either ledger adapter."""
function system_fusion_q(task,energy,boundaries,uses,samples,reaction_evidence,drive_evidence;
                         initial_resources,model_evidence)
    q=Dict{String,Any}("status"=>"unknown",
        "numerator_meaning"=>"gross energy released at the modeled fusion events",
        "denominator_meaning"=>"external drive energy delivered across the specified metering boundary",
        "model_evidence"=>model_evidence)
    system_uses_fusion_q(task) || return q
    contract=get(task,"fusion_q",nothing)
    if contract isa AbstractDict
        for key in ("boundary","boundary_basis","window_kind","initial_resource_basis","target","input_resolution_J","absolute_resolution")
            haskey(contract,key) && (q[key]=contract[key])
        end
    end
    q["initial_resources"]=initial_resources
    try
        energy["status"]=="computed" || throw(ArgumentError("conservation ledger unavailable: "*String(get(energy,"reason","incomplete"))))
        accounts=reaction_evidence()
        reactions=Dict(id=>row for (id,row) in accounts if row["channel_kind"]=="fusion")
        excluded=Dict(id=>row for (id,row) in accounts if row["channel_kind"]=="non_fusion")
        q["non_fusion_reactions"]=excluded
        q["excluded_non_fusion_release_J"]=sum((row["release_J"] for row in values(excluded));init=0.0)
        isempty(reactions) && throw(ArgumentError("no verified fusion reaction energy account"))
        q["reactions"]=reactions
        sources=sort!(collect(keys(reactions)))
        releases=Dict(id=>reactions[id]["release_J"] for id in sources)
        all(v->_q_number(v) && v>=0,values(releases)) || throw(ArgumentError("fusion release is negative or nonfinite"))
        q["fusion_yield_J"]=sum(values(releases))
        contract isa AbstractDict || throw(ArgumentError("fusion Q task contract is missing"))
        all(key->_q_basis(get(contract,key,nothing)),("boundary","boundary_basis","initial_resource_basis","target_basis")) ||
            throw(ArgumentError("metering boundary, initial resources and threshold basis must be explicit"))
        kind=get(contract,"window_kind","")
        kind in ("burn_window","integrated_window") ||
            throw(ArgumentError("declare an integrated or burn window; complete-pulse and steady-power claims require additional phase or equilibrium evidence"))
        start=get(contract,"start_s",nothing);stop=get(contract,"end_s",nothing)
        all(_q_number,(start,stop)) && stop>start && samples isa AbstractVector && length(samples)>=2 ||
            throw(ArgumentError("fusion Q needs an explicit nonempty solved observation window"))
        first_t=first(samples).time;last_t=last(samples).time
        time_matches(a,b)=abs(a-b)<=64eps(Float64)*max(abs(a),abs(b),abs(stop-start))
        time_matches(first_t,start) && time_matches(last_t,stop) ||
            throw(ArgumentError("Q window differs from the actual integrated trajectory"))
        q["window"]=Dict("start_s"=>first_t,"end_s"=>last_t,"accepted_steps"=>length(samples)-1,
            "integration"=>"accepted-step right-endpoint integrals from the conservation ledger")
        get(initial_resources,"status","")=="computed" ||
            throw(ArgumentError("initial resource inventories are unavailable"))
        target=get(contract,"target",nothing);floor=get(contract,"input_resolution_J",nothing)
        resolution=get(contract,"absolute_resolution",nothing)
        all(_q_number,(target,floor,resolution)) && target>0 && floor>0 && resolution>0 ||
            throw(ArgumentError("target, input_resolution_J and absolute_resolution must be positive and finite"))
        _q_basis(get(contract,"resolution_basis",nothing)) ||
            throw(ArgumentError("the energy and Q resolutions need a declared basis"))
        q["resolution_basis"]=contract["resolution_basis"]
        drives=_q_ids(contract,"drive_boundaries";allow_empty=true)
        q["drive_boundaries"]=drives
        measured=Set(id for (id,row) in boundaries if haskey(row,"energy_input_J"))
        issubset(Set(drives),measured) || throw(ArgumentError("one or more required drive ports lack a measured energy boundary"))
        uses isa AbstractDict && Set(keys(uses))==measured ||
            throw(ArgumentError("complete physical roles for the measured energy boundaries are missing"))
        all(id->get(boundaries[id],"status","")=="computed",measured) ||
            throw(ArgumentError("an energy port is incomplete"))
        meter=drive_evidence(contract,drives)
        q["metering_evidence"]=meter
        q["system_boundary_outputs_J"]=Dict(id=>boundaries[id]["energy_output_J"] for id in sort!(collect(measured)))
        q["system_losses_J"]=Dict(id=>boundaries[id]["energy_output_J"] for id in sort!(collect(measured))
            if uses[id] in ("loss","bidirectional_loss"))
        q["cut_outflows"]=meter["outflows"]
        q["cut_outflow_J"]=sum((row["output_J"] for row in meter["outflows"]);init=0.0)
        local_outputs=Dict{String,Float64}();local_losses=Dict{String,Float64}()
        for row in meter["outflows"]
            id=get(row,"boundary",get(row,"process",""))
            local_outputs[id]=get(local_outputs,id,0.0)+row["output_J"]
            if row["role"] in ("loss","bidirectional_loss")
                local_losses[id]=get(local_losses,id,0.0)+row["output_J"]
            end
        end
        q["boundary_outputs_J"]=local_outputs
        q["losses_J"]=local_losses
        q["drive_contributions"]=meter["contributions"]
        isempty(meter["contributions"]) && throw(ArgumentError("no verified drive path enters the selected boundary"))
        q["drive_input_by_boundary_J"]=Dict(id=>sum((row["input_J"] for row in meter["contributions"]
            if get(row,"boundary","")==id);init=0.0) for id in drives)
        top=q["fusion_yield_J"]
        bottom=sum((row["input_J"] for row in meter["contributions"]);init=0.0)
        isfinite(top) && isfinite(bottom) && bottom>=0 || throw(ArgumentError("invalid measured fusion or drive energy"))
        q["external_drive_J"]=bottom
        defect=abs(get(energy,"balance_defect_J",0.0))
        roundoff=sum(values(get(energy,"boundary_process_roundoff_bounds_J",Dict()));init=0.0)
        minimum_resolved=max(floor,defect,roundoff,64eps(Float64)*max(top,bottom))
        q["effective_input_resolution_J"]=minimum_resolved
        if bottom<=minimum_resolved
            q["status"]="undefined"
            q["reason"]=bottom==0 ? "measured external drive is zero" : "measured external drive is below the effective energy resolution"
        else
            value=top/bottom
            isfinite(value) || throw(ArgumentError("fusion Q is nonfinite"))
            q["status"]="computed"
            q["value"]=value
            q["threshold_margin"]=value-target
        end
    catch err
        err isa Union{ArgumentError,KeyError,DimensionMismatch,DomainError} || rethrow()
        q["reason"]=sprint(showerror,err)
    end
    q
end
