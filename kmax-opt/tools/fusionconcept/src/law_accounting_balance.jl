"""Independent finite-window balance in one declared quantity and basis.

`contributions` are signed changes of the inventory, already integrated over
the same window; e.g. a boundary outflow has negative sign. The caller must
enumerate required contribution names and supply a positive scale in the unit
of `initial`. Values may be scalars or matching vector/field components.
For a two-part state, `state_roundoff` is the difference between the final
and initial low parts, in the shape and unit of `initial`.
This checks a balance; it does not infer missing physical contributions or
identify an internal transfer as an external boundary.
"""
function independent_balance(initial::TypedPhysicalValue, final::TypedPhysicalValue,
                             contributions::AbstractDict;
                             required::AbstractVector{<:AbstractString},
                             scale::Real, tolerance::Real, scalar_state_roundoff::Real=0.0,
                             state_roundoff=nothing)
    require_type_compatible(final.type,initial.type;context="balance final inventory")
    all(k->k isa AbstractString,keys(contributions)) || throw(ArgumentError("balance contribution names must be strings"))
    names=String.(collect(keys(contributions)))
    length(names)==length(unique(names)) || throw(ArgumentError("balance contribution names must be unique strings"))
    missing=setdiff(String.(required),names)
    isempty(missing) || throw(ArgumentError("missing required balance contribution(s): $(join(sort!(missing), ", "))"))
    isfinite(scale) && scale>0 || throw(ArgumentError("balance scale must be finite and positive"))
    isfinite(tolerance) && tolerance>0 || throw(ArgumentError("balance tolerance must be finite and positive"))
    to_initial(value::TypedPhysicalValue) = begin
        require_type_compatible(value.type,initial.type;context="balance contribution")
        factor=unit_conversion_factor(value.type.unit,initial.type.unit)
        value.value isa Real ? Float64(value.value)*factor : Float64.(value.value).*factor
    end
    first_value=to_initial(initial)
    last_value=to_initial(final)
    signed_total=first_value isa Real ? 0.0 : zeros(size(first_value))
    terms=Dict{String,Any}()
    for name in sort!(names)
        value=contributions[name]
        value isa TypedPhysicalValue || throw(ArgumentError("balance contribution $name must carry an explicit unit and shape"))
        converted=to_initial(value)
        signed_total = signed_total .+ converted
        terms[name]=converted
    end
    delta=last_value .- first_value
    if state_roundoff!==nothing
        iszero(scalar_state_roundoff) && (delta isa Real ?
            state_roundoff isa Real && isfinite(state_roundoff) :
            state_roundoff isa AbstractArray && axes(state_roundoff)==axes(delta) && all(isfinite,state_roundoff)) ||
            throw(ArgumentError("invalid or duplicate compensated inventory offset"))
        delta+=state_roundoff
    end
    if !iszero(scalar_state_roundoff)
        delta isa Real && isfinite(scalar_state_roundoff) ||
            throw(ArgumentError("compensated balance requires a finite scalar state offset"))
        delta+=scalar_state_roundoff
    end
    defect=delta .- signed_total
    norm=defect isa Real ? abs(defect) : maximum(abs,defect;init=0.0)
    relative=norm/Float64(scale)
    (status=relative<=tolerance ? "within_tolerance" : "balance_failed",
     unit=initial.type.unit.symbol, delta=delta, signed_contributions=terms,
     signed_total=signed_total, defect=defect, scale=Float64(scale),
     relative_defect=relative, tolerance=Float64(tolerance))
end

"""Canonical whole-system balance and owned inventories for an accepted window."""
struct SystemAccountingSnapshot{B}
    balance::B
    initial_J::Float64
    final_J::Float64
    input_J::Float64
    output_J::Float64
    release_J::Float64
    internal_gross_J::Float64
    numerical_gross_J::Float64
    release_gross_J::Float64
    scale_J::Float64
    inventory_groups::Dict{String,Any}
    inventory_depletion_J::Float64
end

function system_inventory_groups(inventories, groups;reaction_reservoirs=())
    Set(keys(inventories)) == Set(keys(groups)) ||
        throw(ArgumentError("inventory groups must cover exactly the owned inventories"))
    grouped=Dict{String,Any}()
    for id in sort!(collect(keys(inventories)))
        group=get!(grouped,groups[id]) do
            Dict{String,Any}("initial_J"=>0.0,"final_J"=>0.0,"delta_J"=>0.0,
                "adjustable_delta_J"=>0.0,"components"=>String[])
        end
        inventory=inventories[id]
        group["initial_J"]+=inventory["initial_J"]
        group["final_J"]+=inventory["final_J"]
        delta=get(inventory,"delta_J",inventory["final_J"]-inventory["initial_J"])
        group["delta_J"]+=delta
        id in reaction_reservoirs || (group["adjustable_delta_J"]+=delta)
        push!(group["components"],id)
    end
    grouped
end

"""Combine already validated inventory and transfer records on one window.

The caller is responsible for establishing provenance, completeness and the
physical classification of every record.  This core rejects repeated owners,
nonfinite values and unbalanced declared internal exchanges. It does not infer
missing stores, losses, boundary categories, material energy or cycle reset.
"""
function system_accounting_snapshot(inventories::AbstractDict,boundaries::AbstractVector,
                                    exchanges::AbstractDict,releases::AbstractDict,groups::AbstractDict;
                                    tolerance::Real=1e-2,processes=nothing,boundary_ids=nothing,
                                    boundary_roundoff_bounds=nothing,reaction_reservoirs=())
    isempty(inventories) && throw(ArgumentError("system energy needs at least one inventory"))
    isfinite(tolerance) && tolerance>0 || throw(ArgumentError("system energy tolerance must be positive"))
    owners=Set{String}();initial=0.0;final=0.0
    for id in sort!(collect(keys(inventories)))
        record=inventories[id]
        owner=get(record,"owner",nothing)
        owner isa AbstractString && !isempty(strip(owner)) || throw(ArgumentError("inventory owner is missing"))
        String(owner) in owners && throw(ArgumentError("duplicate physical energy ownership"))
        push!(owners,String(owner))
        first=get(record,"initial_J",nothing);last=get(record,"final_J",nothing)
        all(x->x isa Real && !(x isa Bool) && isfinite(x),(first,last)) || throw(ArgumentError("inventory values are invalid"))
        delta=get(record,"delta_J",last-first)
        delta isa Real && isfinite(delta) && abs(delta-(last-first))<=4eps(max(abs(first),abs(last))) ||
            throw(ArgumentError("inventory change disagrees with physical endpoints"))
        initial+=Float64(first);final+=Float64(last)
    end
    incoming=0.0;outgoing=0.0
    for record in boundaries
        i=get(record,"energy_input_J",nothing);o=get(record,"energy_output_J",nothing)
        all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>=0,(i,o)) || throw(ArgumentError("boundary energy is invalid"))
        incoming+=Float64(i);outgoing+=Float64(o)
    end
    for (id,exchange) in exchanges
        n=get(exchange,"net_J",nothing);g=get(exchange,"gross_J",nothing)
        all(x->x isa Real && !(x isa Bool) && isfinite(x),(n,g)) && g>=abs(n) || throw(ArgumentError("internal exchange $id is invalid"))
        abs(n)<=tolerance*max(g,1e-12) || throw(ArgumentError("internal exchange $id does not cancel"))
    end
    all(x->x isa Real && !(x isa Bool) && isfinite(x),values(releases)) || throw(ArgumentError("release energy is invalid"))
    numerical_exchange_ids=Set{String}()
    if processes!==nothing
        processes isa AbstractDict && boundary_ids isa AbstractVector && length(boundary_ids)==length(boundaries) ||
            throw(ArgumentError("system processes require named boundary records"))
        names=String.(boundary_ids)
        length(unique(names))==length(names) && all(!isempty,names) || throw(ArgumentError("system boundary identifiers are invalid"))
        by_boundary=Dict(names[k]=>boundaries[k] for k in eachindex(names))
        bounds=boundary_roundoff_bounds===nothing ? Dict{String,Float64}() : boundary_roundoff_bounds
        bounds isa AbstractDict && all(k->k isa AbstractString && String(k) in names,keys(bounds)) &&
            all(v->v isa Real && !(v isa Bool) && isfinite(v) && v>=0,values(bounds)) ||
            throw(ArgumentError("validated boundary roundoff bounds are invalid"))
        by_boundary_group=Dict{Tuple{Vararg{String}},Float64}();claimed=Dict{String,Tuple{Vararg{String}}}()
        actual_exchanges=Dict{String,Any}();actual_releases=Dict{String,Float64}()
        for (rawid,p) in processes
            id=String(rawid);p isa AbstractDict || throw(ArgumentError("energy process $id is invalid"))
            amounts=get(p,"amounts_J",nothing)
            amounts isa AbstractVector && !isempty(amounts) &&
                all(x->x isa Real && !(x isa Bool) && isfinite(x),amounts) || throw(ArgumentError("energy process $id has invalid contributions"))
            kind=get(p,"kind",nothing);total=sum(amounts)
            if kind in ("internal_exchange","numerical_exchange")
                actual_exchanges[id]=Dict("net_J"=>total,"gross_J"=>sum(abs,amounts))
                kind=="numerical_exchange" && push!(numerical_exchange_ids,id)
            elseif kind=="release"
                actual_releases[id]=total
            elseif kind=="boundary"
                ids=get(p,"boundary_ids",nothing)
                ids isa AbstractVector && !isempty(ids) && all(x->x isa AbstractString && haskey(by_boundary,x),ids) ||
                    throw(ArgumentError("energy process $id has missing boundary references"))
                group=Tuple(sort!(String.(ids)))
                length(unique(group))==length(group) || throw(ArgumentError("energy process $id repeats a boundary"))
                for bid in group
                    haskey(claimed,bid) && claimed[bid]!=group && throw(ArgumentError("boundary $bid is claimed by overlapping process groups"))
                    claimed[bid]=group
                end
                by_boundary_group[group]=get(by_boundary_group,group,0.0)+total
            else
                throw(ArgumentError("energy process $id has an unclassified contribution"))
            end
        end
        Set(keys(claimed))==Set(names) || throw(ArgumentError("energy boundaries are not fully linked to processes"))
        for (group,total) in by_boundary_group
            input=sum((Float64(by_boundary[id]["energy_input_J"]) for id in group);init=0.0)
            output=sum((Float64(by_boundary[id]["energy_output_J"]) for id in group);init=0.0)
            # Only a validated per-boundary machine-roundoff allowance is
            # additive here; it is never a physical loss or balance scale.
            roundoff=sum((Float64(get(bounds,id,0.0)) for id in group);init=0.0)
            limit=tolerance*max(abs(total),input,output,1e-12)+roundoff
            abs(total-(input-output))<=limit ||
                throw(ArgumentError("boundary process contributions disagree with the measured boundary: $(join(group, ",")); actual_J=$total, boundary_J=$(input-output), limit_J=$limit"))
        end
        Set(keys(actual_exchanges))==Set(keys(exchanges)) && Set(keys(actual_releases))==Set(keys(releases)) ||
            throw(ArgumentError("energy process classification does not cover exchanges and releases"))
        for (id,r) in actual_exchanges, key in ("net_J","gross_J")
            isapprox(r[key],exchanges[id][key];rtol=1e-12,atol=1e-12) || throw(ArgumentError("energy process exchange differs from its summary"))
        end
        for (id,value) in actual_releases
            isapprox(value,releases[id];rtol=1e-12,atol=1e-12) || throw(ArgumentError("energy process release differs from its summary"))
        end
    end
    release=sum(values(releases);init=0.0)
    # A numerical transfer is checked for cancellation but must not increase
    # the physical balance scale or masquerade as a physical exchange/loss.
    internal_gross=sum((v["gross_J"] for (id,v) in exchanges if !(String(id) in numerical_exchange_ids));init=0.0)
    numerical_gross=sum((v["gross_J"] for (id,v) in exchanges if String(id) in numerical_exchange_ids);init=0.0)
    release_gross=sum((abs(v) for v in values(releases));init=0.0)
    grouped=system_inventory_groups(inventories,groups;reaction_reservoirs)
    change=sum(g["delta_J"] for g in values(grouped))
    scale=max(abs(change),incoming,outgoing,release_gross,internal_gross,1e-12)
    energy_type=TypedPhysicalType(parse_si_unit("J"),FieldShape())
    transfers=Dict{String,TypedPhysicalValue}(
        "boundary_input"=>TypedPhysicalValue(incoming,energy_type),
        "boundary_output"=>TypedPhysicalValue(-outgoing,energy_type),
        "declared_release"=>TypedPhysicalValue(release,energy_type))
    balance=independent_balance(TypedPhysicalValue(0.0,energy_type),TypedPhysicalValue(change,energy_type),transfers;
        required=["boundary_input","boundary_output","declared_release"],scale=scale,tolerance=tolerance)
    depletion=sum((max(-g["adjustable_delta_J"],0.0) for g in values(grouped));init=0.0)
    SystemAccountingSnapshot(balance,initial,final,incoming,outgoing,release,internal_gross,
        numerical_gross,release_gross,scale,grouped,depletion)
end

function system_energy_summary(snapshot::SystemAccountingSnapshot,boundaries,uses,definitions,releases)
    snapshot.balance.status=="within_tolerance" ||
        throw(ArgumentError("system energy balance exceeds diagnostic tolerance"))
    useful=system_useful_boundary_summary("computed",boundaries,uses)
    net=get(useful,"finite_window_useful_net_J","unknown")
    adjusted=net isa Real ? net-snapshot.inventory_depletion_J : "unknown"
    Dict{String,Any}(
        "status"=>"computed","inventories_balance"=>"within_tolerance",
        "initial_inventory_J"=>snapshot.initial_J,"final_inventory_J"=>snapshot.final_J,
        "inventory_change_J"=>snapshot.balance.delta,
        "external_input_J"=>snapshot.input_J,"external_output_J"=>snapshot.output_J,
        "finite_window_external_net_J"=>snapshot.output_J-snapshot.input_J,
        "declared_release_J"=>snapshot.release_J,"release_terms"=>releases,
        "balance_defect_J"=>snapshot.balance.defect,"balance_scale_J"=>snapshot.scale_J,
        "internal_gross_transfer_J"=>snapshot.internal_gross_J,"release_gross_J"=>snapshot.release_gross_J,
        "inventory_groups"=>snapshot.inventory_groups,"inventory_depletion_J"=>snapshot.inventory_depletion_J,
        "useful_boundary"=>useful,"electric_bus_output_J"=>get(useful,"electric_bus_output_J","unknown"),
        "finite_window_useful_net_J"=>net,"inventory_adjusted_useful_net_J"=>adjusted,
        "E_net_adj"=>adjusted,
        "gains"=>definitions===nothing ? Dict{String,Any}() :
            system_energy_gain_metrics(definitions,boundaries,uses,releases,useful))
end

"""Summarize explicitly declared uses of actual energy boundaries."""
function system_useful_boundary_summary(ledger_status,records,uses)
    ledger_status=="computed" || return Dict{String,Any}("status"=>"incomplete","reason"=>"boundary ledger is incomplete")
    uses isa AbstractDict || return Dict{String,Any}("status"=>"incomplete","reason"=>"boundary uses are not declared")
    energy_ids=Set(id for (id,r) in records if haskey(r,"energy_input_J"))
    Set(String.(collect(keys(uses))))==energy_ids || return Dict{String,Any}(
        "status"=>"incomplete","reason"=>"energy boundary use declarations are missing or reference other boundaries")
    supplied=0.0;useful=0.0;loss=0.0;electric=0.0
    for id in energy_ids
        r=records[id];role=get(uses,id,nothing)
        role in ("input","useful_output","loss","bidirectional_useful","bidirectional_loss") || return Dict{String,Any}(
            "status"=>"incomplete","reason"=>"unsupported boundary use for $id")
        inp=r["energy_input_J"];out=r["energy_output_J"];tol=1e-12*max(inp,out,1.0)
        if (role=="input" && out>tol) || (role in ("useful_output","loss") && inp>tol)
            return Dict{String,Any}("status"=>"incomplete","reason"=>"measured direction conflicts with declared use of $id")
        end
        supplied+=inp
        if role in ("useful_output","bidirectional_useful")
            useful+=out
            get(r,"domain",get(r,"category",""))=="electric" && (electric+=out)
        elseif role in ("loss","bidirectional_loss")
            loss+=out
        end
    end
    Dict{String,Any}("status"=>"computed","external_input_J"=>supplied,
        "useful_output_J"=>useful,"loss_J"=>loss,"electric_bus_output_J"=>electric,
        "finite_window_useful_net_J"=>useful-supplied,
        "scope"=>"declared energy boundary uses only; initial inventory and reset remain separate")
end

"""Make the common declared-task decision from explicit, required evidence.

The caller supplies evidence predicates from its actual assembled model; no
missing predicate defaults to success. Physical failure remains a computed
`not_met`, while any missing prerequisite remains `incomplete`.
"""
function system_declared_task_decision(checks::AbstractDict;constraint_status::AbstractString,
                                       objective_status::AbstractString,physical_failure::Bool=false,
                                       extra_gaps::AbstractVector=String[])
    required=Dict(
        "provenance"=>"actual initial state, rate or accepted trajectory provenance is missing",
        "account_coverage"=>"declared state and contribution accounting is incomplete",
        "boundary_ownership"=>"system boundary or inventory ownership is incomplete",
        "material"=>"declared material accounting or its energy association is incomplete",
        "gain_and_net"=>"defined gain or useful net boundary accounting is unavailable",
        "engineering"=>"required engineering metrics or limit basis are unknown",
        "stability"=>"requested full-state stability is unavailable",
        "applicability"=>"actual closure applicability is unknown or incomplete",
        "objectives"=>"required physical objective decision is unavailable",
        "attribution"=>"required failure attribution is unavailable",
        "cycle"=>"cycle applicability is unknown or a required cycle is incomplete",
        "assumptions_uncertainty"=>"model assumptions or uncertainty status are unavailable")
    gaps=String[String(x) for x in extra_gaps]
    for key in sort!(collect(keys(required)))
        get(checks,key,nothing)===true || push!(gaps,required[key])
    end
    unique!(gaps)
    status=isempty(gaps) ? "computed_for_declared_task" : "incomplete"
    decision=status=="incomplete" ? "not_evaluated" :
        (physical_failure || constraint_status=="not_met" || objective_status=="not_met") ? "not_met" :
        (constraint_status=="borderline" || objective_status=="borderline") ? "borderline" : "met"
    Dict{String,Any}("status"=>status,"result_status"=>decision,"gaps"=>gaps,
        "checked_evidence"=>Dict(k=>(get(checks,k,nothing)===true) for k in keys(required)))
end

function _system_energy_gain_totals(boundaries,releases,numerator,denominator,numerator_release,denominator_release)
    top=sum((boundaries[id]["energy_output_J"] for id in numerator);init=0.0)+sum((releases[id] for id in numerator_release);init=0.0)
    bottom=sum((boundaries[id]["energy_input_J"] for id in denominator);init=0.0)+sum((releases[id] for id in denominator_release);init=0.0)
    (top,bottom)
end

"""Compute gain only from explicitly named, correctly used measured sources."""
function system_energy_gain_metrics(definitions,boundaries,uses,release_terms,useful)
    definitions isa AbstractVector || throw(ArgumentError("gains must be a list"))
    gains=Dict{String,Any}()
    for definition in definitions
        definition isa AbstractDict || throw(ArgumentError("gain definition must be a table"))
        id=String(get(definition,"id",""));meaning=String(get(definition,"meaning",""))
        !isempty(id) && !isempty(meaning) && !haskey(gains,id) || throw(ArgumentError("gain needs unique id and physical meaning"))
        numerator=get(definition,"numerator_boundaries",Any[]);denominator=get(definition,"denominator_boundaries",Any[])
        numerator_release=get(definition,"numerator_release_processes",Any[]);denominator_release=get(definition,"denominator_release_processes",Any[])
        all(x->x isa AbstractVector,(numerator,denominator,numerator_release,denominator_release)) &&
            (!isempty(numerator) || !isempty(numerator_release)) && (!isempty(denominator) || !isempty(denominator_release)) ||
            throw(ArgumentError("gain needs explicit numerator and denominator energy sources"))
        all(x->length(unique(x))==length(x),(numerator,denominator,numerator_release,denominator_release)) ||
            throw(ArgumentError("gain boundary entries must be unique"))
        all(id->haskey(boundaries,id) && haskey(boundaries[id],"energy_input_J"),[numerator;denominator]) ||
            throw(ArgumentError("gain references missing or non-energy boundary"))
        all(id->haskey(release_terms,id) && release_terms[id]>=0,[numerator_release;denominator_release]) ||
            throw(ArgumentError("gain references missing or negative declared release"))
        if useful["status"]!="computed" || !(uses isa AbstractDict) ||
            any(id->get(uses,id,"") ∉ ("useful_output","bidirectional_useful"),numerator) ||
            any(id->get(uses,id,"") ∉ ("input","bidirectional_useful","bidirectional_loss"),denominator)
            gains[id]=Dict("status"=>"incomplete","meaning"=>meaning,
                "reason"=>"gain boundary uses are absent or incompatible with numerator/denominator")
            continue
        end
        top,bottom=_system_energy_gain_totals(boundaries,release_terms,numerator,denominator,numerator_release,denominator_release)
        gains[id]=Dict("status"=>(bottom>0 ? "computed" : "undefined"),"numerator_J"=>top,
            "denominator_J"=>bottom,"value"=>(bottom>0 ? top/bottom : "undefined"),
            "numerator_boundaries"=>numerator,"denominator_boundaries"=>denominator,
            "numerator_release_processes"=>numerator_release,"denominator_release_processes"=>denominator_release,"meaning"=>meaning)
    end
    gains
end
