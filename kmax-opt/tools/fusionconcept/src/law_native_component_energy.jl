"""Typed component diagnostics; registrations describe primitives, never case ids."""
const _NATIVE_COMPONENT_DIAGNOSTIC_TYPES=Dict{Tuple{Symbol,String},String}()
function register_native_component_diagnostic!(primitive::Symbol,name::AbstractString,unit::AbstractString)
    isempty(strip(name)) && throw(ArgumentError("component diagnostic name is required"))
    parse_si_unit(String(unit));key=(primitive,String(name))
    haskey(_NATIVE_COMPONENT_DIAGNOSTIC_TYPES,key) && _NATIVE_COMPONENT_DIAGNOSTIC_TYPES[key]!=unit &&
        throw(ArgumentError("component diagnostic type cannot be redefined"))
    _NATIVE_COMPONENT_DIAGNOSTIC_TYPES[key]=String(unit)
    nothing
end
for (name,unit) in (("current_A","A"),("circuit_source_power_W","W"),("circuit_resistive_loss_W","W"),
    ("circuit_inductor_energy_J","J"),("circuit_inductor_energy_rate_W","W"),
    ("circuit_moving_inductance_power_W","W"),("plasma_circuit_exchange_power_W","W"),("circuit_energy_balance_defect_W","W"))
    register_native_component_diagnostic!(:em_circuit_rl,name,unit)
end

"""Read explicitly declared component energy accounts from their equation."""
function native_component_energy_declarations(candidate::Candidate)
    declarations=Dict{String,Any}()
    for (id,op) in candidate.operators
        haskey(op.metadata,"native_component_energy") || continue
        op.kind==:equation || throw(ArgumentError("component energy must be declared on its equation"))
        list=op.metadata["native_component_energy"];list isa AbstractVector || throw(ArgumentError("component energy declarations must be an array"))
        for item in list
            item isa AbstractDict || throw(ArgumentError("component energy declaration must be a table"))
            account=String(get(item,"id",""));isempty(account) && throw(ArgumentError("component energy id is required"))
            haskey(declarations,account) && throw(ArgumentError("duplicate component energy id"))
            haskey(item,"equation") && String(item["equation"])!=id && throw(ArgumentError("component energy must be declared by its equation"))
            declarations[account]=merge(Dict{String,Any}(String(k)=>v for (k,v) in item),Dict("equation"=>id))
        end
    end
    declarations
end

function _native_typed_component_diagnostic(candidate::Candidate,sample::Evaluation,eqid::String,nodeid::String,name::String,expected::String)
    haskey(candidate.operators,eqid) || throw(ArgumentError("component equation is missing"))
    op=candidate.operators[eqid];op.kind==:equation && haskey(op.ast,nodeid) || throw(ArgumentError("component primitive is missing"))
    key=(op.ast[nodeid].op,name);haskey(_NATIVE_COMPONENT_DIAGNOSTIC_TYPES,key) || throw(ArgumentError("component diagnostic has no registered physical type"))
    factor=unit_conversion_factor(parse_si_unit(_NATIVE_COMPONENT_DIAGNOSTIC_TYPES[key]),parse_si_unit(expected))
    trace=get(sample.equation_traces,eqid,nothing);trace isa AbstractDict && haskey(trace,nodeid*"."*name) || throw(ArgumentError("actual component diagnostic trace missing"))
    value=trace[nodeid*"."*name];value isa Real && !(value isa Bool) && isfinite(value) || throw(ArgumentError("component diagnostic is not finite scalar"))
    Float64(value)*factor
end

"""Balance explicitly declared energy contributions of typed component primitives.

Storage, process powers and the residual identity are independently checked
on each actual sample. Discrete storage mismatch is reported, never booked as
a physical loss. This is not a complete system or physical-boundary account.
"""
function native_component_energy_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},declarations::AbstractDict;
                                        spatial_ownership=nothing,derived_ownership=nothing,tolerance::Real=1e-2,identity_tolerance::Real=1e-10)
    length(samples)>=2 && all(s->s.candidate_id==candidate.id,samples) || throw(ArgumentError("actual component samples required"))
    widths=diff([s.time for s in samples]);all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("invalid component times"))
    owners=Dict{String,Int}();claims=Dict{Tuple{String,String,String},Int}()
    for d in values(declarations)
        d isa AbstractDict || continue
        owner=String(get(d,"owner",""));isempty(owner) || (owners[owner]=get(owners,owner,0)+1)
        claim=(String(get(d,"equation","")),String(get(d,"primitive_node","")),String(get(d,"inventory_diagnostic","")))
        claims[claim]=get(claims,claim,0)+1
    end
    for other in (spatial_ownership,derived_ownership)
        if other!==nothing
            other isa AbstractDict && get(other,"status","")=="partial" || throw(ArgumentError("existing energy ownership is incomplete"))
            for r in values(get(other,"inventories",Dict()))
                owner=String(get(r,"owner",""));isempty(owner) || (owners[owner]=get(owners,owner,0)+1)
            end
        end
    end
    records=Dict{String,Any}();issues=String[]
    for (rawid,decl) in declarations
        id=String(rawid);record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            decl isa AbstractDict || throw(ArgumentError("component energy declaration must be a table"))
            required=("equation","primitive_node","inventory_diagnostic","storage_rate_diagnostic","residual_diagnostic","residual_factor_diagnostic","residual_factor_unit","owner","basis")
            all(k->haskey(decl,k) && decl[k] isa AbstractString && !isempty(strip(decl[k])),required) || throw(ArgumentError("component energy declaration is incomplete"))
            eq=String(decl["equation"]);node=String(decl["primitive_node"]);owner=String(decl["owner"])
            owners[owner]==1 && claims[(eq,node,String(decl["inventory_diagnostic"]))]==1 || throw(ArgumentError("component energy owner or source is repeated"))
            haskey(candidate.operators,eq) && candidate.operators[eq].kind==:equation && candidate.operators[eq].root==node ||
                throw(ArgumentError("component energy requires its actual primitive equation root"))
            residual_coefficient=get(decl,"residual_coefficient",nothing)
            residual_coefficient isa Real && !(residual_coefficient isa Bool) && isfinite(residual_coefficient) && !iszero(residual_coefficient) ||
                throw(ArgumentError("component residual multiplier must be explicit and finite"))
            residual_factor=String(decl["residual_factor_diagnostic"]);factor_unit=String(decl["residual_factor_unit"])
            rootunit=parse_si_unit(candidate.operators[eq].ast[node].unit)
            residual_unit_factor=unit_conversion_factor(unit_multiply(rootunit,parse_si_unit(factor_unit)),parse_si_unit("W"))
            processes=get(decl,"processes",nothing);processes isa AbstractVector && !isempty(processes) || throw(ArgumentError("component energy processes are required"))
            pids=String[];diags=String[];coeff=Float64[];categories=String[];bases=String[]
            for p in processes
                p isa AbstractDict && all(k->haskey(p,k) && p[k] isa AbstractString && !isempty(strip(p[k])),("id","diagnostic","category","basis")) &&
                    haskey(p,"coefficient") && p["coefficient"] isa Real && !(p["coefficient"] isa Bool) && isfinite(p["coefficient"]) && !iszero(p["coefficient"]) || throw(ArgumentError("component process needs id, typed diagnostic, coefficient, category and basis"))
                p["category"] in ("electric_boundary","heat_boundary","mechanical_boundary","internal_exchange","conversion_loss","other") || throw(ArgumentError("component process category is unsupported"))
                push!(pids,String(p["id"]));push!(diags,String(p["diagnostic"]));push!(coeff,Float64(p["coefficient"]));push!(categories,String(p["category"]));push!(bases,String(p["basis"]))
            end
            length(unique(pids))==length(pids) && length(unique(diags))==length(diags) || throw(ArgumentError("component process id or diagnostic is duplicated"))
            invdiag=String(decl["inventory_diagnostic"]);storagediag=String(decl["storage_rate_diagnostic"]);resdiag=String(decl["residual_diagnostic"])
            inventory=[_native_typed_component_diagnostic(candidate,s,eq,node,invdiag,"J") for s in samples]
            totals=Dict(pid=>0.0 for pid in pids);gross=0.0;perstep=Dict{String,Any}[];storage_integral=0.0;residual_integral=0.0
            for k in eachindex(widths)
                s=samples[k+1];powers=[_native_typed_component_diagnostic(candidate,s,eq,node,d,"W") for d in diags]
                storage=_native_typed_component_diagnostic(candidate,s,eq,node,storagediag,"W")
                residual=_native_typed_component_diagnostic(candidate,s,eq,node,resdiag,"W")
                signed=coeff.*powers;check=sum(signed)-storage
                abs(check-residual)<=identity_tolerance*max(sum(abs,signed),abs(storage),abs(residual),1e-12) || throw(ArgumentError("component process identity does not reconstruct actual residual"))
                rawroot=get(get(s.equation_traces,eq,Dict()),node,nothing)
                rawroot isa Real && !(rawroot isa Bool) && isfinite(rawroot) || throw(ArgumentError("actual component equation residual is missing"))
                multiplier=_native_typed_component_diagnostic(candidate,s,eq,node,residual_factor,factor_unit)
                rootpower=Float64(rawroot)*multiplier*Float64(residual_coefficient)*residual_unit_factor
                abs(rootpower-residual)<=identity_tolerance*max(sum(abs,signed),abs(storage),abs(rootpower),abs(residual),1e-12) ||
                    throw(ArgumentError("component power residual does not match its actual equation"))
                for j in eachindex(pids);totals[pids[j]]+=signed[j]*widths[k];gross+=abs(signed[j])*widths[k];end
                storage_integral+=storage*widths[k];residual_integral+=residual*widths[k]
                push!(perstep,Dict("time_s"=>s.time,"storage_W"=>storage,"residual_W"=>residual,
                    "signed_process_W"=>Dict(pids[j]=>signed[j] for j in eachindex(pids))))
            end
            delta=last(inventory)-first(inventory);numerical=delta-storage_integral
            energy_type=TypedPhysicalType(parse_si_unit("J"),FieldShape())
            terms=Dict{String,TypedPhysicalValue}(id=>TypedPhysicalValue(totals[id],energy_type) for id in pids)
            b=independent_balance(TypedPhysicalValue(first(inventory),energy_type),TypedPhysicalValue(last(inventory),energy_type),terms;
                required=pids,scale=max(abs(delta),gross,1e-12),tolerance=tolerance)
            abs(b.defect-(numerical-residual_integral))<=identity_tolerance*max(abs(delta),gross,abs(storage_integral),1e-12) ||
                throw(ArgumentError("component discrete energy identity is inconsistent"))
            merge!(record,Dict{String,Any}("status"=>(b.status=="within_tolerance" ? "computed" : "incomplete"),
                "equation"=>eq,"primitive_node"=>node,"primitive"=>string(candidate.operators[eq].ast[node].op),
                "owner"=>owner,"basis"=>String(decl["basis"]),"inventory_diagnostic"=>invdiag,
                "storage_rate_diagnostic"=>storagediag,"residual_diagnostic"=>resdiag,"unit"=>"J",
                "residual_factor_diagnostic"=>residual_factor,"residual_factor_unit"=>factor_unit,"residual_coefficient"=>Float64(residual_coefficient),
                "initial_J"=>first(inventory),"final_J"=>last(inventory),"delta_J"=>delta,
                "signed_processes_J"=>b.signed_contributions,"defect_J"=>b.defect,"relative_defect"=>b.relative_defect,
                "discrete_storage_defect_J"=>numerical,"integrated_component_residual_J"=>residual_integral,
                "processes"=>[Dict("id"=>pids[j],"diagnostic"=>diags[j],"coefficient"=>coeff[j],"category"=>categories[j],"basis"=>bases[j]) for j in eachindex(pids)],
                "inventory_samples"=>[Dict("time_s"=>samples[k].time,"value_J"=>inventory[k]) for k in eachindex(samples)],"per_step"=>perstep,
                "numerical_defect_scope"=>"discrete storage mismatch is diagnostic, not an added physical loss"))
            record["status"]=="computed" || push!(issues,"$id component energy balance exceeds tolerance")
        catch err
            record["status"]="incomplete";record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),"components"=>records,
        "issues"=>issues,"full_evaluation"=>"incomplete","scope"=>"explicit component energy balance only; no complete system assessment")
end

"""Compare saved component inventories and process powers using shared guards."""
function native_component_energy_saved_compatibility(current::AbstractDict,saved;inventory_times=nothing,process_times=nothing,rtol::Real=1e-10)
    if !(saved isa AbstractDict) || get(saved,"status","")!="partial" || get(current,"status","")!="partial"
        return Dict{String,Any}("status"=>"incomplete","issues"=>["saved or current component energy account unavailable"],"comparisons"=>Any[])
    end
    function views(report)
        comps=get(report,"components",nothing);comps isa AbstractDict || throw(ArgumentError("component energy records missing"))
        inventory=Dict{String,Any}();balance=Dict{String,Any}()
        for (id,r) in comps
            r isa AbstractDict || throw(ArgumentError("component energy record invalid"))
            inventory[String(id)]=Dict{String,Any}("status"=>r["status"],"source_operator"=>r["equation"],
                "source_port"=>r["inventory_diagnostic"],"owner"=>r["owner"],"basis"=>r["basis"],"role"=>"component","unit"=>r["unit"],"samples"=>r["inventory_samples"])
            contract=Dict("primitive"=>r["primitive"],"residual_diagnostic"=>r["residual_diagnostic"],
                "residual_factor_diagnostic"=>r["residual_factor_diagnostic"],"residual_factor_unit"=>r["residual_factor_unit"],"residual_coefficient"=>r["residual_coefficient"])
            terms=Any[deepcopy(r["processes"])...];push!(terms,contract)
            perstep=[Dict("time_s"=>x["time_s"],"storage_W"=>x["storage_W"],"equation_residual_W"=>x["residual_W"],
                "signed_process_W"=>x["signed_process_W"]) for x in r["per_step"]]
            balance[String(id)]=Dict{String,Any}("status"=>r["status"],"inventory"=>String(id),"owner"=>r["owner"],
                "equation"=>r["equation"],"storage_lineage"=>r["primitive_node"],"storage_reference"=>r["storage_rate_diagnostic"],
                "process_terms"=>terms,"per_step"=>perstep)
        end
        (Dict{String,Any}("status"=>"partial","inventories"=>inventory),Dict{String,Any}("status"=>"partial","balances"=>balance))
    end
    try
        ci,cb=views(current);si,sb=views(saved)
        inv=native_derived_energy_saved_compatibility(ci,si;required_times=inventory_times,rtol)
        bal=native_derived_energy_balance_saved_compatibility(cb,sb;required_times=process_times,rtol)
        Dict{String,Any}("status"=>(inv["status"]=="consistent" && bal["status"]=="consistent" ? "consistent" : "incomplete"),
            "inventory"=>inv,"process"=>bal,"issues"=>vcat(inv["issues"],bal["issues"]),
            "scope"=>"saved component inventory and individual process traces through shared provenance guards")
    catch err
        Dict{String,Any}("status"=>"incomplete","issues"=>[sprint(showerror,err)],"comparisons"=>Any[])
    end
end
