"""Collect explicitly declared scalar energy inventories from actual outputs."""
function native_derived_energy_inventory_declarations(candidate::Candidate)
    declarations=Dict{String,Any}()
    for (id,op) in candidate.operators
        haskey(op.metadata,"native_derived_energy_inventories") || continue
        list=op.metadata["native_derived_energy_inventories"];list isa AbstractVector || throw(ArgumentError("derived energy inventories must be an array"))
        for item in list
            item isa AbstractDict || throw(ArgumentError("derived energy declaration must be a table"))
            inventory=String(get(item,"id",""));isempty(inventory) && throw(ArgumentError("derived energy inventory id is required"))
            haskey(declarations,inventory) && throw(ArgumentError("duplicate derived energy inventory id"))
            haskey(item,"source_operator") && String(item["source_operator"])!=id && throw(ArgumentError("energy inventory must be declared by its source operator"))
            declarations[inventory]=merge(Dict{String,Any}(String(k)=>v for (k,v) in item),Dict("source_operator"=>id))
        end
    end
    declarations
end

"""Read declared scalar energy inventory outputs at every actual sample.

The source is an actual typed connected expression or state. This calculates
only endpoint inventory; process balance, total ownership and system energy
remain incomplete until separately declared and independently checked.
"""
function native_derived_energy_inventory_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},declarations::AbstractDict;
                                                spatial_ownership=nothing)
    length(samples)>=2 && all(s->s.candidate_id==candidate.id,samples) || throw(ArgumentError("actual candidate samples required"))
    times=[s.time for s in samples];all(x->isfinite(x)&&x>0,diff(times)) || throw(ArgumentError("invalid inventory sample times"))
    spatial_ownership!==nothing && (!(spatial_ownership isa AbstractDict) || get(spatial_ownership,"status","")!="partial") &&
        throw(ArgumentError("declared spatial ownership is incomplete"))
    owners=Dict{String,Int}();claims=Dict{Tuple{String,String},Int}()
    for d in values(declarations)
        d isa AbstractDict || continue
        owner=String(get(d,"owner",""));isempty(owner) || (owners[owner]=get(owners,owner,0)+1)
        claim=(String(get(d,"source_operator","")),String(get(d,"source_port","")));claims[claim]=get(claims,claim,0)+1
    end
    if spatial_ownership isa AbstractDict
        for r in values(get(spatial_ownership,"inventories",Dict()))
            r isa AbstractDict || continue
            owner=String(get(r,"owner",""));isempty(owner) || (owners[owner]=get(owners,owner,0)+1)
        end
    end
    records=Dict{String,Any}();issues=String[]
    for (rawid,decl) in declarations
        id=String(rawid);record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            decl isa AbstractDict || throw(ArgumentError("derived inventory declaration must be a table"))
            all(k->haskey(decl,k) && decl[k] isa AbstractString && !isempty(strip(decl[k])),("source_operator","source_port","owner","basis","role")) ||
                throw(ArgumentError("derived energy inventory requires source, owner, role and basis"))
            sid=String(decl["source_operator"]);port=String(decl["source_port"]);owner=String(decl["owner"]);role=String(decl["role"])
            role in ("inventory","interaction") || throw(ArgumentError("derived energy role must be inventory or interaction"))
            owners[owner]==1 && claims[(sid,port)]==1 || throw(ArgumentError("derived inventory owner or source is repeated"))
            haskey(candidate.operators,sid) && haskey(candidate.operators[sid].outputs,port) || throw(ArgumentError("derived inventory source is absent"))
            op=candidate.operators[sid];spec=op.outputs[port].type;shape=spec.physical.shape
            shape.location==:global && isempty(shape.component_extents) || throw(ArgumentError("derived energy source must be scalar global"))
            unit_conversion_factor(spec.physical.unit,parse_si_unit("J"))
            op.kind in (:state,:ast) || throw(ArgumentError("derived energy must come from an actual state or typed expression"))
            op.kind==:state && port!="value" && throw(ArgumentError("state energy inventory must use the value port"))
            if op.kind==:ast
                length(op.outputs)==1 || throw(ArgumentError("derived energy expression must have one output"))
                plan=build_execution_plan(candidate);deps=operator_state_sources(candidate,plan,sid)
                isempty(deps) && throw(ArgumentError("derived energy expression has no actual state dependency"))
            end
            leaf=(kind=:port,source_operator=sid,source_port=port,coefficient=1.0)
            values=Float64[only(sample_source_matrix(candidate,op,s,leaf,1,1,parse_si_unit("J"))) for s in samples]
            all(isfinite,values) || throw(ArgumentError("derived energy output is nonfinite"))
            merge!(record,Dict{String,Any}("status"=>"computed","source_operator"=>sid,"source_port"=>port,
                "owner"=>owner,"basis"=>String(decl["basis"]),"role"=>role,"unit"=>"J",
                "initial_J"=>first(values),"final_J"=>last(values),"delta_J"=>last(values)-first(values),
                "samples"=>[Dict("time_s"=>samples[k].time,"value_J"=>values[k]) for k in eachindex(samples)],
                "balance_status"=>"unknown"))
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),"inventories"=>records,
        "issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"declared scalar energy outputs only; process balance and complete ownership remain unknown")
end

"""Compare saved derived energy values and declarations for a restored prefix."""
function native_derived_energy_saved_compatibility(current::AbstractDict,saved;required_times=nothing,rtol::Real=1e-10)
    isfinite(rtol) && rtol>0 || throw(ArgumentError("inventory trace tolerance must be positive"))
    issues=String[];checks=Dict{String,Any}[]
    if !(saved isa AbstractDict) || get(saved,"status","")!="partial" || get(current,"status","")!="partial"
        return Dict{String,Any}("status"=>"incomplete","issues"=>["saved or current derived inventory is unavailable"],"comparisons"=>checks)
    end
    old=get(saved,"inventories",Dict());now=get(current,"inventories",Dict())
    if !(old isa AbstractDict && now isa AbstractDict)
        return Dict{String,Any}("status"=>"incomplete","issues"=>["derived inventory records are invalid"],"comparisons"=>checks)
    end
    Set(keys(old))==Set(keys(now)) || push!(issues,"derived inventory declarations differ")
    for (id,rec) in now
        if !haskey(old,id) || !(rec isa AbstractDict && old[id] isa AbstractDict);push!(issues,"$id inventory record is missing");continue;end
        prior=old[id]
        for key in ("status","source_operator","source_port","owner","basis","role","unit")
            get(rec,key,nothing)==get(prior,key,nothing) || push!(issues,"$id declaration $key differs")
        end
        newer=get(rec,"samples",nothing);older=get(prior,"samples",nothing)
        if !(newer isa AbstractVector && older isa AbstractVector && !isempty(newer));push!(issues,"$id inventory samples missing");continue;end
        times=required_times===nothing ? [s["time_s"] for s in newer] : required_times
        isempty(times) && (push!(issues,"$id no required saved inventory time");continue)
        for rawtime in times
            entry=Dict{String,Any}("inventory"=>String(id),"time_s"=>rawtime,"status"=>"incomplete");push!(checks,entry)
            try
                t=Float64(rawtime);isfinite(t) || throw(ArgumentError("invalid inventory sample time"))
                same(x)=x isa AbstractDict && haskey(x,"time_s") && isfinite(Float64(x["time_s"])) && abs(Float64(x["time_s"])-t)<=64eps(Float64)*max(abs(t),1.0)
                a=filter(same,newer);b=filter(same,older);length(a)==length(b)==1 || throw(ArgumentError("saved inventory sample missing or ambiguous"))
                x=Float64(only(a)["value_J"]);y=Float64(only(b)["value_J"]);isfinite(x)&&isfinite(y) || throw(ArgumentError("inventory sample is nonfinite"))
                rel=abs(x-y)/max(abs(x),abs(y),1e-300);entry["max_relative_difference"]=rel
                rel<=rtol || throw(ArgumentError("saved derived energy value changed"))
                entry["status"]="consistent"
            catch err
                entry["reason"]=sprint(showerror,err);push!(issues,"$id: $(entry["reason"])")
            end
        end
    end
    Dict{String,Any}("status"=>(isempty(issues)&&!isempty(checks) ? "consistent" : "incomplete"),
        "comparisons"=>checks,"issues"=>issues,"relative_tolerance"=>Float64(rtol),
        "scope"=>"saved derived-energy declaration and individual sample values only")
end
