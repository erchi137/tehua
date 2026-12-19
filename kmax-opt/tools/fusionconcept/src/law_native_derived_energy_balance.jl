"""Differentiate a scalar inventory along a state/time tangent.

Probe each nonzero state dependency independently at a representable state
scale, then contract its derivative with the actual rate. The time partial is
separate. This avoids losing small rates when `state + h*rate == state`. These
off-manifold probes do not change the time integration or its acceptance gates.
"""
function _native_inventory_chain_rate(value_at::Function, state::AbstractVector, time::Real,
                                      direction::AbstractVector, scales::AbstractVector,
                                      lower::AbstractVector, upper::AbstractVector)
    length(state)==length(direction)==length(scales)==length(lower)==length(upper) ||
        throw(DimensionMismatch("inventory tangent dimensions differ"))
    all(isfinite,state) && isfinite(time) && all(isfinite,direction) &&
        all(x->isfinite(x)&&x>0,scales) || throw(ArgumentError("inventory tangent is nonfinite"))
    center=Float64(value_at(state,Float64(time)))
    isfinite(center) || throw(ArgumentError("inventory chain center is nonfinite"))
    function partial(x,scale,evaluate,lo,hi)
        step=max(cbrt(eps(Float64))*max(abs(x),scale),64eps(x))
        isfinite(step) && step>0 || throw(ArgumentError("inventory chain probe scale is invalid"))
        function probe(sign)
            xx=x+sign*step
            isfinite(xx) && lo<=xx<=hi && xx!=x || return nothing
            val=try Float64(evaluate(xx)) catch err; is_physical_input_error(err) || rethrow(); return nothing end
            isfinite(val) ? (xx,val) : nothing
        end
        p=probe(1.0);m=probe(-1.0)
        derivative=if p!==nothing && m!==nothing
            hp=p[1]-x;hm=x-m[1]
            ((hm/hp)*(p[2]-center)+(hp/hm)*(center-m[2]))/(hp+hm)
        elseif p!==nothing
            (p[2]-center)/(p[1]-x)
        elseif m!==nothing
            (center-m[2])/(x-m[1])
        else
            throw(ArgumentError("inventory chain probe leaves the actual model domain"))
        end
        isfinite(derivative) || throw(ArgumentError("inventory chain derivative is nonfinite"))
        derivative
    end
    chain=0.0
    for i in eachindex(state)
        iszero(direction[i]) && continue
        function at_state(x)
            trial=copy(state);trial[i]=x
            value_at(trial,Float64(time))
        end
        chain+=partial(Float64(state[i]),Float64(scales[i]),at_state,lower[i],upper[i])*direction[i]
    end
    # The explicit-time partial is separate from the state tangent and is
    # included even when all differential state rates vanish.
    chain+=partial(Float64(time),max(abs(Float64(time)),1.0),t->value_at(state,t),-Inf,Inf)
    isfinite(chain) || throw(ArgumentError("inventory chain rate is nonfinite"))
    chain
end

"""Balance a declared derived energy against its actual additive equation.

The designated storage term must be unique, coupled to the derived state's
actual rate, and agree with each discrete inventory change. Remaining equation
terms are accounted with opposite sign via the shared typed balance core.
No physical category or complete system is inferred.
"""
function native_derived_energy_balance_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},derived::AbstractDict,declarations::AbstractDict;
                                              tolerance::Real=1e-2,identity_tolerance::Real=1e-10)
    length(samples)>=2 || throw(ArgumentError("derived energy balance needs actual samples"))
    widths=diff([s.time for s in samples]);all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("invalid balance times"))
    records=Dict{String,Any}();issues=String[];plan=build_execution_plan(candidate)
    constrained_directions=Dict{Float64,Tuple{Vector{Float64},Float64}}()
    inventories=get(derived,"inventories",Dict())
    for (rawid,decl) in declarations
        id=String(rawid)
        decl isa AbstractDict && haskey(decl,"balance_equation") || continue
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            require_consistent_evaluation_inputs(candidate,samples)
            get(derived,"status","")=="partial" && haskey(inventories,id) && get(inventories[id],"status","")=="computed" || throw(ArgumentError("declared derived inventory is incomplete"))
            all(k->haskey(decl,k) && decl[k] isa AbstractString && !isempty(strip(decl[k])),("balance_equation","storage_lineage","storage_reference")) ||
                throw(ArgumentError("derived balance needs equation and exact storage expression"))
            eqid=String(decl["balance_equation"]);haskey(candidate.operators,eqid) || throw(ArgumentError("derived balance equation is absent"))
            op=candidate.operators[eqid]
            (op.kind==:equation || (op.kind==:ast && get(decl,"balance_kind","")=="verified_kinetic_identity" &&
                haskey(op.metadata,"native_kinetic_identity"))) || throw(ArgumentError("derived balance target is not an actual equation or declared kinetic identity"))
            leaves=equation_source_leaves(candidate,op,String(op.root))
            storage=filter(l->l.trail==decl["storage_lineage"] && l.reference==decl["storage_reference"],leaves)
            length(storage)==1 && only(storage).coefficient==1.0 || throw(ArgumentError("derived storage must be one unscaled additive term"))
            sourceid=String(inventories[id]["source_operator"]);source=candidate.operators[sourceid]
            deps=source.kind==:state ? [(sourceid,"value")] : operator_state_sources(candidate,plan,sourceid)
            dynamic=[d[1] for d in deps if d[2]=="value" && plan.state_blocks_by_id[d[1]].role==:differential]
            algebraic_dependency=any(d->d[2]=="value" && plan.state_blocks_by_id[d[1]].role==:algebraic,deps)
            isempty(dynamic) && !algebraic_dependency && throw(ArgumentError("derived inventory has no evolving state dependency"))
            equation_deps=Set(operator_state_sources(candidate,plan,eqid))
            all(s->(s,"rate") in equation_deps,dynamic) || throw(ArgumentError("balance equation omits a derived inventory state rate"))
            inv=inventories[id];stored=inv["samples"];length(stored)==length(samples) || throw(ArgumentError("derived inventory sample count differs"))
            inventory_values=Float64[x["value_J"] for x in stored]
            all(isfinite,inventory_values) && all(k->Float64(stored[k]["time_s"])==samples[k].time,eachindex(samples)) || throw(ArgumentError("derived inventory samples do not match actual times"))
            get(inv,"unit",nothing)=="J" && get(decl,"source_operator",nothing)==sourceid &&
                get(decl,"source_port",nothing)==get(inv,"source_port",nothing) ||
                throw(ArgumentError("derived inventory source or unit differs from its declaration"))
            inventory_leaf=(kind=:port,source_operator=sourceid,source_port=String(inv["source_port"]),coefficient=1.0)
            for k in eachindex(samples)
                actual=only(sample_source_matrix(candidate,source,samples[k],inventory_leaf,1,1,parse_si_unit("J")))
                isfinite(actual) && abs(inventory_values[k]-actual)<=1e-10*max(abs(inventory_values[k]),abs(actual),1e-300) ||
                    throw(ArgumentError("derived inventory sample differs from its actual source"))
            end
            other=filter(l->l.id!=only(storage).id,leaves);isempty(other) && throw(ArgumentError("derived balance has no declared process terms"))
            totals=Dict(l.id=>0.0 for l in other);gross=0.0;perstep=Dict{String,Any}[];worst=0.0
            storage_integral=0.0;residual_integral=0.0;chain_checks=Dict{String,Any}[]
            rateunit=parse_si_unit("W")
            rootleaf=(id="root",kind=:node,reference=String(op.root),coefficient=1.0,trail="root",source_operator=op.id,source_port=String(op.root))
            function independent_chain_rate(sample)
                if source.kind==:state && String(inv["source_port"])=="value"
                    block=plan.state_blocks_by_id[sourceid]
                    block.rate_range!==nothing && length(block.rate_range)==1 && haskey(source.outputs,"rate") ||
                        throw(ArgumentError("direct energy state needs one actual differential-rate value"))
                    factor=unit_conversion_factor(source.outputs["rate"].type.physical.unit,rateunit)
                    actual=only(sample.ydot[block.rate_range])*factor
                    isfinite(actual) || throw(ArgumentError("direct energy-state rate is nonfinite"))
                    return (actual,"actual_differential_state_rate")
                end
                direction=zeros(Float64,sample.state_index.unknown_count);scaled_speed=0.0
                for block in sample.state_index.blocks
                    block.rate_range===nothing && continue
                    stateop=candidate.operators[block.operator_id]
                    expected_rate=unit_divide(stateop.outputs["value"].type.physical.unit,parse_si_unit("s"))
                    rate_factor=unit_conversion_factor(stateop.outputs["rate"].type.physical.unit,expected_rate)
                    direction[block.value_range].=sample.ydot[block.rate_range].*rate_factor
                    scaled_speed=max(scaled_speed,maximum(abs.(direction[block.value_range])./block.reference_scale;init=0.0))
                end
                h=min(1e-4,1e-6/max(scaled_speed,1e-6));h>0 && isfinite(h) || throw(ArgumentError("derived chain step is invalid"))
                method="full_state_direction"
                if algebraic_dependency && haskey(constrained_directions,sample.time)
                    direction,h=constrained_directions[sample.time]
                    method="constrained_dae_full_state_direction"
                elseif algebraic_dependency
                    # For an index-1 DAE, left-null(F_ydot)' * dF/dt = 0
                    # determines the actual algebraic tangent. This uses the
                    # complete residual, including explicit time dependence.
                    # Rank or consistency failure remains a numerical gap.
                    index=sample.state_index;n=index.unknown_count;nd=index.differential_count
                    positions,_=_law_cs_positions(index);algebraic=setdiff(collect(1:n),positions)
                    _,_,scales=_law_bounds(index);rows=residual_row_scales(candidate,sample;plan=plan)
                    ratescale=_law_rate_scales(index,candidate)
                    # These are off-manifold finite-difference probes around
                    # already accepted samples, not newly accepted states.
                    f=(rates,state,time)->with_evaluation_inputs(candidate,sample) do
                        Float64.(assemble_residual(candidate,rates,state,time;plan=plan,residual_trial=true).residual)./rows
                    end
                    base=f(sample.ydot,sample.y,sample.time)
                    ratejac=_law_cs_jacobian(v->f(v,sample.y,sample.time),sample.ydot,ratescale)
                    left=nullspace(transpose(ratejac);rtol=1e-7)
                    size(left,2)>0 && !isempty(algebraic) || throw(ArgumentError("DAE has no constrained algebraic tangent equations"))
                    z=sample.y[algebraic]./scales[algebraic]
                    function f_algebraic(x)
                        y=copy(sample.y);y[algebraic].=x.*scales[algebraic]
                        f(sample.ydot,y,sample.time)
                    end
                    jac=_law_cs_jacobian(f_algebraic,z,ones(length(z)))
                    constrained=transpose(left)*jac
                    rank(constrained;rtol=1e-7)==length(algebraic) || throw(ArgumentError("DAE algebraic tangent is not uniquely determined"))
                    plus=try f(sample.ydot,sample.y.+h.*direction,sample.time+h) catch err; is_physical_input_error(err) || rethrow(); nothing end
                    minus=try f(sample.ydot,sample.y.-h.*direction,sample.time-h) catch err; is_physical_input_error(err) || rethrow(); nothing end
                    directional=if plus!==nothing && minus!==nothing
                        (plus.-minus)./(2h)
                    elseif plus!==nothing
                        (plus.-base)./h
                    elseif minus!==nothing
                        (base.-minus)./h
                    else
                        throw(ArgumentError("DAE differential tangent leaves the actual model domain"))
                    end
                    rhs=-transpose(left)*directional
                    algebraic_rate=constrained\rhs
                    defect=norm(constrained*algebraic_rate-rhs,Inf)
                    defect<=1e-5*max(norm(rhs,Inf),norm(constrained*algebraic_rate,Inf),1e-12) ||
                        throw(ArgumentError("DAE algebraic tangent does not satisfy the full constrained residual"))
                    direction[algebraic].=algebraic_rate.*scales[algebraic]
                    scaled_speed=maximum(abs.(direction)./scales;init=0.0)
                    h=min(1e-4,1e-6/max(scaled_speed,1e-6))
                    method="constrained_dae_full_state_direction"
                    constrained_directions[sample.time]=(direction,h)
                end
                # The inventory expression can depend on only a small subset
                # of the full DAE state. Unrelated rapidly scaled states must
                # not force an unrepresentably small finite-difference step.
                # When an algebraic tangent is needed it was computed above
                # from the complete DAE; only this inventory's final chain
                # probe is projected onto its actual upstream value states.
                value_dependencies=Set(state for (state,port) in deps if port=="value")
                direction=copy(direction)
                for block in sample.state_index.blocks
                    block.operator_id in value_dependencies || (direction[block.value_range].=0.0)
                end
                value_lower,value_upper,value_scales=_law_bounds(sample.state_index)
                leaf=(kind=:port,source_operator=sourceid,source_port=String(inv["source_port"]),coefficient=1.0)
                function value_at(state,time)
                    with_evaluation_inputs(candidate,sample) do
                        trial=assemble_residual(candidate,sample.ydot,state,time;plan=plan,residual_trial=true)
                        only(sample_source_matrix(candidate,source,trial,leaf,1,1,parse_si_unit("J")))
                    end
                end
                chain=_native_inventory_chain_rate(value_at,sample.y,sample.time,direction,value_scales,value_lower,value_upper)
                return (chain,"dependency_partial_derivatives_"*method)
            end
            for k in eachindex(widths)
                terms=Dict(l.id=>only(sample_source_matrix(candidate,op,samples[k+1],l,1,1,rateunit)) for l in leaves)
                root=only(sample_source_matrix(candidate,op,samples[k+1],rootleaf,1,1,rateunit))
                sumterms=sum(values(terms));scale=max(abs(root),sum(abs,values(terms)),1e-300)
                abs(sumterms-root)<=identity_tolerance*scale || throw(ArgumentError("actual derived balance root does not reconstruct"))
                storage_rate=terms[only(storage).id];discrete=(inventory_values[k+1]-inventory_values[k])/widths[k]
                rel=abs(storage_rate-discrete)/max(abs(storage_rate),abs(discrete),1e-12)
                identity=get(op.metadata,"native_kinetic_identity",nothing)
                temporal=identity isa AbstractDict ? get(identity,"numerical_temporal_exchange",nothing) : nothing
                moving_temporal=temporal isa AbstractDict && get(temporal,"moving_geometry",false)===true
                chain,method=moving_temporal ? (discrete,"actual_successive_inventory_difference") : independent_chain_rate(samples[k+1])
                isfinite(chain) || throw(ArgumentError("derived storage chain reference is nonfinite"))
                continuous_chain=chain;numerical_transfer=0.0
                if temporal isa AbstractDict
                    powerid=String(get(temporal,"power_operator",""));haskey(candidate.operators,powerid) ||
                        throw(ArgumentError("actual temporal kinetic exchange power is missing"))
                    powerop=candidate.operators[powerid]
                    powerleaf=(kind=:port,source_operator=powerid,source_port="value",coefficient=1.0)
                    numerical_transfer=only(sample_source_matrix(candidate,powerop,samples[k+1],powerleaf,1,1,rateunit))
                    isfinite(numerical_transfer) && numerical_transfer>=0 ||
                        throw(ArgumentError("temporal kinetic exchange power is invalid"))
                    if !moving_temporal
                        chain-=numerical_transfer
                        method="implicit_euler_discrete_"*method
                    end
                end
                chain_error=abs(storage_rate-chain)/max(abs(storage_rate),abs(chain),abs(continuous_chain),abs(numerical_transfer),1e-300)
                chain_error<=1e-5 || throw(ArgumentError("declared storage term does not match the actual full-state chain rate"))
                check=Dict{String,Any}("time_s"=>samples[k+1].time,"reference_W"=>chain,"storage_W"=>storage_rate,
                    "numerical_temporal_transfer_W"=>numerical_transfer,"relative_difference"=>chain_error,"method"=>method)
                moving_temporal || (check["continuous_chain_reference_W"]=continuous_chain)
                push!(chain_checks,check)
                worst=max(worst,rel)
                process=Dict{String,Float64}()
                for l in other
                    signed=-terms[l.id];process[l.id]=signed;totals[l.id]+=signed*widths[k];gross+=abs(signed)*widths[k]
                end
                storage_integral+=storage_rate*widths[k];residual_integral+=root*widths[k]
                push!(perstep,Dict("time_s"=>samples[k+1].time,"storage_W"=>storage_rate,"equation_residual_W"=>root,"signed_process_W"=>process))
            end
            energy_type=TypedPhysicalType(parse_si_unit("J"),FieldShape())
            contributions=Dict{String,TypedPhysicalValue}(l.id=>TypedPhysicalValue(totals[l.id],energy_type) for l in other)
            b=independent_balance(TypedPhysicalValue(first(inventory_values),energy_type),TypedPhysicalValue(last(inventory_values),energy_type),contributions;
                required=collect(keys(contributions)),scale=max(abs(last(inventory_values)-first(inventory_values)),gross,1e-12),tolerance=tolerance)
            numerical=(last(inventory_values)-first(inventory_values))-storage_integral
            abs(b.defect-(numerical+residual_integral))<=identity_tolerance*max(abs(b.delta),gross,abs(storage_integral),1e-12) ||
                throw(ArgumentError("derived discrete energy identity is inconsistent"))
            merge!(record,Dict{String,Any}("status"=>(b.status=="within_tolerance" ? "computed" : "incomplete"),
                "inventory"=>id,"owner"=>String(inv["owner"]),"equation"=>eqid,"storage_lineage"=>String(decl["storage_lineage"]),
                "storage_reference"=>String(decl["storage_reference"]),"initial_J"=>first(inventory_values),"final_J"=>last(inventory_values),
                "delta_J"=>b.delta,"signed_processes_J"=>b.signed_contributions,"defect_J"=>b.defect,
                "relative_defect"=>b.relative_defect,"max_discrete_storage_relative_difference"=>worst,
                "discrete_storage_defect_J"=>numerical,"integrated_equation_residual_J"=>residual_integral,
                "storage_chain_checks"=>chain_checks,"numerical_defect_scope"=>"discrete storage difference is diagnostic and is not a physical loss",
                "process_terms"=>[Dict("id"=>l.id,"lineage"=>l.trail,"reference"=>l.reference,
                    "source_operator"=>l.source_operator,"source_port"=>l.source_port,"coefficient_on_residual"=>l.coefficient,
                    "physical_category"=>"unknown") for l in other],"per_step"=>perstep))
            record["status"]=="computed" || push!(issues,"$id derived energy balance exceeds tolerance")
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),"balances"=>records,
        "issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"declared derived energy balance only; source categories and full system remain unknown")
end

"""Compare saved per-step derived storage and process traces without masking."""
function native_derived_energy_balance_saved_compatibility(current::AbstractDict,saved;required_times=nothing,rtol::Real=1e-10)
    isfinite(rtol)&&rtol>0 || throw(ArgumentError("derived balance trace tolerance must be positive"))
    issues=String[];checks=Dict{String,Any}[]
    if !(saved isa AbstractDict) || get(saved,"status","")!="partial" || get(current,"status","")!="partial"
        return Dict{String,Any}("status"=>"incomplete","issues"=>["saved or current derived balance unavailable"],"comparisons"=>checks)
    end
    old=get(saved,"balances",Dict());new=get(current,"balances",Dict())
    if !(old isa AbstractDict && new isa AbstractDict)
        return Dict{String,Any}("status"=>"incomplete","issues"=>["derived balance records invalid"],"comparisons"=>checks)
    end
    Set(keys(old))==Set(keys(new)) || push!(issues,"derived balance declarations differ")
    for (id,rec) in new
        if !haskey(old,id) || !(rec isa AbstractDict && old[id] isa AbstractDict);push!(issues,"$id balance record missing");continue;end
        prior=old[id]
        for key in ("status","inventory","owner","equation","storage_lineage","storage_reference","process_terms")
            get(rec,key,nothing)==get(prior,key,nothing) || push!(issues,"$id balance declaration $key differs")
        end
        now=get(rec,"per_step",nothing);before=get(prior,"per_step",nothing)
        if !(now isa AbstractVector && before isa AbstractVector && !isempty(now));push!(issues,"$id balance samples missing");continue;end
        times=required_times===nothing ? [x["time_s"] for x in now] : required_times
        isempty(times) && (push!(issues,"$id no saved balance interval");continue)
        for rawtime in times
            entry=Dict{String,Any}("inventory"=>String(id),"time_s"=>rawtime,"status"=>"incomplete");push!(checks,entry)
            try
                t=Float64(rawtime);isfinite(t) || throw(ArgumentError("invalid balance sample time"))
                same(x)=x isa AbstractDict && haskey(x,"time_s") && isfinite(Float64(x["time_s"])) && abs(Float64(x["time_s"])-t)<=64eps(Float64)*max(abs(t),1.0)
                a=filter(same,now);b=filter(same,before);length(a)==length(b)==1 || throw(ArgumentError("saved balance sample missing or ambiguous"))
                left=only(a);right=only(b);lp=left["signed_process_W"];rp=right["signed_process_W"]
                lp isa AbstractDict && rp isa AbstractDict && Set(keys(lp))==Set(keys(rp)) || throw(ArgumentError("saved process contributions differ"))
                pairs=Tuple{Float64,Float64}[(Float64(left["storage_W"]),Float64(right["storage_W"]))]
                append!(pairs,[(Float64(lp[k]),Float64(rp[k])) for k in keys(lp)])
                all(x->all(isfinite,x),pairs) || throw(ArgumentError("saved balance sample is nonfinite"))
                rel=maximum((abs(x-y)/max(abs(x),abs(y),1e-300) for (x,y) in pairs);init=0.0)
                entry["max_relative_difference"]=rel;rel<=rtol || throw(ArgumentError("saved storage or process trace changed"))
                ares,bres=Float64(left["equation_residual_W"]),Float64(right["equation_residual_W"])
                isfinite(ares)&&isfinite(bres) || throw(ArgumentError("saved derived residual is nonfinite"))
                floor=64eps(Float64)*sum(max(abs(x),abs(y)) for (x,y) in pairs)
                entry["residual_absolute_difference_W"]=abs(ares-bres)
                entry["residual_roundoff_floor_W"]=floor
                abs(ares-bres)<=rtol*max(abs(ares),abs(bres),1e-300)+floor ||
                    throw(ArgumentError("saved derived residual differs beyond its actual storage/process roundoff"))
                entry["status"]="consistent"
            catch err
                entry["reason"]=sprint(showerror,err);push!(issues,"$id: $(entry["reason"])")
            end
        end
    end
    Dict{String,Any}("status"=>(isempty(issues)&&!isempty(checks) ? "consistent" : "incomplete"),
        "comparisons"=>checks,"issues"=>issues,"relative_tolerance"=>Float64(rtol),
        "scope"=>"saved declared derived storage, residual and process traces only")
end
