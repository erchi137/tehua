"""Pointwise backward-Euler balances for explicitly connected native state rates.

This is a local state-variable balance, not a resource or system-energy ledger.
It accepts only an equation structurally equal to a differential state rate
minus a declared source. No physical meaning is inferred from identifiers.
"""
function native_pointwise_balance_report(candidate::Candidate,samples::AbstractVector{<:Evaluation};tolerance::Real=1e-2)
    isfinite(tolerance) && tolerance>0 || throw(ArgumentError("tolerance must be positive"))
    length(samples)>=2 || throw(ArgumentError("at least two samples required"))
    index=state_index(candidate)
    signature(idx)=(idx.unknown_count,idx.differential_count,[(b.operator_id,b.role,b.value_range,b.rate_range) for b in idx.blocks])
    all(s->s.candidate_id==candidate.id && signature(s.state_index)==signature(index),samples) ||
        throw(ArgumentError("sample state signature mismatch"))
    widths=diff([s.time for s in samples]);all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("invalid sample times"))
    records=Dict{String,Any}();issues=String[]
    for (id,op) in candidate.operators
        op.kind==:equation && haskey(op.ast,op.root) || continue
        root=op.ast[op.root]
        root.op==:subtract && root.factor==1 && length(root.args)==2 && startswith(root.args[1],"\$") || continue
        port=root.args[1][2:end]
        edges=filter(e->e.target.operator==id && e.target.port==port,candidate.connections)
        length(edges)==1 || continue
        src=only(edges).source;src.port=="rate" || continue
        haskey(candidate.operators,src.operator) || continue
        state=candidate.operators[src.operator];state.kind==:state || continue
        blocks=filter(b->b.operator_id==src.operator && b.role==:differential,index.blocks)
        length(blocks)==1 || continue
        record=Dict{String,Any}("status"=>"incomplete","state_operator"=>src.operator,
            "scope"=>"pointwise state variable only; not an inventory, physical category or full evaluation")
        records[id]=record
        try
            block=only(blocks);n=length(block.value_range);block.rate_range!==nothing || throw(ArgumentError("rate range missing"))
            n==length(block.rate_range) || throw(DimensionMismatch("state and rate dimensions differ"))
            stateunit=state.outputs["value"].type.physical.unit
            state_shape=state.outputs["value"].type.physical.shape
            components=prod(state_shape.component_extents;init=1)
            cells=prod(state_shape.spatial_extents;init=1)
            components*cells==n || throw(DimensionMismatch("pointwise state shape does not match its state block"))
            rateunit=unit_divide(stateunit,parse_si_unit("s"))
            ratefactor=unit_conversion_factor(state.outputs["rate"].type.physical.unit,rateunit)
            scalar=TypedPhysicalType(stateunit,FieldShape())
            leaves=equation_source_leaves(candidate,op,String(root.args[2]))
            rootref=String(root.args[2])
            source_root=startswith(rootref,"\$") ? only(equation_source_leaves(candidate,op,rootref)) :
                (id="source_root",kind=:node,reference=rootref,coefficient=1.0,trail="source",source_operator=op.id,source_port=rootref)
            term_integrals=Dict(leaf.id=>zeros(n) for leaf in leaves)
            term_positive=Dict(leaf.id=>zeros(n) for leaf in leaves);term_negative=Dict(leaf.id=>zeros(n) for leaf in leaves)
            gross=zeros(n);roundoff=zeros(n);worst=0.0;process_steps=Dict{String,Any}[]
            for k in eachindex(widths)
                current=samples[k+1];previous=samples[k]
                y=Float64.(current.y[block.value_range]);yp=Float64.(previous.y[block.value_range])
                rate=Float64.(current.ydot[block.rate_range]).*ratefactor
                vals=[vec(sample_source_matrix(candidate,op,current,leaf,components,cells,rateunit)) for leaf in leaves]
                whole=vec(sample_source_matrix(candidate,op,current,source_root,components,cells,rateunit));reconstructed=reduce(+,vals)
                push!(process_steps,Dict{String,Any}("time_s"=>current.time,
                    "source_rates"=>Dict(leaf.id=>copy(value) for (leaf,value) in zip(leaves,vals))))
                for j in 1:n
                    rel=abs(reconstructed[j]-whole[j])/max(abs(whole[j]),sum(abs(v[j]) for v in vals),1e-300)
                    rel<=1e-10 || throw(ArgumentError("source decomposition does not reconstruct actual source"))
                    worst=max(worst,rel)
                    discrete=(y[j]-yp[j])/widths[k]
                    abs(discrete-rate[j])<=1e-8*max(abs(discrete),abs(rate[j]),1e-12) ||
                        throw(ArgumentError("saved states do not satisfy backward-Euler rate update"))
                    gross[j]+=sum(abs(value[j]) for value in vals)*widths[k]
                    # Bound accumulated subtraction/update roundoff in the
                    # units of this actual state, not in a universal scale.
                    roundoff[j]+=8eps(Float64)*max(abs(y[j]),abs(yp[j]))
                    for (leaf,value) in zip(leaves,vals)
                        signed=value[j]*widths[k];term_integrals[leaf.id][j]+=signed
                        term_positive[leaf.id][j]+=max(signed,0.0);term_negative[leaf.id][j]+=max(-signed,0.0)
                    end
                end
            end
            initial=Float64.(first(samples).y[block.value_range]);final=Float64.(last(samples).y[block.value_range])
            points=Dict{String,Any}[]
            for j in 1:n
                contributions=Dict{String,TypedPhysicalValue}(leaf.id=>TypedPhysicalValue(term_integrals[leaf.id][j],scalar) for leaf in leaves)
                b=independent_balance(TypedPhysicalValue(initial[j],scalar),TypedPhysicalValue(final[j],scalar),contributions;
                    required=collect(keys(contributions)),scale=max(abs(final[j]-initial[j]),gross[j],1e-12),tolerance=tolerance)
                status=(gross[j]==0 && abs(b.defect)<=roundoff[j]) ? "within_tolerance" : b.status
                push!(points,Dict("point"=>j,"status"=>status,"initial"=>initial[j],"final"=>final[j],
                    "defect"=>b.defect,"relative_defect"=>b.relative_defect,"gross_scale"=>gross[j],
                    "zero_source_roundoff_bound"=>roundoff[j],"unadjusted_balance_status"=>b.status,
                    "gross_scale_basis"=>"sum of absolute actual decomposed source terms per interval"))
            end
            record["status"]=all(p->p["status"]=="within_tolerance",points) ? "computed" : "incomplete"
            record["unit"]=state.outputs["value"].type.unit;record["points"]=points
            record["process_steps"]=process_steps
            record["source_reconstruction_max_relative_difference"]=worst
            record["source_terms"]=[Dict("id"=>l.id,"kind"=>string(l.kind),"reference"=>l.reference,
                "source_operator"=>l.source_operator,"source_port"=>l.source_port,"coefficient"=>l.coefficient,
                "lineage"=>l.trail,"integrated_points"=>term_integrals[l.id],
                "positive_integrated_points"=>term_positive[l.id],"negative_integrated_points"=>term_negative[l.id],
                "physical_category"=>"unknown") for l in leaves]
            record["status"]=="computed" || push!(issues,"$id pointwise balance exceeds tolerance")
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),
        "equations"=>records,"issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"actual pointwise state balances only; no inventory, boundaries or system claim")
end

"""Compare every actual pointwise source trace used for saved reconstruction."""
function native_pointwise_saved_compatibility(candidate::Candidate,samples::AbstractVector{<:Evaluation},saved_steps;
                                              rtol::Real=1e-10,start_evaluation::Union{Nothing,Evaluation}=nothing)
    base=native_spatial_saved_compatibility(candidate,samples,saved_steps;rtol=rtol)
    issues=copy(base["issues"]);checks=Dict{String,Any}[]
    # A candidate without spatial equations may still have valid state checks.
    # Balance reconstruction needs the actual beginning of the interval.
    # Saved trace comparison below still compares only the saved step samples.
    balance_samples=start_evaluation===nothing ? samples : Evaluation[start_evaluation;samples]
    report=native_pointwise_balance_report(candidate,balance_samples)
    isempty(report["equations"]) && push!(issues,"no supported pointwise equations")
    for (id,record) in report["equations"]
        op=candidate.operators[id];root=op.ast[op.root]
        leaves=try equation_source_leaves(candidate,op,String(root.args[2])) catch err
            push!(issues,"$id source enumeration: $(sprint(showerror,err))");continue
        end
        keys_to_check=Set{Tuple{Symbol,String,String}}([(:equation,id,op.root)])
        startswith(root.args[2],"\$") || push!(keys_to_check,(:equation,id,root.args[2]))
        for leaf in leaves
            if leaf.kind==:node
                push!(keys_to_check,(:equation,id,leaf.reference))
            else
                source=candidate.operators[leaf.source_operator]
                source.kind in (:state,:input_data,:time) || push!(keys_to_check,(:operator,source.id,source.root))
            end
        end
        for (kind,owner,key) in keys_to_check, k in eachindex(samples)
            entry=Dict{String,Any}("equation"=>id,"kind"=>string(kind),"operator"=>owner,"trace"=>key,"step"=>k,"status"=>"incomplete")
            push!(checks,entry)
            try
                current=kind==:equation ? samples[k].equation_traces : samples[k].operator_traces
                savedkey=kind==:equation ? "equation_traces" : "operator_traces"
                old=get(saved_steps[k],savedkey,Dict())
                haskey(current,owner) && haskey(current[owner],key) && haskey(old,owner) && haskey(old[owner],key) ||
                    throw(ArgumentError("saved or reconstructed pointwise trace is missing"))
                a=saved_trace_vector(current[owner][key]);b=saved_trace_vector(old[owner][key])
                length(a)==length(b) && all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("pointwise trace dimension or finiteness mismatch"))
                rel=maximum((abs(a[j]-b[j])/max(abs(a[j]),abs(b[j]),1e-300) for j in eachindex(a));init=0.0)
                entry["max_relative_difference"]=rel
                rel<=rtol || throw(ArgumentError("saved pointwise trace differs"))
                entry["status"]="consistent"
            catch err
                entry["reason"]=sprint(showerror,err);push!(issues,"$id step $k $owner.$key: $(entry["reason"])")
            end
        end
    end
    Dict{String,Any}("status"=>(isempty(checks)||!isempty(issues) ? "incomplete" : "consistent"),
        "comparisons"=>checks,"issues"=>issues,"relative_tolerance"=>Float64(rtol),
        "scope"=>"saved pointwise equation and connected source traces; no physical validation")
end
