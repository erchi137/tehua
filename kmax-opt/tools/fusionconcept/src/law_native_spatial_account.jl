"Convert saved scalar, vector, or row-nested matrix traces to Julia's storage order."
function saved_trace_vector(value)
    value isa Real && !(value isa Bool) && return [Float64(value)]
    value isa AbstractArray || throw(ArgumentError("saved native trace is not numeric"))
    if value isa AbstractVector && !isempty(value) && first(value) isa AbstractVector
        all(row->row isa AbstractVector && length(row)==length(first(value)),value) ||
            throw(DimensionMismatch("saved native trace has a ragged matrix"))
        return Float64.(vec(permutedims(reduce(hcat,value))))
    end
    Float64.(vec(value))
end

"""Bound floating-point cancellation for the assembled finite-volume residual.

Source, geometry and connected balance traces still receive their ordinary
relative checks. Only the signed residual uses the magnitude of the underlying
same-component inputs for its roundoff floor.
"""
function _native_spatial_residual_roundoff(trace, name, source_key, value_count)
    storage = saved_trace_vector(trace[name*".global_storage"])
    volumes = saved_trace_vector(trace[name*".cell_measures"])
    source = saved_trace_vector(trace[source_key])
    flux = saved_trace_vector(trace[name*".face_flux_integrals"])
    components = length(storage)
    components > 0 && length(source) == components*length(volumes) == value_count &&
        length(flux)%components == 0 && all(isfinite,vcat(storage,volumes,source,flux)) ||
        throw(ArgumentError("invalid actual trace operands for residual roundoff"))
    flux_scale=vec(sum(abs.(reshape(flux,components,:));dims=2))
    source_scale=abs.(reshape(source,components,:)).*reshape(volumes,1,:)
    scale=source_scale.+abs.(storage).+flux_scale
    vec((64*eps(Float64)).*scale)
end

function _native_spatial_residual_matches(a,b,current,old,name,source_key,rtol)
    key=String(source_key)
    all(t->haskey(t,key) && all(s->haskey(t,name*s),
        (".global_storage",".cell_measures",".face_flux_integrals")),(current,old)) ||
        return false
    floor=max.(_native_spatial_residual_roundoff(current,name,key,length(a)),
               _native_spatial_residual_roundoff(old,name,key,length(b)))
    all(j->abs(a[j]-b[j])<=rtol*max(abs(a[j]),abs(b[j]),1e-300)+floor[j],eachindex(a))
end

"""Check every native spatial trace used for saved-state balance reconstruction.

The comparison is elementwise and dimension-aware; one large equation or
component cannot hide a different source or face flux. Missing, changed, or
nonfinite traces return `incomplete`, not an inferred historical result.
"""
function native_spatial_saved_compatibility(candidate::Candidate,samples::AbstractVector{<:Evaluation},saved_steps;
                                             rtol::Real=1e-10)
    isfinite(rtol) && rtol>0 || throw(ArgumentError("trace comparison tolerance must be finite and positive"))
    saved_steps isa AbstractVector && length(samples)==length(saved_steps) && !isempty(samples) ||
        throw(ArgumentError("each saved spatial sample requires its actual trace record"))
    index=state_index(candidate)
    signature(idx)=(idx.unknown_count,idx.differential_count,[(b.operator_id,b.role,b.value_range,b.rate_range) for b in idx.blocks])
    for k in eachindex(samples)
        samples[k].candidate_id==candidate.id && signature(samples[k].state_index)==signature(index) ||
            throw(ArgumentError("saved spatial sample belongs to a different candidate or state index"))
        item=saved_steps[k];item isa AbstractDict && haskey(item,"time_s") || throw(ArgumentError("saved spatial sample has no time"))
        t=Float64(item["time_s"]);isfinite(t) && isfinite(samples[k].time) &&
            abs(t-samples[k].time)<=64eps(Float64)*max(abs(t),abs(samples[k].time),1.0) ||
            throw(ArgumentError("saved spatial sample time differs from its reconstruction"))
        for (key,actual) in (("y",samples[k].y),("ydot",samples[k].ydot))
            haskey(item,key) || throw(ArgumentError("saved spatial sample has no $key"))
            original=saved_trace_vector(item[key])
            length(original)==length(actual) && all(isfinite,original) && all(isfinite,actual) ||
                throw(ArgumentError("saved spatial $key dimensions or finiteness differ"))
            all(j->abs(original[j]-actual[j])<=rtol*max(abs(original[j]),abs(actual[j]),1e-300),eachindex(actual)) ||
                throw(ArgumentError("saved spatial $key differs from its reconstruction"))
        end
    end
    records=Dict{String,Any}[];issues=String[]
    for (id,op) in candidate.operators
        op.kind==:equation || continue
        nodes=[(name,node) for (name,node) in op.ast if node.op==:spatial_balance]
        isempty(nodes) && continue
        for (name,node) in nodes, k in eachindex(samples)
            current=get(samples[k].equation_traces,id,nothing)
            old=get(get(saved_steps[k],"equation_traces",Dict()),id,nothing)
            for suffix in ("",".integrated_source",".open_boundary_flux_total",".cell_measures",".cell_measure_rate")
                key=name*suffix;entry=Dict{String,Any}("equation"=>id,"step"=>k,"trace"=>key,"status"=>"incomplete")
                push!(records,entry)
                try
                    current isa AbstractDict && old isa AbstractDict && haskey(current,key) && haskey(old,key) ||
                        throw(ArgumentError("saved or current trace is missing"))
                    a=saved_trace_vector(current[key]);b=saved_trace_vector(old[key])
                    length(a)==length(b) && all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("trace dimensions or finiteness differ"))
                    relative=maximum((abs(a[j]-b[j])/max(abs(a[j]),abs(b[j]),1e-300) for j in eachindex(a));init=0.0)
                    absolute=maximum(abs.(a.-b);init=0.0)
                    entry["max_relative_difference"]=relative;entry["max_absolute_difference"]=absolute
                    if relative>rtol
                        isempty(suffix) && _native_spatial_residual_matches(a,b,current,old,name,node.args[8],rtol) ||
                            throw(ArgumentError("saved and current trace values differ"))
                        entry["roundoff_basis"]="same-component storage, source and face-flux magnitudes"
                    end
                    entry["status"]="consistent"
                catch err
                    entry["reason"]=sprint(showerror,err);push!(issues,"$id step $k $key: $(entry["reason"])")
                end
            end
        end
    end
    # Check the equation root and every AST/connected trace consumed by the
    # source decomposition, including additive terms outside the FV primitive.
    # A matching net source alone cannot establish that its components match.
    for (id,op) in candidate.operators
        op.kind==:equation || continue
        nodes=[(name,node) for (name,node) in op.ast if node.op==:spatial_balance]
        for (name,node) in nodes
            try
                tracekeys=Set{Tuple{Symbol,String,String}}([(:equation,id,String(op.root)),(:equation,id,String(node.args[8]))])
                for leaf in vcat(equation_source_leaves(candidate,op,String(node.args[8])),equation_source_leaves(candidate,op,String(op.root)))
                    if leaf.kind==:node
                        push!(tracekeys,(:equation,id,leaf.reference))
                    else
                        source=candidate.operators[leaf.source_operator]
                        source.kind in (:state,:input_data,:time) || begin
                            length(source.outputs)==1 || throw(ArgumentError("connected source has ambiguous outputs"))
                            push!(tracekeys,(:operator,source.id,source.root))
                        end
                    end
                end
                filter!(x->!startswith(x[3],"\$"),tracekeys)
                for (kind,owner,key) in tracekeys, k in eachindex(samples)
                    entry=Dict{String,Any}("equation"=>id,"step"=>k,"trace"=>key,"owner"=>owner,"kind"=>string(kind),"status"=>"incomplete")
                    push!(records,entry)
                    try
                        actual=kind==:equation ? samples[k].equation_traces : samples[k].operator_traces
                        oldkey=kind==:equation ? "equation_traces" : "operator_traces"
                        old=get(saved_steps[k],oldkey,Dict())
                        haskey(actual,owner) && haskey(actual[owner],key) && haskey(old,owner) && haskey(old[owner],key) ||
                            throw(ArgumentError("saved or reconstructed additive trace is missing"))
                        a=saved_trace_vector(actual[owner][key]);b=saved_trace_vector(old[owner][key])
                        length(a)==length(b) && all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("additive trace dimensions or finiteness differ"))
                        rel=maximum((abs(a[j]-b[j])/max(abs(a[j]),abs(b[j]),1e-300) for j in eachindex(a));init=0.0)
                        entry["max_relative_difference"]=rel
                        if rel>rtol
                            kind==:equation && owner==id && key==name &&
                                _native_spatial_residual_matches(a,b,actual[owner],old[owner],name,node.args[8],rtol) ||
                                throw(ArgumentError("saved and reconstructed additive trace differs"))
                            entry["roundoff_basis"]="same-component storage, source and face-flux magnitudes"
                        end
                        entry["status"]="consistent"
                    catch err
                        entry["reason"]=sprint(showerror,err);push!(issues,"$id step $k $owner.$key: $(entry["reason"])")
                    end
                end
            catch err
                push!(issues,"$id additive source trace discovery: $(sprint(showerror,err))")
            end
        end
    end
    Dict{String,Any}("status"=>(isempty(records) || !isempty(issues) ? "incomplete" : "consistent"),
        "comparisons"=>records,"issues"=>issues,"relative_tolerance"=>Float64(rtol),
        "scope"=>"saved spatial equation roots, source, open-face and geometry traces only")
end

"""Enumerate additive source terms from the actual equation, retaining repeats.

Only algebraic addition, subtraction, negation and explicit scale are
distributed. Every other expression is an indivisible actual AST term. This
is a mathematical decomposition, not an inference of physical categories.
"""
function sample_source_matrix(candidate::Candidate,op::HyperOperator,sample::Evaluation,leaf,ncomp::Int,nc::Int,rateunit)
    if leaf.kind==:node
        traces=op.kind==:equation ? sample.equation_traces : sample.operator_traces
        haskey(traces,op.id) && haskey(traces[op.id],leaf.reference) ||
            throw(ArgumentError("actual source AST trace is missing"))
        value=traces[op.id][leaf.reference]
        unit=parse_si_unit(op.ast[leaf.reference].unit);shape=nothing
    else
        source=candidate.operators[leaf.source_operator];port=source.outputs[leaf.source_port]
        unit=port.type.physical.unit;shape=port.type.physical.shape
        if source.kind==:state
            block=only(filter(b->b.operator_id==source.id,sample.state_index.blocks))
            if leaf.source_port=="value"
                value=sample.y[block.value_range]
            elseif leaf.source_port=="rate" && block.rate_range!==nothing
                value=sample.ydot[block.rate_range]
            else
                throw(ArgumentError("source state port is not an actual value or rate"))
            end
        elseif source.kind==:input_data
            trace=get(sample.operator_traces,source.id,nothing)
            if trace isa AbstractDict && haskey(trace,"input_values")
                input_values=trace["input_values"]
                input_values isa AbstractDict && haskey(input_values,leaf.source_port) ||
                    throw(ArgumentError("actual input snapshot is missing its source port"))
                value=input_values[leaf.source_port]
            else
                # Saved Evaluations from before snapshots contain no input
                # trace. Retain their previous fixed-input compatibility.
                any(t->t isa AbstractDict && haskey(t,"input_values"),values(sample.operator_traces)) &&
                    throw(ArgumentError("actual input snapshot is incomplete"))
                value=port.value
            end
            value===nothing && throw(ArgumentError("source input has no value"))
        elseif source.kind==:time
            value=sample.time
        else
            length(source.outputs)==1 && haskey(sample.operator_traces,source.id) &&
                haskey(sample.operator_traces[source.id],source.root) || throw(ArgumentError("source output requires an explicit trace"))
            value=sample.operator_traces[source.id][source.root]
        end
    end
    factor=unit_conversion_factor(unit,rateunit)*leaf.coefficient
    matrix=if value isa Real && !(value isa Bool)
        fill(Float64(value),ncomp,nc)
    elseif value isa AbstractMatrix && size(value)==(ncomp,nc)
        Float64.(value)
    elseif value isa AbstractVector && length(value)==ncomp*nc
        reshape(Float64.(value),ncomp,nc)
    elseif value isa AbstractVector && length(value)==nc && shape!==nothing && isempty(shape.component_extents)
        repeat(reshape(Float64.(value),1,nc),ncomp,1)
    else
        throw(DimensionMismatch("source term does not match the actual cell field"))
    end
    all(isfinite,matrix) || throw(ArgumentError("source term is nonfinite"))
    matrix.*factor
end

"""Bounded native spatial balances from connected states, sources, and faces.

This uses `independent_balance` and claims no complete system evaluation.
Changing measures use actual endpoint inventories and per-step geometry; the
discrete product defect is diagnostic and is never booked as physical loss.
"""
function native_spatial_balance_report(candidate::Candidate,samples::AbstractVector{<:Evaluation};tolerance::Real=1e-2)
    isfinite(tolerance) && tolerance>0 || throw(ArgumentError("balance tolerance must be finite and positive"))
    length(samples)>=2 || throw(ArgumentError("native spatial account requires at least two actual samples"))
    index=state_index(candidate)
    signature(idx)=(idx.unknown_count,idx.differential_count,[(b.operator_id,b.role,b.value_range,b.rate_range) for b in idx.blocks])
    all(s->signature(s.state_index)==signature(index) && s.candidate_id==candidate.id,samples) ||
        throw(ArgumentError("native samples do not match the complete candidate state"))
    times=Float64[s.time for s in samples];widths=diff(times)
    all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("native sample times must increase"))
    all(s->all(isfinite,s.y)&&all(isfinite,s.ydot)&&all(isfinite,s.residual),samples) ||
        throw(ArgumentError("native sample contains nonfinite state or residual"))
    records=Dict{String,Any}();issues=String[]
    for (id,op) in candidate.operators
        op.kind==:equation || continue
        nodes=[(name,node) for (name,node) in op.ast if node.op==:spatial_balance]
        isempty(nodes) && continue
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            length(nodes)==1 || throw(ArgumentError("multiple spatial-balance nodes require an explicit decomposition"))
            name,node=only(nodes)
            node.factor==1 || throw(ArgumentError("spatial primitive must be unscaled"))
            root_leaves=equation_source_leaves(candidate,op,String(op.root))
            spatial_leaves=filter(x->x.kind==:node && x.reference==name,root_leaves)
            length(spatial_leaves)==1 && only(spatial_leaves).coefficient==1.0 ||
                throw(ArgumentError("equation must include one unscaled additive spatial balance"))
            outer_leaves=filter(x->!(x.kind==:node && x.reference==name),root_leaves)
            length(node.args) in (9,10) || throw(ArgumentError("spatial balance has an unexpected primitive signature"))
            function connected(arg)
                startswith(arg,"\$") || throw(ArgumentError("spatial field, rate and geometry must be explicit connected ports"))
                port=arg[2:end];haskey(op.inputs,port) || throw(ArgumentError("spatial port is missing"))
                edges=filter(e->e.target.operator==id && e.target.port==port,candidate.connections)
                length(edges)==1 || throw(ArgumentError("spatial port must have one connection"))
                (port,only(edges).source)
            end
            _,field=connected(node.args[1]);_,rate=connected(node.args[2]);coord_port,_=connected(node.args[3])
            field.operator==rate.operator && field.port=="value" && rate.port=="rate" ||
                throw(ArgumentError("spatial field and rate do not come from the same differential state"))
            state=get(candidate.operators,field.operator,nothing)
            state!==nothing && state.kind==:state || throw(ArgumentError("spatial field is not a declared state"))
            block=only(filter(b->b.operator_id==field.operator,index.blocks));block.role==:differential || throw(ArgumentError("spatial field is not differential"))
            shape=state.outputs["value"].type.physical.shape
            shape.location==:cells && length(shape.component_extents)<=1 || throw(ArgumentError("only scalar or vector cell fields are supported"))
            coordinates=op.inputs[coord_port].physical.shape
            dims=coordinates.component_extents
            coordinates.location==:vertices && length(dims)==1 && dims[1] in (2,3) ||
                throw(ArgumentError("explicit 2D or 3D vertex coordinates are required"))
            dim=dims[1];ncomp=isempty(shape.component_extents) ? 1 : only(shape.component_extents)
            inventory_unit=unit_multiply(state.outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim))
            inventory_unit_expression="("*state.outputs["value"].type.unit*")*m^"*string(dim)
            scalar_type=TypedPhysicalType(inventory_unit,FieldShape())
            rateunit=unit_divide(state.outputs["value"].type.physical.unit,parse_si_unit("s"))
            integrated_rateunit=unit_divide(inventory_unit,parse_si_unit("s"))
            leaves=equation_source_leaves(candidate,op,node.args[8])
            rootref=String(node.args[8])
            source_root=if startswith(rootref,"\$")
                only(equation_source_leaves(candidate,op,rootref))
            else
                haskey(op.ast,rootref) || throw(ArgumentError("source root AST is missing"))
                (id="source_root",kind=:node,reference=rootref,coefficient=1.0,
                    trail="source",source_operator=op.id,source_port=rootref)
            end
            traces=Dict{String,Any}[]
            for sample in samples
                t=get(sample.equation_traces,id,nothing);t isa AbstractDict || throw(ArgumentError("actual equation trace missing"))
                all(k->haskey(t,name*"."*k),("cell_measures","cell_measure_rate","integrated_source","open_boundary_flux_total")) ||
                    throw(ArgumentError("spatial primitive lacks an actual required trace"))
                push!(traces,t)
            end
            volumes=Float64.(vec(traces[1][name*".cell_measures"]));nc=length(volumes)
            all(v->isfinite(v)&&v>0,volumes) && length(block.value_range)==ncomp*nc || throw(ArgumentError("invalid cell measures or state shape"))
            measures=Vector{Vector{Float64}}();measure_rates=Vector{Vector{Float64}}()
            for t in traces
                v=Float64.(vec(t[name*".cell_measures"]));dv=Float64.(vec(t[name*".cell_measure_rate"]))
                length(v)==nc && length(dv)==nc && all(x->isfinite(x)&&x>0,v) && all(isfinite,dv) ||
                    throw(ArgumentError("cell measures or their rates are invalid"))
                push!(measures,v);push!(measure_rates,dv)
            end
            changing=any(any(!iszero,x) for x in measure_rates) || any(any(i->measures[k][i]!=volumes[i],1:nc) for k in eachindex(measures))
            function inventories(sample,v)
                q=reshape(Float64.(sample.y[block.value_range]),ncomp,nc)
                [sum(q[j,c]*v[c] for c in 1:nc) for j in 1:ncomp]
            end
            initial=inventories(first(samples),first(measures));final=inventories(last(samples),last(measures));source=zeros(ncomp);boundary=zeros(ncomp);gross=zeros(ncomp)
            source_terms=Dict(leaf.id=>zeros(ncomp) for leaf in leaves);source_worst=0.0
            outer_terms=Dict(leaf.id=>zeros(ncomp) for leaf in outer_leaves);root_worst=0.0
            process_steps=Dict{String,Any}[]
            storage_integral=zeros(ncomp);residual_integral=zeros(ncomp);spatial_residual_integral=zeros(ncomp)
            outer_residual_integral=zeros(ncomp);geometry_defect=zeros(nc)
            for k in eachindex(widths)
                tr=traces[k+1];a=Float64.(vec(tr[name*".integrated_source"]));b=Float64.(vec(tr[name*".open_boundary_flux_total"]))
                step_sources=Dict(leaf.id=>zeros(ncomp) for leaf in leaves)
                step_outer=Dict("outer_"*leaf.id=>zeros(ncomp) for leaf in outer_leaves)
                length(a)==ncomp && length(b)==ncomp && all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("source or open-face trace is invalid"))
                volumes=measures[k+1]
                if changing
                    all(key->haskey(tr,name*"."*key),("global_storage","global_residual")) || throw(ArgumentError("changing measures require actual storage and residual traces"))
                    block.rate_range!==nothing || throw(ArgumentError("changing-measure state has no rate"))
                    q=reshape(Float64.(samples[k+1].y[block.value_range]),ncomp,nc)
                    prior=reshape(Float64.(samples[k].y[block.value_range]),ncomp,nc)
                    factor=unit_conversion_factor(state.outputs["rate"].type.physical.unit,rateunit)
                    qdot=reshape(Float64.(samples[k+1].ydot[block.rate_range]).*factor,ncomp,nc)
                    storage=Float64.(vec(tr[name*".global_storage"]));residual=Float64.(vec(tr[name*".global_residual"]))
                    length(storage)==ncomp && length(residual)==ncomp && all(isfinite,storage) && all(isfinite,residual) || throw(ArgumentError("changing-measure traces are invalid"))
                    prior_measures=volumes
                    if haskey(tr,name*".previous_cell_measures")
                        prior_measures=Float64.(vec(tr[name*".previous_cell_measures"]))
                        length(prior_measures)==nc && all(i->isapprox(prior_measures[i],measures[k][i];rtol=1e-10,atol=0),1:nc) ||
                            throw(ArgumentError("implicit moving storage does not use the actual previous geometry"))
                        step=Float64(get(tr,name*".implicit_motion_step_s",NaN))
                        isfinite(step) && isapprox(step,widths[k];rtol=1e-10,atol=0) ||
                            throw(ArgumentError("implicit moving storage uses a different actual step"))
                    end
                    for j in 1:ncomp
                        parts=[qdot[j,c]*prior_measures[c]+q[j,c]*measure_rates[k+1][c] for c in 1:nc]
                        direct=sum(parts)
                        abs(direct-storage[j])<=1e-10*max(abs(direct),abs(storage[j]),sum(abs,parts),1e-300) || throw(ArgumentError("moving storage trace does not match state and geometry"))
                        for c in 1:nc
                            discrete=(q[j,c]-prior[j,c])/widths[k]
                            abs(discrete-qdot[j,c])<=1e-8*max(abs(discrete),abs(qdot[j,c]),1e-12) || throw(ArgumentError("moving state does not follow the declared backward-Euler update"))
                        end
                    end
                    storage_integral .+= storage.*widths[k];residual_integral .+= residual.*widths[k]
                    spatial_residual_integral .+= residual.*widths[k]
                    geometry_defect .+= volumes.-measures[k].-widths[k].*measure_rates[k+1]
                end
                values=[sample_source_matrix(candidate,op,samples[k+1],leaf,ncomp,nc,rateunit) for leaf in leaves]
                whole=sample_source_matrix(candidate,op,samples[k+1],source_root,ncomp,nc,rateunit)
                reconstructed=reduce(+,values)
                for i in eachindex(whole)
                    relative=abs(reconstructed[i]-whole[i])/max(abs(whole[i]),sum(abs(v[i]) for v in values),1e-300)
                    relative<=1e-10 || throw(ArgumentError("source terms do not reconstruct the actual source"))
                    source_worst=max(source_worst,relative)
                end
                for j in 1:ncomp
                    actual=sum(whole[j,c]*volumes[c] for c in 1:nc)
                    abs(actual-a[j])<=1e-10*max(abs(actual),abs(a[j]),sum(abs(whole[j,c]*volumes[c]) for c in 1:nc),1e-300) ||
                        throw(ArgumentError("source root does not match integrated primitive trace"))
                    for (leaf,val) in zip(leaves,values)
                        rate=sum(val[j,c]*volumes[c] for c in 1:nc)
                        step_sources[leaf.id][j]=rate
                        source_terms[leaf.id][j]+=rate*widths[k]
                        # Gross turnover is measured before distinct actual
                        # source contributions or cells cancel each other.
                        gross[j]+=sum(abs(val[j,c])*volumes[c] for c in 1:nc)*widths[k]
                    end
                end
                # The root may add explicit integrated cell contributions to
                # the spatial primitive. Retain each actual algebraic term;
                # a residual-side term contributes with opposite inventory sign.
                outer_values=[sample_source_matrix(candidate,op,samples[k+1],leaf,ncomp,nc,integrated_rateunit) for leaf in outer_leaves]
                primitive=sample_source_matrix(candidate,op,samples[k+1],only(spatial_leaves),ncomp,nc,integrated_rateunit)
                rootleaf=(id="equation_root",kind=:node,reference=String(op.root),coefficient=1.0,
                    trail="root",source_operator=op.id,source_port=String(op.root))
                rootvalue=sample_source_matrix(candidate,op,samples[k+1],rootleaf,ncomp,nc,integrated_rateunit)
                for i in eachindex(rootvalue)
                    parts=[primitive[i];[v[i] for v in outer_values]]
                    rel=abs(sum(parts)-rootvalue[i])/max(abs(rootvalue[i]),sum(abs,parts),1e-300)
                    rel<=1e-10 || throw(ArgumentError("actual equation root does not match its additive spatial terms"))
                    root_worst=max(root_worst,rel)
                end
                for j in 1:ncomp
                    for (leaf,val) in zip(outer_leaves,outer_values)
                        amount=sum(val[j,c] for c in 1:nc)*widths[k]
                        step_outer["outer_"*leaf.id][j]=-amount/widths[k]
                        outer_terms[leaf.id][j]-=amount
                        gross[j]+=sum(abs(val[j,c]) for c in 1:nc)*widths[k]
                        if changing;residual_integral[j]+=amount;outer_residual_integral[j]+=amount;end
                    end
                end
                source .+= a.*widths[k];boundary .-= b.*widths[k];gross .+= abs.(b).*widths[k]
                push!(process_steps,Dict("time_s"=>samples[k+1].time,"source_rates"=>step_sources,"outer_rates"=>step_outer))
            end
            if changing
                temporal=(final.-initial).-storage_integral
                for j in 1:ncomp
                    defect=(final[j]-initial[j])-source[j]-boundary[j]-sum((outer_terms[l.id][j] for l in outer_leaves);init=0.0)
                    abs(defect-temporal[j]-residual_integral[j])<=1e-8*max(abs(final[j]-initial[j]),gross[j],abs(storage_integral[j]),abs(residual_integral[j]),1e-12) ||
                        throw(ArgumentError("moving discrete inventory identity is inconsistent"))
                end
                record["discrete_inventory_minus_integrated_storage"]=temporal
                record["integrated_spatial_residual"]=spatial_residual_integral
                record["integrated_outer_residual"]=outer_residual_integral
                record["integrated_equation_residual"]=residual_integral
                record["discrete_cell_measure_defect"]=geometry_defect
                record["discrete_defect_scope"]="numerical diagnostic only; no physical-loss term is added"
            end
            results=Dict{String,Any}[]
            for j in 1:ncomp
                initial_value=TypedPhysicalValue(initial[j],scalar_type);final_value=TypedPhysicalValue(final[j],scalar_type)
                contributions=Dict{String,TypedPhysicalValue}(leaf.id=>TypedPhysicalValue(source_terms[leaf.id][j],scalar_type) for leaf in leaves)
                contributions["open_face_net"]=TypedPhysicalValue(boundary[j],scalar_type)
                for leaf in outer_leaves
                    contributions["outer_"*leaf.id]=TypedPhysicalValue(outer_terms[leaf.id][j],scalar_type)
                end
                b=independent_balance(initial_value,final_value,contributions;required=collect(keys(contributions)),
                    scale=max(abs(final[j]-initial[j]),gross[j],1e-12),tolerance=tolerance)
                push!(results,Dict{String,Any}("component"=>j,"status"=>b.status,"unit"=>inventory_unit_expression,"initial"=>initial[j],"final"=>final[j],
                    "delta"=>b.delta,"source"=>source[j],"open_face_signed"=>boundary[j],"gross_scale"=>gross[j],
                    "gross_scale_basis"=>"sum of absolute actual source terms by cell, outer terms and net open-face flow",
                    "defect"=>b.defect,"relative_defect"=>b.relative_defect,"tolerance"=>b.tolerance))
            end
            merge!(record,Dict{String,Any}("status"=>(all(x->x["status"]=="within_tolerance",results) ? "computed" : "incomplete"),
                "state_operator"=>field.operator,"primitive_node"=>name,"spatial_dimension"=>dim,"components"=>results,
                "cell_measure_mode"=>(changing ? "changing" : "fixed"),
                "source_terms"=>[Dict("id"=>leaf.id,"kind"=>string(leaf.kind),"reference"=>leaf.reference,
                    "coefficient"=>leaf.coefficient,"lineage"=>leaf.trail,"source_operator"=>leaf.source_operator,
                    "source_port"=>leaf.source_port,"integrated_components"=>source_terms[leaf.id],
                    "unit"=>inventory_unit_expression,"physical_category"=>"unknown") for leaf in leaves],
                "source_reconstruction_max_relative_difference"=>source_worst,
                "process_steps"=>process_steps,
                "outer_terms"=>[Dict("id"=>"outer_"*leaf.id,"kind"=>string(leaf.kind),"reference"=>leaf.reference,
                    "coefficient_on_residual"=>leaf.coefficient,"lineage"=>leaf.trail,"source_operator"=>leaf.source_operator,
                    "source_port"=>leaf.source_port,"signed_inventory_components"=>outer_terms[leaf.id],
                    "unit"=>inventory_unit_expression,"physical_category"=>"unknown") for leaf in outer_leaves],
                "root_reconstruction_max_relative_difference"=>root_worst,
                "scope"=>"actual assembled source and net open-face flow only; source categories, gross directions and physical completeness are unknown"))
            record["status"]=="computed" || push!(issues,"$id local balance exceeds its tolerance")
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records) || !isempty(issues) ? "incomplete" : "partial"),"equations"=>records,
        "issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"native spatial equation balance through shared independent_balance; no full system, physical boundary classification or device claim")
end
