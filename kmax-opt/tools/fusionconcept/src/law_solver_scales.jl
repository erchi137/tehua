"""Build linear search coordinates for explicitly declared aggregate states.

This is an optional numerical search aid, not an acceptance test or an
inventory. Unsupported declarations remain the evaluator's responsibility.
The matrix maps the complete physical state to dimensionless aggregate defects.
"""
function aggregate_state_search_matrix(candidate::Candidate,plan)
    inventories=native_spatial_material_source_declarations(candidate)
    rows=Vector{Vector{Float64}}();n=plan.state_index.unknown_count
    function primitive_and_state(eqid)
        op=candidate.operators[eqid]
        node=only([x for x in values(op.ast) if x.op==:spatial_balance])
        arg=String(node.args[1]);startswith(arg,"\$") || throw(ArgumentError("aggregate state is not connected"))
        ref=plan.incoming[(eqid,arg[2:end])]
        ref.port=="value" && haskey(plan.state_blocks_by_id,ref.operator) ||
            throw(ArgumentError("aggregate state is not a state value"))
        (op=op,node=node,ref=ref,block=plan.state_blocks_by_id[ref.operator])
    end
    for (eqid,op) in candidate.operators
        spec=get(op.metadata,"native_material_aggregate_view",nothing)
        spec===nothing && continue
        spec isa AbstractDict || throw(ArgumentError("invalid aggregate search declaration"))
        ids=get(spec,"components",nothing)
        ids isa AbstractVector && length(ids)>=2 && length(unique(ids))==length(ids) ||
            throw(ArgumentError("aggregate search components are not explicit and distinct"))
        weights=get(spec,"coefficients",ones(length(ids)))
        weights isa AbstractVector && length(weights)==length(ids) &&
            all(w->w isa Real && !(w isa Bool) && isfinite(w) && w>0,weights) ||
            throw(ArgumentError("aggregate search coefficients are invalid"))
        aggregate=primitive_and_state(eqid)
        shape=candidate.operators[aggregate.ref.operator].outputs["value"].type.physical.shape
        shape.location==:cells && isempty(shape.component_extents) || throw(ArgumentError("aggregate search expects scalar cell states"))
        typ=candidate.operators[aggregate.ref.operator].outputs["value"].type.physical
        members=Any[];scale=copy(aggregate.block.reference_scale)
        for (rawid,weight) in zip(ids,weights)
            id=String(rawid);haskey(inventories,id) || throw(ArgumentError("aggregate search component is not a declared spatial inventory"))
            component=primitive_and_state(String(inventories[id]["equation"]))
            component.ref.operator!=aggregate.ref.operator || throw(ArgumentError("aggregate search state owns itself"))
            ct=candidate.operators[component.ref.operator].outputs["value"].type.physical;cs=ct.shape
            cs.location==shape.location && cs.space==shape.space && cs.component_extents==shape.component_extents &&
                cs.spatial_extents==shape.spatial_extents || throw(ArgumentError("aggregate search component shape differs"))
            for pos in (3,4)
                a=String(aggregate.node.args[pos]);b=String(component.node.args[pos])
                startswith(a,"\$") && startswith(b,"\$") || throw(ArgumentError("aggregate search geometry is not connected"))
                ar=plan.incoming[(eqid,a[2:end])];br=plan.incoming[(component.op.id,b[2:end])]
                ar.operator==br.operator && ar.port==br.port || throw(ArgumentError("aggregate search geometry differs"))
            end
            factor=Float64(weight)*unit_conversion_factor(ct.unit,typ.unit)
            length(component.block.reference_scale)==length(scale) || throw(DimensionMismatch("aggregate search scales differ"))
            scale=max.(scale,abs(factor).*component.block.reference_scale)
            push!(members,(block=component.block,factor=factor))
        end
        all(isfinite,scale) && all(>(0),scale) || throw(ArgumentError("aggregate search scale is invalid"))
        count=length(aggregate.block.value_range)
        all(x->length(x.block.value_range)==count,members) || throw(DimensionMismatch("aggregate search dimensions differ"))
        for k in 1:count
            row=zeros(n);row[aggregate.block.value_range[k]]=1/scale[k]
            for member in members;row[member.block.value_range[k]]-=member.factor/scale[k];end
            push!(rows,row)
        end
    end
    isempty(rows) ? zeros(0,n) : reduce(vcat,permutedims.(rows))
end

"""Result of a common scaled Newton solve or implicit trajectory step."""
struct LawSolveResult
    status::Symbol
    y::Vector{Float64}
    ydot::Vector{Float64}
    time::Float64
    iterations::Int
    residual_norm::Float64
    residual::Vector{Float64}
    evaluation::Union{Nothing,Evaluation}
    failure::Union{Nothing,String}
    trace::Vector{NamedTuple}
    step_method::Symbol
end

LawSolveResult(status,y,ydot,time,iterations,residual_norm,residual,evaluation,failure,trace) =
    LawSolveResult(status,y,ydot,time,iterations,residual_norm,residual,evaluation,failure,trace,:backward_euler)

function require_implicit_step_method(method::Symbol)
    method in (:backward_euler,:implicit_trapezoid) || throw(ArgumentError("unsupported implicit step method $method"))
    method
end

"Mathematical continuity structure, either native AST or declared model role."
function _law_is_current_continuity(op::HyperOperator)
    haskey(op.ast,op.root) || return false
    op.ast[op.root].op==:em_current_continuity ||
        get(op.metadata,"semantic_construction_role","")=="finite_volume_current_continuity"
end

function _law_component_values(raw, count::Int, fallback::Float64, name::String)
    values = raw === nothing ? fill(fallback, count) :
             raw isa AbstractVector ? Float64.(raw) : fill(Float64(raw), count)
    length(values) == 1 && count > 1 && (values = fill(only(values), count))
    length(values) == count || throw(DimensionMismatch("$name has $(length(values)) scales for $count components"))
    all(x -> isfinite(x) && x > 0, values) || throw(ArgumentError("$name scales must be finite and positive"))
    values
end

"""Build row scales from explicit equation metadata, with residual-magnitude fallback."""
function residual_row_scales(candidate::Candidate, initial::Evaluation;
                         plan::Union{Nothing,LawExecutionPlan}=nothing)
    scales = Float64[]
    equations = plan === nothing ?
        sort!([id for (id, op) in candidate.operators if op.kind == :equation]) :
        plan.equation_ids
    for id in equations
        op = candidate.operators[id]
        current = initial.residual_by_equation[id]
        count = current isa Number ? 1 : length(vec(current))
        current_values = current isa Number ? [abs(Float64(current))] : abs.(Float64.(vec(current)))
        fallback = max(maximum(current_values; init=0.0), 1.0)
        append!(scales, _law_component_values(get(op.metadata, "residual_scale", nothing), count,
                                               fallback, "equation $id residual"))
    end
    length(scales) == length(initial.residual) ||
        throw(DimensionMismatch("equation residual scales do not match assembled rows"))
    scales
end

"""Optional iteration-only row conditioning; declared acceptance scales stay intact."""
function _law_iteration_row_scales(candidate::Candidate, initial::Evaluation,
                                   plan::LawExecutionPlan, declared::AbstractVector)
    work=copy(declared);used=String[];offset=0
    for id in plan.equation_ids
        op=candidate.operators[id];value=initial.residual_by_equation[id]
        count=value isa Number ? 1 : length(vec(value))
        raw=get(op.metadata,"numerical_iteration_scale",nothing)
        if raw!==nothing
            values=try _law_component_values(raw,count,1.0,"iteration scale") catch err; err isa Union{ArgumentError,DimensionMismatch} || rethrow(); nothing end
            if values!==nothing
                range=offset+1:offset+count
                work[range].=max.(work[range],values)
                push!(used,id)
            end
        end
        offset+=count
    end
    work,used
end

function _law_bounds(index::StateIndex)
    lower = fill(-Inf, index.unknown_count)
    upper = fill(Inf, index.unknown_count)
    scales = ones(Float64, index.unknown_count)
    for block in index.blocks
        lower[block.value_range] .= block.lower_bound
        upper[block.value_range] .= block.upper_bound
        scales[block.value_range] .= block.reference_scale
        if block.physical_domain == :positive
            lower[block.value_range] .= max.(lower[block.value_range], nextfloat(0.0))
        elseif block.physical_domain == :nonnegative
            lower[block.value_range] .= max.(lower[block.value_range], 0.0)
        end
    end
    lower, upper, scales
end

"""Report an outward direction at an actual state boundary, without changing the solve.

This is evidence about the supplied consistent initial state and rate only;
it does not rule out another initial condition or a different physical model.
"""
function initial_domain_direction_evidence(candidate::Candidate,initial::Evaluation;
        initial_rate_known::Bool,dt::Real,tolerance::Real,plan=nothing)
    initial_rate_known || return Dict{String,Any}("status"=>"unknown","reason"=>"initial rate provenance is unknown")
    isfinite(dt) && dt>0 && isfinite(tolerance) && tolerance>0 ||
        throw(ArgumentError("positive finite time step and residual tolerance required"))
    index=initial.state_index;rows=residual_row_scales(candidate,initial;plan)
    scaled=maximum(abs.(initial.residual)./rows;init=0.0)
    isfinite(scaled) && scaled<=tolerance || return Dict{String,Any}("status"=>"unknown",
        "reason"=>"supplied initial state and rate do not satisfy the original scaled residual",
        "initial_scaled_residual"=>scaled,"residual_tolerance"=>Float64(tolerance))
    lower,upper,_=_law_bounds(index);outward=Dict{String,Any}[];unresolved=Dict{String,Any}[]
    equation_ids=plan===nothing ? sort!([id for (id,op) in candidate.operators if op.kind==:equation]) : plan.equation_ids
    ranges=Dict{String,UnitRange{Int}}();offset=0
    for id in equation_ids
        value=initial.residual_by_equation[id];count=value isa Number ? 1 : length(value)
        ranges[id]=(offset+1):(offset+count);offset+=count
    end
    for block in index.blocks
        block.rate_range===nothing && continue
        for (local_index,(i,r)) in enumerate(zip(block.value_range,block.rate_range))
            y=Float64(initial.y[i]);rate=Float64(initial.ydot[r]);scale=block.reference_scale[local_index]
            isfinite(y) && isfinite(rate) && isfinite(scale) && scale>0 || continue
            signed=rate*Float64(dt)/(scale*block.rate_conversion)
            side=(isfinite(lower[i]) && y==lower[i] && signed < -64eps(Float64)) ? "lower" :
                 (isfinite(upper[i]) && y==upper[i] && signed > 64eps(Float64)) ? "upper" : nothing
            side===nothing && continue
            edges=[e for e in candidate.connections if e.source.operator==block.operator_id && e.source.port=="rate" &&
                   candidate.operators[e.target.operator].kind==:equation]
            equations=sort!(unique(String[e.target.operator for e in edges]))
            record=Dict{String,Any}("state"=>block.operator_id,"component"=>local_index,"unit"=>block.unit,
                "state_value"=>y,"boundary"=>side,"boundary_value"=>(side=="lower" ? lower[i] : upper[i]),
                "actual_rate"=>rate,"rate_times_step_over_state_scale"=>signed,"connected_equations"=>equations)
            # Establish the sign only where an actual balance exposes this
            # rate directly. Compare its contribution with the local measured
            # residual and roundoff at that equation's own unit and scale.
            # Ambiguous forms remain unresolved; they are not rejected.
            candidates=Tuple{String,Float64}[]
            for edge in edges
                equation=candidate.operators[edge.target.operator]
                equation.root!==nothing && haskey(equation.ast,equation.root) || continue
                node=equation.ast[equation.root];node.factor==1 || continue
                port="\$"*edge.target.port
                rateunit=candidate.operators[block.operator_id].outputs["rate"].type.physical.unit
                equationunit=equation.outputs["residual"].type.physical.unit
                factor=try
                    if node.op==:subtract && length(node.args)==2 && String(node.args[1])==port
                        unit_conversion_factor(rateunit,equationunit)
                    elseif node.op==:spatial_balance && length(node.args)>=2 && String(node.args[2])==port
                        measures=get(initial.equation_traces[equation.id],String(equation.root)*".cell_measures",nothing)
                        measures isa AbstractVector && length(measures)==length(block.value_range) || continue
                        dims=[d for d in 1:3 if unit_compatible(unit_multiply(rateunit,unit_power(parse_si_unit("m"),d)),equationunit)]
                        length(dims)==1 || continue
                        Float64(measures[local_index])*unit_conversion_factor(unit_multiply(rateunit,unit_power(parse_si_unit("m"),only(dims))),equationunit)
                    else
                        continue
                    end
                catch err
                    err isa Union{ArgumentError,DimensionMismatch} || rethrow()
                    continue
                end
                isfinite(factor) && factor>0 && length(ranges[equation.id])==length(block.value_range) || continue
                push!(candidates,(equation.id,factor))
            end
            if length(candidates)!=1
                record["resolution"]="actual rate-balance coefficient is absent or ambiguous"
                push!(unresolved,record);continue
            end
            equation,factor=only(candidates);row=first(ranges[equation])+local_index-1
            residual=Float64(initial.residual[row]);contribution=rate*factor
            roundoff=64eps(Float64)*max(abs(contribution),rows[row],abs(residual),floatmin(Float64))
            record["balance_equation"]=equation;record["rate_to_balance_factor"]=factor
            record["rate_contribution_in_balance_units"]=contribution;record["actual_balance_residual"]=residual
            record["balance_roundoff_scale"]=roundoff
            if abs(contribution)>abs(residual)+roundoff
                record["resolution"]="outward rate exceeds actual local residual and equation-scale roundoff"
                push!(outward,record)
            else
                record["resolution"]="outward rate is not resolved beyond actual local residual and equation-scale roundoff"
                push!(unresolved,record)
            end
        end
    end
    Dict{String,Any}("status"=>(isempty(outward) ? "no_resolved_outward_initial_direction" : "outward_initial_direction_observed"),
        "initial_scaled_residual"=>scaled,"residual_tolerance"=>Float64(tolerance),"time_s"=>initial.time,
        "time_step_s"=>Float64(dt),"directions"=>outward,"unresolved_directions"=>unresolved,
        "scope"=>"supplied consistent initial state and rate; not a solve rejection or a claim about alternative initial conditions")
end

"""Record the scales actually supplied to the common solver, with semantic owners."""
function _law_scale_snapshot(candidate::Candidate, plan::LawExecutionPlan,
                             evaluation::Evaluation, row_scales::AbstractVector)
    _,_,columns=_law_bounds(plan.state_index)
    rates=_law_rate_scales(plan.state_index,candidate)
    states=Dict{String,Any}[]
    for block in plan.state_index.blocks
        op=candidate.operators[block.operator_id]
        id=String(get(op.metadata,"semantic_id",block.operator_id))
        entry=Dict{String,Any}("state_id"=>id,"unit"=>op.outputs["value"].type.unit,"value"=>collect(columns[block.value_range]))
        block.rate_range===nothing || (entry["rate"]=collect(rates[block.rate_range]))
        push!(states,entry)
    end
    rows=Dict{String,Any}[]; offset=0
    for eq in plan.equation_ids
        op=candidate.operators[eq]; raw=evaluation.residual_by_equation[eq]
        count=raw isa Number ? 1 : length(vec(raw))
        key=haskey(op.metadata,"semantic_relation_id") ? "relation_id" : "state_id"
        id=String(get(op.metadata,"semantic_relation_id",get(op.metadata,"semantic_id",eq)))
        push!(rows,Dict{String,Any}(key=>id,"equation_kind"=>String(get(op.metadata,"semantic_kind",haskey(op.metadata,"semantic_relation_id") ? "relation" : eq)),
            "unit"=>op.outputs["residual"].type.unit,"value"=>collect(row_scales[offset+1:offset+count]),
            "origin"=>(get(op.metadata,"residual_scale",nothing)===nothing ? "initial_residual_fallback" : "declared")))
        offset+=count
    end
    Dict{String,Any}("states"=>states,"rows"=>rows)
end

function _law_state_rates(index::StateIndex, ydot::AbstractVector)
    length(ydot) == index.differential_count ||
        throw(DimensionMismatch("rate vector must have $(index.differential_count) differential entries"))
    all(isfinite, ydot) || throw(ArgumentError("rate vector must be finite"))
    Float64.(ydot)
end

function backward_euler_rate(index::StateIndex, y, yprev, dt)
    rates = zeros(Float64, index.differential_count)
    for block in index.blocks
        block.rate_range === nothing && continue
        rates[block.rate_range] .= (y[block.value_range] .- yprev[block.value_range]) .* (block.rate_conversion/dt)
    end
    rates
end

function _law_in_domain(index::StateIndex, y, lower, upper)
    all(isfinite, y) && all(y .>= lower) && all(y .<= upper) || return false
    for block in index.blocks
        values = view(y, block.value_range)
        block.physical_domain == :positive && any(x -> x <= 0, values) && return false
        block.physical_domain == :nonnegative && any(x -> x < 0, values) && return false
    end
    true
end

# Paired vertices are one geometric displacement, discovered from the actual
# bound mesh and periodic face declarations rather than a candidate identity.
function _law_periodic_state_groups(candidate::Candidate, plan::LawExecutionPlan, y)
    links=Dict{String,Set{Tuple{Int,Int}}}()
    for op in values(candidate.operators)
        pairs=get(op.metadata,"periodic_pairs",Any[])
        isempty(pairs) && continue
        ref=get(plan.incoming,(op.id,"coordinates"),nothing)
        ref===nothing && continue
        ref.port=="value" && haskey(plan.state_blocks_by_id,ref.operator) || continue
        block=plan.state_blocks_by_id[ref.operator]
        block.template isa AbstractMatrix || continue
        x=reshape(view(y,block.value_range),size(block.template))
        for pair in pairs
            a=Int.(pair["face_a"]);b=Int.(pair["face_b"])
            length(a)==length(b) || throw(DimensionMismatch("periodic faces have different vertex counts"))
            shift=vec(sum(x[:,a];dims=2).-sum(x[:,b];dims=2))./length(a)
            available=Set(b)
            for va in a
                matches=[vb for vb in available if norm(x[:,va].-(x[:,vb].+shift)) <=
                    1e-8*max(1.0,norm(x[:,va]))]
                length(matches)==1 || throw(ArgumentError("periodic face vertices do not have a unique geometric pairing"))
                vb=only(matches);delete!(available,vb)
                push!(get!(links,ref.operator,Set{Tuple{Int,Int}}()),minmax(va,vb))
            end
        end
    end
    groups=Vector{Vector{Int}}()
    for (id,edges) in links
        block=plan.state_blocks_by_id[id];dim=size(block.template,1)
        vertices=Dict{Int,Set{Int}}()
        for (a,b) in edges
            merged=union(get(vertices,a,Set([a])),get(vertices,b,Set([b])))
            for v in merged;vertices[v]=merged;end
        end
        unique_groups=unique([sort!(collect(v)) for v in values(vertices)])
        for vertices_group in unique_groups, component in 1:dim
            push!(groups,[first(block.value_range)+(v-1)*dim+component-1 for v in vertices_group])
        end
    end
    groups
end
