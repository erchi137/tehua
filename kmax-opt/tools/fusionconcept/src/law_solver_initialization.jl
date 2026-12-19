function _law_continuity_geometry_moves(candidate::Candidate,plan::LawExecutionPlan,
                                         equation_id::String)
    equation=candidate.operators[equation_id]
    node=equation.ast[equation.root]
    _law_is_current_continuity(equation) || return false
    if node.op==:em_current_continuity
        length(node.args)>=4 || throw(ArgumentError("current-continuity AST does not expose its geometry inputs"))
        geometry_ports=map(node.args[3:4]) do argument
            startswith(argument,"\$") || return nothing
            argument[2:end]
        end
        any(isnothing,geometry_ports) && return true
    else
        geometry_ports=["coordinates","connectivity"]
    end
    # Inspect the geometry source itself as well as its upstream dependencies.
    # A direct state or time source is dynamic; looking only at nested state
    # dependencies misses both. Algebraic geometry has no declared rate here,
    # so its tangent is not guessed.
    function dynamic_source(ref::PortRef,visited::Set{Tuple{String,String}})
        key=(ref.operator,ref.port)
        key in visited && return false
        push!(visited,key)
        op=candidate.operators[ref.operator]
        op.kind==:time && return true
        if op.kind==:state
            block=plan.state_blocks_by_id[ref.operator]
            block.role==:differential && ref.port=="value" || throw(ArgumentError(
                "dynamic continuity geometry $(ref.operator).$(ref.port) needs a declared differential value and rate"))
            return true
        end
        op.kind==:input_data && return false
        dynamic=false
        for port in keys(op.inputs)
            upstream=plan.incoming[(ref.operator,port)]
            dynamic=dynamic_source(upstream,visited) || dynamic
        end
        dynamic
    end
    moves=false
    for port in geometry_ports
        reference=plan.incoming[(equation_id,port)]
        moves=dynamic_source(reference,Set{Tuple{String,String}}()) || moves
    end
    moves
end

"""Classify how a current-continuity constraint enters initialization.

An independent differential current has fixed divergence at the initial
instant and requires a tangent equation. A derived current depending on an
algebraic state (for example Ohm's law depending on electric potential) must
instead retain the original continuity residual while that state is solved.
"""
function _law_initial_continuity_mode(candidate::Candidate,plan::LawExecutionPlan,id::String)
    ref=plan.incoming[(id,"current")]
    op=candidate.operators[ref.operator]
    if op.kind==:state
        block=plan.state_blocks_by_id[ref.operator]
        block.role==:differential && ref.port=="value" && return :fixed_differential_current
    elseif op.kind in (:ast,:equation)
        sources=operator_state_sources(candidate,plan,ref.operator)
        any(plan.state_blocks_by_id[state_id].role==:algebraic for (state_id,_) in sources) &&
            return :algebraic_current
    end
    throw(ArgumentError("current-continuity $id has an unsupported initial current binding; cannot assume it is fixed"))
end

function initialization_constraint_ids(candidate::Candidate,plan::LawExecutionPlan)
    ids=String[]
    inferred=Set(binding.equation_id for binding in
        _law_construction_initial_value_bindings(candidate,plan) if binding.block.role==:differential)
    for id in plan.equation_ids
        op=candidate.operators[id]
        (get(op.metadata,"consistent_initialization_constraint","")=="differentiate" || id in inferred) || continue
        dependencies=_law_constraint_state_sources(candidate,plan,id)
        isempty(dependencies) && throw(ArgumentError(
            "differentiated initialization constraint $id has no state-value dependency"))
        for (state_id,port) in dependencies
            block=plan.state_blocks_by_id[state_id]
            block.role==:differential && port=="value" || throw(ArgumentError(
                "differentiated initialization constraint $id must depend only on differential state values; found $state_id.$port ($(block.role))"))
        end
        push!(ids,id)
    end
    ids
end

function _law_constraint_rate_scales(candidate::Candidate,plan::LawExecutionPlan,
        constraint_ids::Vector{String},y,ydot,time,initial::Evaluation,value_scales)
    index=plan.state_index
    lower,upper,_=_law_bounds(index)
    rate_scales=_law_rate_scales(index,candidate)
    periodic_groups=_law_periodic_state_groups(candidate,plan,y)
    periodic_by_index=Dict(i=>group for group in periodic_groups for i in group)
    result=Dict{String,Vector{Float64}}()
    for id in constraint_ids
        dependencies=_law_constraint_state_sources(candidate,plan,id)
        base=initial.residual_by_equation[id]
        base_values=base isa Number ? [Float64(base)] : Float64.(vec(base))
        scale=zeros(Float64,length(base_values))
        visited=Set{Int}()
        for (state_id,_) in dependencies
            block=plan.state_blocks_by_id[state_id]
            block.role==:differential || continue
            for offset in eachindex(block.value_range)
                yi=block.value_range[offset]
                yi in visited && continue
                group=get(periodic_by_index,yi,[yi]);union!(visited,group)
                rates=[first(block.rate_range)+j-first(block.value_range) for j in group]
                h=2e-6*max(value_scales[yi],abs(y[yi]),floatmin(Float64))
                shifted,h=_law_domain_difference_probe(
                    trial->assemble_residual(candidate,ydot,trial,time;plan),y,group,ones(length(group)),h,
                    trial->_law_in_domain(index,trial,lower,upper))
                moved=shifted.residual_by_equation[id]
                moved_values=moved isa Number ? [Float64(moved)] : Float64.(vec(moved))
                scale .+= abs.((moved_values.-base_values)./h).*maximum(rate_scales[rates])
            end
        end
        raw=get(candidate.operators[id].metadata,"consistent_initialization_rate_scale",nothing)
        raw===nothing || (scale=_law_component_values(raw,length(base_values),1.0,
            "constraint $id initialization rate"))
        op=candidate.operators[id]
        if _law_is_current_continuity(op) &&
                _law_initial_continuity_mode(candidate,plan,id)==:fixed_differential_current
            gauge=Int(get(op.metadata,"gauge_cell",1))
            for i in eachindex(scale)
                i==gauge && continue
                isfinite(scale[i]) && scale[i]>0 || throw(ArgumentError(
                    "current-continuity tangent row $i has no positive reference rate scale"))
            end
        else
            all(x->isfinite(x)&&x>0,scale) || throw(ArgumentError(
                "differentiated initialization constraint $id has no positive reference rate scale"))
        end
        result[id]=scale
    end
    result
end

function _law_constraint_time_derivatives(candidate::Candidate,plan::LawExecutionPlan,
        constraint_ids::Vector{String},constraint_scales::Dict{String,Vector{Float64}},
        base::Evaluation,y,rates,time,value_scales;skip_rows=Dict{String,Vector{Int}}())
    isempty(constraint_ids) && return Float64[]
    index=plan.state_index
    lower,upper,_=_law_bounds(index)
    tangent=zeros(Float64,index.unknown_count)
    # Only state values on the actual constraint dependency graph contribute
    # to its total derivative. Perturbing unrelated inventories can make a
    # valid directional derivative impossible at an unrelated active bound.
    dependencies=Set(state_id for id in constraint_ids for (state_id,port) in
        _law_constraint_state_sources(candidate,plan,id) if port=="value")
    for block in index.blocks
        block.rate_range===nothing && continue
        block.operator_id in dependencies || continue
        tangent[block.value_range] .= rates[block.rate_range] ./ block.rate_conversion
    end
    scaled_rate=maximum(abs.(tangent./value_scales);init=0.0)
    h=max(1e-12,1e-6/max(scaled_rate,1.0))
    direction=1.0
    shifted=nothing;last_error=nothing
    for _ in 1:24
        ytrial=y.+direction.*h.*tangent
        if _law_in_domain(index,ytrial,lower,upper)
            shifted=try assemble_residual(candidate,rates,ytrial,time+direction*h;plan) catch err
                last_error=err; nothing
            end
            shifted===nothing || break
        end
        direction=-direction
        h*=0.5
    end
    shifted===nothing && throw(ArgumentError(
        "could not take a domain-valid tangent step for differentiated initialization constraints "*
        "$(constraint_ids); actual state dependencies $(sort!(collect(dependencies)))"*
        (last_error===nothing ? "; state bounds prevented both directions" : "; last error: $(sprint(showerror,last_error))")))
    derivatives=Float64[]
    for id in constraint_ids
        before=base.residual_by_equation[id]
        after=shifted.residual_by_equation[id]
        before_values=before isa Number ? [Float64(before)] : Float64.(vec(before))
        after_values=after isa Number ? [Float64(after)] : Float64.(vec(after))
        skipped=get(skip_rows,id,Int[])
        for i in eachindex(before_values)
            if i in skipped
                push!(derivatives,0.0)
            else
                scale=constraint_scales[id][i]
                isfinite(scale)&&scale>0 || throw(ArgumentError(
                    "differentiated constraint $id row $i has no positive reference rate scale"))
                push!(derivatives,(after_values[i]-before_values[i])/(direction*h*scale))
            end
        end
    end
    derivatives
end

function initialization_inconsistent_rows(candidate,plan,initial,row_scales,
        differentiated_ids,tolerance;fixed_value_constraint_ids=String[])
    bad=NamedTuple[]
    fixed_values=Set(fixed_value_constraint_ids)
    offset=0
    for id in plan.equation_ids
        op=candidate.operators[id]
        values=initial.residual_by_equation[id]
        count=values isa Number ? 1 : length(vec(values))
        rows=offset .+ (1:count)
        offset+=count
        vals=values isa Number ? [Float64(values)] : Float64.(vec(values))
        if _law_is_current_continuity(op) &&
                _law_initial_continuity_mode(candidate,plan,id)==:fixed_differential_current
            gauge=Int(get(op.metadata,"gauge_cell",1))
            for i in eachindex(vals)
                i==gauge && continue
                scaled=vals[i]/row_scales[rows[i]]
                abs(scaled)<=tolerance || push!(bad,(equation=id,row=i,
                    residual=vals[i],scaled_residual=scaled,role="fixed_current_continuity"))
            end
        end
        if (id in differentiated_ids || id in fixed_values) &&
                !_law_is_current_continuity(op)
            for i in eachindex(vals)
                scaled=vals[i]/row_scales[rows[i]]
                abs(scaled)<=tolerance || push!(bad,(equation=id,row=i,
                    residual=vals[i],scaled_residual=scaled,
                    role=(id in differentiated_ids ?
                        "fixed_differential_constraint_value" : "fixed_derived_value_relation")))
            end
        end
    end
    bad
end

function _law_initialization_residual(candidate,plan,evaluation,y,rates,row_scales,
        differentiated_ids,constraint_scales,time,value_scales;
        fixed_continuity_matrices=Dict{String,Matrix{Float64}}())
    result=evaluation.residual ./ row_scales
    offset=0
    for id in plan.equation_ids
        op=candidate.operators[id]
        value=evaluation.residual_by_equation[id]
        count=value isa Number ? 1 : length(vec(value))
        rows=offset .+ (1:count)
        offset+=count
        if id in differentiated_ids && !_law_is_current_continuity(op)
            result[rows].=_law_constraint_time_derivatives(candidate,plan,[id],
                constraint_scales,evaluation,y,rates,time,value_scales)
        elseif _law_is_current_continuity(op) &&
                _law_initial_continuity_mode(candidate,plan,id)==:fixed_differential_current
            if _law_continuity_geometry_moves(candidate,plan,id)
                tangent=_law_constraint_time_derivatives(candidate,plan,[id],
                    constraint_scales,evaluation,y,rates,time,value_scales;
                    skip_rows=Dict(id=>[Int(get(op.metadata,"gauge_cell",1))]))
                for i in 1:count
                    i==Int(get(op.metadata,"gauge_cell",1)) && continue
                    result[rows[i]]=tangent[i]
                end
            else
                binding=_law_current_continuity_binding(candidate,plan,id)
                C=get(fixed_continuity_matrices,id,nothing)
                C===nothing && (C=_law_current_continuity_matrix(binding))
                block=binding.block
                rateunit=candidate.operators[block.operator_id].outputs["rate"].type.physical.unit
                tangent=C*(rates[block.rate_range] .* unit_conversion_factor(rateunit,parse_si_unit("A/(m^2 s)")))
                scale=constraint_scales[id]
                for i in 1:count
                    i==Int(get(op.metadata,"gauge_cell",1)) && continue
                    result[rows[i]]=tangent[i]/scale[i]
                end
            end
        end
    end
    result
end

"""Find consistent initial rates and algebraic values while holding differential inventories fixed."""
function consistent_initialize(candidate::Candidate,plan::LawExecutionPlan;
        y0=initial_state(candidate),ydot0=initial_rate(candidate),time::Real=0.0,
        tolerance::Real=1e-3,max_iterations::Integer=20,
        linear_solver::Symbol=:dense_reference,max_backtracks::Integer=18,
        fixed_value_constraint_ids::Vector{String}=String[])
    linear_solver==:dense_reference || throw(ArgumentError("linear solver must be dense_reference"))
    index=plan.state_index
    y_fixed=Float64.(y0); rates0=Float64.(ydot0)
    length(y_fixed)==index.unknown_count || throw(DimensionMismatch("initial state length differs from plan"))
    length(rates0)==index.differential_count || throw(DimensionMismatch("initial rate length differs from plan"))
    lower,upper,value_scales=_law_bounds(index)
    _law_in_domain(index,y_fixed,lower,upper) || throw(ArgumentError(
        "declared differential initial state violates its domain or bounds"))
    algebraic_indices=reduce(vcat,[collect(block.value_range) for block in index.blocks
                                   if block.role==:algebraic];init=Int[])
    projected_blocks=StateBlock[]
    for block in index.blocks
        block.role==:differential || continue
        policy=get(candidate.operators[block.operator_id].metadata,
            "consistent_initialization_value_policy","fixed")
        policy=="fixed" || throw(ArgumentError(
            "state $(block.operator_id) has unsupported consistent_initialization_value_policy '$policy'"))
    end
    projected_indices=Int[]
    rate_scales=_law_rate_scales(index,candidate)
    initial_y=copy(y_fixed); initial_rates=copy(rates0)
    initial=assemble_residual(candidate,initial_rates,initial_y,time;plan)
    row_scales=residual_row_scales(candidate,initial;plan)
    constraint_ids=initialization_constraint_ids(candidate,plan)
    inconsistent_rows=initialization_inconsistent_rows(candidate,plan,initial,
        row_scales,constraint_ids,tolerance;fixed_value_constraint_ids)
    if !isempty(inconsistent_rows)
        return (status=:inconsistent_initial_state,y=initial_y,rates=initial_rates,
            evaluation=initial,iterations=0,
            residual_norm=norm(initial.residual./row_scales,Inf),
            trace=NamedTuple[(event=:inconsistent_initial_state,rows=inconsistent_rows)],
            failure="fixed differential initial values violate constraints that initialization unknowns cannot change",
            differentiated_constraint_ids=constraint_ids,constraint_rate_scales=Dict{String,Vector{Float64}}(),
            projected_differential_state_ids=String[],projected_state_value_change_scaled_l2=0.0,
            fixed_differential_state_ids=[b.operator_id for b in index.blocks if b.role==:differential],
            solved_algebraic_state_ids=[b.operator_id for b in index.blocks if b.role==:algebraic],
            inconsistent_initial_rows=["$(r.equation)[$(r.row)]" for r in inconsistent_rows],
            inconsistent_initial_residuals=[r.residual for r in inconsistent_rows],
            inconsistent_initial_scaled_residuals=[r.scaled_residual for r in inconsistent_rows])
    end
    continuity_ids=[id for id in plan.equation_ids
        if _law_is_current_continuity(candidate.operators[id]) &&
           _law_initial_continuity_mode(candidate,plan,id)==:fixed_differential_current]
    tangent_constraint_ids=sort!(unique!(vcat(constraint_ids,continuity_ids)))
    constraint_scales=_law_constraint_rate_scales(candidate,plan,tangent_constraint_ids,
        initial_y,initial_rates,time,initial,value_scales)
    # For directly bound immutable geometry data, C is identical at every
    # Newton probe. Construct it once; moving/dynamic geometry uses the
    # existing state-dependent path rather than this fixed-geometry cache.
    fixed_continuity_matrices=Dict{String,Matrix{Float64}}()
    for id in continuity_ids
        _law_continuity_geometry_moves(candidate,plan,id) && continue
        refs=[plan.incoming[(id,port)] for port in ("coordinates","connectivity")]
        all(ref->candidate.operators[ref.operator].kind==:input_data,refs) || continue
        fixed_continuity_matrices[id]=_law_current_continuity_matrix(
            _law_current_continuity_binding(candidate,plan,id))
    end
    z=vcat(rates0./rate_scales,
           y_fixed[algebraic_indices]./value_scales[algebraic_indices])
    value_groups=_law_periodic_state_groups(candidate,plan,initial_y)
    rate_groups=Vector{Vector{Int}}()
    for group in value_groups
        block=only(filter(b->first(group) in b.value_range,index.blocks))
        block.rate_range===nothing && continue
        push!(rate_groups,[first(block.rate_range)+i-first(block.value_range) for i in group])
    end
    init_directions=_law_difference_directions(length(z),rate_groups,
        vcat(rate_scales,value_scales[algebraic_indices]))
    function unpack(zz)
        rates=zz[1:index.differential_count].*rate_scales
        y=copy(y_fixed)
        isempty(algebraic_indices) ||
            (y[algebraic_indices].=zz[index.differential_count+1:end].*value_scales[algebraic_indices])
        rates,y
    end
    function evaluate_z(zz)
        rates,y=unpack(zz)
        _law_in_domain(index,y,lower,upper) || throw(ArgumentError(
            "initialization trial violates a declared state domain or bound"))
        ev=assemble_residual(candidate,rates,y,time;plan)
        _law_initialization_residual(candidate,plan,ev,y,rates,row_scales,
            constraint_ids,constraint_scales,time,value_scales;fixed_continuity_matrices)
    end
    residual=evaluate_z(z)
    residual_norm=norm(residual,Inf)
    # Dense-reference/SVD steps solve a scaled least-squares linearization,
    # including for rank-deficient and rectangular DAE consistency systems.
    # Use the matching L2 merit for globalization; the infinity norm remains
    # the convergence gate so every scaled equation must still meet tolerance.
    merit=0.5*dot(residual,residual)
    trace=NamedTuple[(event=:initial,residual_norm=residual_norm,
                      residual_l2=sqrt(2merit),time=Float64(time))]
    for iteration in 0:max_iterations
        if residual_norm<=tolerance
            rates,y=unpack(z)
            ev=assemble_residual(candidate,rates,y,time;plan)
            return (status=:converged,y=y,rates=rates,evaluation=ev,iterations=iteration,
                    residual_norm=residual_norm,trace=trace,failure=nothing,
                    differentiated_constraint_ids=constraint_ids,
                    constraint_rate_scales=constraint_scales,
                    projected_differential_state_ids=[b.operator_id for b in projected_blocks],
                    projected_state_value_change_scaled_l2=norm(
                        (y[projected_indices].-y_fixed[projected_indices])./
                            value_scales[projected_indices]),
                    fixed_differential_state_ids=[b.operator_id for b in index.blocks
                        if b.role==:differential],
                    solved_algebraic_state_ids=[b.operator_id for b in index.blocks if b.role==:algebraic],
                    inconsistent_initial_rows=String[],inconsistent_initial_residuals=Float64[],
                    inconsistent_initial_scaled_residuals=Float64[])
        end
        iteration==max_iterations && begin
            current_rates,current_y=unpack(z)
            current_evaluation=assemble_residual(candidate,current_rates,current_y,time;plan)
            return (status=:iteration_limit,y=current_y,
            rates=current_rates,evaluation=current_evaluation,iterations=iteration,residual_norm=residual_norm,trace=trace,
            failure="consistent initialization did not meet tolerance",
            differentiated_constraint_ids=constraint_ids,constraint_rate_scales=constraint_scales,
            projected_differential_state_ids=[b.operator_id for b in projected_blocks],
            projected_state_value_change_scaled_l2=norm(
                (current_y[projected_indices].-y_fixed[projected_indices])./
                    value_scales[projected_indices]),
            fixed_differential_state_ids=[b.operator_id for b in index.blocks
                if b.role==:differential],
            solved_algebraic_state_ids=[b.operator_id for b in index.blocks if b.role==:algebraic],
            inconsistent_initial_rows=String[],inconsistent_initial_residuals=Float64[],
            inconsistent_initial_scaled_residuals=Float64[])
        end
        z_lower=vcat(fill(-Inf,index.differential_count),
            lower[algebraic_indices]./value_scales[algebraic_indices],
            lower[projected_indices]./value_scales[projected_indices])
        z_upper=vcat(fill(Inf,index.differential_count),
            upper[algebraic_indices]./value_scales[algebraic_indices],
            upper[projected_indices]./value_scales[projected_indices])
        direction=try _law_newton_direction(evaluate_z,z,residual;
            plan,lower_bounds=z_lower,upper_bounds=z_upper,coupled_directions=init_directions)
        catch err
            current_rates,current_y=unpack(z)
            current_evaluation=assemble_residual(candidate,current_rates,current_y,time;plan)
            return (status=:linear_solve_failed,y=current_y,rates=current_rates,evaluation=current_evaluation,
                iterations=iteration,residual_norm=residual_norm,trace=trace,failure=sprint(showerror,err),
                differentiated_constraint_ids=constraint_ids,constraint_rate_scales=constraint_scales,
                projected_differential_state_ids=[b.operator_id for b in projected_blocks],
                projected_state_value_change_scaled_l2=norm(
                    (current_y[projected_indices].-y_fixed[projected_indices])./
                        value_scales[projected_indices]),
                fixed_differential_state_ids=[b.operator_id for b in index.blocks
                    if b.role==:differential],
                solved_algebraic_state_ids=[b.operator_id for b in index.blocks if b.role==:algebraic],
                inconsistent_initial_rows=String[],inconsistent_initial_residuals=Float64[],
                inconsistent_initial_scaled_residuals=Float64[])
        end
        push!(trace,(event=:linear_solve,iteration=iteration+1,
            iterations=direction.linear_iterations,
            relative_residual=direction.linear_relative_residual,
            preconditioner=direction.preconditioner_type))
        accepted=false; alpha=1.0
        for _ in 0:max_backtracks
            ztrial=z.+alpha.*direction.direction
            trial=try evaluate_z(ztrial) catch err; is_physical_input_error(err) || rethrow(); nothing end
            if trial!==nothing && all(isfinite,trial)
                nr=norm(trial,Inf)
                trial_merit=0.5*dot(trial,trial)
                if trial_merit<merit*(1-1e-4*alpha)||nr<=tolerance
                    z,residual,residual_norm,merit=ztrial,trial,nr,trial_merit
                    push!(trace,(event=:accepted,iteration=iteration+1,alpha=alpha,
                                 residual_norm=nr,residual_l2=sqrt(2merit)))
                    accepted=true;break
                end
            end
            alpha*=0.5
        end
        accepted || begin
            current_rates,current_y=unpack(z)
            current_evaluation=assemble_residual(candidate,current_rates,current_y,time;plan)
            return (status=:line_search_failed,y=current_y,rates=current_rates,
            evaluation=current_evaluation,iterations=iteration+1,residual_norm=residual_norm,trace=trace,
            failure="consistent initialization line search failed",
            differentiated_constraint_ids=constraint_ids,constraint_rate_scales=constraint_scales,
            projected_differential_state_ids=[b.operator_id for b in projected_blocks],
            projected_state_value_change_scaled_l2=norm(
                (current_y[projected_indices].-y_fixed[projected_indices])./
                    value_scales[projected_indices]),
            fixed_differential_state_ids=[b.operator_id for b in index.blocks
                if b.role==:differential],
            solved_algebraic_state_ids=[b.operator_id for b in index.blocks if b.role==:algebraic],
            inconsistent_initial_rows=String[],inconsistent_initial_residuals=Float64[],
            inconsistent_initial_scaled_residuals=Float64[])
        end
    end
    error("unreachable")
end
