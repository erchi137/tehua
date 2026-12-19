function _apply_refinement_scales!(workscale, execution, evaluation, scales)
    offset = 0
    for id in execution.equation_ids
        value = evaluation.residual_by_equation[id]
        count = value isa Number ? 1 : length(value)
        rows = offset+1:offset+count
        offset += count
        target = get(scales,id,nothing)
        target === nothing && continue
        if target isa AbstractVector
            length(target)==count || throw(DimensionMismatch("refinement scales differ for equation $id"))
        elseif !(target isa Real)
            throw(ArgumentError("refinement scale must be a number or vector for equation $id"))
        end
        valid(x) = x isa Real && isfinite(x) && x > 0
        (target isa Real ? valid(target) : all(valid,target)) ||
            throw(ArgumentError("refinement scales must be finite and positive for equation $id"))
        row_scale = view(workscale,rows)
        row_scale .= min.(row_scale,target)
    end
    workscale
end

function _law_domain_difference_probe(evaluate, base, columns, weights, step, permitted)
    magnitude = abs(step)
    preferred = sign(step)
    for _ in 0:24
        for direction in (preferred, -preferred)
            h = direction * magnitude
            trial = copy(base)
            for (column,weight) in zip(columns,weights);trial[column] += h*weight;end
            all(trial[column] == base[column] for column in columns) && continue
            permitted(trial) || continue
            try
                return evaluate(trial), h
            catch err
                err isa DomainError || (err isa SemanticAssemblyError && err.code=="closure_domain_exit") || rethrow()
            end
        end
        magnitude *= 0.5
    end
    throw(ArgumentError("no in-domain finite-difference perturbation for state columns $columns"))
end

"""Common finite-difference Jacobian in dimensionless state coordinates.

The candidate declares the row and column scales. For unconfigured legacy rows,
the initial residual magnitude (with a unit floor) is used. The Jacobian is
numerically differentiated from the same `assemble_residual` call used for
evaluation; no device-specific equation path exists.
"""
function _law_scaled_jacobian(evaluate_z, z, r0; relative_step=2e-6,lower_bounds=nothing,upper_bounds=nothing,
                              directions=nothing, coordinate_floor=1.0, column_rows=nothing, column_evaluators=nothing)
    n = length(z)
    lower=lower_bounds===nothing ? fill(-Inf,n) : Float64.(lower_bounds)
    upper=upper_bounds===nothing ? fill(Inf,n) : Float64.(upper_bounds)
    length(lower)==n && length(upper)==n || throw(DimensionMismatch("Jacobian state bounds differ from state dimension"))
    basis=directions===nothing ? [(indices=[j],weights=[1.0]) for j in 1:n] : directions
    J = zeros(length(r0),length(basis))
    widths=[relative_step*max(coordinate_floor,maximum(i->abs(z[i]),d.indices)) for d in basis]
    function single_probe!(j,evaluate=evaluate_z)
        direction=basis[j]
        indices=direction.indices;weights=direction.weights
        rp, actual_h = _law_domain_difference_probe(evaluate,z,indices,weights,widths[j],
            trial->all(lower[i]<trial[i]<=upper[i] for i in indices))
        J[:,j] .= (rp .- r0) ./ actual_h
    end
    if column_rows===nothing && column_evaluators!==nothing
        workers=min(length(basis),length(column_evaluators))
        failures=Vector{Union{Nothing,Exception}}(nothing,length(basis))
        @sync for worker in 1:workers
            Threads.@spawn for j in worker:workers:length(basis)
                try
                    single_probe!(j,column_evaluators[worker])
                catch err
                    err isa Exception || rethrow()
                    failures[j]=err
                end
            end
        end
        for failure in failures
            failure===nothing || throw(failure)
        end
    elseif column_rows===nothing
        foreach(single_probe!,eachindex(basis))
    else
        # Perturb directions together only when their reachable equation rows
        # are disjoint. A bounded or domain-limited probe uses the usual column solve.
        rows=[reduce(union,(column_rows[i] for i in d.indices);init=BitSet()) for d in basis]
        colors=Vector{Int}[]
        occupied=BitSet[]
        for j in eachindex(basis)
            isempty(rows[j]) && continue
            color=findfirst(r->isdisjoint(r,rows[j]),occupied)
            if color===nothing
                push!(colors,[j]); push!(occupied,copy(rows[j]))
            else
                push!(colors[color],j); union!(occupied[color],rows[j])
            end
        end
        for group in colors
            trial=copy(z)
            for j in group, (i,w) in zip(basis[j].indices,basis[j].weights)
                trial[i]+=widths[j]*w
            end
            combined=length(group)>1 && all(j->all(i->lower[i]<trial[i]<=upper[i],basis[j].indices) &&
                any(i->trial[i]!=z[i],basis[j].indices),group) ? try
                    evaluate_z(trial)
                catch err
                    err isa DomainError || (err isa SemanticAssemblyError && err.code=="closure_domain_exit") || rethrow()
                    nothing
                end : nothing
            if combined===nothing
                foreach(single_probe!,group)
            else
                for j in group, i in rows[j]
                    J[i,j]=(combined[i]-r0[i])/widths[j]
                end
            end
        end
    end
    all(isfinite, J) || throw(ArgumentError("finite-difference Jacobian contains non-finite values"))
    J
end

function _law_jacobian_column_rows(candidate,plan,point)
    columns=[BitSet() for _ in eachindex(point.y)]
    offset=0
    for id in plan.equation_ids
        value=point.residual_by_equation[id]
        count=value isa Number ? 1 : length(value)
        for (state,port) in operator_state_sources(candidate,plan,id)
            port in ("value","rate") || continue
            for col in plan.state_blocks_by_id[state].value_range
                union!(columns[col],offset+1:offset+count)
            end
        end
        offset+=count
    end
    columns
end

function _law_constant_storage_rate_columns(candidate,plan,point,scales)
    columns=zeros(length(point.residual),length(scales))
    offset=0
    for id in plan.equation_ids
        value=point.residual_by_equation[id]
        count=value isa Number ? 1 : length(value)
        sources=filter(ref->last(ref)=="rate",operator_state_sources(candidate,plan,id))
        if !isempty(sources)
            eq=candidate.operators[id]
            get(eq.metadata,"_compiled_semantic_balance",nothing) isa _CompiledSemanticBalance &&
                length(sources)==1 && haskey(eq.inputs,"rate") || return nothing
            ref=plan.incoming[(id,"rate")]
            only(sources)==(ref.operator,"rate") || return nothing
            block=plan.state_blocks_by_id[ref.operator]
            length(block.value_range)==count || return nothing
            input_unit=eq.inputs["rate"].physical.unit
            output_unit=candidate.operators[ref.operator].outputs[ref.port].type.physical.unit
            conversion=unit_conversion_factor(output_unit,input_unit)
            # Semantic lowering emits rate minus the declared store contributions.
            for port in keys(eq.inputs)
                port=="rate" && continue
                upstream=plan.incoming[(id,port)].operator
                any(ref->last(ref)=="rate",operator_state_sources(candidate,plan,upstream)) && return nothing
            end
            for (row,col) in zip(offset+1:offset+count,block.value_range)
                columns[row,col]=scales[col]*block.rate_conversion*conversion
            end
        end
        offset+=count
    end
    columns
end

function _law_difference_directions(n, groups, scales)
    grouped=Set{Int}();directions=NamedTuple[]
    for group in groups
        length(group)>1 || continue
        all(i->1<=i<=n && !(i in grouped),group) || throw(ArgumentError("overlapping periodic state groups"))
        union!(grouped,group)
        reference=minimum(scales[group])
        push!(directions,(indices=group,weights=reference ./ scales[group]))
    end
    for j in 1:n
        j in grouped || push!(directions,(indices=[j],weights=[1.0]))
    end
    sort!(directions;by=d->minimum(d.indices))
end

function _law_newton_direction(evaluate_z, z, residual;
                               plan::Union{Nothing,LawExecutionPlan}=nothing,
                               lower_bounds=nothing,upper_bounds=nothing,
                               fixed_columns::AbstractVector{<:Integer}=Int[],
                               coupled_directions=nothing, linearization=nothing,column_rows=nothing,
                               column_evaluators=nothing,linear_solver::Symbol=:dense_reference,coordinate_floor=1.0)
    basis=coupled_directions===nothing ? [(indices=[j],weights=[1.0]) for j in eachindex(z)] : coupled_directions
    fixed=sort!(unique(Int.(fixed_columns)))
    all(i->1<=i<=length(z),fixed) || throw(ArgumentError("fixed Newton column is out of range"))
    free=[j for (j,d) in enumerate(basis) if isempty(intersect(d.indices,fixed))]
    isempty(free) && throw(ArgumentError("all Newton variables are constrained at active bounds"))
    Jfree=if linearization===nothing
        _law_scaled_jacobian(evaluate_z,z,residual;lower_bounds,upper_bounds,directions=basis[free],column_rows,column_evaluators,coordinate_floor)
    else
        columns=indexin(free,linearization.free)
        all(!isnothing,columns) || throw(ArgumentError("active Newton bounds may only remove columns"))
        linearization.jacobian[:,Int.(columns)]
    end
    plan!==nothing && (plan.stats["max_dense_jacobian_elements"]=
        max(plan.stats["max_dense_jacobian_elements"],length(Jfree)))
    # Equilibrate free-variable columns before the small reference solve.
    # DAE rate columns can otherwise be several orders smaller than
    # algebraic/state columns after the declared equation scaling.
    column_norms=vec(sqrt.(sum(abs2,Jfree;dims=1)))
    column_norms .= [isfinite(x)&&x>sqrt(eps(Float64)) ? x : 1.0
                     for x in column_norms]
    equilibrated=Jfree ./ reshape(column_norms,1,:)
    scaled_direction,linear_method = if size(Jfree,1)!=size(Jfree,2)
        # Consistent DAE initialization may have a rank-deficient rate
        # direction or a deliberately projected state block. Use the
        # minimum-norm correction for this small reference system. Column
        # equilibration makes that norm meaningful across unlike states
        # and rates; the nonlinear merit check still gates acceptance.
        (-(pinv(equilibrated)*residual),"dense equilibrated SVD reference")
    else
        try
            if linear_solver==:sparse_lu
                (-(lu(sparse(equilibrated))\residual),"sparse equilibrated LU")
            else
                (-(equilibrated\residual),"dense equilibrated direct reference")
            end
        catch err
            err isa SingularException || rethrow()
            (-(pinv(equilibrated)*residual),"dense equilibrated SVD reference")
        end
    end
    reduced=zeros(Float64,length(basis));reduced[free].=scaled_direction ./ column_norms
    direction=zeros(Float64,length(z))
    for (j,d) in enumerate(basis), (i,weight) in zip(d.indices,d.weights)
        direction[i]+=weight*reduced[j]
    end
    linear_relative_residual=norm(Jfree*reduced[free]+residual)/
        max(norm(residual),floatmin(Float64))
    return (direction,linear_iterations=1,linear_relative_residual,preconditioner_type=linear_method,
            linearization=(free=free,jacobian=Jfree))
end

"""Solve the linearized full residual while preserving resource tangent constraints."""
function _law_resource_constrained_direction(J,C,r,h,basis,n,fixed; fixed_directions=Dict{Int,Float64}(),on_matrix=nothing)
    excluded=Set(j for (j,d) in enumerate(basis) if !isempty(intersect(d.indices,fixed)))
    union!(excluded,keys(fixed_directions))
    free=[j for j in eachindex(basis) if !(j in excluded)]
    isempty(free) && throw(ArgumentError("resource and active-bound constraints leave no search direction"))
    preset=zeros(size(J,2))
    for (j,value) in fixed_directions; preset[j]=value;end
    adjusted_r=r+J*preset;adjusted_h=h+C*preset
    A=J[:,free];B=C[:,free]
    if size(B,1)==0
        particular=zeros(length(free));null=Matrix{Float64}(I,length(free),length(free))
        scaled_B=B;scaled_h=adjusted_h
    else
        # Resource rows carry unrelated physical units and may differ by many
        # orders of magnitude, especially for a relation with a zero total.
        # Scaling each equation leaves its feasible set unchanged and stops a
        # large row from erasing independent inventory constraints in the SVD.
        rownorms=vec(sqrt.(sum(abs2,B;dims=2)))
        rownorms=[isfinite(x) && x>0 ? x : 1.0 for x in rownorms]
        scaled_B=B./rownorms;scaled_h=adjusted_h./rownorms
        decomposition=svd(scaled_B;full=true,alg=LinearAlgebra.QRIteration())
        cutoff=max(size(scaled_B)...)*eps(Float64)*maximum(decomposition.S;init=0.0)
        rank=count(>(cutoff),decomposition.S);V=Matrix(decomposition.V)
        particular=rank==0 ? zeros(length(free)) :
            -V[:,1:rank]*((decomposition.U[:,1:rank]'*scaled_h)./decomposition.S[1:rank])
        norm(scaled_B*particular+scaled_h,Inf)<=1e-8*max(norm(scaled_h,Inf),1.0) ||
            throw(ArgumentError("linearized actual resource constraints are incompatible"))
        null=V[:,rank+1:end]
    end
    if size(null,2)>0
        reduced=A*null
        norms=vec(sqrt.(sum(abs2,reduced;dims=1)))
        norms=[isfinite(x)&&x>sqrt(eps(Float64)) ? x : 1.0 for x in norms]
        matrix=reduced./reshape(norms,1,:)
        on_matrix===nothing || on_matrix(matrix,adjusted_r+A*particular,norms)
        # The standard divide-and-conquer SVD can fail on a finite,
        # equilibrated matrix with very widely separated singular values.
        # QR-iteration SVD solves the same least-squares problem; retain the
        # same rank cutoff as pinv and propagate any actual decomposition
        # failure instead of accepting an invented direction.
        decomposition=svd(matrix;full=false,alg=LinearAlgebra.QRIteration())
        cutoff=minimum(size(matrix))*eps(Float64)*maximum(decomposition.S;init=0.0)
        rank=count(>(cutoff),decomposition.S)
        rhs=adjusted_r+A*particular
        scaled=rank==0 ? zeros(size(matrix,2)) :
            -decomposition.V[:,1:rank]*((decomposition.U[:,1:rank]'*rhs)./decomposition.S[1:rank])
        correction=scaled./norms
        particular+=null*correction
    end
    if size(scaled_B,1)>0
        resource_error=norm(scaled_B*particular+scaled_h,Inf)
        roundoff_scale=max(norm(scaled_h,Inf),norm(scaled_B,Inf)*norm(particular,Inf),1.0)
        resource_error<=1e-8*roundoff_scale ||
            throw(ArgumentError("computed steady direction does not preserve the linearized resource constraints"))
    end
    reduced_direction=copy(preset);reduced_direction[free].=particular
    direction=zeros(n)
    for (j,d) in enumerate(basis), (i,weight) in zip(d.indices,d.weights)
        direction[i]+=weight*reduced_direction[j]
    end
    (direction=direction,linear_iterations=1,
     linear_relative_residual=norm(J*reduced_direction+r)/max(norm(r),floatmin(Float64)),
     resource_linear_residual=isempty(h) ? 0.0 : norm(C*reduced_direction+h,Inf),reduced_direction=reduced_direction,
     preconditioner_type="resource-tangent SVD with full residual")
end

"""Bound a resource-conserving Newton direction and release unnecessary active bounds.

Bounds apply to the step, not to the state permanently. Coupled coordinates
retain their declared direction weights. Each active bound is solved together
with all resource equations; the next Newton iteration starts with no retained
active bounds, so both inward motion and redistribution remain possible.
"""
function _law_resource_box_direction(J,C,r,h,basis,z,lower_z,upper_z,base_fixed;on_event=nothing,on_matrix=nothing)
    m=length(basis);lo=fill(-Inf,m);hi=fill(Inf,m)
    forced=Set{Int}()
    for (j,d) in enumerate(basis)
        if !isempty(intersect(d.indices,base_fixed));push!(forced,j);continue;end
        for (i,w) in zip(d.indices,d.weights)
            iszero(w) && continue
            a=(lower_z[i]-z[i])/w;b=(upper_z[i]-z[i])/w
            lo[j]=max(lo[j],min(a,b));hi[j]=min(hi[j],max(a,b))
        end
        lo[j]<=hi[j] || throw(ArgumentError("coupled direction has incompatible actual state bounds"))
    end
    active=Dict{Int,Float64}()
    function solve_with(a)
        on_event===nothing || on_event(:solve,copy(a),nothing)
        callback=on_matrix===nothing ? nothing : (M,v,n)->on_matrix(copy(a),M,v,n)
        _law_resource_constrained_direction(J,C,r,h,basis,length(z),base_fixed;fixed_directions=a,on_matrix=callback)
    end
    if size(C,1)==0
        # Bound-constrained least squares needs the KKT test at each active
        # bound. Requiring an entire released unconstrained solution to be
        # feasible is insufficient: another variable may hit its bound
        # first, after which the original bound should still be released.
        # Follow a feasible segment to that first bound and re-solve. This
        # changes the search direction only; it cannot accept a physical step.
        all(j->j in forced || lo[j]<=0<=hi[j],1:m) ||
            throw(ArgumentError("current state is outside the direction bounds"))
        d=zeros(Float64,m);active=Dict{Int,Float64}()
        for j in 1:m
            j in forced && continue
            if lo[j]==0.0;active[j]=lo[j]
            elseif hi[j]==0.0;active[j]=hi[j];end
        end
        norms=[max(norm(view(J,:,j)),floatmin(Float64)) for j in 1:m]
        seen=Dict{Tuple,Float64}()
        for round in 1:(4m+8)
            signature=Tuple((j,active[j]==lo[j] ? :lower : :upper) for j in sort!(collect(keys(active))))
            objective=norm(J*d+r)
            if haskey(seen,signature) && objective>=seen[signature]*(1-1e-12)
                on_event===nothing || on_event(:kkt_fallback,copy(active),(reason="active set repeated without a resolvable decrease",round=round))
                break
            end
            seen[signature]=objective
            free=[j for j in 1:m if !(j in forced) && !haskey(active,j)]
            if !isempty(free)
                trial=solve_with(active);target=trial.reduced_direction
                alpha=1.0;hit=0;hitvalue=0.0
                for j in free
                    delta=target[j]-d[j]
                    if delta<0 && target[j]<lo[j]
                        a=(lo[j]-d[j])/delta
                        if a<alpha;alpha=max(0.0,a);hit=j;hitvalue=lo[j];end
                    elseif delta>0 && target[j]>hi[j]
                        a=(hi[j]-d[j])/delta
                        if a<alpha;alpha=max(0.0,a);hit=j;hitvalue=hi[j];end
                    end
                end
                d .+= alpha.*(target.-d)
                if hit!=0
                    d[hit]=hitvalue;active[hit]=hitvalue
                    on_event===nothing || on_event(:add,copy(active),(index=hit,value=hitvalue,step=alpha))
                    continue
                end
                d=target
            end
            residual=J*d+r;gradient=transpose(J)*residual
            threshold=1e-10*max(norm(residual),norm(r),floatmin(Float64))
            best=0;violation=threshold
            for j in sort!(collect(keys(active)))
                lo[j]==hi[j] && continue
                g=gradient[j]/norms[j]
                kkt=active[j]==lo[j] ? -g : g
                if kkt>violation;violation=kkt;best=j;end
            end
            if best!=0
                delete!(active,best)
                on_event===nothing || on_event(:release,copy(active),(index=best,violation=violation))
                continue
            end
            direction=zeros(Float64,length(z))
            for (j,b) in enumerate(basis), (i,w) in zip(b.indices,b.weights);direction[i]+=w*d[j];end
            return (direction=direction,linear_iterations=round,
                linear_relative_residual=norm(residual)/max(norm(r),floatmin(Float64)),
                resource_linear_residual=0.0,reduced_direction=d,
                preconditioner_type="bounded least-squares active-set SVD",
                active_direction_bounds=sort!(collect(keys(active))))
        end
        # On degenerate/rank-deficient systems retain the existing bounded
        # search direction as a fallback, never as a KKT-optimality claim.
        # The same original nonlinear merit and physical checks still apply.
        on_event===nothing || on_event(:kkt_fallback,copy(active),(reason="active-set work bound or degeneracy",))
        empty!(active)
    end
    current=solve_with(active)
    for round in 1:(4m+8)
        d=current.reduced_direction
        # Pick the first boundary reached by the full unconstrained direction,
        # then resolve all other coordinates and the resource equations.
        violations=Tuple{Float64,Int,Float64}[]
        for j in 1:m
            (j in forced || haskey(active,j)) && continue
            if d[j]<lo[j];push!(violations,(lo[j]/d[j],j,lo[j]))
            elseif d[j]>hi[j];push!(violations,(hi[j]/d[j],j,hi[j]));end
        end
        if !isempty(violations)
            sort!(violations;by=first);_,j,value=first(violations)
            on_event===nothing || on_event(:add,copy(active),(index=j,value=value,step=first(violations)[1]))
            active[j]=value
            current=solve_with(active)
            continue
        end
        # Do not retain a bound merely because an earlier intermediate
        # direction crossed it. A feasible released solve with a smaller
        # physical least-squares residual is accepted.
        released=false;best=current;bestkey=0;bestnorm=norm(J*d+r)
        for j in sort!(collect(keys(active)))
            trialactive=copy(active);delete!(trialactive,j)
            trial=try solve_with(trialactive) catch err; err isa Union{ArgumentError,SingularException,LinearAlgebra.LAPACKException} || rethrow(); continue end
            td=trial.reduced_direction
            # Use exactly the same feasibility test as the addition step.
            # Otherwise a just-outside released direction can immediately be
            # re-added and make the active set cycle indefinitely.
            all(k->lo[k]<=td[k]<=hi[k],1:m) || continue
            ntrial=norm(J*td+r)
            if ntrial < bestnorm*(1-1e-10)
                best=trial;bestkey=j;bestnorm=ntrial;released=true
            end
        end
        if released
            on_event===nothing || on_event(:release,copy(active),(index=bestkey,objective=bestnorm,
                released_value=best.reduced_direction[bestkey],lower=lo[bestkey],upper=hi[bestkey]))
            delete!(active,bestkey);current=best;continue
        end
        return merge(current,(active_direction_bounds=sort!(collect(keys(active))),))
    end
    throw(ArgumentError("resource and state-bound active set did not stabilize"))
end

"""Correct a nonlinear trial using its actual resource equations and state bounds.

This is a search operation only: the original physical residual and production
resource check still determine convergence. A failed correction returns no
trial; it never changes a reference, clamps a state, or invents a resource.
"""
function _law_restore_resource_trial(evaluate_resource_z,ztrial,trial_h,basis,lower_z,upper_z,base_fixed;
                                     target_norm,max_iterations=4)
    z=copy(ztrial);h=copy(trial_h);before=norm(h,Inf)
    for iteration in 1:max_iterations
        norm(h,Inf)<=target_norm && break
        resource_only(q)=begin _,values,_=evaluate_resource_z(q);values end
        C=_law_scaled_jacobian(resource_only,z,h;lower_bounds=lower_z,upper_bounds=upper_z,directions=basis)
        m=length(basis)
        correction=_law_resource_box_direction(Matrix{Float64}(I,m,m),C,zeros(m),h,basis,z,lower_z,upper_z,base_fixed)
        delta=correction.direction;accepted=false
        for backtrack in 0:14
            alpha=ldexp(1.0,-backtrack);next=z.+alpha.*delta
            all(next.>=lower_z) && all(next.<=upper_z) || continue
            values=try resource_only(next) catch err; is_physical_input_error(err) || rethrow();continue end
            all(isfinite,values) || continue
            if norm(values,Inf)<norm(h,Inf)*(1-1e-4*alpha)
                z=next;h=values;accepted=true;break
            end
        end
        accepted || break
    end
    rr,actual_h,ev=evaluate_resource_z(z)
    (z=z,r=rr,h=actual_h,evaluation=ev,resource_before=before,resource_after=norm(actual_h,Inf))
end

function _law_rate_scales(index::StateIndex,candidate::Candidate)
    scales=ones(Float64,index.differential_count)
    for block in index.blocks
        block.rate_range===nothing && continue
        raw=get(candidate.operators[block.operator_id].metadata,"rate_reference_scale",nothing)
        configured=_law_component_values(raw,length(block.rate_range),1.0,
            "state $(block.operator_id) rate reference")
        scales[block.rate_range] .= raw===nothing ? block.reference_scale .* block.rate_conversion : configured
    end
    all(x->isfinite(x)&&x>0,scales) || throw(ArgumentError(
        "initialization rate scales must be finite and positive"))
    scales
end
