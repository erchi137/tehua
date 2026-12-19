# Columns are reachable perturbations expressed in common sqrt(J)
# coordinates. Whiten the input, never the output. This is a restricted
# gain and does not replace the full DAE stability decision.
function law_projected_gain(initial,terminal)
    size(initial)==size(terminal) && all(isfinite,initial) && all(isfinite,terminal) ||
        throw(ArgumentError("nonconforming response coordinates"))
    base=svd(initial;full=false)
    minimum(base.S)>maximum(base.S)*max(size(initial)...)*eps() ||
        throw(ArgumentError("dependent physical perturbations"))
    lift=base.V*Diagonal(inv.(base.S))
    response=svd(terminal*lift;full=false)
    direction=lift*response.V[:,1]
    (;direction,gain=first(response.S),initial=initial*direction,final=terminal*direction)
end

# Only the range of the incoming product can seed the next step.
function _law_reachable_gain(stepmap,P)
    f=svd(P;full=false)
    r=count(>(min(size(P)...)*eps(Float64)*first(f.S)),f.S)
    (r==0 ? 0.0 : opnorm(stepmap*view(f.U,:,1:r),2)),r
end

# Map independent differential coordinates back to physical units before
# comparing with box limits. Neither endpoint proves path feasibility.
function _law_window_direction(index,states,times,scales,positions,lift,basis,P,f,one_sided)
    sigma=first(f.S)
    v=copy(f.Vt[1,:])
    start=lift*(basis*v)
    finish=lift*(P*v)
    refs=scales[positions]
    pivot=argmax(abs.(start./refs))
    if start[pivot]<0
        v .*= -1
        start .*= -1
        finish .*= -1
    end
    residual=norm(P'*(P*v)-sigma^2*v)
    n0,n1=norm(start./refs),norm(finish./refs)
    tol=256eps(Float64)*maximum(size(P))
    abs(n0-1)<=tol && abs(n1-sigma)<=tol*max(1,sigma) &&
        residual<=tol*max(1,sigma^2) || throw(ArgumentError("inconsistent dominant tangent reconstruction"))
    lower,upper,_=_law_bounds(index)
    function endpoint(state,delta)
        rows=Dict{String,Any}[]
        for block in index.blocks
            block.rate_range===nothing && continue
            for (j,(i,r)) in enumerate(zip(block.value_range,block.rate_range))
                y=Float64(state[i])
                limit(d)=d>0 ? (upper[i]-y)/d : d<0 ? (lower[i]-y)/d : Inf
                row=Dict{String,Any}("operator"=>block.operator_id,"component"=>j,"state_index"=>i,
                    "rate_index"=>r,"unit"=>block.unit,"base_value"=>y,"reference_scale"=>scales[i],
                    "normalized_direction"=>delta[r]/scales[i],"physical_displacement"=>delta[r])
                for (name,d) in (("positive",delta[r]),("negative",-delta[r]))
                    cap=limit(d)
                    isfinite(cap) && (row[name*"_amplitude_limit"]=cap)
                end
                push!(rows,row)
            end
        end
        rows
    end
    gap=length(f.S)>1 ? sigma-f.S[2] : sigma
    Dict{String,Any}("initial"=>endpoint(first(states),start),"final"=>endpoint(last(states),finish),
        "time_start_s"=>first(times),"time_end_s"=>last(times),"step_durations_s"=>diff(Float64.(times)),
        "initial_norm"=>n0,"final_norm"=>n1,"amplification"=>sigma,"normal_equation_residual"=>residual,
        "gap_to_next_or_zero"=>gap,"numerically_isolated"=>gap>tol*sigma,
        "one_sided_state_jacobian_columns"=>one_sided,
        "orientation"=>"first largest absolute normalized initial component positive",
        "scope"=>"differential reference-scale L2, unit input, unrenormalized output; endpoint box limits only, missing limit unbounded; no axial harmonic mapping or path feasibility established")
end

function _law_cs_project_cone(v::Vector{Float64},H::Matrix{Float64};max_cycles::Int=250,tolerance::Float64=1e-12)
    size(H,2)==length(v) || throw(DimensionMismatch("cone dimension differs"))
    isempty(H) && return (value=copy(v),feasible=true,cycles=0,violation=0.0,dual_upper=norm(v))
    x=copy(v);correction=zeros(Float64,length(v),size(H,1));cycles=0
    function finish(feasible,cycle,violation)
        # Each negative halfspace normal is in the polar cone. Its explicit
        # nonnegative coefficients give an upper bound even if projection has
        # not converged: v·z <= ||v-polar|| for every feasible unit z.
        lambda=[max(0.0,-dot(view(correction,:,i),view(H,i,:))) for i in axes(H,1)]
        polar=-(transpose(H)*lambda)
        (value=x,feasible=feasible,cycles=cycle,violation=violation,dual_upper=norm(v-polar))
    end
    for cycle in 1:max_cycles
        previous=copy(x);cycles=cycle
        for row in axes(H,1)
            a=view(H,row,:);y=x.+view(correction,:,row);dotvalue=dot(a,y)
            newx=dotvalue<0 ? y.-dotvalue.*a : y
            correction[:,row].=y.-newx;x=newx
        end
        violation=max(0.0,-minimum(H*x))
        if violation<=tolerance && norm(x-previous)<=tolerance*max(norm(x),1.0)
            return finish(true,cycles,violation)
        end
    end
    violation=max(0.0,-minimum(H*x))
    finish(violation<=tolerance,cycles,violation)
end

"""Find and verify one admissible tangent direction; not a global cone optimum."""
function _law_cs_feasible_cone_witness(residual,index,states,times,scales,T,dcols,basis,tangents,rate_jacobians,step_rows,P;
                                       retain_directions::Bool=false,branch_signature=nothing)
    n=index.unknown_count;positions,_=_law_cs_positions(index);factors=_law_cs_rate_factors(index);lower,upper,_=_law_bounds(index)
    r=size(basis,2);maps=Matrix{Float64}[T[:,dcols]*basis];previous=basis
    for tangent in tangents
        push!(maps,T*tangent*previous);previous=tangent[dcols,:]*previous
    end
    # Initial algebraic directions were eliminated, not reconstructed. Do not
    # call a witness feasible if an initial algebraic bound is active.
    for block in index.blocks
        block.role==:algebraic || continue
        for i in block.value_range
            y=Float64(states[1][i])
            ((isfinite(lower[i]) && y==lower[i]) || (isfinite(upper[i]) && y==upper[i])) &&
                return Dict{String,Any}("status"=>"incomplete","reason"=>"initial algebraic state has an active bound")
        end
    end
    rows=Vector{Vector{Float64}}()
    for k in eachindex(states), block in index.blocks, i in block.value_range
        k==1 && block.role==:algebraic && continue
        y=Float64(states[k][i]);row=vec(maps[k][i,:])./scales[i]
        magnitude=norm(row)
        magnitude>128eps(Float64) || continue
        if isfinite(lower[i]) && y==lower[i]
            push!(rows,row./magnitude)
        elseif isfinite(upper[i]) && y==upper[i]
            push!(rows,-row./magnitude)
        end
    end
    H=isempty(rows) ? zeros(Float64,0,r) : reduce(vcat,(permutedims(x) for x in rows))
    singular=svd(P);principal=singular.V[:,1]
    plus=_law_cs_project_cone(Float64.(principal),H)
    minus=_law_cs_project_cone(Float64.(-principal),H)
    alignment_upper=min(1.0,max(plus.dual_upper,minus.dual_upper)+128eps(Float64)*max(r,1))
    sigma1=first(singular.S);sigma2=length(singular.S)>1 ? singular.S[2] : 0.0
    branch_upper=sqrt(max(0.0,sigma2^2+(sigma1^2-sigma2^2)*alignment_upper^2))
    norms=[norm(view(P,:,i)) for i in 1:r];top=sortperm(norms;rev=true)[1:min(3,r)]
    seeds=Vector{Vector{Float64}}([principal,-principal,ones(r),-ones(r)])
    for j in top
        e=zeros(r);e[j]=1.0;push!(seeds,e);push!(seeds,-e)
    end
    scale=max(norm(P),1e-300);Q=transpose(P/scale)*(P/scale)
    best=nothing;best_gain=-Inf;projection_cycles=0
    for seed in seeds
        projected=_law_cs_project_cone(Float64.(seed),H);projection_cycles+=projected.cycles
        projected.feasible && norm(projected.value)>1e-14 || continue
        x=projected.value/norm(projected.value)
        for _ in 1:25
            projected=_law_cs_project_cone(Q*x,H);projection_cycles+=projected.cycles
            projected.feasible && norm(projected.value)>1e-14 || break
            next=projected.value/norm(projected.value)
            norm(next-x)<=1e-9 && (x=next;break)
            x=next
        end
        violation=isempty(H) ? 0.0 : max(0.0,-minimum(H*x))
        gain=norm(P*x)
        if violation<=1e-10 && isfinite(gain) && gain>best_gain
            best=copy(x);best_gain=gain
        end
    end
    best===nothing && return Dict{String,Any}("status"=>"incomplete","reason"=>"no numerically feasible cone direction found",
        "active_bound_halfspaces"=>size(H,1),"projection_cycles"=>projection_cycles)
    deviations=[map*best for map in maps]
    # A projection residue at a mathematically active bound can be a few ulps.
    # Remove only such tiny outward components; all original residuals are then
    # checked again using the adjusted actual perturbation, so this cannot mask
    # a physical source or make an inconsistent tangent pass.
    adjusted=0.0
    for k in eachindex(states), block in index.blocks, i in block.value_range
        k==1 && block.role==:algebraic && continue
        y=Float64(states[k][i]);d=deviations[k][i];normalized=abs(d/scales[i])
        outward=(isfinite(lower[i]) && y==lower[i] && d<0) || (isfinite(upper[i]) && y==upper[i] && d>0)
        if outward
            normalized<=1e-10*max(norm(deviations[k]./scales,Inf),1.0) ||
                return Dict{String,Any}("status"=>"incomplete","reason"=>"projected direction remains outside an actual state bound")
            deviations[k][i]=0.0;adjusted=max(adjusted,normalized)
        end
    end
    checks=Dict{String,Any}[];xprev=basis*best
    for k in 1:length(tangents)
        y0=Float64.(states[k]);y1=Float64.(states[k+1]);dt=Float64(times[k+1]-times[k])
        rate=(y1[positions]-y0[positions]).*factors/dt
        dy=deviations[k+1];dr=(dy[positions]-deviations[k][positions]).*factors/dt
        direction_scale=max(norm(dy./scales,Inf),1.0)
        epsstep=2e-7/direction_scale
        domain_limit=Inf
        for i in 1:n
            if dy[i]<0 && isfinite(lower[i]) && y1[i]>lower[i]
                domain_limit=min(domain_limit,0.25*(y1[i]-lower[i])/(-dy[i]))
            elseif dy[i]>0 && isfinite(upper[i]) && y1[i]<upper[i]
                domain_limit=min(domain_limit,0.25*(upper[i]-y1[i])/dy[i])
            end
        end
        epsstep=min(epsstep,domain_limit)
        isfinite(epsstep) && epsstep>1e-16 || return Dict{String,Any}("status"=>"incomplete",
            "reason"=>"no resolvable in-domain perturbation for the candidate direction","step"=>k)
        rowscale=_law_cs_rowscales(step_rows[k],n)
        base=_law_cs_residual(residual,rate,y1,times[k+1],rowscale)
        base_branch=branch_signature===nothing ? nothing : branch_signature()
        trial=try
            _law_cs_residual(residual,rate.+epsstep.*dr,y1.+epsstep.*dy,times[k+1],rowscale)
        catch err
            return Dict{String,Any}("status"=>"incomplete","reason"=>"actual in-domain tangent probe failed: $(sprint(showerror,err))","step"=>k)
        end
        measured=(trial-base)./epsstep
        expected=(rate_jacobians[k]*xprev)
        gross=max(norm(expected,Inf),1e-12)
        original_relative=norm(measured,Inf)/gross
        original_branch_matches=branch_signature===nothing || isequal(branch_signature(),base_branch)
        relative=original_branch_matches ? original_relative : Inf
        selected_method="original_step"
        # At large tangent amplification the normalized physical displacement
        # can be reasonable while epsilon and the residual difference become
        # too small to resolve in Float64.  On failure only, try two larger,
        # still in-domain displacements.  Both must satisfy the existing
        # residual criterion and agree with each other on the actual branch.
        # This does not change the equations or their residual tolerance.
        probes_tried=Dict{String,Any}[]
        if relative>1e-3
          for displacement in (2e-5,1e-5,5e-6,2e-6,2e-7,1e-7,5e-8)
            large=min(displacement/direction_scale,domain_limit)
            if large/2>1e-16 && (large>2epsstep || !original_branch_matches)
                probes=Vector{Vector{Float64}}();valid=true;probe_reason=""
                for h in (large,large/2)
                    try
                        value=_law_cs_residual(residual,rate.+h.*dr,y1.+h.*dy,times[k+1],rowscale)
                        if branch_signature!==nothing && !isequal(branch_signature(),base_branch)
                            valid=false;probe_reason="actual bounded-flow branch changed";break
                        end
                        push!(probes,(value-base)./h)
                    catch err
                        valid=false;probe_reason=sprint(showerror,err);break
                    end
                end
                if valid && length(probes)==2
                    r1=norm(probes[1],Inf)/gross;r2=norm(probes[2],Inf)/gross
                    agreement=norm(probes[1]-probes[2],Inf)/gross
                    push!(probes_tried,Dict("epsilon"=>large,"relative_residual"=>r1,
                        "half_step_relative_residual"=>r2,"relative_disagreement"=>agreement))
                    if max(r1,r2,agreement)<=1e-3
                        relative=max(r1,r2);epsstep=large/2;selected_method="two_resolved_in_domain_steps"
                        break
                    end
                else
                    push!(probes_tried,Dict("epsilon"=>large,"reason"=>probe_reason))
                end
            end
          end
        end
        push!(checks,Dict("step"=>k,"relative_residual"=>relative,"epsilon"=>epsstep,"gross_linear_scale"=>gross,
                          "method"=>selected_method,"original_relative_residual"=>original_relative,
                          "original_branch_matches"=>original_branch_matches,"domain_limit"=>domain_limit,
                          "fallback_probes"=>probes_tried))
        if relative>1e-3
            failure=Dict{String,Any}("status"=>"incomplete",
                "reason"=>"actual directional residual does not agree with the linearized DAE", "checks"=>checks,
                "active_bound_halfspaces"=>size(H,1),"projection_cycles"=>projection_cycles)
            if retain_directions
                failure["actual_sample_times_s"]=Float64.(times)
                failure["sample_state_directions"]=deviations
                failure["state_reference_scales"]=scales
            end
            return failure
        end
        xprev=tangents[k][dcols,:]*xprev
    end
    initial=deviations[1]./scales;final=deviations[end]./scales
    participation(delta)=sort!([Dict{String,Any}("operator"=>block.operator_id,"role"=>String(block.role),
        "normalized_magnitude"=>norm(delta[block.value_range])) for block in index.blocks];by=x->-x["normalized_magnitude"])
    witness=Dict{String,Any}("status"=>"verified_linearized_feasible_witness","amplification_lower_bound"=>best_gain,
        "growth_rate_lower_bound_s"=>best_gain>0 ? log(best_gain)/Float64(last(times)-first(times)) : -Inf,
        "unrestricted_upper_bound"=>opnorm(P,2),"same_linear_branch_upper_bound"=>branch_upper,
        "principal_alignment_dual_upper_bound"=>alignment_upper,"active_bound_halfspaces"=>size(H,1),
        "projection_cycles"=>projection_cycles,"maximum_projection_roundoff_adjustment"=>adjusted,
        "directional_residual_checks"=>checks,"initial_state_participation"=>participation(initial),
        "final_state_participation"=>participation(final),
        "scope"=>"one state-bound-admissible direction checked against actual DAE residuals; lower bound and dual upper bound apply to this one-sided linear branch, not all nonlinear branches or a device")
    if retain_directions
        witness["actual_sample_times_s"]=Float64.(times)
        witness["sample_state_directions"]=deviations
        witness["state_reference_scales"]=scales
    end
    witness
end

"""Finite-window DAE tangent on the complete periodic geometry manifold.

Columns of the basis cover every independent assembled state. Periodically
paired mesh coordinates share their actual displacement; no geometry guard is
disabled and no unconstrained coordinate is silently dropped. The resulting
residual Jacobian can be rectangular because paired equations remain present.
"""
function law_dae_periodic_window_growth(residual,index::StateIndex,states,times,groups;
        state_scales,residual_scales,initial_rates,step_residual_scales,
        relative_step=2e-6,trajectory_tolerance=1e-3,collect_mode_evidence::Bool=false,
        compute_feasible_witness::Bool=false,retain_feasible_directions::Bool=false,branch_signature=nothing,
        rate_only_state_rows=Dict{Int,Tuple{Int,Float64}}())
    n=index.unknown_count;positions,_=_law_cs_positions(index);rate_factors=_law_cs_rate_factors(index)
    scales=_law_cs_scales(state_scales,n,ones(n),"state_scales")
    directions=_law_difference_directions(n,groups,scales)
    m=length(directions);T=zeros(Float64,n,m)
    differential=Set(positions);dcols=Int[];acols=Int[]
    for (col,direction) in enumerate(directions)
        ids=direction.indices;weights=direction.weights
        all(i->i in differential,ids) ? push!(dcols,col) :
            all(i->!(i in differential),ids) ? push!(acols,col) :
            throw(ArgumentError("periodic group mixes differential and algebraic states"))
        normw=norm(weights)
        for (i,w) in zip(ids,weights);T[i,col]=scales[i]*w/normw;end
    end
    S=T[positions,dcols];rate_S=Diagonal(rate_factors)*S;nd=length(dcols)
    size(S,1)==index.differential_count || throw(DimensionMismatch("periodic rate map is incomplete"))
    # Only ungrouped, independently represented states with an explicitly
    # proven rate-only equation may use exact columns. Every state and row
    # remains in the DAE; periodic groups retain the general differentiation.
    exact_entries=Tuple{Int,Int,Int,Float64}[]
    for (state,(row,factor)) in rate_only_state_rows
        col=findfirst(d->length(d.indices)==1 && only(d.indices)==state,directions)
        rate=findfirst(==(state),positions)
        (col===nothing || rate===nothing) && continue
        ratecol=findfirst(==(col),dcols);ratecol===nothing && continue
        push!(exact_entries,(col,ratecol,row,factor*rate_S[rate,ratecol]))
    end
    function exact_columns(rows,dt)
        a=Dict{Int,Vector{Float64}}();b=Dict{Int,Vector{Float64}}()
        for (col,ratecol,row,coefficient) in exact_entries
            av=zeros(Float64,n);bv=zeros(Float64,n);bv[row]=coefficient/(dt*rows[row])
            a[col]=av;b[ratecol]=bv
        end
        a,b
    end
    length(states)>=2 && length(states)==length(times) || throw(DimensionMismatch("invalid periodic trajectory"))
    length(step_residual_scales)==length(states)-1 || throw(DimensionMismatch("periodic step scales are incomplete"))
    all(diff(Float64.(times)).>0) || throw(ArgumentError("trajectory times must increase"))
    # Verify the actual paired state and rate increments, including every
    # accepted step, before defining the physical tangent space.
    for group in groups
        all(i->i in differential,group) || throw(ArgumentError("periodic coordinate group must have actual rates"))
        for k in 2:length(states)
            changes=Float64.(states[k][group]).-Float64.(states[k-1][group])
            maximum(abs.(changes.-first(changes)))<=1e-10*max(maximum(abs.(states[k][group])),maximum(abs.(states[k-1][group])),1e-12) ||
                throw(ArgumentError("actual periodic coordinate increments differ"))
        end
        rate_positions=Int[findfirst(==(i),positions)::Int for i in group]
        rates=initial_rates[rate_positions]./rate_factors[rate_positions]
        maximum(abs.(rates.-first(rates)))<=1e-10*max(maximum(abs.(rates)),1e-12) ||
            throw(ArgumentError("initial periodic coordinate rates differ"))
    end
    incoming_ranks=Int[]
    step_gains=Float64[];residual_norms=Float64[];one_sided=0
    y0=Float64.(first(states));r0=Float64.(initial_rates);t0=Float64(first(times))
    rows=_law_cs_rowscales(residual_scales,n)
    f=(rates,state,time)->_law_cs_residual(residual,rates,state,time,rows)
    norm(f(r0,y0,t0),Inf)<=trajectory_tolerance || return (status=:incomplete,
        window_growth_rate_s=NaN,amplification=NaN,step_amplification=step_gains,
        scaled_step_residual_norm=residual_norms,duration_s=Float64(last(times)-first(times)),
        one_sided_state_jacobian_columns=0,failure="consistent initial rates are required for periodic tangent")
    exact_a,exact_b=exact_columns(rows,1.0)
    initial_a=_law_cs_jacobian(z->f(r0,y0+T*z,t0),zeros(m),ones(m);relative_step,return_metadata=true,branch_signature,exact_columns=exact_a)
    A=initial_a.jacobian;one_sided+=initial_a.one_sided_columns;branch_refinements=initial_a.branch_refinements
    B=_law_cs_jacobian(z->f(r0+rate_S*z,y0,t0),zeros(nd),ones(nd);relative_step,branch_signature,exact_columns=exact_b)
    left=nullspace(transpose(B);rtol=1e-7)
    constraint=transpose(left)*A
    Cdiff=constraint[:,dcols];Calg=constraint[:,acols]
    eliminate=nullspace(transpose(Calg);rtol=1e-7)
    restrictions=transpose(eliminate)*Cdiff
    basis=nullspace(restrictions;rtol=1e-7,atol=1e-11*max(norm(Cdiff),1.0))
    size(basis,2)>0 || return (status=:incomplete,window_growth_rate_s=NaN,amplification=NaN,
        step_amplification=step_gains,scaled_step_residual_norm=residual_norms,
        duration_s=Float64(last(times)-first(times)),one_sided_state_jacobian_columns=0,
        failure="no consistent independent periodic tangent direction")
    P=basis
    full_tangents=Matrix{Float64}[];rate_jacobians=Matrix{Float64}[];cross_checked_ill_conditioned_steps=0
    for k in 1:length(states)-1
        y0=Float64.(states[k]);y1=Float64.(states[k+1]);dt=Float64(times[k+1]-times[k])
        rates=(y1[positions]-y0[positions]).*rate_factors/dt
        rows=_law_cs_rowscales(step_residual_scales[k],n)
        f=(r,y,t)->_law_cs_residual(residual,r,y,t,rows)
        nr=norm(f(rates,y1,times[k+1]),Inf);push!(residual_norms,nr)
        nr<=trajectory_tolerance || return (status=:incomplete,window_growth_rate_s=NaN,amplification=NaN,
            step_amplification=step_gains,scaled_step_residual_norm=residual_norms,
            duration_s=Float64(last(times)-first(times)),one_sided_state_jacobian_columns=one_sided,
            failure="periodic trajectory step $k exceeds residual tolerance")
        exact_a,exact_b=exact_columns(rows,dt)
        a=_law_cs_jacobian(z->f(rates,y1+T*z,times[k+1]),zeros(m),ones(m);relative_step,return_metadata=true,branch_signature,exact_columns=exact_a)
        one_sided+=a.one_sided_columns;branch_refinements+=a.branch_refinements
        b=_law_cs_jacobian(z->f(rates+(rate_S*z)/dt,y1,times[k+1]),zeros(nd),ones(nd);relative_step,branch_signature,exact_columns=exact_b)
        J=copy(a.jacobian);J[:,dcols].+=b
        colnorm=[norm(view(J,:,i)) for i in 1:m]
        equilibrated=J*Diagonal(1.0 ./ max.(colnorm,floatmin(Float64)))
        eqrank=rank(equilibrated;rtol=1e-10)
        # Column scaling alone can hide independent rows when physical units
        # differ strongly. Try a reversible row-and-column coordinate change,
        # retaining every physical residual and every state direction. The
        # original and independent half-step defects below still decide if the
        # resulting tangent is usable.
        use_row_scaling=false
        if eqrank!=m && rank(equilibrated)!=m
            rownorm=[norm(view(J,i,:)) for i in 1:n]
            if all(x->isfinite(x) && x>0,rownorm)
                row_scaled=J./reshape(rownorm,:,1)
                row_colnorm=[norm(view(row_scaled,:,i)) for i in 1:m]
                if all(x->isfinite(x) && x>0,row_colnorm)
                    row_equilibrated=row_scaled*Diagonal(1.0 ./ row_colnorm)
                    use_row_scaling=rank(row_equilibrated)==m
                end
            end
        end
        if eqrank!=m && rank(equilibrated)!=m && !use_row_scaling
            jrank=rank(J;rtol=1e-10)
            singular=svdvals(equilibrated)
            small=sortperm(colnorm)[1:min(5,m)]
            labels=[begin
                i=first(directions[j].indices)
                b=only(filter(x->i in x.value_range,index.blocks))
                "$(b.operator_id)[$i]:$(colnorm[j])"
            end for j in small]
            return (status=:incomplete,window_growth_rate_s=NaN,amplification=NaN,
                step_amplification=step_gains,scaled_step_residual_norm=residual_norms,
                duration_s=Float64(last(times)-first(times)),one_sided_state_jacobian_columns=one_sided,
                failure="periodic independent tangent rank $jrank/$m at step $k; column-equilibrated rank $eqrank/$m, smallest singular $(last(singular)), weakest columns $(join(labels, ", "))")
        end
        # A change of solve coordinates only: normalize actual columns, solve
        # every independent variable, then transform back before checking the
        # residual against the original scaled physical equations.
        tangent=use_row_scaling ?
            Diagonal(1.0 ./ row_colnorm)*(row_equilibrated\(b./reshape(rownorm,:,1))) :
            Diagonal(1.0 ./ colnorm)*(equilibrated\b)
        tangent_defect=norm((J*tangent-b)*P,Inf)
        tangent_defect<=1e-5*max(norm(b*P,Inf),1e-12) || return (status=:incomplete,
            window_growth_rate_s=NaN,amplification=NaN,step_amplification=step_gains,
            scaled_step_residual_norm=residual_norms,duration_s=Float64(last(times)-first(times)),
            one_sided_state_jacobian_columns=one_sided,failure="periodic tangent residual is inconsistent at step $k")
        if eqrank!=m
            # An algebraically full-rank but ill-conditioned tangent is not
            # accepted just because its own linear system has a small error.
            # Rebuild every column at an independent half step, staying on the
            # actual bounded-flow branch, and check every reachable direction
            # against the same original physical residual criterion.
            ahalf=_law_cs_jacobian(z->f(rates,y1+T*z,times[k+1]),zeros(m),ones(m);
                relative_step=relative_step/2,return_metadata=true,branch_signature,exact_columns=exact_a)
            bhalf=_law_cs_jacobian(z->f(rates+(rate_S*z)/dt,y1,times[k+1]),zeros(nd),ones(nd);
                relative_step=relative_step/2,branch_signature,exact_columns=exact_b)
            Jhalf=copy(ahalf.jacobian);Jhalf[:,dcols].+=bhalf
            independent_defect=norm((Jhalf*tangent-bhalf)*P,Inf)
            independent_defect<=1e-5*max(norm(bhalf*P,Inf),1e-12) || return (status=:incomplete,
                window_growth_rate_s=NaN,amplification=NaN,step_amplification=step_gains,
                scaled_step_residual_norm=residual_norms,duration_s=Float64(last(times)-first(times)),
                one_sided_state_jacobian_columns=one_sided,
                failure="independent branch-aware tangent residual is inconsistent at step $k")
            branch_refinements+=ahalf.branch_refinements
            cross_checked_ill_conditioned_steps+=1
        end
        stepmap=tangent[dcols,:]
        if collect_mode_evidence || compute_feasible_witness
            push!(full_tangents,tangent);push!(rate_jacobians,b)
        end
        gain,r=_law_reachable_gain(stepmap,P)
        push!(incoming_ranks,r)
        push!(step_gains,gain)
        P=stepmap*P
    end
    decomposition=collect_mode_evidence ? svd(P;full=false) : nothing
    amplification=collect_mode_evidence ? first(decomposition.S) : opnorm(P,2)
    duration=Float64(last(times)-first(times))
    mode_evidence=nothing
    if collect_mode_evidence
        mode=basis*decomposition.Vt[1,:]
        normalized=(S*mode)./scales[positions]
        normalized[argmax(abs.(normalized))]<0 && (mode .*= -1)
        modes=Vector{Vector{Float64}}();push!(modes,T[:,dcols]*mode)
        for tangent in full_tangents
            full=T*(tangent*mode);push!(modes,full);mode=(tangent*mode)[dcols]
        end
        lower,upper,_=_law_bounds(index)
        function bound_violations(sign)
            records=Dict{String,Any}[]
            for (k,delta) in enumerate(modes), block in index.blocks, i in block.value_range
                k==1 && block.role==:algebraic && continue
                y=Float64(states[k][i]);d=sign*delta[i]
                roundoff=128eps(Float64)*max(norm(delta./scales,Inf),1.0)
                dn=d/scales[i]
                if (isfinite(lower[i]) && y==lower[i] && dn < -roundoff) || (isfinite(upper[i]) && y==upper[i] && dn > roundoff)
                    push!(records,Dict("sample"=>k,"operator"=>block.operator_id,"index"=>i,
                        "base_value"=>y,"normalized_direction"=>d/scales[i]))
                end
            end
            records
        end
        function participation(delta)
            normalized=delta./scales
            sort!([Dict{String,Any}("operator"=>block.operator_id,"role"=>String(block.role),
                "normalized_magnitude"=>norm(normalized[block.value_range])) for block in index.blocks];
                by=x->-x["normalized_magnitude"])
        end
        direction=_law_window_direction(index,states,times,scales,positions,S,basis,P,decomposition,one_sided)
        direction["reachable_step_maxima"]=step_gains
        direction["incoming_rank_by_step"]=incoming_ranks
        direction["direction_norm_by_sample"]=[norm(q[positions]./scales[positions]) for q in modes]
        mode_evidence=Dict{String,Any}("dominant_direction"=>direction,"initial_state_participation"=>participation(first(modes)),
            "final_state_participation"=>participation(last(modes)),"positive_direction_bound_violations"=>bound_violations(1.0),
            "negative_direction_bound_violations"=>bound_violations(-1.0),
            "scope"=>"dominant linearized singular direction on the actual trajectory; initial algebraic perturbation not reconstructed; participation is not causal attribution")
    end
    needs_witness=compute_feasible_witness && (mode_evidence===nothing ||
        (!isempty(mode_evidence["positive_direction_bound_violations"]) && !isempty(mode_evidence["negative_direction_bound_violations"])))
    witness=needs_witness ?
        _law_cs_feasible_cone_witness(residual,index,states,times,scales,T,dcols,basis,full_tangents,rate_jacobians,step_residual_scales,P;
            retain_directions=retain_feasible_directions,branch_signature) : nothing
    (status=:computed,window_growth_rate_s=amplification>0 ? log(amplification)/duration : -Inf,
     amplification=amplification,step_amplification=step_gains,scaled_step_residual_norm=residual_norms,
     duration_s=duration,differential_state_count=nd,independent_state_count=m,
     full_state_count=n,one_sided_state_jacobian_columns=one_sided,branch_refinements=branch_refinements,
     cross_checked_ill_conditioned_steps=cross_checked_ill_conditioned_steps,
     failure="",mode_evidence=mode_evidence,feasible_witness=witness)
end

"""Read a scalar sensor from selected entries of the common flattened state."""
function _law_cs_positions(index::StateIndex)
    pos = zeros(Int, index.differential_count)
    scales = zeros(Float64, index.differential_count)
    for block in index.blocks
        block.rate_range === nothing && continue
        length(block.rate_range) == length(block.value_range) ||
            throw(DimensionMismatch("state $(block.operator_id) value/rate block widths differ"))
        pos[block.rate_range] .= block.value_range
        scales[block.rate_range] .= block.reference_scale
    end
    all(>(0), pos) || throw(ArgumentError("differential state map is incomplete"))
    pos, scales
end

function _law_cs_rate_factors(index::StateIndex)
    factors=ones(Float64,index.differential_count)
    for block in index.blocks
        block.rate_range===nothing || (factors[block.rate_range].=block.rate_conversion)
    end
    factors
end

function _law_cs_scales(raw, count::Int, fallback::Vector{Float64}, name::String)
    scales = raw === nothing ? copy(fallback) : Float64.(raw)
    length(scales) == count || throw(DimensionMismatch("$name must have $count entries"))
    all(x -> isfinite(x) && x > 0, scales) || throw(ArgumentError("$name must be finite and positive"))
    scales
end

function _law_cs_rowscales(raw, count::Int)
    scales = raw === nothing ? ones(Float64, count) : Float64.(raw)
    length(scales) == count || throw(DimensionMismatch("residual_scales must have $count entries"))
    all(x -> isfinite(x) && x > 0, scales) || throw(ArgumentError("residual_scales must be finite and positive"))
    scales
end

function _law_cs_residual(residual, rates, y, t, row_scales)
    r = Float64.(residual(rates, y, t))
    length(r) == length(row_scales) || throw(DimensionMismatch("residual callback returned $(length(r)) rows, expected $(length(row_scales))"))
    all(isfinite, r) || throw(ArgumentError("residual callback returned non-finite values"))
    r ./ row_scales
end

function _law_cs_jacobian(f, x, scales; relative_step=2e-6, return_metadata=false,branch_signature=nothing,
                          exact_columns=Dict{Int,Vector{Float64}}())
    f0 = Float64.(f(x))
    # Own the two probes and copy the callback result before the next
    # call: residuals may legitimately share a mutable output buffer.
    xp=Float64.(x); xm=copy(xp)
    plus=similar(f0); minus=similar(f0)
    function sample!(out,point)
        v=f(point)
        axes(v)==axes(out) || throw(DimensionMismatch("Jacobian residual shape changed"))
        copyto!(out,v)
    end
    base_branch=branch_signature===nothing ? nothing : branch_signature()
    J = Matrix{Float64}(undef, length(f0), length(x))
    one_sided_columns = 0;branch_refinements=0
    for j in eachindex(x)
        if haskey(exact_columns,j)
            length(exact_columns[j])==length(f0) || throw(DimensionMismatch("exact Jacobian column differs"))
            J[:,j].=exact_columns[j]
            continue
        end
        h = relative_step * max(abs(Float64(x[j])), Float64(scales[j]))
        finished=false
        for attempt in 0:20
            xp[j]=Float64(x[j])+h
            xm[j]=Float64(x[j])-h
            fp, fm = nothing, nothing;ep, em = nothing, nothing;sp,sm=nothing,nothing
            try
                fp = sample!(plus,xp);sp=branch_signature===nothing ? nothing : branch_signature()
            catch err
                ep = err
            end
            try
                fm = sample!(minus,xm);sm=branch_signature===nothing ? nothing : branch_signature()
            catch err
                em = err
            end
            changed=branch_signature!==nothing &&
                ((ep===nothing && !isequal(sp,base_branch)) || (em===nothing && !isequal(sm,base_branch)))
            if changed
                h*=0.5;branch_refinements+=1
                h>32eps(Float64)*max(abs(Float64(x[j])),Float64(scales[j])) ||
                    throw(ArgumentError("actual bounded-flow branch is nondifferentiable at state column $j"))
                continue
            end
            if ep === nothing && em === nothing
                J[:, j] .= (fp .- fm) ./ (2h)
            elseif ep === nothing && _law_cs_domain_error(em)
                J[:, j] .= (fp .- f0) ./ h
                one_sided_columns += 1
            elseif em === nothing && _law_cs_domain_error(ep)
                J[:, j] .= (f0 .- fm) ./ h
                one_sided_columns += 1
            else
                throw(ep === nothing ? em : ep)
            end
            finished=true;break
        end
        xp[j]=xm[j]=Float64(x[j])
        finished || throw(ArgumentError("could not remain on the actual bounded-flow branch at state column $j"))
    end
    all(isfinite, J) || throw(ArgumentError("finite-difference residual Jacobian is non-finite"))
    return_metadata ? (jacobian=J, one_sided_columns=one_sided_columns,branch_refinements=branch_refinements) : J
end

_law_cs_domain_error(err) = err isa ArgumentError &&
    (occursin("violates positive physical domain", sprint(showerror,err)) ||
     occursin("violates nonnegative physical domain", sprint(showerror,err)) ||
     occursin("falls below its declared lower_bound", sprint(showerror,err)) ||
     occursin("exceeds its declared upper_bound", sprint(showerror,err)))

"""Linearize the common residual at a solved equilibrium and report finite DAE modes.

`residual(ydot,y,t)` must be the same square residual used by the candidate
solver, with `length(y)` rows and the `StateIndex` differential-rate ordering.
The generalized pencil `(-F_y, F_ydot)` automatically eliminates index-1
algebraic constraints: infinite algebraic modes are reported separately and
only finite dynamic modes contribute to `growth_rate_s`. This assumes a regular,
locally index-1 pencil; singular or higher-index cases return `:incomplete`.
"""
function law_dae_equilibrium_stability(residual, index::StateIndex,
                                       y::AbstractVector{<:Real}, t::Real=0.0;
                                       state_scales=nothing, residual_scales=nothing,
                                       relative_step::Real=2e-6,
                                       equilibrium_tolerance::Real=1e-3)
    n = index.unknown_count
    nd = index.differential_count
    length(y) == n || throw(DimensionMismatch("equilibrium state must have $n entries"))
    isfinite(t) && isfinite(relative_step) && relative_step > 0 ||
        throw(ArgumentError("time and positive finite-difference step must be finite"))
    isfinite(equilibrium_tolerance) && equilibrium_tolerance > 0 ||
        throw(ArgumentError("equilibrium tolerance must be positive and finite"))
    positions, diff_scales = _law_cs_positions(index)
    full_scales = zeros(Float64, n)
    for block in index.blocks
        full_scales[block.value_range] .= block.reference_scale
    end
    full_scales = _law_cs_scales(state_scales, n, full_scales, "state_scales")
    diff_scales = full_scales[positions]
    rows = _law_cs_rowscales(residual_scales, n)
    yy = Float64.(y)
    yd = zeros(Float64, nd)
    f = (rates, state, time) -> _law_cs_residual(residual, rates, state, time, rows)
    r0 = f(yd, yy, Float64(t))
    scaled_residual_norm = norm(r0, Inf)
    state_jac_result = _law_cs_jacobian(z -> f(yd, z, Float64(t)), yy, full_scales;
                                         relative_step, return_metadata=true)
    state_jac = state_jac_result.jacobian
    time_scale_s = 1.0
    rate_factors = _law_cs_rate_factors(index)
    rate_scales = diff_scales .* rate_factors ./ time_scale_s
    rate_jac_result = _law_cs_jacobian(v -> f(v, yy, Float64(t)), yd, rate_scales;
                                       relative_step, return_metadata=true)
    rate_jac = rate_jac_result.jacobian
    descriptor = zeros(Float64, n, n)
    descriptor[:, positions] .= rate_jac .* reshape(rate_factors,1,:)
    pencil_status = :incomplete
    finite_modes = ComplexF64[]
    infinite_mode_count = 0
    indeterminate_mode_count = 0
    failure = ""
    try
        all_modes = ComplexF64.(eigvals(-state_jac, descriptor))
        finite_mask = [isfinite(real(v)) && isfinite(imag(v)) for v in all_modes]
        infinite_mask = [isinf(real(v)) || isinf(imag(v)) for v in all_modes]
        finite_modes = all_modes[finite_mask]
        infinite_mode_count = count(infinite_mask)
        indeterminate_mode_count = length(all_modes) - length(finite_modes) - infinite_mode_count
        regular_pencil = length(all_modes) == n && indeterminate_mode_count == 0
        pencil_status = regular_pencil && !isempty(finite_modes) && length(finite_modes) <= nd ? :computed : :incomplete
        pencil_status == :incomplete && (failure = "descriptor pencil has $(length(finite_modes)) finite, $infinite_mode_count infinite and $indeterminate_mode_count indeterminate modes for $n states ($nd declared differential)")
    catch err
        failure = sprint(showerror, err)
    end
    growth = isempty(finite_modes) ? NaN : maximum(real.(finite_modes))
    equilibrium_ok = scaled_residual_norm <= equilibrium_tolerance
    status = pencil_status == :computed && equilibrium_ok ? :computed : :incomplete
    !equilibrium_ok && (failure = "state is not a solved equilibrium: scaled residual norm $scaled_residual_norm exceeds $equilibrium_tolerance")
    (status=status, growth_rate_s=growth, finite_modes_s_inv=finite_modes,
     infinite_mode_count=infinite_mode_count, scaled_residual_norm=scaled_residual_norm,
     algebraic_constraints_included="all_assembled_residual_rows",
     algebraic_state_count=(n - nd),
     algebraic_constraint_count="not_inferred_from_state_roles",
     effective_dynamic_mode_count=length(finite_modes),
     constrained_differential_mode_count=max(nd-length(finite_modes),0),
     indeterminate_mode_count=indeterminate_mode_count,
     one_sided_state_jacobian_columns=state_jac_result.one_sided_columns,
     one_sided_rate_jacobian_columns=rate_jac_result.one_sided_columns,
     failure=failure)
end

"""Reconstruct each accepted implicit step's actual predictor row scales.

The common solver evaluates a zero rate at the previous state and new time,
then freezes its row scaling for that step. A converged sample cannot reproduce
fallback scaling when the original initial residual was much larger.
"""
function _law_implicit_predictor_row_scales(candidate,samples;plan=nothing)
    length(samples)>=2 || throw(ArgumentError("predictor scale reconstruction requires an accepted step"))
    execution=plan===nothing ? build_execution_plan(candidate) : plan
    nd=execution.state_index.differential_count
    all(s->s.state_index.unknown_count==execution.state_index.unknown_count && s.state_index.differential_count==nd,samples) ||
        throw(DimensionMismatch("predictor sample state dimension differs from candidate"))
    [with_evaluation_inputs(candidate,samples[k+1]) do
        ev=assemble_residual(candidate,zeros(nd),samples[k].y,samples[k+1].time;plan=execution,residual_trial=true)
        residual_row_scales(candidate,ev;plan=execution)
    end for k in 1:length(samples)-1]
end

"""Propagate perturbations over an accepted implicit trajectory window.

`states` contains the initial state and every accepted state, while `times`
contains their matching times. At each interval this differentiates the same
Euler or trapezoid residual solved by `solve_implicit_step`, solves the full tangent
system (including algebraic variables), then carries the projected differential
state perturbation to the next interval. The reported window growth is
`log(sigma_max(P_scaled))/(t_end-t_start)` for the product of those discrete
maps. It is a finite-window metric, not an instantaneous eigenvalue claim.
"""
function law_dae_window_growth(residual, index::StateIndex,
                              states::AbstractVector{<:AbstractVector{<:Real}},
                              times::AbstractVector{<:Real};
                              state_scales=nothing, residual_scales=nothing,
                              initial_rates=nothing, step_residual_scales=nothing,
                              step_method::Symbol=:backward_euler, recorded_rates=nothing,
                              relative_step::Real=2e-6,
                              trajectory_tolerance::Real=1e-3)
    trapezoid=require_implicit_step_method(step_method)===:implicit_trapezoid
    length(states) >= 2 || throw(ArgumentError("window needs an initial state and at least one accepted step"))
    length(times) == length(states) || throw(DimensionMismatch("times and states must have matching lengths"))
    all(isfinite, times) && all(diff(Float64.(times)) .> 0) || throw(ArgumentError("trajectory times must be finite and strictly increasing"))
    all(isfinite, relative_step) && relative_step > 0 || throw(ArgumentError("relative_step must be positive and finite"))
    isfinite(trajectory_tolerance) && trajectory_tolerance > 0 || throw(ArgumentError("trajectory tolerance must be positive and finite"))
    n, nd = index.unknown_count, index.differential_count
    all(length(y) == n for y in states) || throw(DimensionMismatch("each trajectory state must have $n entries"))
    positions, _ = _law_cs_positions(index)
    rate_factors = _law_cs_rate_factors(index)
    default_scales = zeros(Float64, n)
    for block in index.blocks
        default_scales[block.value_range] .= block.reference_scale
    end
    scales = _law_cs_scales(state_scales, n, default_scales, "state_scales")
    diff_scales = scales[positions]
    rows = _law_cs_rowscales(residual_scales, n)
    if step_residual_scales!==nothing
        length(step_residual_scales)==length(states)-1 || throw(DimensionMismatch("step residual scales must cover every interval"))
        step_residual_scales=[_law_cs_rowscales(x,n) for x in step_residual_scales]
    end
    step_gains = Float64[]
    residual_norms = Float64[]
    one_sided_state_columns = 0
    f = (rates, state, time) -> _law_cs_residual(residual, rates, state, time, rows)

    # Initial perturbations must admit a consistent rate and algebraic state.
    # W spans the left nullspace of F_ydot; W' F_y δy = 0 is the
    # linearized constraint. Eliminate algebraic columns before restricting
    # the normalized differential perturbation. Without this projection a
    # redundant differential state can create a spurious amplification.
    rates0 = initial_rates === nothing ?
        (Float64.(states[2][positions]) .- Float64.(states[1][positions])) .* rate_factors ./ Float64(times[2]-times[1]) :
        Float64.(initial_rates)
    length(rates0)==nd || throw(DimensionMismatch("initial_rates must cover all differential states"))
    y0 = Float64.(states[1]); t0=Float64(times[1])
    r0 = f(rates0,y0,t0)
    norm(r0,Inf)<=trajectory_tolerance || return (status=:incomplete,
        window_growth_rate_s=NaN, amplification=NaN, step_amplification=step_gains,
        scaled_step_residual_norm=residual_norms, duration_s=Float64(times[end]-times[1]),
        one_sided_state_jacobian_columns=0,
        failure="consistent initial rates are required to determine the DAE tangent space")
    initial_jac = _law_cs_jacobian(z -> f(rates0,z,t0),y0,scales;relative_step,return_metadata=true)
    initial_A=initial_jac.jacobian
    incoming_ranks=Int[]
    initial_B = _law_cs_jacobian(v -> f(v,y0,t0),rates0,diff_scales.*rate_factors;relative_step)
    left = nullspace(transpose(initial_B);rtol=1e-7)
    algebraic_positions=setdiff(collect(1:n),positions)
    constraint=transpose(left)*initial_A*Diagonal(scales)
    Cdiff=constraint[:,positions]
    Calg=constraint[:,algebraic_positions]
    eliminate=nullspace(transpose(Calg);rtol=1e-7)
    restrictions=transpose(eliminate)*Cdiff
    basis=nullspace(restrictions;rtol=1e-7)
    size(basis,2)>0 || return (status=:incomplete,
        window_growth_rate_s=NaN, amplification=NaN, step_amplification=step_gains,
        scaled_step_residual_norm=residual_norms, duration_s=Float64(times[end]-times[1]),
        one_sided_state_jacobian_columns=0,
        failure="no consistent differential perturbation direction or unsupported DAE index")
    P = basis
    D=Diagonal(diff_scales)
    if trapezoid
        initial_rates!==nothing && recorded_rates!==nothing && length(recorded_rates)==length(states) &&
            all(v->length(v)==nd && all(isfinite,v),recorded_rates) && first(recorded_rates)==rates0 ||
            throw(ArgumentError("trapezoid tangent requires every accepted rate, including the initial rate"))
        # The preceding derivative is part of the discrete trapezoid
        # residual. Determine its tangent from the consistent initial DAE.
        initial_map=hcat(initial_B,initial_A[:,algebraic_positions])
        scaled_initial=initial_map*Diagonal([diff_scales.*rate_factors;scales[algebraic_positions]])
        rank(scaled_initial)==n || throw(ArgumentError("nonunique rate tangent for trapezoid stability window"))
        rate_map=(initial_map \ (-initial_A[:,positions]*D*P))[1:nd,:]
    end

    for k in 1:(length(states)-1)
        y0, y1 = Float64.(states[k]), Float64.(states[k+1])
        dt = Float64(times[k+1] - times[k])
        # Match each implicit step's own residual normalization. The solver
        # derives fallback scales from its zero-rate predictor, not from an
        # already-converged state or from another step.
        step_rows=step_residual_scales===nothing ? rows : step_residual_scales[k]
        f = (rates, state, time) -> _law_cs_residual(residual, rates, state, time, step_rows)
        rates = (y1[positions] .- y0[positions]) .* rate_factors ./ dt
        if trapezoid
            defect=(rates.-(recorded_rates[k].+recorded_rates[k+1])./2).*dt./rate_factors./diff_scales
            norm(defect,Inf)<=trajectory_tolerance ||
                throw(ArgumentError("recorded rates do not integrate to the accepted trajectory at step $k"))
            rates=recorded_rates[k+1]
        end
        t1 = Float64(times[k+1])
        r0 = f(rates, y1, t1)
        nr = norm(r0, Inf)
        push!(residual_norms, nr)
        if nr > trajectory_tolerance
            return (status=:incomplete, window_growth_rate_s=NaN, amplification=NaN,
                    step_amplification=step_gains, scaled_step_residual_norm=residual_norms,
                    duration_s=Float64(times[end] - times[1]),
                    one_sided_state_jacobian_columns=one_sided_state_columns,
                    failure="trajectory step $k residual norm $nr exceeds $trajectory_tolerance")
        end
        state_jac_result = _law_cs_jacobian(z -> f(rates, z, t1), y1, scales;
                                             relative_step, return_metadata=true)
        state_jac = state_jac_result.jacobian
        one_sided_state_columns += state_jac_result.one_sided_columns
        rate_scales = diff_scales .* rate_factors ./ dt
        rate_jac = _law_cs_jacobian(v -> f(v, y1, t1), rates, rate_scales; relative_step)
        step_jac = copy(state_jac)
        weights=rate_factors.*((trapezoid ? 2 : 1)/dt)
        rhs_jac = rate_jac .* reshape(weights,1,:)
        step_jac[:, positions] .+= rhs_jac
        rhs=trapezoid ? rhs_jac*D*P+rate_jac*rate_map : rhs_jac
        tangent = try
            step_jac \ rhs
        catch err
            return (status=:incomplete, window_growth_rate_s=NaN, amplification=NaN,
                    step_amplification=step_gains, scaled_step_residual_norm=residual_norms,
                    duration_s=Float64(times[end] - times[1]),
                    one_sided_state_jacobian_columns=one_sided_state_columns,
                    failure="singular implicit tangent system at step $k: $(sprint(showerror, err))")
        end
        step_map = tangent[positions, :]
        # Restrict each gain to the actually reachable tangent space.
        if trapezoid
            rate_map=Diagonal(weights)*(step_map-D*P)-rate_map
            next=Diagonal(1.0 ./ diff_scales)*step_map
            rank(P)==size(P,2) || throw(ArgumentError("rank loss in trapezoid tangent propagation"))
            push!(incoming_ranks,size(P,2))
            gain=opnorm(next / Matrix(qr(P).R),2)
        else
            scaled_map = Diagonal(1.0 ./ diff_scales) * step_map * D
            gain,r=_law_reachable_gain(scaled_map,P)
            push!(incoming_ranks,r)
            next=scaled_map*P
        end
        isfinite(gain) || return (status=:incomplete, window_growth_rate_s=NaN,
            amplification=NaN, step_amplification=step_gains,
            scaled_step_residual_norm=residual_norms,
            duration_s=Float64(times[end] - times[1]),
            one_sided_state_jacobian_columns=one_sided_state_columns,
            failure="non-finite tangent gain at step $k")
        push!(step_gains, gain)
        P = next
    end
    decomposition=svd(P;full=false)
    amplification=first(decomposition.S)
    direction=_law_window_direction(index,states,times,scales,positions,D,basis,P,decomposition,
        initial_jac.one_sided_columns+one_sided_state_columns)
    direction["incoming_rank_by_step"]=incoming_ranks
    direction["reachable_step_maxima"]=step_gains
    duration = Float64(times[end] - times[1])
    growth = amplification > 0 ? log(amplification) / duration : -Inf
    (status=:computed, window_growth_rate_s=growth, amplification=amplification,
     step_amplification=step_gains, scaled_step_residual_norm=residual_norms,
     duration_s=duration, differential_state_count=nd, dominant_direction=direction,
     one_sided_state_jacobian_columns=one_sided_state_columns, failure="")
end
