"""Decompose actual equation sources along one verified admissible DAE direction."""
function _native_feasible_source_decomposition(candidate::Candidate,samples,witness,plan)
    get(witness,"status","")=="verified_linearized_feasible_witness" || throw(ArgumentError("direction is unverified"))
    index=first(samples).state_index
    participation=filter(x->x["role"]=="differential",witness["final_state_participation"])
    isempty(participation) && throw(ArgumentError("no differential state participation"))
    stateid=first(participation)["operator"]
    block=only(filter(b->b.operator_id==stateid,index.blocks))
    edges=filter(e->e.source.operator==stateid && e.source.port=="rate" &&
        candidate.operators[e.target.operator].kind==:equation,candidate.connections)
    length(edges)==1 || throw(ArgumentError("the state has no unique connected equation"))
    eq=candidate.operators[only(edges).target.operator]
    leaves=equation_source_leaves(candidate,eq,eq.root)
    rates=filter(x->x.source_operator==stateid && x.source_port=="rate",leaves)
    length(rates)==1 || throw(ArgumentError("the equation has no unique additive rate"))
    rateleaf=only(rates);terms=filter(x->x !== rateleaf,leaves)
    isempty(terms) && throw(ArgumentError("the equation has no additive source"))
    rateunit=candidate.operators[stateid].outputs["rate"].type.physical.unit
    shape=candidate.operators[stateid].outputs["value"].type.physical.shape
    ncomp=isempty(shape.component_extents) ? 1 : prod(shape.component_extents)
    nc=div(length(block.value_range),ncomp)
    ncomp*nc==length(block.value_range) || throw(DimensionMismatch("state shape differs"))
    directions=witness["sample_state_directions"];scales=witness["state_reference_scales"]
    length(directions)==length(samples) || throw(DimensionMismatch("direction samples differ"))
    positions,_=_law_cs_positions(index);rate_factors=_law_cs_rate_factors(index)
    accum=[zeros(Float64,ncomp,nc) for _ in terms]
    for k in 1:length(samples)-1
        s0,s1=samples[k],samples[k+1];dt=s1.time-s0.time
        dy0,dy1=directions[k],directions[k+1]
        dr=(dy1[positions]-dy0[positions]).*rate_factors/dt
        rate=(s1.y[positions]-s0.y[positions]).*rate_factors/dt
        epsilon=witness["directional_residual_checks"][k]["epsilon"]
        with_evaluation_inputs(candidate,s1) do
            base=assemble_residual(candidate,rate,s1.y,s1.time;plan,residual_trial=true)
            trial=assemble_residual(candidate,rate.+epsilon.*dr,s1.y.+epsilon.*dy1,s1.time;plan,residual_trial=true)
            for (i,leaf) in enumerate(terms)
                b=sample_source_matrix(candidate,eq,base,leaf,ncomp,nc,rateunit)
                p=sample_source_matrix(candidate,eq,trial,leaf,ncomp,nc,rateunit)
                accum[i].+=(-dt/(rateleaf.coefficient*block.rate_conversion)).*(p.-b)./epsilon
            end
        end
    end
    scale=scales[block.value_range];initial=directions[1][block.value_range];final=directions[end][block.value_range]
    predicted=initial+sum((vec(a) for a in accum);init=zeros(length(initial)))
    discrepancy=norm((predicted-final)./scale)
    discrepancy/max(norm(final./scale),1e-300)<=1e-3 || throw(ArgumentError("actual source terms do not reconstruct the direction"))
    magnitudes=[norm(vec(a)./scale) for a in accum];largest=argmax(magnitudes)
    other=sum((magnitudes[i] for i in eachindex(magnitudes) if i!=largest);init=0.0)
    direct=max(0.0,magnitudes[largest]-other-
        norm(initial./scale)-discrepancy)
    initial_norm=sqrt(sum(norm(directions[1][b.value_range]./scales[b.value_range])^2 for b in index.blocks if b.role==:differential))
    Dict{String,Any}("status"=>"computed","state"=>stateid,"equation"=>eq.id,
        "dominant_source_operator"=>terms[largest].source_operator,"dominant_source_port"=>terms[largest].source_port,
        "source_normalized_magnitude"=>magnitudes[largest],"other_source_normalized_magnitudes"=>sum(magnitudes)-magnitudes[largest],
        "normalized_initial_differential_norm"=>initial_norm,"conservative_final_component_lower_bound"=>direct,
        "relative_reconstruction_discrepancy"=>discrepancy/max(norm(final./scale),1e-300),
        "scope"=>"actual additive equation contribution along one admissible linearized direction, with all other terms and reconstruction error bounded; not proof that an independent parameter edit eliminates the growth")
end

function _native_bounded_flow_nodes(candidate::Candidate)
    sort!([(op.id,String(id)) for op in values(candidate.operators) for (id,node) in op.ast
        if node.op==:bounded_inventory_flow];by=x->x)
end

function _native_bounded_flow_signature(evaluation::Evaluation,nodes)
    signature=Symbol[]
    for (id,node) in nodes
        trace=evaluation.operator_traces[id];raw=get(trace,node*".unbounded_command_m3_s",nothing)
        limit=get(trace,node*".maximum_rate_m3_s",nothing)
        raw isa AbstractArray && limit isa Real && isfinite(limit) && limit>=0 ||
            throw(ArgumentError("actual bounded-flow branch trace is unavailable"))
        for value in raw
            value isa Real && isfinite(value) || throw(ArgumentError("actual bounded-flow command is nonfinite"))
            push!(signature,limit==0 ? :fixed_zero : value<=0 ? :lower : value>=limit ? :upper : :interior)
        end
    end
    signature
end

"""Find explicit, unconsumed inventories with an exact additive rate equation."""
function _native_rate_only_state_rows(candidate::Candidate,plan,sample::Evaluation)
    offset=0;offsets=Dict{String,UnitRange{Int}}()
    for id in plan.equation_ids
        value=sample.residual_by_equation[id];n=value isa Number ? 1 : length(value)
        offsets[id]=(offset+1):(offset+n);offset+=n
    end
    result=Dict{Int,Tuple{Int,Float64}}()
    for block in plan.state_index.blocks
        block.role==:differential || continue
        any(e->e.source.operator==block.operator_id && e.source.port!="rate",candidate.connections) && continue
        edges=filter(e->e.source.operator==block.operator_id && e.source.port=="rate",candidate.connections)
        length(edges)==1 || continue
        edge=only(edges);eq=candidate.operators[edge.target.operator]
        eq.kind==:equation && eq.root!==nothing && haskey(eq.ast,eq.root) || continue
        node=eq.ast[eq.root]
        node.op==:subtract && node.factor==1 && length(node.args)==2 && String(node.args[1])=="\$"*edge.target.port || continue
        function uses_rate(ref,seen=Set{String}())
            key=String(ref);startswith(key,"\$") && return key=="\$"*edge.target.port
            key in seen && return false;push!(seen,key)
            haskey(eq.ast,key) || return false
            any(arg->uses_rate(arg,seen),eq.ast[key].args)
        end
        uses_rate(node.args[2]) && continue
        rows=get(offsets,eq.id,1:0);length(rows)==length(block.value_range) || continue
        factor=try
            unit_conversion_factor(candidate.operators[block.operator_id].outputs["rate"].type.physical.unit,parse_si_unit(node.unit))
        catch err
            (is_physical_input_error(err) || err isa KeyError) || rethrow()
            continue
        end
        for (i,row) in zip(block.value_range,rows);result[i]=(row,factor);end
    end
    result
end

"""Prove time inputs affecting assembled residuals are constant in the window.

This recognizes only the existing nonperiodic, piecewise-constant PI switch.
Other explicit time dependencies remain unknown; no device name is used.
"""
function _native_stationary_forcing(candidate::Candidate,samples::AbstractVector{<:Evaluation})
    !isempty(samples) || return Dict{String,Any}("status"=>"incomplete","reason"=>"actual sample is missing")
    first_time=first(samples).time;last_time=last(samples).time
    isfinite(first_time) && isfinite(last_time) && first_time<=last_time ||
        return Dict{String,Any}("status"=>"incomplete","reason"=>"actual window is invalid")
    time_ids=Set(op.id for op in values(candidate.operators) if op.kind==:time)
    links=[edge for edge in candidate.connections if edge.source.operator in time_ids]
    checks=Dict{String,Any}[]
    # Numerical step inputs describe the discrete method, not external
    # physical forcing. All other recorded inputs must remain constant for an
    # equilibrium-window claim; time-dependent input changes cannot be hidden
    # by inspecting only explicit :time operators.
    numerical_targets=Set((id,String(get(spec,"step_port","dt"))) for (id,spec) in numerical_step_contracts(candidate))
    numerical_steps=Set{Tuple{String,String}}()
    for edge in candidate.connections
        (edge.target.operator,edge.target.port) in numerical_targets || continue
        source=(edge.source.operator,edge.source.port)
        # A parameter also consumed as physical input remains forcing even if
        # one of its other connections supplies a numerical step.
        all(e->(e.target.operator,e.target.port) in numerical_targets,
            filter(e->(e.source.operator,e.source.port)==source,candidate.connections)) && push!(numerical_steps,source)
    end
    for op in values(candidate.operators)
        op.kind==:input_data || continue
        snapshots=[get(get(s.operator_traces,op.id,Dict()),"input_values",nothing) for s in samples]
        all(x->x===nothing,snapshots) && continue # legacy fixed-input samples
        all(x->x isa AbstractDict && Set(keys(x))==Set(keys(op.outputs)),snapshots) ||
            return Dict{String,Any}("status"=>"incomplete","reason"=>"stationary forcing input snapshots are incomplete")
        for port in keys(op.outputs)
            (op.id,port) in numerical_steps && continue
            all(s->isequal(s[port],first(snapshots)[port]),snapshots) ||
                return Dict{String,Any}("status"=>"incomplete","reason"=>"actual input $(op.id).$port changes over the window")
        end
    end
    # Follow only inputs actually read by the root expression. A connected
    # diagnostic can depend on time without changing any assembled residual.
    # Unknown operator kinds are kept conservative rather than assumed inert.
    function reaches_residual(edge,seen=Set{Tuple{String,String}}())
        key=(edge.target.operator,edge.target.port)
        key in seen && return false
        push!(seen,key)
        target=candidate.operators[edge.target.operator]
        target.kind in (:ast,:equation) || return true
        target.root!==nothing && haskey(target.ast,target.root) || return true
        nodes=first(_ast_plan_signature(target,String(target.root)))
        any(arg->arg=="\$"*edge.target.port,
            (arg for id in nodes for arg in target.ast[id].args)) || return false
        target.kind==:equation && return true
        any(next->reaches_residual(next,copy(seen)),
            (next for next in candidate.connections if next.source.operator==target.id))
    end
    for edge in links
        try
            if !reaches_residual(edge)
                push!(checks,Dict("source"=>edge.source.operator,"target"=>edge.target.operator,
                    "status"=>"outside_assembled_residual"))
                continue
            end
            source=candidate.operators[edge.source.operator];target=candidate.operators[edge.target.operator]
            haskey(source.outputs,edge.source.port) && haskey(target.inputs,edge.target.port) && target.kind==:ast && target.root!==nothing ||
                error("time input is not connected to a checked expression")
            unit_compatible(source.outputs[edge.source.port].type.physical.unit,parse_si_unit("s")) &&
                unit_compatible(target.inputs[edge.target.port].physical.unit,parse_si_unit("s")) || error("time units are invalid")
            nodes=first(_ast_plan_signature(target,String(target.root)))
            argument="\$"*edge.target.port
            hits=[(target.ast[id],i) for id in nodes for (i,arg) in enumerate(target.ast[id].args) if arg==argument]
            !isempty(hits) && all(x->x[1].op in (:controller_command,:controller_integral_rate) && x[2]==3,hits) ||
                error("time is consumed by a model without a verified constant phase")
            haskey(target.metadata,"period_s") && error("periodic time forcing has no verified constant phase contract")
            low=Float64(get(target.metadata,"drive_start_s",-1.0e30));high=Float64(get(target.metadata,"drive_end_s",1.0e30))
            isfinite(low) && isfinite(high) && low<high || error("controller switching times are invalid")
            margin=64eps(Float64)*max(abs(first_time),abs(last_time),abs(low),abs(high),1.0)
            phase=last_time<low-margin ? "before" : first_time>high+margin ? "after" :
                first_time>low+margin && last_time<high-margin ? "active" : "crosses_or_touches_switch"
            phase=="crosses_or_touches_switch" && error("actual window crosses or touches a controller switch")
            push!(checks,Dict("source"=>edge.source.operator,"target"=>target.id,"phase"=>phase,
                "window_s"=>[first_time,last_time],"switch_s"=>[low,high]))
        catch err
            return Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err),"checked"=>checks)
        end
    end
    Dict{String,Any}("status"=>"verified","checked"=>checks,
        "scope"=>"actual declared window and fixed controller phases only; no global autonomous-model claim")
end

"""Apply the shared full-state DAE window linearization to a declared native task."""
function native_declared_stability(candidate::Candidate,samples::AbstractVector{<:Evaluation};
        initial_rate_known::Bool,tolerance::Real,collect_mode_evidence::Bool=false,
        compute_feasible_witness::Bool=true,_requested_kind=nothing)
    tasks=[op.metadata["native_stability_task"] for op in values(candidate.operators) if haskey(op.metadata,"native_stability_task")]
    length(tasks)<=1 || throw(ArgumentError("multiple native stability tasks"))
    isempty(tasks) && return Dict{String,Any}("status"=>"not_evaluated","reason"=>"native stability task is not declared")
    task=only(tasks);task isa AbstractDict || throw(ArgumentError("native stability task must be a table"))
    requested=get(task,"kinds",nothing)
    if requested!==nothing
        requested isa AbstractVector && !isempty(requested) && all(x->x isa AbstractString && x in ("dynamic_window","equilibrium"),requested) &&
            length(unique(requested))==length(requested) ||
            return Dict{String,Any}("status"=>"incomplete","reason"=>"native stability task kinds are invalid")
        if _requested_kind===nothing
            branches=Dict{String,Any}()
            for item in requested
                kind=String(item);key=kind=="dynamic_window" ? "window" : kind
                branches[key]=try
                    native_declared_stability(candidate,samples;initial_rate_known,tolerance,
                        collect_mode_evidence,compute_feasible_witness,_requested_kind=kind)
                catch err
                    Dict{String,Any}("status"=>"incomplete","kind"=>kind,"reason"=>sprint(showerror,err))
                end
            end
            return merge(Dict{String,Any}("kind"=>"multi","requested_kinds"=>String.(requested),
                "status"=>(all(get(x,"status","")=="computed" for x in values(branches)) ? "computed" : "incomplete"),
                "scope"=>"each requested metric uses the same complete assembled DAE and actual window"),branches)
        end
        String(_requested_kind) in requested || return Dict{String,Any}("status"=>"incomplete","reason"=>"stability branch was not requested")
    end
    kind=_requested_kind===nothing ? String(get(task,"kind","")) : String(_requested_kind)
    kind in ("dynamic_window","equilibrium") ||
        return Dict{String,Any}("status"=>"incomplete","reason"=>"unsupported native stability task")
    basis=get(task,"basis",nothing)
    basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
        return Dict{String,Any}("status"=>"incomplete","reason"=>"native stability task basis is unknown")
    initial_rate_known || return Dict{String,Any}("status"=>"incomplete","reason"=>"consistent initial rate is unknown")
    length(samples)>=2 || return Dict{String,Any}("status"=>"incomplete","reason"=>"actual stability window is missing")
    input_ids=[op.id for op in values(candidate.operators) if op.kind==:input_data]
    has_inputs(s)=any(id->haskey(get(s.operator_traces,id,Dict()),"input_values"),input_ids)
    snapshot_presence=map(has_inputs,samples)
    any(snapshot_presence) && !all(snapshot_presence) && return Dict{String,Any}("status"=>"incomplete",
        "reason"=>"stability window mixes recorded and missing input snapshots")
    start=first(samples);scales=zeros(Float64,start.state_index.unknown_count)
    for block in start.state_index.blocks;scales[block.value_range].=block.reference_scale;end
    # The finite-difference tangent calls this residual many times. Reuse the
    # candidate execution plan while still evaluating every actual full-state
    # perturbation; its geometry/field caches are keyed by their actual inputs.
    plan=build_execution_plan(candidate)
    # Tangent probes perturb accepted states off the constraint manifold; the
    # accepted samples themselves were assembled with physical guards active.
    bounded_nodes=filter(x->haskey(start.operator_traces,x[1]) &&
        haskey(start.operator_traces[x[1]],x[2]*".unbounded_command_m3_s"),_native_bounded_flow_nodes(candidate))
    last_probe=Ref{Any}(nothing)
    sample_by_time=Dict(Float64(s.time)=>s for s in samples)
    length(sample_by_time)==length(samples) || return Dict{String,Any}("status"=>"incomplete",
        "kind"=>kind,"reason"=>"stability samples have duplicate times")
    residual=(ydot,y,t)->begin
        sample=get(sample_by_time,Float64(t),nothing)
        sample===nothing && throw(ArgumentError("stability residual time has no actual input snapshot"))
        evaluation=with_evaluation_inputs(candidate,sample) do
            assemble_residual(candidate,ydot,y,t;plan,residual_trial=true)
        end
        last_probe[]=evaluation
        evaluation.residual
    end
    branch_signature=isempty(bounded_nodes) ? nothing : ()->begin
        evaluation=last_probe[];evaluation isa Evaluation || throw(ArgumentError("bounded-flow probe is unavailable"))
        _native_bounded_flow_signature(evaluation,bounded_nodes)
    end
    rows=residual_row_scales(candidate,start;plan)
    if kind=="equilibrium"
        forcing=_native_stationary_forcing(candidate,samples)
        get(forcing,"status","")=="verified" || return Dict{String,Any}("status"=>"incomplete",
            "kind"=>kind,"reason"=>"explicit forcing is not verified constant over the actual window","stationary_forcing"=>forcing)
        eq=law_dae_equilibrium_stability(residual,start.state_index,start.y,start.time;
            state_scales=scales,residual_scales=rows,equilibrium_tolerance=tolerance)
        return Dict{String,Any}("status"=>String(eq.status),"kind"=>kind,"growth_rate_s"=>eq.growth_rate_s,
            "finite_modes_s_inv"=>[Dict("real"=>real(x),"imag"=>imag(x)) for x in eq.finite_modes_s_inv],
            "infinite_mode_count"=>eq.infinite_mode_count,"indeterminate_mode_count"=>eq.indeterminate_mode_count,
            "algebraic_constraints_included"=>eq.algebraic_constraints_included,
            "algebraic_state_count"=>eq.algebraic_state_count,"algebraic_constraint_count"=>eq.algebraic_constraint_count,
            "effective_dynamic_mode_count"=>(eq.status==:computed ? eq.effective_dynamic_mode_count : "unknown"),
            "constrained_differential_mode_count"=>(eq.status==:computed ? eq.constrained_differential_mode_count : "unknown"),
            "scaled_residual_norm"=>eq.scaled_residual_norm,"failure"=>eq.failure,"basis"=>String(basis),
            "stationary_forcing"=>forcing,
            "scope"=>"complete assembled residual at a verified equilibrium within the declared forcing interval; local model only")
    end
    step_rows=_law_implicit_predictor_row_scales(candidate,samples;plan)
    periodic_groups=_law_periodic_state_groups(candidate,plan,start.y)
    rate_only_rows=_native_rate_only_state_rows(candidate,plan,start)
    lower,upper,_=_law_bounds(start.state_index)
    active_bounds=compute_feasible_witness && any(s->any(i->
        (isfinite(lower[i]) && s.y[i]<=lower[i]) || (isfinite(upper[i]) && s.y[i]>=upper[i]),eachindex(s.y)),samples)
    # The coupled tangent implementation also supports zero periodic groups.
    # Use it for active physical bounds so an unrestricted singular mode is
    # checked against the actual feasible cone instead of being silently
    # reported as a physically attainable maximum.
    win=isempty(periodic_groups) && !active_bounds ?
        law_dae_window_growth(residual,start.state_index,[s.y for s in samples],[s.time for s in samples];
            state_scales=scales,residual_scales=rows,step_residual_scales=step_rows,
            initial_rates=start.ydot,trajectory_tolerance=tolerance) :
        law_dae_periodic_window_growth(residual,start.state_index,[s.y for s in samples],[s.time for s in samples],periodic_groups;
            state_scales=scales,residual_scales=rows,step_residual_scales=step_rows,
            initial_rates=start.ydot,trajectory_tolerance=tolerance,collect_mode_evidence=true,
            compute_feasible_witness,retain_feasible_directions=true,branch_signature,rate_only_state_rows=rate_only_rows)
    result=Dict{String,Any}("status"=>String(win.status),"kind"=>kind,"growth_rate_s"=>win.window_growth_rate_s,
        "amplification"=>win.amplification,"step_amplification"=>win.step_amplification,
        "duration_s"=>win.duration_s,"scaled_step_residual_norm"=>win.scaled_step_residual_norm,
        "one_sided_state_jacobian_columns"=>win.one_sided_state_jacobian_columns,"basis"=>String(basis),
        "failure"=>win.failure,"periodic_coordinate_groups"=>length(periodic_groups),
        "scope"=>"declared finite window through all assembled implicit-Euler states and algebraic constraints; unmodeled modes excluded")
    hasproperty(win,:branch_refinements) && (result["bounded_flow_branch_refinements"]=win.branch_refinements)
    hasproperty(win,:cross_checked_ill_conditioned_steps) &&
        (result["independently_cross_checked_ill_conditioned_steps"]=win.cross_checked_ill_conditioned_steps)
    result["exact_rate_only_state_count"]=length(rate_only_rows)
    hasproperty(win,:dominant_direction) && (result["dominant_direction"]=win.dominant_direction)
    win.one_sided_state_jacobian_columns>0 && (result["perturbation_scope"]=
        "one-sided local derivatives are present; unrestricted singular amplification is not a proven maximum over physically admissible state-bound perturbations")
    if hasproperty(win,:mode_evidence) && win.mode_evidence!==nothing
        mode=win.mode_evidence
        result["dominant_direction"]=mode["dominant_direction"]
        positive=length(mode["positive_direction_bound_violations"])
        negative=length(mode["negative_direction_bound_violations"])
        result["dominant_mode_bound_check"]=Dict("positive_direction_violations"=>positive,
            "negative_direction_violations"=>negative,"scope"=>String(mode["scope"]))
        collect_mode_evidence && (result["mode_evidence"]=mode)
        if positive>0 && negative>0
            result["status"]="incomplete"
            result["unrestricted_growth_rate_s"]=win.window_growth_rate_s
            result["unrestricted_amplification"]=win.amplification
            result["growth_rate_s"]=NaN;result["amplification"]=NaN
            result["reason"]="unrestricted dominant tangent direction violates actual state bounds in both signs; an admissible perturbation metric has not been established"
        end
    end
    if hasproperty(win,:feasible_witness) && win.feasible_witness!==nothing
        witness=win.feasible_witness
        if get(witness,"status","")=="verified_linearized_feasible_witness" && haskey(witness,"sample_state_directions")
            result["feasible_source_decomposition"]=try
                _native_feasible_source_decomposition(candidate,samples,witness,plan)
            catch err
                Dict{String,Any}("status"=>"unknown","reason"=>sprint(showerror,err))
            end
            # If source decomposition could not be completed, retain the
            # already verified direction so the actual saved trajectory can
            # be reassessed without rebuilding the entire window tangent.
            if !collect_mode_evidence && get(result["feasible_source_decomposition"],"status","")=="computed"
                for key in ("sample_state_directions","state_reference_scales","actual_sample_times_s");pop!(witness,key,nothing);end
            end
        end
        result["feasible_tangent_witness"]=witness
    end
    result
end
