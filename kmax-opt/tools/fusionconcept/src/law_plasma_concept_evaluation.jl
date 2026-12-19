const CONCEPT_CONSERVATION_LIMIT=1e-6
const SOFT_CONCEPT_SCREENS=("mirror_interchange","frc_tilt","frc_rotation","frc_kinetic_tilt",
    "frc_diamagnetic_rotation","partially_detached_target_load","divertor_peak_heat_flux",
    "divertor_detachment_temperature")
const CONCEPT_NUCLEAR_SCREENS=("neutron_wall_load","helium_ash_dilution","tritium_breeding_ratio")

struct ConceptStepBudgetExceeded <: Exception end
Base.showerror(io::IO,::ConceptStepBudgetExceeded)=print(io,"candidate implicit step-attempt budget exhausted")
struct ConceptDeadlineExceeded <: Exception end
Base.showerror(io::IO,::ConceptDeadlineExceeded)=print(io,"candidate wall-clock limit reached")

function classify_concept_error(err)
    status=if err isa ConceptStepBudgetExceeded
        "candidate_budget_exhausted"
    elseif err isa ConceptDeadlineExceeded
        "candidate_timeout"
    elseif err isa SemanticAssemblyError && err.code=="unphysical_open_reservoir"
        err.code
    elseif err isa DomainError || (err isa SemanticAssemblyError && err.code in
            ("closure_domain_uncovered","closure_domain_exit","model_error_domain_exit"))
        "outside_applicability"
    else
        "invalid_candidate"
    end
    (;status,reason=sprint(showerror,err))
end

finite_concept_value(x)=x isa Real && !(x isa Bool) && isfinite(x)

function concept_conservation(report)
    energy=report["system_energy"]
    get(report,"status","")=="computed" && get(energy,"status","")=="computed" ||
        return (;window=Inf,inventory=Inf,step_inventory=Inf)
    scale=energy["balance_scale_J"]
    window=scale>0 ? abs(energy["balance_defect_J"])/scale : Inf
    rows=values(report["independent_balances"])
    inventory=maximum(row->get(row,"relative_defect",Inf),rows;init=0.0)
    step_inventory=maximum(rows;init=0.0) do row
        maximum(c->c["relative_defect"],get(row,"accepted_step_balances",[]);init=0.0)
    end
    (;window,inventory,step_inventory)
end

function concept_steady_balance_refinement(compilation,dt)
    contributions=Dict{String,Vector{String}}()
    for (_,entry) in sort!(collect(compilation.source_map["contributions"]);by=first)
        sid=entry["store_id"]
        compilation.model.stores[sid].state_role=="differential" || continue
        push!(get!(() -> String[],contributions,sid),entry["operator"])
    end
    stores=compilation.source_map["stores"]
    function refine(ev)
        scales=Dict{String,Vector{Float64}}()
        balance_defect=0.0
        for (sid,operators) in contributions
            equation=stores[sid]["residual_equation"]
            raw=ev.residual_by_equation[equation]
            residual=raw isa Real ? (raw,) : vec(raw)
            gross=zeros(length(residual))
            for id in operators
                raw_rate=ev.operator_traces[id]["root"]
                rate=raw_rate isa Real ? (raw_rate,) : vec(raw_rate)
                gross .+= abs.(rate)
            end
            # Apply the inventory ledger's absolute floor in rate units.
            floor_rate=compilation.model.stores[sid].reference_scale*1e-12/dt
            imbalance=abs.(residual)./max.(gross,floor_rate)
            balance_defect=max(balance_defect,maximum(imbalance))
            if any(>(1e-8),imbalance)
                # A maximum finite bound leaves an already resolved row scale unchanged.
                scales[equation]=[defect>1e-8 ? (g>0 ? g : floor_rate) : floatmax(Float64)
                    for (defect,g) in zip(imbalance,gross)]
            end
        end
        (;refined=isempty(scales),scales,balance_defect)
    end
end

function concept_state_layout(index)
    discovery_contract_digest(Dict("blocks"=>[Dict("id"=>b.operator_id,"role"=>string(b.role),
        "unit"=>b.unit,"shape"=>string(b.shape),"dimensions"=>b.template isa AbstractArray ? collect(size(b.template)) : Int[],
        "values"=>[first(b.value_range),last(b.value_range)],"rates"=>b.rate_range===nothing ? Int[] :
            [first(b.rate_range),last(b.rate_range)]) for b in index.blocks]))
end

function compatible_support_start(saved,index,layout,period)
    saved isa AbstractDict && get(saved,"state_layout_sha256",nothing)==layout || return false
    state=get(saved,"state",nothing)
    state isa AbstractVector && length(state)==index.unknown_count && all(finite_concept_value,state) || return false
    all(b->all(b.lower_bound .<= view(state,b.value_range) .<= b.upper_bound),index.blocks) || return false
    grid=get(saved,"phase_grid_s",nothing)
    period===nothing && return grid===nothing
    grid isa AbstractVector && !isempty(grid) && all(finite_concept_value,grid) &&
        all(>(0),diff([0.0;grid])) && last(grid)==period
end

function solve_concept_support(cfg,task,radial;prepared=nothing,attempts=Ref(0),supports_remaining=1,compiled_supports=nothing,
        error_sample=Dict{String,Float64}(),nominal_state=nothing,nominal_grid=nothing,nominal_mean=nothing,
        reserve_pulse_step=nothing,check_deadline=()->nothing,jacobian_workers=1,record_start=false,replay_start=nothing,
        replay_used=nothing)
    check_deadline()
    scenario=merge(CONCEPT_NOMINAL,Dict("radial"=>radial,"ash_confinement_ratio"=>8.0+2sign(radial-1)))
    reference=prepared===nothing ? Ref{Any}() : Ref{Any}(prepared.prepared_geometry)
    module_ids=Set(String(e["id"]) for e in get(cfg,"mechanism_modules",[]))
    module_sample=Dict(k=>v for (k,v) in error_sample if k in module_ids)
    perturbed_module=any(!iszero,values(module_sample))
    if prepared!==nothing && radial==1 && !perturbed_module
        geometry,compilation=prepared.geometry,prepared.compilation
    else
        build()=begin
            data,geometry=concept_shell_input(cfg,scenario;geometry_reference=reference,module_error_sample=module_sample)
            (geometry,compile_plasma_concept(data))
        end
        geometry,compilation=compiled_supports===nothing || perturbed_module ? build() : get!(build,compiled_supports,radial)
    end
    if !isempty(error_sample)
        errors=concept_process_errors(compilation;sampled_only=true)
        process_sample=Dict(k=>v for (k,v) in error_sample if k ∉ module_ids)
        Set(keys(process_sample))==Set(e["factor"] for e in values(errors)) &&
            Set(keys(module_sample))==module_ids ||
            throw(ArgumentError("process-error sample must bind every active model card factor"))
        isempty(errors) || (compilation=Accounting._compile_process_error_sample(compilation,errors,process_sample))
    end
    candidate=compilation.candidate
    plan=build_execution_plan(candidate)
    tol=1e-10
    # Pressure-driven safety profiles in the heat law remain active in trials.
    # Full traced MHD observations are recovered at the accepted steady state.
    mathematical_trial=haskey(cfg["geometry"],"toroidal_equilibrium")
    initial_attempts=attempts[]
    pulsed=haskey(cfg,"radial_dynamics")
    layout=record_start || replay_start!==nothing ? concept_state_layout(plan.state_index) : ""
    period=pulsed ? last(compilation.model.physical_task["cycle_evaluation"]["phase_edges_s"]) : nothing
    replayed_start=compatible_support_start(replay_start,plan.state_index,layout,period)
    replay_used===nothing || (replay_used[]=replayed_start)
    if replayed_start
        # This is the preceding library's root for this exact support. The new
        # compilation still solves the root or periodic map and audits every step.
        nominal_state=Float64.(replay_start["state"])
        nominal_grid=pulsed ? Float64.(replay_start["phase_grid_s"]) : nothing
        nominal_mean=nothing
    end
    attempt_limit=pulsed ? task.max_pulse_step_attempts : task.max_step_attempts
    function progress(event)
        check_deadline()
        event.event in (:physical_step_search_started,:time_error_estimator_step_started) || return
        attempts[]<attempt_limit || throw(ConceptStepBudgetExceeded())
        reserve_pulse_step===nothing || reserve_pulse_step()
        attempts[]+=1
    end
    if pulsed
        cfg["radial_dynamics"]["cycles"]<=(attempt_limit-attempts[])÷4 ||
            throw(ConceptStepBudgetExceeded())
        preparation=solve_concept_pulse(compilation,plan,cfg,scenario;nominal_state,nominal_grid,nominal_mean,tol,
            max_iterations=task.max_iterations,progress,check_deadline)
        preparation.solved===nothing && return (;status="solve_failed",reason=preparation.reason,
            preparation_iterations=preparation.iterations,step_attempts=attempts[]-initial_attempts)
        nominal_start=nominal_retry=false
        warm_steps=warm_attempts=0
        cold_status="periodic_shooting"
        start,solved=preparation.start,preparation.solved
        equilibrium=start
    else
        search_refinement=concept_steady_balance_refinement(compilation,task.step_s)
        function steady_from(y0)
            check_deadline()
            solve_steady(candidate;plan,y0,tolerance=tol,max_iterations=task.max_iterations,
                mathematical_trial,jacobian_workers,search_refinement,
                on_accepted_iteration=(_...)->check_deadline())
        end
        nominal_start=(task.require_engineering_bounds || replayed_start) && nominal_state!==nothing
        nominal_trial=nominal_start ? steady_from(nominal_state) : nothing
        cold_trial=nominal_trial!==nothing && nominal_trial.status==:converged ? nothing :
            steady_from(initial_state(candidate))
        cold_status=cold_trial===nothing ? "not_attempted" : string(cold_trial.status)
        equilibrium=cold_trial===nothing ? nominal_trial : cold_trial
        nominal_retry=nominal_state!==nothing && nominal_trial===nothing &&
            cold_trial!==nothing && cold_trial.status!=:converged
        continuation=nominal_retry ? steady_from(nominal_state) : nominal_trial
        use_nominal_fallback=continuation!==nothing && (continuation.status==:converged ||
            continuation.residual_norm<equilibrium.residual_norm)
        if use_nominal_fallback
            # The nominal state supplies an initial guess for this support only.
            # The changed equations still require an independently converged root.
            equilibrium=continuation
        end
        warm_steps=0
        warm_attempts=0
        if equilibrium.status in (:iteration_limit,:line_search_failed,:out_of_domain,:linear_solve_failed)
            # Reserve at least the standard audit window for this and later supports.
            audit_steps=ceil(Int,task.duration_s/task.step_s)
            warm_limit=min(6,task.max_step_attempts-initial_attempts-supports_remaining*audit_steps)
            y=use_nominal_fallback ? copy(nominal_state) : initial_state(candidate)
            t=0.0
            function warm_progress(event)
                event.event==:physical_step_search_started || return
                attempts[]-initial_attempts<warm_limit || throw(ConceptStepBudgetExceeded())
                progress(event)
            end
            function accepted(history,state,time)
                warm_steps+=1
                y,t=state,time
            end
            # Continue at the last pseudo-time step size if the ramp reaches
            # its plateau before the reserved warm budget is exhausted.
            for i in 1:warm_limit
                attempts[]-initial_attempts<warm_limit || break
                dt=10.0^min(i-1,3)*task.step_s
                warmed=try
                    solve_trajectory(candidate;plan,y0=y,start_time=t,dt,end_time=t+dt,
                        tolerance=tol,max_iterations=min(12,task.max_iterations),adaptive=true,
                        on_search_progress=warm_progress,on_accepted_step=accepted)
                catch err
                    err isa ConceptStepBudgetExceeded || rethrow()
                    nothing
                end
                if warm_steps>0 && (i>=3 || attempts[]-initial_attempts==warm_limit ||
                        warmed===nothing || warmed.status!=:converged)
                    equilibrium=steady_from(y)
                    equilibrium.status==:converged && break
                    # A feasible Newton iterate with a smaller scaled residual
                    # makes a better seed for the next pseudo-time step.
                    if equilibrium.status==:iteration_limit &&
                            equilibrium.residual_norm<first(equilibrium.trace).residual_norm
                        y=equilibrium.y
                    end
                end
                (warmed===nothing || warmed.status!=:converged) && break
            end
            warm_attempts=attempts[]-initial_attempts
        end
        equilibrium.status==:converged || return (;status="solve_failed",
            reason=something(equilibrium.failure,"steady solve failed"),iterations=equilibrium.iterations,
            scaled_residual=equilibrium.residual_norm,cold_status,nominal_start,nominal_retry,warm_steps,warm_attempts)
        start=equilibrium.evaluation
        solved=solve_trajectory(candidate;plan,y0=equilibrium.y,dt=task.step_s,end_time=task.duration_s,
            tolerance=tol,max_iterations=task.max_iterations,adaptive=true,initial_evaluation=start,
            step_error_tolerance=1e-6,on_search_progress=progress)
    end
    solved.status==:converged && isapprox(solved.final_time,task.duration_s;rtol=1e-12,atol=0) ||
        return (;status="solve_failed",reason=something(solved.failure,"implicit trajectory did not reach the task endpoint"))
    trajectory=solved.trajectory
    report=evaluate(compilation,start,trajectory)
    check_deadline()
    g=cfg["geometry"]
    coil=reference[].coil
    vacuum=coil===nothing ? shell_vacuum_field(g,geometry) : coil.vacuum
    magnetic=[shell_magnetic_screen(g,geometry,s.operator_traces;vacuum)
        for s in [start;getproperty.(trajectory,:evaluation)]]
    traces=last(trajectory).evaluation.operator_traces
    function trace(id)
        op=candidate.operators["semantic_computed_"*id]
        traces[op.id][op.root]
    end
    keV=BENCHMARK_KB/(1000BENCHMARK_EV)
    temperatures=Dict("electron_keV"=>trace("electron_temperature").*keV,
        "ion_keV"=>trace("ion_temperature").*keV)
    alpha_groups=["alpha_energy","ripple_trapped_alpha","open_loss_cone_alpha"]
    for op in values(candidate.operators)
        id=String(get(op.metadata,"semantic_id",""))
        endswith(id,"_nuclide_4_2_energy_to_electron") && push!(alpha_groups,chopsuffix(id,"_to_electron"))
    end
    alpha_W=sum((dot(geometry.volumes_m3,trace(group*"_to_"*species))
        for group in alpha_groups for species in ("electron","ion")
        if haskey(traces,"semantic_computed_"*group*"_to_"*species));init=0.0)
    process=get(Dict("classical_shear"=>"shear_suppressed_diffusivity","critical_gradient"=>"critical_gradient_diffusivity"),
        get(cfg["transport"],"radial_model",""),"gyro_bohm_diffusivity")
    transport=Dict{String,Any}("diffusivity_m2_s"=>trace(process))
    for (id,key) in (("ripple_alpha_loss_power_density","ripple_alpha_loss_W"),
            ("axial_alpha_loss_power_density","axial_alpha_loss_W"),
            ("end_aperture_neutron_escape_power","neutron_end_escape_W"),
            ("winding_nuclear_heat_power","winding_nuclear_heat_W"))
        haskey(traces,"semantic_computed_"*id) || continue
        transport[key]=dot(geometry.volumes_m3,trace(id))
    end
    export_profiles=Dict("shell_edges_m"=>geometry.edges,"pressure_Pa"=>trace("total_kinetic_pressure"),
        "electron_density_m3"=>trace("electron_density"))
    sol=Dict{String,Any}()
    if haskey(traces,"semantic_computed_two_zone_sol_radiation_fraction")
        readings=traces["semantic_computed_two_zone_sol_state"]
        sol=Dict(k[5:end]=>v for (k,v) in readings if startswith(k,"out."))
        sol["radiated_fraction"]=trace("bounded_sol_radiation_fraction")
        sol["peak_heat_flux_W_m2"]=trace("sol_target_total_heat_flux")
        exhaust=cfg["transport"]["bulk"]=="closed_field_core" ? "target_radial_power" : "axial_collector_power"
        sol["exhaust_power_W"]=trace(exhaust)
    end
    if coil!==nothing
        transport["vacuum_field_T"]=coil.local_field
        if !isempty(coil.ratios)
            transport["mirror_ratios"]=coil.ratios
            transport["curvature_weights"]=coil.curvature
            transport["end_particle_frequency_per_s"]=trace("end_particle_frequency")
        end
    end
    balance=concept_conservation(report)
    energy=report["system_energy"]
    q=get(energy,"fusion_q",Dict())
    engineering=get(energy,"Q_eng",Dict())
    if pulsed
        samples=[start;getproperty.(trajectory,:evaluation)]
        path(id)=[s.operator_traces["semantic_computed_"*id][candidate.operators["semantic_computed_"*id].root]
            for s in samples]
        radii=path("radial_radius")
        span=maximum(radii)-minimum(radii)
        radius_ref=compilation.model.parameters["radial_reference_radius"].value
        volumes=geometry.volumes_m3
        volume=sum(volumes)
        average(values)=dot(volumes,values)/volume
        pressure_work=[dot(volumes,e.+i) for (e,i) in zip(path("radial_electron_pdv"),path("radial_ion_pdv"))]
        transport["radius_m"]=radii
        transport["radius_reference_m"]=radius_ref
        transport["radius_span_m"]=span
        transport["relative_radius_span"]=span/radius_ref
        transport["step_method"]=report["step_method"]
        volume_ratio=path("radial_volume_ratio")
        transport["plasma_volume_range_m3"]=collect(extrema(volume.*volume_ratio))
        transport["electron_density_range_m3"]=collect(extrema(average.(path("electron_number_physical_density"))))
        transport["electron_temperature_range_keV"]=collect(extrema(keV.*average.(path("electron_temperature"))))
        transport["ion_temperature_range_keV"]=collect(extrema(keV.*average.(path("ion_temperature"))))
        transport["radial_pressure_work_range_W"]=collect(extrema(pressure_work))
        if haskey(traces,"semantic_computed_radial_axial_energy")
            field=sqrt.(2BENCHMARK_MU0.*path("radial_axial_energy")./(volume.*volume_ratio))
            transport["axial_magnetic_field_range_T"]=collect(extrema(field))
        end
        if haskey(traces,"semantic_computed_radial_circuit_current")
            transport["coaxial_current_range_A"]=collect(extrema(path("radial_circuit_current")))
            transport["coaxial_voltage_range_V"]=collect(extrema(path("radial_drive_voltage")))
        end
        transport["cycle_status"]=get(get(report,"cycle",Dict()),"status","unknown")
        transport["cycle"]=report["cycle"]
        transport["preparation_iterations"]=preparation.iterations
        transport["cycle_Q_sci"]=q
        transport["cycle_Q_eng"]=engineering
    end
    metered=Dict("fusion_yield_J"=>get(q,"fusion_yield_J","unknown"),
        "plasma_drive_J"=>get(q,"external_drive_J","unknown"),
        "auxiliary_draw_J"=>get(engineering,"auxiliary_draw_J","unknown"),
        "gross_electric_output_J"=>get(engineering,"gross_electric_output_J","unknown"),
        "recirculating_input_J"=>get(engineering,"recirculating_input_J","unknown"))
    state=copy(equilibrium.y)
    solver_start=if record_start
        saved=Dict{String,Any}("state_layout_sha256"=>layout,"state"=>state)
        pulsed && (saved["phase_grid_s"]=preparation.grid)
        saved
    end
    (;status="computed",report,magnetic,residual=maximum(balance),balance,temperatures,alpha_W,transport,metered,
        equilibrium=export_profiles,equilibrium_state=state,solver_start,replayed_start,sol,
        phase_grid=pulsed ? preparation.grid : nothing,
        phase_mean=pulsed ? preparation.mean_state : nothing,
        steady_residual=pulsed ? "not_requested" : equilibrium.residual_norm,step_count=length(trajectory),step_attempts=attempts[]-initial_attempts,
        cold_status,nominal_start,nominal_retry,warm_steps,warm_attempts)
end

function unresolved_concept_process_gaps(report)
    filter(kv->!(last(kv) isa AbstractDict && get(last(kv),"status","")=="resolved"),
        get(report,"process_model_gaps",Dict{String,Any}()))
end

function concept_hard_reasons(support)
    support.status=="computed" || return [support.status]
    report=support.report
    energy=report["system_energy"]
    reasons=String[]
    support.residual<CONCEPT_CONSERVATION_LIMIT || push!(reasons,"conservation")
    get(energy,"conservation_admission","")=="unphysical_open_reservoir" &&
        push!(reasons,"unphysical_open_reservoir")
    all(r->get(r,"status","")=="computed",support.magnetic) || push!(reasons,"no_normal_magnetic_equilibrium")
    regime=get(energy,"operating_regime","unverified")
    regime in ("steady","closed_cycle") || push!(reasons,regime)
    get(report,"physical_constraint_status","")=="outside_applicability" && push!(reasons,"outside_applicability")
    get(report,"model_applicability_status","") in ("violated","outside_applicability","outside_executable_declared_domains") &&
        push!(reasons,"outside_applicability")
    get(report,"model_applicability_status","unknown")=="unknown" &&
        push!(reasons,"model_applicability_unresolved")
    get(get(get(report,"capabilities",Dict()),"full_evaluation",Dict()),"status","")=="computed_for_declared_task" ||
        push!(reasons,"full_evaluation_unresolved")
    isempty(unresolved_concept_process_gaps(report)) || push!(reasons,"process_model_gaps_unresolved")
    unique!(reasons)
end

const CONCEPT_A_ONLY_REASONS=("model_applicability_unresolved","full_evaluation_unresolved","process_model_gaps_unresolved")

function concept_bucket(reasons,constraints,gains,_novelty=0.0)
    all(in(CONCEPT_A_ONLY_REASONS),reasons) || return "hard_reject"
    rows=collect(pairs(constraints))
    any(id->haskey(constraints,id) && constraints[id]["status"]!="met",CONCEPT_NUCLEAR_SCREENS) &&
        return "outside_frontiers"
    violations=[id for (id,r) in rows if r["status"]=="not_met"]
    unresolved=any(r["status"]=="unknown" for (_,r) in rows)
    bounded=all(finite_concept_value,(gains["Q_sci_lower"],gains["Q_eng_lower"],gains["E_net_adj"]))
    bounded || return "outside_frontiers"
    if isempty(reasons) && isempty(violations) && !unresolved
        return "A"
    end
    promising=(gains["Q_sci_lower"]>=1 && gains["Q_eng_lower"]> -1) || gains["Q_eng_lower"]>0
    !isempty(violations) && all(in(SOFT_CONCEPT_SCREENS),violations) && promising ? "B" : "outside_frontiers"
end

function concept_host_encloses_card_error(compilation,operator,error)
    get(error,"reuses_host_observation_band",false)===true || return false
    # Only leaf operators can reuse a comparison interval. A path into
    # another executable operator requires coupled sensitivity trajectories.
    any(edge->edge.source.operator==operator,compilation.candidate.connections) && return false
    observations=get(compilation.model.physical_task,"physical_observations",Dict())
    roles=[spec for spec in values(observations) if Accounting._physical_observation_operator(compilation,spec)==operator]
    !isempty(roles) && all(roles) do spec
        band=get(spec,"uncertainty",Dict())
        get(band,"effect","")=="relative_output" && band["lower"]<=error["lower"] &&
            band["upper"]>=error["upper"]
    end
end

function concept_process_errors(compilation;sampled_only=false)
    errors=Dict{String,Any}()
    for (id,op) in compilation.candidate.operators
        entry=get(IR.semantic_model_registry(),get(op.metadata,"semantic_formula",""),nothing)
        error=get(op.metadata,"semantic_model_error",Dict())
        selected_card=entry!==nothing && !isempty(entry.card_digest)
        (selected_card || get(error,"propagate_in_concept",false)===true) || continue
        get(error,"status","")=="bounded" || continue
        sampled_only && concept_host_encloses_card_error(compilation,id,error) && continue
        errors[id]=error
    end
    errors
end

function concept_support_factors(compilation)
    factors=Dict{String,Tuple{Float64,Float64}}()
    for error in values(merge(concept_process_errors(compilation;sampled_only=true),module_support_errors(compilation)))
        factor=error["factor"]
        bounds=(error["lower"],error["upper"])
        get(factors,factor,bounds)==bounds || throw(ArgumentError("inconsistent bounds for shared factor $factor"))
        factors[factor]=bounds
    end
    factors
end

concept_support_plan(compilation,task)=joint_concept_support_plan(task.radial_support,
    concept_support_factors(compilation);samples=task.joint_support_samples)

concept_sampling_mode(factors;samples=0)=length(factors)<=3 ? "full_corners" :
    (samples>0 ? "signed_corners_and_latin_hypercube" : "signed_worst_corners")

function joint_concept_support_plan(radial_support,factors;samples::Int=0)
    samples>=0 || throw(ArgumentError("joint support sample count must be nonnegative"))
    plan=[(;radial,error_sample=Dict{String,Float64}()) for radial in radial_support]
    ordered=sort!(collect(keys(factors)))
    isempty(ordered) && return plan
    if length(ordered)<=3
        for corner in Iterators.product((factors[f] for f in ordered)...), radial in unique(extrema(radial_support))
            push!(plan,(;radial,error_sample=Dict{String,Float64}(zip(ordered,corner))))
        end
    else
        for factor in ordered, endpoint in factors[factor]
            sample=Dict(f=>0.0 for f in ordered)
            sample[factor]=endpoint
            push!(plan,(;radial=first(radial_support),error_sample=sample))
        end
        if samples>0
            rng=Xoshiro(0x4c35535550504f52)
            strata=[randperm(rng,samples) for _ in ordered]
            for i in 1:samples
                radial=radial_support[mod1(i,length(radial_support))]
                sample=Dict(name=>begin
                    lo,hi=factors[name]
                    lo+(hi-lo)*(strata[j][i]-0.5)/samples
                end for (j,name) in enumerate(ordered))
                push!(plan,(;radial,error_sample=sample))
            end
        end
    end
    plan
end

function concept_support_objectives(s)
    energy=s.report["system_energy"]
    normalized=Float64[]
    for row in values(s.report["physical_constraints"])
        margin=get(row,"margin_lower",get(row,"margin",nothing))
        value,threshold=get(row,"worst_value",nothing),get(row,"threshold",nothing)
        all(finite_concept_value,(margin,value,threshold)) || continue
        push!(normalized,margin/max(abs(value),abs(threshold),eps()))
    end
    (get(energy,"Q_sci_lower","unknown"),get(energy,"Q_eng_lower","unknown"),
        get(energy,"E_net_adj","unknown"),isempty(normalized) ? "unknown" : minimum(normalized))
end

function signed_concept_corners(radial_support,factors,objectives)
    names=sort!(collect(keys(factors)))
    radial_ends=findall(in(extrema(radial_support)),radial_support)
    corners=NamedTuple{(:radial,:error_sample),Tuple{Float64,Dict{String,Float64}}}[]
    for metric in eachindex(first(objectives))
        score(i)=finite_concept_value(objectives[i][metric]) ? objectives[i][metric] : Inf
        radial=radial_support[argmin(score,radial_ends)]
        sample=Dict(name=>begin
            lo,hi=factors[name]
            start=length(radial_support)+2i-1
            score(start)<=score(start+1) ? lo : hi
        end for (i,name) in enumerate(names))
        push!(corners,(;radial,error_sample=sample))
    end
    unique(corners)
end

function nearest_concept_support(spec,plan,results,previous)
    isempty(previous) && return isempty(results) ? nothing : first(results)
    function distance(i)
        sample=plan[i].error_sample
        sum(name->abs2(spec.error_sample[name]-get(sample,name,0.0)),keys(spec.error_sample);init=0.0)
    end
    results[argmin(distance,previous)]
end

function concept_support(concept,task,plan;check_deadline,factors=Dict(),jacobian_workers=1,record_starts=false,replay_source=nothing)
    attempts=Ref(0)
    results=NamedTuple[]
    adaptive=length(factors)>3
    remaining_corners=adaptive ? 4 : 0
    # Card-error corners share the same unsampled radial graph. Each corner
    # applies its own operator variant and executes an independent solve.
    compiled_supports=Dict{Float64,Tuple{ShellGeometry,SemanticCompilation}}()
    function assess_support(i,spec,nominal;local_attempts=attempts,local_compiled=compiled_supports,reserve_pulse_step=nothing)
        hint=nothing
        if replay_source!==nothing
            for (prior,receipt) in zip(get(replay_source,"support_plan",[]),get(replay_source,"support",[]))
                if receipt["status"]=="computed" && prior["radial"]==spec.radial && prior["error_sample"]==spec.error_sample
                    hint=get(receipt,"solver_start",nothing)
                    break
                end
            end
        end
        used=Ref(false)
        run_support(start)=try
            solve_concept_support(concept.config,task,spec.radial;prepared=concept,attempts=local_attempts,
                supports_remaining=length(plan)-i+1+remaining_corners,spec.error_sample,compiled_supports=local_compiled,
                nominal_state=nominal===nothing ? nothing : nominal.equilibrium_state,
                nominal_grid=nominal===nothing ? nothing : nominal.phase_grid,
                nominal_mean=nominal===nothing ? nothing : nominal.phase_mean,reserve_pulse_step,check_deadline,jacobian_workers,
                record_start=record_starts,replay_start=start,replay_used=used)
        catch err
            err isa Union{ConceptStepBudgetExceeded,ConceptDeadlineExceeded,SemanticAssemblyError,ArgumentError,DomainError,DimensionMismatch} || rethrow()
            classify_concept_error(err)
        end
        result=run_support(hint)
        if used[] && result.status in ("solve_failed","outside_applicability","invalid_candidate")
            return run_support(nothing)
        end
        result
    end
    radial=get(concept.config,"radial_dynamics",nothing)
    converged=Dict{Float64,Vector{Int}}()
    function start_for(spec)
        radial!==nothing && return isempty(results) ? nothing : first(results)
        nearest_concept_support(spec,plan,results,get!(Vector{Int},converged,spec.radial))
    end
    parallel=Threads.nthreads()>1 && length(plan)==3 && all(s->isempty(s.error_sample),plan) &&
        radial!==nothing && concept_pulse_step_method(radial)===:implicit_trapezoid
    for (i,spec) in enumerate(plan)
        result=assess_support(i,spec,start_for(spec))
        push!(results,result)
        # A failed solve already excludes the candidate. Save its evidence and
        # leave the remaining scenarios unevaluated to spend the budget on viable designs.
        result.status=="computed" || break
        radial===nothing && push!(converged[spec.radial],i)
        if i==1 && parallel
            # The remaining radial graphs are independent and retain one shared attempt cap.
            budget_lock=ReentrantLock()
            reserve()=lock(budget_lock) do
                attempts[]<task.max_pulse_step_attempts || throw(ConceptStepBudgetExceeded())
                attempts[]+=1
            end
            context=current_registry_context()
            pending=map(2:3) do j
                Threads.@spawn with_registry_context(context) do
                    with_shell_geometry_cache() do
                        assess_support(j,plan[j],result;local_attempts=Ref(0),local_compiled=nothing,reserve_pulse_step=reserve)
                    end
                end
            end
            append!(results,fetch.(pending))
            break
        end
    end
    if adaptive && length(results)==length(plan) && all(r->r.status=="computed",results)
        start=length(plan)
        append!(plan,signed_concept_corners(task.radial_support,factors,concept_support_objectives.(results)))
        remaining_corners=0
        for i in start+1:length(plan)
            spec=plan[i]
            result=assess_support(i,spec,start_for(spec))
            push!(results,result)
            result.status=="computed" || break
            radial===nothing && push!(converged[spec.radial],i)
        end
    end
    results
end
