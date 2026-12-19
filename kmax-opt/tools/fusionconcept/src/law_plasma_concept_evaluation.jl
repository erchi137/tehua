const CONCEPT_CONSERVATION_LIMIT=1e-6
const SOFT_CONCEPT_SCREENS=("mirror_interchange","frc_tilt","frc_rotation","frc_kinetic_tilt",
    "frc_diamagnetic_rotation","partially_detached_target_load","divertor_peak_heat_flux",
    "divertor_detachment_temperature")
const CONCEPT_NUCLEAR_SCREENS=("neutron_wall_load","helium_ash_dilution","tritium_breeding_ratio")

function sol_rejected_trials(trace)
    reasons=String[]
    for entry in Iterators.reverse(trace)
        entry.event==:backtrack || break
        reason=entry.reason
        if occursin("SOL sheath floor",reason) || occursin("no stable two-zone exhaust",reason) ||
                occursin("selected SOL split leaves",reason) || occursin("two-zone branch refinement failed",reason)
            push!(reasons,reason)
        end
    end
    reverse!(reasons)
end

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

# A finite material reference is not an inexhaustible steady source. Its
# own rate equals the paired nuclear transfer. Requiring that rate to
# vanish at the initial point would suppress the measured reaction.
function finite_reaction_window(compilation,cfg,duration)
    contract=get(compilation.model.physical_task,"system_energy_contract",Dict())
    isempty(get(contract,"non_fusion_reaction_reservoirs",Dict())) && return false
    offsets=Accounting._sem_energy_inventory_offsets(compilation,contract,contract["inventory_owners"])
    Accounting._sem_reaction_reservoirs(compilation.model,contract,offsets)
    response=get(get(cfg["geometry"],"neutron_transport",Dict()),"dt_finite_burn_source",nothing)
    response===nothing && throw(ArgumentError("reaction reservoir requires a measured source window"))
    span=response["duration_s"]
    duration<=span || isapprox(duration,span;rtol=1e-12,atol=0.) ||
        throw(DomainError(duration,"requested duty exceeds the measured neutron response window"))
    true
end

# Absolute-time forcing and depletable source inventories define an
# initial-value problem. A stationary root would replace the specified
# inventories and discard the startup history before the first measurement.
function finite_drive_window(cfg)
    gas=get(get(cfg,"dt_fuel",Dict()),"external_SOL_neutral_source",Dict())
    beam=get(cfg,"beam",Dict())
    get(gas,"model","")=="finite_neutral_inventory" ||
        get(beam,"kinetic_capture","")=="ray_attenuated_beam" ||
        any(d->haskey(d,"startup_s") || haskey(d,"shutdown_s"),
            (get(cfg,"rf",Dict()),get(cfg,"end_rf",Dict()),beam,gas))
end

# Opt-in audit events. Independent files prevent concurrent JSON/TOML
# fragments from different workers or tasks from sharing a write.
function concept_execution_event(event,cfg,task;radial=nothing,status=nothing)
    directory=get(ENV,"FUSIONCONCEPT_DISCOVERY_TRACE","")
    isempty(directory) && return
    item=Dict{String,Any}("event"=>event,"pid"=>getpid(),"thread"=>Threads.threadid(),
        "clock_ns"=>string(time_ns()),"case"=>get(get(cfg,"case",Dict()),"id",""),
        "task"=>concept_task_digest(task,cfg),"physical_input"=>hifi_physical_digest(cfg))
    radial===nothing || (item["radial"]=radial)
    status===nothing || (item["status"]=status)
    path,io=mktemp(directory;cleanup=false)
    try
        TOML.print(io,item;sorted=true)
    finally
        close(io)
    end
    mv(path,path*".toml")
    nothing
end

function solve_concept_support(cfg,task,radial;prepared=nothing,attempts=Ref(0),supports_remaining=1,compiled_supports=nothing,
        error_sample=Dict{String,Float64}(),nominal_state=nothing,nominal_grid=nothing,nominal_mean=nothing,
        reserve_pulse_step=nothing,check_deadline=()->nothing,jacobian_workers=1,record_start=false,replay_start=nothing,
        replay_used=nothing,revalidate_equilibrium_only=false,support_index=1)
    concept_execution_event("support",cfg,task;radial)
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
    fixed_cycle=pulsed ? nothing : get(compilation.model.physical_task,"cycle_evaluation",nothing)
    periodic=pulsed || fixed_cycle!==nothing
    finite_reaction=finite_reaction_window(compilation,cfg,task.duration_s)
    from_initial=fixed_cycle!==nothing || (!pulsed && (finite_reaction || finite_drive_window(cfg)))
    layout=record_start || replay_start!==nothing ? concept_state_layout(plan.state_index) : ""
    period=pulsed ? last(compilation.model.physical_task["cycle_evaluation"]["phase_edges_s"]) : nothing
    replayed_start=!from_initial && compatible_support_start(replay_start,plan.state_index,layout,period)
    replay_used===nothing || (replay_used[]=replayed_start)
    if replayed_start
        # This is the preceding library's root for this exact support. The new
        # compilation still solves the root or periodic map and audits every step.
        nominal_state=Float64.(replay_start["state"])
        nominal_grid=pulsed ? Float64.(replay_start["phase_grid_s"]) : nothing
        nominal_mean=nothing
    end
    attempt_limit=periodic ? task.max_pulse_step_attempts : task.max_step_attempts
    function progress(event)
        check_deadline()
        event.event in (:physical_step_search_started,:time_error_estimator_step_started) || return
        attempts[]<attempt_limit || throw(ConceptStepBudgetExceeded())
        reserve_pulse_step===nothing || reserve_pulse_step()
        attempts[]+=1
    end
    if from_initial
        stops=shell_drive_stops(cfg,0.,task.duration_s)
        if fixed_cycle!==nothing
            fixed_cycle["cycles"]<=(attempt_limit-attempts[])÷4 || throw(ConceptStepBudgetExceeded())
            append!(stops,shell_cycle_stops(fixed_cycle,task.duration_s))
            sort!(unique!(stops))
        end
        # Start from the specified inventories, even on a re-evaluation.
        # A non-periodic endpoint is an observation, not a warm start.
        equilibrium=Solvers.consistent_initialize(candidate,plan;time=0.,tolerance=tol,max_iterations=task.max_iterations)
        equilibrium.status==:converged || return (;status="solve_failed",
            reason=something(equilibrium.failure,"declared inventory initialization failed"))
        start=equilibrium.evaluation
        concept_execution_event("trajectory",cfg,task;radial)
        solved=solve_trajectory(candidate;plan,y0=equilibrium.y,dt=task.step_s,end_time=task.duration_s,
            tolerance=tol,max_iterations=task.max_iterations,adaptive=true,initial_evaluation=start,time_stops=stops,
            step_method=:implicit_trapezoid,step_error_tolerance=1e-6,on_search_progress=progress)
        nominal_start=nominal_retry=false
        warm_steps=warm_attempts=0
        cold_status=fixed_cycle!==nothing ? "declared_cycle_initial_state" :
            finite_reaction ? "declared_reaction_inventory" : "declared_drive_initial_state"
    elseif pulsed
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
            concept_execution_event("steady",cfg,task;radial)
            solve_steady(candidate;plan,y0,tolerance=tol,max_iterations=task.max_iterations,
                mathematical_trial,jacobian_workers,search_refinement,
                resolve_depletion=haskey(cfg,"sol_two_zone") &&
                    get(cfg["transport"],"end_loss_closure","gas_dynamic")=="gas_dynamic" &&
                    cfg["transport"]["bulk"] in ("gas_dynamic","open_shell_gas_dynamic"),
                on_accepted_iteration=(_...)->check_deadline())
        end
        nominal_start=(task.require_engineering_bounds || replayed_start) && nominal_state!==nothing
        nominal_trial=nominal_start ? steady_from(nominal_state) : nothing
        if revalidate_equilibrium_only && replayed_start && nominal_trial!==nothing &&
                nominal_trial.status==:converged
            # Sampling uses ports at the checkpoint equilibrium. Its accepted
            # trajectory is bound by the caller to this proposal and library.
            return (;status="equilibrium_revalidated",equilibrium_state=copy(nominal_trial.y),replayed_start,
                steady_residual=nominal_trial.residual_norm)
        end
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
            # Share the remaining attempts across supports, reserving an audit
            # trajectory for each. Adaptive retries count against the same budget.
            audit_steps=ceil(Int,task.duration_s/task.step_s)
            spare=max(0,task.max_step_attempts-initial_attempts-supports_remaining*audit_steps)
            warm_limit=max(min(6,spare),spare÷supports_remaining)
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
                    concept_execution_event("trajectory",cfg,task;radial)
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
            sol_rejected_trials=sol_rejected_trials(equilibrium.trace),
            scaled_residual=equilibrium.residual_norm,cold_status,nominal_start,nominal_retry,warm_steps,warm_attempts)
        start=equilibrium.evaluation
        concept_execution_event("trajectory",cfg,task;radial)
        solved=solve_trajectory(candidate;plan,y0=equilibrium.y,dt=task.step_s,end_time=task.duration_s,
            tolerance=tol,max_iterations=task.max_iterations,adaptive=true,initial_evaluation=start,
            step_error_tolerance=1e-6,on_search_progress=progress)
    end
    solved.status==:converged && isapprox(solved.final_time,task.duration_s;rtol=1e-12,atol=0) ||
        return (;status="solve_failed",reason=something(solved.failure,"implicit trajectory did not reach the task endpoint"))
    trajectory=solved.trajectory
    review=prepared===nothing ? nothing : get(prepared,:authenticated_hifi_review,nothing)
    # A signed full-window result requires a fresh tangent of the same
    # nominal solve. Diagnostic screening stays on its original budget.
    qualified=review!==nothing && review.roundtrip_passed && radial==1 && isempty(error_sample)
    report=evaluate(compilation,start,trajectory;stability_duration_s=qualified ? task.duration_s : nothing)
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
    if process=="shear_suppressed_diffusivity"
        transport["shear_evidence"]=shear_transport_observation(compilation,[start;getproperty.(trajectory,:evaluation)])
    end
    for (id,key) in (("ripple_alpha_loss_power_density","ripple_alpha_loss_W"),
            ("axial_alpha_loss_power_density","axial_alpha_loss_W"),
            ("end_aperture_neutron_escape_power","neutron_end_escape_W"),
            ("winding_nuclear_heat_power","winding_nuclear_heat_W"))
        haskey(traces,"semantic_computed_"*id) || continue
        transport[key]=dot(geometry.volumes_m3,trace(id))
    end
    # Keep signed outward power even when a loss-only boundary rejects
    # inward heat. The accounting decision remains with the full trajectory.
    if get(cfg["transport"],"outer","")=="conducting_reservoir"
        for species in ("electron","ion")
            id=species*"_edge_outflow"
            haskey(traces,"semantic_computed_"*id) || continue
            transport[species*"_radial_outward_W"]=dot(geometry.volumes_m3,trace(id))
            transport[species*"_edge_outflow_W_m3"]=trace(id)
        end
    end
    export_profiles=Dict("shell_edges_m"=>geometry.edges,"pressure_Pa"=>trace("total_kinetic_pressure"),
        "electron_density_m3"=>trace("electron_density"))
    sol=Dict{String,Any}()
    if haskey(traces,"semantic_computed_two_zone_sol_radiation_fraction")
        hydrogen=haskey(traces,"semantic_computed_two_zone_hydrogen_balance")
        readings=traces[hydrogen ? "semantic_computed_two_zone_hydrogen_balance" :
            "semantic_computed_two_zone_sol_state"]
        sol=Dict{String,Any}(k[5:end]=>v for (k,v) in readings if startswith(k,"out."))
        sol["radiated_fraction"]=trace(hydrogen ? "two_zone_sol_radiation_fraction" :
            "bounded_sol_radiation_fraction")
        if hydrogen
            sol["hydrogen_loss_fraction"]=trace("hydrogen_loss_fraction")
            # The sheath root infers an incoming ion rate. Compare it to
            # the actual D and T streams, not to a prescribed density or
            # a fresh copy of the recycled flux. Check the whole window.
            sol["hydrogen_stream_status"]="missing_end_particle_ports"
            radial=cfg["transport"]["bulk"]=="closed_field_core" &&
                haskey(cfg["sol_two_zone"],"recycling_fraction")
            stream=radial ? "_closed_exhaust" : "_end_particles"
            ids=map(k->"semantic_computed_"*k*stream,("deuterium","tritium"))
            if all(id->haskey(traces,id),ids) && !haskey(cfg,"radial_dynamics") &&
                    !haskey(shell_module_bindings(cfg),"charged_end_exhaust")
                function end_balance(ev)
                    rates=ev.operator_traces
                    actual=sum(dot(geometry.volumes_m3,rates[key][candidate.operators[key].root]) for key in ids)
                    required=rates["semantic_computed_two_zone_hydrogen_balance"]["out.hydrogen_required_upstream_s"]
                    all(x->isfinite(x) && x>=0,(actual,required)) ||
                        throw(DomainError((actual,required),"invalid SOL material boundary"))
                    scale=max(actual,required)
                    (;actual,required,defect=iszero(scale) ? 0.0 : abs(actual-required)/scale)
                end
                window=end_balance.([start;getproperty.(trajectory,:evaluation)])
                worst=argmax(x->x.defect,window)
                sol["hydrogen_supplied_upstream_s"]=last(window).actual
                sol["hydrogen_stream_defect"]=worst.defect
                sol["hydrogen_stream_status"]=worst.defect<CONCEPT_CONSERVATION_LIMIT ? "balanced" : "inconsistent"
                for species in ("electron","ion")
                    id=species*(radial ? "_radial_exhaust" : "_axial_outflow")
                    haskey(traces,"semantic_computed_"*id) &&
                        (sol[species*(radial ? "_radial_W" : "_axial_W")]=dot(geometry.volumes_m3,trace(id)))
                end
            end
        end
        sol["peak_heat_flux_W_m2"]=trace("sol_target_total_heat_flux")
        exhaust=cfg["transport"]["bulk"]=="closed_field_core" ? "target_radial_power" : "axial_collector_power"
        sol["exhaust_power_W"]=trace(exhaust)
        # Re-integrate the actual signed species sinks on the accepted
        # solver clock. Exhaust is an internal transfer, not another loss.
        # These rates are per reference volume, as in the inventory ledger.
        channels=hydrogen ? ("target_conduction","sol_radiation","hydrogen_power") :
            ("target_conduction","sol_radiation")
        ports=[species*"_"*k for species in ("electron","ion") for k in channels]
        function sink_powers(ev)
            function value(id)
                op=candidate.operators["semantic_computed_"*id]
                ev.operator_traces[op.id][op.root]
            end
            [Float64(value(exhaust)); [dot(geometry.volumes_m3,value(id)) for id in ports]]
        end
        previous=sink_powers(start)
        integrated=zeros(length(previous)); defect=0.; clock=start.time
        for step in trajectory
            endpoint=sink_powers(step.evaluation)
            power=step.step_method===:implicit_trapezoid ? (previous.+endpoint)./2 : endpoint
            interval=step.time-clock
            interval>0 || throw(ArgumentError("non-increasing SOL accounting clock"))
            integrated.+=interval.*power
            defect=max(defect,abs(first(power)-sum(@view power[2:end]))/max(sum(abs,power),floatmin(Float64)))
            previous=endpoint;clock=step.time
        end
        sol["port_integrals_J"]=Dict(k=>v for (k,v) in zip(["exhaust";ports],integrated))
        sol["port_duration_s"]=clock-start.time
        sol["maximum_port_split_defect"]=defect
    end
    if coil!==nothing
        transport["vacuum_field_T"]=coil.local_field
        if !isempty(coil.ratios)
            transport["mirror_ratios"]=coil.ratios
            transport["curvature_weights"]=coil.curvature
            if coil.flute_bounds!==nothing
                transport["curvature_envelope"]=Dict(string(k)=>v for (k,v) in pairs(coil.flute_bounds))
            end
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
    metered=Dict{String,Any}("fusion_yield_J"=>get(q,"fusion_yield_J","unknown"),
        "plasma_drive_J"=>get(q,"external_drive_J","unknown"),
        "auxiliary_draw_J"=>get(engineering,"auxiliary_draw_J","unknown"),
        "gross_electric_output_J"=>get(engineering,"gross_electric_output_J","unknown"),
        "recirculating_input_J"=>get(engineering,"recirculating_input_J","unknown"),
        "Q_eng_lower"=>get(engineering,"lower","unknown"),"Q_eng_upper"=>get(engineering,"upper","unknown"),
        "net_electric_lower_J"=>get(engineering,"net_electric_lower_J","unknown"),
        "net_electric_upper_J"=>get(engineering,"net_electric_upper_J","unknown"))
    if from_initial
        meter=Accounting.finite_electric_observation(report,compilation.model.physical_task)
        meter===nothing || (metered["finite_electric"]=meter)
        if finite_reaction
            stores=compilation.model.physical_task["system_energy_contract"]["non_fusion_reaction_reservoirs"]
            metered["material_inventory"]=Dict(id=>energy["inventories"][id] for id in keys(stores)
                if haskey(get(energy,"inventories",Dict()),id))
        end
    end
    state=copy(equilibrium.y)
    solver_start=if record_start && !from_initial
        saved=Dict{String,Any}("state_layout_sha256"=>layout,"state"=>state)
        pulsed && (saved["phase_grid_s"]=preparation.grid)
        saved
    end
    solved_point=Dict{String,Any}("index"=>support_index,"radial"=>radial,
        "error_sample"=>copy(error_sample),"task_sha256"=>concept_task_digest(task,cfg))
    (;status="computed",solved_point,report,magnetic,residual=maximum(balance),balance,temperatures,alpha_W,transport,metered,
        equilibrium=export_profiles,equilibrium_state=state,solver_start,replayed_start,sol,
        phase_grid=pulsed ? preparation.grid : nothing,
        phase_mean=pulsed ? preparation.mean_state : nothing,
        steady_residual=(periodic || from_initial) ? "not_requested" : equilibrium.residual_norm,step_count=length(trajectory),step_attempts=attempts[]-initial_attempts,
        cold_status,nominal_start,nominal_retry,warm_steps,warm_attempts)
end

const SHEAR_PROCESS_CATEGORY="shell_shear_suppressed_diffusivity"

# Bind the unsampled prediction and actual scaled output at every accepted
# time, including startup. Keep the original unmet contract in the report.
function shear_transport_observation(compilation,samples)
    entry=compilation.source_map["computed_processes"]["shear_suppressed_diffusivity"]
    digest=get(entry,"card_digest","")
    isempty(digest) && return Dict("status"=>"no_active_card")
    op=compilation.candidate.operators[entry["operator"]]
    error=op.metadata["semantic_model_error"]
    get(error,"verification_tier","")=="oracle_calibrated" &&
        get(error,"oracle_id","")=="l5_gyrokinetic_transport" ||
        return Dict("status"=>"unsupported_evidence","card_sha256"=>digest)
    # The reference author cannot substitute a different equilibrium or
    # nominal gradients for those actually used by the support trajectory.
    parameters=compilation.model.parameters
    rows=map(samples) do s
        sample=Dict{String,Any}("time_s"=>s.time,"state_sha256"=>discovery_contract_digest(Dict("state"=>s.y)),
            "prediction_m2_s"=>s.operator_traces[op.id]["root"],
            "applied_m2_s"=>s.operator_traces[op.id][op.root])
        inputs=Dict{String,Any}("state_sha256"=>sample["state_sha256"])
        for (k,id) in (("magnetic_shear","local_magnetic_shear"),("inverse_aspect_ratio","local_inverse_aspect_ratio"),
                ("R_over_LT","local_R_over_LT"),("R_over_Ln","local_R_over_Ln"),
                ("safety_factor","toroidal_safety_factor_profile"))
            key="semantic_computed_"*id
            haskey(s.operator_traces,key) || continue
            inputs[k]=s.operator_traces[key][compilation.candidate.operators[key].root]
        end
        if !haskey(inputs,"safety_factor") && haskey(parameters,"toroidal_vacuum_pitch_magnitude")
            inputs["safety_factor"]=parameters["toroidal_vacuum_pitch_magnitude"].value
        end
        haskey(parameters,"radial_shearing_rate") && (inputs["shear"]=parameters["radial_shearing_rate"].value)
        length(inputs)==7 && (sample["transport_inputs_sha256"]=discovery_contract_digest(inputs))
        sample
    end
    Dict{String,Any}("status"=>"numerical_only","card_sha256"=>digest,"card_id"=>entry["closure_id"],
        "oracle_sha256"=>error["oracle_sha256"],"lower"=>error["lower"],"upper"=>error["upper"],
        "observations"=>rows)
end

# The independent publisher pins the complete measurement including scope,
# point order, both physical components and their absolute error budgets.
function shear_reference_covers(ref,scope,observations,implementation,approved)
    discovery_contract_digest(ref) in approved && get(ref,"scope",nothing)==scope &&
        get(ref,"unit","")=="m^2/s" && get(ref,"covers_model_form",false)===true &&
        card_source(get(ref,"source","")) && card_text(get(ref,"uncertainty_basis","")) || return false
    hashes=(implementation,get(ref,"independent_implementation_sha256",""),get(ref,"independent_receipt_sha256",""))
    all(x->x isa String && occursin(r"^[0-9a-f]{64}$",x),hashes) && allunique(hashes) || return false
    rows=get(ref,"responses",nothing)
    rows isa AbstractVector && !isempty(rows) && length(rows)==length(observations) || return false
    for (obs,row) in zip(observations,rows)
        row isa AbstractDict && get(row,"observations_sha256","")==discovery_contract_digest(obs) || return false
        if haskey(ref,"external_benchmarks")
            points=get(row,"physical_inputs",nothing)
            points isa AbstractVector && length(points)==length(obs["observations"]) &&
                all(point isa AbstractDict && get(point,"state_sha256",nothing)==sample["state_sha256"] &&
                    discovery_contract_digest(point)==get(sample,"transport_inputs_sha256",nothing)
                    for (point,sample) in zip(points,obs["observations"])) || return false
            all(b->transport_reference_scope(points,b["domain"]),ref["external_benchmarks"]) || return false
        end
        prediction=reduce(vcat,[r["prediction_m2_s"] for r in obs["observations"]])
        components=[get(row,k,nothing) for k in ("gyrokinetic","neoclassical","gyrokinetic_error","neoclassical_error")]
        !isempty(prediction) && all(x->card_number(x) && x>0,prediction) &&
            all(v->v isa AbstractVector && length(v)==length(prediction) && all(card_number,v),components) &&
            all(v->all(>=(0),v),components[2:end]) || return false
        for (v,g,n,dg,dn) in zip(prediction,components...)
            # Triangle bound, no independence or cancellation assumption.
            lo,hi=(g+n-dg-dn)/v-1,(g+n+dg+dn)/v-1
            -.6<=obs["lower"]<=lo<=hi<=obs["upper"]<=.6 || return false
        end
    end
    true
end

function shear_transport_validation(concept,task,plan,supports)
    get(concept.config["transport"],"radial_model","")=="classical_shear" || return nothing
    result=Dict{String,Any}("status"=>"incomplete_support")
    length(supports)==length(plan)>0 && all(s->s.status=="computed",supports) || return result
    observations=[get(s.transport,"shear_evidence",Dict()) for s in supports]
    result["status"]="unverified_binding"
    mounted=loaded_model_cards()
    all(zip(supports,observations)) do (s,obs)
        get(obs,"status","")=="numerical_only" &&
            get(s.report,"model_applicability_status","")=="within_executable_declared_domains" &&
            get(mounted,obs["card_id"],nothing)==obs["card_sha256"] &&
            length(obs["observations"])==s.step_count+1
    end || return result
    shear_observation_review(concept.config,task,plan,observations)
end

function shear_observation_review(config,task,plan,observations)
    result=Dict{String,Any}()
    scope=Dict("concept_sha256"=>hifi_physical_digest(config),
        "mainline_task_sha256"=>concept_task_digest(task,config),
        "plan_sha256"=>discovery_contract_digest(Dict("supports"=>[
            Dict("radial"=>p.radial,"error_sample"=>p.error_sample) for p in plan])),
        "process"=>SHEAR_PROCESS_CATEGORY,"cards"=>[x["card_sha256"] for x in observations])
    result["scope"]=scope
    result["status"]="numerical_only"
    registry=TOML.parsefile(joinpath(@__DIR__,"..","models","oracles","registry.toml"))["l5_gyrokinetic_transport"]
    implementation=registry["code_sha256"]
    all(x->x["oracle_sha256"]==implementation,observations) || return merge(result,Dict("status"=>"stale_oracle"))
    approved=get(registry,"independent_enclosure_sha256",String[])
    isempty(approved) && return result
    registered_oracle_record("l5_gyrokinetic_transport")
    matching=filter(r->get(r,"kind",nothing)=="shear_transport_interval" &&
        get(r,"scope",nothing)==scope,get(registry,"independent_reference_intervals",Any[]))
    length(matching)==1 && shear_reference_covers(only(matching),scope,observations,implementation,approved) &&
        independent_originals_match(ORACLE_ORIGINALS_ROOT,"l5_gyrokinetic_transport",registry,
            only(matching),"shear_transport_interval") ||
        return result
    merge(result,Dict("status"=>"independently_enclosed","reference_sha256"=>discovery_contract_digest(only(matching))))
end

function unresolved_concept_process_gaps(report,covered=nothing)
    gaps=get(report,"process_model_gaps",Dict{String,Any}())
    covered===nothing ? gaps : filter(kv->first(kv)!=covered,gaps)
end

function concept_hard_reasons(support,covered=nothing)
    support.status=="computed" || return [support.status]
    report=support.report
    energy=report["system_energy"]
    reasons=String[]
    support.residual<CONCEPT_CONSERVATION_LIMIT || push!(reasons,"conservation")
    sol=get(support,:sol,Dict())
    if haskey(sol,"hydrogen_required_upstream_s")
        defect=get(sol,"hydrogen_stream_defect",nothing)
        finite_concept_value(defect) && 0<=defect<CONCEPT_CONSERVATION_LIMIT ||
            push!(reasons,"sol_hydrogen_particle_boundary")
    end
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
    isempty(unresolved_concept_process_gaps(report,covered)) || push!(reasons,"process_model_gaps_unresolved")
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

function concept_sampling_mode(factors;samples=0)
    length(factors)<=3 && return "full_corners"
    samples==0 && return "signed_worst_corners"
    length(factors)<=5 ? "full_corners_and_latin_hypercube" : "signed_triples_and_latin_hypercube"
end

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
            # Preserve the pilot/LHS prefix. Uniform rows cover equal signs.
            # Every pair of indices differs in some bit, giving both opposite signs.
            n=length(ordered)
            patterns=if n<=5
                [digits(mask;base=2,pad=n) for mask in 0:(2^n-1)]
            else
                rows=[zeros(Int,n),ones(Int,n)]
                for bit in 0:ndigits(n-1;base=2)-1
                    signs=[(j>>bit)&1 for j in 0:n-1]
                    push!(rows,signs,1 .- signs)
                end
                # Every nonuniform assignment to any triple has a
                # single minority sign. Include it and its complement.
                for i in 1:n
                    signs=Int.(collect(1:n).==i)
                    push!(rows,signs,1 .- signs)
                end
                unique(rows)
            end
            for pattern in patterns, radial in unique(extrema(radial_support))
                sample=Dict(f=>factors[f][1+pattern[j]] for (j,f) in enumerate(ordered))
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

function append_signed_concept_corners!(plan,radial,factors,pilot,samples)
    corners=signed_concept_corners(radial,factors,concept_support_objectives.(pilot))
    samples>0 && filter!(c->!(c in plan),corners)
    append!(plan,corners)
end

function nearest_concept_support(spec,plan,results,previous)
    isempty(previous) && return isempty(results) ? nothing : first(results)
    function distance(i)
        sample=plan[i].error_sample
        sum(name->abs2(spec.error_sample[name]-get(sample,name,0.0)),keys(spec.error_sample);init=0.0)
    end
    results[argmin(distance,previous)]
end

# Reserve one initial shot and the complete audit. Subsequent Newton
# shots, adaptive retries and warm starts spend the remaining allowance.
function concept_attempt_plan(concept,task,plan,factors)
    cfg=concept.config
    cycle=get(concept.compilation.model.physical_task,"cycle_evaluation",nothing)
    shooting=haskey(cfg,"radial_dynamics")
    initial=!shooting && (cycle!==nothing || finite_drive_window(cfg) ||
        finite_reaction_window(concept.compilation,cfg,task.duration_s))
    trapezoid=initial || (shooting && concept_pulse_step_method(cfg["radial_dynamics"])===:implicit_trapezoid)
    dt=shooting ? cfg["run"]["step_s"] : task.step_s
    # Match endpoint roundoff in solve_trajectory. A forced endpoint
    # can split one nominal step into two.
    intervals(a,b)=max(1,ceil(Int,(b-a-8eps(b))/dt))
    stops=initial ? shell_drive_stops(cfg,0.,task.duration_s) : Float64[]
    drive_events=length(stops)
    limit=cycle===nothing ? task.max_step_attempts : task.max_pulse_step_attempts
    cycles=cycle===nothing ? 0 : cycle["cycles"]
    shot=0
    if shooting
        edges=cycle["phase_edges_s"]
        shot=sum(intervals(a,b) for (a,b) in zip(edges,edges[2:end]))
        steps=shot*cycles
    else
        if cycle!==nothing
            cycles<=limit÷4 || return Dict("limit"=>limit,"minimum"=>4big(cycles),
                "insufficient"=>"cycle phase boundaries")
            sort!(unique!(append!(stops,shell_cycle_stops(cycle,task.duration_s))))
        end
        edges=[0.;stops;task.duration_s]
        steps=sum(intervals(a,b) for (a,b) in zip(edges,edges[2:end]))
    end
    estimator=trapezoid ? (shooting ? 4 : 2) : 0
    per=steps+shot+estimator
    # Signed corners are chosen from pilot measurements. With all corners
    # already present the deduplicated extension is empty.
    n=length(factors)
    extra=n>3 && (task.joint_support_samples==0 || n>5) ? 4 : 0
    required=length(plan)*per
    Dict{String,Any}("limit"=>limit,"planned"=>length(plan),"drive_events"=>drive_events,
        "cycles"=>cycles,"audit_steps"=>steps,"shooting_steps"=>shot,
        "estimator_steps"=>estimator,"minimum"=>required,"additional_corner_cap"=>extra,
        "reserve_after_corners"=>limit-required-extra*per)
end

function concept_support(concept,task,plan;check_deadline,attempt_budget=nothing,factors=Dict(),jacobian_workers=1,record_starts=false,replay_source=nothing)
    if attempt_budget!==nothing && attempt_budget["minimum"]>attempt_budget["limit"] && record_starts
        reason="candidate implicit step-attempt budget exhausted before solve: "*
            "required=$(attempt_budget["minimum"]) available=$(attempt_budget["limit"])"
        attempt_budget["used"]=0
        return [(;status="candidate_budget_exhausted",reason)]
    end
    concept_execution_event("solve",concept.config,task)
    attempts=Ref(0)
    results=NamedTuple[]
    adaptive=length(factors)>3
    remaining_corners=attempt_budget===nothing ? (adaptive ? 4 : 0) : get(attempt_budget,"additional_corner_cap",0)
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
                support_index=i,supports_remaining=length(plan)-i+1+remaining_corners,spec.error_sample,compiled_supports=local_compiled,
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
        append_signed_concept_corners!(plan,task.radial_support,factors,results,task.joint_support_samples)
        remaining_corners=0
        for i in start+1:length(plan)
            spec=plan[i]
            result=assess_support(i,spec,start_for(spec))
            push!(results,result)
            result.status=="computed" || break
            radial===nothing && push!(converged[spec.radial],i)
        end
    end
    if attempt_budget!==nothing
        attempt_budget["used"]=attempts[]
        attempt_budget["remaining"]=attempt_budget["limit"]-attempts[]
        attempt_budget["final_plan"]=length(plan)
    end
    results
end
