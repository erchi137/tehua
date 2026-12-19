"""Enumerate declared semantic initial resources without fixed role names."""
function semantic_initial_inventory_snapshot(compilation::SemanticCompilation,evaluation::Evaluation)
    evaluation.candidate_id==compilation.candidate.id || throw(ArgumentError("initial semantic sample belongs to another candidate"))
    task=compilation.model.physical_task;contract=get(task,"system_energy_contract",nothing)
    contract isa AbstractDict || throw(ArgumentError("initial semantic snapshot needs a system energy contract"))
    owners=get(contract,"inventory_owners",nothing);owners isa AbstractDict || throw(ArgumentError("semantic initial inventory ownership is missing"))
    offsets=_sem_energy_inventory_offsets(compilation,contract,owners)
    energy=Dict{String,Float64}();material=Dict{String,Any}();owner_names=String[]
    coordinates=Dict{String,Float64}()
    for (id,store) in compilation.model.stores
        op=String(compilation.source_map["stores"][id]["state_operator"])
        block=only(filter(b->b.operator_id==op,evaluation.state_index.blocks))
        value=_state_value_shape(block,view(evaluation.y,block.value_range))
        if haskey(owners,id)
            store.quantity in ("energy","energy_density") || throw(ArgumentError("semantic energy ownership references a non-energy store"))
            parts,unit=_sem_integrated_store_parts(compilation,id,value);unit=="J" || throw(ArgumentError("semantic energy inventory is not measured in J"))
            owner=String(owners[id]);isempty(strip(owner)) && throw(ArgumentError("semantic energy owner is empty"));push!(owner_names,owner)
            coordinate=sum(parts)
            haskey(offsets,id) && (coordinates[id]=coordinate)
            energy[id]=_sem_absolute_energy_J(coordinate,get(offsets,id,0.0))
        elseif store.quantity in ("species","species_density","particle_inventory")
            parts,unit=_sem_integrated_store_parts(compilation,id,value)
            material[String(id)]=Dict("quantity"=>store.quantity,"unit"=>unit,"species"=>String(id),"value"=>sum(parts))
        end
    end
    Set(String.(keys(owners)))==Set(keys(energy)) && length(unique(owner_names))==length(owner_names) ||
        throw(ArgumentError("semantic initial ownership coverage is missing or duplicated"))
    isempty(energy) && throw(ArgumentError("no declared semantic initial energy inventory"))
    report=Dict{String,Any}("status"=>"computed","energy_J"=>energy,"material"=>material,
        "scope"=>"actual declared semantic initial inventories; trajectory completeness is not inferred")
    isempty(coordinates) || (report["shifted_energy_coordinates_J"]=coordinates)
    report
end

"""Read explicit legacy roles for historical preflight audit only."""
function semantic_resource_inventory(compilation::SemanticCompilation,evaluation::Evaluation)
    model=compilation.model;roles=get(model.physical_task,"resource_roles",nothing)
    roles isa AbstractDict || throw(ArgumentError("semantic resource preflight requires explicit resource roles"))
    function role(key)
        value=get(roles,key,nothing);value isa AbstractString && !isempty(value) || throw(ArgumentError("missing semantic resource role $key"))
        String(value)
    end
    function state(key,unit)
        id=role(key);store=model.stores[id];operator=String(compilation.source_map["stores"][id]["state_operator"])
        block=only(filter(b->b.operator_id==operator,evaluation.state_index.blocks))
        value=_state_value_shape(block,view(evaluation.y,block.value_range))
        factor=unit_conversion_factor(store.type.physical.unit,parse_si_unit(unit))
        value isa Real ? Float64(value)*factor : Float64.(value).*factor
    end
    function parameter(key,unit)
        id=role(key);p=model.parameters[id];factor=unit_conversion_factor(p.type.physical.unit,parse_si_unit(unit))
        p.value isa Real ? Float64(p.value)*factor : Float64.(p.value).*factor
    end
    x=Matrix{Float64}(parameter("coordinates_parameter","m"));rawcells=Matrix{Float64}(parameter("connectivity_parameter","1"))
    regions=vec(parameter("regions_parameter","1"));all(isinteger,rawcells) && all(isinteger,regions) || throw(ArgumentError("resource mesh identifiers must be integral"))
    mesh=simplex_geometry(x,Int.(rawcells);region_ids=Int.(regions));volumes=mesh.cell_measures
    magnetic_id=String(compilation.source_map["computed_processes"][role("magnetic_process")]["operator"])
    magnetic=evaluation.operator_traces[magnetic_id]
    circuit_id=String(compilation.source_map["residual_relations"][role("circuit_relation")]["equation"])
    circuit=evaluation.equation_traces[circuit_id]
    wall_id=role("wall_energy");wall=model.stores[wall_id]
    wall.thermal && wall.heat_capacity!==nothing || throw(ArgumentError("semantic wall inventory needs a declared thermal capacity"))
    capacity=Float64(wall.heat_capacity)*unit_conversion_factor(wall.heat_capacity_type.physical.unit,parse_si_unit("J/K"))
    wall_relative=state("wall_energy","J")-capacity*parameter("wall_coolant_parameter","K")
    inventory=_law_storage_components(volumes,vec(state("electron_energy","J/m^3")),vec(state("ion_energy","J/m^3")),
        vec(state("ion_density","1/m^3")),Matrix{Float64}(state("momentum","kg/(m^2 s)")),parameter("ion_mass_parameter","kg"),
        wall_relative,Float64(circuit["root.circuit_inductor_energy_J"]),
        Float64(magnetic["root.plasma_self_energy_green_all_space_J"]),Float64(magnetic["root.coil_plasma_mutual_energy_green_all_space_J"]),
        vec(state("fast_alpha","J/m^3")))
    fields=Dict("D_inventory_particles"=>vec(state("deuterium","1/m^3")),"T_inventory_particles"=>vec(state("tritium","1/m^3")),
        "He4_inventory_particles"=>vec(state("helium","1/m^3")),"neutron_inventory_particles"=>vec(state("neutron","1/m^3")))
    inventory,_law_species_inventory(volumes,fields)
end

"""Reconstruct each declared store's finite-window balance from state change and process traces."""
function semantic_conserved_report(compilation::SemanticCompilation,start::Evaluation,trajectory;
                                   balance_tolerance::Real=1e-2,initial_rate_known::Bool=true,
                                   propagate_model_support::Bool=true,stability_duration_s=nothing)
    _sem_validate_conserved_source_bindings(compilation.model)
    isempty(compilation.model.conserved_processes) && isempty(compilation.model.algebraic_relations) &&
        isempty(compilation.model.residual_relations) && isempty(compilation.model.derived_relations) &&
        throw(ArgumentError("conserved report requires declared processes or algebraic relations"))
    trajectory isa AbstractVector && !isempty(trajectory) || throw(ArgumentError("conserved report requires an actual trajectory"))
    step_method=require_implicit_step_method(first(trajectory).step_method)
    all(s->s.step_method===step_method,trajectory) || throw(ArgumentError("trajectory mixes implicit step methods"))
    step_method===:backward_euler || initial_rate_known ||
        throw(ArgumentError("implicit trapezoid accounting requires the actual initial sample and rate"))
    expected_index=state_index(compilation.candidate)
    signature(index)=(index.unknown_count,index.differential_count,[(b.operator_id,b.role,b.value_range,b.rate_range) for b in index.blocks])
    signature(start.state_index)==signature(expected_index) || throw(ArgumentError("initial state index does not match the complete assembled candidate"))
    samples=Evaluation[start]
    for step in trajectory
        step.status==:converged || throw(ArgumentError("trajectory contains an unaccepted solver step"))
        step.evaluation isa Evaluation || throw(ArgumentError("trajectory step lacks an assembled evaluation"))
        signature(step.evaluation.state_index)==signature(expected_index) || throw(ArgumentError("trajectory omits or reorders an assembled state"))
        push!(samples,step.evaluation)
    end
    all(s->all(isfinite,s.y) && all(isfinite,s.ydot) && all(isfinite,s.residual) && isfinite(s.time),samples) ||
        throw(ArgumentError("trajectory contains nonfinite state, rate, residual or time"))
    all(s->s.state_roundoff===nothing || (length(s.state_roundoff)==length(s.y) &&
        all(isfinite,s.state_roundoff)),samples) || throw(ArgumentError("invalid compensated trajectory state"))
    widths=[samples[i+1].time-samples[i].time for i in 1:length(samples)-1]
    all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("trajectory sample times must strictly increase"))
    balances=Dict{String,Any}(); all_balanced=true
    require_step_balance=get(compilation.model.physical_task,"require_step_balance",false)===true
    for sid in sort!(collect(keys(compilation.model.stores)))
        store=compilation.model.stores[sid]
        contract=get(compilation.model.physical_task,"system_energy_contract",Dict{String,Any}())
        owned=contract isa AbstractDict ? get(contract,"derived_energy_inventories",Dict{String,Any}()) : Dict{String,Any}()
        owned_derived=store.state_role=="algebraic" && store.energy_role in ("derived_field","derived_inventory") && owned isa AbstractDict && haskey(owned,sid)
        store.state_role=="algebraic" && !owned_derived && continue
        state_id=String(compilation.source_map["stores"][sid]["state_operator"])
        block=only(filter(b->b.operator_id==state_id,start.state_index.blocks))
        first_value=_state_value_shape(block,view(start.y,block.value_range))
        last_value=_state_value_shape(block,view(last(samples).y,block.value_range))
        compensated=block.rate_range!==nothing && any(s->s.state_roundoff!==nothing &&
            !iszero(view(s.state_roundoff,block.value_range)),samples)
        function state_low(sample)
            compensated || return 0.
            sample.state_roundoff===nothing && return zero(first_value)
            low=view(sample.state_roundoff,block.value_range)
            all(j->abs(sample.state_roundoff[j])<=eps(sample.y[j]),block.value_range) ||
                throw(ArgumentError("inventory offset exceeds the local state spacing"))
            _state_value_shape(block,low)
        end
        contributions=Dict{String,TypedPhysicalValue}()
        gross_contribution_scale=0.0
        step_sums=(owned_derived || require_step_balance) ? [first_value isa Real ? 0.0 : zeros(size(first_value)) for _ in widths] : Any[]
        step_gross=(owned_derived || require_step_balance) ? zeros(length(widths)) : Float64[]
        for (key,entry) in compilation.source_map["contributions"]
            entry["store_id"]==sid || continue
            op_id=String(entry["operator"])
            integral=first_value isa Real ? 0.0 : zeros(size(first_value))
            for k in eachindex(widths), (sample,weight) in _sem_step_quadrature(samples,k+1,step_method)
                trace=get(sample.operator_traces,op_id,nothing)
                trace isa AbstractDict && haskey(trace,"root") || throw(ArgumentError("missing contribution trace $op_id"))
                value=trace["root"]
                magnitude=value isa Real ? abs(value) : maximum(abs,value;init=0.0)
                isfinite(magnitude) || throw(ArgumentError("nonfinite contribution trace $op_id"))
                gross_contribution_scale += magnitude * weight
                amount=value .* weight
                integral=integral .+ amount
                if (owned_derived || require_step_balance)
                    step_sums[k]=step_sums[k] .+ amount
                    step_gross[k]+=magnitude*weight
                end
            end
            contributions[String(key)]=TypedPhysicalValue(integral,store.type.physical;context="integrated contribution $key")
        end
        if isempty(contributions)
            get(compilation.source_map["stores"][sid],"explicit_residual",false) || throw(ArgumentError("missing declared contributions for store $sid"))
            inventory=store.quantity in ("energy","energy_density","species_density","momentum_density","charge_density")
            all_balanced &= !inventory
            balances[sid]=Dict{String,Any}("quantity"=>store.quantity,"unit"=>store.type.unit,"start"=>first_value,"end"=>last_value,
                "status"=>(inventory ? "incomplete" : "not_applicable"),
                "note"=>(inventory ? "explicit residual has no declared independent inventory contributions" : "dynamic or derived state is not declared as an independent inventory"))
            continue
        end
        delta=last_value .- first_value
        offset=state_low(last(samples))-state_low(start)
        iszero(offset) || (delta+=offset)
        magnitude(x)=x isa Real ? abs(x) : maximum(abs,x;init=0.0)
        # Net transfers can cancel over a real cycle; scale the defect by the
        # actual gross contribution as well as net changes. This does not alter
        # the physical balance or its diagnostic tolerance.
        scale=max(magnitude(delta),maximum(magnitude(v.value) for v in values(contributions)),gross_contribution_scale,store.reference_scale*1e-12)
        result=independent_balance(TypedPhysicalValue(first_value,store.type.physical),
            TypedPhysicalValue(last_value,store.type.physical),contributions;
            required=sort!(collect(keys(contributions))),scale,tolerance=balance_tolerance,
            state_roundoff=compensated ? offset : nothing)
        step_checks=Dict{String,Any}[]
        if (owned_derived || require_step_balance)
            for k in eachindex(widths)
                before=_state_value_shape(block,view(samples[k].y,block.value_range))
                after=_state_value_shape(block,view(samples[k+1].y,block.value_range))
                step_delta=after .- before
                step_roundoff=state_low(samples[k+1])-state_low(samples[k])
                iszero(step_roundoff) || (step_delta+=step_roundoff)
                step_defect=step_delta .- step_sums[k]
                step_scale=max(magnitude(step_delta),step_gross[k],store.reference_scale*1e-12)
                relative=magnitude(step_defect)/step_scale
                push!(step_checks,Dict{String,Any}("start_time_s"=>samples[k].time,"end_time_s"=>samples[k+1].time,
                    "delta"=>step_delta,"signed_contribution"=>step_sums[k],"defect"=>step_defect,
                    "scale"=>step_scale,"relative_defect"=>relative,
                    "status"=>(isfinite(relative) && relative<=balance_tolerance ? "within_tolerance" : "step_balance_failed")))
                iszero(step_roundoff) || (last(step_checks)["state_roundoff_difference"]=step_roundoff)
            end
        end
        step_ok=all(check->check["status"]=="within_tolerance",step_checks)
        status=result.status=="within_tolerance" && step_ok ? "within_tolerance" :
            result.status=="within_tolerance" ? "step_balance_failed" : result.status
        all_balanced &= status=="within_tolerance"
        balances[sid]=Dict{String,Any}("quantity"=>store.quantity,"unit"=>store.type.unit,
            "start"=>first_value,"end"=>last_value,"delta"=>result.delta,
            "contributions"=>result.signed_contributions,"defect"=>result.defect,
            "scale"=>result.scale,"gross_contribution_scale"=>gross_contribution_scale,"relative_defect"=>result.relative_defect,
            "tolerance"=>result.tolerance,"status"=>status)
        (owned_derived || require_step_balance) && (balances[sid]["accepted_step_balances"]=step_checks)
        if compensated && (start.state_roundoff!==nothing || last(samples).state_roundoff!==nothing)
            balances[sid]["start_state_roundoff"]=state_low(start)
            balances[sid]["end_state_roundoff"]=state_low(last(samples))
        end
    end
    algebraic=Dict{String,Any}()
    for (id,entry) in compilation.source_map["algebraic_relations"]
        eq=String(entry["equation"]); scale=Float64(entry["residual_scale"])
        values=[sample.residual_by_equation[eq] for sample in samples]
        magnitude(x)=x isa Real ? abs(x) : maximum(abs,x;init=0.0)
        norm=maximum(magnitude(value) for value in values)/scale
        all_balanced &= norm<=balance_tolerance
        algebraic[id]=Dict{String,Any}("residual_unit"=>entry["residual_unit"],
            "residual_scale"=>scale,"maximum_scaled_residual"=>norm,
            "status"=>(norm<=balance_tolerance ? "within_tolerance" : "constraint_failed"))
    end
    residual_checks=Dict{String,Any}()
    for key in ("residual_relations","derived_relations")
        for (id,entry) in compilation.source_map[key]
            eq=String(entry["equation"]);scale=Float64(entry["residual_scale"])
            magnitude(x)=x isa Real ? abs(x) : maximum(abs,x;init=0.0)
            norm=maximum(magnitude(sample.residual_by_equation[eq]) for sample in samples)/scale
            all_balanced &= norm<=balance_tolerance
            residual_checks[id]=Dict{String,Any}("residual_unit"=>entry["residual_unit"],"residual_scale"=>scale,
                "maximum_scaled_residual"=>norm,"status"=>(norm<=balance_tolerance ? "within_tolerance" : "constraint_failed"))
        end
    end
    boundary_accounts=Dict{String,Any}()
    for (bid,boundary) in compilation.model.boundaries
        channels=Dict{String,Any}()
        for (pid,process) in compilation.model.conserved_processes
            process.boundary_id==bid || continue
            if process.balance_kind=="reaction"
                channel=_sem_prompt_escape_channel(compilation,process,samples;step_method)
                channels["prompt_escape:"*pid]=Dict{String,Any}("quantity"=>"energy","unit"=>"J",
                    "shape"=>"scalar","signed_outward"=>channel["output"],"processes"=>[pid])
                continue
            end
            for contribution in process.contributions
                store=compilation.model.stores[contribution.store_id]
                value=balances[contribution.store_id]["contributions"]["$pid:$(contribution.store_id)"]
                signed=value isa Real ? -Float64(value) : -Float64.(value)
                if haskey(channels,contribution.store_id)
                    channels[contribution.store_id]["signed_outward"] = channels[contribution.store_id]["signed_outward"] .+ signed
                    push!(channels[contribution.store_id]["processes"],pid)
                else
                    channels[contribution.store_id]=Dict{String,Any}("quantity"=>store.quantity,"unit"=>store.type.unit,
                        "shape"=>String(store.type.shape),"signed_outward"=>signed,"processes"=>[pid])
                end
            end
        end
        entry=Dict{String,Any}("category"=>boundary.category,"channels"=>channels,
            "note"=>"time-integral of declared boundary flows; positive is outward; store-side cell fields retain their basis")
        if length(channels)==1
            channel=only(values(channels))
            for key in ("signed_outward","quantity","unit","shape");entry[key]=channel[key];end
        else
            entry["quantity"]="multiple_declared_channels"
        end
        boundary_accounts[bid]=entry
    end
    scope="declared process contributions only; no inference of omitted sources, outputs, field energies or physical feasibility"
    stability_request=get(compilation.model.physical_task,"stability_evaluation",nothing)
    if stability_duration_s!==nothing
        isfinite(stability_duration_s) && stability_duration_s>0 || throw(ArgumentError("positive stability interval required"))
        requested=something(stability_request,Dict{String,Any}())
        isapprox(get(requested,"duration_s",stability_duration_s),stability_duration_s;rtol=1e-12) ||
            throw(ArgumentError("stability request differs from the physical task"))
        stability_request=merge(requested,Dict{String,Any}("window"=>true,"duration_s"=>stability_duration_s))
    end
    stability = Dict{String,Any}(
        "status"=>"not_applicable",
        "reason"=>"the declared task does not request an equilibrium or window stability evaluation",
        "equilibrium"=>Dict{String,Any}("status"=>"not_requested"),
        "window"=>Dict{String,Any}("status"=>"not_requested"))
    stability_status = "not_applicable"
    if stability_request !== nothing
        stability_request isa AbstractDict || throw(ArgumentError("stability_evaluation must be a table"))
        eq=get(stability_request,"equilibrium",false); win=get(stability_request,"window",false)
        eq isa Bool && win isa Bool || throw(ArgumentError("stability requests must be explicit booleans"))
        (eq || win) || throw(ArgumentError("stability_evaluation must request an equilibrium or window"))
        if initial_rate_known
            stability=semantic_declared_stability(compilation,start,trajectory;equilibrium=eq,window=win)
        else
            stability=Dict{String,Any}("equilibrium"=>Dict("status"=>(eq ? "incomplete" : "not_requested"),"failure"=>"initial evaluation rate provenance is unknown"),
                "window"=>Dict("status"=>(win ? "incomplete" : "not_requested"),"failure"=>"initial evaluation rate provenance is unknown"))
        end
        requested=[stability[k]["status"] for (k,enabled) in (("equilibrium",eq),("window",win)) if enabled]
        stability_status=all(==("computed"),requested) ? "computed" : "incomplete"
    end
    stability_evidence=stability_window_decision(stability_request,stability)
    stability_status=stability_evidence["status"]
    engineering = semantic_declared_constraints(compilation,samples)
    spatial_face_account = semantic_spatial_face_account(compilation,samples;step_method)
    boundary_ledger = semantic_boundary_ledger(compilation,samples;spatial_face_account,step_method)
    material_ledger = semantic_material_ledger(compilation,balances,boundary_ledger)
    system_energy = semantic_system_accounting(compilation,balances,boundary_ledger;samples)
    cycle = semantic_cycle_assessment(compilation,samples,system_energy;initial_rate_known,step_method)
    if cycle["status"]=="computed"
        system_energy["cycle_net_output"]=cycle["net_output_by_cycle_J"]
    end
    applicability=native_model_applicability(compilation.candidate,samples;allow_expression_only=true)
    task=compilation.model.physical_task
    physical=physical_constraint_assessment(compilation.candidate,samples,task;compilation)
    initial_snapshot=try
        initial_rate_known ? semantic_initial_inventory_snapshot(compilation,start) :
            Dict{String,Any}("status"=>"incomplete","reason"=>"actual initial sample provenance is unavailable")
    catch err
        Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err))
    end
    if system_uses_fusion_q(compilation.model.physical_task)
        system_energy["fusion_q"]=semantic_fusion_q(compilation,balances,system_energy,boundary_ledger,
            material_ledger,samples,initial_snapshot,applicability;step_method)
    end
    assess_system_energy_closure!(system_energy,compilation.candidate,samples,cycle,
        compilation.model.physical_task,boundary_ledger["boundaries"];initial_rate_known)
    uncertainty=_ledger_gain_interval(system_energy,boundary_ledger["boundaries"],task,samples;compilation)
    propagate_model_support && _propagate_discrete_model_support!(uncertainty,system_energy,
        engineering,physical,compilation,samples;initial_rate_known,step_method)
    merge_physical_constraints!(engineering,applicability,physical)
    issues=physical_issue_records(physical,applicability,uncertainty)
    objectives=semantic_declared_objectives(compilation,system_energy,boundary_ledger,stability,cycle)
    feedback=semantic_failure_feedback(compilation,engineering,boundary_ledger,system_energy;objectives=objectives)
    capabilities=semantic_evaluation_capabilities(compilation,all_balanced,engineering,stability_status,system_energy,material_ledger,cycle,objectives,feedback;initial_rate_known,applicability,stability_evidence)
    apply_physical_decision!(capabilities,issues)
    result_status=capabilities["result_status"]
    failure_classes=String[]
    !all_balanced && push!(failure_classes,"incomplete_account")
    (feedback["classification"]=="physical_not_met" || stability_evidence["decision"]=="not_met") &&
        push!(failure_classes,"physical_not_met")
    capabilities["full_evaluation"]["status"]!="computed_for_declared_task" && push!(failure_classes,"unknown_or_incomplete_metrics")
    result_status=="borderline" && push!(failure_classes,"borderline")
    isempty(failure_classes) && push!(failure_classes,"none")
    assessment=semantic_assessment_record(account_status=(all_balanced ? "computed" : "incomplete"),
        account_scope=scope,constraint_status=engineering["status"],stability_status=stability_status,
        failure_classification=first(failure_classes),credibility_status=capabilities["uncertainty_status"])
    assessment["failure"]=Dict{String,Any}("classification"=>first(failure_classes),
        "classes"=>failure_classes,"causes"=>feedback["causes"],"unknown"=>feedback["unknown"])
    parameter_contracts=Dict{String,Any}()
    parameter_basis=get(compilation.model.physical_task,"parameter_range_basis",Dict{String,Any}())
    parameter_basis isa AbstractDict || (parameter_basis=Dict{String,Any}())
    for (id,parameter) in sort!(collect(compilation.model.parameters);by=first)
        parameter_contracts[id]=Dict{String,Any}(
            "unit"=>parameter.type.unit,
            "nominal_value"=>parameter.value,
            "declared_range"=>(isempty(parameter.domain) ? "not_declared" : parameter.domain),
            "range_basis"=>get(parameter_basis,id,"not_declared"),
            "uncertainty_distribution"=>"not_assumed",
            "model_error"=>"unknown unless stated by selected model contracts")
    end
    selected_model_contracts=Dict{String,Any}(closure.id=>Dict{String,Any}(
        "category"=>closure.category,"formula"=>closure.formula,
        "input_order"=>closure.input_order,
        "input_types"=>Dict(name=>type.unit for (name,type) in closure.input_types),
        "typed_input_ports"=>Dict(name=>Dict("unit"=>type.unit,"shape"=>String(type.shape))
                                   for (name,type) in closure.input_types),
        "parameters"=>closure.parameters,
        "output_type"=>closure.output_type.unit,
        "typed_output_port"=>Dict("unit"=>closure.output_type.unit,"shape"=>String(closure.output_type.shape)),
        "temperature_domain_K"=>Dict("minimum"=>(isfinite(closure.temperature_min_K) ? closure.temperature_min_K : "not_declared"),
                                     "maximum"=>(isfinite(closure.temperature_max_K) ? closure.temperature_max_K : "not_declared"),
                                     "maximum_inclusive"=>closure.temperature_max_inclusive),
        "fidelity"=>closure.fidelity,"uncertainty"=>closure.uncertainty,"model_error"=>deepcopy(closure.model_error),"source"=>closure.source,
        "assumptions"=>closure.assumptions,"applicability"=>closure.applicability)
        for closure in compilation.model.closures)
    Dict{String,Any}("status"=>(all_balanced ? "computed" : "incomplete"),
        "result_status"=>result_status,"samples"=>length(samples),"step_method"=>string(step_method),
        "initial_evaluation_rate_provenance"=>(initial_rate_known ? "recorded_or_direct_execution" : "unknown"),
        "independent_balances"=>balances,"algebraic_relations"=>algebraic,"residual_relations"=>residual_checks,
        "selected_models"=>compilation.source_map["processes"],
        "computed_models"=>compilation.source_map["computed_processes"],"boundary_accounts"=>boundary_accounts,
        "spatial_face_account"=>spatial_face_account,
        "model_assumption_chain"=>Dict{String,Any}(
            "processes"=>compilation.source_map["processes"],
            "computed_processes"=>compilation.source_map["computed_processes"],
            "parameters"=>parameter_contracts,
            "selected_model_contracts"=>selected_model_contracts,
            "algebraic_relations"=>compilation.source_map["algebraic_relations"],
            "residual_relations"=>compilation.source_map["residual_relations"],
            "derived_relations"=>compilation.source_map["derived_relations"],
            "declared_missing_physics"=>get(compilation.model.physical_task,"missing_physics",String[]),
            "uncertainty_propagation"=>uncertainty),
        "classified_boundary_ledger"=>boundary_ledger,
        "material_ledger"=>material_ledger,"initial_inventory_snapshot"=>initial_snapshot,
        "system_energy"=>system_energy,
        "cycle"=>cycle,
        "failure_feedback"=>feedback,"failure_reasons"=>issues.failure_reasons,"model_gaps"=>issues.model_gaps,
        "process_model_gaps"=>get(task,"process_model_gaps",Dict{String,Any}()),
        "physical_constraint_status"=>physical_constraint_status(physical),"physical_constraints"=>physical,
        "objectives"=>objectives,
        "capabilities"=>capabilities,"model_applicability"=>applicability,
        "model_applicability_status"=>capabilities["model_applicability_status"],
        "physical_task"=>compilation.model.physical_task,
        "account_scope"=>scope,"assessment"=>assessment,
        "stability"=>stability,"engineering_constraints"=>engineering)
end
