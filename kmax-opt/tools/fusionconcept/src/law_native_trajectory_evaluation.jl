"""Compare every saved numeric physical trace before reconstructing a new account."""
function native_full_saved_trace_compatibility(samples::AbstractVector{<:Evaluation},saved_steps;rtol::Real=1e-10)
    isfinite(rtol) && rtol>0 || throw(ArgumentError("saved trace comparison tolerance must be finite and positive"))
    issues=String[];unknown_diagnostics=Dict{String,Any}[];checked=0
    length(samples)==length(saved_steps) && !isempty(samples) || return Dict("status"=>"incomplete","issues"=>["saved trace count differs"])
    # Old saved trajectories have no input snapshots. New trajectories must
    # retain snapshots for every sample, rather than mixing reconstructed
    # current inputs into only part of the saved history.
    snapshot_ids(traces)=traces isa AbstractDict ? Set(String(id) for (id,t) in traces if t isa AbstractDict && haskey(t,"input_values")) : Set{String}()
    saved_snapshots=[snapshot_ids(get(step,"operator_traces",nothing)) for step in saved_steps]
    snapshot_history=any(!isempty,saved_snapshots)
    if snapshot_history && any(isempty,saved_snapshots)
        return Dict("status"=>"incomplete","issues"=>["saved input snapshots are missing from part of the trajectory"])
    end
    function trace_shape(value)
        value isa AbstractMatrix && return size(value)
        if value isa AbstractVector && !isempty(value) && first(value) isa AbstractVector
            all(row->row isa AbstractVector && length(row)==length(first(value)),value) || return nothing
            return (length(value),length(first(value)))
        end
        size(value)
    end
    function matches_trace(a,b)
        # Julia's nested named tuples are serialized as TOML tables. Compare
        # every saved key and value after normalizing that representation.
        # New diagnostics do not alter the already recorded physical values.
        a isa NamedTuple && (a=Dict(String(k)=>v for (k,v) in pairs(a)))
        b isa NamedTuple && (b=Dict(String(k)=>v for (k,v) in pairs(b)))
        if a isa Bool || b isa Bool || a isa AbstractString || b isa AbstractString
            return isequal(a,b)
        elseif a isa Real && b isa Real
            x,y=Float64(a),Float64(b)
            return isfinite(x) && isfinite(y) && abs(x-y)<=rtol*max(abs(x),abs(y),1e-300)
        elseif a isa AbstractDict && b isa AbstractDict
            return all(k->haskey(a,k) && matches_trace(a[k],b[k]),keys(b))
        elseif a isa AbstractArray && b isa AbstractArray
            try
                trace_shape(a)==trace_shape(b) || return false
                x=saved_trace_vector(a);y=saved_trace_vector(b)
                return length(x)==length(y) && all(isfinite,x) && all(isfinite,y) &&
                    all(i->abs(x[i]-y[i])<=rtol*max(abs(x[i]),abs(y[i]),1e-300),eachindex(x))
            catch err
                err isa Union{ArgumentError,DimensionMismatch} || rethrow()
                ndims(a)==ndims(b)==1 && length(a)==length(b) || return false
                return all(i->matches_trace(a[i],b[i]),eachindex(a))
            end
        end
        false
    end
    for k in eachindex(samples), (field,current) in (("operator_traces",samples[k].operator_traces),("equation_traces",samples[k].equation_traces))
        old=get(saved_steps[k],field,nothing)
        if !(old isa AbstractDict);push!(issues,"step $k lacks saved $field");continue;end
        if field=="operator_traces" && snapshot_history
            snapshot_ids(current)==saved_snapshots[k] || push!(issues,"step $k saved input snapshot operators differ")
        end
        for (operator,traces) in current
            prior=get(old,operator,nothing)
            if field=="operator_traces" && !snapshot_history && haskey(traces,"input_values")
                # The old format recorded no input operators. Their current
                # fixed values remain the same historical compatibility basis.
                continue
            end
            if !(prior isa AbstractDict);push!(issues,"step $k lacks $field.$operator");continue;end
            for (key,value) in traces
                endswith(String(key),".semantic_contract_applicability") && continue
                if !haskey(prior,key)
                    textkey=String(key)
                    # Older trajectories lack bounds reconstructed from saved model inputs.
                    (textkey=="model_output_uncertainty" || endswith(textkey,".model_output_uncertainty")) && continue
                    # These are explanatory descriptions of the same typed
                    # boundary declarations, not new physical trace values.
                    if field=="operator_traces" && any(s->endswith(textkey,s),
                            (".number_boundary_kinds",".momentum_boundary_kinds",".mixed_boundary_energy_scope"))
                        continue
                    end
                    # Newly exposed driver powers are reconstructed from the
                    # old primitive's actual saved voltage, current and draw.
                    suffix=endswith(textkey,".signed_circuit_power_W") ? ".signed_circuit_power_W" :
                           endswith(textkey,".driver_total_heat_W") ? ".driver_total_heat_W" : nothing
                    if field=="operator_traces" && suffix!==nothing
                        prefix=textkey[1:end-length(suffix)]
                        voltage=get(prior,prefix*".actual_voltage_V",nothing)
                        amperage=get(prior,prefix*".current_A",nothing)
                        draw=get(prior,prefix*".driver_resource_draw_W",nothing)
                        if all(x->x isa Real && isfinite(x),(voltage,amperage,draw))
                            power=Float64(voltage)*Float64(amperage)
                            expected=suffix==".signed_circuit_power_W" ? power : Float64(draw)-power
                            if matches_trace(value,expected)
                                checked+=1;continue
                            end
                        end
                    end
                    push!(issues,"step $k lacks $operator.$key");continue
                end
                original=prior[key]
                if field=="operator_traces" && key=="input_values"
                    value isa AbstractDict && original isa AbstractDict && Set(keys(value))==Set(keys(original)) || begin
                        push!(issues,"step $k input snapshot ports differ at $operator");continue
                    end
                end
                # A state-driven fusion closure can omit its optional time
                # input; it records that *diagnostic* as NaN while recording
                # the actual finite reaction rate and the trajectory time
                # separately. Preserve this unknown rather than treating two
                # absent optional inputs as different physical trajectories.
                # No other NaN (in particular no required metric) is accepted.
                textkey=String(key);suffix=".reaction_evaluation_time_s"
                if field=="operator_traces" && endswith(textkey,suffix) &&
                        value isa Real && original isa Real && isnan(value) && isnan(original)
                    prefix=textkey[1:end-length(suffix)]
                    gate=prefix*".reaction_time_gate";rate=prefix*".event_rate_m3_s"
                    current_rate=get(traces,rate,nothing);saved_rate=get(prior,rate,nothing)
                    if get(traces,gate,nothing)=="none; state driven" && get(prior,gate,nothing)=="none; state driven" &&
                            current_rate!==nothing && saved_rate!==nothing && matches_trace(current_rate,saved_rate)
                        push!(unknown_diagnostics,Dict("step"=>k,"operator"=>operator,"field"=>textkey,
                            "status"=>"unknown_optional_input_not_used_by_state_driven_reaction"))
                        checked+=1;continue
                    end
                end
                matches_trace(value,original) || push!(issues,"step $k differs at $operator.$key")
                checked+=1
            end
        end
    end
    Dict("status"=>(checked>0 && isempty(issues) ? "consistent" : "incomplete"),"checked_traces"=>checked,"issues"=>issues,
         "unknown_optional_diagnostics"=>unknown_diagnostics,
         "scope"=>"current physical traces checked against saved values; explicitly identified explanatory diagnostics excluded; physical graph compatibility checked separately; optional unknowns retained")
end

"""Evaluate an actual native trajectory using the declared shared accounts and task.

Saved physical traces are checked when supplied. Missing initial-state, rate,
accounting or task evidence remains incomplete.
"""
function native_spatial_account_for_trajectory(candidate,start::Evaluation,trajectory;
                                               saved_steps=nothing,saved_boundary_report=nothing,saved_derived_report=nothing,
                                               saved_derived_balance_report=nothing,saved_component_report=nothing,include_initial::Bool=true,
                                               stability_tolerance::Real=1e-3,allow_evaluation_basis_change::Bool=false,
                                               compute_stability::Bool=true)
    validate_candidate!(candidate)
    incomplete(reason)=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
        "reason"=>String(reason),"scope"=>"declared shared native trajectory; missing task evidence is not inferred")
    try
        trajectory isa AbstractVector && !isempty(trajectory) || return incomplete("no accepted trajectory")
        all(step->step.status==:converged && step.evaluation isa Evaluation,trajectory) ||
            return incomplete("trajectory has an unaccepted step or missing evaluation")
        all(step->step.step_method===:backward_euler,trajectory) ||
            return incomplete("the native field-energy ledger requires backward Euler")
        actual=Evaluation[step.evaluation for step in trajectory]
        compatibility=nothing
        if saved_steps!==nothing
            saved_steps isa AbstractVector && !isempty(saved_steps) && length(saved_steps)<=length(actual) ||
                return incomplete("saved trace prefix does not match the restored trajectory")
            compatibility=native_spatial_saved_compatibility(candidate,actual[1:length(saved_steps)],saved_steps;rtol=stability_tolerance)
            if compatibility["status"]!="consistent"
                result=incomplete("saved native spatial traces differ from the current reconstruction")
                result["saved_trace_compatibility"]=compatibility
                return result
            end
        end
        full_saved_compatibility=nothing
        function absent_account_compatibility(saved_report)
            # A previously incomplete account has no complete report to
            # compare against after an accounting repair. Rebuild it only from
            # the saved physical trajectory after checking every actual trace;
            # retain normal report comparisons whenever the old account was
            # complete enough to provide them.
            prior_incomplete=saved_report isa AbstractDict && get(saved_report,"status","")=="incomplete"
            absent=saved_report===nothing && allow_evaluation_basis_change
            if (prior_incomplete || absent) && saved_steps!==nothing
                if full_saved_compatibility===nothing
                    full_saved_compatibility=native_full_saved_trace_compatibility(actual[1:length(saved_steps)],saved_steps;rtol=stability_tolerance)
                end
                result=copy(full_saved_compatibility)
                result["prior_account_status"]=prior_incomplete ? "incomplete" : "absent"
                result["basis"]="reconstructed actual physical traces; previous account supplied no complete comparison"
                return result
            end
            nothing
        end
        samples=include_initial ? Evaluation[start;actual] : actual
        length(samples)>=2 || return incomplete("fewer than two actual samples with known provenance")
        report=native_spatial_balance_report(candidate,samples)
        report["initial_inventory_snapshot"] = try
            include_initial ? native_initial_inventory_snapshot(candidate,start) :
                Dict{String,Any}("status"=>"incomplete","reason"=>"actual initial sample is unavailable")
        catch err
            Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err))
        end
        report["initial_sample_provenance"]=include_initial ? "actual_initial_state_and_rate" : "first_saved_accepted_step"
        compatibility===nothing || (report["saved_trace_compatibility"]=compatibility)
        try
            energy_declarations=native_spatial_energy_inventory_declarations(candidate)
            if !isempty(energy_declarations)
                report["spatial_energy_inventories"]=native_spatial_energy_inventory_report(candidate,report,energy_declarations)
                ownership=report["spatial_energy_inventories"]
                try
                    faces=native_energy_face_partition_report(candidate,samples,report,ownership)
                    if saved_steps!==nothing
                        face_compat=native_energy_face_saved_compatibility(candidate,actual[1:length(saved_steps)],saved_steps,ownership)
                        if face_compat["status"]!="consistent"
                            faces=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                                "reason"=>"saved per-face energy decomposition is not compatible")
                        end
                        faces["saved_trace_compatibility"]=face_compat
                    end
                    report["spatial_energy_face_partition"]=faces
                catch err
                    report["spatial_energy_face_partition"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                        "reason"=>sprint(showerror,err))
                end
            end
        catch err
            report["spatial_energy_inventories"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                "reason"=>sprint(showerror,err))
        end
        try
            derived_declarations=native_derived_energy_inventory_declarations(candidate)
            if !isempty(derived_declarations)
                derived=native_derived_energy_inventory_report(candidate,samples,derived_declarations;
                    spatial_ownership=get(report,"spatial_energy_inventories",nothing))
                if saved_steps!==nothing
                    required_times=Float64[step["time_s"] for step in saved_steps]
                    include_initial && pushfirst!(required_times,Float64(start.time))
                    derived_compat=absent_account_compatibility(saved_derived_report)
                    derived_compat===nothing && (derived_compat=native_derived_energy_saved_compatibility(derived,saved_derived_report;required_times))
                    if derived_compat["status"]!="consistent"
                        derived=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                            "reason"=>"saved derived energy values or declarations are not compatible")
                    end
                    derived["saved_trace_compatibility"]=derived_compat
                end
                report["derived_energy_inventories"]=derived
                if any(d->d isa AbstractDict && haskey(d,"balance_equation"),values(derived_declarations))
                    process_balance=native_derived_energy_balance_report(candidate,samples,derived,derived_declarations)
                    if saved_steps!==nothing
                        required_times=Float64[step["time_s"] for step in saved_steps]
                        !include_initial && !isempty(required_times) && popfirst!(required_times)
                        process_compat=absent_account_compatibility(saved_derived_balance_report)
                        process_compat===nothing && (process_compat=native_derived_energy_balance_saved_compatibility(process_balance,saved_derived_balance_report;required_times))
                        if process_compat["status"]!="consistent"
                            process_balance=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                                "reason"=>"saved derived energy process traces are not compatible")
                        end
                        process_balance["saved_trace_compatibility"]=process_compat
                    end
                    report["derived_energy_balances"]=process_balance
                    if get(process_balance,"status","")=="partial" && haskey(derived,"inventories")
                        for (id,balance) in process_balance["balances"]
                            haskey(derived["inventories"],id) && (derived["inventories"][id]["balance_status"]=get(balance,"status","incomplete"))
                        end
                    end
                end
            end
        catch err
            report["derived_energy_inventories"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                "reason"=>sprint(showerror,err))
        end
        try
            component_declarations=native_component_energy_declarations(candidate)
            if !isempty(component_declarations)
                component=native_component_energy_report(candidate,samples,component_declarations;
                    spatial_ownership=get(report,"spatial_energy_inventories",nothing),
                    derived_ownership=get(report,"derived_energy_inventories",nothing))
                if saved_steps!==nothing
                    inventory_times=Float64[step["time_s"] for step in saved_steps]
                    process_times=copy(inventory_times)
                    include_initial ? pushfirst!(inventory_times,Float64(start.time)) : (!isempty(process_times) && popfirst!(process_times))
                    component_compat=absent_account_compatibility(saved_component_report)
                    component_compat===nothing && (component_compat=native_component_energy_saved_compatibility(component,saved_component_report;inventory_times,process_times))
                    if component_compat["status"]!="consistent"
                        # Preserve the actual independently computed component
                        # failure and its defect. A failed current account is
                        # not evidence of a changed saved physical trace.
                        component["status"]="incomplete"
                        component["full_evaluation"]="incomplete"
                        component["saved_compatibility_reason"]="saved component energy traces or declarations could not be verified"
                    end
                    component["saved_trace_compatibility"]=component_compat
                end
                report["component_energy_account"]=component
            end
        catch err
            report["component_energy_account"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                "reason"=>sprint(showerror,err))
        end
        try
            pointwise=native_pointwise_balance_report(candidate,samples)
            report["pointwise_state_account"]=pointwise
            point_energy=native_pointwise_energy_inventory_declarations(candidate)
            if !isempty(point_energy)
                report["pointwise_energy_inventories"]=native_pointwise_energy_inventory_report(
                    candidate,samples,point_energy;pointwise)
            end
        catch err
            report["pointwise_state_account"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                "reason"=>sprint(showerror,err))
        end
        try
            boundary_declarations=native_energy_boundary_declarations(candidate)
            if !isempty(boundary_declarations)
                boundary_account=native_energy_boundary_report(candidate,samples,boundary_declarations)
                if saved_steps!==nothing
                    required_times=Float64[step["time_s"] for step in saved_steps]
                    !include_initial && !isempty(required_times) && popfirst!(required_times)
                    boundary_compat=absent_account_compatibility(saved_boundary_report)
                    boundary_compat===nothing && (boundary_compat=native_energy_boundary_saved_compatibility(boundary_account,saved_boundary_report;
                        required_times,allow_basis_change=allow_evaluation_basis_change))
                    if boundary_compat["status"]!="consistent"
                        boundary_account=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                            "reason"=>"saved boundary source or declaration is not compatible")
                    end
                    boundary_account["saved_trace_compatibility"]=boundary_compat
                end
                report["energy_boundary_account"]=boundary_account
                try
                    report["energy_boundary_inventory_links"]=native_energy_boundary_inventory_links(candidate,report,boundary_account;
                        ownership=get(report,"spatial_energy_inventories",nothing),
                        pointwise_energy=get(report,"pointwise_energy_inventories",nothing),
                        derived_balances=get(report,"derived_energy_balances",nothing),
                        derived_inventories=get(report,"derived_energy_inventories",nothing),
                        component_energy=get(report,"component_energy_account",nothing),samples=samples)
                catch err
                    report["energy_boundary_inventory_links"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                        "reason"=>sprint(showerror,err))
                end
            end
        catch err
            report["energy_boundary_account"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                "reason"=>sprint(showerror,err))
        end
        # Pointwise balances are a separate bounded view, never a substitute for
        # physical inventories or the full declared task.
        try
            pointwise=report["pointwise_state_account"]
            if saved_steps!==nothing
                pointwise_compat=native_pointwise_saved_compatibility(
                    candidate,actual[1:length(saved_steps)],saved_steps;
                    start_evaluation=include_initial ? start : nothing)
                if pointwise_compat["status"]!="consistent"
                    pointwise=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                        "reason"=>"saved pointwise traces are not compatible")
                    haskey(report,"pointwise_energy_inventories") &&
                        (report["pointwise_energy_inventories"]=Dict{String,Any}("status"=>"incomplete",
                            "reason"=>"saved pointwise energy source traces are not compatible"))
                end
                pointwise["saved_trace_compatibility"]=pointwise_compat
            end
            report["pointwise_state_account"]=pointwise
            declarations=native_inventory_declarations(candidate)
            if !isempty(declarations)
                if saved_steps!==nothing && get(pointwise["saved_trace_compatibility"],"status","")!="consistent"
                    report["declared_inventory_account"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                        "reason"=>"saved pointwise source traces are not compatible")
                else
                    report["declared_inventory_account"]=native_declared_inventory_report(candidate,samples,declarations;pointwise)
                end
            end
            spatial_material=native_spatial_material_source_declarations(candidate)
            if !isempty(spatial_material)
                spatial_report=native_spatial_material_source_report(candidate,samples,report,spatial_material)
                report["spatial_material_inventory_account"]=spatial_report
                prior=get(report,"declared_inventory_account",nothing)
                if prior===nothing
                    report["declared_inventory_account"]=spatial_report
                elseif prior isa AbstractDict
                    a=get(prior,"inventories",Dict());b=get(spatial_report,"inventories",Dict())
                    isempty(intersect(Set(keys(a)),Set(keys(b)))) || throw(ArgumentError("pointwise and spatial material inventory ids overlap"))
                    issues=[String.(get(prior,"issues",String[]));String.(get(spatial_report,"issues",String[]))]
                    report["declared_inventory_account"]=Dict{String,Any}("status"=>(get(prior,"status","")=="partial" && get(spatial_report,"status","")=="partial" ? "partial" : "incomplete"),
                        "inventories"=>merge(a,b),"issues"=>issues,"full_evaluation"=>"incomplete",
                        "scope"=>"actual declared pointwise and spatial material sources; face and energy associations remain separate")
                else
                    throw(ArgumentError("pointwise material inventory report is invalid"))
                end
            end
            reactions=native_reaction_declarations(candidate)
            if !isempty(reactions)
                inventory=get(report,"declared_inventory_account",nothing)
                if !(inventory isa AbstractDict) || get(inventory,"status","")!="partial"
                    report["declared_reaction_account"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                        "reason"=>"declared inventories are not available")
                else
                    report["declared_reaction_account"]=native_declared_reaction_report(candidate,inventory,reactions)
                end
            end
        catch err
            report["pointwise_state_account"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                "reason"=>sprint(showerror,err))
        end
        if haskey(report,"spatial_energy_inventories") || haskey(report,"pointwise_energy_inventories") || haskey(report,"derived_energy_inventories") || haskey(report,"component_energy_account")
            try
                contract=native_system_energy_contract(candidate)
                report["system_energy"]=native_system_accounting(candidate,samples,report,contract)
            catch err
                report["system_energy"]=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
                    "reason"=>sprint(showerror,err),"cycle_net_output"=>"unknown")
            end
        end
        if native_system_energy_contract(candidate) === nothing &&
                any(_law_conserved_rate_state,values(candidate.operators))
            energy=get!(report,"system_energy",Dict{String,Any}("status"=>"incomplete",
                "reason"=>"native conserved rates lack a system conservation account","cycle_net_output"=>"unknown"))
            energy["conservation_admission"]="unphysical_open_reservoir"
        end
        if compute_stability
            try
                report["stability"]=native_declared_stability(candidate,samples;
                    initial_rate_known=include_initial,tolerance=stability_tolerance)
            catch err
                report["stability"]=Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err))
            end
        else
            report["stability"]=Dict{String,Any}("status"=>"unknown",
                "reason"=>"account-only diagnostic; complete production evaluation still requires stability")
        end
        try
            energy=get(report,"system_energy",Dict{String,Any}("status"=>"incomplete"))
            task=native_objective_task(candidate)
            report["cycle"]=native_cycle_assessment(candidate,samples,energy;initial_rate_known=include_initial)
            get(report["cycle"],"status","")=="computed" && (energy["cycle_net_output"]=report["cycle"]["net_output_by_cycle_J"])
            assess_system_energy_closure!(energy,candidate,samples,report["cycle"],task,
                get(energy,"boundaries",Dict());initial_rate_known=include_initial,
                contract=native_system_energy_contract(candidate))
            report["system_energy"]=energy
        catch err
            (is_physical_input_error(err) || err isa KeyError) || rethrow()
            report["energy_closure_issue"]=sprint(showerror,err)
        end
        try
            report["engineering_constraints"]=native_declared_constraints(candidate,samples;
                system_energy=get(report,"system_energy",nothing),stability=get(report,"stability",nothing))
        catch err
            report["engineering_constraints"]=Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err))
        end
        try
            report["model_applicability"]=native_model_applicability(candidate,samples;
                system_energy=get(report,"system_energy",nothing),
                boundary_inventory_links=get(report,"energy_boundary_inventory_links",nothing))
        catch err
            report["model_applicability"]=Dict{String,Any}("status"=>"unknown","issues"=>[sprint(showerror,err)])
        end
        try
            face_partitions=native_material_face_partition_declarations(candidate)
            if !isempty(face_partitions)
                items=Dict{String,Any}()
                for (id,d) in face_partitions
                    items[id]=native_material_face_partition_report(candidate,samples,
                        String(get(d,"material_equation","")),String(get(d,"energy_equation",""));basis=String(get(d,"basis","")),
                        material_diffusion_operator=get(d,"material_diffusion_operator",nothing))
                end
                report["material_face_partitions"]=Dict{String,Any}("status"=>(all(x->get(x,"status","")=="partial",values(items)) ? "partial" : "incomplete"),
                    "partitions"=>items,"full_evaluation"=>"incomplete","scope"=>"measured face partitions only; system-boundary classification is not implied")
            end
        catch err
            report["material_face_partitions"]=Dict{String,Any}("status"=>"incomplete","reason"=>sprint(showerror,err),"full_evaluation"=>"incomplete")
        end
        try
            task=native_objective_task(candidate)
            energy=get(report,"system_energy",Dict{String,Any}("status"=>"incomplete"))
            if system_uses_fusion_q(task)
                energy["fusion_q"]=native_fusion_q(candidate,report,energy,samples;initial_rate_known=include_initial)
                report["system_energy"]=energy
            end
            energy["Q_sci"]=get(get(energy,"fusion_q",Dict()),"value","unknown")
            physical=physical_constraint_assessment(candidate,samples,task)
            merge_physical_constraints!(report["engineering_constraints"],report["model_applicability"],physical)
            uncertainty=_ledger_gain_interval(energy,get(energy,"boundaries",Dict()),task,samples;
                contract=native_system_energy_contract(candidate))
            issues=physical_issue_records(physical,report["model_applicability"],uncertainty)
            report["system_energy"]=energy
            report["uncertainty_propagation"]=uncertainty
            report["physical_constraints"]=physical
            report["physical_constraint_status"]=physical_constraint_status(physical)
            report["failure_reasons"]=issues.failure_reasons
            report["model_gaps"]=issues.model_gaps
            task_result=native_objectives_and_feedback(candidate,report)
            report["objectives"]=task_result.objectives;report["failure_feedback"]=task_result.feedback
            capabilities=native_evaluation_capabilities(candidate,report;initial_rate_known=include_initial)
            apply_physical_decision!(capabilities,issues)
            report["capabilities"]=capabilities;report["full_evaluation"]=capabilities["full_evaluation"]["status"]
            report["assessment"]=semantic_assessment_record(
                account_status=String(get(get(report,"system_energy",Dict()),"status","incomplete")),
                account_scope=String(get(get(report,"system_energy",Dict()),"scope","unknown")),
                constraint_status=String(get(report["engineering_constraints"],"status","incomplete")),
                stability_status=String(get(report["stability"],"status","incomplete")),
                failure_classification=String(get(report["failure_feedback"],"classification","unknown")),
                credibility_status=String(capabilities["uncertainty_status"]))
        catch err
            report["full_evaluation"]="incomplete"
            report["capabilities"]=Dict{String,Any}("full_evaluation"=>Dict("status"=>"incomplete","gaps"=>[sprint(showerror,err)]))
        end
        report
    catch err
        incomplete(sprint(showerror,err))
    end
end

