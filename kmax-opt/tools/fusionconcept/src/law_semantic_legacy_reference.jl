"""Compare legacy declared references against actual conserved-core traces.

This adapter only interprets historical reference files; it never supplies a
physical threshold or decides account completeness. Unknown diagnostics are
incomplete and mismatches remain separate from physical failures.
"""
function semantic_legacy_reference_comparison(compilation::SemanticCompilation,start::Evaluation,trajectory,reference::AbstractDict)
    root=get(reference,"references",nothing)
    selected=root isa AbstractDict ? get(root,compilation.model.model_id,nothing) : get(reference,"reference",reference)
    selected isa AbstractDict || return Dict{String,Any}("status"=>"incomplete","reason"=>"reference model entry missing")
    rtol=get(selected,"relative_tolerance",1e-3)
    rtol isa Real && !(rtol isa Bool) && isfinite(rtol) && rtol>0 || return Dict{String,Any}("status"=>"incomplete","reason"=>"invalid legacy reference tolerance")
    samples=Evaluation[start];append!(samples,[x.evaluation for x in trajectory])
    step_method=isempty(trajectory) ? :backward_euler : first(trajectory).step_method
    rows=Dict{String,Any}()
    supported=Set(["relative_tolerance","scaled_balance_tolerance","final_temperature_K","boundary_output_J",
        "internal_exchange_endpoint_W","selected_closure_ids","process_diagnostics"])
    for key in setdiff(Set(String.(keys(selected))),supported)
        rows["unsupported:"*key]=Dict{String,Any}("status"=>"incomplete","reason"=>"legacy reference field has no comparison adapter")
    end
    balance_tolerance=get(selected,"scaled_balance_tolerance",1e-2)
    balance_valid=balance_tolerance isa Real && !(balance_tolerance isa Bool) && isfinite(balance_tolerance) && balance_tolerance>0
    if !balance_valid
        rows["balance_tolerance"]=Dict{String,Any}("status"=>"incomplete","reason"=>"legacy balance tolerance must be finite and positive")
    end
    function section(key)
        value=get(selected,key,Dict())
        if !(value isa AbstractDict)
            rows["invalid:"*key]=Dict{String,Any}("status"=>"incomplete","reason"=>"reference section must be a table")
            return Dict{String,Any}()
        end
        value
    end
    function compare(id,compute,expected;scale=nothing,tolerance=rtol)
        row=Dict{String,Any}("expected"=>(expected isa Real && !(expected isa Bool) && isfinite(expected) ? Float64(expected) : "invalid_or_missing"))
        try
            expected isa Real && !(expected isa Bool) && isfinite(expected) || throw(ArgumentError("reference value is missing, nonfinite or nonnumeric"))
            actual=compute()
            actual isa Real && !(actual isa Bool) && isfinite(actual) || throw(ArgumentError("computed reference value is invalid"))
            used_scale=scale===nothing ? max(abs(Float64(expected)),1.0) : scale
            used_scale isa Real && !(used_scale isa Bool) && isfinite(used_scale) && used_scale>0 &&
                tolerance isa Real && !(tolerance isa Bool) && isfinite(tolerance) && tolerance>0 || throw(ArgumentError("invalid reference scale or tolerance"))
            row["actual"]=Float64(actual);row["tolerance"]=Float64(tolerance)*Float64(used_scale)
            row["status"]=abs(actual-expected)<=row["tolerance"] ? "consistent" : "reference_mismatch"
        catch err
            row["status"]="incomplete";row["reason"]=sprint(showerror,err)
        end
        rows[id]=row
    end
    for (id,expected) in section("final_temperature_K")
        compare("temperature:"*String(id),()->begin
            store=compilation.model.stores[String(id)];op=String(compilation.source_map["stores"][String(id)]["state_operator"])
            block=only(filter(b->b.operator_id==op,last(samples).state_index.blocks))
            value=only(last(samples).y[block.value_range]);_sem_store_temperature(store,value)
        end,expected)
    end
    for (id,expected) in section("boundary_output_J")
        compare("boundary_output:"*String(id),()->begin
            model=compilation.model;bid=String(id);haskey(model.boundaries,bid) || throw(ArgumentError("boundary absent"))
            processes=[p for p in values(model.conserved_processes) if p.boundary_id==bid]
            isempty(processes) && throw(ArgumentError("no boundary processes"))
            outgoing=0.0
            for p in processes
                if p.balance_kind=="reaction"
                    outgoing+=_sem_prompt_escape_channel(compilation,p,samples;step_method)["output"]
                    continue
                end
                c=only(p.contributions);op=String(compilation.source_map["contributions"]["$(p.id):$(c.store_id)"]["operator"])
                for k in 2:length(samples), (sample,dt) in _sem_step_quadrature(samples,k,step_method)
                    parts,unit=_sem_integrated_store_parts(compilation,c.store_id,sample.operator_traces[op]["root"])
                    unit=="J" || throw(ArgumentError("reference boundary is not energy"))
                    outgoing+=sum(max(-x*dt,0.0) for x in parts)
                end
            end
            outgoing
        end,expected)
    end
    for (id,expected) in section("internal_exchange_endpoint_W")
        compare("process_endpoint:"*String(id),()->begin
            op=String(compilation.source_map["processes"][String(id)]["model_operator"])
            factor=unit_conversion_factor(compilation.candidate.operators[op].outputs["value"].type.physical.unit,parse_si_unit("W"))
            Float64(last(samples).operator_traces[op]["root"])*factor
        end,expected)
    end
    origins=get(compilation.model.physical_task,"legacy_selected_closures",Dict())
    for (id,expected) in section("selected_closure_ids")
        actual=get(origins,String(id),nothing)
        valid=expected isa AbstractString && !isempty(expected)
        rows["closure:"*String(id)]=Dict{String,Any}("status"=>(actual===nothing || !valid ? "incomplete" : actual==expected ? "consistent" : "reference_mismatch"),
            "actual"=>(actual===nothing ? "unknown" : actual),"expected"=>(valid ? String(expected) : "invalid_or_missing"))
    end
    diagnostics=get(selected,"process_diagnostics",Any[])
    if !(diagnostics isa AbstractVector)
        rows["invalid:process_diagnostics"]=Dict{String,Any}("status"=>"incomplete","reason"=>"process diagnostics must be an array")
        diagnostics=Any[]
    end
    for (i,spec) in enumerate(diagnostics)
        if !(spec isa AbstractDict)
            rows["diagnostic:invalid:$i"]=Dict{String,Any}("status"=>"incomplete","reason"=>"diagnostic must be a table")
            continue
        end
        rawid=get(spec,"process_id",nothing);rawname=get(spec,"name",nothing);k=get(spec,"sample_index",nothing)
        if !(rawid isa AbstractString && !isempty(rawid) && rawname isa AbstractString && !isempty(rawname) && k isa Integer && !(k isa Bool))
            rows["diagnostic:invalid:$i"]=Dict{String,Any}("status"=>"incomplete","reason"=>"diagnostic identity or sample index is missing")
            continue
        end
        id=String(rawid);name=String(rawname);expected=get(spec,"expected",nothing);rawscale=get(spec,"reference_scale",nothing)
        scale=if expected isa Real && !(expected isa Bool) && isfinite(expected) &&
                 (rawscale===nothing || (rawscale isa Real && !(rawscale isa Bool) && isfinite(rawscale)))
            max(abs(Float64(expected)),rawscale===nothing ? abs(Float64(expected)) : Float64(rawscale),eps(Float64))
        else
            NaN
        end
        compare("diagnostic:$id:$name:$i",()->begin
            1<=k<=length(samples) || throw(BoundsError(samples,k))
            op=String(compilation.source_map["processes"][id]["model_operator"])
            Float64(samples[k].operator_traces[op]["root."*name])
        end,expected;scale=scale,tolerance=get(spec,"relative_tolerance",rtol))
    end
    # A stricter historical balance threshold is not a reason to reject an
    # otherwise measurable comparison. Recompute the actual declared
    # conserved account with exactly that threshold, including its derived
    # per-step and algebraic checks. This never supplies missing physics or
    # promotes an incomplete engineering/system evaluation.
    if balance_valid && !isempty(rows)
        strict,strict_error=try
            (semantic_conserved_report(compilation,start,trajectory;balance_tolerance=Float64(balance_tolerance)),"")
        catch err
            (nothing,sprint(showerror,err))
        end
        if strict===nothing
            rows["balance_tolerance"]=Dict{String,Any}("status"=>"incomplete","reason"=>"actual conserved trajectory cannot be reconstructed at the legacy balance tolerance: "*strict_error)
        else
            checks=Any[values(get(strict,"independent_balances",Dict()))...;
                       values(get(strict,"algebraic_relations",Dict()))...;
                       values(get(strict,"residual_relations",Dict()))...]
            failed=any(x->get(x,"status","") in ("balance_failed","step_balance_failed","constraint_failed","outside_tolerance"),checks)
            account_status=get(strict,"status","")
            rows["balance_tolerance"]=Dict{String,Any}(
                "status"=>(account_status=="computed" ? "consistent" : failed ? "reference_mismatch" : "incomplete"),
                "tolerance"=>Float64(balance_tolerance),"account_status"=>account_status,
                "scope"=>"actual declared conserved balance and relations; not a complete system or engineering assessment")
        end
    end
    status=isempty(rows) ? "not_requested" : any(r->r["status"]=="reference_mismatch",values(rows)) ? "reference_mismatch" :
        any(r->r["status"]=="incomplete",values(rows)) ? "incomplete" : "consistent"
    Dict{String,Any}("status"=>status,"comparisons"=>rows,"scope"=>"legacy reference comparison against actual conserved-core traces; not physical validation")
end

function semantic_apply_compatible_reference!(report::AbstractDict,compilation::SemanticCompilation,start::Evaluation,trajectory,reference::AbstractDict)
    if haskey(reference,"comparisons")
        return semantic_apply_reference!(report,reference)
    end
    if !haskey(compilation.model.physical_task,"legacy_model_id")
        return semantic_apply_reference!(report,reference)
    end
    comparison=semantic_legacy_reference_comparison(compilation,start,trajectory,reference)
    report["reference_comparison"]=comparison
    if comparison["status"] ∉ ("consistent","not_requested")
        report["physics_decision_before_reference"]=report["result_status"];report["result_status"]="not_evaluated"
        capability=report["capabilities"]["full_evaluation"];capability["status"]="incomplete"
        gaps=String[String(x) for x in capability["gaps"]]
        push!(gaps,comparison["status"]=="reference_mismatch" ? "independent reference mismatch" : "reference comparison incomplete");capability["gaps"]=gaps
        failure=report["assessment"]["failure"];cls=comparison["status"]=="reference_mismatch" ? "reference_mismatch" : "unknown_or_incomplete_metrics"
        classes=String[String(x) for x in failure["classes"]];filter!(!=("none"),classes);cls in classes || push!(classes,cls)
        failure["classes"]=classes;failure["classification"]=="none" && (failure["classification"]=cls)
    end
    report
end
