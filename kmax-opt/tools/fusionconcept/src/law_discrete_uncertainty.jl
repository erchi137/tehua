function _compile_process_error_sample(compilation,errors,spec)
    candidate=compilation.candidate
    operators=copy(candidate.operators)
    for (id,error) in errors
        value=spec[error["factor"]]
        error["lower"]<=value<=error["upper"] ||
            throw(ArgumentError("uncertainty sample for $(error["factor"]) is outside the model's bounds"))
        op=operators[id]
        metadata=copy(op.metadata)
        output=only(values(op.outputs)).type
        ast,root=_sem_apply_process_error(op.ast,op.root,output,op.inputs,merge(error,Dict("sample"=>value)),metadata,id)
        operators[id]=HyperOperator(id,op.layer,op.kind,op.inputs,op.outputs,ast,root,metadata)
    end
    variant=Candidate(candidate.id,candidate.name,candidate.format_version,operators,candidate.connections,
        candidate.parent_id,candidate.edit_description)
    SemanticCompilation(compilation.model,variant,compilation.source_map,compilation.report)
end

# Small exhaustive supports use the existing implicit solver on the original
# accepted time grid. Every variant takes the same compiled conservation and
# accounting path as the nominal trajectory.
function _discrete_model_variants(compilation,samples,support;step_method=:backward_euler)
    rows=get(support,"samples",nothing)
    rows isa AbstractVector && 1<=length(rows)<=4 && 2<=length(samples)<=9 &&
        first(samples).state_index.unknown_count<=128 ||
        throw(ArgumentError("native exhaustive support requires up to four scenarios, eight accepted steps and 128 unknowns"))
    get(support,"interpretation",nothing)=="exhaustive_discrete" && _q_basis(get(support,"basis",nothing)) ||
        throw(ArgumentError("the complete finite joint support and its basis must be declared"))
    candidate=compilation.candidate
    errors=Dict{String,Any}()
    factors=Set{String}()
    uncovered=Set{String}()
    for (section,key) in (("processes","model_operator"),("computed_processes","operator"),
                          ("algebraic_relations","operator"),("derived_relations","operator"),("residual_relations","operator"))
        for (id,row) in get(compilation.source_map,section,Dict())
            operator=get(row,key,nothing)
            error=operator===nothing ? Dict() : get(candidate.operators[operator].metadata,"semantic_model_error",Dict())
            if get(error,"status","")=="bounded"
                haskey(error,"sample") && throw(ArgumentError("joint propagation requires an unsampled nominal trajectory"))
                errors[operator]=error
                push!(factors,error["factor"])
            else
                push!(uncovered,id)
            end
        end
    end
    all(row->row isa AbstractDict && Set(keys(row))==factors && all(_q_number,values(row)),rows) ||
        throw(ArgumentError("every uncertainty scenario needs all actual shared model factors"))
    length(unique([Tuple(sort!(collect(row);by=first)) for row in rows]))==length(rows) ||
        throw(ArgumentError("joint uncertainty support contains repeated scenarios"))
    isempty(factors) && throw(ArgumentError("no executable model error factors are selected"))
    exact=get(support,"exact_processes",String[])
    exact isa AbstractVector && all(_q_basis,exact) && allunique(exact) && Set(exact)==uncovered &&
        (isempty(exact) || _q_basis(get(support,"exact_basis",nothing))) ||
        throw(ArgumentError("joint support lacks uncertainty coverage for "*join(sort!(collect(uncovered)),", ")))
    reports=Dict{String,Any}[]
    for spec in rows
        compiled=_compile_process_error_sample(compilation,errors,spec)
        variant=compiled.candidate
        plan=build_execution_plan(variant)
        initial=with_evaluation_inputs(variant,first(samples)) do
            s=first(samples)
            if step_method===:backward_euler
                assemble_residual(variant,s.ydot,s.y,s.time)
            else
                solved=consistent_initialize(variant,plan;y0=s.y,time=s.time,tolerance=1e-10)
                solved.status===:converged || throw(ArgumentError("uncertainty scenario has no consistent initial rate"))
                solved.evaluation
            end
        end
        steps=LawSolveResult[]
        previous=initial
        for sample in samples[2:end]
            step=with_evaluation_inputs(variant,sample) do
                solve_implicit_step(variant,previous.y,sample.time-previous.time;
                    time=sample.time,initial_guess=sample.y,tolerance=step_method===:backward_euler ? 1e-8 : 1e-10,
                    plan,step_method,previous_evaluation=previous)
            end
            step.status==:converged || throw(ArgumentError("uncertainty scenario failed the implicit solve at $(sample.time) s"))
            push!(steps,step)
            previous=step.evaluation
        end
        report=semantic_conserved_report(compiled,initial,steps;propagate_model_support=false)
        report["status"]=="computed" && report["physical_constraint_status"]!="outside_applicability" ||
            throw(ArgumentError("uncertainty scenario has unclosed balances or leaves a model domain"))
        push!(reports,report)
    end
    reports
end

function _propagate_discrete_model_support!(uncertainty,energy,engineering,physical,compilation,samples;initial_rate_known,step_method=:backward_euler)
    task=compilation.model.physical_task
    get(task,"propagate_discrete_model_support",false)===true || return
    support=get(task,"model_error_joint_support",Dict())
    data=Dict{String,Any}("status"=>"unknown","method"=>"exhaustive_discrete_joint_support")
    uncertainty["joint_model_support"]=data
    try
        initial_rate_known || throw(ArgumentError("joint support needs the actual initial rate provenance"))
        reports=_discrete_model_variants(compilation,samples,support;step_method)
        data["status"]="computed"
        data["scenario_count"]=length(reports)
        data["scope"]=support["basis"]
        for name in ("Q_sci","Q_eng")
            row=uncertainty[name]
            _q_number(row["nominal"]) || continue
            variant_energy=[r["system_energy"] for r in reports]
            values=name=="Q_sci" ? [e["Q_sci"] for e in variant_energy] : [get(e["Q_eng"],"value","unknown") for e in variant_energy]
            all(_q_number,values) || continue
            # Meter/efficiency intervals, when present, are measured on each
            # variant. A configured independent interval must remain known.
            if name=="Q_eng" || !isempty(get(task,"ledger_uncertainty",Dict()))
                values=[e[name*"_lower"] for e in variant_energy]
                all(_q_number,values) || continue
            end
            upper_values=[get(e[name=="Q_sci" ? "fusion_q" : name],"upper","unknown") for e in variant_energy]
            highs=all(_q_number,upper_values) ? upper_values : values
            lower=min(row["nominal"],minimum(values))
            upper=max(row["nominal"],maximum(highs))
            _q_number(row["lower"]) && (lower=min(lower,row["lower"]))
            _q_number(get(row,"upper",nothing)) && (upper=max(upper,row["upper"]))
            merge!(row,Dict("status"=>"bounded","lower"=>lower,"upper"=>upper,
                "method"=>"exhaustive_discrete_joint_support"))
            pop!(row,"reason",nothing)
            energy[name*"_lower"]=lower
            gain=energy[name=="Q_sci" ? "fusion_q" : name]
            gain["lower"]=lower
            gain["upper"]=upper
        end
        function propagate_margins!(nominal,extract,physical_rows)
            for (id,row) in nominal
                _q_number(get(row,"margin",nothing)) || continue
                variants=[get(extract(r),id,Dict()) for r in reports]
                values=[get(v,physical_rows ? "margin_lower" : "margin","unknown") for v in variants]
                all(_q_number,values) || continue
                lower=min(row["margin"],minimum(values))
                _q_number(get(row,"margin_lower",nothing)) && (lower=min(lower,row["margin_lower"]))
                row["margin_lower"]=lower
                upper=[get(v,physical_rows ? "margin_upper" : "margin","unknown") for v in variants]
                all(_q_number,upper) && (row["margin_upper"]=max(get(row,"margin_upper",row["margin"]),maximum(upper)))
                if any(v->get(v,"status","")=="not_met",variants)
                    row["status"]="not_met"
                    row["reason"]="at least one solved model error scenario violates the limit"
                elseif lower<0 && row["status"]=="met"
                    row["status"]="unknown"
                    row["reason"]="at least one scenario's uncertainty enclosure crosses the limit"
                end
            end
        end
        propagate_margins!(physical,r->r["physical_constraints"],true)
        propagate_margins!(Dict(id=>row for (id,row) in engineering["constraints"] if !haskey(physical,id)),
            r->r["engineering_constraints"]["constraints"],false)
        if any(row->row["status"]=="not_met",values(engineering["constraints"]))
            engineering["status"]="not_met"
        end
        any(name->uncertainty[name]["status"]=="bounded",("Q_sci","Q_eng")) && (uncertainty["status"]="bounded_where_supported")
    catch err
        err isa Union{ArgumentError,KeyError,DimensionMismatch,DomainError,SemanticAssemblyError} || rethrow()
        data["status"]="unknown"
        data["reason"]=sprint(showerror,err)
    end
end
"""Envelope of worst-in-time physical margins on already solved finite support.

The envelope is conditional on the supplied support. Missing required observations
and unevaluated model bounds stay unknown. A witnessed violation takes precedence.
"""
function finite_support_constraints(records; scope)
    isempty(records) && throw(ArgumentError("finite constraint support requires solved scenarios"))
    _q_basis(scope) || throw(ArgumentError("finite constraint support requires a basis"))
    envelope=Dict{String,Any}()
    for id in union(keys.(records)...)
        rows=[get(r,id,Dict()) for r in records]
        present=filter(!isempty,rows)
        nominal=copy(first(present))
        signature(r)=(get(r,"model",nothing),get(r,"unit",nothing),get(r,"comparison",nothing))
        status(r)=get(r,"status","unknown")
        margin(r)=get(r,"margin","unknown")
        lower(r)=get(r,"reason","")=="upstream_model_uncertainty_unquantified" ? "unknown" :
            get(r,"discrete_samples_eligible",false)===true ? margin(r) : get(r,"margin_lower","unknown")
        statuses=status.(rows)
        complete=length(present)==length(rows) && all(r->signature(r)==signature(nominal),present)
        bounds=lower.(rows)
        bounded=complete && all(_q_number,bounds) && !("outside_applicability" in statuses)
        nominal_margins=margin.(rows)
        strict=get(nominal,"comparison","") in ("<",">")
        if "outside_applicability" in statuses
            decision,reason="outside_applicability","a solved scenario leaves the declared model domain"
        elseif "not_met" in statuses
            decision,reason="not_met","a solved scenario violates the physical limit"
        elseif !bounded
            decision,reason="unknown","required observations or applicable bounds are missing from the finite support"
        elseif minimum(bounds)<0 || (strict && iszero(minimum(bounds)))
            decision,reason="unknown","an observation or model enclosure crosses the physical limit"
        else
            decision,reason="met","all solved scenarios meet the limit on the declared finite support"
        end
        envelope[id]=merge(nominal,Dict("status"=>decision,"reason"=>reason,
            "margin_lower"=>(bounded ? minimum(bounds) : "unknown"),
            "support_margin_span"=>(complete && all(_q_number,nominal_margins) ? collect(extrema(nominal_margins)) : "unknown"),
            "scenario_count"=>length(rows),"support_scope"=>scope))
    end
    envelope
end
