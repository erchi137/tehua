# Closed intervals for finite, explicitly bounded model inputs. Shared factors
# may be used more than once: dropping correlation widens the enclosure.
struct ModelInterval <: Real
    lo::Float64
    hi::Float64
    function ModelInterval(lo::Real,hi::Real=lo)
        isfinite(lo) && isfinite(hi) && lo<=hi || throw(ArgumentError("invalid model interval"))
        new(lo,hi)
    end
end
Base.isfinite(::ModelInterval)=true
Base.:*(a::Real,b::ModelInterval)=ModelInterval(a)*b
Base.:*(a::ModelInterval,b::Real)=a*ModelInterval(b)
Base.:+(a::Real,b::ModelInterval)=ModelInterval(a)+b
Base.:+(a::ModelInterval,b::Real)=a+ModelInterval(b)
Base.:-(a::Real,b::ModelInterval)=ModelInterval(a)-b
Base.:-(a::ModelInterval,b::Real)=a-ModelInterval(b)
Base.:-(a::ModelInterval)=ModelInterval(-a.hi,-a.lo)
Base.:/(a::Real,b::ModelInterval)=ModelInterval(a)/b
Base.:/(a::ModelInterval,b::Real)=a/ModelInterval(b)
Base.min(a::ModelInterval,b::ModelInterval)=ModelInterval(min(a.lo,b.lo),min(a.hi,b.hi))
Base.max(a::ModelInterval,b::ModelInterval)=ModelInterval(max(a.lo,b.lo),max(a.hi,b.hi))
Base.min(a::Real,b::ModelInterval)=min(ModelInterval(a),b)
Base.min(a::ModelInterval,b::Real)=min(a,ModelInterval(b))
Base.max(a::Real,b::ModelInterval)=max(ModelInterval(a),b)
Base.max(a::ModelInterval,b::Real)=max(a,ModelInterval(b))
Base.abs(a::ModelInterval)=ModelInterval(a.lo<=0<=a.hi ? 0.0 : min(abs(a.lo),abs(a.hi)),max(abs(a.lo),abs(a.hi)))
Base.:+(a::ModelInterval,b::ModelInterval)=ModelInterval(a.lo+b.lo,a.hi+b.hi)
Base.:-(a::ModelInterval,b::ModelInterval)=ModelInterval(a.lo-b.hi,a.hi-b.lo)
function Base.:*(a::ModelInterval,b::ModelInterval)
    lo,hi=extrema((a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi))
    ModelInterval(lo,hi)
end
Base.:/(a::ModelInterval,b::ModelInterval) =
    b.lo<=0<=b.hi ? throw(DomainError(b,"interval denominator contains zero")) :
    a*ModelInterval(inv(b.hi),inv(b.lo))
function _interval_power(a::ModelInterval,p::Real)
    a.lo>=0 && (p>=0 || a.lo>0) || throw(DomainError(a,"invalid positive-base power interval"))
    lo,hi=extrema((a.lo^p,a.hi^p))
    ModelInterval(lo,hi)
end
Base.:^(a::ModelInterval,p::Real)=_interval_power(a,p)
Base.:^(a::ModelInterval,p::Integer)=_interval_power(a,p)
Base.:^(a::ModelInterval,p::Rational)=_interval_power(a,p)
_interval(x::Real)=ModelInterval(x)
_interval(x::ModelInterval)=x
_interval_like(::Real,x)=Float64(x)
_interval_like(::ModelInterval,x)=ModelInterval(x)
_bounds(x::ModelInterval)=[x.lo,x.hi]

"""A replaceable scalar constraint with typed observation roles and documented verification."""
Base.@kwdef struct PhysicalConstraintModel
    id::String
    category::String
    activation::Vector{String}
    inputs::Dict{String,String}
    domain::Dict{String,Tuple{Float64,Float64}}
    unit::String
    comparison::String
    threshold::Union{Float64,String}
    threshold_is_rating::Bool=true
    source::String
    fidelity::String
    validation::String
    output_factor::Union{Nothing,ModelInterval}=nothing
    evaluate::Function
    automatic::Bool=false
    diagnostics::Union{Nothing,Function}=nothing
    replaces_constraint_id::String=""
    priority::Int=0
    card_digest::String=""
    card_expression::Any=nothing
    unquantified::String=""
    verification_tier::String=""
end


function _constraint_replacement_compatible(original,selected)
    original.category==selected.category && original.activation==selected.activation &&
        original.unit==selected.unit && original.comparison==selected.comparison &&
        original.threshold==selected.threshold && original.threshold_is_rating==selected.threshold_is_rating
end

physical_prediction_ports(c)=filter(kv->first(kv)!=c.threshold,c.inputs)

function constraint_limit_port(role)
    any(c->c.threshold_is_rating && c.threshold==role,values(physical_constraint_registry())) ||
        occursin(r"(?:^|_)(?:limit|threshold|rating|allowable)(?:_|$)",lowercase(role))
end

function constraint_limit_sources(observations)
    Set(row["source"] for (role,row) in observations if constraint_limit_port(role) && haskey(row,"source"))
end

function _physical_card_choice(id,observations)
    compatible=filter(collect(values(physical_constraint_registry()))) do model
        model.replaces_constraint_id==id && !isempty(model.card_digest) &&
            all(k->haskey(observations,k),keys(model.inputs))
    end
    isempty(compatible) && return nothing
    highest=maximum(model->model.priority,compatible)
    only(filter(c->c.priority==highest,compatible))
end
function register_physical_constraint!(contract::PhysicalConstraintModel;validate_only=false)
    c=deepcopy(contract)
    all(_q_basis,(c.id,c.source,c.fidelity,c.validation)) &&
        c.category in ("plasma_stability","engineering","applicability") &&
        c.comparison in ("<","<=",">",">=") && !isempty(c.activation) &&
        allunique(c.activation) && all(k->haskey(c.inputs,k),c.activation) &&
        all(k->haskey(c.inputs,k),keys(c.domain)) ||
        throw(ArgumentError("constraint requires typed activation, domain, source, fidelity and validation"))
    for (lo,hi) in values(c.domain)
        !isnan(lo) && !isnan(hi) && lo<=hi || throw(ArgumentError("invalid constraint applicability domain"))
    end
    c.output_factor===nothing || 0<=c.output_factor.lo<=1<=c.output_factor.hi ||
        throw(ArgumentError("constraint model error multiplier must include unity"))
    foreach(parse_si_unit,values(c.inputs))
    unit=parse_si_unit(c.unit)
    if c.threshold isa String
        limit_ports=isempty(c.card_digest) ? c.inputs :
            physical_constraint_registry()[c.replaces_constraint_id].inputs
        haskey(limit_ports,c.threshold) &&
            unit_conversion_factor(parse_si_unit(limit_ports[c.threshold]),unit)==1 ||
            throw(ArgumentError("a constraint threshold must use the metric unit"))
    else
        isfinite(c.threshold) || throw(ArgumentError("constraint threshold must be finite"))
    end
    haskey(physical_constraint_registry(),c.id) && throw(ArgumentError("constraint model $(c.id) already registered"))
    validate_only && return c
    physical_constraint_registry()[c.id]=c
    deepcopy(c)
end

function _physical_observation_operator(compilation,spec)
    src=String(spec["source"])
    if compilation!==nothing
        kind,id=split(src,':';limit=2)
        src=if kind=="parameter"
            "semantic_parameter_"*_sem_safe_id(id)
        elseif kind in ("store","temperature")
            compilation.source_map["stores"][id][kind=="store" ? "state_operator" : "temperature_operator"]
        elseif kind=="process"
            haskey(compilation.source_map["computed_processes"],id) ?
                compilation.source_map["computed_processes"][id]["operator"] :
                compilation.source_map["processes"][id]["model_operator"]
        else
            throw(ArgumentError("observation source is not a semantic parameter, store, temperature or process"))
        end
    end
    src
end

function _observation_upstream_bounded(candidate,source,samples)
    parents=Dict{String,Vector{String}}()
    for edge in candidate.connections
        push!(get!(parents,edge.target.operator,String[]),edge.source.operator)
    end
    visited=Set{String}()
    function admissible(id)
        id in visited && return true
        push!(visited,id)
        op=candidate.operators[id]
        error=get(op.metadata,"semantic_model_error",nothing)
        if error isa AbstractDict && !isempty(error)
            status=get(error,"status","unknown")
            status in ("exact","analytic_identity") ||
                (status=="bounded" && all(s->get(get(get(s.operator_traces,id,Dict()),
                    "model_output_uncertainty",Dict()),"status","")=="bounded",samples)) || return false
        elseif op.kind ∉ (:input_data,:time,:state) &&
                !(op.kind==:ast && all(n->n.op in _SEM_EXACT_AST_OPS ||
                    n.op in _SEM_EXACT_DOMAIN_PREDICATE_OPS,values(op.ast)))
            return false
        end
        all(admissible,get(parents,id,()))
    end
    admissible(source)
end

function _physical_observation(candidate,compilation,samples,spec,unit)
    spec isa AbstractDict && _q_basis(get(spec,"basis",nothing)) ||
        throw(ArgumentError("observation needs a typed port and physical basis"))
    src=_physical_observation_operator(compilation,spec)
    port=String(get(spec,"port","value"))
    op=candidate.operators[src]
    diagnostic=get(spec,"diagnostic",nothing)
    integral=get(spec,"cell_integral_parameter",nothing)
    multiplier=get(spec,"multiplier",1.0)
    _q_number(multiplier) && multiplier>=0 || throw(ArgumentError("invalid observation multiplier"))
    measure=if integral===nothing
        nothing
    else
        compilation!==nothing && diagnostic===nothing ||
            throw(ArgumentError("cell-integrated observations need a semantic field port"))
        candidate.operators["semantic_parameter_"*_sem_safe_id(integral)]
    end
    input_unit=if diagnostic===nothing
        type=op.outputs[port].type.physical
        if measure===nothing
            require_type_compatible(type,TypeSpec(unit,:scalar).physical;context="physical observation $src.$port")
            type.unit
        else
            type.shape.location==:cells && isempty(type.shape.component_extents) ||
                throw(ArgumentError("cell integral needs a scalar cell field"))
            require_type_compatible(measure.outputs["value"].type.physical,
                TypedPhysicalType(parse_si_unit("m^3"),type.shape);context="physical observation cell measure")
            type.unit
        end
    else
        op.kind==:ast && diagnostic isa AbstractString && !isempty(diagnostic) ||
            throw(ArgumentError("a physical diagnostic must come from a saved AST trace"))
        diagnostics=get(Dict(:shell_reversal_diagnostic=>_FRC_STABILITY_DIAGNOSTIC_UNITS,
            :shell_toroidal_diagnostic=>_TOROIDAL_DIAGNOSTIC_UNITS,
            :shell_toroidal_3d_diagnostic=>_TOROIDAL_DIAGNOSTIC_UNITS,
            :shell_toroidal_vacuum_diagnostic=>_TOROIDAL_DIAGNOSTIC_UNITS,
            :shell_sol_fraction=>_SOL_DIAGNOSTIC_UNITS,:shell_density_sol=>_SOL_DIAGNOSTIC_UNITS,
            :shell_recycled_sol=>_RECYCLED_SOL_UNITS,:shell_recycled_loss=>_RECYCLED_SOL_UNITS,
            :shell_reactive_sol=>_H_SOL_UNITS,:shell_reactive_loss=>_H_SOL_UNITS,
            :shell_hydrogen_sol=>_H_SOL_UNITS,:shell_hydrogen_loss=>_H_SOL_UNITS,
            :shell_sol_state_for_fraction=>_SOL_DIAGNOSTIC_UNITS),op.ast[op.root].op,Dict{String,String}())
        haskey(diagnostics,diagnostic) || throw(ArgumentError("unregistered physical diagnostic $diagnostic"))
        parse_si_unit(diagnostics[diagnostic])
    end
    multiplier_unit=get(spec,"multiplier_unit","1")
    measure===nothing && multiplier_unit!="1" && throw(ArgumentError("a dimensional observation multiplier needs a cell integral"))
    expected=measure===nothing ? unit : "("*unit*")/(m^3*("*multiplier_unit*"))"
    factor=unit_conversion_factor(input_unit,parse_si_unit(expected))
    function sample_value(s)
        if op.kind==:input_data
            s.operator_traces[src]["input_values"][port]
        elseif op.kind==:state && port=="value"
            block=only(b for b in s.state_index.blocks if b.operator_id==src)
            _state_value_shape(block,view(s.y,block.value_range))
        elseif op.kind==:ast
            s.operator_traces[src][diagnostic===nothing ? op.root : op.root*"."*diagnostic]
        else
            throw(ArgumentError("physical observations require a saved scalar value"))
        end
    end
    nominal=map(samples) do s
        v=sample_value(s)
        if measure!==nothing
            volumes=s.operator_traces[measure.id]["input_values"]["value"]
            v=dot(volumes,v)
        end
        _q_number(v) || throw(ArgumentError("nonfinite physical observation $src.$port"))
        Float64(v)*factor*multiplier
    end
    uncertainty=get(spec,"uncertainty",nothing)
    bounds=if get(spec,"trace_pitch_interval",false)
        op.kind==:ast && op.ast[op.root].op==:shell_toroidal_3d_diagnostic &&
            unit=="1" && diagnostic===nothing && uncertainty===nothing && multiplier==1 ||
            throw(ArgumentError("invalid traced edge pitch observation"))
        complete=all(s->haskey(s.operator_traces[src],op.root*".edge_pitch_lower"),samples)
        !complete ? nothing : map(samples,nominal) do sample,value
            trace=sample.operator_traces[src]
            lo=trace[op.root*".edge_pitch_lower"]
            hi=trace[op.root*".edge_pitch_upper"]
            all(isfinite,(lo,hi)) && 0<=lo<=value<=hi || throw(DomainError(value,"invalid pitch range"))
            ModelInterval(lo,hi)
        end
    elseif haskey(spec,"sample_envelope")
        edges=spec["sample_envelope"]
        length(edges)==2 && uncertainty===nothing || throw(ArgumentError("invalid observation envelope"))
        lo,hi=map(edges) do edge
            _physical_observation(candidate,compilation,samples,
                Dict("source"=>edge,"basis"=>spec["basis"]),unit).nominal
        end
        all(lo .<= nominal .<= hi) || throw(DomainError(nominal,"observation outside its sampled envelope"))
        ModelInterval.(lo,hi)
    elseif uncertainty isa AbstractDict
        _model_observation_bounds(nominal,uncertainty,unit)
    elseif op.kind in (:input_data,:ast)
        model_error=get(op.metadata,"semantic_model_error",nothing)
        direct=all(e->e.target.operator!=src || candidate.operators[e.source.operator].kind in (:input_data,:time),
            candidate.connections)
        checked=direct && model_error isa AbstractDict && all(s->get(get(
            s.operator_traces[src],"model_output_uncertainty",Dict()),"status","")=="bounded",samples)
        checked && diagnostic===nothing ? _direct_relative_bounds(nominal,model_error) : nothing
    else
        nothing
    end
    upstream_bounded=bounds!==nothing || _observation_upstream_bounded(candidate,src,samples)
    # A prescribed scalar with a singleton enclosure contributes no
    # within-scenario spread. It can coexist with sampled states without
    # dropping a nonzero interval, or treating a fitted output as fixed.
    fixed_input=op.kind==:input_data && measure===nothing && bounds!==nothing &&
        all(i->bounds[i].lo==nominal[i]==bounds[i].hi,eachindex(nominal))
    (nominal=nominal,bounds=bounds,upstream_bounded=upstream_bounded,fixed_input=fixed_input,source=src*"."*something(diagnostic,port))
end

function _model_observation_bounds(nominal, error, unit)
    _q_basis(get(error,"basis",nothing)) || throw(ArgumentError("uncertainty needs a physical basis"))
    mode=get(error,"effect",nothing)
    lo,hi=get(error,"lower",nothing),get(error,"upper",nothing)
    all(_q_number,(lo,hi)) && lo<=0<=hi || throw(ArgumentError("deviation interval must include zero"))
    if mode=="additive_output"
        scale=unit_conversion_factor(parse_si_unit(String(error["unit"])),parse_si_unit(unit))
        return [ModelInterval(v)+ModelInterval(lo*scale,hi*scale) for v in nominal]
    elseif mode=="relative_output" && get(error,"unit",nothing)=="1"
        return [ModelInterval(v)*ModelInterval(1+lo,1+hi) for v in nominal]
    end
    throw(ArgumentError("unsupported uncertainty effect or unit"))
end

function _direct_relative_bounds(nominal,error)
    get(error,"status","")=="bounded" && get(error,"effect","")=="relative_output" &&
        get(error,"input_dependence","")=="constant" && !haskey(error,"sample") || return nothing
    _model_observation_bounds(nominal,error,"1")
end

function _verify_physical_card_bindings(c,candidate,compilation,specs)
    isempty(c.card_digest) && return
    forbidden=Set(_physical_observation_operator(compilation,row) for (role,row) in specs
        if (constraint_limit_port(role) || role==c.threshold) && haskey(row,"source"))
    pending=String[_physical_observation_operator(compilation,specs[k]) for k in keys(c.inputs)]
    visited=Set{String}()
    parents=Dict{String,Vector{String}}()
    for edge in candidate.connections
        push!(get!(parents,edge.target.operator,String[]),edge.source.operator)
    end
    while !isempty(pending)
        id=pop!(pending)
        id in visited && continue
        id in forbidden && throw(ArgumentError("constraint_limit_input: prediction depends on limit operator $id"))
        push!(visited,id)
        append!(pending,get(parents,id,String[]))
    end
end

function _constraint_record(c,candidate,compilation,samples,specs)
    required_units=copy(c.inputs)
    c.threshold isa String && (required_units[c.threshold]=c.unit)
    required=sort!(collect(keys(required_units)))
    record=Dict{String,Any}("model"=>c.id,"category"=>c.category,"unit"=>c.unit,
        "comparison"=>c.comparison,"threshold_basis"=>c.source,"fidelity"=>c.fidelity,
        "validation"=>c.validation,"required"=>true,"status"=>"unknown",
        "margin_lower"=>"unknown","source"=>c.id,"source_kind"=>"registered_physical_model")
    isempty(c.card_digest) || merge!(record,Dict("card_digest"=>c.card_digest,
        "card_priority"=>c.priority,"unquantified"=>c.unquantified,"verification_tier"=>c.verification_tier))
    missing=setdiff(required,collect(keys(specs)))
    isempty(missing) || return merge!(record,Dict("reason"=>"required physical observations unavailable","missing"=>missing))
    _verify_physical_card_bindings(c,candidate,compilation,specs)
    observations=Dict(k=>_physical_observation(candidate,compilation,samples,specs[k],required_units[k]) for k in required)
    record["observation_sources"]=Dict(k=>observations[k].source for k in required)
    unavailable=filter(k->observations[k].bounds===nothing,required)
    isempty(unavailable) || (record["unbounded_observations"]=unavailable)
    c.output_factor===nothing && (record["model_error_bound_missing"]=true)
    for key in sort!(collect(keys(c.domain)))
        lo,hi=c.domain[key]
        for (i,v) in enumerate(observations[key].nominal)
            lo<=v<=hi && continue
            lim=v<lo ? lo : hi
            return merge!(record,Dict("status"=>"outside_applicability","reason"=>"$key outside the model domain",
                "observation"=>key,"worst_value"=>v,"threshold"=>lim,"comparison"=>(v<lo ? ">=" : "<="),
                "margin"=>(v<lo ? v-lo : hi-v),"unit"=>c.inputs[key],"time_s"=>samples[i].time))
        end
    end
    upper=startswith(c.comparison,"<")
    violates(m)=m<0 || (c.comparison in ("<",">") && iszero(m))
    limit(x)=c.threshold isa String ? x[c.threshold] : c.threshold
    predict(x)=c.evaluate(Dict(k=>x[k] for k in keys(c.inputs)))
    margins=ConstraintMargin[]
    lower=Float64[]
    higher=Float64[]
    reported_values=ModelInterval[]
    for i in eachindex(samples)
        x=Dict(k=>observations[k].nominal[i] for k in required)
        metric=Float64(predict(x));threshold=limit(x)
        isfinite(metric) && isfinite(threshold) || throw(ArgumentError("nonfinite physical margin"))
        push!(margins,ConstraintMargin(c.id,metric,threshold,upper ? threshold-metric : metric-threshold,c.unit))
        all(k->observations[k].bounds!==nothing,required) && c.output_factor!==nothing || continue
        box=Dict(k=>observations[k].bounds[i] for k in required)
        if !all(k->c.domain[k][1]<=box[k].lo<=box[k].hi<=c.domain[k][2],keys(c.domain))
            invalid=get!(record,"interval_outside_domain",String[])
            for k in sort!(collect(keys(c.domain)))
                c.domain[k][1]<=box[k].lo<=box[k].hi<=c.domain[k][2] || k in invalid || push!(invalid,k)
            end
            continue
        end
        b=try
            _interval(predict(box))*c.output_factor
        catch err
            err isa DomainError || rethrow()
            continue
        end
        t=_interval(limit(box))
        margin=upper ? t-b : b-t
        push!(lower,margin.lo)
        push!(higher,margin.hi)
        push!(reported_values,b)
    end
    i=argmin(m.margin for m in margins)
    if c.diagnostics!==nothing
        record["diagnostics"]=c.diagnostics(Dict(k=>observations[k].nominal[i] for k in required))
    end
    m=margins[i]
    bounded=length(lower)==length(samples)
    upstream_bounded=all(k->observations[k].upstream_bounded,required)
    record["discrete_samples_eligible"]=upstream_bounded && !isempty(unavailable) &&
        all(k->observations[k].bounds===nothing || observations[k].fixed_input,required) &&
        c.output_factor!==nothing && c.output_factor.lo==c.output_factor.hi==1.0
    worst=bounded ? min(m.margin,minimum(lower)) : "unknown"
    status=violates(m.margin) ? "not_met" : bounded && !violates(worst) ? "met" : "unknown"
    merge!(record,Dict("status"=>status,"nominal_value"=>m.value,"worst_value"=>m.value,"threshold"=>m.threshold,
        "margin"=>m.margin,"margin_lower"=>worst,"time_s"=>samples[i].time,
        "uncertainty_status"=>(bounded ? "bounded" : "unknown")))
    if bounded
        j=argmin(lower)
        record["margin_upper"]=max(m.margin,minimum(higher))
        record["worst_bound_time_s"]=samples[j].time
        record["value_bounds_at_worst_margin"]=_bounds(reported_values[j])
    else
        record["reason"]=upstream_bounded ? "model or observation bounds are missing or leave the applicability domain" :
            "upstream_model_uncertainty_unquantified"
    end
    bounded && status=="unknown" && (record["reason"]="the uncertainty enclosure crosses the physical limit")
    status=="not_met" && (record["reason"]=c.id*" limit exceeded")
    record
end

function physical_constraint_assessment(candidate,samples,task;compilation=nothing)
    records=Dict{String,Any}()
    observations=get(task,"physical_observations",nothing)
    domains=get(task,"physical_model_domains",Dict())
    observations===nothing && isempty(domains) && return records
    observations isa AbstractDict || throw(ArgumentError("physical_observations must be a table"))
    domains isa AbstractDict || throw(ArgumentError("physical_model_domains must be a table"))
    replacements=get(task,"physical_constraint_models",Dict{String,String}())
    replacements isa AbstractDict || throw(ArgumentError("physical_constraint_models must map limit to registered implementation"))
    for (id,replacement) in replacements
        original=physical_constraint_registry()[id]
        selected=physical_constraint_registry()[replacement]
        _constraint_replacement_compatible(original,selected) ||
            throw(ArgumentError("replacement changes applicability signature or limit for $id"))
    end
    for id in sort!(collect(keys(physical_constraint_registry())))
        (physical_constraint_registry()[id].automatic || haskey(replacements,id)) || continue
        c=physical_constraint_registry()[get(replacements,id,id)]
        all(k->haskey(observations,k),c.activation) || continue
        records[id]=try
            fallback=get(_PHYSICAL_SCREEN_FALLBACKS,id,nothing)
            card=haskey(replacements,id) ? nothing : _physical_card_choice(id,observations)
            if card!==nothing
                c=card
            elseif !haskey(replacements,id) && fallback!==nothing &&
                    !all(k->haskey(observations,k),keys(c.inputs)) &&
                    all(k->haskey(observations,k),keys(physical_constraint_registry()[fallback].inputs))
                c=physical_constraint_registry()[fallback]
            end
            window=c.id==fallback ? get(get(task,"physical_screen_windows",Dict()),c.id,nothing) : nothing
            if window===nothing
                _constraint_record(c,candidate,compilation,samples,observations)
            else
                lo,hi=window["start_s"],window["end_s"]
                _q_number(lo) && _q_number(hi) && lo<=hi && _q_basis(get(window,"basis",nothing)) ||
                    throw(ArgumentError("invalid physical screen window"))
                selected=filter(s->lo<=s.time<=hi,samples)
                isempty(selected) && throw(ArgumentError("physical screen window contains no accepted samples"))
                merge!(_constraint_record(c,candidate,compilation,selected,observations),
                    Dict("screen_window"=>window,"screen_sample_count"=>length(selected)))
            end
        catch err
            err isa Union{ArgumentError,KeyError,DimensionMismatch,DomainError} || rethrow()
            Dict{String,Any}("status"=>"unknown","category"=>c.category,"model"=>c.id,"required"=>true,
                "margin_lower"=>"unknown","reason"=>sprint(showerror,err))
        end
    end
    for (model,predicates) in domains
        _q_basis(model) && predicates isa AbstractVector && !isempty(predicates) ||
            throw(ArgumentError("a physical model domain requires an ID and executable predicates"))
        for (i,predicate) in enumerate(predicates)
            id="domain:"*model*":"*string(i)
            role=String(predicate["quantity"])
            unit=String(predicate["unit"])
            comparison=String(predicate["comparison"])
            comparison in ("<","<=",">",">=") || throw(ArgumentError("invalid physical domain comparison"))
            threshold=predicate["value"]
            _q_number(threshold) && _q_basis(get(predicate,"basis",nothing)) ||
                throw(ArgumentError("physical domain needs a finite limit and basis"))
            row=Dict{String,Any}("model"=>model,"category"=>"applicability","observation"=>role,
                "unit"=>unit,"threshold"=>threshold,"comparison"=>comparison,
                "threshold_basis"=>predicate["basis"],"required"=>true,"margin_lower"=>"unknown")
            records[id]=row
            try
                x=_physical_observation(candidate,compilation,samples,observations[role],unit)
                upper=startswith(comparison,"<")
                strict=comparison in ("<",">")
                nominal=upper ? threshold .- x.nominal : x.nominal .- threshold
                j=argmin(nominal)
                worst=x.bounds===nothing ? "unknown" :
                    minimum(upper ? threshold-b.hi : b.lo-threshold for b in x.bounds)
                violates(m)=m<0 || (strict && iszero(m))
                status=violates(nominal[j]) ? "outside_applicability" :
                    worst isa Real && !violates(worst) ? "met" : "unknown"
                merge!(row,Dict("status"=>status,"worst_value"=>x.nominal[j],"nominal_value"=>x.nominal[j],
                    "margin"=>nominal[j],"margin_lower"=>worst,"time_s"=>samples[j].time,"source"=>x.source,
                    "discrete_samples_eligible"=>x.upstream_bounded && x.bounds===nothing,
                    "uncertainty_status"=>(x.bounds===nothing ? "unknown" : "bounded")))
                if x.bounds!==nothing
                    row["margin_upper"]=maximum((nominal[j],
                        minimum(upper ? threshold-b.lo : b.hi-threshold for b in x.bounds)))
                end
                status=="met" || (row["reason"]="$model: $role violates or lacks a bound inside $comparison $threshold $unit")
            catch err
                err isa Union{ArgumentError,KeyError,DimensionMismatch,DomainError} || rethrow()
                row["status"]="unknown"
                row["reason"]=sprint(showerror,err)
            end
        end
    end
    records
end

function merge_physical_constraints!(engineering,applicability,records)
    isempty(records) && return
    limits=get!(engineering,"constraints",Dict{String,Any}())
    any(id->haskey(limits,id),keys(records)) && throw(ArgumentError("physical constraints collide with declared constraints"))
    for (id,row) in records
        row["category"]=="applicability" || (limits[id]=row)
    end
    statuses=[r["status"] for r in values(records)]
    outside="outside_applicability" in statuses
    failed="not_met" in statuses
    missing="unknown" in statuses || outside
    if failed || outside
        engineering["status"]="not_met"
        engineering["reason"]="registered physical limit or applicability domain exceeded"
    elseif missing && engineering["status"]!="not_met"
        engineering["status"]="incomplete"
        engineering["reason"]="registered physical constraint evidence is unknown"
    elseif engineering["status"]=="not_evaluated" && any(r->r["category"]!="applicability",values(records))
        engineering["status"]="computed"
        engineering["reason"]="applicable registered constraints met"
    end
    outside && (applicability["status"]="outside_executable_declared_domains")
    applicability["registered_physical_constraints"]=records
end

function physical_issue_records(records,applicability,uncertainty)
    failure_reasons=Dict{String,Any}[]
    model_gaps=Dict{String,Any}[]
    missing_required_metrics=String[]
    for id in sort!(collect(keys(records)))
        row=records[id]
        status=row["status"]
        issue=merge(Dict("constraint"=>id),row)
        status=="unknown" && get(row,"required",true)===true && !_q_number(get(row,"margin",nothing)) &&
            push!(missing_required_metrics,String(id))
        status in ("not_met","outside_applicability") && push!(failure_reasons,issue)
        (status in ("unknown","outside_applicability") || get(row,"uncertainty_status","")=="unknown") &&
            push!(model_gaps,issue)
    end
    for check in get(applicability,"checks",Any[])
        get(check,"status","")=="within_executable_declared_domains" && continue
        push!(model_gaps,Dict{String,Any}("category"=>"applicability","check"=>check,
            "reason"=>get(check,"reason","executable closure applicability is unverified")))
    end
    joint=get(uncertainty,"joint_model_support",nothing)
    joint isa AbstractDict && joint["status"]=="unknown" &&
        push!(model_gaps,merge(Dict("category"=>"joint_model_uncertainty"),joint))
    for name in ("Q_sci","Q_eng")
        row=uncertainty[name]
        row["status"]=="unknown" || continue
        push!(model_gaps,merge(Dict("metric"=>name,"category"=>"gain_uncertainty"),row))
    end
    (;failure_reasons,model_gaps,missing_required_metrics)
end

function physical_constraint_status(records)
    isempty(records) && return "not_declared"
    statuses=[row["status"] for row in values(records)]
    "outside_applicability" in statuses && return "outside_applicability"
    "not_met" in statuses && return "not_met"
    "unknown" in statuses && return "unknown"
    "met"
end

function apply_physical_decision!(capabilities,issues)
    capabilities["physical_evidence_complete"]=isempty(issues.model_gaps) && isempty(issues.failure_reasons)
    if hasproperty(issues,:missing_required_metrics) && !isempty(issues.missing_required_metrics)
        capabilities["full_evaluation"]["status"]="incomplete"
    end
    isempty(issues.failure_reasons) && return
    capabilities["result_status"]="not_met"
    haskey(capabilities,"fusion_exploration_ready") && (capabilities["fusion_exploration_ready"]=false)
end
