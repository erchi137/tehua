# Register validated typed-expression cards through the ordinary semantic
# model registry. Include where `F = FusionConceptStage01` is defined.
include(joinpath(@__DIR__, "semantic_typed_expression.jl"))

function portable_expression_card(card)
    inputs=Dict(String(k)=>F.IR.parse_port_type(port) for (k,port) in card["inputs"])
    output=F.IR.parse_port_type(card["output"])
    merge(Dict{String,Any}(card["portable_admission"]),Dict{String,Any}(
        "id"=>card["model_key"],"kind"=>"process_closure","category"=>card["category"],
        "priority"=>card["priority"],"fidelity"=>card["fidelity"],"source"=>card["source"],
        "assumptions"=>card["assumptions"],"inputs"=>card["inputs"],"outputs"=>Dict("value"=>card["output"]),
        "expression"=>portable_reference_expression(card["expression"],inputs,output)))
end

function portable_expression_signatures(raw,card)
    sem=raw["semantic"]
    processes=filter(p->get(p,"model_card_category","")==card["category"],get(sem,"computed_processes",[]))
    isempty(processes) && return Dict{String,Any}[]
    compilation=F.lower_semantic_model(raw)
    expected=Dict(k=>F.IR.parse_port_type(p) for (k,p) in card["inputs"])
    output=F.IR.parse_port_type(card["output"])
    matches=Dict{String,Any}[]
    for process in processes
        signature=F.closure_request_signature(process,compilation)
        signature===nothing && continue
        actual=Dict(k=>F.IR.parse_port_type(p) for (k,p) in signature["inputs"])
        keys(actual)==keys(expected) && all(k->F.card_compatible(actual[k],expected[k]),keys(expected)) &&
            F.card_compatible(F.IR.parse_port_type(signature["output"]),output) && push!(matches,signature)
    end
    matches
end

function expression_input_type(model, ref)
    startswith(ref, "parameter:") && return model.parameters[ref[11:end]].type
    startswith(ref, "store:") && return model.stores[ref[7:end]].type
    if startswith(ref, "temperature:")
        store = model.stores[ref[13:end]]
        store.thermal || throw(ArgumentError("temperature binding is not a thermal store"))
        return F.TypeSpec("K", :scalar)
    end
    throw(ArgumentError("unsupported expression model input binding"))
end

function expression_card_type_compatible(model, card)
    category = String(card["category"])
    expected = Dict(String(name)=>F.TypeSpec(String(spec["unit"]), Symbol(spec["shape"]))
                    for (name,spec) in card["inputs"])
    all(t->t.shape == :scalar, values(expected)) || return false
    processes = vcat(collect(values(model.computed_processes)), collect(values(model.conserved_processes)))
    for process in processes
        process.required_closure_category == category || continue
        Set(keys(process.inputs)) == Set(keys(expected)) || continue
        try
            for (name, ref) in process.inputs
                actual = expression_input_type(model, ref)
                F.Types.require_type_compatible(expected[name].physical, actual.physical;
                                          context="expression card input $name")
            end
            return true
        catch err
            err isa Union{ArgumentError, DimensionMismatch, KeyError} || rethrow()
        end
    end
    false
end

"""Preflight raw declarations before parsing a model with a missing closure.

The ordinary semantic parser and lowerer still run afterward; this does not
replace their type, account, or conservation checks.
"""
function expression_card_type_compatible(raw::AbstractDict, card)
    sem=get(raw,"semantic",nothing);sem isa AbstractDict || return false
    issubset(get(card,"required_conditions",String[]),get(sem,"mechanism_conditions",String[])) || return false
    haskey(card,"portable_admission") && return !isempty(portable_expression_signatures(raw,card))
    expected=Dict(String(name)=>F.TypeSpec(String(spec["unit"]),Symbol(spec["shape"]))
                  for (name,spec) in card["inputs"])
    all(t->t.shape==:scalar,values(expected)) || return false
    declarations=Dict{Tuple{String,String},Any}()
    for (field,kind) in (("parameters","parameter"),("stores","store"))
        for item in get(sem,field,[])
            key=(kind,String(get(item,"id","")))
            isempty(key[2]) && return false
            haskey(declarations,key) && return false
            declarations[key]=item
        end
    end
    processes=vcat(get(sem,"computed_processes",[]),get(sem,"conserved_processes",[]))
    for process in processes
        get(process,"required_closure_category","")==card["category"] || continue
        inputs=get(process,"inputs",Dict())
        Set(keys(inputs))==Set(keys(expected)) || continue
        try
            for (name,ref) in inputs
                if String(ref)=="time"
                    F.Types.require_type_compatible(expected[name].physical,F.TypeSpec("s",:scalar).physical;
                                              context="raw expression time input $name")
                    continue
                end
                parts=split(String(ref),":";limit=2);length(parts)==2 || error("invalid binding")
                kind,id=parts
                if kind=="temperature"
                    decl=declarations[("store",id)]
                    legacy=get(decl,"quantity","")=="energy" && !haskey(decl,"shape")
                    Bool(get(decl,"thermal",legacy)) || error("non-thermal temperature source")
                    actual=F.TypeSpec("K",:scalar)
                elseif kind=="rate"
                    decl=declarations[("store",id)]
                    get(decl,"state_role","differential")=="differential" || error("rate is not differential")
                    get(decl,"shape","")=="scalar" || error("rate is not scalar")
                    actual=F.TypeSpec("("*String(decl["unit"])*")/s",:scalar)
                else
                    kind in ("store","parameter") || error("unsupported binding")
                    actual=F.IR.parse_port_type(declarations[(kind,id)])
                end
                F.Types.require_type_compatible(expected[name].physical,actual.physical;
                                          context="raw expression card input $name")
            end
            return true
        catch err
            err isa Union{ArgumentError,DimensionMismatch,KeyError,ErrorException} || rethrow()
        end
    end
    false
end

"""Register an expression card; unvalidated cards are only for isolated trials."""
function register_expression_model!(model, card; allow_unvalidated=false)
    get(card,"schema","")=="typed_reference_expression_v1" || error("unsupported expression model card")
    status=String(get(card,"status",""))
    (status=="validated" || (allow_unvalidated && status=="unvalidated")) || error("model is not validated")
    if haskey(card,"portable_admission")
        for key in ("required_conditions","predicates","trajectory_check","temperature_from_domain_K")
            haskey(card,key) && !isempty(card[key]) &&
                throw(ArgumentError("portable process cards require their complete applicability in SI port bounds ($key)"))
        end
        eligibility=get(get(model,"semantic",Dict()),"mechanism_conditions",String[])
        issubset(get(card,"required_conditions",String[]),eligibility) || return false
        signatures=portable_expression_signatures(model,card)
        isempty(signatures) && return false
        raw=portable_expression_card(card)
        bytes=sprint(io->TOML.print(io,raw;sorted=true))
        request=F.ModelContractRequest("process_closure",card["category"],String[],Dict{String,Any}("signatures"=>signatures))
        lock(F.current_registry_context().lock) do
            prepared=F.prepare_model_card(raw,F.card_content_digest(codeunits(bytes));request)
            F.model_card_conflicts([F.loaded_card_priorities();prepared])
            F.publish_model_card!(prepared)
        end
        return true
    end
    expression_card_type_compatible(model,card) || return false
    order=String.(card["input_order"])
    types=Dict(String(name)=>F.TypeSpec(String(spec["unit"]), Symbol(spec["shape"]))
               for (name,spec) in card["inputs"])
    Set(order)==Set(keys(types)) && length(order)==length(types) || error("expression input order mismatch")
    out=F.TypeSpec(String(card["output"]["unit"]), Symbol(card["output"]["shape"]))
    out.shape==:scalar || error("expression output must be scalar")
    evaluator=typed_reference_evaluator(card["expression"],types,out)
    assumptions=String.(card["assumptions"]);isempty(assumptions) && error("reference assumptions missing")
    conditions=Dict{String,Any}[Dict{String,Any}(String(k)=>v for (k,v) in c)
                                for c in card["applicability"]]
    predicates=[]
    for spec in get(card,"predicates",[])
        comparison=String(spec["comparison"])
        comparison in (">",">=","<","<=") || error("unsupported expression comparison")
        lt,lf=compile_reference_expression(spec["left"],types)
        rt,rf=compile_reference_expression(spec["right"],types)
        F.Types.is_global_scalar(lt.shape) && F.Types.is_global_scalar(rt.shape) || error("predicate values must be scalar")
        F.Types.unit_compatible(lt.unit,rt.unit) || throw(DimensionMismatch("predicate units differ"))
        push!(predicates,(comparison,lf,rf))
    end
    isempty(conditions) && isempty(predicates) && error("explicit applicability conditions required")
    if haskey(types,"temperature_from")
        bounds=Float64.(card["temperature_from_domain_K"])
        length(bounds)==2 || error("temperature domain requires two values")
        tmin,tmax=bounds
    else
        tmin,tmax=NaN,NaN
    end
    key=String(card["model_key"])
    trajectory_name=String(get(card,"trajectory_check","none"))
    trajectory_check = if trajectory_name=="none"
        nothing
    elseif trajectory_name=="temperature_variation_time"
        all(haskey(types,k) for k in ("temperature_from","temperature_to","variation_time")) ||
            error("temperature variation check requires both temperatures and a declared timescale")
        F.IR.r05_cylinder_trajectory_applicability
    else
        error("unsupported expression trajectory applicability check")
    end
    contract=F.ClosureContract(key,String(card["category"]),key,types,order,Dict{String,Float64}(),
        out,NaN,tmin,tmax,true,Int(card["priority"]),String(card["fidelity"]),
        String(card["uncertainty"]),String(card["source"]),assumptions,conditions)
    F.register_semantic_model!(contract, values -> begin
        env=Dict(name=>F.TypedPhysicalValue(values[index],types[name].physical;
                    context="registered expression input $name") for (index,name) in enumerate(order))
        (evaluator(env).value,Dict{String,Any}())
    end; applicability_check=values -> begin
        env=Dict(name=>F.TypedPhysicalValue(values[name],types[name].physical;
                    context="expression applicability input $name") for name in order)
        all(predicates) do (op,left,right)
            a=left(env); b=right(env)
            x=Float64(a.value); y=Float64(b.value)*F.Types.unit_conversion_factor(b.type.unit,a.type.unit)
            op==">" ? x>y : op==">=" ? x>=y : op=="<" ? x<y : x<=y
        end
    end, trajectory_applicability_check=trajectory_check,
       applicability_description=String(card["applicability_description"]))
    true
end
