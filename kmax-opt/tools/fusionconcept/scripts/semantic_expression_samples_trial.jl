# Compare an unvalidated expression model with separately supplied reference
# samples in an isolated process. This is not publication or physical proof.
using FusionConceptStage01, TOML
const F=FusionConceptStage01
include(joinpath(@__DIR__,"semantic_expression_registration.jl"))

function main(args)
    length(args) in (4,5) || error("usage: CARD CANDIDATE REFERENCE_SAMPLES OUTPUT [PORTABLE_DRAFT]")
    card_path,input_path,reference_path,out=args[1:4]
    ispath(out) && error("refusing to overwrite sample report")
    card=TOML.parsefile(card_path); raw=TOML.parsefile(input_path)
    portable=haskey(card,"portable_admission")
    portable==(length(args)==5) || error("portable draft output is required exactly for portable admission")
    reference=TOML.parsefile(reference_path)
    get(reference,"schema","")=="independent_expression_samples_v1" || error("unsupported sample reference")
    !isempty(String(get(reference,"source",""))) && !isempty(String(get(reference,"method",""))) ||
        error("reference source and method must be declared")
    samples=get(reference,"samples",[]);length(samples)>=2 || error("two reference samples are required")
    register_expression_model!(raw,card;allow_unvalidated=true) || error("expression card does not match candidate ports")
    contract=F.IR.registered_semantic_contract(String(card["model_key"]))
    function sample_value(raw,declared)
        unit=String(raw["unit"])
        type=F.TypeSpec(unit,declared.shape,F.Types.TypedPhysicalType(F.Types.parse_si_unit(unit),declared.physical.shape))
        F.Types.require_type_compatible(type.physical,declared.physical;context="reference sample")
        value=F.IR.normalize_port_value(raw["value"],type)
        F.TypedPhysicalValue(value,type.physical;context="reference sample")
    end
    function typed_inputs(sample)
        values=sample["inputs"]
        Set(keys(values))==Set(contract.input_order) || error("sample inputs do not match expression contract")
        Dict(name=>sample_value(values[name],contract.input_types[name]) for name in contract.input_order)
    end
    rtol=Float64(reference["relative_tolerance"])
    tolerance_unit=String(get(reference,"absolute_tolerance_unit",contract.output_type.unit))
    atol=Float64(reference["absolute_tolerance"])*F.Types.unit_conversion_factor(
        F.Types.parse_si_unit(tolerance_unit),contract.output_type.physical.unit)
    isfinite(rtol) && isfinite(atol) && rtol>=0 && atol>=0 && (rtol>0 || atol>0) || error("invalid reference tolerance")
    outputs=Any[]; rows=Dict{String,Any}[]; normalized_inputs=[]
    magnitude(x)=x isa Real ? x : maximum(x)
    tolerance(observed,expected)=atol .+ rtol.*max.(abs.(observed),abs.(expected))
    every(predicate,x::Real)=predicate(x)
    every(predicate,x)=all(predicate,x)
    for sample in samples
        inputs=typed_inputs(sample)
        actual,_=F.IR.evaluate_registered_model(contract,inputs)
        expected=sample_value(sample["expected"],contract.output_type)
        value=F.Types.convert_physical_value(expected,actual.type;context="reference sample output").value
        observed=actual.value
        err=abs.(observed.-value)
        limit=tolerance(observed,value)
        push!(rows,Dict("label"=>String(sample["label"]),"actual"=>observed,"expected"=>value,
                        "absolute_error"=>magnitude(err),"tolerance"=>magnitude(limit),
                        "passed"=>every(identity,err.<=limit)))
        push!(outputs,observed)
        push!(normalized_inputs,Dict(name=>F.Types.convert_physical_value(
            inputs[name],contract.input_types[name].physical;context="reference sample port $name").value
            for name in contract.input_order))
    end
    changed=any(normalized_inputs[1]!=x for x in normalized_inputs[2:end])
    variation=any(!every(identity,abs.(outputs[1].-x).<=tolerance(outputs[1],x)) for x in outputs[2:end])
    negative=typed_inputs(reference["outside_domain"])
    negative_rejected=try
        !F.IR.registered_model_applicable(contract,negative)
    catch err
        err isa F.SemanticAssemblyError && err.code in ("closure_domain_uncovered","closure_domain_exit") || rethrow()
        true
    end
    passed=all(x->x["passed"],rows) && changed && variation && negative_rejected
    report=Dict("status"=>(passed ? "reference_samples_consistent_not_registered" : "sample_reference_failed"),
        "reference_source"=>String(reference["source"]),"reference_method"=>String(reference["method"]),
        "output_unit"=>contract.output_type.unit,"samples"=>rows,
        "input_changed"=>changed,"output_changed"=>variation,"outside_domain_rejected"=>negative_rejected,
        "scope"=>"comparison for declared sample inputs only; production evaluation and physical validity are not established")
    open(out,"w") do stream;TOML.print(stream,report);end
    passed || error("expression model failed independent sample comparison")
    if portable
        path=args[5]
        ispath(path) && error("refusing to overwrite portable draft")
        open(io->TOML.print(io,portable_expression_card(card);sorted=true),path,"w")
    end
end
main(ARGS)
