# Generic expression compiler for source-derived models.
# This is a building block only: it does not publish or validate a model.
# Include in a module where `F = FusionConceptStage01` is defined.

"""Compile an explicit expression tree using the existing physical type system.

Supported leaves: input {name}, constant {value, unit}. Supported operations:
add/subtract/multiply/divide, negate, power with a literal exponent, and log/exp
of a dimensionless scalar. The tree is data, never arbitrary Julia source.
Returns `(type, evaluate)`; evaluate accepts Dict{String,TypedPhysicalValue}.
"""
function compile_reference_expression(tree::AbstractDict, input_types::AbstractDict)
    op = String(get(tree, "op", ""))
    if op == "input"
        name = String(tree["name"])
        haskey(input_types, name) || throw(ArgumentError("expression references undeclared input $name"))
        ty = input_types[name].physical
        return ty, env -> begin
            value = env[name]
            F.Types.require_type_compatible(value.type, ty; context="reference expression input $name")
            F.Types.convert_physical_value(value, ty; context="reference expression input $name")
        end
    elseif op == "constant"
        value = tree["value"]
        value isa Real && !(value isa Bool) && isfinite(value) || throw(ArgumentError("constant must be finite"))
        unit = String(tree["unit"])
        ty = F.TypeSpec(unit, :scalar).physical
        return ty, env -> F.TypedPhysicalValue(Float64(value), ty; context="reference constant")
    end
    children = get(tree, "args", Any[])
    children isa AbstractVector || throw(ArgumentError("expression args must be an array"))
    compiled = [compile_reference_expression(child, input_types) for child in children]
    if op in ("log", "exp")
        length(compiled)==1 || throw(ArgumentError("$op requires one argument"))
        ty, fn = only(compiled)
        F.Types.is_global_scalar(ty.shape) || throw(DimensionMismatch("$op requires a scalar"))
        F.Types.unit_compatible(ty.unit, F.Types.SI_UNITY) || throw(DimensionMismatch("$op requires a dimensionless argument"))
        out = F.TypeSpec("1", :scalar).physical
        return out, env -> begin
            x = fn(env)
            number = Float64(x.value) * F.Types.unit_conversion_factor(x.type.unit, F.Types.SI_UNITY)
            op == "log" && number <= 0 && throw(DomainError(number, "log requires a positive argument"))
            result = op == "log" ? log(number) : exp(number)
            F.TypedPhysicalValue(result, out; context="reference expression $op")
        end
    end
    operation = Symbol(op)
    operation in (:add, :subtract, :multiply, :divide, :negate, :power) ||
        throw(ArgumentError("unsupported reference expression operator $op"))
    exponent = operation == :power ? get(tree, "exponent", nothing) : 1
    exponent isa Real && !(exponent isa Bool) && isfinite(exponent) ||
        throw(ArgumentError("power exponent must be a finite literal"))
    types = F.Types.TypedPhysicalType[x[1] for x in compiled]
    out = F.Types.infer_primitive_type(operation, types; exponent=exponent, context="reference expression")
    return out, env -> F.Types.typed_primitive(operation, F.TypedPhysicalValue[x[2](env) for x in compiled];
                                         exponent=exponent, context="reference expression")
end

"""Compile and unit-check a typed expression against its declared output."""
function typed_reference_evaluator(expression::AbstractDict, input_types::AbstractDict, output_type)
    inferred, evaluate = compile_reference_expression(expression, input_types)
    F.Types.require_type_compatible(inferred, output_type.physical; context="reference expression output")
    values -> begin
        result = evaluate(values)
        F.Types.convert_physical_value(result, output_type.physical; context="reference expression output")
    end
end

"""Lower a reference expression to the same named nodes as portable process cards."""
function portable_reference_expression(tree,inputs,output)
    nodes=Dict{String,Any}()
    function emit(expr; root=false)
        op=expr["op"]
        if op=="input"
            name=String(expr["name"])
            ty=inputs[name]
            ref="\$"*name
            root || return (;ref,type=ty.physical,unit=ty.unit)
            nodes["root"]=Dict("op"=>"scale","args"=>[ref],"unit"=>output.unit,"shape"=>string(output.shape))
            return (;ref="root",type=ty.physical,unit=ty.unit)
        end
        children=[emit(arg) for arg in get(expr,"args",[])]
        factor=1.0
        exponent=1
        if op=="constant"
            isempty(children) || throw(ArgumentError("portable constant requires no operands"))
            factor=expr["value"]
            factor isa Real && !(factor isa Bool) && isfinite(factor) || throw(ArgumentError("invalid portable constant"))
            unit=String(expr["unit"])
            ty=F.TypeSpec(unit,:scalar).physical
            root && (factor*=F.Types.unit_conversion_factor(ty.unit,output.physical.unit))
        else
            op in ("add","subtract","multiply","divide","negate","power") ||
                throw(ArgumentError("reference operator $op is outside the portable process-card grammar"))
            if op=="power"
                p=expr["exponent"]
                p isa Real && !(p isa Bool) && isfinite(p) || throw(ArgumentError("invalid portable exponent"))
                if isinteger(p)
                    exponent=Int(p)
                else
                    op="dimensionless_power"
                    factor=p
                end
            end
            ty=F.Types.infer_primitive_type(Symbol(op),F.Types.TypedPhysicalType[x.type for x in children];exponent,factor)
            unit=if op=="multiply"
                "($(children[1].unit))*($(children[2].unit))"
            elseif op=="divide"
                "($(children[1].unit))/($(children[2].unit))"
            elseif op=="power"
                "($(only(children).unit))^$exponent"
            elseif op=="dimensionless_power"
                "1"
            else
                first(children).unit
            end
        end
        shape=ty.shape.location!=:global ? ty.shape.location :
            isempty(ty.shape.component_extents) ? :scalar : length(ty.shape.component_extents)==1 ? :vector : :tensor
        ref=root ? "root" : "node_$(length(nodes)+1)"
        nodes[ref]=Dict("op"=>op,"args"=>String[x.ref for x in children],"unit"=>(root ? output.unit : unit),
            "shape"=>string(shape),"factor"=>factor,"exponent"=>exponent)
        (;ref,type=ty,unit)
    end
    typed=emit(tree;root=true)
    F.Types.require_type_compatible(typed.type,output.physical;context="portable reference expression output")
    Dict("root"=>"root","nodes"=>nodes)
end
