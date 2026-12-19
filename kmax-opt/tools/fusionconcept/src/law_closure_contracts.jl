
struct SemanticAssemblyError <: Exception
    code::String
    process_id::String
    message::String
    details::Dict{String,Any}
end

Base.showerror(io::IO, err::SemanticAssemblyError) = print(io, err.message)

struct SemanticRegion
    id::String
    geometry_kind::String
    owner::String
    properties::Dict{String,Any}
end

struct SemanticStore
    id::String
    quantity::String
    type::TypeSpec
    initial_value::Any
    reference_scale::Float64
    region_id::String
    ownership::String
    thermal::Bool
    heat_capacity::Union{Nothing,Float64}
    heat_capacity_type::Union{Nothing,TypeSpec}
    temperature_min_K::Union{Nothing,Float64}
    temperature_max_K::Union{Nothing,Float64}
    physical_domain::String
    initial_role::String
    conserved_properties::Dict{String,Float64}
    energy_role::String
    reference_rate_scale::Union{Nothing,Float64,Vector{Float64}}
    state_role::String
    initial_rate_guess::Any
    lower_bound::Any
    upper_bound::Any
    layer::String
    account_class::String
    initial_construction::String
end
SemanticStore(id,quantity,type,initial_value,reference_scale,region_id,ownership,thermal,
    heat_capacity,heat_capacity_type,temperature_min_K,temperature_max_K,physical_domain) =
    SemanticStore(id,quantity,type,initial_value,reference_scale,region_id,ownership,thermal,
        heat_capacity,heat_capacity_type,temperature_min_K,temperature_max_K,physical_domain,"independent",
        Dict{String,Float64}(),"unknown",nothing,"differential",nothing,nothing,nothing,"G1","unclassified","")

struct SemanticBoundary
    id::String
    exchange_type::String
    external_medium::String
    temperature_K::Union{Nothing,Float64}
    sign::Float64
    category::String
end

struct SemanticProcess
    id::String
    kind::String
    quantity::String
    from_store::String
    to_store::String
    boundary_id::String
    source_coefficient::Float64
    target_coefficient::Float64
    required_closure_category::String
    ports::Dict{String,TypeSpec}
    input_sources::Dict{String,String}
end

struct ClosureContract
    id::String
    category::String
    formula::String
    input_types::Dict{String,TypeSpec}
    input_order::Vector{String}
    parameters::Dict{String,Float64}
    output_type::TypeSpec
    conductance::Float64
    temperature_min_K::Float64
    temperature_max_K::Float64
    temperature_max_inclusive::Bool
    priority::Int
    fidelity::String
    uncertainty::String
    source::String
    assumptions::Vector{String}
    applicability::Vector{Dict{String,Any}}
    model_error::Dict{String,Any}
end

# Legacy contracts have unquantified model error, not zero error.
ClosureContract(id,category,formula,input_types,input_order,parameters,output_type,
    conductance,temperature_min_K,temperature_max_K,temperature_max_inclusive,
    priority,fidelity,uncertainty,source,assumptions,applicability) =
    ClosureContract(id,category,formula,input_types,input_order,parameters,output_type,
    conductance,temperature_min_K,temperature_max_K,temperature_max_inclusive,
    priority,fidelity,uncertainty,source,assumptions,applicability,
    Dict{String,Any}("status"=>"unknown"))

# Older imported inputs did not declare combination assumptions or additional
# conditions. Preserve that absence as unknown, never as a verified assertion.
ClosureContract(id,category,formula,input_types,input_order,parameters,output_type,
    conductance,temperature_min_K,temperature_max_K,temperature_max_inclusive,
    priority,fidelity,uncertainty,source) = ClosureContract(id,category,formula,
    input_types,input_order,parameters,output_type,conductance,temperature_min_K,
    temperature_max_K,temperature_max_inclusive,priority,fidelity,uncertainty,source,
    ["unknown"],Dict{String,Any}[])

"""Query the registry without exposing its mutable storage."""
has_registered_semantic_model(key::AbstractString) = haskey(semantic_model_registry(),key)
registered_semantic_contract(key::AbstractString) = deepcopy(semantic_model_registry()[key].contract)

"""Register an executable model directly for subsequent assemblies.

The evaluator receives values in `input_order`, converted to each contract
input unit, and returns `(output, diagnostics)` in the declared output unit
and shape. Existing registered keys cannot be replaced during a run.
"""
function register_semantic_model!(contract::ClosureContract, evaluator::Function;
                                  applicability_check::Union{Nothing,Function}=nothing,
                                  trajectory_applicability_check::Union{Nothing,Function}=nothing,
                                  applicability_description::Union{Nothing,AbstractString}=nothing,
                                  construction_role::Union{Nothing,AbstractString}=nothing,
                                  event_channel::Union{Nothing,AbstractDict}=nothing,
                                  prescribed_event_input::Union{Nothing,AbstractString}=nothing,
                                  card_digest::String="", card_expression=nothing, validate_only::Bool=false,
                                  diagnostic_types::AbstractDict=Dict{String,TypeSpec}())
    key=contract.formula
    # The same typed process-error contract is available to registered models.
    # Old registrations explicitly remain unknown.
    if get(contract.model_error,"status","unknown") != "unknown"
        _sem_process_model_error(contract.id,Dict(name=>name for name in keys(contract.input_types)),contract.model_error)
        for condition in contract.model_error["domain"]
            name=String(condition["input"])
            unit_compatible(contract.input_types[name].physical.unit,parse_si_unit(String(condition["unit"]))) ||
                throw(DimensionMismatch("registered model $key model error domain unit incompatible for $name"))
        end
    elseif haskey(contract.model_error,"sample")
        throw(ArgumentError("unknown registered model error cannot have a sample"))
    end
    isempty(key) && throw(ArgumentError("registered model requires a nonempty formula key"))
    haskey(semantic_model_registry(),key) && throw(ArgumentError("registered model '$key' already exists"))
    key in ("linear_conductance", "boundary_power", "magnetic_mirror_loss",
        "inertial_disassembly_loss", "iec_upscatter_loss", "tandem_mirror_loss",
        "tandem_mirror_capture", "tandem_mirror_escape", "spitzer_electron_ion_exchange",
        "sonic_enthalpy_flow", "sonic_material_energy_flow", "hydrogenic_bremsstrahlung") &&
        throw(ArgumentError("registered model key '$key' conflicts with a built-in model"))
    !isempty(contract.id) && !isempty(contract.category) && !isempty(contract.fidelity) &&
        !isempty(contract.uncertainty) && !isempty(contract.source) && !isempty(contract.assumptions) ||
        throw(ArgumentError("registered model requires id, category, fidelity, uncertainty, source and assumptions"))
    length(contract.input_order)==length(contract.input_types) &&
        Set(contract.input_order)==Set(keys(contract.input_types)) ||
        throw(ArgumentError("registered model input_order must list each input once"))
    all(isfinite,values(contract.parameters)) || throw(ArgumentError("registered model parameters must be finite"))
    issubset(Set(keys(contract.parameters)),Set(keys(contract.input_types))) || throw(ArgumentError("registered model parameters must name typed inputs"))
    for condition in contract.applicability
        input=String(get(condition,"input","")); haskey(contract.input_types,input) || throw(ArgumentError("registered model condition references missing input '$input'"))
        String(get(condition,"comparison","")) in (">",">=","<","<=") || throw(ArgumentError("registered model condition has invalid comparison"))
        v=get(condition,"value",nothing); v isa Real && !(v isa Bool) && isfinite(v) || throw(ArgumentError("registered model condition threshold must be finite"))
        unit=String(get(condition,"unit","")); !isempty(unit) && unit_compatible(parse_si_unit(unit),contract.input_types[input].physical.unit) || throw(DimensionMismatch("registered model condition unit mismatch"))
    end
    if haskey(contract.input_types,"temperature_from")
        _sem_is_compatible(contract.input_types["temperature_from"],TypeSpec("K",:scalar),"registered model temperature_from")
        isfinite(contract.temperature_min_K) && isfinite(contract.temperature_max_K) &&
            0<contract.temperature_min_K<contract.temperature_max_K || throw(ArgumentError("registered model temperature domain is invalid"))
    else
        isnan(contract.temperature_min_K) && isnan(contract.temperature_max_K) ||
            throw(ArgumentError("a model without temperature_from must leave its legacy temperature domain unspecified"))
    end
    applicability_check===nothing || (applicability_description!==nothing && !isempty(applicability_description)) ||
        throw(ArgumentError("an executable model predicate requires its description"))
    construction_role===nothing || construction_role=="finite_volume_current_continuity" ||
        throw(ArgumentError("unsupported semantic model construction role"))
    all(k->k isa AbstractString && !isempty(k),keys(diagnostic_types)) && all(v->v isa TypeSpec,values(diagnostic_types)) ||
        throw(ArgumentError("diagnostic contracts require nonempty string names and explicit TypeSpec values"))
    frozen_diagnostics=Dict{String,TypeSpec}(String(k)=>deepcopy(v) for (k,v) in diagnostic_types)
    frozen=deepcopy(contract)
    prescribed_event_input===nothing || haskey(frozen.input_types,prescribed_event_input) ||
        throw(ArgumentError("prescribed event source must be a typed input"))
    validate_only && return frozen
    precompile(conditions)=[_compile_semantic_condition(c,frozen.input_types[c["input"]].physical.unit)
        for c in conditions]
    semantic_model_registry()[key]=(contract=frozen,evaluate=evaluator,diagnostic_types=frozen_diagnostics,
        applicability_check=applicability_check,trajectory_applicability_check=trajectory_applicability_check,applicability_description=
            applicability_description===nothing ? "no additional executable predicate declared" : String(applicability_description),
        construction_role=construction_role===nothing ? "" : String(construction_role),
        event_channel=deepcopy(event_channel),prescribed_event_input=prescribed_event_input,
        card_digest,card_expression,compiled_applicability=precompile(frozen.applicability),
        compiled_error_domain=precompile(get(frozen.model_error,"domain",[])))
    deepcopy(frozen)
end

# Inline computed closures can expose a category without changing their
# baseline equation. A replacement may additionally read typed host context.
function _inline_card_choice(category,bound,output,baseline,bindings,exclusions;core=keys(bound))
    isempty(category) && return nothing
    eligible=filter(collect(values(semantic_model_registry()))) do entry
        c=entry.contract
        !isempty(entry.card_digest) && c.category==category && issubset(core,keys(c.input_types)) &&
            _compatible(c.output_type,output) && all(name->
                haskey(bound,name) && c.input_types[name].physical.unit==bound[name].type.unit &&
                _compatible(c.input_types[name],TypeSpec(c.input_types[name].unit,c.input_types[name].shape,bound[name].type)),
                keys(c.input_types)) || return false
        if get(c.model_error,"verification_tier","")=="oracle_calibrated"
            # Only declared parameters are invariant here. Store, process and
            # rate values must still meet the selected card's runtime domain.
            for condition in c.applicability
                name=String(condition["input"])
                startswith(bindings[name],"parameter:") || continue
                value=bound[name]
                samples=value.value isa Real ? (value.value,) : value.value
                all(x->_sem_condition_matches(condition,x,value.type.unit),samples) && continue
                push!(exclusions,Dict{String,Any}("card"=>c.id,"condition"=>condition,
                    "observed"=>value.value,"observed_unit"=>c.input_types[name].unit))
                return false
            end
        end
        true
    end
    isempty(eligible) && return nothing
    entry=argmax(x->x.contract.priority,eligible)
    entry.card_expression==baseline && throw(ArgumentError("model card duplicates the inline closure"))
    # Once selected, the same closure enforces its domain on every trial.
    entry.contract
end

function _registered_output_type(contract,args)
    output=contract.output_type
    shape=output.physical.shape
    if shape.location==:cells && isempty(shape.spatial_extents)
        shapes=unique([a.physical.shape for a in args if a.physical.shape.location==:cells])
        length(shapes)==1 && only(shapes).space==shape.space &&
            only(shapes).component_extents==shape.component_extents ||
            throw(DimensionMismatch("pointwise model $(contract.id) needs one common cell grid"))
        return TypeSpec(output.unit,output.shape,TypedPhysicalType(output.physical.unit,only(shapes)))
    end
    output
end

function registered_model_applicable(contract::ClosureContract, inputs::AbstractDict)
    entry=semantic_model_registry()[contract.formula]
    for name in contract.input_order
        haskey(inputs,name) || throw(SemanticAssemblyError("applicability_unknown",contract.id,
            "registered model $(contract.id) requires input $name",Dict{String,Any}("input"=>name)))
        value=inputs[name]
        value isa TypedPhysicalValue || throw(ArgumentError("registered model input $name requires an explicit physical type"))
        declared=contract.input_types[name]
        require_type_compatible(value.type,_runtime_physical_type(declared,value.value);context="registered model input $name")
    end
    if haskey(contract.input_types,"temperature_from")
        value=inputs["temperature_from"]
        temp=Float64(value.value)*unit_conversion_factor(value.type.unit,parse_si_unit("K"))
        _sem_in_domain(temp,contract) || return false
    end
    if contract===entry.contract
        for condition in entry.compiled_applicability
            input=inputs[condition.name]
            declared=contract.input_types[condition.name].physical.unit
            factor=input.type.unit==declared ? condition.factor : unit_conversion_factor(input.type.unit,condition.unit)
            _sem_condition_matches_all(condition,input.value,factor) || return false
        end
    else
        for condition in contract.applicability
            input=inputs[String(condition["input"])]
            parsed=_compile_semantic_condition(condition,input.type.unit)
            _sem_condition_matches_all(parsed,input.value) || return false
        end
    end
    if entry.applicability_check!==nothing
        normalized=Dict{String,Any}()
        for name in contract.input_order
            input=inputs[name]
            factor=unit_conversion_factor(input.type.unit,contract.input_types[name].physical.unit)
            normalized[name]=input.value isa Real ? Float64(input.value)*factor : Float64.(input.value).*factor
        end
        verdict=entry.applicability_check(normalized)
        verdict===nothing && throw(SemanticAssemblyError("applicability_unknown",contract.id,
            "registered model $(contract.id) requires an unavailable applicability condition",
            Dict{String,Any}("description"=>entry.applicability_description)))
        verdict isa Bool || throw(ArgumentError("registered model applicability predicate must return true, false, or nothing"))
        verdict || return false
    end
    true
end

# Evaluate the error contract on the same typed inputs as the nominal model.
function _model_output_interval(error,output,output_unit,inputs,input_units;compiled_domain=nothing)
    get(error,"status","")=="bounded" || return Dict("status"=>"unknown","reason"=>"quantified model error is unavailable")
    domain=get(error,"domain",Any[])
    conditions=compiled_domain===nothing ? (_compile_semantic_condition(c,input_units[c["input"]]) for c in domain) :
        compiled_domain
    for c in conditions
        _sem_condition_matches_all(c,inputs[c.name]) ||
            return Dict("status"=>"unknown","reason"=>"model error leaves its executable input domain","condition"=>c.description)
    end
    if isempty(domain) && get(error,"validity","")!="closure_applicability"
        return Dict("status"=>"unknown","reason"=>"model error applicability is unavailable")
    end
    lo=Float64(error["lower"])
    hi=Float64(error["upper"])
    if get(error,"input_dependence","")=="proportional_to_input"
        name=String(error["dependence_input"])
        multiplier=Float64(inputs[name])*unit_conversion_factor(input_units[name],
            parse_si_unit(String(error["reference_unit"])))/error["reference_value"]
        lo,hi=minmax(lo*multiplier,hi*multiplier)
    end
    if error["effect"]=="relative_output"
        a=output.*(1+lo)
        b=output.*(1+hi)
    else
        scale=error["amplitude"]*unit_conversion_factor(parse_si_unit(String(error["unit"])),output_unit)
        a=output.+lo*scale
        b=output.+hi*scale
    end
    Dict{String,Any}("status"=>"bounded","lower"=>min.(output,min.(a,b)),"upper"=>max.(output,max.(a,b)),
        "basis"=>error["basis"],"factor"=>error["factor"])
end

function evaluate_registered_model(contract::ClosureContract,inputs::AbstractDict;trace=true)
    if !registered_model_applicable(contract,inputs)
        details=Dict{String,Any}("closure_id"=>contract.id)
        entry=semantic_model_registry()[contract.formula]
        for condition in entry.compiled_applicability
            input=inputs[condition.name]
            factor=input.type.unit==contract.input_types[condition.name].physical.unit ?
                condition.factor : unit_conversion_factor(input.type.unit,condition.unit)
            _sem_condition_matches_all(condition,input.value,factor) && continue
            values=input.value isa Real ? (input.value,) : input.value
            details["input"]=condition.name
            details["observed_range"]=collect(extrema(values))
            details["condition"]=condition.description
            break
        end
        description=haskey(details,"input") ?
            "$(details["input"]) observed range $(details["observed_range"]), expected $(details["condition"])" :
            "fixed components or applicability predicate"
        throw(SemanticAssemblyError("closure_domain_exit",contract.id,
            "registered model left its declared applicability domain: "*description,details))
    end
    values=Any[]
    for name in contract.input_order
        input=inputs[name]
        factor=unit_conversion_factor(input.type.unit,contract.input_types[name].physical.unit)
        push!(values,input.value isa Real ? Float64(input.value)*factor : Float64.(input.value).*factor)
    end
    entry=semantic_model_registry()[contract.formula]
    result=entry.evaluate(values)
    result isa Tuple && length(result)==2 && result[2] isa AbstractDict ||
        throw(ArgumentError("registered model must return (typed-shape value, diagnostics dictionary)"))
    input_types=[TypeSpec(t.unit,t.shape,inputs[name].type) for (name,t) in contract.input_types]
    output=_registered_output_type(contract,input_types)
    value=TypedPhysicalValue(result[1],output.physical;context="registered model $(contract.id) output")
    if !trace && !isempty(entry.card_digest) && contract===entry.contract && isempty(entry.diagnostic_types)
        # Nominal evaluations may be outside the quantified error domain.
        # Sampled operators separately enforce that same domain as a hard guard.
        for condition in entry.compiled_error_domain
            i=findfirst(==(condition.name),contract.input_order)
            _sem_condition_matches_all(condition,values[i]) || break
        end
        return value,nothing
    end
    diagnostics=Dict{String,Any}(String(k)=>v for (k,v) in result[2])
    for (name,type) in entry.diagnostic_types
        haskey(diagnostics,name) || throw(SemanticAssemblyError("diagnostic_missing",contract.id,
            "registered model $(contract.id) did not return declared diagnostic $name",Dict{String,Any}("diagnostic"=>name)))
        TypedPhysicalValue(diagnostics[name],type.physical;context="registered model $(contract.id) diagnostic $name")
    end
    if get(contract.model_error,"status","")=="bounded"
        diagnostics["model_output_uncertainty"]=_model_output_interval(contract.model_error,value.value,value.type.unit,
            Dict(zip(contract.input_order,values)),Dict(n=>t.physical.unit for (n,t) in contract.input_types);
            compiled_domain=contract===entry.contract ? entry.compiled_error_domain : nothing)
    end
    value,diagnostics
end

"""Project one explicitly typed diagnostic of an existing registered model.

The projected model preserves the source input contract and applicability and
inherits its uncertainty and assumptions. A diagnostic without a source-side
type is not a physical output and cannot be projected.
"""
function register_semantic_diagnostic_projection!(source_formula::AbstractString,diagnostic::AbstractString,
                                                   projection_id::AbstractString,category::AbstractString)
    key=String(source_formula);name=String(diagnostic);id=String(projection_id);cat=String(category)
    haskey(semantic_model_registry(),key) || throw(ArgumentError("projection source model is not registered"))
    !isempty(name) && !isempty(id) && !isempty(cat) || throw(ArgumentError("projection needs diagnostic, id and category"))
    source=semantic_model_registry()[key]
    haskey(source.diagnostic_types,name) || throw(ArgumentError("source model has no explicit type for diagnostic $name"))
    original=source.contract;output=source.diagnostic_types[name]
    # A model contract and a semantic process occupy the same ID namespace;
    # keep the executable formula key separate from the registered contract ID.
    projected=ClosureContract("diagnostic_projection_contract_"*id,cat,id,deepcopy(original.input_types),copy(original.input_order),copy(original.parameters),
        deepcopy(output),original.conductance,original.temperature_min_K,original.temperature_max_K,
        original.temperature_max_inclusive,original.priority,original.fidelity,original.uncertainty,
        "typed diagnostic $name of $(original.id): $(original.source)",copy(original.assumptions),deepcopy(original.applicability))
    let original=deepcopy(original),name=name
        register_semantic_model!(projected,v->begin
            inputs=Dict{String,TypedPhysicalValue}(n=>TypedPhysicalValue(v[i],original.input_types[n].physical)
                for (i,n) in enumerate(original.input_order))
            _,diagnostics=evaluate_registered_model(original,inputs)
            (diagnostics[name],Dict{String,Any}("projection_source_model"=>original.id,"projection_diagnostic"=>name))
        end;applicability_check=source.applicability_check,applicability_description=source.applicability_description)
    end
end

"""Select an explicitly registered model by category and actual typed inputs."""
function select_semantic_model(category::AbstractString, inputs::AbstractDict; selection_report=nothing)
    # Instantiate typed library contracts from the actual spatial input shape.
    # This is a model-library fallback, not a candidate or device dispatch.
    _semantic_register_reaction_contract_for_inputs!(category,inputs)
    _semantic_register_shell_transport_for_inputs!(category,inputs)
    available=[entry.contract for entry in values(semantic_model_registry()) if entry.contract.category==category]
    isempty(available) && throw(SemanticAssemblyError("missing_closure",String(category),
        "no registered model in category $category",Dict{String,Any}("category"=>String(category))))
    applicable=ClosureContract[]
    unknown=ClosureContract[]; mismatched=String[]; outside=String[]
    observations=Dict{String,Any}[]
    for contract in available
        try
            # A process must bind exactly the model's ports. Reject a model
            # with fewer ports here, before its priority can hide a compatible
            # model. Missing required inputs remain an unknown condition.
            extra=setdiff(Set(keys(inputs)),Set(contract.input_order))
            if !isempty(extra)
                push!(mismatched,contract.id)
                push!(observations,Dict("model"=>contract.id,"status"=>"port_mismatch",
                    "reason"=>"process supplies ports absent from this model","ports"=>sort!(collect(extra))))
                continue
            end
            matches=registered_model_applicable(contract,inputs)
            matches && push!(applicable,contract)
            matches || push!(outside,contract.id)
            push!(observations,Dict("model"=>contract.id,"priority"=>contract.priority,
                "status"=>matches ? "applicable" : "outside_declared_domain",
                "reason"=>matches ? "typed inputs satisfy executable conditions" : "at least one executable condition is false",
                "declared_predicate"=>semantic_model_registry()[contract.formula].applicability_description,
                "declared_conditions"=>deepcopy(contract.applicability),
                "temperature_from_domain_K"=>isfinite(contract.temperature_min_K) ?
                    [contract.temperature_min_K,contract.temperature_max_K] : Float64[]))
        catch err
            if err isa SemanticAssemblyError && err.code=="applicability_unknown"
                push!(unknown,contract)
                push!(observations,Dict("model"=>contract.id,"status"=>"unknown","reason"=>err.message))
            elseif err isa DimensionMismatch || (err isa ArgumentError && occursin("unit mismatch",sprint(showerror,err)))
                push!(mismatched,contract.id)
                push!(observations,Dict("model"=>contract.id,"status"=>"port_mismatch","reason"=>sprint(showerror,err)))
            else
                rethrow()
            end
        end
    end
    highest=isempty(applicable) ? typemin(Int) : maximum(c.priority for c in applicable)
    relevant_unknown=[c.id for c in unknown if c.priority>=highest]
    !isempty(relevant_unknown) && throw(SemanticAssemblyError("applicability_unknown",String(category),
        "required registered-model inputs are unknown",Dict{String,Any}("models"=>relevant_unknown,"observations"=>observations)))
    isempty(applicable) && isempty(outside) && !isempty(mismatched) && throw(SemanticAssemblyError("port_type_mismatch",String(category),
        "registered-model input types are incompatible",Dict{String,Any}("models"=>mismatched,"observations"=>observations)))
    isempty(applicable) && throw(SemanticAssemblyError("closure_domain_uncovered",String(category),
        "no registered model is applicable in category $category",Dict{String,Any}("category"=>String(category),"observations"=>observations)))
    winners=filter(c->c.priority==highest,applicable)
    length(winners)==1 || throw(SemanticAssemblyError("ambiguous_closure",String(category),
        "multiple applicable registered models share the highest priority; specify a physical selection rule",
        Dict{String,Any}("models"=>[c.id for c in winners],"observations"=>observations)))
    winner=only(winners)
    if selection_report!==nothing
        selection_report isa AbstractDict || throw(ArgumentError("selection_report must be a dictionary"))
        for row in observations
            get(row,"status","")=="applicable" && row["model"]!=winner.id &&
                (row["status"]="lower_priority";row["reason"]="applicable but lower declared priority")
        end
        selection_report["selected"]=winner.id
        selection_report["basis"]="highest priority among compatible models satisfying their executable conditions"
        selection_report["models"]=sort!(observations;by=x->String(x["model"]))
    end
    deepcopy(winner)
end

function _sem_process_model_error(id,bindings,error_raw)
    error_raw isa AbstractDict || throw(ArgumentError("process $id model_error must be a table"))
    error=Dict{String,Any}(String(k)=>deepcopy(v) for (k,v) in error_raw)
    status=String(get(error,"status","unknown"))
    status in ("unknown","bounded") || throw(ArgumentError("process $id has invalid model_error status"))
    if status == "unknown"
        haskey(error,"sample") && throw(ArgumentError("process $id unknown model error cannot have a sample"))
    else
        effect=get(error,"effect",nothing)
        effect in ("relative_output","additive_output") || throw(ArgumentError("process $id model error effect must be relative_output or additive_output"))
        unit=String(get(error,"unit","")); isempty(unit) && throw(ArgumentError("process $id model error unit is required")); parse_si_unit(unit)
        effect=="relative_output" && unit!="1" && throw(ArgumentError("process $id relative model error must be dimensionless"))
        get(error,"shape",nothing) in ("scalar","same_as_output") || throw(ArgumentError("process $id model error shape must be scalar or same_as_output"))
        if effect=="additive_output"
            amplitude=get(error,"amplitude",nothing)
            amplitude isa Real && !(amplitude isa Bool) && isfinite(amplitude) && amplitude>=0 ||
                throw(ArgumentError("process $id additive model error amplitude must be finite and nonnegative"))
        end
        dependence=get(error,"input_dependence",nothing)
        dependence in ("constant","proportional_to_input") || throw(ArgumentError("process $id model error input dependence is unsupported"))
        if dependence=="proportional_to_input"
            name=String(get(error,"dependence_input","")); haskey(bindings,name) || throw(ArgumentError("process $id model error dependence input is not bound"))
            reference=get(error,"reference_value",nothing)
            reference isa Real && !(reference isa Bool) && isfinite(reference) && !iszero(reference) || throw(ArgumentError("process $id model error reference must be finite and nonzero"))
            refunit=String(get(error,"reference_unit","")); isempty(refunit) && throw(ArgumentError("process $id model error reference unit required")); parse_si_unit(refunit)
        end
        for key in ("basis","factor","unquantified")
            v=get(error,key,nothing)
            v isa AbstractString && !isempty(strip(v)) || throw(ArgumentError("process $id model_error requires $key"))
        end
        lo=get(error,"lower",nothing); hi=get(error,"upper",nothing)
        lo isa Real && !(lo isa Bool) && isfinite(lo) && hi isa Real && !(hi isa Bool) && isfinite(hi) && lo<=hi ||
            throw(ArgumentError("process $id model_error requires ordered finite bounds"))
        if haskey(error,"sample")
            v=error["sample"]
            v isa Real && !(v isa Bool) && isfinite(v) && lo<=v<=hi || throw(ArgumentError("process $id model error sample outside bounds"))
        end
        domain=get(error,"domain",nothing)
        domain isa AbstractVector && !isempty(domain) || throw(ArgumentError("process $id model error needs executable input domain"))
        for condition in domain
            condition isa AbstractDict || throw(ArgumentError("process $id model error domain requires tables"))
            name=String(get(condition,"input","")); haskey(bindings,name) || throw(ArgumentError("process $id model error domain input $name is not bound"))
            String(get(condition,"comparison","")) in (">",">=","<","<=") || throw(ArgumentError("process $id model error domain comparison invalid"))
            v=get(condition,"value",nothing); v isa Real && !(v isa Bool) && isfinite(v) || throw(ArgumentError("process $id model error domain value invalid"))
            u=String(get(condition,"unit","")); isempty(u) && throw(ArgumentError("process $id model error domain unit required")); parse_si_unit(u)
        end
    end
    error
end

function _sem_in_domain(value::Real, closure::ClosureContract)
    lower_ok = Float64(value) >= closure.temperature_min_K
    upper_ok = closure.temperature_max_inclusive ? Float64(value) <= closure.temperature_max_K :
                                                   Float64(value) < closure.temperature_max_K
    lower_ok && upper_ok
end

function _sem_condition_matches(condition::AbstractDict, value::Real, unit::SIUnit)
    converted=Float64(value)*unit_conversion_factor(unit,parse_si_unit(String(condition["unit"])))
    threshold=Float64(condition["value"]); cmp=String(condition["comparison"])
    cmp==">" ? converted>threshold : cmp==">=" ? converted>=threshold :
        cmp=="<" ? converted<threshold : converted<=threshold
end
function _sem_condition_matches_all(condition::_SemanticInputCondition,value,factor=condition.factor)
    cmp,threshold=condition.comparison,condition.threshold
    vals=value isa Real ? (value,) : value
    all(vals) do x
        converted=Float64(x)*factor
        cmp==">" ? converted>threshold : cmp==">=" ? converted>=threshold :
            cmp=="<" ? converted<threshold : converted<=threshold
    end
end
_sem_condition_matches(condition::AbstractDict,value::Real,unit::String) =
    _sem_condition_matches(condition,value,parse_si_unit(unit))
