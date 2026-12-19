"""One flattened unknown block declared by a `:state` hyper-operator."""
struct StateBlock
    operator_id::String
    value_range::UnitRange{Int}
    rate_range::Union{Nothing,UnitRange{Int}}
    unit::String
    shape::Symbol
    template::Any
    role::Symbol
    reference_scale::Vector{Float64}
    physical_domain::Symbol
    lower_bound::Vector{Float64}
    upper_bound::Vector{Float64}
    # Conversion from (declared value unit)/second to declared rate unit.
    rate_conversion::Float64
end

# Preserve explicit legacy/synthetic StateBlock construction.
StateBlock(id,values,rates,unit,shape,template,role,scales,domain,lower,upper) =
    StateBlock(id,values,rates,unit,shape,template,role,scales,domain,lower,upper,1.0)

"""Stable y/ydot indexing derived from every state declaration in the graph."""
struct StateIndex
    blocks::Vector{StateBlock}
    unknown_count::Int
    differential_count::Int
end

"""Find explicitly declared per-step inputs shared by the implicit solver."""
function numerical_step_contracts(candidate::Candidate)
    contracts=Tuple{String,AbstractDict}[]
    for (id,op) in candidate.operators
        for key in ("numerical_temporal_exchange","numerical_step_input")
            contract=get(op.metadata,key,nothing)
            contract===nothing && continue
            contract isa AbstractDict || throw(ArgumentError("$id $key must be a table"))
            push!(contracts,(id,contract))
        end
    end
    contracts
end

"""Require every declared numerical step input to equal the actual step."""
function validate_numerical_step_contract(candidate::Candidate,dt::Real)
    isfinite(dt) && dt>0 || throw(ArgumentError("actual implicit step is invalid"))
    for (id,contract) in numerical_step_contracts(candidate)
        get(contract,"scheme","")=="implicit_euler" || throw(ArgumentError("$id has an unsupported numerical scheme"))
        expected=get(contract,"dt_s",nothing)
        expected isa Real && !(expected isa Bool) && isfinite(expected) && expected>0 ||
            throw(ArgumentError("$id numerical temporal step is absent"))
        port=String(get(contract,"step_port","dt"))
        edges=filter(e->e.target.operator==id && e.target.port==port,candidate.connections)
        length(edges)==1 || throw(ArgumentError("$id numerical step has no unique actual input"))
        ref=only(edges).source;source=candidate.operators[ref.operator]
        source.kind==:input_data && haskey(source.outputs,ref.port) ||
            throw(ArgumentError("$id numerical step source is not input data"))
        spec=source.outputs[ref.port];value=spec.value
        value isa Real && !(value isa Bool) && isfinite(value) ||
            throw(ArgumentError("$id numerical step input is nonfinite or nonscalar"))
        actual=Float64(value)*unit_conversion_factor(spec.type.physical.unit,parse_si_unit("s"))
        isapprox(actual,Float64(expected);rtol=1e-12,atol=0) && isapprox(actual,Float64(dt);rtol=1e-12,atol=0) ||
            throw(ArgumentError("$id numerical temporal input does not match the actual implicit step"))
    end
    nothing
end

function state_index(candidate::Candidate)::StateIndex
    blocks = StateBlock[]
    y_offset = 0
    rate_offset = 0
    for id in sort!([id for (id, op) in candidate.operators if op.kind == :state])
        op = candidate.operators[id]
        haskey(op.outputs, "value") || throw(ArgumentError("state $id is missing value declaration"))
        value_port = op.outputs["value"]
        value = value_port.value
        value === nothing && throw(ArgumentError("state $id has no initial value"))
        count = value isa Number ? 1 : length(vec(value))
        count > 0 || throw(ArgumentError("state $id has an empty state shape"))
        y_range = (y_offset + 1):(y_offset + count)
        y_offset += count
        role_text = String(get(op.metadata, "state_role", ""))
        role = role_text == "differential" ? :differential : role_text == "algebraic" ? :algebraic :
               throw(ArgumentError("state $id must declare state_role=differential or algebraic"))
        rate_range = if role == :differential
            haskey(op.outputs, "rate") || throw(ArgumentError("differential state $id is missing rate declaration"))
            expected_rate = unit_divide(value_port.type.physical.unit, parse_si_unit("s"))
            unit_compatible(op.outputs["rate"].type.physical.unit, expected_rate) ||
                throw(ArgumentError("differential state $id rate unit $(op.outputs["rate"].type.unit) is not value/time ($(value_port.type.unit)/s)"))
            require_shape_compatible(op.outputs["rate"].type.physical.shape,
                                     value_port.type.physical.shape;
                                     context="state $id value/rate")
            range = (rate_offset + 1):(rate_offset + count)
            rate_offset += count
            range
        else
            nothing
        end
        raw_scale = get(op.metadata, "reference_scale", nothing)
        raw_scale === nothing && throw(ArgumentError("state $id is missing reference_scale"))
        scales = raw_scale isa AbstractVector ? Float64.(raw_scale) : fill(Float64(raw_scale), count)
        length(scales) == 1 && count > 1 && (scales = fill(only(scales), count))
        length(scales) == count || throw(DimensionMismatch("state $id reference_scale length $(length(scales)) does not match $count components"))
        all(x -> isfinite(x) && x > 0, scales) || throw(ArgumentError("state $id reference scales must be finite and positive"))
        domain_text = String(get(op.metadata, "physical_domain", "signed"))
        domain = domain_text == "positive" ? :positive : domain_text == "nonnegative" ? :nonnegative :
                 domain_text == "signed" ? :signed : throw(ArgumentError("state $id has unsupported physical_domain '$domain_text'"))
        function bound_values(key, default)
            raw = get(op.metadata, key, nothing)
            values = raw === nothing ? fill(default, count) :
                     raw isa AbstractVector ? Float64.(raw) : fill(Float64(raw), count)
            length(values) == 1 && count > 1 && (values = fill(only(values), count))
            length(values) == count || throw(DimensionMismatch("state $id metadata.$key must be scalar or match its component count"))
            raw === nothing || all(isfinite, values) || throw(ArgumentError("state $id metadata.$key entries must be finite"))
            values
        end
        lower = bound_values("lower_bound", -Inf)
        upper = bound_values("upper_bound", Inf)
        all(lower .< upper) || throw(ArgumentError("state $id has a lower_bound that is not below its upper_bound"))
        rate_conversion=rate_range===nothing ? 1.0 : unit_conversion_factor(
            unit_divide(value_port.type.physical.unit,parse_si_unit("s")),op.outputs["rate"].type.physical.unit)
        push!(blocks, StateBlock(id, y_range, rate_range, value_port.type.unit,
                                 value_port.type.shape, value, role, scales, domain,
                                 lower, upper, rate_conversion))
        initial = value isa Number ? [Float64(value)] : Float64.(vec(value))
        _check_state_domain(blocks[end], initial)
    end
    isempty(blocks) && throw(ArgumentError("candidate declares no :state unknowns"))
    StateIndex(blocks, y_offset, rate_offset)
end

function initial_state(candidate::Candidate)::Vector{Float64}
    index = state_index(candidate)
    y = zeros(Float64, index.unknown_count)
    for block in index.blocks
        value = candidate.operators[block.operator_id].outputs["value"].value
        y[block.value_range] .= value isa Number ? [Float64(value)] : Float64.(vec(value))
    end
    y
end

"""Return configured differential rates, using zero for rate ports without a value."""
function initial_rate(candidate::Candidate)::Vector{Float64}
    index = state_index(candidate)
    rates = zeros(Float64, index.differential_count)
    for block in index.blocks
        block.rate_range === nothing && continue
        port = candidate.operators[block.operator_id].outputs["rate"]
        port.value === nothing && continue
        values = port.value isa Number ? [Float64(port.value)] : Float64.(vec(port.value))
        length(values) == length(block.rate_range) ||
            throw(DimensionMismatch("state $(block.operator_id) configured rate has $(length(values)) components; expected $(length(block.rate_range))"))
        rates[block.rate_range] .= values
    end
    rates
end

_state_value_shape(block::StateBlock, values::AbstractVector) =
    block.template isa Number ? Float64(only(values)) : reshape(Float64.(values), size(block.template))

function _check_state_domain(block::StateBlock, values::AbstractVector)
    block.physical_domain == :positive && any(x -> x <= 0, values) &&
        throw(ArgumentError("state $(block.operator_id) violates positive physical domain"))
    block.physical_domain == :nonnegative && any(x -> x < 0, values) &&
        throw(ArgumentError("state $(block.operator_id) violates nonnegative physical domain"))
    any(values .< block.lower_bound) &&
        throw(ArgumentError("state $(block.operator_id) falls below its declared lower_bound"))
    any(values .> block.upper_bound) &&
        throw(ArgumentError("state $(block.operator_id) exceeds its declared upper_bound"))
    true
end

const _LawASTInput = @NamedTuple{name::String,type::TypeSpec,source::PortRef,conversion::Float64,context::String}
const _LawASTOutput = @NamedTuple{name::String,type::TypeSpec,context::String}
const _LawASTPlan = @NamedTuple{nodes::Vector{String},inferred::Dict{String,TypeSpec},
    bindings::Vector{_LawASTInput},output::_LawASTOutput,error_domain::Vector{_SemanticInputCondition}}

"""Compiled static work shared by every residual evaluation for one Candidate."""
mutable struct LawExecutionPlan
    candidate::Candidate
    state_index::StateIndex
    state_blocks_by_id::Dict{String,StateBlock}
    incoming::Dict{Tuple{String,String},PortRef}
    source_operator_ids::Vector{String}
    operator_order::Vector{String}
    equation_ids::Vector{String}
    ast_plans::Dict{String,_LawASTPlan}
    geometry_cache::Dict{UInt64,Vector{Any}}
    green_kernel_cache::Dict{Any,Any}
    exact_ast_cache::Dict{Tuple{String,ASTNode},Tuple{Vector{TypedPhysicalValue},Any}}
    stats::Dict{String,Float64}
end

const _LAW_DIMENSIONAL_INVENTORIES = parse_si_unit.(("J", "J/m^3", "kg", "kg/m^3",
    "kg*m/s", "kg/(m^2*s)", "1/m^3", "C", "C/m^3"))
const _LAW_PARTICLE_COUNT_UNIT = parse_si_unit("1")
const _LAW_ENERGY_INVENTORY_UNITS = parse_si_unit.(("J", "J/m^3"))

_law_dimensional_inventory(type::TypeSpec) =
    any(unit -> unit_compatible(type.physical.unit, unit), _LAW_DIMENSIONAL_INVENTORIES)

_law_energy_inventory(type::TypeSpec) =
    any(unit -> unit_compatible(type.physical.unit, unit), _LAW_ENERGY_INVENTORY_UNITS)

_law_conserved_rate_state(op::HyperOperator) = op.kind == :state && haskey(op.outputs, "rate") &&
    (_law_dimensional_inventory(op.outputs["value"].type) ||
     unit_compatible(op.outputs["value"].type.physical.unit, _LAW_PARTICLE_COUNT_UNIT))

# This marker is issued by semantic lowering after typed contributions have
# been validated. It cannot be supplied as data in a native graph document.
struct _CompiledSemanticBalance end

"""Check direct native rate balances that lack a typed boundary/account declaration."""
function _validate_unbound_conserved_rates(candidate::Candidate)
    # Native system contracts are checked against the actual contributions
    # at evaluation. Declared semantic storage balances use validated processes.
    contract = native_system_energy_contract(candidate)
    conserved = Set(id for (id, op) in candidate.operators if _law_conserved_rate_state(op))
    isempty(conserved) && return nothing
    totals = Dict{Tuple{String,String,Tuple},Tuple{Float64,Float64}}()
    for op in values(candidate.operators)
        op.kind == :equation && any(c -> c.target.operator == op.id && c.source.port == "rate" &&
            c.source.operator in conserved, candidate.connections) || continue
        get(op.metadata, "_compiled_semantic_balance", nothing) isa _CompiledSemanticBalance && continue
        leaves = equation_source_leaves(candidate, op, op.root)
        rates = filter(leaf -> leaf.kind == :port && leaf.source_port == "rate" &&
            leaf.source_operator in conserved, leaves)
        length(rates) == 1 || continue
        rate = only(rates)
        iszero(rate.coefficient) && continue
        state = candidate.operators[rate.source_operator]
        contract isa AbstractDict && (_law_energy_inventory(state.outputs["value"].type) ||
            haskey(op.metadata, "native_inventory")) && continue
        for term in leaves
            term == rate && continue
            term.kind == :port || throw(ArgumentError(
                "unphysical_open_reservoir: $(op.id) needs a paired, connected rate term or a typed boundary"))
            source = candidate.operators[term.source_operator]
            port = source.outputs[term.source_port]
            source.kind == :input_data && all(iszero, port.value isa Real ? (port.value,) : port.value) && continue
            dimension=state.outputs["value"].type.physical.unit.dimension.exponents
            key = (source.id, term.source_port, dimension)
            weight = -term.coefficient / rate.coefficient
            isfinite(weight) || throw(ArgumentError("nonfinite rate weight in $(op.id)"))
            total, magnitude = get(totals, key, (0.0, 0.0))
            totals[key] = (total + weight, magnitude + abs(weight))
        end
    end
    for (key, (total, magnitude)) in totals
        abs(total) <= 16eps(Float64) * magnitude || throw(ArgumentError(
            "unphysical_open_reservoir: $(key[1]).$(key[2]) has no equal and opposite inventory term or typed boundary"))
    end
    nothing
end

function build_execution_plan(candidate::Candidate)::LawExecutionPlan
    validate_candidate!(candidate)
    index = state_index(candidate)
    incoming = _split_inputs(candidate)
    source_ids = sort!([id for (id, op) in candidate.operators
                        if op.kind in (:input_data, :state, :time)])
    computed = Set(source_ids)
    pending = Set(id for (id, op) in candidate.operators
                  if !(op.kind in (:input_data, :state, :time)))
    order = String[]
    while !isempty(pending)
        ready = sort!([id for id in pending
                       if all(incoming[(id, port)].operator in computed
                              for port in keys(candidate.operators[id].inputs))])
        isempty(ready) && throw(ArgumentError(
            "unresolved expression cycle or missing source; check equation inputs and state connections"))
        for id in ready
            push!(order, id)
            push!(computed, id)
            delete!(pending, id)
        end
    end
    equation_ids = sort!([id for (id, op) in candidate.operators if op.kind == :equation])
    isempty(equation_ids) && throw(ArgumentError("candidate declares no :equation residual blocks"))
    ast_plans = Dict{String,_LawASTPlan}()
    for id in order
        op = candidate.operators[id]
        op.kind in (:ast, :equation) || throw(ArgumentError(
            "operator $id has unsupported executable kind $(op.kind)"))
        nodes, _ = _ast_plan_signature(op, op.root)
        inferred = Dict{String,TypeSpec}()
        for node_id in keys(op.ast)
            _infer_ast_type(op, node_id, Set{String}(), inferred)
        end
        bindings=_LawASTInput[]
        for (name,type) in op.inputs
            source=incoming[(id,name)]
            source_type=candidate.operators[source.operator].outputs[source.port].type
            conversion=unit_conversion_factor(source_type.physical.unit,type.physical.unit)
            push!(bindings,(;name,type,source,conversion,context="$id.$name from $(source.operator).$(source.port)"))
        end
        name,port=only(pairs(op.outputs))
        output=(;name,type=port.type,context="$id.$name")
        error_domain=_SemanticInputCondition[_compile_semantic_condition(c,op.inputs[c["input"]].physical.unit)
            for c in get(op.metadata,"semantic_model_error_domain",())]
        ast_plans[id] = (;nodes,inferred,bindings,output,error_domain)
    end
    LawExecutionPlan(candidate, index,
        Dict(block.operator_id => block for block in index.blocks), incoming,
        source_ids, order, equation_ids, ast_plans,
        Dict{UInt64,Vector{Any}}(), Dict{Any,Any}(),
        Dict{Tuple{String,ASTNode},Tuple{Vector{TypedPhysicalValue},Any}}(),
        Dict("residual_calls"=>0.0, "residual_seconds"=>0.0,
             "mesh_cache_hits"=>0.0, "mesh_cache_misses"=>0.0,
             "green_kernel_builds"=>0.0, "green_kernel_hits"=>0.0,
             "green_kernel_seconds"=>0.0, "green_kernel_bytes"=>0.0,
             "field_operator_calls"=>0.0, "field_operator_seconds"=>0.0,
             "max_dense_jacobian_elements"=>0.0))
end

function reset_execution_stats!(plan::LawExecutionPlan)
    for key in keys(plan.stats)
        plan.stats[key] = 0.0
    end
    plan
end

"""Evaluate the graph-declared residual `F(ydot,y,t)` in one shared path.

State blocks are taken from all `:state` operators and residual blocks from all
`:equation` operators. Algebraic state rates are omitted from `ydot`; their
values remain in `y` and their equations contribute residual rows.
"""
function assemble_residual(candidate::Candidate, ydot::AbstractVector{<:Real},
                           y::AbstractVector{<:Real}, t::Real;
                           plan::Union{Nothing,LawExecutionPlan}=nothing,
                           residual_trial::Bool=false,observe_builtin_domains::Bool=false,
                           capture_traces::Bool=true,probe_cache=nothing)
    execution = plan === nothing ? build_execution_plan(candidate) : plan
    execution.candidate === candidate || throw(ArgumentError(
        "execution plan belongs to a different Candidate; rebuild through complete_construction!"))
    index = execution.state_index
    length(y) == index.unknown_count ||
        throw(DimensionMismatch("y has $(length(y)) entries; graph declares $(index.unknown_count) state components"))
    length(ydot) == index.differential_count ||
        throw(DimensionMismatch("ydot has $(length(ydot)) entries; graph declares $(index.differential_count) differential components"))
    isfinite(t) || throw(ArgumentError("time t must be finite"))
    all(isfinite, y) || throw(ArgumentError("state vector y must contain finite values"))
    all(isfinite, ydot) || throw(ArgumentError("derivative vector ydot must contain finite values"))
    yvalues = Float64.(y)
    ydotvalues = Float64.(ydot)
    semantic_runtime_domain_check(candidate,index,yvalues)
    # A cache belongs to one immutable forcing snapshot and one plan.
    # Invalidate before doing any work so a failed domain probe cannot
    # publish partially evaluated values to the next side of a difference.
    reuse=false
    if probe_cache!==nothing
        residual_trial && !capture_traces && !observe_builtin_domains &&
            probe_cache.plan===execution || throw(ArgumentError("invalid tangent cache scope"))
        reuse=probe_cache.valid[] && isequal(t,probe_cache.time[])
        probe_cache.valid[]=false
        empty!(probe_cache.dirty)
    end
    computed = probe_cache===nothing ? Dict{Tuple{String,String},Any}() : probe_cache.computed
    equation_traces = Dict{String,Dict{String,Any}}()
    operator_traces = Dict{String,Dict{String,Any}}()
    for block in index.blocks
        _check_state_domain(block, view(yvalues, block.value_range))
    end

    # Source values and declared state values share the same Candidate graph;
    # runtime y and ydot replace only the corresponding declared state ports.
    for id in execution.source_operator_ids
        op = candidate.operators[id]
        reuse && op.kind!=:state && continue
        if op.kind == :input_data
            # Keep the values actually consumed by this evaluation. Inputs may
            # subsequently change, e.g. a time-step parameter on an adaptive
            # trajectory; copying prevents later mutation from rewriting history.
            input_values = capture_traces ? Dict{String,Any}() : nothing
            for (name, port) in op.outputs
                value = port.value
                _check_runtime_shape(port.type, value, "$id.$name")
                computed[(id, name)] = value isa Number ? Float64(value) : Float64.(value)
                capture_traces && (input_values[name] = deepcopy(computed[(id, name)]))
            end
            capture_traces && (operator_traces[id] = Dict{String,Any}("input_values" => input_values))
        elseif op.kind == :state
            block = execution.state_blocks_by_id[id]
            for (name, port) in op.outputs
                if reuse
                    if name=="value"
                        all(i->isequal(yvalues[i],probe_cache.y[i]),block.value_range) && continue
                    elseif name=="rate"
                        all(i->isequal(ydotvalues[i],probe_cache.rates[i]),block.rate_range) && continue
                    else
                        continue
                    end
                    push!(probe_cache.dirty,(id,name))
                end
                if name == "value"
                    value = _state_value_shape(block, view(yvalues, block.value_range))
                elseif name == "rate"
                    block.rate_range === nothing && throw(ArgumentError("algebraic state $id unexpectedly declares a rate port"))
                    value = _state_value_shape(block, view(ydotvalues, block.rate_range))
                elseif port.value !== nothing
                    value = port.value
                else
                    throw(ArgumentError("state $id has unsupported runtime port '$name' with no value"))
                end
                _check_runtime_shape(port.type, value, "$id.$name")
                computed[(id, name)] = value isa Number ? Float64(value) : Float64.(value)
            end
        elseif op.kind == :time
            length(op.outputs) == 1 || throw(ArgumentError("time operator $id must declare one output"))
            name = only(keys(op.outputs))
            port = op.outputs[name]
            _compatible(port.type, TypeSpec("s", :scalar)) ||
                throw(ArgumentError("time operator $id output must be scalar seconds"))
            computed[(id, name)] = unit_conversion_factor(parse_si_unit("s"),
                                                          port.type.physical.unit) * Float64(t)
        end
    end

    residual_started_ns = time_ns()
    inputs = Dict{String,Any}()
    # Work buffers belong to this evaluation. Traced nodes and mutable
    # diagnostic caches still retain their own snapshots.
    ast_scratch = capture_traces ? nothing : (values=Dict{String,TypedPhysicalValue}(), args=TypedPhysicalValue[])
    for id in execution.operator_order
        op = candidate.operators[id]
        compiled = execution.ast_plans[id]
        if reuse
            any(b->(b.source.operator,b.source.port) in probe_cache.dirty,compiled.bindings) || continue
            push!(probe_cache.dirty,(id,compiled.output.name))
        end
        empty!(inputs)
        for binding in compiled.bindings
            value = computed[(binding.source.operator,binding.source.port)]
            _check_runtime_shape(binding.type,value,binding.context)
            inputs[binding.name] = value isa Number ? binding.conversion*value : binding.conversion.*value
        end
        evaluated = _value_ast(op, op.root, inputs; trace=capture_traces,
                               compiled_plan=compiled, execution_plan=execution,residual_trial,observe_builtin_domains,
                               scratch=ast_scratch)
        value=evaluated
        if capture_traces
            traces=op.kind==:equation ? equation_traces : operator_traces
            traces[id]=evaluated.nodes
            value=evaluated.value
        end
        output=compiled.output
        _check_runtime_shape(output.type,value,output.context)
        computed[(id,output.name)] = value isa Number ? Float64(value) : Float64.(value)
    end

    equations = execution.equation_ids
    residual_by_equation = Dict{String,Any}()
    residual=Float64[]
    sizehint!(residual,index.unknown_count)
    for id in equations
        op = candidate.operators[id]
        name = only(keys(op.outputs))
        value = computed[(id, name)]
        probe_cache===nothing && (residual_by_equation[id] = value)
        value isa Number ? push!(residual,value) : append!(residual,vec(value))
    end
    if length(residual) != index.unknown_count
        missing = index.unknown_count - length(residual)
        condition = missing > 0 ? "underdetermined by $missing residual row(s)" : "overdetermined by $(-missing) residual row(s)"
        state_ids = join((block.operator_id for block in index.blocks), ", ")
        throw(DimensionMismatch("equation/state dimension conflict: $(length(residual)) residual components for $(index.unknown_count) unknowns ($(index.differential_count) differential, $(index.unknown_count-index.differential_count) algebraic), $condition; declared states=[$state_ids], equation blocks=[$(join(equations, ", "))]"))
    end
    all(isfinite, residual) || throw(ArgumentError("assembled residual contains non-finite values"))
    if probe_cache!==nothing
        copyto!(probe_cache.y,yvalues)
        copyto!(probe_cache.rates,ydotvalues)
        probe_cache.time[]=Float64(t)
        probe_cache.valid[]=true
    end
    execution.stats["residual_calls"] += 1
    execution.stats["residual_seconds"] += (time_ns() - residual_started_ns) / 1e9
    probe_cache===nothing || return (;residual)
    Evaluation(candidate_id=candidate.id, candidate_name=candidate.name,
               residual=residual, residual_by_equation=residual_by_equation,
               equation_traces=equation_traces, operator_traces=operator_traces,
               state_index=index,
               y=copy(yvalues), ydot=copy(ydotvalues), time=Float64(t))
end

"""Run `f` with an Evaluation's input snapshot, restoring the graph afterwards.

An old Evaluation without any snapshot retains the historical fixed-input
behavior. A partially present snapshot is rejected instead of silently mixing
historical and current values. This temporarily mutates the candidate and must
not run concurrently with another use of that same candidate.
"""
function with_evaluation_inputs(f::Function,candidate::Candidate,sample::Evaluation)
    sample.candidate_id==candidate.id || throw(ArgumentError("input snapshot belongs to another candidate"))
    inputops=[op for op in values(candidate.operators) if op.kind==:input_data]
    has_snapshot=any(op->begin
        trace=get(sample.operator_traces,op.id,nothing)
        trace isa AbstractDict && haskey(trace,"input_values")
    end,inputops)
    has_snapshot || return f()
    replacements=Tuple{PortSpec,Any}[]
    for op in inputops
        trace=get(sample.operator_traces,op.id,nothing)
        trace isa AbstractDict && haskey(trace,"input_values") && trace["input_values"] isa AbstractDict ||
            throw(ArgumentError("actual input snapshot is incomplete"))
        input_values=trace["input_values"]
        Set(keys(input_values))==Set(keys(op.outputs)) || throw(ArgumentError("actual input snapshot ports differ"))
        for (name,port) in op.outputs
            value=input_values[name]
            _check_runtime_shape(port.type,value,"$(op.id).$name snapshot")
            push!(replacements,(port,deepcopy(value)))
        end
    end
    previous=Any[port.value for (port,_) in replacements]
    try
        for (port,value) in replacements;port.value=value;end
        f()
    finally
        for (i,(port,_)) in enumerate(replacements);port.value=previous[i];end
    end
end

"""Replay an input snapshot on a working candidate with separate input ports."""
function evaluate_with_inputs_copy(f::Function,candidate::Candidate,sample::Evaluation)
    operators=copy(candidate.operators)
    for (id,op) in operators
        op.kind==:input_data || continue
        outputs=Dict(name=>PortSpec(port.type,deepcopy(port.value)) for (name,port) in op.outputs)
        operators[id]=HyperOperator(op.id,op.layer,op.kind,op.inputs,outputs,op.ast,op.root,op.metadata)
    end
    working=Candidate(candidate.id,candidate.name,candidate.format_version,operators,
        candidate.connections,candidate.parent_id,candidate.edit_description)
    with_evaluation_inputs(working,sample) do
        f(working)
    end
end

"""Reject a window that mixes recorded inputs and legacy fixed-input samples."""
function require_consistent_evaluation_inputs(candidate::Candidate,samples)
    inputids=[op.id for op in values(candidate.operators) if op.kind==:input_data]
    presence=[any(id->begin
        trace=get(sample.operator_traces,id,nothing)
        trace isa AbstractDict && haskey(trace,"input_values")
    end,inputids) for sample in samples]
    any(presence) && !all(presence) &&
        throw(ArgumentError("trajectory mixes recorded and missing input snapshots"))
    nothing
end

assemble_residual(candidate::Candidate, ydot::AbstractVector{<:Real},
                  y::AbstractVector{<:Real}; t::Real=0.0,
                  plan::Union{Nothing,LawExecutionPlan}=nothing,residual_trial::Bool=false,
                  observe_builtin_domains::Bool=false) =
    assemble_residual(candidate, ydot, y, t; plan,residual_trial,observe_builtin_domains)
