function _semantic_state_value(candidate::Candidate,index::StateIndex,y::AbstractVector,
                               store::SemanticStore,source_map)
    state_id = String(source_map["stores"][store.id]["state_operator"])
    block_index = findfirst(b->b.operator_id==state_id,index.blocks)
    block_index === nothing && throw(KeyError("semantic store $(store.id) state block $state_id is missing"))
    block = index.blocks[block_index]
    only(view(y,block.value_range))
end

function _semantic_domain_failure(guard::AbstractDict,actual::Dict{String,Float64})
    process_id = String(guard["process_id"])
    closure_id = String(guard["closure_id"])
    lo,hi = Float64(guard["temperature_min_K"]),Float64(guard["temperature_max_K"])
    hi_inclusive = Bool(guard["temperature_max_inclusive"])
    all_inside = all(v->v>=lo && (hi_inclusive ? v<=hi : v<hi),values(actual))
    all_inside && return true
    condition = "$(lo) <= T $(hi_inclusive ? "<=" : "<") $(hi) K"
    throw(SemanticAssemblyError("closure_domain_exit",process_id,
        "semantic process $process_id using closure $closure_id left applicability: actual temperatures $(actual) K; required $condition",
        Dict{String,Any}("process_id"=>process_id,"closure_id"=>closure_id,
            "actual_temperature_inputs_K"=>actual,"required_temperature_min_K"=>lo,
            "required_temperature_max_K"=>hi,"maximum_inclusive"=>hi_inclusive)))
end

"""Check state-dependent closure conditions on every common residual evaluation."""
function semantic_runtime_domain_check(candidate::Candidate,index::StateIndex,y::AbstractVector)
    for op in values(candidate.operators)
        guards = get(op.metadata,"semantic_runtime_guards",Any[])
        for guard in guards
            actual = Dict{String,Float64}()
            for side in ("from","to")
                store_id = String(get(guard,"$(side)_store",""))
                isempty(store_id) && continue
                state_id = "semantic_state_$(_sem_safe_id(store_id))"
                block_index = findfirst(b->b.operator_id==state_id,index.blocks)
                block_index === nothing && throw(KeyError("runtime closure guard references missing state $state_id"))
                block = index.blocks[block_index]
                energy = only(view(y,block.value_range)) *
                    unit_conversion_factor(parse_si_unit(block.unit),parse_si_unit("J"))
                capacity = Float64(guard["$(side)_capacity"]) *
                    unit_conversion_factor(parse_si_unit(String(guard["$(side)_capacity_unit"])),parse_si_unit("J/K"))
                actual[side=="from" ? "temperature_from" : "temperature_to"] = energy/capacity
            end
            external_temperature = get(guard,"external_temperature_K",nothing)
            isempty(String(get(guard,"to_store",""))) && external_temperature!==nothing &&
                (actual["temperature_to"] = Float64(external_temperature))
            _semantic_domain_failure(guard,actual)
            for condition in get(guard,"additional_applicability",Any[])
                input=String(condition["input"]); kind=String(condition["source_kind"])
                value,unit = if kind=="temperature"
                    haskey(actual,input) || throw(SemanticAssemblyError("applicability_unknown",String(guard["process_id"]),"required runtime input $input is unknown",Dict{String,Any}("input"=>input)))
                    (actual[input],"K")
                elseif kind=="store"
                    state_id="semantic_state_$(_sem_safe_id(String(condition["store_id"])))"
                    block_index=findfirst(b->b.operator_id==state_id,index.blocks)
                    block_index===nothing && throw(SemanticAssemblyError("applicability_unknown",String(guard["process_id"]),"required runtime state $state_id is missing",Dict{String,Any}("input"=>input)))
                    block=index.blocks[block_index]
                    (only(view(y,block.value_range)),block.unit)
                elseif kind=="parameter"
                    (Float64(condition["parameter_value"]),String(condition["parameter_unit"]))
                else
                    throw(ArgumentError("unknown applicability source '$kind'"))
                end
                _sem_condition_matches(condition,value,unit) || throw(SemanticAssemblyError("closure_domain_exit",String(guard["process_id"]),
                    "semantic closure $(guard["closure_id"]) required condition on $input failed at $value $unit",
                    Dict{String,Any}("process_id"=>guard["process_id"],"closure_id"=>guard["closure_id"],"input"=>input,"actual"=>value,"actual_unit"=>unit,"condition"=>condition)))
            end
        end
    end
    true
end

"""Apply semantic graph contract checks inside every shared AST residual evaluation."""
function semantic_graph_runtime_contract_check(op::HyperOperator,node::ASTNode,
                                               args::Vector{TypedPhysicalValue})
    enforcement=get(op.metadata,"semantic_graph_contract_enforcement",nothing)
    enforcement===nothing && return nothing
    String(enforcement)=="typed_kernel_domains_v1" || throw(ArgumentError(
        "operator $(op.id) declares unsupported semantic graph contract enforcement '$enforcement'"))
    node.op in _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS || return nothing
    records=get(op.metadata,"semantic_closure_contracts",Any[])
    matched=[record for record in records if String(get(record,"formula",""))==String(node.op)]
    length(matched)==1 || throw(SemanticAssemblyError("missing_closure_contract",op.id,
        "physical closure $(node.op) in $(op.id) has $(length(matched)) attached semantic contracts; exactly one is required",
        Dict{String,Any}("operator_id"=>op.id,"formula"=>String(node.op),
            "attached_contract_count"=>length(matched))))
    contract=only(matched)
    checks=get(contract,"runtime_checks",nothing)
    checks isa AbstractVector && !isempty(checks) || throw(SemanticAssemblyError(
        "missing_closure_contract",String(contract["id"]),
        "semantic closure $(contract["id"]) has no executable runtime applicability checks",
        Dict{String,Any}("closure_id"=>String(contract["id"]),"formula"=>String(node.op))))
    for check in checks
        check isa AbstractDict || throw(ArgumentError(
            "semantic closure $(contract["id"]) runtime check must be a table"))
        _sem_graph_apply_runtime_check!(check,contract,op,node,args)
    end
    unknown=String.(get(contract,"unknown_conditions",String[]))
    Dict{String,Any}("contract_id"=>String(contract["id"]),
        "formula"=>String(node.op),"known_preconditions_status"=>
            "typed_ports_shapes_connections_checked_declared_text_not_individually_verified",
        "state_dependent_conditions_status"=>"selected_formula_kernel_pending",
        "declared_condition_text_status"=>"descriptive_assumptions_unknown",
        "runtime_checks"=>checks,"unknown_conditions_status"=>
            (isempty(unknown) ? "none_declared" : "unknown_not_assumed_satisfied"),
        "unknown_conditions"=>unknown)
end

"""Observe registered numeric kernel checks without creating an admission gate.

Used only for an explicitly requested evaluation of an accepted state. The
caller still executes the original kernel; a failed observation is reported as
unknown applicability and never prevents solving the candidate.
"""
function semantic_graph_observe_builtin_domain(op::HyperOperator,node::ASTNode,
                                               args::Vector{TypedPhysicalValue})
    node.op in _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS || return nothing
    checks=_sem_graph_runtime_check_specs(node.op)
    descriptor=Dict{String,Any}("id"=>"builtin:$(node.op)","formula"=>String(node.op))
    issues=String[]
    for check in checks
        try
            _sem_graph_apply_runtime_check!(check,descriptor,op,node,args)
        catch err
            push!(issues,sprint(showerror,err))
        end
    end
    Dict{String,Any}("kind"=>"observed_builtin_numeric_domain", "formula"=>String(node.op),
        "runtime_checks"=>checks,"status"=>(isempty(issues) ? "passed" : "unknown"),"issues"=>issues,
        "scope"=>"actual numeric inputs and kernel return only; no experimental or device validity claim")
end

function semantic_negative_probe_report(compilation::SemanticCompilation, manifest_path::AbstractString)
    manifest = TOML.parsefile(manifest_path)
    cases = get(manifest,"cases",Any[])
    cases isa AbstractVector || throw(ArgumentError("semantic probe manifest cases must be an array"))
    root = dirname(abspath(manifest_path))
    records = Dict{String,Any}[]
    passed = true
    for item in cases
        id = String(get(item,"id",""))
        path = normpath(joinpath(root,String(get(item,"input",""))))
        expected = String(get(item,"expected_code",""))
        observed = "unexpected_success"
        message = ""
        details = Dict{String,Any}()
        try
            load_semantic_candidate(path)
        catch err
            message = sprint(showerror,err)
            if err isa SemanticAssemblyError
                observed = err.code
                details = err.details
            end
        end
        ok = observed == expected
        passed &= ok
        push!(records,Dict{String,Any}("case_id"=>id,"input"=>path,
            "expected_code"=>expected,"observed_code"=>observed,
            "status"=>(ok ? "passed" : "failed"),"message"=>message,"details"=>details))
    end

    # Exercise the same state-dependent guard used by assemble_residual, without
    # advancing a state or starting an independent solve.
    runtime = Dict{String,Any}("case_id"=>"runtime_domain_exit",
        "status"=>"failed","expected_code"=>"closure_domain_exit")
    try
        probe_mode = String(get(manifest,"runtime_probe_mode","explicit_store_temperature"))
        store_id, temp = if probe_mode == "first_guarded_store_upper_exit"
            targets = Any[]
            for operator_id in sort!(collect(keys(compilation.candidate.operators)))
                operator = compilation.candidate.operators[operator_id]
                for guard in get(operator.metadata,"semantic_runtime_guards",Any[])
                    guarded_store = String(get(guard,"from_store",""))
                    if !isempty(guarded_store) && haskey(compilation.model.stores,guarded_store)
                        push!(targets,(guarded_store,Float64(guard["temperature_max_K"]),String(operator_id)))
                    end
                end
            end
            if isempty(targets)
                # Conserved imports enforce their selected registered model at
                # every residual evaluation, rather than the old guard table.
                for (pid,entry) in get(compilation.source_map,"processes",Dict())
                    opid=String(get(entry,"model_operator",""));haskey(compilation.candidate.operators,opid) || continue
                    formula=String(get(compilation.candidate.operators[opid].metadata,"semantic_formula",""))
                    haskey(semantic_model_registry(),formula) || continue
                    contract=semantic_model_registry()[formula].contract
                    ref=String(get(get(entry,"inputs",Dict()),"temperature_from",""))
                    startswith(ref,"temperature:") || continue
                    sid=ref[length("temperature:")+1:end]
                    haskey(compilation.model.stores,sid) && push!(targets,(sid,Float64(contract.temperature_max_K),opid))
                end
            end
            isempty(targets) && throw(ArgumentError("no thermal store has a state-dependent closure guard"))
            sort!(targets;by=target->(target[1],target[3]))
            (first(targets)[1],first(targets)[2] + Float64(get(manifest,"runtime_probe_offset_K",1.0)))
        elseif probe_mode == "explicit_store_temperature"
            (String(get(manifest,"runtime_probe_store","")),
             Float64(get(manifest,"runtime_probe_temperature_K",NaN)))
        else
            throw(ArgumentError("unsupported semantic runtime probe mode '$probe_mode'"))
        end
        haskey(compilation.model.stores,store_id) || throw(ArgumentError("runtime probe store is missing"))
        store = compilation.model.stores[store_id]
        y = initial_state(compilation.candidate)
        index = state_index(compilation.candidate)
        block_id = String(compilation.source_map["stores"][store_id]["state_operator"])
        block = only(filter(b->b.operator_id==block_id,index.blocks))
        y[first(block.value_range)] = _sem_store_energy_in_unit(store,temp)
        if any(haskey(entry,"model_operator") for entry in values(get(compilation.source_map,"processes",Dict())))
            assemble_residual(compilation.candidate,zeros(index.differential_count),y,0.0)
        else
            semantic_runtime_domain_check(compilation.candidate,index,y)
        end
        runtime["observed_code"] = "unexpected_success"
        runtime["message"] = "state-dependent closure guard accepted an out-of-domain state"
    catch err
        runtime["message"] = sprint(showerror,err)
        if err isa SemanticAssemblyError
            runtime["observed_code"] = err.code
            runtime["details"] = err.details
        else
            runtime["observed_code"] = "unexpected_error"
        end
    end
    runtime_ok = get(runtime,"observed_code","") == runtime["expected_code"]
    runtime["status"] = runtime_ok ? "passed" : "failed"
    passed &= runtime_ok
    Dict{String,Any}("status"=>(passed ? "passed" : "failed"),
        "assembly_negative_cases"=>records,"runtime_domain_check"=>runtime,
        "state_advance_count"=>0,"solver_calls"=>0)
end
