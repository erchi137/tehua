function _native_direct_ref(candidate::Candidate,op::HyperOperator,node::ASTNode,i::Int)
    arg=String(node.args[i]);startswith(arg,"\$") || throw(ArgumentError("input is not a direct port"))
    edge=only(filter(e->e.target.operator==op.id && e.target.port==arg[2:end],candidate.connections))
    (edge.source.operator,edge.source.port)
end

"""Check whether the selected driver really accounts for declared auxiliary loads.

Uses the common system account, declared boundary links and the actual source
traces at every step. This is not an inference from operator names or net totals.
"""
function _native_driver_auxiliary_context(candidate::Candidate,samples,driver::HyperOperator,system,links)
    result=Dict{String,Any}("status"=>"unknown")
    try
        system isa AbstractDict && get(system,"status","")=="computed" || error("actual system account is unavailable")
        links isa AbstractDict && get(links,"status","")=="partial" || error("actual boundary-to-inventory links are unavailable")
        contract=native_system_energy_contract(candidate);contract isa AbstractDict || error("system contract missing")
        spec=get(driver.metadata,"native_driver_energy_exchange",nothing);spec isa AbstractDict || error("driver exchange declaration missing")
        inventory=String(spec["inventory_id"]);balance=String(spec["balance_equation"]);reserve=String(spec["reserve_state"])
        _native_direct_ref(candidate,driver,driver.ast[driver.root],4)==(reserve,"value") || error("driver does not consume the declared reserve")
        exchange=get(get(get(system,"driver_energy_exchange",Dict()),"exchanges",Dict()),driver.id,nothing)
        exchange isa AbstractDict && get(exchange,"status","")=="computed" && get(exchange,"inventory","")==inventory || error("actual driver/circuit exchange not verified")
        ids=get(spec,"auxiliary_heat_outputs",nothing)
        ids isa AbstractVector && !isempty(ids) && all(x->x isa AbstractString && !isempty(x),ids) && length(unique(ids))==length(ids) || error("auxiliary boundary declarations missing or duplicated")
        byid=get(links,"links",Dict());contributions=get(system,"actual_contributions",Dict());series=get(system,"boundary_series",Dict())
        sources=Set{Tuple{String,String}}();total=0.0;positive=false
        for rawid in ids
            id=String(rawid);link=get(byid,id,nothing)
            link isa AbstractDict && get(link,"status","")=="computed" && get(link,"inventory_id","")==inventory &&
                get(link,"target_equation","")==balance && get(link,"target_inventory_source_operator","")==reserve || error("auxiliary $id is not linked to the actual driver reserve")
            sid=String(link["source_operator"]);sport=String(link["source_port"]);target=String(link["target_port"])
            (sid,sport) in sources && error("auxiliary source is duplicated");push!(sources,(sid,sport))
            source=candidate.operators[sid]
            declarations=get(source.metadata,"native_energy_boundaries",Any[])
            declared=filter(x->x isa AbstractDict && get(x,"id","")==id && get(x,"source_port","")==sport &&
                get(x,"target_operator","")==balance && get(x,"target_port","")==target &&
                get(x,"category","")=="heat" && get(x,"orientation","")=="positive_out",declarations)
            length(declared)==1 || error("auxiliary $id has no matching actual heat-boundary declaration")
            any(e->e.source.operator==sid && e.source.port==sport && e.target.operator==balance && e.target.port==target,candidate.connections) || error("auxiliary $id is not connected to the actual reserve equation")
            matches=[v for v in values(contributions) if v isa AbstractDict && get(v,"inventory","")==inventory &&
                get(v,"source_operator","")==sid && get(v,"source_port","")==sport && get(v,"lineage","")==get(link,"term_lineage",nothing)]
            length(matches)==1 || error("auxiliary $id reserve contribution is absent or duplicated")
            rates=only(matches)["rates_W"];rows=get(series,id,nothing)
            rates isa AbstractVector && rows isa AbstractVector && length(rates)==length(rows)==length(samples)-1 || error("auxiliary $id time samples differ")
            source.kind==:ast && source.root!==nothing && length(source.outputs)==1 || error("auxiliary source is not an actual scalar process")
            factor=unit_conversion_factor(source.outputs[sport].type.physical.unit,parse_si_unit("W"))
            for k in eachindex(rates)
                value=Float64(samples[k+1].operator_traces[sid][String(source.root)])*factor
                parts=Float64.(rows[k]["signed_into_power_W_parts"]);boundary=sum(parts);rate=Float64(rates[k])
                all(isfinite,(value,boundary,rate)) && value>=0 || error("auxiliary $id power is invalid")
                scale=max(abs(value),abs(boundary),abs(rate),1e-12)
                abs(boundary+value)<=1e-10*scale && abs(rate+value)<=1e-10*scale || error("auxiliary $id boundary and reserve rates differ")
                dt=samples[k+1].time-samples[k].time;dt>0 || error("auxiliary interval is invalid")
                total+=value*dt;positive|=value>0
            end
        end
        inventory_sources=Set((String(v["source_operator"]),String(v["source_port"])) for v in values(contributions)
            if v isa AbstractDict && get(v,"inventory","")==inventory)
        all(x->x in sources || x[1]==driver.id,inventory_sources) || error("additional reserve source is not classified")
        efficiency_ref=_native_direct_ref(candidate,driver,driver.ast[driver.root],3)
        fixed_efficiency=candidate.operators[efficiency_ref[1]].kind==:input_data
        merge!(result,Dict("status"=>"computed","reserve_inventory"=>inventory,"reserve_state"=>reserve,
            "balance_equation"=>balance,"auxiliary_boundary_ids"=>String.(ids),"auxiliary_energy_J"=>total,
            "nonzero_load_observed"=>positive,"fixed_efficiency_declared"=>fixed_efficiency,
            "scope"=>"actual sampled window; declared auxiliary loads and their reserve/heat ownership only, with no cycle inference"))
    catch err
        result["reason"]=sprint(showerror,err)
    end
    result
end

function _native_driver_limiter_connected(candidate::Candidate,driver::HyperOperator,limiter::HyperOperator)
    try
        voltage=_native_direct_ref(candidate,driver,driver.ast[driver.root],1)
        output=(limiter.id,only(keys(limiter.outputs)))
        voltage==output && return true
        state=candidate.operators[voltage[1]]
        state.kind==:state && get(state.metadata,"state_role","")=="algebraic" && voltage[2]=="value" || return false
        for eq in values(candidate.operators)
            eq.kind==:equation && eq.root!==nothing && get(eq.metadata,"state_equation_for","")==state.id || continue
            node=eq.ast[eq.root]
            node.op==:subtract && length(node.args)==2 || continue
            refs=(_native_direct_ref(candidate,eq,node,1),_native_direct_ref(candidate,eq,node,2))
            ((refs[1]==voltage && refs[2]==output) || (refs[2]==voltage && refs[1]==output)) && return true
        end
    catch err
        (is_physical_input_error(err) || err isa KeyError) || rethrow()
    end
    false
end

"""Verify the actual reserve-to-limiter-to-voltage connection at depletion.

Boundary probes evaluate only the already connected operators at zero reserve;
they do not advance a trajectory or replace an accepted sample.
"""
function _native_driver_depletion_context(candidate::Candidate,samples,driver::HyperOperator,limiter::HyperOperator,auxiliary)
    result=Dict{String,Any}("status"=>"unknown")
    try
        auxiliary isa AbstractDict && get(auxiliary,"status","")=="computed" || error("actual auxiliary accounting is incomplete")
        _native_driver_limiter_connected(candidate,driver,limiter) || error("actual voltage is not connected to the limiter")
        reserve_ref=_native_direct_ref(candidate,driver,driver.ast[driver.root],4)
        reserve=candidate.operators[reserve_ref[1]]
        reserve.kind==:state && reserve_ref[2]=="value" && get(reserve.metadata,"physical_domain","")=="nonnegative" ||
            error("actual reserve is not a nonnegative state")
        limiter_node=limiter.ast[limiter.root]
        limiter_reserve=_native_direct_ref(candidate,limiter,limiter_node,2)
        limiter_voltage=_native_direct_ref(candidate,driver,driver.ast[driver.root],1)
        allocator=nothing;reserve_port=""
        if limiter_reserve!=reserve_ref
            allocator=candidate.operators[limiter_reserve[1]]
            allocator.kind==:ast && allocator.root!==nothing && length(allocator.outputs)==1 &&
                limiter_reserve[2]==only(keys(allocator.outputs)) || error("available reserve source is not a direct actual operator")
            ports=[name for name in keys(allocator.inputs) if any(e->e.source.operator==reserve_ref[1] &&
                e.source.port==reserve_ref[2] && e.target.operator==allocator.id && e.target.port==name,candidate.connections)]
            length(ports)==1 || error("available-reserve operator does not uniquely consume the actual reserve")
            reserve_port=only(ports)
        end
        equality=nothing
        if limiter_voltage!=(limiter.id,only(keys(limiter.outputs)))
            eqs=[eq for eq in values(candidate.operators) if eq.kind==:equation && eq.root!==nothing &&
                get(eq.metadata,"state_equation_for","")==limiter_voltage[1] && eq.ast[eq.root].op==:subtract &&
                length(eq.ast[eq.root].args)==2 && try
                    refs=(_native_direct_ref(candidate,eq,eq.ast[eq.root],1),_native_direct_ref(candidate,eq,eq.ast[eq.root],2))
                    limiter_voltage in refs && (limiter.id,only(keys(limiter.outputs))) in refs
                catch err; (is_physical_input_error(err) || err isa KeyError) || rethrow(); false end]
            length(eqs)==1 || error("actual voltage equality is missing or ambiguous")
            equality=only(eqs)
        end
        max_equality=0.0
        for sample in samples
            block=only(filter(x->x.operator_id==reserve.id,sample.state_index.blocks))
            actual_reserve=only(sample.y[block.value_range]);isfinite(actual_reserve) && actual_reserve>=0 || error("actual reserve violates its domain")
            if allocator!==nothing
                inputs=Dict{String,Any}(String(port)=>_native_actual_connected_input(candidate,sample,allocator,String(port),type.unit)
                    for (port,type) in allocator.inputs)
                inputs[reserve_port]=0.0
                available=_value_ast(allocator,allocator.root,inputs)
                available isa Real && isfinite(available) && iszero(available) || error("actual reserve allocation does not vanish at zero reserve")
            end
            inputs=Dict{String,Any}(String(port)=>_native_actual_connected_input(candidate,sample,limiter,String(port),type.unit)
                for (port,type) in limiter.inputs)
            rport=String(limiter_node.args[2])[2:end];iport=String(limiter_node.args[3])[2:end]
            inputs[rport]=0.0
            for test_current in (0.0,inputs[iport])
                inputs[iport]=test_current
                voltage=_value_ast(limiter,limiter.root,inputs)
                voltage isa Real && isfinite(voltage) && iszero(voltage) || error("limiter supplies nonzero voltage at zero available reserve")
            end
            if equality!==nothing
                measured=Float64(sample.equation_traces[equality.id][String(equality.root)])
                isfinite(measured) || error("actual voltage equality residual is nonfinite")
                max_equality=max(max_equality,abs(measured))
            end
        end
        merge!(result,Dict("status"=>"computed","reserve_state"=>reserve.id,"limiter"=>limiter.id,
            "actual_voltage_source"=>limiter_voltage[1],"voltage_equality"=>(equality===nothing ? "direct" : equality.id),
            "maximum_actual_voltage_equality_residual_V"=>max_equality,
            "scope"=>"actual sampled connection and zero-reserve operator probes; accepted trajectory residual remains separately checked by its solver"))
    catch err
        result["reason"]=sprint(showerror,err)
    end
    result
end

"""Replay actual samples to check locally declared closure guards."""
function _native_local_semantic_observations(candidate::Candidate,samples,targets)
    records=Dict{Tuple{String,String},Vector{Any}}(key=>Any[] for key in targets)
    isempty(targets) && return records
    plan=build_execution_plan(candidate)
    for sample in samples
        replay=with_evaluation_inputs(candidate,sample) do
            assemble_residual(candidate,sample.ydot,sample.y,sample.time;plan)
        end
        _native_applicability_value_matches(sample.residual,replay.residual) ||
            throw(ArgumentError("actual residual differs during local closure applicability replay"))
        for (id,name) in targets
            op=candidate.operators[id]
            actual=op.kind==:equation ? get(sample.equation_traces,id,Dict()) : get(sample.operator_traces,id,Dict())
            checked=op.kind==:equation ? get(replay.equation_traces,id,Dict()) : get(replay.operator_traces,id,Dict())
            haskey(actual,name) && haskey(checked,name) && _native_applicability_value_matches(actual[name],checked[name]) ||
                throw(ArgumentError("local closure output differs during actual-sample replay"))
            push!(records[(id,name)],Dict("status"=>"passed"))
        end
    end
    records
end

"""Assess actual executable closure conditions at every native sample.

Free-text preconditions and declared unknowns are not treated as verified.
The result covers only the enumerated in-repository physical kernels, not
unmodeled physics or experimental validation.
"""
function native_model_applicability(candidate::Candidate,samples::AbstractVector{<:Evaluation};
        allow_expression_only::Bool=false,system_energy=nothing,boundary_inventory_links=nothing)
    issues=String[];checks=Dict{String,Any}[]
    isempty(samples) && return Dict{String,Any}("status"=>"unknown","issues"=>["actual samples are missing"])
    numerical_spatial=Set((:spatial_gradient,:spatial_curl,:spatial_vertex_to_cell_mean))
    roots=Set(op.id for op in values(candidate.operators) if op.kind==:equation ||
        any(key->haskey(op.metadata,key),("native_engineering_constraints","native_derived_energy_inventories",
            "native_energy_boundaries","native_magnetic_energy","native_material_specific_energy_views")))
    active_operators=copy(roots);pending=collect(roots)
    while !isempty(pending)
        target=pop!(pending)
        for edge in candidate.connections
            edge.target.operator==target || continue
            source=edge.source.operator
            source in active_operators && continue
            push!(active_operators,source);push!(pending,source)
        end
    end
    # State and input operators have no expression tree; only actual ASTs can
    # contribute closure kernels. Keep invalid roots on nonempty trees visible.
    active_nodes=Dict(op.id=>Set(first(_ast_plan_signature(op,String(op.root)))) for op in values(candidate.operators) if op.root!==nothing && !isempty(op.ast))
    builtin_targets=Tuple{String,String}[]
    for op in values(candidate.operators), (nodeid,node) in op.ast
        (allow_expression_only || op.id in active_operators) || continue
        String(nodeid) in get(active_nodes,op.id,Set{String}()) || continue
        node.op in _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS || continue
        get(op.metadata,"semantic_graph_contract_enforcement",nothing)===nothing || continue
        existing=get(op.metadata,"semantic_closure_contracts",Any[])
        existing isa AbstractVector || continue
        any(x->x isa AbstractDict && get(x,"formula","")==string(node.op),existing) && continue
        push!(builtin_targets,(op.id,String(nodeid)))
    end
    builtin_error=""
    builtin_observations=try
        _native_builtin_domain_observations(candidate,samples,builtin_targets)
    catch err
        builtin_error=sprint(showerror,err)
        Dict{Tuple{String,String},Vector{Any}}()
    end
    local_targets=Tuple{String,String}[]
    if allow_expression_only
        for op in values(candidate.operators), (nodeid,node) in op.ast
            node.op==:semantic_process_rate && get(op.metadata,"semantic_local_closure",nothing) isa AbstractDict || continue
            String(nodeid) in get(active_nodes,op.id,Set{String}()) || continue
            push!(local_targets,(op.id,String(nodeid)))
        end
    end
    local_error=""
    local_observations=try
        _native_local_semantic_observations(candidate,samples,local_targets)
    catch err
        local_error=sprint(showerror,err)
        Dict{Tuple{String,String},Vector{Any}}()
    end
    driver_contexts=Dict{String,Any}()
    for op in values(candidate.operators)
        haskey(op.metadata,"native_driver_energy_exchange") || continue
        op.root!==nothing && op.ast[op.root].op==:driver_resource_rate || continue
        driver_contexts[op.id]=_native_driver_auxiliary_context(candidate,samples,op,system_energy,boundary_inventory_links)
    end
    for op in values(candidate.operators), (nodeid,node) in op.ast
        (allow_expression_only || op.id in active_operators) || continue
        String(nodeid) in get(active_nodes,op.id,Set{String}()) || continue
        (_is_coupled_ast(node.op) || _is_spatial_ast(node.op)) && !(node.op in numerical_spatial) || continue
        name=String(nodeid);entry=Dict{String,Any}("operator"=>op.id,"node"=>name,"formula"=>string(node.op),"status"=>"unknown");push!(checks,entry)
        try
            if node.op==:semantic_process_rate && allow_expression_only
                formula=String(get(op.metadata,"semantic_formula",""))
                if !haskey(semantic_model_registry(),formula)
                    local_contract=get(op.metadata,"semantic_local_closure",nothing)
                    guards=get(op.metadata,"semantic_runtime_guards",nothing)
                    local_contract isa AbstractDict && guards isa AbstractVector && length(guards)==1 &&
                        only(guards) isa AbstractDict &&
                        get(only(guards),"closure_id",nothing)==get(op.metadata,"semantic_closure_id",nothing) ||
                        throw(ArgumentError("local semantic closure and its runtime guard are missing or inconsistent"))
                    guard=only(guards)
                    for key in ("temperature_min_K","temperature_max_K","temperature_max_inclusive")
                        haskey(guard,key) && haskey(local_contract,key) && isequal(guard[key],local_contract[key]) ||
                            throw(ArgumentError("local closure guard differs from its selected contract: $key"))
                    end
                    order=get(local_contract,"input_order",nothing)
                    order isa AbstractVector && length(order)==length(node.args) &&
                        all(x->x isa AbstractString && !isempty(x),order) ||
                        throw(ArgumentError("local closure input contract does not match its actual operator"))
                    isempty(local_error) || throw(ArgumentError("local closure replay failed: $local_error"))
                    observations=get(local_observations,(op.id,name),Any[])
                    length(observations)==length(samples) && all(x->get(x,"status","")=="passed",observations) ||
                        throw(ArgumentError("local closure was not checked on every actual sample"))
                    entry["status"]="within_executable_declared_domains"
                    entry["contract_id"]=String(op.metadata["semantic_closure_id"])
                    entry["scope"]="original local closure and executable guards replayed at actual samples; model error and device validity remain unknown"
                    continue
                end
                registered=semantic_model_registry()[formula].contract
                get(op.metadata,"semantic_closure_id",registered.id)==registered.id || throw(ArgumentError("selected semantic closure differs from its registered model"))
                for sample in samples
                    trace=op.kind==:equation ? get(sample.equation_traces,op.id,Dict()) : get(sample.operator_traces,op.id,Dict())
                    haskey(trace,name) || throw(ArgumentError("registered semantic closure lacks an actual sample trace"))
                    actual=trace[name];v=actual isa Real ? [Float64(actual)] : Float64.(vec(actual))
                    !isempty(v) && all(isfinite,v) || throw(ArgumentError("registered semantic closure trace is invalid"))
                end
                trajectory_check=semantic_model_registry()[formula].trajectory_applicability_check
                if trajectory_check!==nothing
                    observed=trajectory_check(candidate,samples,op)
                    observed isa AbstractDict || throw(ArgumentError("trajectory applicability callback must return evidence"))
                    entry["trajectory_applicability"]=observed
                    get(observed,"status","")=="met" || throw(ArgumentError("trajectory applicability condition is not established: $(get(observed,"reason","condition not met"))"))
                end
                entry["status"]="within_executable_declared_domains";entry["contract_id"]=registered.id
                continue
            end
            node.op in _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS || throw(ArgumentError("physical kernel has no registered applicability profile"))
            if (op.id,name) in builtin_targets
                isempty(builtin_error) || throw(ArgumentError("actual numeric-domain replay failed: $builtin_error"))
                observations=get(builtin_observations,(op.id,name),Any[])
                length(observations)==length(samples) && all(x->x isa AbstractDict &&
                    get(x,"status","")=="passed" && get(x,"formula","")==string(node.op) &&
                    get(x,"runtime_checks",nothing)==_sem_graph_runtime_check_specs(node.op) &&
                    get(x,"formula_kernel_domain_status","")=="kernel_returned_without_domain_error",observations) ||
                    throw(ArgumentError("actual built-in numeric domain is unavailable or outside its registered bounds"))
                entry["numeric_domain_status"]="verified_at_actual_samples"
                entry["numeric_domain_evidence"]="actual matched residual and operator values; registered checks on the connected inputs"
                entry["model_error_uncertainty_status"]="unknown"
                if haskey(_SHELL_MODEL_DOMAINS,node.op) && allow_expression_only
                    domain=_SHELL_MODEL_DOMAINS[node.op]
                    entry["selected_model_evidence"]=Dict("status"=>"verified_for_declared_model",
                        "basis"=>domain.basis,"baseline_error_basis"=>domain.error)
                elseif node.op==:optically_thin_bremsstrahlung && allow_expression_only
                    entry["selected_model_evidence"]=Dict("status"=>"verified_for_declared_model",
                        "basis"=>"connected optically thin thermal electron-ion and electron-electron free–free kernel",
                        "baseline_error_basis"=>"optical depth, nonthermal populations and free–free model-form error unquantified")
                elseif node.op in _NATIVE_INTRINSIC_MODEL_FORMULAS
                    model=_native_verified_builtin_model(candidate,samples,op,node,name,system_energy)
                    entry["selected_model_evidence"]=model
                    get(model,"status","")=="verified_for_declared_model" ||
                        throw(ArgumentError("numeric domain is verified; selected-model condition remains unknown: $(get(model,"reason","missing evidence"))"))
                elseif !(node.op in _NATIVE_INTRINSIC_EXACT_FORMULAS)
                    throw(ArgumentError("numeric domain is verified; physical applicability of the selected approximation remains unknown"))
                end
                entry["status"]="within_executable_declared_domains"
                entry["contract_id"]="intrinsic:$(node.op)"
                entry["scope"]="selected connected model on actual samples only; unquantified model error and device validity remain unknown"
                continue
            end
            get(op.metadata,"semantic_graph_contract_enforcement","")=="typed_kernel_domains_v1" || throw(ArgumentError("physical kernel lacks an enforced closure contract"))
            contracts=get(op.metadata,"semantic_closure_contracts",nothing)
            contracts isa AbstractVector || throw(ArgumentError("physical closure contracts are missing"))
            found=filter(x->x isa AbstractDict && get(x,"formula","")==string(node.op),contracts)
            length(found)==1 || throw(ArgumentError("physical kernel requires exactly one closure contract"))
            contract=only(found)
            conditions=Dict{String,Vector{String}}()
            for key in ("known_preconditions","state_dependent_conditions","unknown_conditions")
                declared=get(contract,key,nothing)
                declared isa AbstractVector && all(x->x isa AbstractString && !isempty(strip(x)),declared) ||
                    throw(ArgumentError("closure condition declarations are missing or malformed"))
                conditions[key]=String.(declared)
            end
            # Preserve the original unknown text. A model can explicitly
            # identify unquantified model errors; unclassified unknowns and
            # unverified necessary conditions continue to block evaluation.
            error_conditions=get(contract,"unquantified_model_errors",String[])
            error_conditions isa AbstractVector && all(x->x isa AbstractString && !isempty(strip(x)),error_conditions) ||
                throw(ArgumentError("model-error classification is malformed"))
            model_errors=String.(error_conditions)
            length(unique(model_errors))==length(model_errors) &&
                all(x->x in conditions["unknown_conditions"],model_errors) ||
                throw(ArgumentError("model-error classification must reference distinct declared unknowns"))
            if !isempty(model_errors)
                basis=get(contract,"unquantified_model_errors_basis",nothing)
                basis isa AbstractString && !isempty(strip(basis)) ||
                    throw(ArgumentError("model-error classification needs a declared basis"))
                entry["unquantified_model_errors_basis"]=String(basis)
            end
            required=get(contract,"required_unknown_conditions",String[])
            required isa AbstractVector && all(x->x isa AbstractString && !isempty(strip(x)),required) ||
                throw(ArgumentError("required-condition declarations are malformed"))
            required=String.(required)
            any(x->x in model_errors,required) && throw(ArgumentError("a required condition cannot be classified only as model error"))
            unknown_conditions=conditions["unknown_conditions"]
            entry["declared_unknown_conditions"]=unknown_conditions
            runtime=get(contract,"runtime_checks",nothing)
            runtime isa AbstractVector && runtime==_sem_graph_runtime_check_specs(node.op) ||
                throw(ArgumentError("closure lacks the registered executable check set"))
            for sample in samples
                trace=op.kind==:equation ? get(sample.equation_traces,op.id,Dict()) : get(sample.operator_traces,op.id,Dict())
                record=get(trace,name*".semantic_contract_applicability",nothing)
                record isa AbstractDict && get(record,"contract_id","")==get(contract,"id",nothing) &&
                    get(record,"formula_kernel_domain_status","")=="kernel_returned_without_domain_error" &&
                    get(record,"unknown_conditions_status","")==(isempty(unknown_conditions) ? "none_declared" : "unknown_not_assumed_satisfied") &&
                    get(record,"unknown_conditions",nothing)==unknown_conditions && get(record,"runtime_checks",nothing)==runtime ||
                    throw(ArgumentError("actual sample lacks matching executable closure evidence"))
            end
            verified=_native_verified_closure_conditions(candidate,samples,op,node,name)
            described=vcat(conditions["known_preconditions"],conditions["state_dependent_conditions"])
            entry["verified_declared_conditions"]=[x for x in described if x in verified]
            entry["verified_condition_basis"]="actual connected typed inputs and independently reconstructed selected formula at every sample"
            # The selected Ohm kernel explicitly documents omitted Maxwell
            # waves/displacement current as its approximation. This is an
            # unquantified model discrepancy unless the task explicitly marks
            # that condition required. The original unknown text is retained.
            omitted="Displacement current and full Maxwell wave effects are omitted"
            if node.op==:em_ohm_residual && omitted in unknown_conditions && !(omitted in required) &&
               "The selected residual is J minus sigma times (E plus u cross B)" in verified &&
               occursin("quasi-static",lowercase(String(get(contract,"fidelity",""))))
                omitted in model_errors || push!(model_errors,omitted)
                entry["kernel_derived_model_error_basis"]="selected nonrelativistic quasistatic Ohm kernel explicitly omits displacement current and wave effects; error remains unquantified"
            end
            resolved_unknown=String[];model_error_components=String[]
            connected_driver=nothing;driver_context=nothing
            if node.op==:driver_resource_rate && haskey(driver_contexts,op.id)
                connected_driver=op;driver_context=driver_contexts[op.id]
            elseif node.op==:resource_limited_voltage
                matches=[d for d in values(candidate.operators) if haskey(driver_contexts,d.id) &&
                    _native_driver_limiter_connected(candidate,d,op)]
                if length(matches)==1
                    connected_driver=only(matches);driver_context=driver_contexts[connected_driver.id]
                end
            end
            if driver_context isa AbstractDict && get(driver_context,"status","")=="computed"
                entry["actual_driver_auxiliary_context"]=driver_context
                limiter_text="resource replenishment and auxiliary reserve loads, both omitted in this bounded model"
                driver_text="efficiency variation with load and auxiliary energy draw"
                if node.op==:resource_limited_voltage && limiter_text in unknown_conditions && !(limiter_text in required)
                    push!(resolved_unknown,limiter_text)
                    entry["resolved_auxiliary_basis"]="actual declared auxiliary sources enter the reserve and matching heat boundaries; the explicit finite non-cycle task declares no replenishment"
                elseif node.op==:driver_resource_rate && driver_text in unknown_conditions && !(driver_text in required) &&
                       get(driver_context,"fixed_efficiency_declared",false)==true
                    push!(resolved_unknown,driver_text)
                    push!(model_error_components,"efficiency variation with load")
                    entry["resolved_auxiliary_basis"]="actual declared auxiliary sources enter the reserve and matching heat boundaries; load dependence of the selected fixed efficiency remains unquantified"
                end
                if node.op==:driver_resource_rate
                    limiters=[other for other in values(candidate.operators) if other.root!==nothing &&
                        haskey(other.ast,other.root) && other.ast[other.root].op==:resource_limited_voltage &&
                        _native_driver_limiter_connected(candidate,op,other)]
                    if length(limiters)==1
                        depletion=_native_driver_depletion_context(candidate,samples,op,only(limiters),driver_context)
                        entry["actual_driver_depletion_context"]=depletion
                        if get(depletion,"status","")=="computed"
                            push!(verified,"reserve energy remains nonnegative and actual voltage goes to zero as the reserve is depleted")
                            entry["verified_declared_conditions"]=[x for x in described if x in verified]
                        end
                    end
                end
            end
            unverified=vcat(filter(x->!(x in verified),described),required,
                filter(x->!(x in model_errors) && !(x in resolved_unknown),unknown_conditions))
            entry["unquantified_model_errors"]=model_errors
            entry["resolved_unknown_conditions"]=resolved_unknown
            entry["unquantified_model_error_components"]=model_error_components
            entry["model_error_uncertainty_status"]=isempty(model_errors) && isempty(model_error_components) ? "none_declared" : "unknown"
            entry["unverified_required_conditions"]=unverified
            isempty(unverified) || throw(ArgumentError("unverified required closure conditions remain"))
            entry["status"]="within_executable_declared_domains";entry["contract_id"]=String(contract["id"])
        catch err
            entry["reason"]=sprint(showerror,err);push!(issues,"$(op.id).$name: $(entry["reason"])")
        end
    end
    if allow_expression_only
        for op in values(candidate.operators)
            op.kind==:ast && op.root!==nothing || continue
            name=String(op.root);entry=Dict{String,Any}("operator"=>op.id,"node"=>name,"formula"=>"typed_expression","status"=>"unknown")
            push!(checks,entry)
            try
                for sample in samples
                    trace=get(sample.operator_traces,op.id,Dict());haskey(trace,name) || throw(ArgumentError("typed expression lacks its actual sample trace"))
                    actual=trace[name];v=actual isa Real ? [Float64(actual)] : Float64.(vec(actual))
                    !isempty(v) && all(isfinite,v) || throw(ArgumentError("typed expression trace is invalid"))
                end
                entry["status"]="within_executable_declared_domains";entry["contract_id"]="typed_expression"
            catch err
                entry["reason"]=sprint(showerror,err);push!(issues,"$(op.id).$name: $(entry["reason"])")
            end
        end
    end
    isempty(checks) && push!(issues,"no verified physical-kernel applicability manifest")
    excluded=sort!([op.id for op in values(candidate.operators) if op.kind==:ast && !(op.id in active_operators)])
    Dict{String,Any}("status"=>(isempty(issues) ? "within_executable_declared_domains" : "unknown"),"issues"=>issues,"checks"=>checks,
        "unreferenced_operators"=>excluded,
        "scope"=>"executed declared kernel checks on these samples only; explicitly classified model errors, unmodeled physics and device validity remain unknown")
end
