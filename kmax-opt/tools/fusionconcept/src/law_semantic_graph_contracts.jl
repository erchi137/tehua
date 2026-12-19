function _sem_graph_contract_values(args,index::Int,contract_id::String,formula::Symbol)
    1<=index<=length(args) || throw(ArgumentError(
        "semantic closure contract $contract_id for $formula references missing AST argument $index"))
    value=args[index].value
    value isa Real && return Float64[Float64(value)]
    value isa AbstractArray && return Float64.(vec(value))
    throw(ArgumentError("semantic closure contract $contract_id for $formula argument $index is not numeric"))
end

function _sem_graph_contract_failure(contract,node,kind,actual,requirement)
    id=String(contract["id"]); formula=String(contract["formula"])
    details=Dict{String,Any}("closure_id"=>id,"formula"=>formula,
        "operator_formula"=>String(node.op),"check"=>kind,"actual"=>actual,"required"=>requirement)
    throw(SemanticAssemblyError("closure_domain_exit",id,
        "semantic closure $id ($formula) failed runtime applicability check $kind: actual=$actual; required=$requirement",
        details))
end

function _sem_graph_apply_runtime_check!(spec,contract,op::HyperOperator,node::ASTNode,
                                        args::Vector{TypedPhysicalValue})
    kind=String(get(spec,"kind","")); formula=node.op
    id=String(contract["id"])
    if kind=="finite_inputs"
        bad=Int[]
        for (i,arg) in enumerate(args)
            value=arg.value
            finite=value isa Real ? isfinite(value) :
                value isa AbstractArray ? all(isfinite,value) : false
            finite || push!(bad,i)
        end
        isempty(bad) || _sem_graph_contract_failure(contract,node,kind,bad,
            "all typed formula inputs finite")
    elseif kind in ("positive_inputs","nonnegative_inputs")
        predicate=kind=="positive_inputs" ? (x->x>0) : (x->x>=0)
        failed=Dict{String,Any}()
        for raw_index in get(spec,"indices",Int[])
            index=Int(raw_index)
            values=_sem_graph_contract_values(args,index,id,formula)
            all(predicate,values) || (failed[string(index)]=Dict("minimum"=>minimum(values),
                "maximum"=>maximum(values)))
        end
        isempty(failed) || _sem_graph_contract_failure(contract,node,kind,failed,
            kind=="positive_inputs" ? "all listed values > 0" : "all listed values >= 0")
    elseif kind=="efficiency_interval"
        index=Int(spec["index"]); values=_sem_graph_contract_values(args,index,id,formula)
        lo=Float64(spec["lower_exclusive"]); hi=Float64(spec["upper_inclusive"])
        all(v->lo<v<=hi,values) || _sem_graph_contract_failure(contract,node,kind,
            Dict("argument"=>index,"minimum"=>minimum(values),"maximum"=>maximum(values)),
            "all values in ($lo,$hi]")
    elseif kind=="dt_ion_temperature_range"
        length(args) in (4,5,6,7) || throw(ArgumentError(
            "semantic closure $id D-T formula requires four to seven arguments"))
        # The four/five argument form uses the electron temperature as its
        # declared reaction-temperature approximation; otherwise use ion state.
        energy_index,density_index=length(args) in (6,7) ? (length(args)-1,length(args)) : (3,4)
        1<=energy_index<=length(args) && 1<=density_index<=length(args) ||
            throw(ArgumentError("semantic closure contract $id for $formula requires energy/density AST arguments"))
        energy=Float64.(vec(_spatial_convert(args[energy_index].value,
            args[energy_index].type.unit,parse_si_unit("J/m^3"))))
        density=Float64.(vec(_spatial_convert(args[density_index].value,
            args[density_index].type.unit,parse_si_unit("1/m^3"))))
        length(energy)==length(density) || _sem_graph_contract_failure(contract,node,kind,
            Dict("energy_cells"=>length(energy),"density_cells"=>length(density)),
            "matching ion energy/density cell counts")
        all(>(0.0),density) || _sem_graph_contract_failure(contract,node,kind,
            Dict("minimum_ion_density_m3"=>minimum(density)),"ion density > 0")
        temperature_keV=energy ./ (1.5 .* density .* (1e3 * SI_ELEMENTARY_CHARGE_C))
        # Older saved strict candidates used the key upper_inclusive even
        # though the shared Bosch-Hale kernel always excluded 100 keV.
        lo=Float64(spec["lower_inclusive"])
        hi=Float64(get(spec,"upper_exclusive",get(spec,"upper_inclusive",100.0)))
        all(v->isfinite(v) && lo<=v<hi,temperature_keV) ||
            _sem_graph_contract_failure(contract,node,kind,
                Dict("minimum_ion_temperature_keV"=>minimum(temperature_keV),
                     "maximum_ion_temperature_keV"=>maximum(temperature_keV)),
                "$lo <= reaction temperature < $hi keV")
    elseif kind=="dt_energy_partition"
        alpha=Float64(get(op.metadata,"alpha_deposition_fraction",NaN))
        neutron=Float64(get(op.metadata,"neutron_deposition_fraction",NaN))
        inventory=Float64(get(op.metadata,"alpha_inventory_fraction",0.0))
        valid=all(isfinite,(alpha,neutron,inventory)) &&
            0<=alpha<=1 && 0<=neutron<=1 && 0<=inventory<=1 && alpha+inventory<=1
        if formula==:fusion_dt_wall_power
            capture=Float64(get(op.metadata,"wall_capture_fraction",NaN))
            valid &= isfinite(capture) && 0<=capture<=1
        end
        valid || _sem_graph_contract_failure(contract,node,kind,
            Dict("alpha_deposition_fraction"=>alpha,"alpha_inventory_fraction"=>inventory,
                 "neutron_deposition_fraction"=>neutron,
                 "wall_capture_fraction"=>get(op.metadata,"wall_capture_fraction",nothing)),
            "finite channel fractions in [0,1], alpha deposition + inventory <= 1, and wall capture in [0,1] where used")
    elseif kind=="pi_controller_parameters"
        controller=_law_pi_controller(op.metadata)
        values=(controller.setpoint,controller.kp,controller.ki,controller.bias,
            controller.lower,controller.upper,controller.actuator_tau_s,
            controller.actuator_slew_per_s)
        valid=all(isfinite,values) && controller.setpoint>0 &&
            controller.lower<controller.upper && controller.actuator_tau_s>0 &&
            controller.actuator_slew_per_s>0
        valid || _sem_graph_contract_failure(contract,node,kind,
            Dict("setpoint_K"=>controller.setpoint,"kp_V_K"=>controller.kp,
                 "ki_V_K_s"=>controller.ki,"lower_V"=>controller.lower,
                 "upper_V"=>controller.upper,"actuator_tau_s"=>controller.actuator_tau_s,
                 "actuator_slew_V_s"=>controller.actuator_slew_per_s),
            "finite PI parameters, positive setpoint/time/slew, and ordered voltage bounds")
    elseif kind=="actuator_state_within_controller_bounds"
        controller=_law_pi_controller(op.metadata)
        command=_sem_graph_contract_values(args,1,id,formula)
        state=_sem_graph_contract_values(args,2,id,formula)
        all(v->controller.lower<=v<=controller.upper,command) &&
            all(v->controller.lower<=v<=controller.upper,state) ||
            _sem_graph_contract_failure(contract,node,kind,
                Dict("command_min_V"=>minimum(command),"command_max_V"=>maximum(command),
                     "actuator_min_V"=>minimum(state),"actuator_max_V"=>maximum(state)),
                "command and actuator state within [$(controller.lower),$(controller.upper)] V")
    elseif kind=="formula_kernel_domain"
        return nothing # The named kernel below enforces this check before returning a value.
    else
        throw(ArgumentError("semantic closure contract $id has unsupported runtime check '$kind'"))
    end
    nothing
end

function _sem_graph_validate_contract_coverage!(candidate::Candidate,contracts)
    active=Dict{String,Vector{String}}()
    for operator in values(candidate.operators)
        operator.kind in (:ast,:equation) || continue
        for node in values(operator.ast)
            node.op in _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS || continue
            push!(get!(active,String(node.op),String[]),operator.id)
        end
    end
    for ids in values(active); sort!(unique!(ids)); end
    declared=Dict{String,String}()
    for contract in contracts
        formula=String(get(contract,"formula",""))
        haskey(declared,formula) && throw(ArgumentError(
            "semantic graph must declare exactly one closure contract per active formula; duplicate formula $formula"))
        declared[formula]=String(get(contract,"id",""))
    end
    missing=sort!(collect(setdiff(Set(keys(active)),Set(keys(declared)))))
    extra=sort!(collect(setdiff(Set(keys(declared)),Set(keys(active)))))
    if !isempty(missing) || !isempty(extra)
        details=Dict{String,Any}("missing_active_formula_contracts"=>missing,
            "contracts_without_active_formula"=>extra,
            "active_formula_consumers"=>Dict(k=>v for (k,v) in active))
        throw(SemanticAssemblyError("missing_closure_contract","semantic_graph",
            "semantic graph closure contract coverage is incomplete: missing=$(missing), inactive=$(extra)",details))
    end
    Dict{String,Any}("status"=>"complete_for_current_candidate",
        "active_physical_closure_formula_count"=>length(active),
        "active_formulas"=>Dict(k=>v for (k,v) in active),
        "contract_id_by_formula"=>declared,
        "spatial_gradient_classification"=>"numerical discretization operator, not a physical closure")
end

function attached_closure_contracts(candidate::Candidate)
    contracts=Dict{String,Any}[]
    active=Dict{String,Vector{String}}()
    per_operator=Dict{String,Dict{String,String}}()
    for op in values(candidate.operators)
        formulas=Set(node.op for node in values(op.ast) if node.op in _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS)
        isempty(formulas) && continue
        get(op.metadata,"semantic_graph_contract_enforcement","")=="typed_kernel_domains_v1" ||
            throw(ArgumentError("retained operator $(op.id) does not already enforce typed kernel contracts"))
        attached=get(op.metadata,"semantic_closure_contracts",Any[])
        attached isa AbstractVector || throw(ArgumentError("malformed attached closure contracts on $(op.id)"))
        selected=Dict{String,String}()
        for formula in formulas
            tag=String(formula)
            matching=[row for row in attached if row isa AbstractDict && get(row,"formula","")==tag]
            length(matching)==1 || throw(SemanticAssemblyError("missing_closure_contract",op.id,
                "an inherited active formula needs exactly one attached contract for $tag",Dict{String,Any}()))
            contract=only(matching)
            id=String(get(contract,"id",""))
            !isempty(id) && get(contract,"runtime_checks",nothing)==_sem_graph_runtime_check_specs(formula) &&
                all(k->get(contract,k,nothing) isa AbstractVector,
                    ("known_preconditions","state_dependent_conditions","unknown_conditions")) ||
                throw(ArgumentError("inherited closure $tag on $(op.id) lacks executable contract evidence"))
            push!(contracts,copy(contract))
            push!(get!(active,tag,String[]),op.id)
            selected[tag]=id
        end
        per_operator[op.id]=selected
    end
    for ids in values(active); sort!(ids); end
    contracts,Dict{String,Any}("status"=>"complete_for_current_candidate",
        "active_physical_closure_formula_count"=>length(active),"active_formulas"=>active,
        "contract_ids_by_operator"=>per_operator,"basis"=>"unchanged attached typed runtime contracts")
end

function _sem_graph_attach_contracts!(candidate::Candidate,contracts;
                                      enforcement::String="legacy_descriptive")
    contracts isa AbstractVector || throw(ArgumentError("semantic_graph.closure_contracts must be an array of tables"))
    records=Dict{String,Any}[]
    seen=Set{String}()
    seen_formulas=Set{Symbol}()
    function port_contract(type::TypeSpec)
        shape=type.physical.shape
        Dict{String,Any}("unit"=>type.unit,"shape"=>String(type.shape),
            "space"=>shape.space,"location"=>String(shape.location),
            "component_extents"=>collect(shape.component_extents),
            "spatial_extents"=>collect(shape.spatial_extents))
    end
    for contract in contracts
        id=String(get(contract,"id","")); formula=Symbol(String(get(contract,"formula","")))
        isempty(id) && throw(ArgumentError("semantic multidimensional closure contract needs an id"))
        id in seen && throw(ArgumentError("duplicate semantic multidimensional closure contract $id"))
        enforcement=="typed_kernel_domains_v1" && !(formula in _SEM_GRAPH_PHYSICAL_CLOSURE_FORMULAS) &&
            throw(ArgumentError("semantic contract $id selects non-closure formula $formula in strict contract mode"))
        enforcement=="typed_kernel_domains_v1" && formula in seen_formulas &&
            throw(ArgumentError("semantic graph declares more than one contract for formula $formula"))
        push!(seen,id)
        push!(seen_formulas,formula)
        targets=operators_using_primitive(candidate,formula)
        isempty(targets) && throw(ArgumentError("semantic contract $id selects no active typed operator formula $formula"))
        known_raw=get(contract,"known_preconditions",nothing)
        state_raw=get(contract,"state_dependent_conditions",nothing)
        unknown_raw=get(contract,"unknown_conditions",nothing)
        known_raw isa AbstractVector && state_raw isa AbstractVector && unknown_raw isa AbstractVector ||
            throw(ArgumentError("semantic contract $id must explicitly list known_preconditions, state_dependent_conditions, and unknown_conditions"))
        known=String.(known_raw); state_conditions=String.(state_raw); unknown=String.(unknown_raw)
        record=Dict{String,Any}("id"=>id,"formula"=>String(formula),
            "selected_operators"=>sort!([op.id for op in targets]),
            "status"=>(enforcement=="typed_kernel_domains_v1" ? "selected_attached_and_runtime_guarded" : "selected_and_attached"),
            "known_preconditions"=>known,"state_dependent_conditions"=>state_conditions,
            "unknown_conditions"=>unknown,"fidelity"=>String(get(contract,"fidelity","")),
            "uncertainty"=>String(get(contract,"uncertainty","unknown")),
            "source"=>String(get(contract,"source","current in-repository mathematical kernel")))
        # Preserve the distinction already declared by the model when a
        # semantic graph is compiled to native operators.  Unclassified and
        # genuinely required conditions remain unknown; model errors remain
        # unknown uncertainty rather than becoming a new precondition.
        errors=get(contract,"unquantified_model_errors",String[])
        required=get(contract,"required_unknown_conditions",String[])
        errors isa AbstractVector && required isa AbstractVector &&
            all(x->x isa AbstractString && !isempty(strip(x)),errors) &&
            all(x->x isa AbstractString && !isempty(strip(x)),required) ||
            throw(ArgumentError("semantic contract $id has malformed unknown-condition classifications"))
        errors=String.(errors);required=String.(required)
        length(unique(errors))==length(errors) && all(x->x in unknown,errors) &&
            all(x->!(x in errors),required) ||
            throw(ArgumentError("semantic contract $id has inconsistent unknown-condition classifications"))
        if !isempty(errors)
            basis=get(contract,"unquantified_model_errors_basis",nothing)
            basis isa AbstractString && !isempty(strip(basis)) ||
                throw(ArgumentError("semantic contract $id needs a model-error classification basis"))
            record["unquantified_model_errors"]=errors
            record["unquantified_model_errors_basis"]=String(basis)
        end
        isempty(required) || (record["required_unknown_conditions"]=required)
        record["known_preconditions_status"]=enforcement=="typed_kernel_domains_v1" ?
            "typed_ports_shapes_connections_checked" : "unknown"
        record["state_dependent_conditions_status"]=enforcement=="typed_kernel_domains_v1" ?
            "typed_runtime_checks_and_kernel_domain_only" : "not_runtime_enforced"
        # Free-text assumptions are documentation, not executable clauses.
        # Only the enumerated typed checks and the called kernel's own domain
        # checks are enforced; other assumptions remain explicitly unresolved.
        record["declared_condition_text_status"]="descriptive_assumptions_unknown"
        record["unknown_conditions_status"]=isempty(unknown) ? "none_declared" : "unknown_not_assumed_satisfied"
        record["runtime_checks"]=enforcement=="typed_kernel_domains_v1" ?
            _sem_graph_runtime_check_specs(formula) : Dict{String,Any}[]
        if haskey(contract,"reaction_event_timing_policy")
            formula==:fusion_dt_rate ||
                throw(ArgumentError("semantic closure $id declares reaction timing for a non-D-T formula"))
            record["reaction_event_timing_policy"]=String(contract["reaction_event_timing_policy"])
        end
        record["typed_ports"]=Dict{String,Any}(op.id=>Dict{String,Any}(
            "inputs"=>Dict{String,Any}(name=>port_contract(type) for (name,type) in op.inputs),
            "outputs"=>Dict{String,Any}(name=>port_contract(port.type) for (name,port) in op.outputs)) for op in targets)
        record["active_connections"]=Dict{String,Any}(op.id=>sort!(["$(edge.source.operator).$(edge.source.port) -> $(edge.target.operator).$(edge.target.port)"
            for edge in candidate.connections if edge.source.operator==op.id || edge.target.operator==op.id]) for op in targets)
        for op in targets
            metadata=copy(op.metadata)
            # Recompiling a semantic descendant refreshes its selected
            # contract and actual connections instead of appending a second,
            # stale copy of the same contract.
            attached=Any[c for c in get(metadata,"semantic_closure_contracts",Any[])
                         if !(c isa AbstractDict && String(get(c,"id",""))==id)]
            push!(attached,record)
            metadata["semantic_closure_contracts"]=attached
            candidate.operators[op.id]=copy_graph_operator(op;metadata)
        end
        push!(records,record)
    end
    records
end
