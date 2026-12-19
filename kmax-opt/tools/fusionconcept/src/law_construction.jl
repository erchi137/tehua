

"""Rebuild candidate geometry, EM algebraic seeds and state/residual indices.

This is the shared construction boundary used by the production runner after
typed graph edits. It owns no solver and does not assign candidate scores.
"""
function set_construction_state_port!(candidate::Candidate, id::String,
                                            value_port::String, value)
    op=candidate.operators[id]
    outputs=copy(op.outputs)
    port=outputs[value_port]
    outputs[value_port]=PortSpec(port.type,value isa Number ? Float64(value) : Float64.(value))
    candidate.operators[id]=HyperOperator(op.id,op.layer,op.kind,op.inputs,outputs,
        op.ast,op.root,copy(op.metadata))
    id
end

function _law_inferred_flux_closure(candidate::Candidate,plan::LawExecutionPlan,
                                    equation_id::String,target_ref::PortRef,source_ref::PortRef)
    source=candidate.operators[source_ref.operator]
    source.kind==:ast && haskey(source.ast,source.root) &&
        source.ast[source.root].op==:em_flux_linkage || return false
    block=plan.state_blocks_by_id[target_ref.operator]
    block.role==:differential || return false
    length(source.outputs)==1 || throw(ArgumentError(
        "flux closure $equation_id has an ambiguous multi-output source $(source.id)"))
    state=candidate.operators[target_ref.operator]
    for (key,conflicting) in (("construction_value_role","independent"),
                              ("consistent_initialization_value_policy","fixed"))
        get(state.metadata,key,"")==conflicting && throw(ArgumentError(
            "flux closure $equation_id cannot derive $(state.id): explicit $key=$conflicting"))
    end
    for key in ("initial_value_hard_constraint", "independent_initial_value", "independent_evolution")
        get(state.metadata,key,false) in (false,nothing,"", "false") ||
            throw(ArgumentError("flux closure $equation_id cannot derive $(state.id): explicit $key conflicts with derived initialization"))
    end
    deps=operator_state_sources(candidate,plan,source_ref.operator)
    any(dep->dep[1]==target_ref.operator,deps) && throw(ArgumentError(
        "flux closure $equation_id has cyclic dependency on $(state.id)"))
    for (id,port) in deps
        b=plan.state_blocks_by_id[id]
        b.role==:differential && port=="value" || throw(ArgumentError(
            "flux closure $equation_id has unsupported source dependency $id.$port"))
    end
    # A separate direct equation for this state's rate is an independent
    # evolution declaration. A rate consumed as one term of a coupled circuit
    # equation alone is not such a declaration.
    for other_id in plan.equation_ids
        other_id==equation_id && continue
        other=candidate.operators[other_id]
        root=other.ast[other.root]
        root.op==:subtract || continue
        for arg in root.args
            startswith(arg,"\$") || continue
            ref=plan.incoming[(other_id,arg[2:end])]
            ref.operator==state.id && ref.port=="rate" && throw(ArgumentError(
                "flux closure $equation_id conflicts with independent rate equation $other_id for $(state.id)"))
            ref.operator==state.id && ref.port=="value" && throw(ArgumentError(
                "flux closure $equation_id conflicts with direct independent value relation $other_id for $(state.id)"))
        end
    end
    true
end

function _law_construction_initial_value_bindings(candidate::Candidate,plan::LawExecutionPlan)
    bindings=NamedTuple[]
    for equation_id in plan.equation_ids
        equation=candidate.operators[equation_id]
        root=equation.ast[equation.root]
        implicit_policy=get(equation.metadata,"consistent_initialization_constraint","")=="implicit_dae_fixed_state"
        implicit_policy && !(root.op==:subtract && length(root.args)==2 && !iszero(root.factor)) &&
            throw(ArgumentError("implicit DAE fixed-state policy requires a direct nonzero equality"))
        root.op==:subtract && length(root.args)==2 && !iszero(root.factor) || continue
        argument_ports=map(root.args) do arg
            startswith(arg,"\$") ? arg[2:end] : nothing
        end
        implicit_policy && any(isnothing,argument_ports) && throw(ArgumentError("implicit DAE policy requires explicit connected ports"))
        any(isnothing,argument_ports) && continue
        targets=NamedTuple[];implicit_targets=0
        for target_side in 1:2
            target_port=String(argument_ports[target_side])
            target_ref=plan.incoming[(equation_id,target_port)]
            target_state=candidate.operators[target_ref.operator]
            target_state.kind==:state && target_ref.port=="value" || continue
            block=plan.state_blocks_by_id[target_ref.operator]
            marked_constraint=get(equation.metadata,"consistent_initialization_constraint","")=="differentiate"
            marked_state=get(target_state.metadata,"construction_value_role","")=="derived"
            source_side=3-target_side
            source_port=String(argument_ports[source_side])
            source_ref=plan.incoming[(equation_id,source_port)]
            source_operator=candidate.operators[source_ref.operator]
            source_operator.kind==:ast || continue
            haskey(source_operator.outputs,source_ref.port) || continue
            _compatible(target_state.outputs["value"].type,
                        source_operator.outputs[source_ref.port].type) || continue
            # An explicitly declared fixed initial state can participate in an
            # implicit DAE relation whose source depends on rates or algebraic
            # variables. Keep the physical residual in the coupled initializer;
            # it is neither a derived seed nor a differentiated constraint.
            if implicit_policy
                block.role==:differential || throw(ArgumentError("implicit DAE initial-state policy requires a differential target"))
                get(target_state.metadata,"construction_value_role","")=="derived" && throw(ArgumentError("implicit DAE fixed state conflicts with derived initialization"))
                deps=operator_state_sources(candidate,plan,source_ref.operator)
                isempty(deps) && throw(ArgumentError("implicit DAE relation requires actual state dependencies"))
                any(d->d[1]==target_ref.operator,deps) && throw(ArgumentError("implicit DAE relation source depends on its fixed target"))
                any(d->d[2]=="rate" || plan.state_blocks_by_id[d[1]].role==:algebraic,deps) ||
                    throw(ArgumentError("implicit DAE fixed-state policy requires a rate or algebraic dependency"))
                implicit_targets+=1
                continue
            end
            inferred=_law_inferred_flux_closure(candidate,plan,equation_id,target_ref,source_ref)
            (block.role==:algebraic || marked_constraint || marked_state || inferred) || continue
            push!(targets,(equation_id=equation_id,target=target_ref,source=source_ref,
                target_side=target_side,block=block))
        end
        implicit_policy && implicit_targets!=1 && throw(ArgumentError("implicit DAE policy requires exactly one matched fixed state"))
        length(targets)>1 && throw(ArgumentError(
            "$(equation_id) has multiple explicitly constrained state values in a direct typed equality"))
        isempty(targets) || push!(bindings,only(targets))
    end
    target_ids=String[binding.target.operator for binding in bindings]
    length(unique(target_ids))==length(target_ids) || throw(ArgumentError(
        "a state initial value is constrained by multiple direct equality relations"))
    bindings
end

"""Defer cyclic algebraic seed relations to the coupled DAE initializer.

The equations remain in the original residual. Differential value cycles are
not silently deferred because their fixed initial values need an explicit policy.
"""
function _law_partition_initial_value_bindings(candidate::Candidate,plan::LawExecutionPlan,bindings)
    ids=Set(b.target.operator for b in bindings)
    graph=Dict(b.target.operator=>Set(d[1] for d in operator_state_sources(candidate,plan,b.source.operator) if d[1] in ids) for b in bindings)
    function reaches(start,current,seen)
        for next in graph[current]
            next==start && return true
            next in seen && continue
            push!(seen,next)
            reaches(start,next,seen) && return true
        end
        false
    end
    cyclic=Set(id for id in ids if reaches(id,id,Set([id])))
    for binding in bindings
        binding.target.operator in cyclic && binding.block.role!=:algebraic &&
            throw(ArgumentError("cyclic differential initial-value binding requires an explicit initialization policy"))
    end
    kept=[b for b in bindings if !(b.target.operator in cyclic)]
    deferred=[b for b in bindings if b.target.operator in cyclic]
    kept,deferred
end

function _law_rebuild_constrained_initial_values!(candidate::Candidate,plan::LawExecutionPlan;time::Real=0.0)
    plan.candidate===candidate || throw(ArgumentError("execution plan belongs to another Candidate"))
    isfinite(time) || throw(ArgumentError("initial construction time must be finite"))
    before=initial_state(candidate)
    rates=initial_rate(candidate)
    before_evaluation=assemble_residual(candidate,rates,before,time;plan)
    before_storage=_law_em_storage_snapshot(before_evaluation)
    all_bindings=_law_construction_initial_value_bindings(candidate,plan)
    bindings,deferred=_law_partition_initial_value_bindings(candidate,plan,all_bindings)
    relations=Dict{String,Any}()
    for binding in bindings
        state=candidate.operators[binding.target.operator]
        relations[state.id]=Dict{String,Any}(
            "equation_id"=>binding.equation_id,
            "target_port"=>"$(binding.target.operator).$(binding.target.port)",
            "source_port"=>"$(binding.source.operator).$(binding.source.port)",
            "state_role"=>String(binding.block.role),
            "before"=>deepcopy(state.outputs["value"].value))
    end
    for pass in 1:(length(bindings)+1)
        changed=false
        for binding in bindings
            state=candidate.operators[binding.target.operator]
            source_operator=candidate.operators[binding.source.operator]
            current=initial_state(candidate)
            evaluation=assemble_residual(candidate,initial_rate(candidate),current,time;plan)
            trace=get(evaluation.operator_traces,binding.source.operator,nothing)
            trace===nothing && throw(KeyError("$(binding.source.operator) was not evaluated in the construction graph"))
            haskey(trace,source_operator.root) || throw(KeyError(
                "$(binding.source.operator).$(source_operator.root) is absent from the construction trace"))
            source_value=trace[source_operator.root]
            source_type=source_operator.outputs[binding.source.port].type
            target_type=state.outputs["value"].type
            conversion=unit_conversion_factor(source_type.physical.unit,target_type.physical.unit)
            value=source_value isa Number ? conversion*Float64(source_value) : conversion.*Float64.(source_value)
            old=state.outputs["value"].value
            if !isequal(old,value)
                set_construction_state_port!(candidate,state.id,"value",value)
                changed=true
            end
        end
        !changed && break
        pass==length(bindings)+1 && throw(ArgumentError(
            "typed constrained initial-value dependencies did not settle after one dependency pass per relation"))
    end
    after=initial_state(candidate)
    after_evaluation=assemble_residual(candidate,initial_rate(candidate),after,time;plan)
    after_storage=_law_em_storage_snapshot(after_evaluation)
    changes=Dict{String,Any}()
    for block in plan.state_index.blocks
        before_value=before[block.value_range]
        after_value=after[block.value_range]
        isequal(before_value,after_value) && continue
        changes[block.operator_id]=Dict{String,Any}(
            "role"=>String(block.role),"unit"=>block.unit,
            "before"=>(length(before_value)==1 ? only(before_value) : before_value),
            "after"=>(length(after_value)==1 ? only(after_value) : after_value),
            "delta"=>(length(after_value)==1 ? only(after_value.-before_value) : after_value.-before_value))
    end
    storage_change=Dict{String,Any}()
    for key in intersect(Set(keys(before_storage)),Set(keys(after_storage)))
        storage_change[key]=after_storage[key]-before_storage[key]
    end
    for binding in bindings
        state=candidate.operators[binding.target.operator]
        relations[state.id]["after"]=deepcopy(state.outputs["value"].value)
        relations[state.id]["change"]=
            state.outputs["value"].value isa Number ?
                state.outputs["value"].value-relations[state.id]["before"] :
                Float64.(state.outputs["value"].value).-Float64.(relations[state.id]["before"])
    end
    target_ids=sort!(String[binding.target.operator for binding in bindings])
    independent_differential=[block for block in plan.state_index.blocks
        if block.role==:differential && !(block.operator_id in target_ids)]
    preserved=all(block->isequal(before[block.value_range],after[block.value_range]),
                  independent_differential)
    validate_candidate!(candidate)
    relation_equation_ids=sort!(unique!(String[binding.equation_id for binding in bindings]))
    (state_ids=target_ids,relation_equation_ids,record=Dict{String,Any}(
        "initial_value_relations"=>relations,
        "deferred_algebraic_cycle_relations"=>[Dict("equation_id"=>b.equation_id,
            "target"=>b.target.operator,"source"=>b.source.operator,"resolution"=>"coupled_initialization_original_residual") for b in deferred],
        "initial_state_changes_by_id"=>changes,
        "independent_differential_state_values_preserved"=>preserved,
        "preserved_independent_differential_state_ids"=>sort!([b.operator_id for b in independent_differential]),
        "direct_storage_before"=>before_storage,
        "direct_storage_after"=>after_storage,
        "direct_storage_change"=>storage_change),
     initial_state_before=before,initial_state_after=after,
     initial_evaluation_before=before_evaluation,initial_evaluation_after=after_evaluation)
end

function initialize_algebraic_em_states!(candidate::Candidate;
                                         plan::Union{Nothing,LawExecutionPlan}=nothing)
    execution=plan===nothing ? build_execution_plan(candidate) : plan
    rebuilt=_law_rebuild_constrained_initial_values!(candidate,execution)
    rebuilt.state_ids
end

function _law_construction_meshes(candidate::Candidate)
    meshes=Dict{String,SimplexMeshGeometry}()
    for binding in _part05_mesh_bindings(candidate)
        key=repr((binding.coordinates_ref,binding.connectivity_ref,binding.region_ids))
        haskey(meshes,key) && continue
        rebuilt=rebuild_spatial_discretization(binding.mesh.coordinates,binding.cells;
                                                region_ids=binding.region_ids)
        size(rebuilt.cells)==size(binding.cells) || throw(DimensionMismatch(
            "rebuilt physical mesh connectivity changed shape unexpectedly"))
        meshes[key]=rebuilt
    end
    # Include explicitly translated continuity meshes in the construction
    # inventory; the shared binding validates the restricted representation.
    for (id,op) in candidate.operators
        op.kind==:equation && _law_is_current_continuity(op) || continue
        plan=build_execution_plan(candidate)
        cref=plan.incoming[(id,"coordinates")]
        cop=candidate.operators[cref.operator]
        if get(op.metadata,"semantic_construction_role","")=="finite_volume_current_continuity"
            binding=_law_current_continuity_binding(candidate,plan,id)
            key=repr((cref,plan.incoming[(id,"connectivity")],binding.mesh.region_ids))
            meshes[key]=binding.mesh
            continue
        end
        cop.kind==:ast && haskey(cop.ast,cop.root) && cop.ast[cop.root].op==:translate_vertices || continue
        binding=_law_current_continuity_binding(candidate,plan,id)
        key=repr((cref,plan.incoming[(id,"connectivity")],binding.mesh.region_ids))
        meshes[key]=binding.mesh
    end
    collect(values(meshes))
end

function _law_current_continuity_binding(candidate::Candidate,plan::LawExecutionPlan,equation_id::String)
    op=candidate.operators[equation_id]
    node=op.ast[op.root]
    _law_is_current_continuity(op) || throw(ArgumentError("$equation_id is not a finite-volume current-continuity equation"))
    current_ref=plan.incoming[(equation_id,"current")]
    block=get(plan.state_blocks_by_id,current_ref.operator,nothing)
    block===nothing && throw(ArgumentError("current continuity must consume a declared current state"))
    block.role==:differential || throw(ArgumentError("current-continuity input state must be differential"))
    coordinate_ref=plan.incoming[(equation_id,"coordinates")]
    connectivity_ref=plan.incoming[(equation_id,"connectivity")]
    matches=[b for b in _part05_mesh_bindings(candidate) if
        b.coordinates_ref==coordinate_ref && b.connectivity_ref==connectivity_ref]
    mesh=if length(matches)==1
        only(matches).mesh
    elseif isempty(matches) && get(op.metadata,"semantic_construction_role","")=="finite_volume_current_continuity"
        coordinate_op=candidate.operators[coordinate_ref.operator]
        connectivity_op=candidate.operators[connectivity_ref.operator]
        coordinate_op.kind==:input_data && connectivity_op.kind==:input_data || throw(ArgumentError(
            "semantic continuity construction requires fixed declared mesh data"))
        xport=coordinate_op.outputs[coordinate_ref.port];cport=connectivity_op.outputs[connectivity_ref.port]
        x=Matrix{Float64}(_spatial_convert(xport.value,xport.type.physical.unit,parse_si_unit("m")))
        raw=Matrix{Float64}(_spatial_convert(cport.value,cport.type.physical.unit,SI_UNITY))
        all(isinteger,raw) || throw(ArgumentError("continuity connectivity must have integer indices"))
        rebuild_spatial_discretization(x,round.(Int,raw);region_ids=Int.(op.metadata["region_ids"]))
    elseif isempty(matches)
        # A common rigid translation preserves face measures, normals,
        # connectivity, and therefore the discrete continuity matrix. The
        # declared reference geometry is sufficient for this construction;
        # arbitrary dynamic/deforming geometry must not use this fallback.
        position=candidate.operators[coordinate_ref.operator]
        position.kind==:ast && haskey(position.ast,position.root) || throw(ArgumentError(
            "current-continuity equation must resolve to one mesh binding"))
        root=position.ast[position.root]
        root.op==:translate_vertices && root.args==["\$reference_coordinates","\$time","\$translation_velocity"] ||
            throw(ArgumentError("continuity construction only supports declared rigid translation"))
        rref=plan.incoming[(position.id,"reference_coordinates")]
        tref=plan.incoming[(position.id,"time")]
        vref=plan.incoming[(position.id,"translation_velocity")]
        rop=candidate.operators[rref.operator];top=candidate.operators[tref.operator];vop=candidate.operators[vref.operator]
        rop.kind==:input_data && top.kind==:time && vop.kind==:input_data ||
            throw(ArgumentError("rigid translation construction requires fixed reference and velocity inputs"))
        coordinates=rop.outputs[rref.port].value
        connectivity=candidate.operators[connectivity_ref.operator].outputs[connectivity_ref.port].value
        coordinates isa AbstractMatrix && connectivity isa AbstractMatrix ||
            throw(ArgumentError("continuity reference mesh must be explicit"))
        x=Matrix{Float64}(_spatial_convert(coordinates,rop.outputs[rref.port].type.physical.unit,parse_si_unit("m")))
        raw=Matrix{Float64}(_spatial_convert(connectivity,candidate.operators[connectivity_ref.operator].outputs[connectivity_ref.port].type.physical.unit,SI_UNITY))
        all(isinteger,raw) || throw(ArgumentError("continuity connectivity must have integer indices"))
        cells=round.(Int,raw)
        rebuild_spatial_discretization(x,cells;region_ids=Int.(get(op.metadata,"region_ids",ones(Int,size(cells,2)))))
    else
        throw(ArgumentError("current-continuity equation has multiple mesh bindings"))
    end
    kinds,pairs,lookup=spatial_boundary_map(mesh,op.metadata)
    (operator=op,block=block,mesh=mesh,boundary_kinds=kinds,periodic_pairs=pairs,
     boundary_outward_current_A=_em_boundary_currents(mesh,op.metadata,lookup))
end

function _law_current_continuity_matrix(binding)
    mesh=binding.mesh
    nc=length(mesh.cell_measures)
    C=zeros(Float64,nc,3nc)
    phi=zeros(Float64,nc)
    for j in 1:3nc
        basis=zeros(Float64,3,nc)
        basis[j]=1.0
        C[:,j].=em_current_continuity(mesh,basis,phi;
            boundary_kinds=binding.boundary_kinds,periodic_pairs=binding.periodic_pairs,
            gauge_cell=Int(get(binding.operator.metadata,"gauge_cell",1)),
            current_scale=Float64(get(binding.operator.metadata,"current_scale_A",1.0)),
            potential_scale=Float64(get(binding.operator.metadata,"voltage_scale_V",1.0))).raw_cell_divergence_integral_A
    end
    C
end

function _law_em_storage_snapshot(evaluation::Evaluation)
    result=Dict{String,Any}()
    wanted=("magnetic_energy_J","plasma_self_energy_green_all_space_J",
            "coil_plasma_mutual_energy_green_all_space_J")
    for trace in values(evaluation.operator_traces)
        trace isa AbstractDict || continue
        for (trace_key,value) in trace
            key=String(trace_key)
            for target in wanted
                (key==target || endswith(key,"."*target)) && (result[target]=value)
            end
        end
    end
    result
end

"""Construct a new fixed-J input by a deterministic weighted projection onto the
same discrete finite-volume current-continuity operator used by the model."""
function construct_initial_current_continuity_compatible!(candidate::Candidate;
                                                          tolerance::Real=1e-3)
    isfinite(tolerance) && 0 < tolerance <= 1e-3 || throw(ArgumentError(
        "current-continuity construction tolerance must be positive and no greater than 1e-3"))
    validate_candidate!(candidate)
    ids=sort!([id for (id,op) in candidate.operators
        if op.kind==:equation && !isempty(op.root) && haskey(op.ast,op.root) &&
           _law_is_current_continuity(op)])
    isempty(ids) && return (status=:not_applicable,record=Dict{String,Any}(
        "status"=>"not_applicable",
        "reason"=>"candidate graph has no em_current_continuity equation; ordinary shared construction remains applicable",
        "continuity_equation_ids"=>String[]))
    length(ids)==1 || return (status=:unsupported,record=Dict{String,Any}(
        "status"=>"unsupported",
        "reason"=>"current-continuity projection supports one discrete subsystem; candidate has $(length(ids)) coupled continuity equations",
        "continuity_equation_ids"=>ids))
    plan=build_execution_plan(candidate)
    binding=try
        _law_current_continuity_binding(candidate,plan,only(ids))
    catch err
        return (status=:unsupported,record=Dict{String,Any}(
            "status"=>"unsupported",
            "reason"=>"single continuity equation is outside the supported current/mesh binding: $(sprint(showerror,err))",
            "continuity_equation_ids"=>ids))
    end
    state=candidate.operators[binding.block.operator_id]
    if get(binding.operator.metadata,"semantic_construction_role","")=="finite_volume_current_continuity" &&
            get(state.metadata,"initial_role","")!="projected"
        return (status=:unsupported,record=Dict{String,Any}("status"=>"unsupported",
            "reason"=>"semantic current initial value is not explicitly declared projectable",
            "current_state_id"=>binding.block.operator_id,"continuity_equation_ids"=>ids))
    end
    get(state.metadata,"construction_current_hard_constraints",nothing)===nothing ||
        return (status=:unsupported,record=Dict{String,Any}(
            "status"=>"unsupported",
            "reason"=>"declared current hard constraints do not have a supported compatible projection representation",
            "continuity_equation_ids"=>ids,
            "current_state_id"=>binding.block.operator_id))
    index=plan.state_index
    y0=initial_state(candidate)
    rates=initial_rate(candidate)
    j0=reshape(copy(y0[binding.block.value_range]),3,:)
    C=_law_current_continuity_matrix(binding)
    nc=size(j0,2)
    size(C,2)==length(binding.block.value_range) || throw(DimensionMismatch("current continuity operator and J state differ in size"))
    volumes=binding.mesh.cell_measures
    jref=reshape(binding.block.reference_scale,3,nc)
    weights=[volumes[c]/jref[k,c]^2 for c in 1:nc for k in 1:3]
    all(x->isfinite(x)&&x>0,weights) || throw(ArgumentError("current projection weights must be positive and finite"))
    sqrtw=sqrt.(weights)
    A=C*Diagonal(1.0 ./ sqrtw)
    factor=svd(A;full=false)
    σmax=maximum(factor.S;init=0.0)
    rank_tol=max(size(A)...)*eps(Float64)*σmax
    numerical_rank=count(>(rank_tol),factor.S)
    scaleA=Float64(get(binding.operator.metadata,"current_scale_A",1.0))
    before=em_current_continuity(binding.mesh,j0,zeros(nc);
        boundary_kinds=binding.boundary_kinds,periodic_pairs=binding.periodic_pairs,
        boundary_outward_current_A=binding.boundary_outward_current_A,
        gauge_cell=Int(get(binding.operator.metadata,"gauge_cell",1)),current_scale=scaleA,
        potential_scale=Float64(get(binding.operator.metadata,"voltage_scale_V",1.0)))
    b=before.raw_cell_divergence_integral_A
    scaled_correction=zeros(Float64,length(b))
    if numerical_rank>0
        U=factor.U[:,1:numerical_rank]
        V=factor.V[:,1:numerical_rank]
        scaled_correction=V*((U'*b)./factor.S[1:numerical_rank])
    end
    delta=reshape((-scaled_correction./sqrtw),3,nc)
    jnew=j0.+delta
    after_raw=C*vec(jnew)+before.boundary_cell_current_A
    norm(after_raw./scaleA,Inf)<=tolerance || throw(ArgumentError(
        "weighted current projection failed to satisfy the discrete continuity constraint"))
    ynew=copy(y0); ynew[binding.block.value_range].=vec(jnew)
    input_eval=assemble_residual(candidate,rates,y0,0.0;plan)
    get(state.metadata,"consistent_initialization_value_policy","fixed")=="fixed" ||
        throw(ArgumentError("consistent initialization must hold the constructed differential J fixed"))
    set_construction_state_port!(candidate,binding.block.operator_id,"value",jnew)
    rebuilt_detail=_law_rebuild_constrained_initial_values!(candidate,plan)
    rebuilt=rebuilt_detail.state_ids
    yrebuilt=initial_state(candidate)
    output_eval=assemble_residual(candidate,initial_rate(candidate),yrebuilt,0.0;plan)
    magnetic_before=_law_em_storage_snapshot(input_eval)
    magnetic_after=_law_em_storage_snapshot(output_eval)
    storage_change=Dict{String,Any}()
    for key in intersect(Set(keys(magnetic_before)),Set(keys(magnetic_after)))
        storage_change[key]=magnetic_after[key]-magnetic_before[key]
    end
    (status=:constructed,record=Dict{String,Any}(
        "status"=>"constructed",
        "applicability"=>"supported_single_current_continuity_subsystem",
        "construction_rule"=>"single weighted minimum-change projection onto model em_current_continuity divergence rows",
        "scaled_continuity_tolerance"=>Float64(tolerance),
        "weight_definition"=>"W[k,c]=cell_volume[c]/current_state_reference_scale[k,c]^2",
        "current_state_id"=>binding.block.operator_id,
        "continuity_equation_id"=>binding.operator.id,
        "continuity_matrix_rank"=>numerical_rank,
        "continuity_matrix_rows"=>size(C,1),"continuity_matrix_columns"=>size(C,2),
        "continuity_matrix_singular_values"=>factor.S,
        "continuity_matrix_rank_tolerance"=>rank_tol,
        "explicit_independent_current_hard_constraints"=>"none declared on the current state",
        "preserved_other_differential_state_values"=>all(
            b->isequal(y0[b.value_range],yrebuilt[b.value_range]),
            [b for b in index.blocks if b.role==:differential && b.operator_id!=binding.block.operator_id]),
        "preserved_independent_differential_state_values"=>all(
            b->isequal(y0[b.value_range],yrebuilt[b.value_range]),
            [b for b in index.blocks if b.role==:differential &&
                b.operator_id!=binding.block.operator_id && !(b.operator_id in rebuilt)]),
        "original_J_A_m2"=>[collect(view(j0,k,:)) for k in axes(j0,1)],
        "constructed_J_A_m2"=>[collect(view(jnew,k,:)) for k in axes(jnew,1)],
        "delta_J_A_m2"=>[collect(view(delta,k,:)) for k in axes(delta,1)],
        "weighted_scaled_delta_J_L2"=>sqrt(sum(weights.*vec(delta).^2)),
        "max_scaled_continuity_before"=>norm(before.scaled_residual[setdiff(1:nc,[before.gauge_cell])],Inf),
        "divergence_integral_before_A"=>before.raw_cell_divergence_integral_A,
        "divergence_integral_after_A"=>after_raw,
        "max_scaled_continuity_after"=>norm(after_raw./scaleA,Inf),
        "reinitialized_algebraic_state_ids"=>[id for id in rebuilt if plan.state_blocks_by_id[id].role==:algebraic],
        "reinitialized_derived_differential_state_ids"=>[id for id in rebuilt if plan.state_blocks_by_id[id].role==:differential],
        "derived_initial_value_construction"=>rebuilt_detail.record,
        "directly_derived_magnetic_storage_before"=>magnetic_before,
        "directly_derived_magnetic_storage_after"=>magnetic_after,
        "directly_derived_magnetic_storage_change"=>storage_change),
     initial_state_before=y0,initial_state_after=yrebuilt,initial_evaluation=output_eval)
end

function _law_construction_dependency_closure(candidate::Candidate)
    # Coupled residual operators can depend globally through fields and shared
    # source/state ports, so construction invalidates their downstream closure.
    downstream=Dict{String,Set{String}}()
    for edge in candidate.connections
        push!(get!(downstream,edge.source.operator,Set{String}()),edge.target.operator)
    end
    affected=Set{String}()
    roots=Set(vcat([op.id for op in values(candidate.operators) if op.kind in (:state,:input_data)],
                   [op.id for op in values(candidate.operators) if op.kind==:equation]))
    queue=collect(roots)
    while !isempty(queue)
        id=pop!(queue)
        id in affected && continue
        push!(affected,id)
        append!(queue,get(downstream,id,Set{String}()))
    end
    sort!(collect(affected))
end

function complete_construction!(candidate::Candidate;
        linear_solver::Symbol=:dense_reference,tolerance::Real=1e-3,
        max_initialization_iterations::Integer=20,time::Real=0.0)
    isfinite(time) || throw(ArgumentError("initial construction time must be finite"))
    validate_candidate!(candidate)
    meshes=_law_construction_meshes(candidate)
    plan=build_execution_plan(candidate)
    construction_values=_law_rebuild_constrained_initial_values!(candidate,plan;time)
    em_states=construction_values.state_ids
    index=plan.state_index
    y=initial_state(candidate)
    ydot=initial_rate(candidate)
    pre_initialization=assemble_residual(candidate,ydot,y,time;plan)
    consistent=consistent_initialize(candidate,plan;y0=y,ydot0=ydot,
        time,tolerance,max_iterations=max_initialization_iterations,linear_solver,
        fixed_value_constraint_ids=construction_values.relation_equation_ids)
    if consistent.status==:converged
        y=consistent.y;ydot=consistent.rates
        for block in index.blocks
            set_construction_state_port!(candidate,block.operator_id,"value",
                _state_value_shape(block,y[block.value_range]))
            block.rate_range===nothing || set_construction_state_port!(candidate,
                block.operator_id,"rate",_state_value_shape(block,ydot[block.rate_range]))
        end
    else
        y=consistent.y;ydot=consistent.rates
    end
    residual=consistent.evaluation
    # Judge the initialized equations against the same physical scales used
    # while solving for consistent rates. Recomputing fallback scales from the
    # post-initialization residual would make any nonzero residual scale itself
    # to O(1), rejecting otherwise converged dynamic initial conditions.
    row_scales=residual_row_scales(candidate,pre_initialization;plan)
    original_scaled_residual=norm(residual.residual./row_scales,Inf)
    tangent_scaled_residual=consistent.status==:converged ? norm(
        _law_initialization_residual(candidate,plan,residual,y,ydot,row_scales,
            consistent.differentiated_constraint_ids,consistent.constraint_rate_scales,
            time,_law_bounds(index)[3]),Inf) : Inf
    final_status=consistent.status
    final_failure=consistent.failure
    if final_status==:converged && original_scaled_residual>tolerance
        final_status=:original_equation_residual_failed
        final_failure="original physical equation residual exceeds the initialization tolerance"
    elseif final_status==:converged && tangent_scaled_residual>tolerance
        final_status=:tangent_constraint_failed
        final_failure="initial tangent constraint residual exceeds the initialization tolerance"
    end
    em_differential=[id for id in em_states if haskey(plan.state_blocks_by_id,id) &&
        plan.state_blocks_by_id[id].role==:differential]
    summary=Dict{String,Any}(
        "initial_time_s"=>Float64(time),
        "status"=>(final_status==:converged ? "constructed" : String(final_status)),
        "geometry_cache_count"=>length(meshes),
        "physical_region_counts"=>[length(unique(mesh.region_ids)) for mesh in meshes],
        "cell_counts"=>[size(mesh.cells,2) for mesh in meshes],
        "face_counts"=>[length(mesh.face_owner) for mesh in meshes],
        "material_interface_counts"=>[length(mesh.material_interface_faces) for mesh in meshes],
        "reinitialized_constrained_initial_value_states"=>em_states,
        "reinitialized_geometry_derived_differential_states"=>em_differential,
        "constrained_initial_value_construction"=>construction_values.record,
        "fixed_initial_constraint_check"=>Dict{String,Any}(
            "checked_after_dependency_rebuild"=>true,
            "status"=>(isempty(consistent.inconsistent_initial_rows) ? "passed" : "failed"),
            "rows"=>consistent.inconsistent_initial_rows,
            "scaled_residuals"=>consistent.inconsistent_initial_scaled_residuals,
            "checked_equation_ids"=>sort!(unique!(vcat(
                construction_values.relation_equation_ids,
                consistent.differentiated_constraint_ids,
                [id for id in plan.equation_ids if _law_is_current_continuity(candidate.operators[id])]))),
            "tolerance"=>Float64(tolerance)),
        "original_physical_equation_scaled_residual_norm"=>original_scaled_residual,
        "initial_tangent_scaled_residual_norm"=>tangent_scaled_residual,
        "initial_tangent_constraint_ids"=>vcat(consistent.differentiated_constraint_ids,
            [id for id in plan.equation_ids if _law_is_current_continuity(candidate.operators[id])]),
        "pre_initialization_scaled_residual_norm"=>norm(
            pre_initialization.residual ./ residual_row_scales(candidate,pre_initialization;plan),Inf),
        "effective_initialization_scales"=>merge(_law_scale_snapshot(candidate,plan,pre_initialization,row_scales),
            Dict{String,Any}("constraint_rate_scales"=>consistent.constraint_rate_scales)),
        "consistent_initialization"=>Dict{String,Any}(
            "method"=>String(linear_solver),"status"=>String(consistent.status),
            "iterations"=>consistent.iterations,"scaled_residual_norm"=>consistent.residual_norm,
            "failure"=>something(final_failure,""),
            "differentiated_constraint_ids"=>consistent.differentiated_constraint_ids,
            "inconsistent_initial_rows"=>getproperty(consistent,:inconsistent_initial_rows),
            "inconsistent_initial_residuals"=>getproperty(consistent,:inconsistent_initial_residuals),
            "inconsistent_initial_scaled_residuals"=>getproperty(consistent,:inconsistent_initial_scaled_residuals),
            "constraint_rate_scales"=>consistent.constraint_rate_scales,
            "projected_differential_state_ids"=>consistent.projected_differential_state_ids,
            "projected_state_value_change_scaled_l2"=>consistent.projected_state_value_change_scaled_l2,
            "differential_state_values_held_fixed"=>consistent.fixed_differential_state_ids,
            "algebraic_state_values_solved"=>consistent.solved_algebraic_state_ids,
            "preserved_input_data_operator_ids"=>sort!([id for (id,op) in candidate.operators if op.kind==:input_data])),
        "state_count"=>index.unknown_count,
        "differential_state_count"=>index.differential_count,
        "algebraic_state_count"=>index.unknown_count-index.differential_count,
        "equation_count"=>length(residual.residual_by_equation),
        "residual_count"=>length(residual.residual),
        "affected_dependencies"=>_law_construction_dependency_closure(candidate),
        "initialization_execution_plan_stats"=>deepcopy(plan.stats))
    (state_index=index,initial_state=y,initial_rate=ydot,
     initial_evaluation=residual,summary=summary,execution_plan=plan,
     pre_initialization_evaluation=pre_initialization,
     initialization_trace=consistent.trace)
end
