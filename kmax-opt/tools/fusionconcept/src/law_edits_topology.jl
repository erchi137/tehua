"""Composable, typed physical-graph edits used by the Batch 1 generator."""

function unique_operator_id(used, base::String)
    names = Set(String.(collect(used)))
    name = base
    suffix = 1
    while name in names
        suffix += 1
        name = "$(base)_$(suffix)"
    end
    name
end

function _topology_input_signs(op::HyperOperator, root::String)
    signs = Dict{String,Vector{Int}}()
    function visit(id::String, sign::Int, path::Set{String})
        id in path && throw(ArgumentError("cyclic AST while matching physical source dependencies"))
        node = op.ast[id]
        next_sign = node.op == :negate || (node.op == :scale && node.factor < 0) ? -sign : sign
        for arg in node.args
            if startswith(arg, "\$")
                push!(get!(signs,arg[2:end],Int[]),next_sign)
            else
                visit(arg,next_sign,union(path,Set((id,))))
            end
        end
    end
    visit(root,1,Set{String}())
    signs
end

function _topology_reachable_ast(op::HyperOperator, root::String=op.root)
    seen=Set{String}(); order=String[]
    function visit(id)
        id in seen && return
        haskey(op.ast,id) || throw(ArgumentError("$(op.id) references missing AST node '$id'"))
        push!(seen,id); push!(order,id)
        for arg in op.ast[id].args
            startswith(arg,"\$") || visit(arg)
        end
    end
    isempty(root) || visit(root)
    order
end

function _topology_source_sums(candidate::Candidate, equation::HyperOperator)
    equation.kind == :equation || return NamedTuple[]
    balances=[node for node in values(equation.ast) if node.op==:spatial_balance && length(node.args)>=8]
    length(balances)==1 || return NamedTuple[]
    source_root=only(balances).args[8]
    startswith(source_root,"\$") && return NamedTuple[]
    source_ports=Set(keys(_topology_input_signs(equation,source_root)))
    sums=NamedTuple[]
    for edge in candidate.connections
        edge.target.operator==equation.id && edge.target.port in source_ports || continue
        source=candidate.operators[edge.source.operator]
        source.kind==:ast && any(id->source.ast[id].op==:add,_topology_reachable_ast(source)) || continue
        haskey(source.outputs,edge.source.port) || continue
        t=source.outputs[edge.source.port].type
        unit_compatible(t.physical.unit,parse_si_unit("W/m^3")) || continue
        t.physical.shape.location==:cells || continue
        push!(sums,(operator=source,port=edge.source.port,
                    equation_port=edge.target.port,type=t))
    end
    sort!(sums;by=x->(x.operator.id,x.port,x.equation_port))
end

"""Find conservative fusion-source insertions using typed source sums and exchange signs."""
function part05_topology_g1_matches(candidate::Candidate)
    matches=NamedTuple[]
    exchanges=[op for op in values(candidate.operators) if op.kind==:ast &&
        any(id->op.ast[id].op==:matter_electron_ion_exchange,_topology_reachable_ast(op))]
    deposits=[(op,port) for op in values(candidate.operators) if op.layer=="G1" && op.kind==:ast &&
        any(id->op.ast[id].op==:fusion_dt_deposition,_topology_reachable_ast(op))
        for (port,spec) in op.outputs if unit_compatible(spec.type.physical.unit,parse_si_unit("W/m^3")) &&
            spec.type.physical.shape.location==:cells]
    for exchange in exchanges, (exchange_port,exchange_output) in exchange.outputs
        unit_compatible(exchange_output.type.physical.unit,parse_si_unit("W/m^3")) || continue
        positive=HyperOperator[]; negative=HyperOperator[]
        for edge in candidate.connections
            edge.source.operator==exchange.id && edge.source.port==exchange_port || continue
            equation=candidate.operators[edge.target.operator]
            equation.kind==:equation || continue
            signs=get(_topology_input_signs(equation,equation.root),edge.target.port,Int[])
            any(==(1),signs) && push!(positive,equation)
            any(==(-1),signs) && push!(negative,equation)
        end
        positive=collect(values(Dict(op.id=>op for op in positive)))
        negative=collect(values(Dict(op.id=>op for op in negative)))
        sort!(positive;by=op->op.id); sort!(negative;by=op->op.id)
        length(positive)==1 && length(negative)==1 || continue
        electron,ion=only(positive),only(negative)
        electron.id==ion.id && continue
        electron_sums=_topology_source_sums(candidate,electron)
        ion_sums=_topology_source_sums(candidate,ion)
        if isempty(electron_sums) || isempty(ion_sums)
            continue
        end
        for (deposit,deposit_port) in deposits, esum in electron_sums
            dtype=deposit.outputs[deposit_port].type
            incoming=[edge for edge in candidate.connections if edge.source==PortRef(deposit.id,deposit_port) &&
                edge.target.operator==esum.operator.id && haskey(esum.operator.inputs,edge.target.port) &&
                _compatible(dtype,esum.operator.inputs[edge.target.port])]
            length(incoming)==1 || continue
            for isum in ion_sums
                esum.operator.id==isum.operator.id && continue
                _compatible(dtype,isum.operator.outputs[isum.port].type) || continue
                partition_port=unique_operator_id(keys(isum.operator.inputs),"fusion_partition")
                push!(matches,(layer="G1",rule="typed_conservative_fusion_source_partition",
                    action=:partition_fusion_source,deposit_operator=deposit.id,deposit_port=deposit_port,
                    electron_sum_operator=esum.operator.id,electron_sum_port=only(incoming).target.port,
                    electron_equation=electron.id,electron_equation_port=esum.equation_port,
                    ion_sum_operator=isum.operator.id,ion_sum_port=partition_port,
                    ion_equation=ion.id,ion_equation_port=isum.equation_port,
                    exchange_operator=exchange.id,exchange_port=exchange_port,
                    partition_port=partition_port,evidence=(primitive=:fusion_dt_deposition,
                    conserved_channel="electron and ion source shares sum to the deposited fusion power",
                    output_type=dtype)))
            end
        end
    end
    sort!(matches;by=m->(m.deposit_operator,m.deposit_port,m.electron_sum_operator,
                         m.electron_sum_port,m.ion_sum_operator,m.ion_sum_port))
end

function _topology_share_operator(id::String, type::TypeSpec, fraction::Float64, role::String,
                                  links::Dict{String,Any})
    HyperOperator(id,"G1",:ast,Dict("power"=>type),
        Dict("value"=>PortSpec(type,nothing)),
        Dict("share"=>ASTNode(:scale,["\$power"],type.unit,type.shape,fraction)),"share",
        Dict{String,Any}("physical_role"=>"conservative fusion deposition source share",
                         "deposited_fraction"=>fraction,"contribution_links"=>links,
                         "model_assumption"=>"declared fixed prompt-deposition share; no species-specific stopping calculation or experimental calibration",
                         "uncertainty"=>"unknown"))
end

function part05_topology_apply_g1(parent::Candidate, match::NamedTuple; child_id::String,
                                  choice_fraction::Real=0.2)
    fresh=part05_topology_g1_matches(parent)
    any(m->m.deposit_operator==match.deposit_operator && m.deposit_port==match.deposit_port &&
        m.electron_sum_operator==match.electron_sum_operator && m.electron_sum_port==match.electron_sum_port &&
        m.ion_sum_operator==match.ion_sum_operator && m.ion_sum_port==match.ion_sum_port,fresh) ||
        throw(ArgumentError("G1 source partition match is stale"))
    f=Float64(choice_fraction)
    isfinite(f) && 0 < f < 1 || throw(ArgumentError("fusion partition fraction must lie strictly between zero and one"))
    deposit=parent.operators[match.deposit_operator]
    e_sum=parent.operators[match.electron_sum_operator]
    i_sum=parent.operators[match.ion_sum_operator]
    type=deposit.outputs[match.deposit_port].type
    abs((1-f)+f-1)<=eps(Float64) || throw(ArgumentError("fusion partition does not conserve source power"))
    operators=copy(parent.operators)
    e_id=unique_operator_id(keys(operators),"g1_electron_deposition_share")
    i_id=unique_operator_id(vcat(collect(keys(operators)),[e_id]),"g1_ion_deposition_share")
    exchange_edges=filter(edge->edge.source==PortRef(match.exchange_operator,match.exchange_port) &&
        edge.target.operator in (match.electron_equation,match.ion_equation),parent.connections)
    pair_equations=[Dict{String,Any}("equation"=>edge.target.operator,
        "input_port"=>edge.target.port) for edge in exchange_edges]
    length(pair_equations)==2 || throw(ArgumentError(
        "G1 source partition requires the existing electron/ion internal-exchange connections"))
    function connected_energy_store(equation_id)
        equation=parent.operators[equation_id]
        balance=only([node for node in values(equation.ast) if node.op==:spatial_balance])
        startswith(balance.args[1],"\$") || throw(ArgumentError("energy balance does not bind its store port"))
        ref=_part05_ref(parent,equation_id,balance.args[1][2:end])
        parent.operators[ref.operator].kind==:state ||
            throw(ArgumentError("energy balance does not consume a state store"))
        ref.operator
    end
    electron_store=connected_energy_store(match.electron_equation)
    ion_store=connected_energy_store(match.ion_equation)
    electron_store!=ion_store || throw(ArgumentError("partition shares require distinct energy stores"))
    links=Dict{String,Any}(
        "stored_energy"=>[
            Dict("path"=>electron_store,"store_key"=>"electron_thermal_J"),
            Dict("path"=>ion_store,"store_key"=>"ion_thermal_J")],
        "system_boundary_exchange"=>[
            Dict("path"=>"$(match.electron_equation).root.total_open_flux",
                 "side"=>"plasma_thermal_boundary_outward","sign"=>1.0),
            Dict("path"=>"$(match.ion_equation).root.total_open_flux",
                 "side"=>"plasma_thermal_boundary_outward","sign"=>1.0)],
        "internal_exchange"=>[Dict("path"=>"$(match.exchange_operator).root",
            "output_port"=>match.exchange_port,"pair_equations"=>pair_equations)],
        "constraints"=>["fusion source shares sum to the deposited source"])
    operators[e_id]=_topology_share_operator(e_id,type,1-f,"electron",deepcopy(links))
    operators[i_id]=_topology_share_operator(i_id,type,f,"ion",deepcopy(links))
    emeta=copy(e_sum.metadata)
    emeta["semantic_fusion_deposition_input_port"]=match.electron_sum_port
    operators[e_sum.id]=HyperOperator(e_sum.id,e_sum.layer,e_sum.kind,copy(e_sum.inputs),
        copy(e_sum.outputs),copy(e_sum.ast),e_sum.root,emeta)
    e_balance=parent.operators[match.electron_equation]
    e_balance_metadata=copy(e_balance.metadata)
    e_balance_metadata["semantic_fusion_source_port"]=match.electron_equation_port
    operators[e_balance.id]=HyperOperator(e_balance.id,e_balance.layer,e_balance.kind,
        copy(e_balance.inputs),copy(e_balance.outputs),copy(e_balance.ast),e_balance.root,e_balance_metadata)
    new_inputs=copy(i_sum.inputs); new_inputs[match.partition_port]=type
    new_ast=Dict(id=>ASTNode(node.op,copy(node.args),node.unit,node.shape,node.factor,node.exponent,deepcopy(node.data))
                 for (id,node) in i_sum.ast)
    add_id=unique_operator_id(keys(new_ast),"fusion_partition_sum")
    new_ast[add_id]=ASTNode(:add,[i_sum.root,"\$"*match.partition_port],type.unit,type.shape,1.0)
    imeta=copy(i_sum.metadata)
    imeta["contribution_links"]=deepcopy(links)
    operators[i_sum.id]=HyperOperator(i_sum.id,i_sum.layer,i_sum.kind,new_inputs,
        copy(i_sum.outputs),new_ast,add_id,imeta)
    connections=Connection[]
    for edge in parent.connections
        edge==Connection(PortRef(deposit.id,match.deposit_port),
                         PortRef(e_sum.id,match.electron_sum_port)) && continue
        push!(connections,edge)
    end
    append!(connections,[
        Connection(PortRef(deposit.id,match.deposit_port),PortRef(e_id,"power")),
        Connection(PortRef(deposit.id,match.deposit_port),PortRef(i_id,"power")),
        Connection(PortRef(e_id,"value"),PortRef(e_sum.id,match.electron_sum_port)),
        Connection(PortRef(i_id,"value"),PortRef(i_sum.id,match.partition_port))])
    description="G1 route deposited fusion power through conservative electron/ion shares ($(1-f), $f)"
    child=Candidate(child_id,"$(parent.name) / $description",parent.format_version,
        operators,connections,parent.id,description)
    validate_candidate!(child)
    child
end

function _topology_field_source_matches(candidate::Candidate)
    wires=Dict{PortRef,Vector{PortRef}}()
    geometry=nothing
    radius=nothing
    for op in values(candidate.operators), node_id in _topology_reachable_ast(op)
        node=op.ast[node_id]
        node.op in (:em_field_biot_savart,:em_electric_field,:em_flux_linkage) || continue
        length(node.args)>=3 && startswith(node.args[3],"\$") || continue
        wire_port=node.args[3][2:end]
        edge=_part05_ref(candidate,op.id,wire_port)
        push!(get!(wires,edge,PortRef[]),PortRef(op.id,wire_port))
        if geometry===nothing && length(node.args)>=2 && startswith(node.args[1],"\$") &&
           startswith(node.args[2],"\$")
            geometry=(_part05_ref(candidate,op.id,node.args[1][2:end]),
                      _part05_ref(candidate,op.id,node.args[2][2:end]))
        end
        if radius===nothing && node.op==:em_field_biot_savart && length(node.args)>=6 &&
           startswith(node.args[6],"\$")
            radius=_part05_ref(candidate,op.id,node.args[6][2:end])
        end
    end
    [(wire=wire,targets=sort!(unique(targets);by=x->(x.operator,x.port)),
      geometry=geometry,radius=radius)
     for (wire,targets) in wires]
end

function _topology_rl_inductance_ref(candidate::Candidate)
    matches=PortRef[]
    for op in values(candidate.operators), node_id in _topology_reachable_ast(op)
        node=op.ast[node_id]
        node.op==:em_circuit_rl && length(node.args)>=4 && startswith(node.args[4],"\$") || continue
        push!(matches,_part05_ref(candidate,op.id,node.args[4][2:end]))
    end
    unique(matches)
end

function _topology_wire_geometry(candidate::Candidate, match)
    wire_op=candidate.operators[match.wire.operator]
    wire_port=wire_op.outputs[match.wire.port]
    wire_port.value isa AbstractMatrix || throw(ArgumentError("coil source must contain endpoint coordinates"))
    segments=Matrix{Float64}(wire_port.value)
    size(segments,1)==3 && iseven(size(segments,2)) ||
        throw(DimensionMismatch("coil source must use 3×(2N) endpoint columns"))
    radius_op=candidate.operators[match.radius.operator]
    radius_value=radius_op.outputs[match.radius.port].value
    radius_value isa Real || throw(ArgumentError("coil wire radius must be a scalar input"))
    mesh_ref=match.geometry[1]
    mesh_value=candidate.operators[mesh_ref.operator].outputs[mesh_ref.port].value
    mesh_value isa AbstractMatrix || throw(ArgumentError("field mesh coordinates must be a matrix"))
    segments,Float64(radius_value),Matrix{Float64}(mesh_value)
end

function part05_topology_g2_matches(candidate::Candidate)
    matches=NamedTuple[]
    inductance_refs=_topology_rl_inductance_ref(candidate)
    length(inductance_refs)==1 || return matches
    for binding in _topology_field_source_matches(candidate)
        # A declared surface-potential source must be reconstructed from its
        # own physical geometry; adding free wire segments would leave that
        # declaration and the design-identity record stale.
        haskey(candidate.operators[binding.wire.operator].metadata,
               "semantic_surface_current_potential") && continue
        binding.radius===nothing && continue
        try
            segments,radius,coordinates=_topology_wire_geometry(candidate,binding)
            _em_validate_closed_wire(em_segments(segments))
            old_l=em_coil_self_inductance(segments,radius)
            lref=only(inductance_refs)
            lvalue=candidate.operators[lref.operator].outputs[lref.port].value
            lvalue isa Real && Float64(lvalue)>old_l || continue
            extent=maximum(maximum(segments;dims=2).-minimum(segments;dims=2))
            extent>0 || continue
            push!(matches,(layer="G2",rule="typed_series_winding_insertion",
                action=:add_series_winding,wire=binding.wire,targets=binding.targets,
                geometry=binding.geometry,radius=binding.radius,inductance=lref,
                old_geometric_inductance_H=old_l,old_total_inductance_H=Float64(lvalue),
                winding_offset_fraction=0.12,evidence=(entity="closed series winding",
                segment_count=size(segments,2)÷2,typed_port=wire_op_type(candidate,binding.wire))))
        catch err
            is_physical_input_error(err) || rethrow()
            # An inapplicable source is omitted from the live typed neighborhood.
        end
    end
    sort!(matches;by=m->(m.wire.operator,m.wire.port))
end

wire_op_type(candidate,ref::PortRef)=candidate.operators[ref.operator].outputs[ref.port].type

function _topology_series_winding(segments::Matrix{Float64}, coordinates::Matrix{Float64},
                                  radius::Float64, offset_fraction::Float64)
    wire=em_segments(segments)
    _em_validate_closed_wire(wire)
    points=hcat(wire[1:3,:],wire[4:6,:])
    center=vec(sum(points;dims=2)./size(points,2))
    centered=points .- center
    decomposition=svd(centered)
    normal=Vector{Float64}(decomposition.U[:,end])
    normal./=norm(normal)
    mesh_center=vec(sum(coordinates;dims=2)./size(coordinates,2))
    orientation=dot(normal,center-mesh_center)
    if abs(orientation)<=1e-12*max(norm(center-mesh_center),1.0)
        pivot=findfirst(x->abs(x)>1e-12,normal)
        if pivot!==nothing && normal[pivot]<0
            normal .*= -1
        end
    elseif orientation<0
        normal .*= -1
    end
    extent=maximum(maximum(points;dims=2).-minimum(points;dims=2))
    displacement=max(4radius,offset_fraction*extent).*normal
    shift=reshape(displacement,3,1)
    shifted=segments .+ shift
    first_start=segments[:,1:1]
    second_start=shifted[:,1:1]
    new_segments=hcat(segments,first_start,second_start,shifted,second_start,first_start)
    _em_validate_closed_wire(em_segments(new_segments))
    new_segments
end

function part05_topology_apply_g2(parent::Candidate,match::NamedTuple;child_id::String)
    fresh=part05_topology_g2_matches(parent)
    any(m->m.wire==match.wire && m.inductance==match.inductance,fresh) ||
        throw(ArgumentError("G2 series-winding match is stale"))
    segments,radius,coordinates=_topology_wire_geometry(parent,match)
    new_segments=_topology_series_winding(segments,coordinates,radius,match.winding_offset_fraction)
    old_geom=em_coil_self_inductance(segments,radius)
    new_geom=em_coil_self_inductance(new_segments,radius)
    old_total=Float64(parent.operators[match.inductance.operator].outputs[match.inductance.port].value)
    external=old_total-old_geom
    external>=-1e-12*max(old_total,1.0) || throw(ArgumentError(
        "declared circuit inductance is below the geometric source contribution"))
    new_total=max(0.0,external)+new_geom
    isfinite(new_total) && new_total>0 || throw(ArgumentError("updated circuit inductance is invalid"))
    old_type=wire_op_type(parent,match.wire)
    new_type=TypeSpec(old_type.unit,old_type.shape;
        component_extents=(3,size(new_segments,2)),space=old_type.physical.shape.space,
        location=old_type.physical.shape.location,
        spatial_extents=old_type.physical.shape.spatial_extents)
    energy_links=Dict{String,Any}(
        "stored_energy"=>[
            Dict("path"=>"rl_drive_balance.circuit_inductor_energy_J",
                 "store_key"=>"external_circuit_inductor_J"),
            Dict("path"=>"green_field_solution.coil_plasma_mutual_energy_green_all_space_J",
                 "store_key"=>"coil_plasma_mutual_magnetic_J")],
        "system_boundary_exchange"=>[
            Dict("path"=>"rl_drive_balance.circuit_source_power_W",
                 "side"=>"external_electrical_input","sign"=>1.0),
            Dict("path"=>"rl_drive_balance.circuit_resistive_loss_W",
                 "side"=>"system_loss_output","sign"=>1.0)],
        "internal_exchange"=>[Dict("path"=>"rl_drive_balance.plasma_circuit_exchange_power_W",
            "left_side"=>"plasma_field","left_sign"=>1.0,
            "right_side"=>"coil_circuit","right_sign"=>-1.0)],
        "constraints"=>["closed series-current path","rl_drive_balance.circuit_energy_balance_defect_W"])
    operators=Dict{String,HyperOperator}()
    for (id,op) in parent.operators
        inputs=copy(op.inputs); outputs=copy(op.outputs); changed=false
        for edge in parent.connections
            edge.target.operator==id && edge.source==match.wire || continue
            if haskey(inputs,edge.target.port)
                inputs[edge.target.port]=new_type; changed=true
            end
        end
        if id==match.wire.operator
            port=outputs[match.wire.port]
            outputs[match.wire.port]=PortSpec(new_type,new_segments)
            metadata=copy(op.metadata)
            links=Dict{String,Any}(get(metadata,"port_contribution_links",Dict{String,Any}()))
            links[match.wire.port]=energy_links
            metadata["port_contribution_links"]=links
            operators[id]=HyperOperator(op.id,op.layer,op.kind,inputs,outputs,op.ast,op.root,metadata)
            continue
        elseif id==match.inductance.operator
            port=outputs[match.inductance.port]
            outputs[match.inductance.port]=PortSpec(port.type,new_total)
            metadata=copy(op.metadata)
            links=Dict{String,Any}(get(metadata,"port_contribution_links",Dict{String,Any}()))
            links[match.inductance.port]=energy_links
            metadata["port_contribution_links"]=links
            operators[id]=HyperOperator(op.id,op.layer,op.kind,inputs,outputs,op.ast,op.root,metadata)
            continue
        end
        operators[id]=changed ? HyperOperator(op.id,op.layer,op.kind,inputs,outputs,
            op.ast,op.root,copy(op.metadata)) : op
    end
    desc="G2 add a second closed series winding to the field source; $(size(segments,2)÷2)→$(size(new_segments,2)÷2) segments"
    child=Candidate(child_id,"$(parent.name) / $desc",parent.format_version,
        operators,copy(parent.connections),parent.id,desc)
    validate_candidate!(child)
    child
end

function part05_topology_control_matches(candidate::Candidate)
    groups=Dict{Tuple{PortRef,Symbol},Vector{PortRef}}()
    for op in values(candidate.operators)
        op.layer=="G3" && op.kind==:ast || continue
        for node_id in _topology_reachable_ast(op)
            node=op.ast[node_id]
            category=node.op in (:controller_command,:controller_integral_rate) ? :controller_measurement :
                     node.op==:first_order_filter_rate ? :filter_measurement : nothing
            category===nothing && continue
            isempty(node.args) && continue
            startswith(node.args[1],"\$") || continue
            port=node.args[1][2:end]
            haskey(op.inputs,port) || continue
            target=PortRef(op.id,port)
            incoming=[edge for edge in candidate.connections if edge.target==target]
            length(incoming)==1 || continue
            source=only(incoming).source
            source_type=candidate.operators[source.operator].outputs[source.port].type
            _compatible(source_type,TypeSpec("K",:scalar)) || continue
            push!(get!(groups,(source,category),PortRef[]),target)
        end
    end
    matches=NamedTuple[]
    for ((source,category),targets) in groups
        sort!(unique!(targets);by=x->(x.operator,x.port))
        push!(matches,(layer="G3",rule="typed_G3_filter_insertion",action=:insert_control_filter,
            source=source,targets=copy(targets),position=category,
            choices_time_constant_s=[2.5e-5,5.0e-5,1.0e-4],
            evidence=(source_type=wire_op_type(candidate,source),
                      target_count=length(targets),continuous_state=true)))
    end
    sort!(matches;by=m->(m.source.operator,m.source.port,String(m.position),
                         join((t.operator*"."*t.port for t in m.targets),",")))
end

function _topology_initial_port_value(candidate::Candidate,ref::PortRef)
    op=candidate.operators[ref.operator]
    haskey(op.outputs,ref.port) || throw(KeyError("missing output $(ref.operator).$(ref.port)"))
    if op.kind==:input_data
        value=op.outputs[ref.port].value
        value===nothing && throw(ArgumentError("input data $(ref.operator).$(ref.port) has no initial value"))
        return value
    elseif op.kind==:state
        index=state_index(candidate); block=only(filter(b->b.operator_id==op.id,index.blocks))
        ref.port=="value" || throw(ArgumentError("only a state value can feed a control measurement"))
        value=op.outputs[ref.port].value
        return value isa Number ? Float64(value) : reshape(Float64.(value),size(value))
    elseif op.kind in (:ast,:equation)
        index=state_index(candidate); y=initial_state(candidate)
        evaluation=assemble_residual(candidate,zeros(index.differential_count),y,0.0)
        trace=evaluation.operator_traces[op.id]
        return trace[op.root]
    end
    throw(ArgumentError("unsupported initial control source kind $(op.kind)"))
end

function part05_topology_apply_control(parent::Candidate,match::NamedTuple;child_id::String,
                                       choice_time_constant_s::Real=5.0e-5)
    fresh=part05_topology_control_matches(parent)
    any(m->m.source==match.source && m.position==match.position &&
        sort([x.operator*"."*x.port for x in m.targets])==
        sort([x.operator*"."*x.port for x in match.targets]),fresh) ||
        throw(ArgumentError("G3 filter insertion match is stale"))
    tau=Float64(choice_time_constant_s)
    isfinite(tau) && tau>0 || throw(ArgumentError("control filter time constant must be positive"))
    source_type=wire_op_type(parent,match.source)
    _compatible(source_type,TypeSpec("K",:scalar)) || throw(ArgumentError("control filter source must be scalar kelvin"))
    initial=Float64(_topology_initial_port_value(parent,match.source))
    isfinite(initial) && initial>0 || throw(ArgumentError("control filter initial temperature must be positive and finite"))
    operators=copy(parent.operators)
    state_id=unique_operator_id(keys(operators),"g3_temperature_filter_state")
    tau_id=unique_operator_id(vcat(collect(keys(operators)),[state_id]),"g3_filter_time_constant")
    rate_id=unique_operator_id(vcat(collect(keys(operators)),[state_id,tau_id]),"g3_temperature_filter_rate")
    equation_id=unique_operator_id(vcat(collect(keys(operators)),[state_id,tau_id,rate_id]),
                                      "g3_temperature_filter_balance")
    rate_type=TypeSpec("K/s",:scalar)
    time_type=TypeSpec("s",:scalar)
    links=Dict{String,Any}(
        "stored_energy"=>String[],
        "constraints"=>["first-order filter rate equation", "connected actuator limits",
                        "controller measurement feedback", "controller command"])
    state=HyperOperator(state_id,"G3",:state,Dict{String,TypeSpec}(),
        Dict("value"=>PortSpec(source_type,initial),"rate"=>PortSpec(rate_type,0.0)),
        Dict{String,ASTNode}(),"",Dict{String,Any}("state_role"=>"differential",
            "physical_domain"=>"positive","reference_scale"=>max(abs(initial),1.0),
            "contribution_links"=>links,"control_state_role"=>"filtered_temperature"))
    time_input=HyperOperator(tau_id,"G3",:input_data,Dict{String,TypeSpec}(),
        Dict("value"=>PortSpec(time_type,tau)),Dict{String,ASTNode}(),"",
        Dict{String,Any}("physical_role"=>"continuous control filter time constant"))
    rate=HyperOperator(rate_id,"G3",:ast,
        Dict("measurement"=>source_type,"filter_state"=>source_type,"time_constant"=>time_type),
        Dict("value"=>PortSpec(rate_type,nothing)),
        Dict("root"=>ASTNode(:first_order_filter_rate,
            ["\$measurement","\$filter_state","\$time_constant"],"K/s",:scalar,1.0)),
        "root",Dict{String,Any}("physical_role"=>"first-order sensor filter",
            "time_constant_s"=>tau,"contribution_links"=>links))
    equation=HyperOperator(equation_id,"G3",:equation,
        Dict("state_rate"=>rate_type,"computed_rate"=>rate_type),
        Dict("residual"=>PortSpec(rate_type,nothing)),
        Dict("root"=>ASTNode(:subtract,["\$state_rate","\$computed_rate"],"K/s",:scalar,1.0)),
        "root",Dict{String,Any}("residual_scale"=>max(abs(initial)/tau,1.0),
            "contribution_links"=>links,"state_equation_for"=>state_id))
    operators[state_id]=state; operators[tau_id]=time_input
    operators[rate_id]=rate; operators[equation_id]=equation
    connections=Connection[]
    targets=Set(match.targets)
    for edge in parent.connections
        edge.target in targets && continue
        push!(connections,edge)
    end
    append!(connections,[
        Connection(match.source,PortRef(rate_id,"measurement")),
        Connection(PortRef(state_id,"value"),PortRef(rate_id,"filter_state")),
        Connection(PortRef(tau_id,"value"),PortRef(rate_id,"time_constant")),
        Connection(PortRef(state_id,"rate"),PortRef(equation_id,"state_rate")),
        Connection(PortRef(rate_id,"value"),PortRef(equation_id,"computed_rate"))])
    for target in match.targets
        push!(connections,Connection(PortRef(state_id,"value"),target))
    end
    desc="G3 insert a continuous first-order temperature state (tau=$(tau) s) at $(match.position)"
    child=Candidate(child_id,"$(parent.name) / $desc",parent.format_version,
        operators,connections,parent.id,desc)
    validate_candidate!(child)
    child
end


