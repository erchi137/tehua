function _sem_graph_ref(text::AbstractString,context::String)
    parts=split(String(text),'.';limit=2)
    length(parts)==2 || throw(ArgumentError("$context must be an OPERATOR.PORT reference"))
    PortRef(parts[1],parts[2])
end

function connected_source(candidate::Candidate,target::PortRef)
    edges=filter(edge->edge.target==target,candidate.connections)
    length(edges)==1 || throw(ArgumentError("$(target.operator).$(target.port) must have exactly one typed source"))
    only(edges).source
end

function copy_graph_operator(op::HyperOperator; inputs=copy(op.inputs),outputs=copy(op.outputs),
                          ast=copy(op.ast),metadata=copy(op.metadata))
    HyperOperator(op.id,op.layer,op.kind,inputs,outputs,ast,op.root,metadata)
end

"""Attach declared rigid mesh motion to an existing typed multidimensional graph.

The declaration refers to actual typed ports/equations; no device or candidate
name selects this transformation. Existing thermal, circuit, source, loss and
control terms remain connected. The fast-alpha local model may only be used
when its explicit rigid-comoving/no-relative-transport assumption is declared.
"""
function _sem_graph_add_rigid_mesh_motion(candidate::Candidate,spec::AbstractDict)
    c=Candidate(candidate.id,candidate.name,candidate.format_version,copy(candidate.operators),
                copy(candidate.connections),candidate.parent_id,candidate.edit_description)
    coordinate_ref=_sem_graph_ref(String(spec["coordinate_ref"]),"motion coordinate_ref")
    connectivity_ref=_sem_graph_ref(String(spec["connectivity_ref"]),"motion connectivity_ref")
    velocity_ref=_sem_graph_ref(String(spec["velocity_ref"]),"motion velocity_ref")
    magnetic_ref=_sem_graph_ref(String(spec["magnetic_ref"]),"motion magnetic_ref")
    current_ref=_sem_graph_ref(String(spec["current_ref"]),"motion current_ref")
    pos=c.operators[coordinate_ref.operator]
    pos.kind==:input_data && coordinate_ref.port=="value" && length(pos.outputs)==1 ||
        throw(ArgumentError("rigid motion requires one declared input-data coordinate value"))
    xtype=pos.outputs["value"].type;X=Matrix{Float64}(pos.outputs["value"].value)
    size(X,1)==3 && xtype.physical.shape.location==:vertices || throw(DimensionMismatch("rigid motion requires 3-D vertices"))
    velop=c.operators[velocity_ref.operator];vtype=velop.outputs[velocity_ref.port].type
    vtype.physical.shape.location==:vertices && vtype.physical.shape.component_extents==(3,) &&
        vtype.physical.shape.spatial_extents==(size(X,2),) &&
        unit_compatible(vtype.physical.unit,parse_si_unit("m/s")) ||
        throw(DimensionMismatch("motion velocity must match typed mesh vertices"))
    old_velocity=copy(velop.outputs[velocity_ref.port].value)
    speed=Float64.(get(spec,"velocity_m_s",Float64[]))
    length(speed)==3 && all(isfinite,speed) && any(!iszero,speed) ||
        throw(ArgumentError("motion declaration requires an explicit finite nonzero rigid 3-vector"))
    W=repeat(reshape(speed,3,1),1,size(X,2))
    set_graph_output!(c,velocity_ref,vtype,W)
    reference_id=pos.id*"_reference_coordinates"
    global_id=pos.id*"_translation_velocity"
    vertex_id=pos.id*"_translation_vertex_velocity"
    mean_id=String(get(spec,"cell_velocity_operator_id","rigid_mesh_cell_velocity"))
    for id in (reference_id,global_id,vertex_id,mean_id)
        haskey(c.operators,id) && throw(ArgumentError("motion operator ID $id already exists"))
    end
    timeops=[op for op in values(c.operators) if op.kind==:time && haskey(op.outputs,"value")]
    length(timeops)==1 || throw(ArgumentError("rigid translation requires one typed time operator"))
    timeref=PortRef(only(timeops).id,"value")
    globaltype=TypeSpec("m/s",:vector;component_extents=(3,))
    c.operators[reference_id]=HyperOperator(reference_id,pos.layer,:input_data,Dict{String,TypeSpec}(),
        Dict("value"=>PortSpec(xtype,X)),Dict{String,ASTNode}(),"",copy(pos.metadata))
    c.operators[global_id]=HyperOperator(global_id,"G2",:input_data,Dict{String,TypeSpec}(),
        Dict("value"=>PortSpec(globaltype,speed)),Dict{String,ASTNode}(),"",Dict{String,Any}())
    c.operators[pos.id]=HyperOperator(pos.id,pos.layer,:ast,
        Dict("reference_coordinates"=>xtype,"time"=>only(timeops).outputs["value"].type,"translation_velocity"=>globaltype),
        Dict("value"=>PortSpec(xtype,nothing)),
        Dict("root"=>ASTNode(:translate_vertices,["\$reference_coordinates","\$time","\$translation_velocity"],"m",:vertices,1.0)),
        "root",Dict{String,Any}("kinematic_motion"=>"prescribed rigid translation"))
    c.operators[vertex_id]=HyperOperator(vertex_id,"G2",:ast,
        Dict("velocity"=>globaltype,"coordinates"=>xtype),Dict("value"=>PortSpec(vtype,nothing)),
        Dict("root"=>ASTNode(:broadcast_to_vertices,["\$velocity","\$coordinates"],"m/s",:vertices,1.0)),
        "root",Dict{String,Any}())
    append!(c.connections,[Connection(PortRef(reference_id,"value"),PortRef(pos.id,"reference_coordinates")),
        Connection(timeref,PortRef(pos.id,"time")),Connection(PortRef(global_id,"value"),PortRef(pos.id,"translation_velocity")),
        Connection(PortRef(global_id,"value"),PortRef(vertex_id,"velocity")),
        Connection(PortRef(reference_id,"value"),PortRef(vertex_id,"coordinates"))])
    vertex_ref=PortRef(vertex_id,"value")
    # Every existing ALE velocity consumer follows the same declared velocity
    # as the typed coordinate translation, with no independent vertex degrees of freedom.
    for i in eachindex(c.connections)
        edge=c.connections[i]
        edge.source==velocity_ref || continue
        target=c.operators[edge.target.operator]
        arg="\$"*edge.target.port
        any(node.op==:spatial_balance && length(node.args) in (9,10) && node.args[6]==arg
            for node in values(target.ast)) || throw(ArgumentError(
                "declared mesh-velocity target has unsupported consumer $(edge.target.operator).$(edge.target.port)"))
        c.connections[i]=Connection(vertex_ref,edge.target)
    end
    conn=c.operators[connectivity_ref.operator].outputs[connectivity_ref.port]
    ctype=conn.type;nc=ctype.physical.shape.spatial_extents[1]
    cvelocity=TypeSpec("m/s",:vector;component_extents=(3,),space=xtype.physical.shape.space,
                       location=:cells,spatial_extents=(nc,))
    thermal=String.(get(spec,"thermal_energy_equations",String[]))
    isempty(thermal) && throw(ArgumentError("motion requires declared thermal energy equations"))
    template=c.operators[first(thermal)]
    geometry_keys=("region_ids","boundary_faces","boundary_kinds","periodic_pairs")
    meshmeta=Dict{String,Any}(key=>deepcopy(template.metadata[key]) for key in geometry_keys if haskey(template.metadata,key))
    mean_node=ASTNode(:spatial_vertex_to_cell_mean,["\$velocity","\$coordinates","\$connectivity"],"m/s",:cells,1.0)
    c.operators[mean_id]=HyperOperator(mean_id,"G2",:ast,
        Dict("velocity"=>vtype,"coordinates"=>xtype,"connectivity"=>ctype),
        Dict("value"=>PortSpec(cvelocity,nothing)),Dict("root"=>mean_node),"root",meshmeta)
    append!(c.connections,[Connection(vertex_ref,PortRef(mean_id,"velocity")),
        Connection(coordinate_ref,PortRef(mean_id,"coordinates")),Connection(connectivity_ref,PortRef(mean_id,"connectivity"))])
    electric_id=String(spec["electric_field_operator"]);electric=c.operators[electric_id]
    root=electric.ast[electric.root]
    root.op==:em_electric_field && length(root.args)==7 || throw(ArgumentError(
        "rigid motion requires an existing seven-input self-inductive electric field"))
    current=c.operators[current_ref.operator]
    current.kind==:state && current_ref.port=="value" && haskey(current.outputs,"rate") ||
        throw(ArgumentError("moving electromagnetic source requires a differential current state"))
    magnetic=c.operators[magnetic_ref.operator].outputs[magnetic_ref.port].type
    inputs=copy(electric.inputs)
    for key in ("motion_magnetic","motion_cell_velocity","motion_current","motion_vertex_velocity")
        haskey(inputs,key) && throw(ArgumentError("electric motion input $key already exists"))
    end
    inputs["motion_magnetic"]=magnetic;inputs["motion_cell_velocity"]=cvelocity
    inputs["motion_current"]=current.outputs["value"].type;inputs["motion_vertex_velocity"]=vtype
    nodes=copy(electric.ast)
    nodes[electric.root]=ASTNode(root.op,vcat(root.args,["\$motion_magnetic","\$motion_cell_velocity",
        "\$motion_current","\$motion_vertex_velocity"]),root.unit,root.shape,root.factor,root.exponent)
    metadata=copy(electric.metadata);metadata["output_frame"]="lab"
    c.operators[electric.id]=HyperOperator(electric.id,electric.layer,electric.kind,inputs,
        copy(electric.outputs),nodes,electric.root,metadata)
    append!(c.connections,[Connection(magnetic_ref,PortRef(electric.id,"motion_magnetic")),
        Connection(PortRef(mean_id,"value"),PortRef(electric.id,"motion_cell_velocity")),
        Connection(current_ref,PortRef(electric.id,"motion_current")),
        Connection(vertex_ref,PortRef(electric.id,"motion_vertex_velocity"))])
    alpha_ale=get(spec,"alpha_ale",nothing)
    if alpha_ale!==nothing
        alpha_ale isa AbstractDict || throw(ArgumentError("alpha_ale must be an explicit declaration"))
        alpha_id=String(alpha_ale["balance_id"])
        alpha=c.operators[alpha_id]
        alpha.kind==:equation && alpha.ast[alpha.root].op==:subtract &&
            Set(keys(alpha.inputs))==Set(["state_rate","computed_rate"]) ||
            throw(ArgumentError("alpha ALE requires the existing local alpha rate equation"))
        rate_ref=connected_source(c,PortRef(alpha_id,"state_rate"))
        source_ref=connected_source(c,PortRef(alpha_id,"computed_rate"))
        rate_ref.port=="rate" && c.operators[rate_ref.operator].kind==:state ||
            throw(ArgumentError("alpha ALE requires a differential inventory state"))
        state=c.operators[rate_ref.operator]; energy_type=state.outputs["value"].type
        fluid_ref=_sem_graph_ref(String(alpha_ale["fluid_velocity_ref"]),"alpha fluid velocity")
        fluid_type=c.operators[fluid_ref.operator].outputs[fluid_ref.port].type
        mesh=simplex_geometry(X,round.(Int,conn.value);region_ids=Int.(get(template.metadata,"region_ids",ones(Int,nc))))
        nf=length(mesh.face_owner)
        diffusivity=Float64(alpha_ale["diffusivity_m2_s"])
        boundary=Float64(alpha_ale["boundary_energy_density_J_m3"])
        all(isfinite,(diffusivity,boundary)) && diffusivity>0 && boundary>0 ||
            throw(ArgumentError("alpha transport inputs must be explicitly positive and finite"))
        transport_id=String(get(alpha_ale,"transport_id","fast_alpha_declared_transport"))
        haskey(c.operators,transport_id) && throw(ArgumentError("alpha transport ID already exists"))
        dtype=TypeSpec("m^2/s",:cells;space=xtype.physical.shape.space,location=:cells,spatial_extents=(nc,))
        btype=TypeSpec("J/m^3",:faces;space=xtype.physical.shape.space,location=:faces,spatial_extents=(nf,))
        c.operators[transport_id]=HyperOperator(transport_id,"G1",:input_data,Dict{String,TypeSpec}(),
            Dict("diffusivity"=>PortSpec(dtype,fill(diffusivity,nc)),"boundary"=>PortSpec(btype,fill(boundary,nf))),
            Dict{String,ASTNode}(),"",Dict{String,Any}("assumption"=>"declared finite isotropic alpha diffusivity and external alpha energy density; no device calibration"))
        filter!(e->e.target.operator!=alpha_id,c.connections)
        rate_type=state.outputs["rate"].type;source_type=c.operators[source_ref.operator].outputs[source_ref.port].type
        power_type=TypeSpec("W",:cells;space=xtype.physical.shape.space,location=:cells,spatial_extents=(nc,))
        inputs=Dict("energy"=>energy_type,"rate"=>rate_type,"coordinates"=>xtype,"connectivity"=>ctype,
            "velocity"=>fluid_type,"mesh_velocity"=>vtype,"diffusivity"=>dtype,"source"=>source_type,"boundary"=>btype)
        node=ASTNode(:spatial_balance,["\$energy","\$rate","\$coordinates","\$connectivity","\$velocity",
            "\$mesh_velocity","\$diffusivity","\$source","\$boundary"],"W",:cells,1.0)
        md=deepcopy(meshmeta)
        raw_scale=get(alpha.metadata,"residual_scale",nothing)
        raw_scale isa AbstractVector && length(raw_scale)==nc || throw(ArgumentError("alpha rate scale must match cells"))
        md["residual_scale"]=Float64.(raw_scale).*mesh.cell_measures
        md["fast_alpha_motion_model"]="isotropic_ale_with_declared_transport_and_pressure"
        c.operators[alpha_id]=HyperOperator(alpha_id,alpha.layer,:equation,inputs,Dict("residual"=>PortSpec(power_type,nothing)),
            Dict("root"=>node),"root",md)
        append!(c.connections,[Connection(PortRef(rate_ref.operator,"value"),PortRef(alpha_id,"energy")),
            Connection(rate_ref,PortRef(alpha_id,"rate")),Connection(coordinate_ref,PortRef(alpha_id,"coordinates")),
            Connection(connectivity_ref,PortRef(alpha_id,"connectivity")),Connection(fluid_ref,PortRef(alpha_id,"velocity")),
            Connection(vertex_ref,PortRef(alpha_id,"mesh_velocity")),Connection(PortRef(transport_id,"diffusivity"),PortRef(alpha_id,"diffusivity")),
            Connection(source_ref,PortRef(alpha_id,"source")),Connection(PortRef(transport_id,"boundary"),PortRef(alpha_id,"boundary"))])
        push!(thermal,alpha_id)
    end
    paths=String[]
    for eqid in thermal
        eq=c.operators[eqid];eq.kind==:equation || throw(ArgumentError("thermal balance $eqid is not an equation"))
        oldroot=eq.ast[eq.root];oldroot.op==:spatial_balance && length(oldroot.args) in (9,10) ||
            throw(ArgumentError("thermal balance $eqid must be a direct spatial balance"))
        energy_arg=oldroot.args[1];startswith(energy_arg,"\$") || throw(ArgumentError("thermal energy must use a declared input port"))
        energy_port=energy_arg[2:end];energy_type=eq.inputs[energy_port]
        unit_compatible(energy_type.physical.unit,parse_si_unit("J/m^3")) ||
            throw(ArgumentError("thermal balance $eqid energy density has wrong units"))
        pressure_factor=Float64(get(spec,"pressure_factor",2/3))
        isfinite(pressure_factor) && pressure_factor>0 || throw(ArgumentError("pressure factor must be positive"))
        work_id=eqid*"_mesh_boundary_work";haskey(c.operators,work_id) && throw(ArgumentError("work operator already exists"))
        work_type=TypeSpec("W",:cells;space=xtype.physical.shape.space,location=:cells,spatial_extents=(nc,))
        work_nodes=Dict("pressure"=>ASTNode(:scale,["\$energy"],"Pa",:cells,pressure_factor),
            "root"=>ASTNode(:spatial_work,["pressure","\$coordinates","\$connectivity","\$mesh_velocity"],"W",:cells,1.0))
        work_meta=Dict{String,Any}(key=>deepcopy(eq.metadata[key]) for key in geometry_keys if haskey(eq.metadata,key))
        c.operators[work_id]=HyperOperator(work_id,"G2",:ast,
            Dict("energy"=>energy_type,"coordinates"=>xtype,"connectivity"=>ctype,"mesh_velocity"=>vtype),
            Dict("value"=>PortSpec(work_type,nothing)),work_nodes,"root",work_meta)
        energy_ref=connected_source(c,PortRef(eqid,energy_port))
        append!(c.connections,[Connection(energy_ref,PortRef(work_id,"energy")),
            Connection(coordinate_ref,PortRef(work_id,"coordinates")),Connection(connectivity_ref,PortRef(work_id,"connectivity")),
            Connection(vertex_ref,PortRef(work_id,"mesh_velocity")),
            Connection(PortRef(work_id,"value"),PortRef(eqid,"motion_boundary_work"))])
        haskey(eq.inputs,"motion_boundary_work") && throw(ArgumentError("thermal balance already has motion work input"))
        new_inputs=copy(eq.inputs);new_inputs["motion_boundary_work"]=work_type
        new_nodes=copy(eq.ast);newroot="with_mesh_boundary_work"
        haskey(new_nodes,newroot) && throw(ArgumentError("thermal balance already has motion work root"))
        new_nodes[newroot]=ASTNode(:subtract,[eq.root,"\$motion_boundary_work"],"W",:cells,1.0)
        c.operators[eqid]=HyperOperator(eq.id,eq.layer,eq.kind,new_inputs,copy(eq.outputs),new_nodes,newroot,copy(eq.metadata))
        push!(paths,"$work_id.value -> $eqid.motion_boundary_work")
    end
    alpha_id=String(get(spec,"local_alpha_balance",""))
    if !isempty(alpha_id) && alpha_ale===nothing
        Bool(get(spec,"rigid_comoving_local_alpha",false)) || throw(ArgumentError(
            "local alpha on moving cells requires an explicit rigid-comoving transport assumption"))
        alpha=c.operators[alpha_id]
        !any(node.op==:spatial_balance for node in values(alpha.ast)) ||
            throw(ArgumentError("local alpha declaration must not replace an existing ALE balance"))
        md=copy(alpha.metadata);md["fast_alpha_motion_model"]="comoving_rigid_cells_no_relative_transport"
        c.operators[alpha_id]=copy_graph_operator(alpha;metadata=md)
    end
    validate_candidate!(c)
    report=Dict{String,Any}("status"=>"declared_rigid_translation","velocity_m_s"=>speed,
        "previous_velocity"=>old_velocity,"boundary_work_paths"=>paths,"electric_field_frame"=>"lab",
        "alpha_assumption"=>(alpha_ale!==nothing ? "isotropic alpha ALE with explicitly declared diffusivity and boundary energy; pressure equals two-thirds energy density" : isempty(alpha_id) ? "not_declared" : "local inventory comoves with rigid cells; relative alpha transport and alpha pressure work omitted"))
    c,report
end

function set_graph_output!(candidate::Candidate,ref::PortRef,type::TypeSpec,value)
    op=candidate.operators[ref.operator]
    haskey(op.outputs,ref.port) || throw(KeyError("missing semantic graph output $(ref.operator).$(ref.port)"))
    outputs=copy(op.outputs)
    outputs[ref.port]=PortSpec(type,value)
    candidate.operators[op.id]=copy_graph_operator(op;outputs)
    for edge in candidate.connections
        edge.source==ref || continue
        target=candidate.operators[edge.target.operator]
        inputs=copy(target.inputs)
        inputs[edge.target.port]=type
        candidate.operators[target.id]=copy_graph_operator(target;inputs)
    end
    nothing
end

function set_graph_state!(candidate::Candidate,ref::PortRef,value)
    op=candidate.operators[ref.operator]
    op.kind==:state && ref.port=="value" ||
        throw(ArgumentError("semantic derived/independent input $(ref.operator).$(ref.port) must be a state value"))
    set_graph_output!(candidate,ref,op.outputs[ref.port].type,value)
end

function _sem_graph_replace_edge(candidate::Candidate,target::PortRef,source::PortRef)
    filter!(edge->edge.target!=target,candidate.connections)
    push!(candidate.connections,Connection(source,target))
    nothing
end

function operators_using_primitive(candidate::Candidate,formula::Symbol)
    [op for op in values(candidate.operators) if op.kind in (:ast,:equation) &&
        any(node->node.op==formula,values(op.ast))]
end

function _sem_graph_apply_reaction_timing_policy!(candidate::Candidate,contracts)
    contracts isa AbstractVector ||
        throw(ArgumentError("semantic_graph.closure_contracts must be an array of tables"))
    targets=operators_using_primitive(candidate,:fusion_dt_rate)
    declared=String[]
    for contract in contracts
        formula=String(get(contract,"formula",""))
        haskey(contract,"reaction_event_timing_policy") || continue
        formula=="fusion_dt_rate" || throw(ArgumentError(
            "reaction_event_timing_policy applies only to the fusion_dt_rate closure contract"))
        policy=String(contract["reaction_event_timing_policy"])
        policy=="state_driven" || throw(ArgumentError(
            "fusion_dt_rate currently supports reaction_event_timing_policy=state_driven only"))
        push!(declared,policy)
    end
    length(unique(declared))<=1 || throw(ArgumentError(
        "active fusion_dt_rate contracts declare conflicting reaction-event timing policies"))
    policy=isempty(declared) ? "" : only(unique(declared))
    isempty(declared) || !isempty(targets) || throw(ArgumentError(
        "reaction-event timing policy selects no active fusion_dt_rate operator"))
    removed=Dict{String,Any}[]
    for op in targets
        legacy=Dict{String,Any}(key=>op.metadata[key] for key in ("birth_start_s","birth_stop_s")
            if haskey(op.metadata,key))
        isempty(legacy) && continue
        policy=="state_driven" || throw(ArgumentError(
            "D-T reaction operator $(op.id) has event-time metadata; declare reaction_event_timing_policy=state_driven on its semantic closure contract"))
        metadata=copy(op.metadata)
        delete!(metadata,"birth_start_s")
        delete!(metadata,"birth_stop_s")
        metadata["semantic_reaction_event_timing_policy"]="state_driven"
        candidate.operators[op.id]=copy_graph_operator(op;metadata)
        push!(removed,Dict{String,Any}("operator_id"=>op.id,
            "removed_legacy_event_time_metadata"=>legacy))
    end
    Dict{String,Any}("formula"=>"fusion_dt_rate",
        "policy"=>(isempty(policy) ? "current_kernel_state_driven" : policy),
        "selected_operator_ids"=>sort!([op.id for op in targets]),
        "removed_legacy_event_time_metadata"=>removed)
end
