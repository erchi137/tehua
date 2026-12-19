# Registered FV models for a declared rigid translating mesh.
# Selection uses semantic motion and typed inputs, never candidate IDs.
function r08_uniform_nonzero_motion(v)
    w=v["mesh_velocity"]; u=v["velocity"]
    w isa AbstractMatrix && u isa AbstractMatrix && size(w,2)>0 && size(u,2)>0 || return false
    all(isfinite,w) && all(isfinite,u) && any(!iszero,w) || return false
    all(j->w[:,j]==w[:,1],axes(w,2)) && all(j->u[:,j]==u[:,1],axes(u,2))
end
function r08_rigid_transport(values)
    field,coordinates,connectivity,velocity,mesh_velocity,diffusivity,boundary,
        boundary_vertices,boundary_kinds,periodic_pair_vertices,region_ids=values
    all(isinteger,connectivity) && all(isinteger,boundary_vertices) && all(isinteger,boundary_kinds) &&
        all(isinteger,periodic_pair_vertices) && all(isinteger,region_ids) || throw(ArgumentError("mesh indices must be integral"))
    mesh=simplex_geometry(coordinates,Int.(connectivity);region_ids=Int.(region_ids))
    names=Dict(1=>"wall",2=>"open",3=>"periodic")
    all(x->haskey(names,Int(x)),boundary_kinds) || throw(ArgumentError("unknown face kind"))
    metadata=Dict{String,Any}("boundary_faces"=>[collect(Int.(boundary_vertices[:,i])) for i in axes(boundary_vertices,2)],
        "boundary_kinds"=>[names[Int(i)] for i in boundary_kinds],
        "periodic_pairs"=>[Dict("face_a"=>collect(Int.(periodic_pair_vertices[:,1])),
                                "face_b"=>collect(Int.(periodic_pair_vertices[:,2])))],
        "region_ids"=>Int.(region_ids))
    kinds,pairs,_=spatial_boundary_map(mesh,metadata)
    _,diag=spatial_balance(mesh,field,zero(field),velocity,mesh_velocity,diffusivity,zero(field),boundary;
                             boundary_kinds=kinds,periodic_pairs=pairs)
    scale=max(maximum(abs,mesh_velocity)*maximum(mesh.face_measures),1e-30)
    maximum(abs,diag["cell_measure_rate"]) <= 1e-12*scale || throw(ArgumentError("rigid translation violated geometric conservation"))
    diag
end
function r08_rigid_semantic_context(model, inputs)
    motion=get(model.physical_task,"mesh_motion",nothing)
    motion isa AbstractDict && get(motion,"mode","")=="rigid_translation" || return false
    get(motion,"time_law","")=="x(t)=x_initial+mesh_velocity*(t-t_initial)" || return false
    (get(motion,"boundary_frame","")=="comoving" ||
     get(motion,"boundary_traces","")=="declared uniform traces move with the control-volume faces") || return false
    get(motion,"coordinates_at_initial_time","")==get(inputs,"coordinates",nothing) || return false
    get(motion,"mesh_velocity","")==get(inputs,"mesh_velocity",nothing)
end
function r08_require_rigid_semantic_context(model, process, contract)
    (startswith(contract.formula,"r08_rigid_fv_") || startswith(contract.formula,"reference_face_operator_")) || return
    r08_rigid_semantic_context(model,process.inputs) || throw(SemanticAssemblyError(
        "applicability_unknown",process.id,"rigid FV model requires declared co-moving boundary and rigid motion context",
        Dict{String,Any}("process_id"=>process.id,"required_context"=>"rigid translation and co-moving faces")))
end
function r08_register_rigid_models!(model)
    motion=get(model.physical_task,"mesh_motion",nothing)
    motion isa AbstractDict && get(motion,"mode","")=="rigid_translation" || return
    get(motion,"time_law","")=="x(t)=x_initial+mesh_velocity*(t-t_initial)" || return
    (get(motion,"boundary_frame","")=="comoving" ||
     get(motion,"boundary_traces","")=="declared uniform traces move with the control-volume faces") || return
    order=["field","coordinates","connectivity","velocity","mesh_velocity","diffusivity","boundary",
           "boundary_vertices","boundary_kinds","periodic_pair_vertices","region_ids"]
    function input_type(ref)
        startswith(ref,"parameter:") && return model.parameters[ref[11:end]].type
        startswith(ref,"store:") && return model.stores[ref[7:end]].type
        throw(ArgumentError("rigid transport requires declared typed stores and parameters"))
    end
    # Energy and species are independently checked for this process. Momentum
    # requires its own pressure/work contract and is not implied here.
    for (family,unit) in (("energy","W"),("species","1/s"))
        category="r02_fv_face_flux_"*family
        for process in filter(p->p.required_closure_category==category,collect(values(model.computed_processes)))
            Set(keys(process.inputs))==Set(order) || continue
            r08_rigid_semantic_context(model,process.inputs) || continue
            types=Dict(name=>input_type(process.inputs[name]) for name in order)
            coords=model.parameters[process.inputs["coordinates"][11:end]].value
            cells=model.parameters[process.inputs["connectivity"][11:end]].value
            regions=model.parameters[process.inputs["region_ids"][11:end]].value
            all(isinteger,cells) && all(isinteger,regions) || throw(ArgumentError("mesh indices must be integral"))
            mesh=simplex_geometry(coords,Int.(cells);region_ids=Int.(regions));nf=length(mesh.face_owner)
            fs=types["field"].physical.shape
            shape=FieldShape(fs.component_extents,fs.space,:faces,(nf,))
            out=TypeSpec(unit,:faces,TypedPhysicalType(parse_si_unit(unit),shape))
            signature=join([types[n].unit*":"*shape_label(types[n].physical.shape) for n in order],"|")*"|faces=$nf"
            key="r08_rigid_fv_"*family*"_"*string(abs(hash(signature)))
            if !haskey(semantic_model_registry(),key)
                contract=ClosureContract(key,category,key,types,order,Dict{String,Float64}(),out,NaN,NaN,NaN,true,1,
                    "rigid-translation ALE finite-volume face transport", "spatial discretization and physical error unknown",
                    "src/law_spatial.jl::spatial_balance; independently checked rigid-translation reference",
                    ["uniform time-independent translation", "uniform declared carrier velocity", "fixed simplex shape and co-moving boundary traces", "pressure work and mechanical drive are not included in this transport process"],Dict{String,Any}[])
                let fs=fs,nf=nf
                    register_semantic_model!(contract,v->begin
                        diag=r08_rigid_transport(v);face=diag["face_flux_integrals"];adv=diag["relative_advection_flux_integrals"]
                        a=isempty(fs.component_extents) ? vec(face) : face
                        b=isempty(fs.component_extents) ? vec(adv) : adv
                        (a,Dict("advective_face_flux"=>b,"diffusive_face_flux"=>a.-b,
                                "open_boundary_flux_total"=>diag["open_boundary_flux_total"],"face_count"=>nf))
                    end;applicability_check=r08_uniform_nonzero_motion,
                        applicability_description="declared rigid translation, nonzero uniform mesh velocity and uniform carrier velocity",
                        diagnostic_types=Dict("advective_face_flux"=>out,"diffusive_face_flux"=>out))
                end
            end
            for config in values(get(model.physical_task,"spatial_face_accounts",Dict()))
                config isa AbstractDict || continue
                for piece in get(config,"split_components",Any[])
                    id=String(get(piece,"process","")); diagnostic=String(get(piece,"diagnostic",""))
                    haskey(model.computed_processes,id) && !isempty(diagnostic) || continue
                    projproc=model.computed_processes[id];haskey(projproc.inputs,"field") || continue
                    input_type(projproc.inputs["field"]).physical.unit.dimension==types["field"].physical.unit.dimension || continue
                    cat=projproc.required_closure_category
                    cat in (category,"r02_fv_face_flux_energy","r02_fv_face_flux_species","r02_fv_face_flux_momentum") && continue
                    projection=key*"_"*string(abs(hash(cat*"|"*diagnostic)))
                    haskey(semantic_model_registry(),projection) || register_semantic_diagnostic_projection!(key,diagnostic,projection,cat)
                end
            end
        end
    end
end
