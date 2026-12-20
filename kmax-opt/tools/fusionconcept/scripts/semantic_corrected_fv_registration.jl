# Trial registration for the parameter-dependent, reference-derived FV family.
# Formal use requires a separately validated and published card.
include(joinpath(@__DIR__,"semantic_fv_nonorthogonal_operator.jl"))

function register_corrected_fv!(raw,card;allow_unvalidated=false)
    get(card,"schema","")=="reference_corrected_fv_v1" || error("unsupported model card")
    (get(card,"status","")=="validated" ||
        (allow_unvalidated && get(card,"status","")=="unvalidated")) || error("model card is not validated")
    model=F.IR.parse_semantic_model(raw)
    order=["field","coordinates","connectivity","velocity","mesh_velocity","diffusivity","boundary",
           "boundary_vertices","boundary_kinds","periodic_pair_vertices","region_ids"]
    function input_type(ref)
        startswith(ref,"parameter:") && return model.parameters[ref[11:end]].type
        startswith(ref,"store:") && return model.stores[ref[7:end]].type
        error("typed store or parameter binding required")
    end
    registered=0
    for (family,unit) in (("energy","W"),("species","1/s"))
        cat="r02_fv_face_flux_"*family
        for process in filter(p->p.required_closure_category==cat,collect(values(model.computed_processes)))
            Set(keys(process.inputs))==Set(order) || continue
            F.IR.r08_rigid_semantic_context(model,process.inputs) || continue
            types=Dict(name=>input_type(process.inputs[name]) for name in order)
            getvalue(name)=model.parameters[process.inputs[name][11:end]].value
            coords=getvalue("coordinates");cells=getvalue("connectivity");regions=getvalue("region_ids")
            all(isinteger,cells) && all(isinteger,regions) || continue
            mesh=F.simplex_geometry(coords,Int.(cells);region_ids=Int.(regions));nf=length(mesh.face_owner)
            fs=types["field"].physical.shape
            isempty(fs.component_extents) || continue
            shape=F.Types.FieldShape(fs.component_extents,fs.space,:faces,(nf,))
            out=F.TypeSpec(unit,:faces,F.Types.TypedPhysicalType(F.Types.parse_si_unit(unit),shape))
            signature=join([types[n].unit*":"*F.Types.shape_label(types[n].physical.shape) for n in order],"|")*"|faces=$nf"
            key=String(card["model_key"])*"_"*family*"_"*string(abs(hash(signature)))
            if !F.IR.has_registered_semantic_model(key)
                contract=F.ClosureContract(key,cat,key,types,order,Dict{String,Float64}(),out,NaN,NaN,NaN,true,1,
                    "rigid-ALE scalar finite volume with nonorthogonal diffusion correction",
                    "spatial discretization, monotonicity and physical errors unknown; no continuum error bound",
                    join(String.(card["reference_urls"]),"; "),
                    ["uniform rigid translation with comoving boundary", "prescribed cellwise carrier",
                     "spatially uniform scalar diffusion per transported field", "least-squares stencils of full rank",
                     "translational periodic faces", "pressure work and carrier mechanics excluded"],Dict{String,Any}[])
                let order=order,nf=nf
                    F.register_semantic_model!(contract,v->begin
                        r=corrected_tetrahedral_flux(v);a=r.advective;d=r.diffusive
                        (a.+d,Dict("advective_face_flux"=>a,"diffusive_face_flux"=>d,"face_count"=>nf))
                    end;applicability_check=v->begin
                        try
                            # Existing rigid model already covers uniform carrier; reuse it.
                            u=v["velocity"];size(u,2)>1 && any(j->u[:,j]!=u[:,1],axes(u,2)) || return false
                            corrected_tetrahedral_flux([v[name] for name in order]);true
                        catch err
                            err isa InterruptException && rethrow()
                            false
                        end
                    end,applicability_description="rigid comoving tetrahedra, nonuniform prescribed carrier, homogeneous diffusivity and full-rank corrected stencils",
                    diagnostic_types=Dict("advective_face_flux"=>out,"diffusive_face_flux"=>out))
                end
            end
            for config in values(get(model.physical_task,"spatial_face_accounts",Dict()))
                config isa AbstractDict || continue
                for piece in get(config,"split_components",Any[])
                    id=String(get(piece,"process",""));diag=String(get(piece,"diagnostic",""))
                    haskey(model.computed_processes,id) && !isempty(diag) || continue
                    projection=model.computed_processes[id];haskey(projection.inputs,"field") || continue
                    input_type(projection.inputs["field"]).physical.unit.dimension==types["field"].physical.unit.dimension || continue
                    projection.required_closure_category in ("r02_fv_face_flux_energy","r02_fv_face_flux_species","r02_fv_face_flux_momentum") && continue
                    pkey=key*"_"*string(abs(hash(projection.required_closure_category*"|"*diag)))
                    F.IR.has_registered_semantic_model(pkey) ||
                        F.register_semantic_diagnostic_projection!(key,diag,pkey,projection.required_closure_category)
                end
            end
            registered+=1
        end
    end
    registered>0
end
