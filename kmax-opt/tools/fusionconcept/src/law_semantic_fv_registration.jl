"""Register fixed-mesh, oriented face-flux adapters for typed FV model libraries.

The adapter preserves each source model's typed inputs and equation. It adds
face-flux and conservative divergence views to the same semantic model registry
used by `scripts/run.jl`; it does not select a model by candidate identity.
"""
function _semantic_fv_transport(values)
    length(values)==11 || throw(ArgumentError("fixed-mesh FV transport requires the declared 11-port source contract"))
    field,coordinates,connectivity,velocity,mesh_velocity,diffusivity,boundary,
        boundary_vertices,boundary_kinds,periodic_pair_vertices,region_ids=values
    all(isinteger,connectivity) || throw(ArgumentError("mesh connectivity must be integer"))
    all(isinteger,boundary_vertices) && all(isinteger,boundary_kinds) &&
        all(isinteger,periodic_pair_vertices) && all(isinteger,region_ids) ||
        throw(ArgumentError("mesh and boundary vertex declarations must be integers"))
    mesh=simplex_geometry(coordinates,Int.(connectivity);region_ids=Int.(region_ids))
    names=Dict(1=>"wall",2=>"open",3=>"periodic")
    all(x->haskey(names,Int(x)),boundary_kinds) || throw(ArgumentError("unknown face kind"))
    metadata=Dict{String,Any}(
        "boundary_faces"=>[collect(Int.(boundary_vertices[:,i])) for i in axes(boundary_vertices,2)],
        "boundary_kinds"=>[names[Int(i)] for i in boundary_kinds],
        "periodic_pairs"=>[Dict("face_a"=>collect(Int.(periodic_pair_vertices[:,1])),
                                 "face_b"=>collect(Int.(periodic_pair_vertices[:,2])))],
        "region_ids"=>Int.(region_ids))
    kinds,pairs,_=spatial_boundary_map(mesh,metadata)
    all(iszero,mesh_velocity) || throw(ArgumentError("registered FV face adapter supports fixed meshes only"))
    residual,diagnostics=spatial_balance(mesh,field,zero(field),velocity,mesh_velocity,
        diffusivity,zero(field),boundary;boundary_kinds=kinds,periodic_pairs=pairs)
    measures=reshape(mesh.cell_measures,1,:)
    result=field isa AbstractVector ? -vec(residual)./vec(measures) : -residual./measures
    result,diagnostics
end

function register_semantic_fv_flux_adapters!()
    definitions=(("species","r01_g9_ion_finite_volume_transport","1/s"),
        ("energy","r01_g9_energy_finite_volume_transport","W"),
        ("momentum","r01_g9_momentum_finite_volume_transport","N"))
    for (family,source_key,flux_unit) in definitions
        haskey(semantic_model_registry(),source_key) || continue
        original=semantic_model_registry()[source_key].contract
        # FieldShape is replaced with a face-located view of the source boundary
        # extent while preserving its physical space and component dimensions.
        boundary_shape=original.input_types["boundary"].physical.shape
        flux_type=TypeSpec(flux_unit,:faces,TypedPhysicalType(parse_si_unit(flux_unit),
            FieldShape(boundary_shape.component_extents,boundary_shape.space,:faces,boundary_shape.spatial_extents)))
        flux_key="r02_fv_face_flux_"*family
        if !haskey(semantic_model_registry(),flux_key)
            flux_contract=ClosureContract(flux_key,flux_key,flux_key,deepcopy(original.input_types),
                copy(original.input_order),Dict{String,Float64}(),flux_type,NaN,NaN,NaN,true,1,
                "fixed-mesh finite-volume face flux",original.uncertainty,
                "src/law_spatial.jl::spatial_balance",["original advective and diffusive face flux",
                    "fixed mesh only","declared boundary kinds and periodic face pairing"],Dict{String,Any}[])
            let original=deepcopy(original),family=family,flux_type=deepcopy(flux_type)
                register_semantic_model!(flux_contract,v->begin
                    data=Dict(original.input_order[i]=>v[i] for i in eachindex(v))
                    _,diagnostics=_semantic_fv_transport(v)
                    face=diagnostics["face_flux_integrals"]
                    advective=diagnostics["relative_advection_flux_integrals"]
                    face_value=isempty(original.output_type.physical.shape.component_extents) ? vec(face) : face
                    advective_value=isempty(original.output_type.physical.shape.component_extents) ? vec(advective) : advective
                    (face_value,Dict("open_boundary_flux_total"=>diagnostics["open_boundary_flux_total"],
                        "face_count"=>size(face,2),"advective_face_flux"=>advective_value,
                        "diffusive_face_flux"=>face_value.-advective_value))
                end;applicability_check=d->all(iszero,d["mesh_velocity"]),
                    applicability_description="fixed mesh; source model's actual typed finite-volume domain",
                    diagnostic_types=Dict("advective_face_flux"=>flux_type,"diffusive_face_flux"=>flux_type))
            end
        end
        names=["flux","coordinates","connectivity","region_ids"]
        div_types=Dict("flux"=>flux_type,"coordinates"=>original.input_types["coordinates"],
            "connectivity"=>original.input_types["connectivity"],"region_ids"=>original.input_types["region_ids"])
        div_key="r02_fv_face_divergence_"*family
        if !haskey(semantic_model_registry(),div_key)
            div_contract=ClosureContract(div_key,div_key,div_key,div_types,names,Dict{String,Float64}(),
                original.output_type,NaN,NaN,NaN,true,1,"oriented finite-volume scatter",
                "discretization error unknown","src/law_geometry.jl simplex face ownership",
                ["each internal face enters adjacent cells with opposite signs",
                    "periodic partner fluxes have opposite signs","fixed simplex mesh"],Dict{String,Any}[])
            let original=deepcopy(original)
                register_semantic_model!(div_contract,v->begin
                    flux,coordinates,connectivity,regions=v
                    all(isinteger,connectivity) && all(isinteger,regions) || throw(ArgumentError("mesh indices must be integral"))
                    mesh=simplex_geometry(coordinates,Int.(connectivity);region_ids=Int.(regions))
                    nface=length(mesh.face_owner);ncell=length(mesh.cell_measures)
                    size(flux,ndims(flux))==nface || throw(DimensionMismatch("face flux does not match actual mesh"))
                    f=reshape(flux,:,nface);result=zeros(Float64,size(f,1),ncell)
                    for face in 1:nface
                        owner=mesh.face_owner[face];neighbor=mesh.face_neighbor[face]
                        result[:,owner].-=f[:,face]./mesh.cell_measures[owner]
                        neighbor==0 || (result[:,neighbor].+=f[:,face]./mesh.cell_measures[neighbor])
                    end
                    result=isempty(original.output_type.physical.shape.component_extents) ? vec(result) : result
                    (result,Dict("cell_measures_m3"=>mesh.cell_measures))
                end)
            end
        end
    end
    nothing
end

"""Register the typed fixed-mesh energy FV model requested by this semantic graph.

The contract signature is derived only from declared input types and mesh shape;
candidate IDs and device labels never participate in model selection.
"""
function register_semantic_fv_energy_for_model!(model::SemanticModel)
    # _semantic_fv_transport exports area-integrated face rates, so the
    # physical units are power, particle rate, and force respectively.
    families=("energy"=>"W","species"=>"1/s","momentum"=>"N")
    standard=["field","coordinates","connectivity","velocity","mesh_velocity","diffusivity",
        "boundary","boundary_vertices","boundary_kinds","periodic_pair_vertices","region_ids"]
    function input_type(ref)
        if startswith(ref,"parameter:")
            return model.parameters[ref[length("parameter:")+1:end]].type
        elseif startswith(ref,"store:")
            return model.stores[ref[length("store:")+1:end]].type
        end
        throw(ArgumentError("fixed-mesh FV adapter currently requires declared parameter/store inputs, got $ref"))
    end
    for (family,flux_unit) in families, process in filter(p->p.required_closure_category=="r02_fv_face_flux_"*family,
                                                           collect(values(model.computed_processes)))
        required="r02_fv_face_flux_"*family
        Set(keys(process.inputs))==Set(standard) || throw(ArgumentError(
            "fixed-mesh FV process $(process.id) must declare the complete typed energy transport input set"))
        types=Dict(name=>input_type(process.inputs[name]) for name in standard)
        coords=only([model.parameters[ref[length("parameter:")+1:end]].value for (name,ref) in process.inputs
            if name=="coordinates" && startswith(ref,"parameter:")])
        cells=only([model.parameters[ref[length("parameter:")+1:end]].value for (name,ref) in process.inputs
            if name=="connectivity" && startswith(ref,"parameter:")])
        regions=only([model.parameters[ref[length("parameter:")+1:end]].value for (name,ref) in process.inputs
            if name=="region_ids" && startswith(ref,"parameter:")])
        all(isinteger,cells) && all(isinteger,regions) || throw(ArgumentError("fixed-mesh FV indices must be integral"))
        mesh=simplex_geometry(coords,Int.(cells);region_ids=Int.(regions)); nface=length(mesh.face_owner)
        fieldshape=types["field"].physical.shape
        flux_shape=FieldShape(fieldshape.component_extents,fieldshape.space,:faces,(nface,))
        flux_type=TypeSpec(flux_unit,:faces,TypedPhysicalType(parse_si_unit(flux_unit),flux_shape))
        # Distinct mesh/type signatures may coexist in one Julia process.  The
        # suffix is structural and does not contain model or candidate IDs.
        signature=join([types[n].unit*":"*shape_label(types[n].physical.shape) for n in standard],"|")*"|faces=$nface"
        key="semantic_fv_energy_flux_"*string(abs(hash(signature)))
        if !haskey(semantic_model_registry(),key)
            c=ClosureContract(key,required,key,types,standard,Dict{String,Float64}(),flux_type,NaN,NaN,NaN,true,1,
                "declared fixed-mesh simplex finite-volume energy transport","discretization/model error unknown",
                "src/law_spatial.jl::spatial_balance",["fixed simplex mesh","declared velocity, diffusivity and boundary values",
                    "open, wall and explicitly paired periodic faces"],Dict{String,Any}[])
            register_semantic_model!(c,v->begin
                result,diag=_semantic_fv_transport(v)
                face=diag["face_flux_integrals"];adv=diag["relative_advection_flux_integrals"]
                result_flux=isempty(fieldshape.component_extents) ? vec(face) : face
                adv_flux=isempty(fieldshape.component_extents) ? vec(adv) : adv
                (result_flux,Dict("advective_face_flux"=>adv_flux,"diffusive_face_flux"=>result_flux.-adv_flux,
                    "open_boundary_flux_total"=>diag["open_boundary_flux_total"],"face_count"=>nface))
            end;applicability_check=v->all(iszero,v["mesh_velocity"]),
                applicability_description="fixed mesh; actual declared simplex geometry and typed transport fields",
                diagnostic_types=Dict("advective_face_flux"=>flux_type,"diffusive_face_flux"=>flux_type))
        end
        # Install projections only when the graph explicitly requests them in
        # its spatial face-account declaration.
        spatial=get(model.physical_task,"spatial_face_accounts",Dict{String,Any}())
        if spatial isa AbstractDict
            for config in values(spatial)
                config isa AbstractDict || continue
                for piece in get(config,"split_components",Any[])
                    piece isa AbstractDict || continue
                    process_id=String(get(piece,"process","")); diagnostic=String(get(piece,"diagnostic",""))
                    isempty(process_id) && continue
                    haskey(model.computed_processes,process_id) || throw(ArgumentError("FV face account references missing process $process_id"))
                    face_process=model.computed_processes[process_id]
                    haskey(face_process.inputs,"field") || continue
                    input_type(face_process.inputs["field"]).physical.unit.dimension==types["field"].physical.unit.dimension || continue
                    isempty(diagnostic) && throw(ArgumentError("split FV face component $process_id must declare diagnostic"))
                    category=face_process.required_closure_category
                    category in (required,"r02_fv_face_flux_energy","r02_fv_face_flux_species","r02_fv_face_flux_momentum") && continue
                    # A process category is a semantic request; attach a typed
                    # projection for that category from the registered source.
                    projection="semantic_fv_projection_"*string(abs(hash(signature*"|"*category*"|"*diagnostic)))
                    if !haskey(semantic_model_registry(),projection)
                        _register_semantic_fv_projection!(key,diagnostic,projection,category)
                    end
                end
            end
        end
        # The companion divergence is also a registered typed model, sharing
        # the exact mesh used by the flux source.
        div_processes=filter(p->p.required_closure_category=="r02_fv_face_divergence_"*family,collect(values(model.computed_processes)))
        for dp in div_processes
            dtypes=Dict(name=>input_type(dp.inputs[name]) for name in keys(dp.inputs) if !startswith(dp.inputs[name],"process:"))
            if !haskey(dtypes,"flux") || startswith(dp.inputs["flux"],"process:") == false
                # The flux port is derived from the typed source model below.
                dtypes["flux"]=flux_type
            else
                dtypes["flux"]=flux_type
            end
            order=["flux","coordinates","connectivity","region_ids"]
            Set(keys(dp.inputs))==Set(order) || throw(ArgumentError("FV divergence requires flux, coordinates, connectivity and region_ids"))
            divshape=FieldShape(fieldshape.component_extents,fieldshape.space,:cells,fieldshape.spatial_extents)
            div_unit=family=="energy" ? "W/m^3" : family=="species" ? "1/(m^3 s)" : "N/m^3"
            divtype=TypeSpec(div_unit,:cells,TypedPhysicalType(parse_si_unit(div_unit),divshape))
            divkey="semantic_fv_"*family*"_divergence_"*string(abs(hash(signature)))
            if !haskey(semantic_model_registry(),divkey)
                dcontract=ClosureContract(divkey,"r02_fv_face_divergence_"*family,divkey,dtypes,order,
                    Dict{String,Float64}(),divtype,NaN,NaN,NaN,true,1,"oriented finite-volume scatter",
                    "discretization error unknown","src/law_geometry.jl simplex face ownership",
                    ["each interior face enters adjacent cells with opposite signs","periodic partner faces use opposite signs"],Dict{String,Any}[])
                register_semantic_model!(dcontract,v->begin
                    flux,coordinates,connectivity,region_values=v
                    all(isinteger,connectivity) && all(isinteger,region_values) || throw(ArgumentError("mesh indices must be integral"))
                    localmesh=simplex_geometry(coordinates,Int.(connectivity);region_ids=Int.(region_values))
                    ncell=length(localmesh.cell_measures); nf=length(localmesh.face_owner)
                    size(flux,ndims(flux))==nf || throw(DimensionMismatch("face flux does not match declared mesh"))
                    f=reshape(flux,:,nf); out=zeros(Float64,size(f,1),ncell)
                    for face in 1:nf
                        owner=localmesh.face_owner[face];neighbor=localmesh.face_neighbor[face]
                        out[:,owner].-=f[:,face]./localmesh.cell_measures[owner]
                        neighbor==0 || (out[:,neighbor].+=f[:,face]./localmesh.cell_measures[neighbor])
                    end
                    isempty(fieldshape.component_extents) && (out=vec(out))
                    (out,Dict("cell_measures_m3"=>localmesh.cell_measures))
                end)
            end
        end
    end
    nothing
end

function _register_semantic_fv_projection!(source,diagnostic,projection,category)
    register_semantic_diagnostic_projection!(source,diagnostic,projection,category)
end
