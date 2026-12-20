# Shared reference-derived face-operator registration.
function card_type(spec)
    t=F.IR.parse_port_type(spec)
    if t.shape in (:cells,:faces,:edges)
        shape=F.Types.FieldShape(;components=Tuple(Int.(get(spec,"component_extents",Int[]))),
            space=String(spec["space"]),location=t.shape,spatial=Tuple(Int.(spec["spatial_extents"])))
        t=F.TypeSpec(String(spec["unit"]),t.shape,F.Types.TypedPhysicalType(F.Types.parse_si_unit(String(spec["unit"])),shape))
    end
    t
end

function reference_card_type_compatible(model,card)
    try
        for channel in card["process_channels"]
            candidates=filter(p->p.required_closure_category==channel["category"],collect(values(model.computed_processes)))
            length(candidates)==1 || return false
            p=only(candidates);F.IR.r08_rigid_semantic_context(model,p.inputs) || return false
            for (name,spec) in merge(channel["fixed_inputs"],Dict("field"=>channel["field_type"],"boundary"=>channel["boundary_type"]))
                haskey(p.inputs,name) || return false
                ref=p.inputs[name]
                actual = if startswith(ref,"parameter:")
                    model.parameters[ref[11:end]].type
                elseif startswith(ref,"store:")
                    model.stores[ref[7:end]].type
                else
                    return false
                end
                expected=card_type(spec);expected.unit==actual.unit || return false
                F.Types.require_type_compatible(expected.physical,actual.physical;context="reference card input")
            end
        end
        true
    catch err
        err isa Union{ArgumentError,DimensionMismatch,KeyError} || rethrow()
        false
    end
end

function register_reference_face_operator!(model,card;allow_unvalidated=false)
    get(card,"schema","")=="staged_reference_face_operator_v1" || error("unsupported reference model card")
    status=get(card,"status","")
    (status=="validated" || (allow_unvalidated && status=="unvalidated")) || error("model card has not been validated")
    reference_card_type_compatible(model,card) || return false
    order=["field","coordinates","connectivity","velocity","mesh_velocity","diffusivity","boundary",
           "boundary_vertices","boundary_kinds","periodic_pair_vertices","region_ids"]
    function input_type(ref)
        startswith(ref,"parameter:") && return model.parameters[ref[11:end]].type
        startswith(ref,"store:") && return model.stores[ref[7:end]].type
        error("trial requires typed store or parameter bindings")
    end
    for (index,channel) in enumerate(card["process_channels"])
        category=String(channel["category"])
        processes=filter(p->p.required_closure_category==category,collect(values(model.computed_processes)))
        length(processes)==1 || error("trial process category must be unambiguous")
        process=only(processes);F.IR.r08_rigid_semantic_context(model,process.inputs) || error("motion context missing")
        Set(keys(process.inputs))==Set(order) || error("model ports do not match")
        types=Dict(name=>input_type(process.inputs[name]) for name in order)
        for name in ("field","boundary")
            declared=card_type(channel[name*"_type"])
            declared.unit==types[name].unit || error("trial dynamic unit differs")
            F.Types.require_type_compatible(declared.physical,types[name].physical;context="trial dynamic type")
        end
        expected=Dict{String,Any}()
        for (name,spec) in channel["fixed_inputs"]
            declared=card_type(spec)
            declared.unit==types[name].unit || error("trial fixed unit differs")
            F.Types.require_type_compatible(declared.physical,types[name].physical;context="trial fixed type")
            expected[String(name)]=F.IR.normalize_port_value(spec["value"],declared)
        end
        getvalue(name)=model.parameters[process.inputs[name][11:end]].value
        mesh=F.simplex_geometry(getvalue("coordinates"),Int.(getvalue("connectivity"));region_ids=Int.(getvalue("region_ids")))
        op=channel["face_operator"];nfaces=length(mesh.face_owner)
        length(op["vertices_1based"])==nfaces || error("face count mismatch")
        face_index=Dict(Tuple(sort(Int.(v)))=>i for (i,v) in enumerate(op["vertices_1based"]))
        matrix(rows)=reduce(vcat,(permutedims(Float64.(row)) for row in rows))
        adv_ref=matrix(op["advective_matrix"]);diff_ref=matrix(op["diffusive_matrix"])
        ga_ref=Float64.(op["advective_boundary_gain"]);gd_ref=Float64.(op["diffusive_boundary_gain"])
        adv=similar(adv_ref);diff=similar(diff_ref);ga=similar(ga_ref);gd=similar(gd_ref)
        for f in 1:nfaces
            key=Tuple(sort(Int.(mesh.face_vertices[:,f])));haskey(face_index,key) || error("reference face missing")
            i=face_index[key];owner=Int(op["owner_1based"][i]);neighbor=Int(op["neighbor_1based"][i])
            sign=mesh.face_owner[f]==owner ? 1.0 : mesh.face_owner[f]==neighbor && neighbor!=0 ? -1.0 : error("face owner mismatch")
            adv[f,:]=sign.*adv_ref[i,:];diff[f,:]=sign.*diff_ref[i,:]
            ga[f]=sign*ga_ref[i];gd[f]=sign*gd_ref[i]
        end
        fs=types["field"].physical.shape
        shape=F.Types.FieldShape(fs.component_extents,fs.space,:faces,(nfaces,))
        unit=String(channel["output_unit"]);out=F.TypeSpec(unit,:faces,F.Types.TypedPhysicalType(F.Types.parse_si_unit(unit),shape))
        fingerprint=String(card["reference_output_sha256"])
        length(fingerprint)==64 || error("reference fingerprint is invalid")
        key="reference_face_operator_"*fingerprint[1:24]*"_"*string(index)
        contract=F.ClosureContract(key,category,key,types,order,Dict{String,Float64}(),out,NaN,NaN,NaN,true,2,
            "reference-derived fixed-domain affine face operator",
            "reference numerical and spatial-discretization errors not bounded; holdout comparison recorded separately; physical error unknown",
            "independent matrix reference SHA-256 "*String(card["reference_output_sha256"]),
            String.(card["assumptions"]),Dict{String,Any}[])
        let adv=adv,diff=diff,ga=ga,gd=gd,expected=expected
            F.register_semantic_model!(contract,v->begin
                q=vec(v[1]);boundary=vec(v[7]);a=adv*q.+ga.*boundary[1];d=diff*q.+gd.*boundary[1]
                (a.+d,Dict("advective_face_flux"=>a,"diffusive_face_flux"=>d))
            end;applicability_check=v->all(v[k]==value for (k,value) in expected) &&
                 !isempty(v["boundary"]) && all(==(v["boundary"][1]),v["boundary"]),
                 applicability_description="exact reference geometry, topology, velocities and diffusion; uniform boundary",
                 diagnostic_types=Dict("advective_face_flux"=>out,"diffusive_face_flux"=>out))
        end
        for config in values(get(model.physical_task,"spatial_face_accounts",Dict()))
            config isa AbstractDict || continue
            for piece in get(config,"split_components",Any[])
                id=String(get(piece,"process","")); diagnostic=String(get(piece,"diagnostic",""))
                haskey(model.computed_processes,id) && !isempty(diagnostic) || continue
                projection=model.computed_processes[id];haskey(projection.inputs,"field") || continue
                input_type(projection.inputs["field"]).physical.unit.dimension==types["field"].physical.unit.dimension || continue
                cat=projection.required_closure_category
                cat in ("r02_fv_face_flux_energy","r02_fv_face_flux_species","r02_fv_face_flux_momentum") && continue
                projection_key=key*"_"*string(abs(hash(cat*"|"*diagnostic)))
                F.IR.has_registered_semantic_model(projection_key) || F.register_semantic_diagnostic_projection!(key,diagnostic,projection_key,cat)
            end
        end
    end
    true
end

