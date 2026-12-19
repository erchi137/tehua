"""Account declared scalar finite-volume face fluxes against actual cell contributions.

Codes and grouping are task declarations, not inferred from candidate names.
This diagnostic alone does not establish a complete external energy boundary.
"""
function semantic_spatial_face_account(compilation::SemanticCompilation,samples;step_method=:backward_euler)
    model=compilation.model
    requests=get(model.physical_task,"spatial_face_accounts",Dict{String,Any}())
    records=Dict{String,Any}(); issues=String[]
    requests isa AbstractDict || return Dict{String,Any}("status"=>"incomplete","reason"=>"spatial_face_accounts must be a table")
    spatial=Dict(id=>p for (id,p) in model.conserved_processes if p.balance_kind=="spatial_flux")
    extras=setdiff(Set(String.(keys(requests))),Set(keys(spatial)))
    isempty(extras) || push!(issues,"spatial account references undeclared spatial processes")
    for (id,p) in spatial
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            config=get(requests,id,nothing);config isa AbstractDict || throw(ArgumentError("spatial face account is not declared"))
            codes=get(config,"boundary_kind_codes",nothing)
            codes isa AbstractDict || throw(ArgumentError("boundary kind codes must be declared"))
            Set(String.(values(codes))) ⊆ Set(["open","wall","periodic"]) || throw(ArgumentError("unsupported boundary kind code"))
            relation=p.spatial_relation
            function parameter(name,unit)
                ref=relation[name];startswith(ref,"parameter:") || throw(ArgumentError("parameter reference required"))
                par=model.parameters[ref[length("parameter:")+1:end]]
                Float64.(par.value).*unit_conversion_factor(par.type.physical.unit,parse_si_unit(unit))
            end
            coords=parameter("coordinates","m");conn=parameter("connectivity","1");regions=vec(parameter("region_ids","1"))
            verts=parameter("boundary_vertices","1");kinds=vec(parameter("boundary_kinds","1"));pairs=parameter("periodic_pair_vertices","1")
            all(isinteger,conn) && all(isinteger,regions) && all(isinteger,verts) && all(isinteger,kinds) && all(isinteger,pairs) || throw(ArgumentError("mesh declarations must be integral"))
            mesh=simplex_geometry(coords,Int.(conn);region_ids=Int.(regions))
            mesh.dimension==3 || throw(ArgumentError("only explicit 3D volume meshes are supported"))
            size(verts,1)==mesh.dimension && size(verts,2)==length(kinds) || throw(DimensionMismatch("boundary vertices and kinds differ"))
            length(unique(Tuple(sort(Int.(verts[:,i]))) for i in axes(verts,2)))==size(verts,2) || throw(ArgumentError("duplicate face declarations"))
            size(pairs,1)==mesh.dimension && iseven(size(pairs,2)) || throw(DimensionMismatch("periodic faces require vertex columns in pairs"))
            kindnames=[String(get(codes,string(Int(k)),"unknown")) for k in kinds]
            md=Dict{String,Any}("boundary_faces"=>[Int.(verts[:,i]) for i in axes(verts,2)],"boundary_kinds"=>kindnames,
                "region_ids"=>Int.(regions),"periodic_pairs"=>[Dict("face_a"=>Int.(pairs[:,i]),"face_b"=>Int.(pairs[:,i+1])) for i in 1:2:size(pairs,2)])
            facekinds,periodic,_=spatial_boundary_map(mesh,md)
            opens=findall(==(:open),facekinds);walls=[i for i in eachindex(facekinds) if mesh.face_neighbor[i]==0 && facekinds[i]==:wall]
            sid=only(p.contributions).store_id;store=model.stores[sid]
            components=store.type.physical.shape.component_extents
            length(components)<=1 || throw(ArgumentError("only scalar and vector face accounts are supported"))
            ncomp=isempty(components) ? 1 : only(components)
            measure=get(get(model.physical_task,"cell_volume_measures",Dict()),sid,nothing)
            measure isa AbstractDict && get(measure,"space","")==store.type.physical.shape.space || throw(ArgumentError("matching declared mesh measure is required"))
            all(get(measure,key,"")==relation[rel][length("parameter:")+1:end] for (key,rel) in (("coordinates_parameter","coordinates"),("connectivity_parameter","connectivity"),("region_ids_parameter","region_ids"))) || throw(ArgumentError("face and inventory geometry do not match"))
            faceop=String(compilation.source_map["computed_processes"][relation["face_flux"]]["operator"])
            cellop=String(compilation.source_map["contributions"]["$id:$sid"]["operator"])
            faceunit=compilation.candidate.operators[faceop].outputs["value"].type.physical.unit
            faceroot=compilation.candidate.operators[faceop].root
            # Explicit scalar face partitions must reconstruct the actual flux
            # at every face and sample before they can be billed separately.
            split=get(config,"split_components",nothing)
            split_specs=NamedTuple[]
            if split!==nothing
                isempty(components) || throw(ArgumentError("split face accounting currently requires a scalar field"))
                isempty(String(get(config,"boundary_id",""))) || throw(ArgumentError("a split flux cannot also use an unsplit boundary"))
                split isa AbstractVector && length(split)>=2 || throw(ArgumentError("split_components requires at least two declared components"))
                for item in split
                    item isa AbstractDict || throw(ArgumentError("split component must be a table"))
                    name=String(get(item,"id",""));process=String(get(item,"process",""));boundary=String(get(item,"boundary_id",""))
                    basis=get(item,"basis",nothing)
                    !isempty(name) && !isempty(process) && !isempty(boundary) && basis isa AbstractString &&
                        !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
                        throw(ArgumentError("split component requires id, process, boundary and physical basis"))
                    haskey(compilation.source_map["computed_processes"],process) || throw(ArgumentError("split component references an absent computed process"))
                    opid=String(compilation.source_map["computed_processes"][process]["operator"])
                    op=compilation.candidate.operators[opid]
                    op.outputs["value"].type.physical.shape==compilation.candidate.operators[faceop].outputs["value"].type.physical.shape ||
                        throw(DimensionMismatch("split component face shape differs from the actual flux"))
                    conversion=unit_conversion_factor(op.outputs["value"].type.physical.unit,faceunit)
                    push!(split_specs,(id=name,process=process,boundary=boundary,basis=String(basis),operator=opid,root=op.root,conversion=conversion))
                end
                for field in (:id,:process,:boundary)
                    vals=[getproperty(x,field) for x in split_specs]
                    length(unique(vals))==length(vals) || throw(ArgumentError("split component identifiers, processes and boundaries must be unique"))
                end
            end
            # Convert face rates and independently integrated cell rates to the
            # same declared inventory unit before comparing each component.
            if isempty(components)
                _,label=_sem_integrated_store_parts(compilation,sid,zeros(length(mesh.cell_measures)))
                cellfactor=1.0
            else
                units=get(model.physical_task,"cell_inventory_units",nothing)
                units isa AbstractDict && haskey(units,sid) && units[sid] isa AbstractString || throw(ArgumentError("vector inventory unit must be declared"))
                label=String(units[sid])
                cellfactor=unit_conversion_factor(unit_multiply(store.type.physical.unit,parse_si_unit("m^3")),parse_si_unit(label))
            end
            factor=unit_conversion_factor(unit_multiply(faceunit,parse_si_unit("s")),parse_si_unit(label))
            length(samples)>=2 || throw(ArgumentError("no accepted time window"))
            incoming=zeros(ncomp);outgoing=zeros(ncomp);worst=0.0;worst_pair=0.0;worst_wall=0.0
            split_in=Dict(x.id=>0.0 for x in split_specs);split_out=Dict(x.id=>0.0 for x in split_specs);split_worst=0.0
            for k in 2:length(samples), (sample,dt) in _sem_step_quadrature(samples,k,step_method)
                rawf=sample.operator_traces[faceop][faceroot]
                expectedface=isempty(components) ? (length(mesh.face_owner),) : (ncomp,length(mesh.face_owner))
                size(rawf)==expectedface || throw(ArgumentError("invalid face flux dimensions"))
                f=reshape(Float64.(rawf),ncomp,length(mesh.face_owner))
                all(isfinite,f) || throw(ArgumentError("nonfinite face flux trace"))
                if !isempty(split_specs)
                    pieces=Vector{Vector{Float64}}()
                    for spec in split_specs
                        trace=sample.operator_traces[spec.operator][spec.root]
                        size(trace)==expectedface || throw(DimensionMismatch("split component sample has the wrong face dimensions"))
                        piece=Float64.(vec(trace)).*spec.conversion
                        all(isfinite,piece) || throw(ArgumentError("split component contains nonfinite flux"))
                        scale=max(maximum(abs,piece;init=0.0),1e-12)
                        maximum((abs(piece[x.face_a]+piece[x.face_b])/scale for x in periodic);init=0.0)<=1e-10 ||
                            throw(ArgumentError("split component does not cancel at periodic faces"))
                        maximum((abs(piece[x])/scale for x in walls);init=0.0)<=1e-10 ||
                            throw(ArgumentError("split component has undeclared wall flux"))
                        for face in opens
                            amount=piece[face]*factor*dt
                            split_in[spec.id]+=max(-amount,0.0);split_out[spec.id]+=max(amount,0.0)
                        end
                        push!(pieces,piece)
                    end
                    total=reduce(+,pieces);actual=vec(f)
                    split_scale=max(maximum(abs,actual;init=0.0),maximum((maximum(abs,x;init=0.0) for x in pieces);init=0.0),1e-12)
                    error=maximum(abs.(total.-actual);init=0.0)/split_scale
                    error<=1e-10 || throw(ArgumentError("split components do not reconstruct the actual face flux"))
                    split_worst=max(split_worst,error)
                end
                q=sample.operator_traces[cellop]["root"]
                expectedcell=isempty(components) ? (length(mesh.cell_measures),) : (ncomp,length(mesh.cell_measures))
                size(q)==expectedcell || throw(ArgumentError("invalid cell contribution dimensions"))
                cellparts=if isempty(components)
                    parts,_=_sem_integrated_store_parts(compilation,sid,q)
                    reshape(parts,1,:)
                else
                    reshape(Float64.(q),ncomp,:).*reshape(mesh.cell_measures,1,:).*cellfactor
                end
                for c in 1:ncomp
                    out=sum(f[c,opens])*factor
                    residual=sum(cellparts[c,:])+out
                    scale=max(sum(abs,cellparts[c,:]),sum(abs,f[c,opens])*factor,1e-12)
                    defect=abs(residual)/scale
                    pairdef=maximum((abs(f[c,x.face_a]+f[c,x.face_b])*factor/scale for x in periodic);init=0.0)
                    walldef=maximum((abs(f[c,x])*factor/scale for x in walls);init=0.0)
                    maximum((defect,pairdef,walldef))<=1e-2 || throw(ArgumentError("face divergence, wall or periodic conservation failed"))
                    worst=max(worst,defect);worst_pair=max(worst_pair,pairdef);worst_wall=max(worst_wall,walldef)
                    for face in opens
                        amount=f[c,face]*factor*dt
                        incoming[c]+=max(-amount,0.0);outgoing[c]+=max(amount,0.0)
                    end
                end
            end
            merge!(record,Dict{String,Any}("status"=>"computed","store_id"=>sid,"unit"=>label,
                "open_faces"=>opens,"max_scaled_defect"=>worst,"max_scaled_periodic_defect"=>worst_pair,
                "max_scaled_wall_defect"=>worst_wall,"scope"=>"declared fixed mesh and process only; no complete system boundary claim"))
            if isempty(components)
                record["input"]=only(incoming);record["output"]=only(outgoing)
                record["net_outward"]=only(outgoing)-only(incoming)
                if !isempty(split_specs)
                    record["split_components"]=Dict(spec.id=>Dict{String,Any}(
                        "process"=>spec.process,"boundary_id"=>spec.boundary,"basis"=>spec.basis,
                        "input"=>split_in[spec.id],"output"=>split_out[spec.id],
                        "net_outward"=>split_out[spec.id]-split_in[spec.id],"unit"=>label)
                        for spec in split_specs)
                    record["max_scaled_split_defect"]=split_worst
                end
            else
                record["negative_component_integral"]=incoming
                record["positive_component_integral"]=outgoing
                record["net_outward_components"]=outgoing-incoming
                record["component_note"]="signed components of outward vector flux; not scalar energy input or output"
            end
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(issues) ? (isempty(spatial) ? "not_applicable" : "computed") : "incomplete"),"processes"=>records,"issues"=>issues)
end
