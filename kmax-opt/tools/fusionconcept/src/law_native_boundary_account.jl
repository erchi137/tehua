"""Read boundary declarations from their actual native source operators."""
function native_energy_boundary_declarations(candidate::Candidate)
    declarations=Dict{String,Any}()
    for (id,op) in candidate.operators
        haskey(op.metadata,"native_energy_boundaries") || continue
        list=op.metadata["native_energy_boundaries"];list isa AbstractVector || throw(ArgumentError("native energy boundaries must be an array"))
        for item in list
            item isa AbstractDict || throw(ArgumentError("energy boundary declaration must be a table"))
            bid=String(get(item,"id",""));isempty(bid) && throw(ArgumentError("energy boundary id is required"))
            haskey(declarations,bid) && throw(ArgumentError("duplicate energy boundary id"))
            haskey(item,"source_operator") && String(item["source_operator"])!=id && throw(ArgumentError("boundary must be declared by its source operator"))
            declarations[bid]=merge(Dict{String,Any}(String(k)=>v for (k,v) in item),Dict("source_operator"=>id))
        end
    end
    declarations
end

"""Reject saved boundary accounts with changed declarations or per-cell flows."""
function native_energy_boundary_saved_compatibility(current::AbstractDict,saved;rtol::Real=1e-10,required_times=nothing,
                                                    allow_basis_change::Bool=false)
    isfinite(rtol) && rtol>0 || throw(ArgumentError("boundary trace tolerance must be positive"))
    issues=String[];checks=Dict{String,Any}[]
    if !(saved isa AbstractDict) || get(saved,"status","")!="partial" || get(current,"status","")!="partial"
        push!(issues,"saved and current declared boundary accounts must be available")
        return Dict{String,Any}("status"=>"incomplete","issues"=>issues,"comparisons"=>checks)
    end
    old=get(saved,"boundaries",Dict());new=get(current,"boundaries",Dict())
    if !(old isa AbstractDict && new isa AbstractDict)
        push!(issues,"saved or current boundary records are invalid")
        return Dict{String,Any}("status"=>"incomplete","issues"=>issues,"comparisons"=>checks)
    end
    Set(keys(old))==Set(keys(new)) || push!(issues,"saved and current boundary declarations differ")
    for (id,record) in new
        if !haskey(old,id);continue;end
        prior=old[id]
        if !(record isa AbstractDict && prior isa AbstractDict)
            push!(issues,"$id boundary record is invalid");continue
        end
        for key in ("status","category","source_kind","source_operator","source_port","primitive_node","target_operator","target_port","orientation","basis","unit")
            key=="basis" && allow_basis_change && continue
            default=key=="source_kind" ? "connected_output" : key=="primitive_node" ? "" : nothing
            get(record,key,default)==get(prior,key,default) || push!(issues,"$id declaration $key differs")
        end
        previous=get(prior,"per_step",nothing);now=get(record,"per_step",nothing)
        if !(previous isa AbstractVector && now isa AbstractVector && !isempty(now))
            push!(issues,"$id saved boundary samples are missing");continue
        end
        if required_times!==nothing
            required_times isa AbstractVector && !isempty(required_times) || (push!(issues,"$id no saved boundary interval is available");continue)
            for t in required_times
                matches=filter(x->x isa AbstractDict && haskey(x,"time_s") && isfinite(Float64(x["time_s"])) &&
                    abs(Float64(x["time_s"])-Float64(t))<=64eps(Float64)*max(abs(Float64(t)),1.0),now)
                length(matches)==1 || push!(issues,"$id current boundary sample required by the saved prefix is missing or ambiguous")
            end
            now=filter(x->x isa AbstractDict && haskey(x,"time_s") && any(t->
                abs(Float64(x["time_s"])-Float64(t))<=64eps(Float64)*max(abs(Float64(t)),1.0),required_times),now)
        end
        for sample in now
            if !(sample isa AbstractDict);push!(issues,"$id boundary sample is invalid");continue;end
            entry=Dict{String,Any}("boundary"=>String(id),"time_s"=>get(sample,"time_s",NaN),"status"=>"incomplete")
            push!(checks,entry)
            try
                time=Float64(sample["time_s"]);isfinite(time) || throw(ArgumentError("boundary sample time is invalid"))
                matching=filter(x->haskey(x,"time_s") && isfinite(Float64(x["time_s"])) &&
                    abs(Float64(x["time_s"])-time)<=64eps(Float64)*max(abs(time),1.0),previous)
                length(matching)==1 || throw(ArgumentError("saved boundary sample time is missing or ambiguous"))
                a=Float64.(vec(sample["signed_into_power_W_parts"]));b=Float64.(vec(only(matching)["signed_into_power_W_parts"]))
                length(a)==length(b) && all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("boundary component shape or finiteness differs"))
                rel=maximum((abs(a[j]-b[j])/max(abs(a[j]),abs(b[j]),1e-300) for j in eachindex(a));init=0.0)
                entry["max_relative_difference"]=rel;rel<=rtol || throw(ArgumentError("saved boundary source or geometry changed"))
                entry["status"]="consistent"
            catch err
                entry["reason"]=sprint(showerror,err);push!(issues,"$id: $(entry["reason"])")
            end
        end
    end
    Dict{String,Any}("status"=>(isempty(issues)&&!isempty(checks) ? "consistent" : "incomplete"),
        "issues"=>issues,"comparisons"=>checks,"relative_tolerance"=>Float64(rtol),
        "scope"=>"saved declared boundary identity and individual source/geometry powers only")
end

"""Integrate declared native energy boundaries from actual source connections.

The boundary category, orientation, physical basis and exact target are
explicit. Cell sources use the actual typed mesh at each sample. This partial
account cannot establish a complete boundary, material-carried energy, gain,
net energy or a full system evaluation.
"""
function native_energy_boundary_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},declarations::AbstractDict)
    length(samples)>=2 || throw(ArgumentError("energy boundary window requires actual samples"))
    all(s->s.candidate_id==candidate.id,samples) || throw(ArgumentError("boundary samples belong to another candidate"))
    widths=diff([s.time for s in samples]);all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("invalid boundary times"))
    claims=Dict{Tuple{String,String},Int}()
    for decl in values(declarations)
        decl isa AbstractDict || continue
        claim=(String(get(decl,"source_operator","")),String(get(decl,"source_port","")))
        claims[claim]=get(claims,claim,0)+1
    end
    records=Dict{String,Any}();issues=String[]
    for (rawid,decl) in declarations
        id=String(rawid);r=Dict{String,Any}("status"=>"incomplete");records[id]=r
        try
            decl isa AbstractDict || throw(ArgumentError("boundary declaration must be a table"))
            required=("source_operator","source_port","target_operator","target_port","category","orientation","basis")
            all(k->haskey(decl,k) && decl[k] isa AbstractString && !isempty(strip(decl[k])),required) ||
                throw(ArgumentError("boundary requires source, target, category, orientation and basis"))
            sid=String(decl["source_operator"]);port=String(decl["source_port"]);tid=String(decl["target_operator"]);tport=String(decl["target_port"])
            claims[(sid,port)]==1 || throw(ArgumentError("energy source is claimed by multiple boundaries"))
            haskey(candidate.operators,sid) || throw(ArgumentError("boundary source operator is missing"))
            source=candidate.operators[sid];source_kind=String(get(decl,"source_kind","connected_output"))
            source_kind in ("connected_output","equation_term","equation_diagnostic","operator_diagnostic","pressure_flux","classical_heat_flux","cell_integral_boundary","kinetic_face_integral") || throw(ArgumentError("boundary source kind is unsupported"))
            primitive_node=""
            if source_kind in ("connected_output","pressure_flux","classical_heat_flux","cell_integral_boundary","kinetic_face_integral")
                haskey(source.outputs,port) || throw(ArgumentError("boundary source port is missing"))
                count(e->e.source.operator==sid && e.source.port==port && e.target.operator==tid && e.target.port==tport,candidate.connections)==1 ||
                    throw(ArgumentError("boundary declaration does not match an actual connection"))
                if source_kind=="pressure_flux"
                    source.kind==:ast && source.root!==nothing && source.ast[source.root].op==:spatial_pressure_flux_divergence ||
                        throw(ArgumentError("pressure boundary must be the actual connected pressure-flux primitive"))
                end
                if source_kind=="classical_heat_flux"
                    source.kind==:ast && source.root!==nothing && source.ast[source.root].op in
                        (:classical_electron_heat_source,:classical_ion_heat_source) ||
                        throw(ArgumentError("classical heat boundary must use the actual connected transport closure"))
                end
                if source_kind in ("cell_integral_boundary","kinetic_face_integral")
                    source.kind==:ast && source.root!==nothing && source.ast[source.root].op==:cell_integral ||
                        throw(ArgumentError("integrated boundary must be the actual connected cell-integral primitive"))
                end
            elseif source_kind=="operator_diagnostic"
                primitive_node=String(get(decl,"primitive_node",""));connected_port=String(get(decl,"connected_port",""))
                source.kind==:ast && source.root==primitive_node && haskey(source.ast,primitive_node) &&
                    (source.ast[primitive_node].op,port) in ((:fast_alpha_energy_rate,"escape_power_density_W_m3"),
                        (:driver_resource_rate,"driver_total_heat_W")) &&
                    haskey(source.outputs,connected_port) || throw(ArgumentError("boundary operator diagnostic is not a registered actual physical loss"))
                count(e->e.source.operator==sid && e.source.port==connected_port && e.target.operator==tid && e.target.port==tport,candidate.connections)==1 ||
                    throw(ArgumentError("alpha escape diagnostic is not attached to the actual energy residual"))
            elseif source_kind=="equation_term"
                source.kind==:equation && sid==tid && port==tport && haskey(source.ast,port) || throw(ArgumentError("equation-term boundary must reference its actual equation and node"))
                node=source.ast[port];node.shape==:scalar || throw(ArgumentError("equation-term boundary must be scalar"))
                matches=filter(l->l.kind==:node && l.reference==port,equation_source_leaves(candidate,source,String(source.root)))
                length(matches)==1 || throw(ArgumentError("equation boundary term must be a unique additive expression"))
            else
                primitive_node=String(get(decl,"primitive_node",""))
                source.kind==:equation && sid==tid && source.root==primitive_node && tport==primitive_node && haskey(source.ast,primitive_node) ||
                    throw(ArgumentError("diagnostic boundary must reference its actual primitive equation root"))
                key=(source.ast[primitive_node].op,port)
                haskey(_NATIVE_COMPONENT_DIAGNOSTIC_TYPES,key) || throw(ArgumentError("boundary diagnostic has no registered physical type"))
            end
            # A material label here is only a partial declaration. The system
            # account must independently verify its actual material/energy link
            # before it can accept this boundary as complete.
            category=String(decl["category"]);category in ("electric","heat","mechanical","material") ||
                throw(ArgumentError("boundary category is unsupported"))
            orientation=String(decl["orientation"]);orientation in ("positive_into","positive_out") || throw(ArgumentError("boundary orientation is invalid"))
            sign=orientation=="positive_into" ? 1.0 : -1.0
            spec=source_kind=="operator_diagnostic" ? source.outputs[String(decl["connected_port"])].type :
                source_kind in ("connected_output","pressure_flux","classical_heat_flux","cell_integral_boundary","kinetic_face_integral") ? source.outputs[port].type : source_kind=="equation_term" ? TypeSpec(source.ast[port].unit,:scalar) :
                TypeSpec(_NATIVE_COMPONENT_DIAGNOSTIC_TYPES[(source.ast[primitive_node].op,port)],:scalar)
            shape=spec.physical.shape
            isempty(shape.component_extents) || throw(ArgumentError("energy boundary requires scalar power components"))
            if shape.location==:global
                nc=1;dim=0;geometry=nothing
            elseif shape.location==:cells
                geoid=String(get(decl,"geometry_equation",""));haskey(candidate.operators,geoid) || throw(ArgumentError("cell boundary requires an actual geometry equation"))
                geo=candidate.operators[geoid];nodes=[(name,node) for (name,node) in geo.ast if node.op==:spatial_balance]
                length(nodes)==1 || throw(ArgumentError("geometry requires one spatial balance"))
                nodename,node=only(nodes);startswith(node.args[1],"\$") && startswith(node.args[3],"\$") || throw(ArgumentError("geometry ports must be connected"))
                field=geo.inputs[node.args[1][2:end]].physical.shape;coords=geo.inputs[node.args[3][2:end]].physical.shape
                field.location==:cells && field.space==shape.space && field.spatial_extents==shape.spatial_extents &&
                    coords.location==:vertices && coords.space==shape.space && length(coords.component_extents)==1 && coords.component_extents[1] in (2,3) ||
                    throw(ArgumentError("energy source and geometry do not share an explicit typed cell space"))
                nc=prod(shape.spatial_extents);dim=coords.component_extents[1];geometry=(id=geoid,node=nodename)
                if source_kind=="pressure_flux"
                    pnode=source.ast[source.root]
                    for (source_arg,geo_arg) in ((3,3),(4,4))
                        a=String(pnode.args[source_arg]);b=String(node.args[geo_arg])
                        startswith(a,"\$") && startswith(b,"\$") || throw(ArgumentError("pressure geometry inputs must be connected"))
                        ae=filter(e->e.target.operator==sid && e.target.port==a[2:end],candidate.connections)
                        be=filter(e->e.target.operator==geoid && e.target.port==b[2:end],candidate.connections)
                        length(ae)==length(be)==1 || throw(ArgumentError("pressure boundary geometry connection is ambiguous"))
                        left=only(ae).source;right=only(be).source
                        left.operator==right.operator && left.port==right.port ||
                            throw(ArgumentError("pressure boundary and energy equation use different actual geometry"))
                    end
                    for key in ("boundary_faces","boundary_kinds","periodic_pairs")
                        get(source.metadata,key,nothing)==get(geo.metadata,key,nothing) ||
                            throw(ArgumentError("pressure boundary topology differs from the energy equation"))
                    end
                end
                if source_kind=="classical_heat_flux"
                    orientation=="positive_into" || throw(ArgumentError("classical heat source orientation must follow its signed cell source"))
                    pnode=source.ast[source.root]
                    for (source_arg,geo_arg) in ((7,3),(8,4))
                        a=String(pnode.args[source_arg]);b=String(node.args[geo_arg])
                        startswith(a,"\$") && startswith(b,"\$") || throw(ArgumentError("heat geometry inputs must be connected"))
                        ae=filter(e->e.target.operator==sid && e.target.port==a[2:end],candidate.connections)
                        be=filter(e->e.target.operator==geoid && e.target.port==b[2:end],candidate.connections)
                        length(ae)==length(be)==1 || throw(ArgumentError("heat geometry connection is ambiguous"))
                        left=only(ae).source;right=only(be).source
                        left.operator==right.operator && left.port==right.port || throw(ArgumentError("heat transport and balance use different geometry"))
                    end
                    for key in ("boundary_faces","boundary_kinds","periodic_pairs")
                        get(source.metadata,key,nothing)==get(geo.metadata,key,nothing) || throw(ArgumentError("heat transport topology differs from the energy equation"))
                    end
                end
            else
                throw(ArgumentError("energy boundary source must be global or cell based"))
            end
            integrated_unit=dim==0 ? spec.physical.unit : unit_multiply(spec.physical.unit,unit_power(parse_si_unit("m"),dim))
            factor=unit_conversion_factor(integrated_unit,parse_si_unit("W"));channel=Dict{String,Any}("input"=>0.0,"output"=>0.0)
            perstep=Dict{String,Any}[]
            pressure_source_gross_J=0.0
            leaf=source_kind in ("connected_output","pressure_flux","classical_heat_flux","cell_integral_boundary","kinetic_face_integral") ? (kind=:port,source_operator=sid,source_port=port,coefficient=1.0) :
                (kind=:node,reference=port,coefficient=1.0)
            for k in eachindex(widths)
                diagnostic_value=source_kind=="operator_diagnostic" ? samples[k+1].operator_traces[sid][primitive_node*"."*port] : nothing
                values=source_kind=="operator_diagnostic" ? (diagnostic_value isa Real ? [Float64(diagnostic_value)] : Float64.(vec(diagnostic_value))) :
                    source_kind=="equation_diagnostic" ? [_native_typed_component_diagnostic(candidate,samples[k+1],sid,primitive_node,port,_NATIVE_COMPONENT_DIAGNOSTIC_TYPES[(source.ast[primitive_node].op,port)])] :
                    vec(sample_source_matrix(candidate,source,samples[k+1],leaf,1,nc,spec.physical.unit))
                if source_kind in ("cell_integral_boundary","kinetic_face_integral")
                    integral=source.ast[source.root];length(integral.args)==2 || throw(ArgumentError("boundary integral operands are missing"))
                    densityarg=String(integral.args[1]);volumearg=String(integral.args[2])
                    startswith(densityarg,"\$") && startswith(volumearg,"\$") || throw(ArgumentError("boundary integral operands must be connected"))
                    densityedges=filter(e->e.target.operator==sid && e.target.port==densityarg[2:end],candidate.connections)
                    volumeedges=filter(e->e.target.operator==sid && e.target.port==volumearg[2:end],candidate.connections)
                    length(densityedges)==length(volumeedges)==1 || throw(ArgumentError("boundary integral source is ambiguous"))
                    densityref=only(densityedges).source;volumeref=only(volumeedges).source
                    densityop=candidate.operators[densityref.operator];volumeop=candidate.operators[volumeref.operator]
                    geoid=String(get(decl,"geometry_equation",""));geo=candidate.operators[geoid]
                    nodes=[(name,node) for (name,node) in geo.ast if node.op==:spatial_balance]
                    length(nodes)==1 || throw(ArgumentError("integrated boundary geometry is ambiguous"));geoname,_=only(nodes)
                    measured=Float64.(vec(samples[k+1].equation_traces[geoid][String(geoname)*".cell_measures"]));ncell=length(measured)
                    vleaf=(kind=:port,source_operator=volumeref.operator,source_port=volumeref.port,coefficient=1.0)
                    actualvol=vec(sample_source_matrix(candidate,volumeop,samples[k+1],vleaf,1,ncell,parse_si_unit("m^3")))
                    all(i->isfinite(measured[i]) && measured[i]>0 && isapprox(actualvol[i],measured[i];rtol=1e-10,atol=0),1:ncell) ||
                        throw(ArgumentError("integrated boundary volume differs from actual mesh"))
                    if source_kind=="cell_integral_boundary"
                        dleaf=(kind=:port,source_operator=densityref.operator,source_port=densityref.port,coefficient=1.0)
                        density=vec(sample_source_matrix(candidate,densityop,samples[k+1],dleaf,1,ncell,parse_si_unit("W/m^3")))
                        rawparts=density.*measured
                    else
                        densityop.kind==:ast && densityop.root!==nothing && densityop.ast[densityop.root].op==:spatial_kinetic_boundary_power ||
                            throw(ArgumentError("kinetic boundary integral does not consume the actual face-power primitive"))
                        trace=samples[k+1].operator_traces[densityref.operator];root=String(densityop.root)
                        raw=Float64.(vec(trace[root*".face_kinetic_power_out_W"]));nbr=Int.(vec(trace[root*".face_neighbor"]))
                        pairs=trace[root*".periodic_face_pairs"];periodic=Set(Int(x) for pair in pairs for x in pair)
                        length(raw)==length(nbr) && all(isfinite,raw) || throw(ArgumentError("kinetic boundary face trace is invalid"))
                        rawparts=raw[[f for f in eachindex(nbr) if nbr[f]==0 && !(f in periodic)]]
                    end
                    actual=only(values)*factor;expected=sum(rawparts;init=0.0)
                    abs(actual-expected)<=1e-10*max(abs(actual),sum(abs,rawparts),1e-12) ||
                        throw(ArgumentError("connected boundary integral differs from actual cell or face contributions"))
                    parts=rawparts.*sign
                elseif geometry===nothing
                    parts=values.*(sign*factor)
                else
                    tr=get(samples[k+1].equation_traces,geometry.id,nothing)
                    tr isa AbstractDict && haskey(tr,geometry.node*".cell_measures") || throw(ArgumentError("actual boundary geometry trace is missing"))
                    measures=Float64.(vec(tr[geometry.node*".cell_measures"]))
                    length(measures)==nc && all(x->isfinite(x)&&x>0,measures) || throw(ArgumentError("boundary geometry measures are invalid"))
                    if source_kind=="classical_heat_flux"
                        trace=get(samples[k+1].operator_traces,sid,nothing);root=String(source.root)
                        trace isa AbstractDict || throw(ArgumentError("actual classical heat trace is missing"))
                        raw=Float64.(vec(trace[root*".integrated_face_heat_rate_W"]))
                        mask=Bool.(vec(trace[root*".boundary_face_mask"]))
                        length(raw)==length(mask) && all(isfinite,raw) || throw(ArgumentError("classical heat face trace is invalid"))
                        parts=.-raw[mask]
                        volume_power=sum(values.*measures)*factor;face_power=sum(parts;init=0.0)
                        abs(volume_power-face_power)<=1e-10*max(abs(volume_power),sum(abs,parts),1e-12) ||
                            throw(ArgumentError("classical heat source and actual boundary faces differ"))
                    elseif source_kind=="pressure_flux"
                        trace=get(samples[k+1].operator_traces,sid,nothing);root=String(source.root)
                        trace isa AbstractDict || throw(ArgumentError("actual pressure-flux trace is missing"))
                        raw=Float64.(vec(trace[root*".face_pressure_power_out_W"]))
                        neighbors=Int.(vec(trace[root*".face_neighbor"]))
                        pairs=get(trace,root*".periodic_face_pairs",nothing)
                        pairs isa AbstractVector && length(raw)==length(neighbors) && all(isfinite,raw) ||
                            throw(ArgumentError("actual pressure face traces are invalid"))
                        periodic=Set(Int(x) for pair in pairs for x in pair)
                        faces=[f for f in eachindex(neighbors) if neighbors[f]==0 && !(f in periodic)]
                        signed=raw[faces].*sign
                        # The cell-integrated divergence may contain very large
                        # cancelling internal and periodic face contributions.
                        # Compare roundoff against the actual gross cell and
                        # external-face powers, not just their near-zero net.
                        cell_powers=values.*measures.*factor
                        volume_power=sum(cell_powers)
                        face_power=sum(raw[faces];init=0.0)
                        abs(volume_power-face_power)<=1e-10*max(sum(abs,cell_powers),sum(abs,raw[faces]),1e-12) ||
                            throw(ArgumentError("pressure source divergence and actual boundary faces differ"))
                        pressure_source_gross_J+=sum(abs,cell_powers)*widths[k]
                        parts=signed
                    else
                        parts=values.*measures.*(sign*factor)
                    end
                end
                accumulate_boundary_parts!(channel,parts,widths[k])
                push!(perstep,Dict("time_s"=>samples[k+1].time,"signed_into_power_W_parts"=>parts))
            end
            merge!(r,Dict{String,Any}("status"=>"computed","category"=>category,"source_kind"=>source_kind,"source_operator"=>sid,"source_port"=>port,"primitive_node"=>primitive_node,
                "target_operator"=>tid,"target_port"=>tport,"orientation"=>orientation,"basis"=>String(decl["basis"]),
                "unit"=>"J","input"=>channel["input"],"output"=>channel["output"],
                "net_outward"=>channel["output"]-channel["input"],"per_step"=>perstep))
            source_kind=="pressure_flux" && (r["pressure_source_gross_J"]=pressure_source_gross_J)
        catch err
            r["reason"]=sprint(showerror,err);push!(issues,"$id: $(r["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),
        "boundaries"=>records,"issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"explicit connected energy boundaries only; unlisted categories, material energy and full-system completeness remain unknown")
end

"""Link an explicit boundary to the actual energy-equation source contribution.

Only a unique direct source or outer term is accepted. The shared balance
checks identical signed energy on the same window; ownership and system
completeness remain unknown.
"""
function native_energy_boundary_inventory_links(candidate::Candidate,spatial::AbstractDict,boundaries::AbstractDict;
                                                tolerance::Real=1e-10,ownership=nothing,pointwise_energy=nothing,
                                                derived_balances=nothing,derived_inventories=nothing,component_energy=nothing,samples=nothing)
    records=Dict{String,Any}();issues=String[];decomposition_cache=Dict{String,Any}()
    bs=get(boundaries,"boundaries",nothing);eqs=get(spatial,"equations",nothing)
    if !(bs isa AbstractDict && eqs isa AbstractDict) || get(boundaries,"status","")!="partial"
        return Dict{String,Any}("status"=>"incomplete","links"=>records,"issues"=>["declared boundary or spatial account missing"],"full_evaluation"=>"incomplete")
    end
    energy_type=TypedPhysicalType(parse_si_unit("J"),FieldShape())
    for (id,boundary) in bs
        record=Dict{String,Any}("status"=>"incomplete");records[String(id)]=record
        try
            boundary isa AbstractDict && get(boundary,"status","")=="computed" || throw(ArgumentError("boundary is incomplete"))
            eqid=String(boundary["target_operator"]);port=String(boundary["target_port"])
            sid=String(boundary["source_operator"]);sport=String(boundary["source_port"])
            source_kind=String(get(boundary,"source_kind","connected_output"));ref=source_kind=="equation_term" ? port : "\$"*port
            if source_kind=="operator_diagnostic"
                samples isa AbstractVector && length(samples)>=2 || throw(ArgumentError("alpha boundary association needs actual trajectory samples"))
                candidates=ownership isa AbstractDict ? [(iid,r) for (iid,r) in get(ownership,"inventories",Dict())
                    if get(r,"equation","")==eqid && get(r,"status","")=="computed"] : Any[]
                dcandidates=derived_balances isa AbstractDict && get(derived_balances,"status","")=="partial" ?
                    [(iid,r) for (iid,r) in get(derived_balances,"balances",Dict()) if get(r,"equation","")==eqid && get(r,"status","")=="computed"] : Any[]
                length(candidates)+length(dcandidates)==1 || throw(ArgumentError("operator diagnostic boundary must target one actual owned energy inventory"))
                if !isempty(candidates)
                    iid,inv=only(candidates);eq=eqs[eqid]
                    actualterms=filter(t->get(t,"reference","")=="\$"*port && get(t,"source_operator","")==sid,get(eq,"source_terms",Any[]))
                    targetstate=String(inv["state_operator"])
                else
                    iid,balance=only(dcandidates);inv=get(get(derived_inventories,"inventories",Dict()),iid,nothing)
                    inv isa AbstractDict && get(inv,"status","")=="computed" || throw(ArgumentError("diagnostic derived owner is unavailable"))
                    actualterms=filter(t->get(t,"reference","")=="\$"*port && get(t,"source_operator","")==sid,get(balance,"process_terms",Any[]))
                    targetstate=String(inv["source_operator"])
                end
                length(actualterms)==1 || throw(ArgumentError("diagnostic does not belong to one actual energy source"))
                cachekey=String(iid)*"|"*String(only(actualterms)["id"])
                decomposed=get!(decomposition_cache,cachekey) do
                    native_energy_source_decomposition(candidate,samples,spatial,String(iid),String(only(actualterms)["id"]))
                end
                pieces=filter(p->get(p,"source_operator","")==sid && get(p,"diagnostic","")==sport,get(decomposed,"pieces",Any[]))
                length(pieces)==1 || throw(ArgumentError("actual alpha escape diagnostic is not one decomposed source"));piece=only(pieces)
                amount=Float64(piece["amount_J"]);incoming=Float64(boundary["input"]);outgoing=Float64(boundary["output"])
                abs((incoming-outgoing)-amount)<=tolerance*max(incoming+outgoing,abs(amount),1e-12) ||
                    throw(ArgumentError("actual alpha escape source and boundary do not balance"))
                merge!(record,Dict{String,Any}("status"=>"computed","target_equation"=>eqid,"target_state"=>targetstate,
                    "source_operator"=>sid,"source_port"=>sport,"target_port"=>port,"term_location"=>"decomposed_operator_diagnostic",
                    "term_lineage"=>String(piece["lineage"]),"term_id"=>String(piece["id"]),"boundary_signed_J"=>incoming-outgoing,
                    "inventory_signed_J"=>amount,"defect_J"=>(incoming-outgoing)-amount,"inventory_id"=>String(iid),
                    "inventory_owner"=>String(inv["owner"]),"scope"=>"actual decomposed alpha escape matched to its owned energy boundary"))
                continue
            end
            direct=haskey(eqs,eqid) ||
                (pointwise_energy isa AbstractDict && any(r->get(r,"equation","")==eqid,values(get(pointwise_energy,"inventories",Dict())))) ||
                (derived_balances isa AbstractDict && any(r->get(r,"equation","")==eqid,values(get(derived_balances,"balances",Dict())))) ||
                (component_energy isa AbstractDict && any(r->get(r,"equation","")==eqid,values(get(component_energy,"components",Dict()))))
            if !direct
                samples isa AbstractVector && length(samples)>=2 || throw(ArgumentError("nested boundary needs actual trajectory samples"))
                contract=native_system_energy_contract(candidate)
                contract isa AbstractDict || throw(ArgumentError("nested boundary requires an explicit system contract"))
                specs=get(contract,"source_decompositions",nothing)
                specs isa AbstractVector || throw(ArgumentError("nested boundary requires declared source decompositions"))
                candidates=Dict{String,Any}()
                for declaration in specs
                    declaration isa AbstractDict || throw(ArgumentError("invalid source decomposition declaration"))
                    iid=String(get(declaration,"inventory",""));termid=String(get(declaration,"term",""))
                    cachekey=iid*"|"*termid
                    decomposition=get!(decomposition_cache,cachekey) do
                        native_energy_source_decomposition(candidate,samples,spatial,iid,termid)
                    end
                    for piece in decomposition["pieces"]
                        get(piece,"kind","")=="port" && get(piece,"source_operator","")==sid &&
                            get(piece,"source_port","")==sport && isempty(String(get(piece,"diagnostic",""))) || continue
                        key=iid*"|"*String(piece["id"]);haskey(candidates,key) && throw(ArgumentError("nested boundary source is duplicated"))
                        candidates[key]=Dict("inventory"=>iid,"equation"=>decomposition["equation"],"piece"=>piece)
                    end
                end
                length(candidates)==1 || throw(ArgumentError("nested boundary must match one actual decomposed source"))
                selected=only(values(candidates));piece=selected["piece"];iid=String(selected["inventory"])
                rows=get(boundary,"per_step",nothing);rates=piece["rates_W"]
                rows isa AbstractVector && length(rows)==length(rates)==length(samples)-1 || throw(ArgumentError("nested boundary samples differ"))
                for k in eachindex(rates)
                    parts=Float64.(rows[k]["signed_into_power_W_parts"]);actual=Float64(rates[k]);measured=sum(parts)
                    all(isfinite,parts) && isfinite(actual) && abs(actual-measured)<=tolerance*max(abs(actual),sum(abs,parts),1e-12) ||
                        throw(ArgumentError("nested boundary differs from the actual decomposed contribution"))
                end
                inv=haskey(get(get(spatial,"spatial_energy_inventories",Dict()),"inventories",Dict()),iid) ?
                    spatial["spatial_energy_inventories"]["inventories"][iid] :
                    haskey(get(get(spatial,"pointwise_energy_inventories",Dict()),"inventories",Dict()),iid) ?
                    spatial["pointwise_energy_inventories"]["inventories"][iid] :
                    get(get(get(spatial,"derived_energy_inventories",Dict()),"inventories",Dict()),iid,nothing)
                inv isa AbstractDict && get(inv,"status","")=="computed" || throw(ArgumentError("nested boundary inventory owner is missing"))
                amount=Float64(piece["amount_J"]);incoming=Float64(boundary["input"]);outgoing=Float64(boundary["output"])
                merge!(record,Dict{String,Any}("status"=>"computed","target_equation"=>String(selected["equation"]),
                    "source_operator"=>sid,"source_port"=>sport,"target_port"=>port,"term_location"=>"decomposed_nested_source",
                    "term_lineage"=>String(piece["lineage"]),"term_id"=>String(piece["id"]),"boundary_signed_J"=>incoming-outgoing,
                    "inventory_signed_J"=>amount,"defect_J"=>(incoming-outgoing)-amount,"inventory_id"=>iid,
                    "inventory_owner"=>String(inv["owner"]),"scope"=>"actual nested source and each measured boundary step"))
                continue
            end
            match(term)=get(term,"reference","")==ref &&
                get(term,"source_operator","")==sid && get(term,"source_port","")==sport
            owned=nothing;target_state="";target_inventory_source=""
            if haskey(eqs,eqid)
                eq=eqs[eqid];get(eq,"status","")=="computed" || throw(ArgumentError("target spatial balance is incomplete"))
                target_state=String(eq["state_operator"])
                if ownership!==nothing
                    ownership isa AbstractDict && get(ownership,"status","")=="partial" || throw(ArgumentError("declared energy ownership is incomplete"))
                    candidates=[(oid,r) for (oid,r) in get(ownership,"inventories",Dict()) if get(r,"equation","")==eqid && get(r,"status","")=="computed"]
                    length(candidates)==1 || throw(ArgumentError("boundary target must have one declared owned energy inventory"))
                    owned=only(candidates);String(owned[2]["state_operator"])==target_state || throw(ArgumentError("owned inventory state differs from target"))
                end
                state=candidate.operators[target_state];dim=Int(eq["spatial_dimension"])
                invunit=unit_multiply(state.outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim))
                factor=unit_conversion_factor(invunit,parse_si_unit("J"))
                components=eq["components"];length(components)==1 || throw(ArgumentError("energy inventory must have one scalar component"))
                inner=filter(match,get(eq,"source_terms",Any[]));outer=filter(match,get(eq,"outer_terms",Any[]))
                length(inner)+length(outer)==1 || throw(ArgumentError("boundary must match exactly one actual additive inventory contribution"))
                if !isempty(inner)
                    term=only(inner);amount=Float64(only(term["integrated_components"]))*factor;location="source"
                else
                    term=only(outer);amount=Float64(only(term["signed_inventory_components"]))*factor;location="outer_residual"
                end
            elseif pointwise_energy isa AbstractDict && get(pointwise_energy,"status","")=="partial" &&
                   any(r->get(r,"equation","")==eqid && get(r,"status","")=="computed",values(get(pointwise_energy,"inventories",Dict())))
                candidates=[(iid,r) for (iid,r) in get(pointwise_energy,"inventories",Dict()) if get(r,"equation","")==eqid && get(r,"status","")=="computed"]
                length(candidates)==1 || throw(ArgumentError("pointwise boundary target must have one owned energy inventory"))
                iid,inv=only(candidates);target_state=String(inv["state_operator"])
                terms=filter(match,get(inv,"process_terms",Any[]));length(terms)==1 || throw(ArgumentError("boundary must match one actual pointwise energy source"))
                term=only(terms);amount=Float64(term["amount_J"]);location="pointwise_source";owned=(iid,inv)
            else
                derived_candidates=derived_balances isa AbstractDict && get(derived_balances,"status","")=="partial" ?
                    [(iid,r) for (iid,r) in get(derived_balances,"balances",Dict()) if get(r,"equation","")==eqid && get(r,"status","")=="computed"] : Any[]
                component_candidates=component_energy isa AbstractDict && get(component_energy,"status","")=="partial" ?
                    [(iid,r) for (iid,r) in get(component_energy,"components",Dict()) if get(r,"equation","")==eqid && get(r,"status","")=="computed"] : Any[]
                length(derived_candidates)+length(component_candidates)==1 || throw(ArgumentError("boundary target needs exactly one declared energy balance"))
                if !isempty(derived_candidates)
                    derived_inventories isa AbstractDict && get(derived_inventories,"status","")=="partial" || throw(ArgumentError("derived energy inventory is incomplete"))
                    iid,derived=only(derived_candidates);inv=get(get(derived_inventories,"inventories",Dict()),iid,nothing)
                    inv isa AbstractDict && get(inv,"status","")=="computed" && get(inv,"owner",nothing)==get(derived,"owner",nothing) ||
                        throw(ArgumentError("derived energy owner is missing or inconsistent"))
                    terms=filter(match,get(derived,"process_terms",Any[]));length(terms)==1 || throw(ArgumentError("boundary must match one actual derived process"))
                    term=only(terms);amount=Float64(derived["signed_processes_J"][term["id"]]);location="derived_process"
                    owned=(iid,inv);target_inventory_source=String(inv["source_operator"])
                else
                    source_kind=="equation_diagnostic" || throw(ArgumentError("component boundary needs a typed equation diagnostic"))
                    iid,component=only(component_candidates)
                    String(get(boundary,"primitive_node",""))==String(component["primitive_node"]) || throw(ArgumentError("component boundary primitive differs"))
                    terms=filter(t->get(t,"diagnostic","")==sport && get(t,"category","")==String(boundary["category"])*"_boundary",get(component,"processes",Any[]))
                    length(terms)==1 || throw(ArgumentError("boundary must match one declared typed component process"))
                    source_term=only(terms);term=Dict("lineage"=>String(source_term["diagnostic"]))
                    amount=Float64(component["signed_processes_J"][source_term["id"]]);location="component_process"
                    owned=(iid,component);target_inventory_source=String(component["equation"])
                end
            end
            incoming=Float64(boundary["input"]);outgoing=Float64(boundary["output"])
            all(isfinite,(amount,incoming,outgoing)) && incoming>=0 && outgoing>=0 || throw(ArgumentError("boundary link contains invalid energy"))
            contributions=Dict{String,TypedPhysicalValue}("boundary"=>TypedPhysicalValue(incoming-outgoing,energy_type),
                "inventory_source"=>TypedPhysicalValue(-amount,energy_type))
            # Pressure divergence is verified cell-by-cell against its actual
            # faces above. Its global sum can cancel large internal transfers;
            # use that same measured gross amount only for this roundoff check.
            pressure_gross=get(boundary,"source_kind","")=="pressure_flux" ? Float64(get(boundary,"pressure_source_gross_J",0.0)) : 0.0
            isfinite(pressure_gross) && pressure_gross>=0 || throw(ArgumentError("invalid actual pressure-source gross amount"))
            balance_scale=max(incoming+outgoing,abs(amount),pressure_gross,1e-12)
            b=independent_balance(TypedPhysicalValue(0.0,energy_type),TypedPhysicalValue(0.0,energy_type),contributions;
                required=["boundary","inventory_source"],scale=balance_scale,tolerance=tolerance)
            b.status=="within_tolerance" || throw(ArgumentError("declared boundary and actual inventory source do not balance"))
            merge!(record,Dict{String,Any}("status"=>"computed","target_equation"=>eqid,"target_state"=>target_state,
                "source_operator"=>sid,"source_port"=>sport,"target_port"=>port,"term_location"=>location,
                "term_lineage"=>String(term["lineage"]),"boundary_signed_J"=>incoming-outgoing,
                "inventory_signed_J"=>amount,"defect_J"=>b.defect,"relative_defect"=>b.relative_defect,"comparison_scale_J"=>balance_scale,
                "scope"=>"one declared boundary matched to one actual additive energy contribution; ownership not established"))
            if owned!==nothing
                record["inventory_id"]=String(owned[1]);record["inventory_owner"]=String(owned[2]["owner"])
                isempty(target_inventory_source) || (record["target_inventory_source_operator"]=target_inventory_source)
                record["scope"]="one declared boundary matched to one explicitly owned energy contribution; full-system ownership unknown"
            end
        catch err
            record["status"]="incomplete";record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),"links"=>records,
        "decomposition_cache"=>decomposition_cache,
        "issues"=>issues,"full_evaluation"=>"incomplete","scope"=>"declared boundary-to-inventory links only; no complete energy ledger")
end
