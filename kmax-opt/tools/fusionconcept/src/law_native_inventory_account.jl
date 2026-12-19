"""Read inventory declarations from the actual declaring equation metadata."""
function native_inventory_declarations(candidate::Candidate)
    declarations=Dict{String,Any}()
    for (id,op) in candidate.operators
        haskey(op.metadata,"native_inventory") || continue
        op.kind==:equation || throw(ArgumentError("native inventory must be declared by its equation"))
        raw=op.metadata["native_inventory"];raw isa AbstractDict || throw(ArgumentError("native inventory metadata must be a table"))
        haskey(raw,"equation") && String(raw["equation"])!=id && throw(ArgumentError("inventory equation differs from its declaring operator"))
        declarations[id]=merge(Dict{String,Any}(String(k)=>v for (k,v) in raw),Dict("equation"=>id))
    end
    declarations
end

"""Integrate classified sources of actual spatial material states.

This reports the actual signed, per-cell source terms and their initial/final
inventory. It does not establish open-face energy, reaction energy, motion, or
an overall material/energy system. Each source classification must match the
equation's actual connected expression and each accepted sample.
"""
function native_spatial_material_source_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},
                                               spatial::AbstractDict,declarations::AbstractDict)
    records=Dict{String,Any}();issues=String[];widths=diff(Float64[s.time for s in samples])
    isempty(widths) && throw(ArgumentError("spatial material source report needs accepted steps"))
    all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("spatial material sample times are invalid"))
    owners=String[];states=String[]
    for (rawid,d) in declarations
        id=String(rawid);r=Dict{String,Any}("status"=>"incomplete");records[id]=r
        try
            all(k->get(d,k,nothing) isa AbstractString && !isempty(strip(d[k])) && lowercase(strip(d[k]))!="unknown",
                ("equation","owner","basis","quantity","unit","species")) || throw(ArgumentError("spatial material inventory declaration is incomplete"))
            eqid=String(d["equation"]);op=candidate.operators[eqid];eq=get(spatial["equations"],eqid,nothing)
            eq isa AbstractDict && get(eq,"status","")=="computed" && get(eq,"cell_measure_mode","") in ("fixed","changing") ||
                throw(ArgumentError("actual spatial material balance or geometry is incomplete"))
            owner=String(d["owner"]);owner in owners && throw(ArgumentError("material owner is repeated"));push!(owners,owner)
            stateid=String(eq["state_operator"]);stateid in states && throw(ArgumentError("material state is owned twice"));push!(states,stateid)
            state=candidate.operators[stateid];shape=state.outputs["value"].type.physical.shape
            shape.location==:cells && isempty(shape.component_extents) || throw(ArgumentError("spatial material state must be scalar cells"))
            q=String(d["quantity"]);q in ("number","mass") || throw(ArgumentError("material quantity must be number or mass"))
            amountunit=q=="number" ? parse_si_unit("1") : parse_si_unit("kg")
            unit_conversion_factor(parse_si_unit(String(d["unit"])),amountunit)
            dim=Int(eq["spatial_dimension"]);factor=unit_conversion_factor(unit_multiply(state.outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim)),parse_si_unit(String(d["unit"])))
            sourceunit=unit_divide(state.outputs["value"].type.physical.unit,parse_si_unit("s"))
            nodeid=String(eq["primitive_node"]);node=op.ast[nodeid];leaves=equation_source_leaves(candidate,op,String(node.args[8]))
            rawclasses=get(d,"source_classifications",nothing);rawclasses isa AbstractVector || throw(ArgumentError("material source classifications are missing"))
            classes=Dict{String,Any}()
            for c in rawclasses
                c isa AbstractDict || throw(ArgumentError("material source classification is invalid"))
                all(k->get(c,k,nothing) isa AbstractString && !isempty(strip(c[k])),("lineage","source_operator","source_port","category","process","basis")) ||
                    throw(ArgumentError("material source classification lacks its actual identity or basis"))
                get(c,"coefficient",nothing) isa Real && isfinite(c["coefficient"]) || throw(ArgumentError("material source coefficient is invalid"))
                c["category"] in ("material_boundary","reaction","internal_exchange","other") || throw(ArgumentError("material source category is invalid"))
                line=String(c["lineage"]);haskey(classes,line) && throw(ArgumentError("material source lineage is repeated"));classes[line]=c
            end
            Set(keys(classes))==Set(l.trail for l in leaves) || throw(ArgumentError("classifications do not cover actual spatial material sources"))
            for step in eq["process_steps"], rates in values(get(step,"outer_rates",Dict()))
                all(iszero,rates) || throw(ArgumentError("nonzero outer material terms need a separate explicit accounting adapter"))
            end
            classified=Dict{String,Any}[];signed=Dict{String,Float64}();totals=Dict{String,Any}()
            for leaf in leaves
                c=classes[leaf.trail]
                String(c["source_operator"])==leaf.source_operator && String(c["source_port"])==leaf.source_port &&
                    isapprox(Float64(c["coefficient"]),leaf.coefficient;rtol=1e-12,atol=0) || throw(ArgumentError("material source does not match the actual expression"))
                incoming=0.0;outgoing=0.0
                for k in eachindex(widths)
                    sample=samples[k+1];vol=Float64.(vec(sample.equation_traces[eqid][nodeid*".cell_measures"]))
                    flux=vec(sample_source_matrix(candidate,op,sample,leaf,1,length(vol),sourceunit))
                    all(isfinite,flux) && all(v->isfinite(v)&&v>0,vol) || throw(ArgumentError("material source samples are invalid"))
                    incoming+=sum(max(x,0.0)*v for (x,v) in zip(flux,vol))*widths[k]*factor
                    outgoing+=sum(max(-x,0.0)*v for (x,v) in zip(flux,vol))*widths[k]*factor
                end
                measured=Float64(only(only(filter(t->get(t,"lineage","")==leaf.trail,eq["source_terms"]))["integrated_components"]))*factor
                isapprox(incoming-outgoing,measured;rtol=1e-10,atol=1e-12*max(incoming,outgoing,1.0)) ||
                    throw(ArgumentError("material source decomposition differs from actual spatial integration"))
                signed[leaf.id]=measured;category=String(c["category"])
                sumrow=get!(totals,category,Dict{String,Float64}("in"=>0.0,"out"=>0.0));sumrow["in"]+=incoming;sumrow["out"]+=outgoing
                push!(classified,Dict{String,Any}("lineage"=>leaf.trail,"source_operator"=>leaf.source_operator,"source_port"=>leaf.source_port,
                    "coefficient"=>leaf.coefficient,"category"=>category,"process"=>String(c["process"]),"basis"=>String(c["basis"]),"in"=>incoming,"out"=>outgoing))
            end
            component=only(eq["components"])
            merge!(r,Dict{String,Any}("status"=>"computed","equation"=>eqid,"geometry_equation"=>eqid,"state_operator"=>stateid,
                "owner"=>owner,"quantity"=>q,"unit"=>String(d["unit"]),"species"=>String(d["species"]),"basis"=>String(d["basis"]),
                "initial"=>Float64(component["initial"])*factor,"final"=>Float64(component["final"])*factor,
                "signed_sources"=>signed,"physical_source_categories"=>"declared","declared_source_classifications"=>classified,
                "category_totals"=>totals,"defect"=>Float64(component["defect"])*factor))
        catch err
            r["reason"]=sprint(showerror,err);push!(issues,"$id: $(r["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records)||!isempty(issues) ? "incomplete" : "partial"),"inventories"=>records,
        "issues"=>issues,"full_evaluation"=>"incomplete","scope"=>"actual spatial material sources on the sampled mesh; face and energy associations remain separate")
end

"""Rebuild both material adapters from actual samples without duplicate ownership."""
function native_rebuild_material_account(candidate::Candidate,samples::AbstractVector{<:Evaluation})
    point=native_inventory_declarations(candidate);spatial=native_spatial_material_source_declarations(candidate)
    isempty(intersect(Set(keys(point)),Set(keys(spatial)))) || throw(ArgumentError("material inventory ids overlap"))
    parts=Dict{String,Any}[]
    isempty(point) || push!(parts,native_declared_inventory_report(candidate,samples,point))
    isempty(spatial) || push!(parts,native_spatial_material_source_report(candidate,samples,native_spatial_balance_report(candidate,samples),spatial))
    all(p->get(p,"status","")=="partial",parts) || throw(ArgumentError("actual material account is incomplete"))
    combined=Dict{String,Any}()
    for p in parts;merge!(combined,p["inventories"]);end
    owners=String[String(r["owner"]) for r in values(combined)]
    states=String[String(r["state_operator"]) for r in values(combined)]
    length(unique(owners))==length(owners) && length(unique(states))==length(states) ||
        throw(ArgumentError("material inventory owner or state is repeated across adapters"))
    Dict{String,Any}("status"=>(isempty(combined) ? "incomplete" : "partial"),"inventories"=>combined,
        "scope"=>"actual declared pointwise and spatial material sources; faces and energy remain separate")
end

"""Verify declared aggregate material views against actual component states.

Every compared value comes from the same accepted state and typed cell space.
An aggregate view is not an additional physical inventory or an inferred
species; the components and model basis must be explicitly declared.
"""
function native_material_aggregate_view_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},material::AbstractDict;
                                               tolerance::Real=1e-3)
    isfinite(tolerance) && 0<tolerance<=1e-2 || throw(ArgumentError("material aggregate tolerance is invalid"))
    records=Dict{String,Any}();issues=String[]
    function connected(op,ref)
        startswith(ref,"\$") || throw(ArgumentError("aggregate geometry must use connected ports"))
        edges=filter(e->e.target.operator==op.id && e.target.port==ref[2:end],candidate.connections)
        length(edges)==1 || throw(ArgumentError("aggregate geometry connection is ambiguous"));only(edges).source
    end
    for (eqid,op) in candidate.operators
        haskey(op.metadata,"native_material_aggregate_view") || continue
        record=Dict{String,Any}("status"=>"incomplete");records[eqid]=record
        try
            spec=op.metadata["native_material_aggregate_view"];spec isa AbstractDict || throw(ArgumentError("aggregate declaration must be a table"))
            basis=get(spec,"basis",nothing);basis isa AbstractString && !isempty(strip(basis)) && lowercase(strip(basis))!="unknown" ||
                throw(ArgumentError("aggregate view needs an explicit physical basis"))
            ids=get(spec,"components",nothing);ids isa AbstractVector && length(ids)>=2 && all(x->x isa AbstractString && !isempty(x),ids) &&
                length(unique(ids))==length(ids) || throw(ArgumentError("aggregate view needs distinct actual component inventories"))
            weights=get(spec,"coefficients",ones(length(ids)))
            weights isa AbstractVector && length(weights)==length(ids) && all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>0,weights) ||
                throw(ArgumentError("aggregate view coefficients must be explicit positive finite values"))
            all(id->haskey(material["inventories"],id),ids) || throw(ArgumentError("aggregate view component inventory is missing"))
            nodes=[(name,node) for (name,node) in op.ast if node.op==:spatial_balance]
            length(nodes)==1 || throw(ArgumentError("aggregate view needs one actual spatial equation"));name,node=only(nodes)
            state=connected(op,String(node.args[1]));state.port=="value" || throw(ArgumentError("aggregate field is not a state value"))
            stateop=candidate.operators[state.operator];stateop.kind==:state || throw(ArgumentError("aggregate field is not an actual state"))
            typ=stateop.outputs["value"].type.physical;shape=typ.shape
            shape.location==:cells && isempty(shape.component_extents) || throw(ArgumentError("aggregate view requires scalar cell states"))
            members=Any[]
            for (id,weight) in zip(ids,weights)
                inv=material["inventories"][id];get(inv,"status","")=="computed" && get(inv,"quantity","")=="number" ||
                    throw(ArgumentError("aggregate component is not an actual particle inventory"))
                sid=String(inv["state_operator"]);sid!=state.operator || throw(ArgumentError("aggregate state cannot own itself as a component"))
                sop=candidate.operators[sid];st=sop.outputs["value"].type.physical
                st.shape.location==shape.location && st.shape.space==shape.space &&
                    st.shape.component_extents==shape.component_extents && st.shape.spatial_extents==shape.spatial_extents ||
                    throw(ArgumentError("aggregate and component state spaces differ"))
                factor=unit_conversion_factor(st.unit,typ.unit)
                geoid=String(inv["geometry_equation"]);geo=candidate.operators[geoid]
                gn=[(n,x) for (n,x) in geo.ast if x.op==:spatial_balance];length(gn)==1 || throw(ArgumentError("component geometry is ambiguous"))
                gname,gnode=only(gn)
                for pos in (3,4)
                    a=connected(op,String(node.args[pos]));b=connected(geo,String(gnode.args[pos]))
                    a.operator==b.operator && a.port==b.port || throw(ArgumentError("aggregate and component geometry connections differ"))
                end
                # Face flux diagnostics are evaluated in the spatial
                # equation's field input unit, which can differ from the
                # connected state's declared unit. Convert that trace from
                # its own equation input, not from the state vector unit.
                equation=candidate.operators[String(inv["equation"])]
                enodes=[x for x in values(equation.ast) if x.op==:spatial_balance]
                length(enodes)==1 || throw(ArgumentError("aggregate component lacks an actual spatial transport equation"))
                aggregate_port=String(node.args[1]);component_port=String(only(enodes).args[1])
                startswith(aggregate_port,"\$") && startswith(component_port,"\$") ||
                    throw(ArgumentError("aggregate field inputs must be connected ports"))
                fluxfactor=unit_conversion_factor(equation.inputs[component_port[2:end]].physical.unit,
                    op.inputs[aggregate_port[2:end]].physical.unit)*Float64(weight)
                push!(members,(state=sid,equation=String(inv["equation"]),geometry=geoid,node=gname,
                    factor=factor*Float64(weight),fluxfactor=fluxfactor,weight=Float64(weight)))
            end
            worst=0.0;per_sample=Dict{String,Any}[]
            for sample in samples
                ablock=only(filter(b->b.operator_id==state.operator,sample.state_index.blocks));actual=Float64.(sample.y[ablock.value_range])
                avol=Float64.(vec(sample.equation_traces[eqid][name*".cell_measures"]));components=Vector{Vector{Float64}}()
                for member in members
                    block=only(filter(b->b.operator_id==member.state,sample.state_index.blocks))
                    push!(components,Float64.(sample.y[block.value_range]).*member.factor)
                    vol=Float64.(vec(sample.equation_traces[member.geometry][member.node*".cell_measures"]))
                    length(vol)==length(avol) && all(i->isfinite(avol[i]) && avol[i]>0 && isapprox(avol[i],vol[i];rtol=1e-12,atol=0),eachindex(avol)) ||
                        throw(ArgumentError("aggregate and component geometry traces differ"))
                end
                all(v->length(v)==length(actual) && all(isfinite,v),components) && all(isfinite,actual) || throw(ArgumentError("aggregate state values are invalid"))
                sample_worst=0.0
                for i in eachindex(actual)
                    expected=sum(v[i] for v in components);scale=max(abs(actual[i]),sum(abs(v[i]) for v in components),1e-300)
                    sample_worst=max(sample_worst,abs(actual[i]-expected)/scale)
                end
                if sample.time>first(samples).time
                    rateunit=unit_divide(typ.unit,parse_si_unit("s"))
                    function actual_source(eq,primitive)
                        root=String(primitive.args[8]);leaves=equation_source_leaves(candidate,eq,root)
                        sum((vec(sample_source_matrix(candidate,eq,sample,l,1,length(actual),rateunit)) for l in leaves);init=zeros(length(actual)))
                    end
                    aggregate_source=actual_source(op,node);component_sources=Vector{Vector{Float64}}()
                    for member in members
                        eq=candidate.operators[member.equation]
                        spatial=[x for x in values(eq.ast) if x.op==:spatial_balance]
                        length(spatial)==1 || throw(ArgumentError("aggregate component lacks an actual spatial source equation"))
                        push!(component_sources,actual_source(eq,only(spatial)).*member.weight)
                    end
                    for i in eachindex(aggregate_source)
                        expected=sum(v[i] for v in component_sources)
                        scale=max(abs(aggregate_source[i]),sum(abs(v[i]) for v in component_sources),1e-300)
                        sample_worst=max(sample_worst,abs(aggregate_source[i]-expected)/scale)
                    end
                    for suffix in ("face_flux_integrals","relative_advection_flux_integrals")
                        aggregate_flux=Float64.(vec(sample.equation_traces[eqid][name*"."*suffix]));component_flux=Vector{Vector{Float64}}()
                        for member in members
                            eq=candidate.operators[member.equation]
                            spatial=[n for (n,x) in eq.ast if x.op==:spatial_balance]
                            length(spatial)==1 || throw(ArgumentError("aggregate component lacks an actual spatial transport equation"))
                            trace=get(sample.equation_traces,member.equation,Dict());key=only(spatial)*"."*suffix
                            haskey(trace,key) || throw(ArgumentError("aggregate component face flux is missing"))
                            flux=Float64.(vec(trace[key])).*member.fluxfactor
                            length(flux)==length(aggregate_flux) && all(isfinite,flux) || throw(ArgumentError("aggregate component face flux is invalid"))
                            push!(component_flux,flux)
                        end
                        for i in eachindex(aggregate_flux)
                            expected=sum(v[i] for v in component_flux)
                            scale=max(abs(aggregate_flux[i]),sum(abs(v[i]) for v in component_flux),1e-300)
                            sample_worst=max(sample_worst,abs(aggregate_flux[i]-expected)/scale)
                        end
                    end
                end
                worst=max(worst,sample_worst);push!(per_sample,Dict("time_s"=>sample.time,"maximum_relative_difference"=>sample_worst))
            end
            merge!(record,Dict{String,Any}("state_operator"=>state.operator,"components"=>String.(ids),
                "coefficients"=>Float64.(weights),"maximum_relative_difference"=>worst,"samples"=>per_sample,"basis"=>String(basis),
                "counted_as_inventory"=>any(r->get(r,"state_operator","")==state.operator,values(material["inventories"]))))
            worst<=tolerance || throw(ArgumentError("aggregate view differs from its declared components at an actual cell or step"))
            record["status"]="computed"
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$eqid: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "partial" : "incomplete"),
        "views"=>records,"issues"=>issues,"scope"=>"actual state samples and declared aggregate components only")
end

"""Integrate explicitly declared cell-state inventories on the actual mesh.

Declarations supply the state equation, a geometry-bearing spatial equation,
quantity, unit, owner and physical basis. Typed space and extents must agree;
the owner cannot be reused. Source categories remain unknown. This is a
bounded inventory balance, not a complete material or energy system ledger.
"""
function native_declared_inventory_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},declarations::AbstractDict;
                                          tolerance::Real=1e-2,pointwise=nothing)
    pointwise===nothing && (pointwise=native_pointwise_balance_report(candidate,samples;tolerance=tolerance))
    pointwise isa AbstractDict && get(pointwise,"equations",nothing) isa AbstractDict || throw(ArgumentError("pointwise balance data are unavailable"))
    owners=Dict{String,Int}();states=Dict{String,Int}()
    for decl in values(declarations)
        decl isa AbstractDict || continue
        owner=String(get(decl,"owner",""));isempty(owner) || (owners[owner]=get(owners,owner,0)+1)
        eq=String(get(decl,"equation",""))
        if haskey(pointwise["equations"],eq)
            state=String(pointwise["equations"][eq]["state_operator"]);states[state]=get(states,state,0)+1
        end
    end
    results=Dict{String,Any}();issues=String[]
    for (rawid,decl) in declarations
        id=String(rawid);record=Dict{String,Any}("status"=>"incomplete");results[id]=record
        try
            decl isa AbstractDict || throw(ArgumentError("inventory declaration must be a table"))
            required=("equation","geometry_equation","quantity","unit","owner","basis")
            all(k->haskey(decl,k) && decl[k] isa AbstractString && !isempty(strip(decl[k])),required) ||
                throw(ArgumentError("inventory declaration requires equation, geometry, quantity, unit, owner and basis"))
            owner=String(decl["owner"]);owners[owner]==1 || throw(ArgumentError("inventory owner is repeated"))
            eqid=String(decl["equation"]);geoid=String(decl["geometry_equation"])
            haskey(pointwise["equations"],eqid) || throw(ArgumentError("declared pointwise equation is absent"))
            account=pointwise["equations"][eqid];account["status"]=="computed" || throw(ArgumentError("declared pointwise balance is incomplete"))
            states[account["state_operator"]]==1 || throw(ArgumentError("same state is claimed by multiple inventories"))
            state=candidate.operators[account["state_operator"]];shape=state.outputs["value"].type.physical.shape
            shape.location==:cells && isempty(shape.component_extents) || throw(ArgumentError("inventory requires a scalar cell field"))
            haskey(candidate.operators,geoid) || throw(ArgumentError("geometry equation is absent"))
            geo=candidate.operators[geoid];nodes=[(name,node) for (name,node) in geo.ast if node.op==:spatial_balance]
            geo.kind==:equation && length(nodes)==1 || throw(ArgumentError("geometry requires one connected spatial balance"))
            name,node=only(nodes);length(node.args)>=3 && startswith(node.args[1],"\$") && startswith(node.args[3],"\$") ||
                throw(ArgumentError("geometry must use explicit connected field and coordinates"))
            fport=node.args[1][2:end];cport=node.args[3][2:end]
            fshape=geo.inputs[fport].physical.shape;coords=geo.inputs[cport].physical.shape
            fshape.location==:cells && fshape.space==shape.space && fshape.spatial_extents==shape.spatial_extents ||
                throw(ArgumentError("inventory and geometry do not share a typed cell space"))
            coords.location==:vertices && coords.space==shape.space && length(coords.component_extents)==1 &&
                coords.component_extents[1] in (2,3) || throw(ArgumentError("geometry coordinate space or dimension is invalid"))
            for port in (fport,cport)
                count(e->e.target.operator==geoid && e.target.port==port,candidate.connections)==1 ||
                    throw(ArgumentError("geometry port requires one actual connection"))
            end
            dim=coords.component_extents[1];n=length(account["points"]);measures=Vector{Vector{Float64}}();measure_rates=Vector{Vector{Float64}}()
            for sample in samples
                tr=get(sample.equation_traces,geoid,nothing);tr isa AbstractDict || throw(ArgumentError("geometry trace missing"))
                v=Float64.(vec(tr[name*".cell_measures"]));dv=Float64.(vec(tr[name*".cell_measure_rate"]))
                length(v)==n && length(dv)==n && all(x->isfinite(x)&&x>0,v) && all(isfinite,dv) ||
                    throw(ArgumentError("invalid cell geometry or measure rate"))
                push!(measures,v);push!(measure_rates,dv)
            end
            changing=any(any(!iszero,x) for x in measure_rates) || any(v->v!=first(measures),measures)
            geometry_term=nothing;geometry_record=nothing
            spec=get(candidate.operators[eqid].metadata,"native_moving_inventory_geometry",nothing)
            if changing || spec!==nothing
                spec isa AbstractDict && get(spec,"geometry_equation","")==geoid && get(spec,"state_operator","")==state.id &&
                    get(spec,"transport_assumption","")=="no flux relative to the moving cell" &&
                    get(spec,"basis",nothing) isa AbstractString && !isempty(strip(spec["basis"])) ||
                    throw(ArgumentError("moving pointwise inventory lacks its actual geometric transport declaration"))
                dilutionid=String(get(spec,"dilution_operator",""));haskey(candidate.operators,dilutionid) ||
                    throw(ArgumentError("moving dilution operator is absent"))
                dilution=candidate.operators[dilutionid]
                temporal=get(spec,"temporal_scheme","")=="implicit_euler_previous_density"
                expected_args=temporal ? ["previous_density","\$relative_rate"] : ["\$density","\$relative_rate"]
                dilution.kind==:ast && dilution.root!==nothing && dilution.ast[dilution.root].op==:multiply &&
                    dilution.ast[dilution.root].args==expected_args ||
                    throw(ArgumentError("moving dilution must be the actual density-times-relative-rate product"))
                function connected(owner,port)
                    rows=filter(e->e.target.operator==owner && e.target.port==port,candidate.connections)
                    length(rows)==1 || throw(ArgumentError("moving geometry connection is absent or ambiguous"));only(rows).source
                end
                density=connected(dilutionid,"density");density.operator==state.id && density.port=="value" ||
                    throw(ArgumentError("moving dilution does not use the owned state"))
                if temporal
                    haskey(dilution.ast,"previous_density") && haskey(dilution.ast,"density_change") &&
                        dilution.ast["previous_density"].op==:subtract && dilution.ast["previous_density"].args==["\$density","density_change"] &&
                        dilution.ast["density_change"].op==:multiply && dilution.ast["density_change"].args==["\$dt","\$density_rate"] ||
                        throw(ArgumentError("moving dilution does not reconstruct the actual previous density"))
                    dr=connected(dilutionid,"density_rate");dr.operator==state.id && dr.port=="rate" ||
                        throw(ArgumentError("moving dilution does not use the actual state rate"))
                    dtref=connected(dilutionid,"dt");dtref.operator*"."*dtref.port==String(get(spec,"step_source","")) ||
                        throw(ArgumentError("moving dilution step does not match its declaration"))
                end
                rel=connected(dilutionid,"relative_rate");relative=candidate.operators[rel.operator]
                expected_relative=temporal ? ["\$coordinates","\$connectivity","\$mesh_velocity","\$r4_implicit_dt"] :
                                             ["\$coordinates","\$connectivity","\$mesh_velocity"]
                rel.port=="value" && relative.kind==:ast && relative.root!==nothing && relative.ast[relative.root].op==:spatial_relative_measure_rate &&
                    relative.ast[relative.root].args==expected_relative ||
                    throw(ArgumentError("moving dilution lacks the actual mesh relative measure rate"))
                if temporal
                    relstep=connected(relative.id,"r4_implicit_dt");dtref=connected(dilutionid,"dt")
                    relstep.operator==dtref.operator && relstep.port==dtref.port || throw(ArgumentError("moving geometry and dilution use different steps"))
                end
                for (i,p) in ((3,"coordinates"),(4,"connectivity"),(6,"mesh_velocity"))
                    ref=String(node.args[i]);startswith(ref,"\$") || throw(ArgumentError("geometry uses a nonconnected input"))
                    a=connected(geoid,ref[2:end]);b=connected(relative.id,p)
                    a.operator==b.operator && a.port==b.port || throw(ArgumentError("moving rate and inventory geometry sources differ"))
                end
                coordinates_source=connected(relative.id,"coordinates");velocity_source=connected(relative.id,"mesh_velocity")
                coordinates_source.port=="value" && velocity_source.port=="rate" && coordinates_source.operator==velocity_source.operator &&
                    candidate.operators[coordinates_source.operator].kind==:state ||
                    throw(ArgumentError("moving mesh velocity is not the actual position-state rate"))
                matched=filter(t->get(t,"source_operator","")==dilutionid && get(t,"source_port","")=="value" &&
                    get(t,"coefficient",0)==-1.0,account["source_terms"])
                length(matched)==1 || throw(ArgumentError("moving dilution is not one negative actual source"))
                geometry_term=String(only(matched)["id"])
                geometry_record=Dict{String,Any}("dilution_operator"=>dilutionid,"geometry_equation"=>geoid,
                    "basis"=>String(spec["basis"]),"transport_assumption"=>String(spec["transport_assumption"]),
                    "temporal_scheme"=>(temporal ? "implicit_euler_previous_density" : "continuous"))
            end
            unit=unit_multiply(state.outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim))
            target=parse_si_unit(String(decl["unit"]));factor=unit_conversion_factor(unit,target)
            scalar=TypedPhysicalType(target,FieldShape());points=account["points"]
            initial=sum(points[j]["initial"]*first(measures)[j] for j in 1:n)*factor
            final=sum(points[j]["final"]*last(measures)[j] for j in 1:n)*factor
            widths=diff(Float64[s.time for s in samples]);steps=account["process_steps"]
            length(widths)==length(steps) || throw(ArgumentError("pointwise source sample count differs"))
            amounts=Dict{String,Float64}();positive=Dict{String,Float64}();negative=Dict{String,Float64}();gross=0.0
            for term in account["source_terms"]
                tid=String(term["id"]);amounts[tid]=0.0;positive[tid]=0.0;negative[tid]=0.0
                for k in eachindex(widths)
                    rates=Float64.(steps[k]["source_rates"][tid]);length(rates)==n || throw(DimensionMismatch("pointwise source cell count differs"))
                    for j in 1:n
                        x=rates[j]*measures[k+1][j]*widths[k]*factor
                        isfinite(x) || throw(ArgumentError("pointwise source integral is nonfinite"))
                        amounts[tid]+=x;positive[tid]+=max(x,0.0);negative[tid]+=max(-x,0.0)
                    end
                end
            end
            for k in eachindex(widths),j in 1:n
                actual=sum((Float64(steps[k]["source_rates"][String(term["id"])][j]) for term in account["source_terms"]
                            if String(term["id"])!=geometry_term);init=0.0)
                gross+=abs(actual*measures[k+1][j]*widths[k]*factor)
            end
            if geometry_term!==nothing
                worst=0.0;geometry_integral=0.0
                for k in eachindex(widths)
                    block=only(filter(b->b.operator_id==state.id,samples[k+1].state_index.blocks))
                    q=Float64.(samples[k+1].y[block.value_range]);dilution=Float64.(steps[k]["source_rates"][geometry_term])
                    temporal=get(geometry_record,"temporal_scheme","")=="implicit_euler_previous_density"
                    previous=temporal ? Float64.(samples[k].y[block.value_range]) : q
                    for j in 1:n
                        actual=dilution[j]*measures[k+1][j];expected=-previous[j]*measure_rates[k+1][j]
                        relative=abs(actual-expected)/max(abs(actual),abs(expected),1e-300)
                        relative<=1e-10 || throw(ArgumentError("moving dilution differs from actual density and volume rate"))
                        worst=max(worst,relative);geometry_integral+=(-expected)*widths[k]*factor
                    end
                end
                abs(amounts[geometry_term]+geometry_integral)<=1e-10*max(abs(amounts[geometry_term]),abs(geometry_integral),1e-12) ||
                    throw(ArgumentError("moving pointwise geometry does not cancel its actual dilution"))
                geometry_record["dilution_term_id"]=geometry_term;geometry_record["geometric_measure_amount"]=geometry_integral
                geometry_record["maximum_relative_difference"]=worst
                geometry_record["scope"]=get(geometry_record,"temporal_scheme","")=="implicit_euler_previous_density" ?
                    "actual previous density and finite-step volume cancellation" :
                    "exact instantaneous geometry cancellation; finite-step integration error remains a numerical balance defect"
            end
            terms=Dict{String,TypedPhysicalValue}()
            for term in account["source_terms"]
                tid=String(term["id"]);tid==geometry_term && continue
                terms[tid]=TypedPhysicalValue(amounts[tid],scalar)
            end
            balance=independent_balance(TypedPhysicalValue(initial,scalar),TypedPhysicalValue(final,scalar),terms;
                required=collect(keys(terms)),scale=max(abs(final-initial),gross,1e-12),tolerance=tolerance)
            classifications=get(decl,"source_classifications",nothing)
            classified=Dict{String,Any}[];category_totals=Dict{String,Any}();classification_status="unknown"
            if classifications!==nothing
                classifications isa AbstractVector || throw(ArgumentError("source classifications must be an array"))
                byline=Dict{String,Any}()
                for c in classifications
                    c isa AbstractDict || throw(ArgumentError("source classification must be a table"))
                    required_source=("lineage","source_operator","source_port","category","process","basis")
                    all(k->haskey(c,k) && c[k] isa AbstractString && !isempty(strip(c[k])),required_source) &&
                        haskey(c,"coefficient") && c["coefficient"] isa Real && isfinite(c["coefficient"]) ||
                        throw(ArgumentError("source classification requires connected identity, coefficient, category, process and basis"))
                    line=String(c["lineage"]);haskey(byline,line) && throw(ArgumentError("source lineage classified twice"))
                    c["category"] in ("material_boundary","reaction","internal_exchange","other","geometry") || throw(ArgumentError("unknown declared source category"))
                    byline[line]=c
                end
                expected=Set(String(t["lineage"]) for t in account["source_terms"])
                Set(keys(byline))==expected || throw(ArgumentError("every actual source term must be classified exactly once"))
                for term in account["source_terms"]
                    c=byline[term["lineage"]]
                    c["source_operator"]==term["source_operator"] && c["source_port"]==term["source_port"] &&
                        isapprox(Float64(c["coefficient"]),term["coefficient"];rtol=1e-12,atol=0) ||
                        throw(ArgumentError("declared source does not match the actual expression and connection"))
                    tid=String(term["id"])
                    if tid==geometry_term
                        c["category"]=="geometry" || throw(ArgumentError("moving dilution is not classified as geometry"))
                        continue
                    end
                    c["category"]=="geometry" && throw(ArgumentError("unverified geometry source cannot be treated as a physical cancellation"))
                    incoming=positive[tid];outgoing=negative[tid]
                    category=String(c["category"])
                    totals=get!(category_totals,category) do;Dict{String,Any}("in"=>0.0,"out"=>0.0);end
                    totals["in"]+=incoming;totals["out"]+=outgoing
                    push!(classified,Dict("lineage"=>term["lineage"],"source_operator"=>term["source_operator"],
                        "source_port"=>term["source_port"],"coefficient"=>term["coefficient"],"category"=>category,
                        "process"=>String(c["process"]),"basis"=>String(c["basis"]),"in"=>incoming,"out"=>outgoing))
                end
                classification_status="declared"
            end
            merge!(record,Dict{String,Any}("status"=>(balance.status=="within_tolerance" ? "computed" : "incomplete"),
                "equation"=>eqid,"geometry_equation"=>geoid,"state_operator"=>state.id,"owner"=>owner,
                "quantity"=>String(decl["quantity"]),"unit"=>String(decl["unit"]),"basis"=>String(decl["basis"]),
                "space"=>shape.space,"initial"=>initial,"final"=>final,"gross_scale"=>gross,
                "signed_sources"=>balance.signed_contributions,"physical_source_categories"=>classification_status,
                "declared_source_classifications"=>classified,"category_totals"=>category_totals,
                "defect"=>balance.defect,"relative_defect"=>balance.relative_defect))
            geometry_record===nothing || (record["moving_geometry"]=geometry_record)
            record["status"]=="computed" || push!(issues,"$id inventory balance exceeds tolerance")
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(results)||!isempty(issues) ? "incomplete" : "partial"),
        "inventories"=>results,"issues"=>issues,"full_evaluation"=>"incomplete",
        "scope"=>"declared inventories on actual sampled geometry; physical source categories and complete system are not inferred")
end
