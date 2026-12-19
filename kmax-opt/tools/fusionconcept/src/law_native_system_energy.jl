"""Verify declared material-source energy against the actual connected residual.

Each link names a material inventory/source lineage and an energy inventory/
source term.  The energy source must be an actual multiplication of the same
connected particle or mass source and a connected specific energy.  Checks
are per accepted step and cell, on the same measured mesh; integrated totals
alone cannot establish the association.  Unsupported expressions remain
incomplete rather than being inferred from a name or a matching net value.
"""
function native_material_source_energy_links(candidate::Candidate,samples::AbstractVector{<:Evaluation},
                                             native::AbstractDict,material::AbstractDict,contract::AbstractDict;
                                             prevalidated=Dict{String,Any}[])
    links=get(contract,"material_source_links",Any[])
    links isa AbstractVector || throw(ArgumentError("material source links must be an array"))
    pointwise=native_pointwise_balance_report(candidate,samples)
    spatial=get(native,"equations",Dict());spatial_owned=get(get(native,"spatial_energy_inventories",Dict()),"inventories",Dict())
    point_owned=get(get(native,"pointwise_energy_inventories",Dict()),"inventories",Dict())
    isempty(intersect(Set(keys(spatial_owned)),Set(keys(point_owned)))) || throw(ArgumentError("energy inventory id is repeated across spatial and pointwise accounts"))
    owned=merge(Dict{String,Any}(String(k)=>v for (k,v) in spatial_owned),Dict{String,Any}(String(k)=>v for (k,v) in point_owned))
    records=Dict{String,Any}[];seen_energy=Set{String}();covered_material=Set{String}()
    for link in prevalidated
        all(k->haskey(link,k),("material_inventory","material_lineage","energy_inventory","energy_term")) ||
            throw(ArgumentError("prevalidated material-energy association is incomplete"))
        push!(covered_material,String(link["material_inventory"])*"|"*String(link["material_lineage"]))
        if haskey(link,"counterpart_inventory") && haskey(link,"counterpart_lineage")
            push!(covered_material,String(link["counterpart_inventory"])*"|"*String(link["counterpart_lineage"]))
        end
        key=String(link["energy_inventory"])*"|"*String(link["energy_term"])
        key in seen_energy && throw(ArgumentError("prevalidated material energy term is repeated"));push!(seen_energy,key)
        push!(records,link)
    end
    function connected(op,ref)
        startswith(ref,"\$") || throw(ArgumentError("material energy product operands must be connected inputs"))
        port=ref[2:end]
        es=filter(e->e.target.operator==op.id && e.target.port==port,candidate.connections)
        length(es)==1 || throw(ArgumentError("material energy product operand lacks a unique connection"))
        only(es).source
    end
    function material_leaves(op,eq)
        if haskey(op.metadata,"native_inventory")
            account=get(pointwise["equations"],eq,nothing)
            account isa AbstractDict && get(account,"status","")=="computed" || throw(ArgumentError("material pointwise balance is incomplete"))
            root=op.ast[op.root];root.op==:subtract && length(root.args)==2 || throw(ArgumentError("material pointwise source equation is unsupported"))
            return equation_source_leaves(candidate,op,String(root.args[2])),op.metadata["native_inventory"]
        end
        decl=get(op.metadata,"native_spatial_material_inventory",nothing);account=get(spatial,eq,nothing)
        decl isa AbstractDict && account isa AbstractDict && get(account,"status","")=="computed" ||
            throw(ArgumentError("material spatial source equation is unavailable"))
        node=op.ast[String(account["primitive_node"])]
        equation_source_leaves(candidate,op,String(node.args[8])),decl
    end
    function multiplicative_atoms(op,ref,seen=Set{Tuple{String,String}}())
        key=(op.id,String(ref));key in seen && throw(ArgumentError("proportional material source contains a cycle"))
        next=copy(seen);push!(next,key)
        if startswith(ref,"\$")
            source=connected(op,ref);up=candidate.operators[source.operator]
            if up.kind==:ast && up.root!==nothing && length(up.outputs)==1 && haskey(up.outputs,source.port) &&
                    up.ast[up.root].op==:multiply && up.ast[up.root].factor==1
                return multiplicative_atoms(up,String(up.root),next)
            end
            return [source.operator*"."*source.port]
        end
        node=op.ast[ref]
        node.op==:multiply && node.factor==1 && length(node.args)==2 || throw(ArgumentError("proportional source must be a product of actual connected factors"))
        vcat(multiplicative_atoms(op,String(node.args[1]),next),multiplicative_atoms(op,String(node.args[2]),next))
    end
    for link in links
        link isa AbstractDict || throw(ArgumentError("material source link must be a table"))
        fields=("material_inventory","material_lineage","energy_inventory","energy_term","species","basis")
        all(k->haskey(link,k) && link[k] isa AbstractString && !isempty(strip(link[k])) && lowercase(strip(link[k]))!="unknown",fields) ||
            throw(ArgumentError("material energy link needs inventory, source, term and physical basis"))
        mid=String(link["material_inventory"]);line=String(link["material_lineage"])
        eid=String(link["energy_inventory"]);tid=String(link["energy_term"]);mkey=mid*"|"*line;ekey=eid*"|"*tid
        ekey in seen_energy && throw(ArgumentError("material energy term is linked more than once"));push!(seen_energy,ekey)
        inventories=get(material,"inventories",Dict());haskey(inventories,mid) || throw(ArgumentError("linked material inventory is absent"))
        m=inventories[mid];get(m,"status","")=="computed" || throw(ArgumentError("linked material inventory is incomplete"))
        declared=filter(x->get(x,"lineage","")==line && get(x,"category","") in ("material_boundary","internal_exchange"),get(m,"declared_source_classifications",Any[]))
        length(declared)==1 || throw(ArgumentError("linked source is not a unique declared material boundary or internal exchange"))
        meq=String(m["equation"]);mop=candidate.operators[meq]
        mleaves,actual_decl=material_leaves(mop,meq)
        get(actual_decl,"species",nothing)==link["species"] || throw(ArgumentError("material species does not match its actual inventory declaration"))
        ml=filter(x->x.trail==line,mleaves);length(ml)==1 || throw(ArgumentError("material source lineage is missing or ambiguous"));ml=only(ml)
        ml.kind==:port || throw(ArgumentError("material boundary must expose its actual source through a connected output"))
        haskey(owned,eid) || throw(ArgumentError("linked energy inventory is absent"))
        einv=owned[eid];eeq=String(einv["equation"]);eop=candidate.operators[eeq]
        if haskey(spatial_owned,eid)
            erecord=get(spatial,eeq,nothing);erecord isa AbstractDict && get(erecord,"status","")=="computed" ||
                throw(ArgumentError("linked spatial energy balance is incomplete"))
            energy_geometry=eeq;energynode=String(erecord["primitive_node"]);enode=eop.ast[energynode]
            eleaves=equation_source_leaves(candidate,eop,String(enode.args[8]));dim=Int(erecord["spatial_dimension"])
        else
            erecord=get(pointwise["equations"],eeq,nothing);erecord isa AbstractDict && get(erecord,"status","")=="computed" ||
                throw(ArgumentError("linked pointwise energy balance is incomplete"))
            root=eop.ast[eop.root];root.op==:subtract && length(root.args)==2 || throw(ArgumentError("pointwise energy source equation is unsupported"))
            eleaves=equation_source_leaves(candidate,eop,String(root.args[2]))
            energy_geometry=String(einv["geometry_equation"]);energy_geo=candidate.operators[energy_geometry]
            nodes=[(name,node) for (name,node) in energy_geo.ast if node.op==:spatial_balance]
            length(nodes)==1 || throw(ArgumentError("pointwise energy geometry is ambiguous"));energynode,enode=only(nodes)
            coordshape=energy_geo.inputs[String(enode.args[3])[2:end]].physical.shape;dim=only(coordshape.component_extents)
        end
        el=filter(x->x.id==tid,eleaves);length(el)==1 || throw(ArgumentError("energy term is not an actual spatial source"));el=only(el)
        if el.kind==:node
            product_op=eop;product_ref=el.reference
        else
            product_op=candidate.operators[el.source_operator];product_ref=product_op.root
            product_op.kind in (:state,:input_data,:time) && throw(ArgumentError("energy term is not a connected product"))
            length(product_op.outputs)==1 && haskey(product_op.outputs,el.source_port) || throw(ArgumentError("energy product output is ambiguous"))
        end
        haskey(product_op.ast,product_ref) || throw(ArgumentError("actual energy product AST is missing"))
        product=product_op.ast[product_ref]
        product.op==:multiply && product.factor==1 && length(product.args)==2 ||
            throw(ArgumentError("material energy source must be a direct unscaled product"))
        operands=[connected(product_op,String(a)) for a in product.args]
        mode=String(get(link,"mode","direct_specific_energy"))
        mode in ("direct_specific_energy","proportional_inventory") || throw(ArgumentError("material energy link mode is unsupported"))
        specific=nothing
        if mode=="direct_specific_energy"
            match=findall(x->x.operator==ml.source_operator && x.port==ml.source_port,operands)
            length(match)==1 || throw(ArgumentError("energy product does not consume the actual material source output"))
            specific=operands[3-only(match)];sop=candidate.operators[specific.operator]
            haskey(sop.outputs,specific.port) || throw(ArgumentError("specific energy output is absent"))
        end
        quantity=String(m["quantity"])
        quantity in ("number","mass") || throw(ArgumentError("material energy requires particle number or mass inventory"))
        amountunit=quantity=="number" ? parse_si_unit("1") : parse_si_unit("kg")
        unit_conversion_factor(parse_si_unit(String(m["unit"])),amountunit)
        specificunit=unit_divide(parse_si_unit("J"),amountunit)
        mode=="direct_specific_energy" && unit_conversion_factor(candidate.operators[specific.operator].outputs[specific.port].type.physical.unit,specificunit)
        mstate=candidate.operators[String(m["state_operator"])];estate=candidate.operators[String(einv["state_operator"])]
        if mode=="proportional_inventory"
            ml.kind==:port && el.kind==:port || throw(ArgumentError("proportional material and energy flows must be connected outputs"))
            material_product=candidate.operators[ml.source_operator]
            material_product.kind==:ast && material_product.root!==nothing || throw(ArgumentError("proportional material source must be a connected product"))
            ma=multiplicative_atoms(material_product,String(material_product.root));ea=multiplicative_atoms(product_op,String(product_ref))
            matom=mstate.id*".value";eatom=estate.id*".value"
            count(==(matom),ma)==1 && count(==(eatom),ea)==1 || throw(ArgumentError("proportional flows lack their actual number and energy inventories"))
            deleteat!(ma,findfirst(==(matom),ma));deleteat!(ea,findfirst(==(eatom),ea))
            sort!(ma)==sort!(ea) && !isempty(ma) || throw(ArgumentError("material and energy flows do not share the same actual transport factors"))
            ml.coefficient==el.coefficient || throw(ArgumentError("proportional material and energy flow signs differ"))
        end
        ms=mstate.outputs["value"].type.physical.shape;es=estate.outputs["value"].type.physical.shape
        ms.location==:cells && es.location==:cells && isempty(ms.component_extents) && isempty(es.component_extents) &&
            ms.space==es.space && ms.spatial_extents==es.spatial_extents || throw(ArgumentError("material and energy states differ in cell space"))
        nc=prod(ms.spatial_extents)
        densityrate=unit_divide(unit_divide(amountunit,unit_power(parse_si_unit("m"),dim)),parse_si_unit("s"))
        energyrate=unit_divide(unit_divide(parse_si_unit("J"),unit_power(parse_si_unit("m"),dim)),parse_si_unit("s"))
        geoid=String(m["geometry_equation"]);geo=candidate.operators[geoid]
        geonodes=[(name,node) for (name,node) in geo.ast if node.op==:spatial_balance]
        length(geonodes)==1 || throw(ArgumentError("material geometry is ambiguous"));geoname,geonode=only(geonodes)
        energy_geo=candidate.operators[energy_geometry]
        for position in (3,4)
            length(geonode.args)>=position && length(enode.args)>=position || throw(ArgumentError("spatial geometry inputs are missing"))
            mg=connected(geo,String(geonode.args[position]));eg=connected(energy_geo,String(enode.args[position]))
            mg.operator==eg.operator && mg.port==eg.port || throw(ArgumentError("material and energy geometry are not connected to the same source"))
        end
        counterpart=nothing
        if only(declared)["category"]=="internal_exchange"
            cid=String(get(link,"counterpart_inventory",""));cline=String(get(link,"counterpart_lineage",""))
            !isempty(cid) && !isempty(cline) && haskey(inventories,cid) && cid!=mid || throw(ArgumentError("internal material transfer requires its other actual inventory and source"))
            other=inventories[cid];get(other,"status","")=="computed" && get(other,"quantity",nothing)==get(m,"quantity",nothing) ||
                throw(ArgumentError("internal material counterpart inventory is incomplete or differs in quantity"))
            oeq=String(other["equation"]);oop=candidate.operators[oeq];others,odecl=material_leaves(oop,oeq)
            get(odecl,"species",nothing)==link["species"] || throw(ArgumentError("internal material counterpart species differs"))
            claims=filter(x->get(x,"lineage","")==cline && get(x,"category","")=="internal_exchange" &&
                get(x,"process",nothing)==only(declared)["process"],get(other,"declared_source_classifications",Any[]))
            length(claims)==1 || throw(ArgumentError("internal material counterpart is not the same declared process"))
            matched=filter(x->x.trail==cline,others);length(matched)==1 || throw(ArgumentError("internal material counterpart lineage is ambiguous"))
            ol=only(matched);ol.kind==:port && ol.source_operator==ml.source_operator && ol.source_port==ml.source_port ||
                throw(ArgumentError("internal material exchange does not share the actual flow source"))
            othergeo=String(other["geometry_equation"]);og=candidate.operators[othergeo]
            onodes=[(name,node) for (name,node) in og.ast if node.op==:spatial_balance]
            length(onodes)==1 || throw(ArgumentError("internal material counterpart geometry is ambiguous"))
            oname,onode=only(onodes)
            for position in (3,4)
                left=connected(geo,String(geonode.args[position]));right=connected(og,String(onode.args[position]))
                left.operator==right.operator && left.port==right.port || throw(ArgumentError("internal material exchange uses a different connected geometry"))
            end
            counterpart=(id=cid,lineage=cline,op=oop,leaf=ol,geometry=othergeo,node=oname)
        end
        worst=0.0
        sl=mode=="direct_specific_energy" ? (kind=:port,source_operator=specific.operator,source_port=specific.port,coefficient=1.0) : nothing
        for k in 2:length(samples)
            sample=samples[k];mt=sample.equation_traces[geoid];et=sample.equation_traces[energy_geometry]
            mv=Float64.(vec(mt[geoname*".cell_measures"]));ev=Float64.(vec(et[energynode*".cell_measures"]))
            length(mv)==nc && length(ev)==nc && all(i->isfinite(mv[i]) && mv[i]>0 && isapprox(mv[i],ev[i];rtol=1e-12,atol=0),1:nc) ||
                throw(ArgumentError("material and energy geometry traces differ"))
            flow=vec(sample_source_matrix(candidate,mop,sample,ml,1,nc,densityrate))
            if counterpart!==nothing
                ov=Float64.(vec(sample.equation_traces[counterpart.geometry][counterpart.node*".cell_measures"]))
                length(ov)==nc && all(i->isfinite(ov[i]) && isapprox(mv[i],ov[i];rtol=1e-12,atol=0),1:nc) ||
                    throw(ArgumentError("internal material exchange geometry traces differ"))
                paired=vec(sample_source_matrix(candidate,counterpart.op,sample,counterpart.leaf,1,nc,densityrate))
                all(i->abs(flow[i]+paired[i])<=1e-10*max(abs(flow[i]),abs(paired[i]),1e-300),1:nc) ||
                    throw(ArgumentError("internal material exchange does not cancel at every actual cell and step"))
            end
            energy=vec(sample_source_matrix(candidate,eop,sample,el,1,nc,energyrate))
            if mode=="direct_specific_energy"
                spec=vec(sample_source_matrix(candidate,product_op,sample,sl,1,nc,specificunit))
                for i in 1:nc
                    isfinite(spec[i]) && spec[i]>=0 || throw(ArgumentError("specific carried energy must be finite and nonnegative"))
                    !iszero(flow[i]) && iszero(spec[i]) && throw(ArgumentError("nonzero material flow lacks positive carried energy"))
                    expected=flow[i]*spec[i];relative=abs(expected-energy[i])/max(abs(expected),abs(energy[i]),1e-300)
                    relative<=1e-10 || throw(ArgumentError("material and energy sources differ at an actual cell and step"))
                    worst=max(worst,relative)
                end
            else
                mb=only(filter(b->b.operator_id==mstate.id,sample.state_index.blocks));eb=only(filter(b->b.operator_id==estate.id,sample.state_index.blocks))
                number=Float64.(sample.y[mb.value_range]).*unit_conversion_factor(mstate.outputs["value"].type.physical.unit,
                    unit_divide(amountunit,unit_power(parse_si_unit("m"),dim)))
                stored=Float64.(sample.y[eb.value_range]).*unit_conversion_factor(estate.outputs["value"].type.physical.unit,
                    unit_divide(parse_si_unit("J"),unit_power(parse_si_unit("m"),dim)))
                length(number)==length(stored)==nc || throw(DimensionMismatch("proportional inventory state cells differ"))
                for i in 1:nc
                    isfinite(number[i]) && number[i]>=0 && isfinite(stored[i]) && stored[i]>=0 || throw(ArgumentError("proportional inventories are invalid"))
                    iszero(number[i]) && (!iszero(stored[i]) || !iszero(flow[i]) || !iszero(energy[i])) &&
                        throw(ArgumentError("empty material inventory has nonzero stored energy or flow"))
                    a=energy[i]*number[i];b=flow[i]*stored[i]
                    relative=abs(a-b)/max(abs(a),abs(b),1e-300)
                    relative<=1e-10 || throw(ArgumentError("actual proportional material and energy flows differ"));worst=max(worst,relative)
                end
            end
        end
        push!(covered_material,mkey)
        counterpart===nothing || push!(covered_material,counterpart.id*"|"*counterpart.lineage)
        record=Dict{String,Any}("material_inventory"=>mid,"material_lineage"=>line,"energy_inventory"=>eid,"species"=>String(link["species"]),
            "energy_term"=>tid,"process"=>String(only(declared)["process"]),"basis"=>String(link["basis"]),
            "material_category"=>String(only(declared)["category"]),
            "mode"=>mode,"specific_energy_operator"=>(specific===nothing ? "inventory_ratio" : specific.operator),
            "specific_energy_port"=>(specific===nothing ? "actual_state_ratio" : specific.port),
            "maximum_relative_difference"=>worst)
        if counterpart!==nothing
            record["counterpart_inventory"]=counterpart.id;record["counterpart_lineage"]=counterpart.lineage
        end
        push!(records,record)
    end
    for (mid,m) in get(material,"inventories",Dict()), source in get(m,"declared_source_classifications",Any[])
        nonzero=get(source,"in",0.0)!=0 || get(source,"out",0.0)!=0
        get(source,"category","")=="other" && nonzero && throw(ArgumentError("nonzero material source has no supported physical classification"))
        get(source,"category","") in ("material_boundary","internal_exchange") || continue
        !nonzero || String(mid)*"|"*String(source["lineage"]) in covered_material ||
            throw(ArgumentError("nonzero material boundary lacks linked carried-energy evidence"))
    end
    records
end

"""Verify a constant-specific-energy material/energy face association.

The bounded path accepts a scalar material balance and a spatially uniform
connected specific energy. Nonzero volume sources require independently
verified actual links; outer sources remain unsupported. Advective flow and,
when present, all diffusive material energy must match each open face and
accepted sample. Mixed material/thermal diffusion uses the separate declared
partition; a net integrated match alone is insufficient.
"""
function native_material_face_energy_links(candidate::Candidate,samples::AbstractVector{<:Evaluation},
                                           native::AbstractDict,contract::AbstractDict;source_links=Dict{String,Any}[],
                                           material_account=nothing,reaction_account=nothing,partition_covered=Set{String}())
    links=get(contract,"material_face_links",Any[])
    links isa AbstractVector || throw(ArgumentError("material face links must be an array"))
    equations=get(native,"equations",Dict());owned=get(get(native,"spatial_energy_inventories",Dict()),"inventories",Dict())
    faces=get(get(native,"spatial_energy_face_partition",Dict()),"inventories",Dict())
    records=Dict{String,Any}[];claimed=Set{String}()
    function connected(op,ref)
        startswith(ref,"\$") || throw(ArgumentError("face geometry/velocity inputs must be connected"))
        es=filter(e->e.target.operator==op.id && e.target.port==ref[2:end],candidate.connections)
        length(es)==1 || throw(ArgumentError("face input connection is missing or ambiguous"));only(es).source
    end
    function actual_dependency(op,ref,target,seen=Set{Tuple{String,String}}())
        key=(op.id,String(ref));key in seen && return false;push!(seen,key)
        if startswith(ref,"\$")
            source=connected(op,ref)
            source.operator==target.operator && source.port==target.port && return true
            upstream_op=candidate.operators[source.operator]
            upstream_op.kind==:ast && length(upstream_op.outputs)==1 && upstream_op.root!==nothing || return false
            return actual_dependency(upstream_op,String(upstream_op.root),target,seen)
        end
        haskey(op.ast,ref) || return false
        any(arg->actual_dependency(op,String(arg),target,seen),op.ast[ref].args)
    end
    for item in links
        item isa AbstractDict || throw(ArgumentError("material face link must be a table"))
        required=("material_equation","energy_inventory","specific_energy_operator","specific_energy_port","species","basis")
        all(k->haskey(item,k) && item[k] isa AbstractString && !isempty(strip(item[k])) && lowercase(strip(item[k]))!="unknown",required) ||
            throw(ArgumentError("material face link lacks an equation, inventory, specific energy or basis"))
        meq=String(item["material_equation"]);eid=String(item["energy_inventory"])
        eid in claimed && throw(ArgumentError("energy face is linked more than once"));push!(claimed,eid)
        haskey(equations,meq) && haskey(owned,eid) && haskey(faces,eid) || throw(ArgumentError("material or energy face balance is absent"))
        m=equations[meq];get(m,"status","")=="computed" || throw(ArgumentError("material spatial balance is incomplete"))
        mop=candidate.operators[meq];decl=get(mop.metadata,"native_spatial_material_inventory",nothing)
        decl isa AbstractDict || throw(ArgumentError("material spatial inventory declaration is missing"))
        all(k->haskey(decl,k) && decl[k] isa AbstractString && !isempty(strip(decl[k])) && lowercase(strip(decl[k]))!="unknown",("owner","basis","quantity","unit","species")) ||
            throw(ArgumentError("material spatial inventory needs owner, basis, quantity and unit"))
        decl["species"]==item["species"] || throw(ArgumentError("material face species differs from its inventory"))
        quantity=String(decl["quantity"]);quantity in ("number","mass") || throw(ArgumentError("material face needs particle number or mass"))
        amountunit=quantity=="number" ? parse_si_unit("1") : parse_si_unit("kg")
        unit_conversion_factor(parse_si_unit(String(decl["unit"])),amountunit)
        for step in get(m,"process_steps",Any[]), rates in values(get(step,"outer_rates",Dict()))
            all(iszero,rates) || throw(ArgumentError("material face inventory has unlinked nonzero outer sources"))
        end
        declared_sources=material_account isa AbstractDict ? get(material_account,"inventories",Dict()) : Dict()
        mid=String(get(decl,"id",meq));material_record=get(declared_sources,mid,nothing)
        if material_record isa AbstractDict && get(material_record,"status","")=="computed"
            for source in get(material_record,"declared_source_classifications",Any[])
                (get(source,"in",0.0)!=0 || get(source,"out",0.0)!=0) || continue
                category=String(source["category"]);line=String(source["lineage"])
                if category in ("material_boundary","internal_exchange")
                    any(x->(get(x,"material_inventory","")==mid && get(x,"material_lineage","")==line) ||
                        (get(x,"counterpart_inventory","")==mid && get(x,"counterpart_lineage","")==line),source_links) ||
                        throw(ArgumentError("nonzero spatial material source lacks carried-energy association"))
                elseif category=="reaction"
                    reactions=reaction_account isa AbstractDict ? get(reaction_account,"reactions",Dict()) : Dict()
                    any(x->get(x,"status","")=="computed" && get(x,"process",nothing)==source["process"] &&
                        haskey(get(x,"signed_contributions",Dict()),mid*"/"*line),values(reactions)) ||
                        throw(ArgumentError("spatial material reaction lacks a verified actual reaction account"))
                else
                    throw(ArgumentError("nonzero spatial material source has no supported physical category"))
                end
            end
        else
            for step in get(m,"process_steps",Any[]), rates in values(get(step,"source_rates",Dict()))
                all(iszero,rates) || throw(ArgumentError("material face inventory has unlinked nonzero volumetric sources"))
            end
        end
        length(get(m,"process_steps",Any[]))==length(samples)-1 || throw(ArgumentError("material source trace is incomplete"))
        inv=owned[eid];eeq=String(inv["equation"]);e=equations[eeq];eop=candidate.operators[eeq]
        get(e,"status","")=="computed" && get(faces[eid],"status","")=="computed" || throw(ArgumentError("energy face balance is incomplete"))
        mn=String(m["primitive_node"]);en=String(e["primitive_node"]);mnode=mop.ast[mn];enode=eop.ast[en]
        dim=Int(m["spatial_dimension"]);dim==Int(e["spatial_dimension"]) || throw(ArgumentError("material and energy spatial dimensions differ"))
        for position in (3,4,5,6)
            ms=connected(mop,String(mnode.args[position]));es=connected(eop,String(enode.args[position]))
            ms.operator==es.operator && ms.port==es.port || throw(ArgumentError("material and energy face geometry/velocity sources differ"))
        end
        get(mop.metadata,"boundary_faces",nothing)==get(eop.metadata,"boundary_faces",nothing) &&
            get(mop.metadata,"boundary_kinds",nothing)==get(eop.metadata,"boundary_kinds",nothing) ||
            throw(ArgumentError("material and energy boundary declarations differ"))
        ms=candidate.operators[String(m["state_operator"])].outputs["value"].type.physical
        es=candidate.operators[String(inv["state_operator"])].outputs["value"].type.physical
        ms.shape.location==:cells && es.shape.location==:cells && isempty(ms.shape.component_extents) && isempty(es.shape.component_extents) &&
            ms.shape.space==es.shape.space && ms.shape.spatial_extents==es.shape.spatial_extents || throw(ArgumentError("face fields do not share a scalar cell space"))
        mfactor=unit_conversion_factor(unit_multiply(ms.unit,unit_power(parse_si_unit("m"),dim)),amountunit)
        efactor=unit_conversion_factor(unit_multiply(es.unit,unit_power(parse_si_unit("m"),dim)),parse_si_unit("J"))
        sid=String(item["specific_energy_operator"]);sport=String(item["specific_energy_port"])
        haskey(candidate.operators,sid) && haskey(candidate.operators[sid].outputs,sport) || throw(ArgumentError("face specific-energy source is absent"))
        specific=candidate.operators[sid].outputs[sport].type.physical
        specific.shape.location==:global && isempty(specific.shape.component_extents) || throw(ArgumentError("face specific energy must be a uniform scalar"))
        unit=unit_divide(parse_si_unit("J"),amountunit);unit_conversion_factor(specific.unit,unit)
        target=(operator=sid,port=sport)
        actual_dependency(eop,String(enode.args[9]),target) ||
            throw(ArgumentError("specific-energy source is not consumed by the actual energy face boundary expression"))
        sl=(kind=:port,source_operator=sid,source_port=sport,coefficient=1.0);worst=0.0;nonzero=false;nonzero_diffusion=false;diffusion_mismatch=false
        fsteps=faces[eid]["per_step"];length(fsteps)==length(samples)-1 || throw(ArgumentError("energy face samples are missing"))
        for k in 2:length(samples)
            sample=samples[k];mt=sample.equation_traces[meq];et=sample.equation_traces[eeq]
            mv=mt[mn*".face_vertices"];ev=et[en*".face_vertices"]
            nbr=Int.(vec(mt[mn*".face_neighbor"]));enbr=Int.(vec(et[en*".face_neighbor"]))
            mv==ev && nbr==enbr || throw(ArgumentError("material and energy face topology differs"))
            pflux=Float64.(vec(mt[mn*".face_flux_integrals"]));padv=Float64.(vec(mt[mn*".relative_advection_flux_integrals"]))
            eflux=Float64.(vec(et[en*".face_flux_integrals"]));eadv=Float64.(vec(et[en*".relative_advection_flux_integrals"]))
            length(pflux)==length(padv)==length(eflux)==length(eadv)==length(nbr) && all(isfinite,pflux) && all(isfinite,padv) && all(isfinite,eflux) && all(isfinite,eadv) ||
                throw(ArgumentError("material face flux traces are invalid"))
            spec=only(vec(sample_source_matrix(candidate,candidate.operators[sid],sample,sl,1,1,unit)))
            isfinite(spec) && spec>=0 || throw(ArgumentError("face specific energy is invalid"))
            for f in fsteps[k-1]["open_faces"]
                nbr[f]==0 || throw(ArgumentError("declared open face is internal"))
                p=pflux[f]*mfactor;pa=padv[f]*mfactor;power=eadv[f]*efactor
                !iszero(pa) && (nonzero=true);!iszero(pa) && iszero(spec) && throw(ArgumentError("nonzero material face flow lacks carried energy"))
                expected=pa*spec;relative=abs(expected-power)/max(abs(expected),abs(power),1e-300)
                relative<=1e-10 || throw(ArgumentError("material and energy fluxes differ on an actual face and step"));worst=max(worst,relative)
                pd=p-pa;ed=(eflux[f]-eadv[f])*efactor
                physical_diffusion=abs(pd)>32eps(Float64)*max(abs(p),abs(pa),1e-300)
                physical_diffusion && (nonzero_diffusion=true;nonzero=true)
                physical_diffusion && iszero(spec) && throw(ArgumentError("nonzero material diffusion lacks carried energy"))
                expected_diff=pd*spec
                roundoff=32eps(Float64)*max(abs(eflux[f]*efactor),abs(power),abs(p*spec),abs(pa*spec))
                abs(ed-expected_diff)<=1e-10*max(abs(ed),abs(expected_diff),1e-300)+roundoff || (diffusion_mismatch=true)
            end
        end
        diffusion_mismatch && throw(ArgumentError("material and energy diffusion differ; an explicit mixed face partition is required"))
        push!(records,Dict("material_equation"=>meq,"energy_inventory"=>eid,"energy_term"=>"face_advection","species"=>String(item["species"]),
            "specific_energy_operator"=>sid,"specific_energy_port"=>sport,"basis"=>String(item["basis"]),"maximum_relative_difference"=>worst,
            "flow_observation"=>(nonzero ? "actual_nonzero_face_flow" : "actual_zero_face_flow")))
        # An impermeable boundary has no open-face diffusion. This is a
        # verified actual zero (not a missing source filled with zero): both
        # equations and all sampled open-face fluxes were checked above.
        push!(records,Dict("material_equation"=>meq,"energy_inventory"=>eid,"energy_term"=>"face_diffusion","species"=>String(item["species"]),
            "specific_energy_operator"=>sid,"specific_energy_port"=>sport,"basis"=>String(item["basis"]),"maximum_relative_difference"=>worst,
            "flow_observation"=>(nonzero_diffusion ? "actual_nonzero_diffusive_face_flow" : "actual_zero_diffusive_face_flow")))
    end
    for (id,op) in candidate.operators
        haskey(op.metadata,"native_spatial_material_inventory") || continue
        (id in partition_covered || any(x->x["material_equation"]==id,records)) ||
            throw(ArgumentError("declared spatial material inventory lacks a verified face association"))
    end
    records
end

"""Collect actual owned inventories and their individual connected energy terms.

This is a common-ledger adapter, not a fixed-role mapping. The contract must
classify every discovered term and state, declare physical ownership and all
boundary categories, and match actual boundary links. Unavailable material
energy associations and interaction-energy ownership fail closed.
"""
function _native_boundary_step_comparison(candidate::Candidate,sample::Evaluation,boundary,actual::Real,parts::AbstractVector;
                                          tolerance::Real=1e-10)
    power=sum(parts;init=0.0)
    base_limit=tolerance*max(abs(power),abs(actual),sum(abs,parts),1e-12)
    roundoff=0.0;source_gross=0.0
    if boundary isa AbstractDict && get(boundary,"source_kind","")=="pressure_flux"
        sid=String(boundary["source_operator"]);port=String(boundary["source_port"])
        source=candidate.operators[sid];target=candidate.operators[String(boundary["target_operator"])]
        nodes=[name for (name,node) in target.ast if node.op==:spatial_balance]
        length(nodes)==1 || throw(ArgumentError("pressure boundary needs its actual spatial geometry"))
        trace=sample.equation_traces[target.id]
        volumes=Float64.(vec(trace[String(only(nodes))*".cell_measures"]))
        all(x->isfinite(x)&&x>0,volumes) || throw(ArgumentError("pressure boundary has invalid actual cell measures"))
        leaf=(kind=:port,source_operator=sid,source_port=port,coefficient=1.0)
        density=vec(sample_source_matrix(candidate,source,sample,leaf,1,length(volumes),parse_si_unit("W/m^3")))
        source_gross=sum(abs.(density.*volumes))
        operations=length(source.ast)+4length(volumes)+length(parts)+4
        roundoff=operations*eps(Float64)*source_gross
    end
    (power=power,difference=power-Float64(actual),limit=base_limit+roundoff,
     relative_tolerance=Float64(tolerance),actual_source_gross_W=source_gross,roundoff_bound_W=roundoff)
end

function native_system_accounting(candidate::Candidate,samples::AbstractVector{<:Evaluation},native::AbstractDict,contract=nothing;tolerance::Real=NATIVE_SYSTEM_ENERGY_BALANCE_TOLERANCE)
    result=Dict{String,Any}("status"=>"incomplete","full_evaluation"=>"incomplete",
        "cycle_net_output"=>"unknown","scope"=>"native system adapter; full physical completeness is not inferred")
    inventories=Dict{String,Any}();terms=Dict{String,Any}();anchors=Dict{String,String}();issues=String[]
    try
        length(samples)>=2 && all(s->s.candidate_id==candidate.id,samples) || throw(ArgumentError("actual native samples are required"))
        widths=diff([s.time for s in samples]);all(x->isfinite(x)&&x>0,widths) || throw(ArgumentError("invalid native system window"))
        function add_inventory(id,record,anchor)
            id=String(id);occursin("|",id) && throw(ArgumentError("inventory id cannot contain |"))
            haskey(inventories,id) && throw(ArgumentError("duplicate native energy inventory id"))
            get(record,"status","")=="computed" || throw(ArgumentError("native energy inventory $id is incomplete"))
            all(k->haskey(record,k),("owner","initial_J","final_J")) || throw(ArgumentError("native energy inventory $id is missing ownership or values"))
            inventories[id]=Dict("owner"=>String(record["owner"]),"initial_J"=>Float64(record["initial_J"]),"final_J"=>Float64(record["final_J"]))
            anchors[id]=String(anchor)
        end
        function add_term(inv,id,lineage,amount,rates;face_component="",source_operator="",source_port="")
            id=String(id);occursin("|",id) && throw(ArgumentError("term id cannot contain |"));key=String(inv)*"|"*id
            haskey(terms,key) && throw(ArgumentError("duplicate native energy contribution"))
            values=Float64.(rates);length(values)==length(widths) && all(isfinite,values) && isfinite(amount) || throw(ArgumentError("native contribution samples are invalid"))
            integrated=sum(values[k]*widths[k] for k in eachindex(widths))
            abs(integrated-Float64(amount))<=1e-10*max(abs(integrated),abs(Float64(amount)),sum(abs(values[k]*widths[k]) for k in eachindex(widths)),1e-12) ||
                throw(ArgumentError("native contribution differs from its actual per-step rates"))
            terms[key]=Dict{String,Any}("inventory"=>String(inv),"term"=>id,"lineage"=>String(lineage),
                "amount_J"=>Float64(amount),"rates_W"=>values,"face_component"=>String(face_component),
                "source_operator"=>String(source_operator),"source_port"=>String(source_port))
        end
        owned=get(get(native,"spatial_energy_inventories",Dict()),"inventories",Dict())
        faces=get(get(native,"spatial_energy_face_partition",Dict()),"inventories",Dict())
        for (id,inv) in owned
            eq=String(inv["equation"]);add_inventory(id,inv,eq)
            e=native["equations"][eq];get(e,"status","")=="computed" || throw(ArgumentError("spatial equation $eq is incomplete"))
            steps=get(e,"process_steps",nothing);steps isa AbstractVector && length(steps)==length(widths) || throw(ArgumentError("spatial energy process samples are missing"))
            state=candidate.operators[String(inv["state_operator"])];dim=Int(e["spatial_dimension"])
            factor=unit_conversion_factor(unit_multiply(state.outputs["value"].type.physical.unit,unit_power(parse_si_unit("m"),dim)),parse_si_unit("J"))
            for (collection,ratekey,amountkey) in (("source_terms","source_rates","integrated_components"),("outer_terms","outer_rates","signed_inventory_components"))
                for term in e[collection]
                    tid=String(term["id"]);rates=[Float64(only(s[ratekey][tid]))*factor for s in steps]
                    add_term(id,tid,term["lineage"],Float64(only(term[amountkey]))*factor,rates;
                        source_operator=get(term,"source_operator",eq),source_port=get(term,"source_port",""))
                end
            end
            face=get(faces,id,nothing);face isa AbstractDict && get(face,"status","")=="computed" || throw(ArgumentError("actual energy face partition missing for $id"))
            fs=get(face,"per_step",nothing);fs isa AbstractVector && length(fs)==length(widths) || throw(ArgumentError("energy face samples are missing"))
            for component in ("advection","diffusion")
                channel=face["components"][component]
                rates=[sum(Float64.(s[component*"_signed_into_W"]);init=0.0) for s in fs]
                add_term(id,"face_"*component,"face_"*component,Float64(channel["input"])-Float64(channel["output"]),rates;face_component=component,source_operator=eq)
            end
        end
        pointwise_declarations=native_pointwise_energy_inventory_declarations(candidate)
        pointwise_report=get(native,"pointwise_energy_inventories",nothing)
        if !isempty(pointwise_declarations)
            pointwise_report isa AbstractDict && get(pointwise_report,"status","")=="partial" ||
                throw(ArgumentError("declared pointwise energy inventories are incomplete"))
            Set(String.(keys(get(pointwise_report,"inventories",Dict()))))==Set(keys(pointwise_declarations)) ||
                throw(ArgumentError("pointwise energy inventory coverage differs from actual declarations"))
        end
        pointwise_owned=pointwise_report isa AbstractDict ? get(pointwise_report,"inventories",Dict()) : Dict()
        for (id,inv) in pointwise_owned
            add_inventory(id,inv,String(inv["equation"]))
            steps=get(inv,"per_step",nothing);steps isa AbstractVector && length(steps)==length(widths) ||
                throw(ArgumentError("pointwise energy process samples are missing"))
            for term in inv["process_terms"]
                tid=String(term["id"]);add_term(id,tid,term["lineage"],Float64(term["amount_J"]),[s["source_rates_W"][tid] for s in steps];
                    source_operator=get(term,"source_operator",String(inv["equation"])),source_port=get(term,"source_port",""))
            end
        end
        derived=get(get(native,"derived_energy_inventories",Dict()),"inventories",Dict())
        balances=get(get(native,"derived_energy_balances",Dict()),"balances",Dict())
        for (id,inv) in derived
            add_inventory(id,inv,String(inv["source_operator"]))
            b=get(balances,id,nothing);b isa AbstractDict && get(b,"status","")=="computed" || throw(ArgumentError("derived energy process balance missing for $id"))
            steps=get(b,"per_step",nothing);steps isa AbstractVector && length(steps)==length(widths) || throw(ArgumentError("derived energy process samples are missing"))
            for term in b["process_terms"]
                tid=String(term["id"]);add_term(id,tid,term["lineage"],Float64(b["signed_processes_J"][tid]),[s["signed_process_W"][tid] for s in steps];
                    source_operator=get(term,"source_operator",String(b["equation"])),source_port=get(term,"source_port",""))
            end
        end
        for (id,component) in get(get(native,"component_energy_account",Dict()),"components",Dict())
            add_inventory(id,component,String(component["equation"]))
            steps=get(component,"per_step",nothing);steps isa AbstractVector && length(steps)==length(widths) || throw(ArgumentError("component process samples are missing"))
            for term in component["processes"]
                tid=String(term["id"]);add_term(id,tid,term["diagnostic"],Float64(component["signed_processes_J"][tid]),[s["signed_process_W"][tid] for s in steps];
                    source_operator=String(component["equation"]),source_port=String(term["diagnostic"]))
            end
        end
        magnetic=native_magnetic_energy_report(candidate,samples;tolerance=tolerance)
        result["magnetic_energy"]=magnetic
        get(magnetic,"status","") in ("partial","not_applicable") || throw(ArgumentError("actual Green field energy is incomplete"))
        magnetic_owned=get(magnetic,"inventories",Dict())
        magnetic_boundaries=Dict{String,Any}()
        for (id,inv) in magnetic_owned
            add_inventory(id,inv,String(inv["source_operator"]))
            for term in inv["process_terms"]
                tid=String(term["id"]);rates=[s["signed_process_W"][tid] for s in inv["per_step"]]
                is_geometry=tid=="geometry_work" && haskey(inv,"geometry_boundary_id")
                add_term(id,tid,term["lineage"],Float64(inv["signed_processes_J"][tid]),rates;
                    face_component=(is_geometry ? "magnetic_geometry" : ""),source_operator=String(inv["source_operator"]),source_port=tid)
                if is_geometry
                    bid=String(inv["geometry_boundary_id"]);haskey(magnetic_boundaries,bid) && throw(ArgumentError("moving field boundary is repeated"))
                    rows=[Dict("time_s"=>samples[k+1].time,"signed_into_power_W_parts"=>[Float64(rates[k])]) for k in eachindex(widths)]
                    incoming=sum(max(Float64(rates[k]),0.0)*widths[k] for k in eachindex(widths))
                    outgoing=sum(max(-Float64(rates[k]),0.0)*widths[k] for k in eachindex(widths))
                    magnetic_boundaries[bid]=Dict("inventory"=>String(id),"term"=>tid,"input"=>incoming,"output"=>outgoing,"per_step"=>rows)
                end
            end
        end
        isempty(inventories) && throw(ArgumentError("native model has no owned energy inventories"))
        result["inventories"]=inventories;result["actual_contributions"]=terms
        result["inventory_count"]=length(inventories);result["actual_contribution_count"]=length(terms)
        if !(contract isa AbstractDict)
            result["conservation_admission"]="unphysical_open_reservoir"
            throw(ArgumentError("native system energy contract is missing; contributions remain unclassified"))
        end
        basis=get(contract,"basis",nothing);scope=get(contract,"scope",nothing)
        all(x->x isa AbstractString && !isempty(strip(x)) && lowercase(strip(x))!="unknown",(basis,scope)) || throw(ArgumentError("system scope and basis are required"))
        decomposition_specs=get(contract,"source_decompositions",Any[])
        decomposition_specs isa AbstractVector || throw(ArgumentError("source decompositions must be an array"))
        decompositions=Dict{String,Any}()
        for declaration in decomposition_specs
            declaration isa AbstractDict && all(k->get(declaration,k,nothing) isa AbstractString && !isempty(strip(declaration[k])),
                ("inventory","term","basis")) || throw(ArgumentError("source decomposition needs an inventory, term and basis"))
            iid=String(declaration["inventory"]);tid=String(declaration["term"]);key=iid*"|"*tid
            haskey(terms,key) && !haskey(decompositions,key) || throw(ArgumentError("source decomposition target is missing or repeated"))
            original=terms[key];isempty(original["face_component"]) || throw(ArgumentError("a face contribution cannot be decomposed as a volume source"))
            cache=get(get(native,"energy_boundary_inventory_links",Dict()),"decomposition_cache",Dict())
            report=haskey(cache,key) ? cache[key] : native_energy_source_decomposition(candidate,samples,native,iid,tid)
            get(report,"status","")=="computed" || throw(ArgumentError("actual source decomposition is incomplete"))
            parts=report["pieces"]
            for k in eachindex(widths)
                summed=sum(Float64(p["rates_W"][k]) for p in parts)
                scale=max(abs(summed),abs(original["rates_W"][k]),sum(abs(Float64(p["rates_W"][k])) for p in parts),1e-12)
                abs(summed-original["rates_W"][k])<=1e-10*scale || throw(ArgumentError("expanded source does not match its actual inventory contribution"))
            end
            delete!(terms,key)
            for p in parts;add_term(iid,p["id"],p["lineage"],p["amount_J"],p["rates_W"];
                source_operator=p["source_operator"],source_port=p["source_port"]);end
            decompositions[key]=report
        end
        result["source_decompositions"]=decompositions
        result["actual_contribution_count"]=length(terms)
        driver=native_driver_energy_exchange_report(candidate,samples,decompositions)
        get(driver,"status","") in ("partial","not_applicable") || throw(ArgumentError("actual driver-to-circuit energy exchange is incomplete"))
        result["driver_energy_exchange"]=driver
        converter=native_wall_converter_report(candidate,samples)
        get(converter,"status","") in ("partial","not_applicable") || throw(ArgumentError("actual wall converter is incomplete"))
        result["wall_converter"]=converter
        cell_integrals=native_cell_integral_geometry_report(candidate,samples)
        get(cell_integrals,"status","") in ("computed","not_applicable") || throw(ArgumentError("actual cell-integral geometry is incomplete"))
        result["cell_integral_geometry"]=cell_integrals
        pressure=native_pressure_exchange_report(candidate,samples)
        get(pressure,"status","") in ("partial","not_applicable") || throw(ArgumentError("actual pressure-force exchange is incomplete"))
        result["pressure_exchange"]=pressure
        mixing=native_kinetic_mixing_report(candidate,samples)
        get(mixing,"status","") in ("partial","not_applicable") || throw(ArgumentError("actual kinetic mixing exchange is incomplete"))
        result["kinetic_mixing_exchange"]=mixing
        partition_specs=native_material_face_partition_declarations(candidate)
        partition_data=Dict{String,Any}();partition_terms=Dict{String,Any}();partition_energy=Set{String}()
        for (pid,spec) in partition_specs
            mid=String(get(spec,"material_equation",""));eeq=String(get(spec,"energy_equation",""));pbasis=String(get(spec,"basis",""))
            candidates=[String(id) for (id,inv) in owned if get(inv,"equation","")==eeq]
            length(candidates)==1 || throw(ArgumentError("face partition must name one actual owned spatial energy inventory"))
            eid=only(candidates);eid in partition_energy && throw(ArgumentError("energy inventory face is partitioned twice"));push!(partition_energy,eid)
            correction=get(spec,"material_diffusion_operator",nothing)
            correction===nothing || (correction isa AbstractString && !isempty(strip(correction))) ||
                throw(ArgumentError("material diffusion operator identity is invalid"))
            measured=native_material_face_partition_report(candidate,samples,mid,eeq;basis=pbasis,material_diffusion_operator=correction)
            get(measured,"status","")=="partial" || throw(ArgumentError("actual material face partition is incomplete: $(get(measured,"reason",""))"))
            declared_boundaries=get(spec,"boundaries",nothing);declared_boundaries isa AbstractDict || throw(ArgumentError("face partition boundary identities are missing"))
            partspecs=[("material_advection","material"),("material_diffusion","material"),("thermal_diffusion","heat")]
            required_parts=Set(first.(partspecs))
            if get(measured,"requires_thermal_advection_boundary",false)
                push!(partspecs,("thermal_advection","heat"));push!(required_parts,"thermal_advection")
            end
            Set(String.(keys(declared_boundaries)))==required_parts ||
                throw(ArgumentError("face partition boundaries do not identify every actual energy component"))
            akey=eid*"|face_advection";dkey=eid*"|face_diffusion"
            haskey(terms,akey) && haskey(terms,dkey) || throw(ArgumentError("original actual face contributions are missing"))
            advective=terms[akey]["rates_W"];diffusive=copy(terms[dkey]["rates_W"])
            if correction!==nothing
                eop=candidate.operators[eeq];enode=only([node for node in values(eop.ast) if node.op==:spatial_balance])
                leaves=equation_source_leaves(candidate,eop,String(enode.args[8]))
                matching=filter(l->l.kind==:port && l.source_operator==String(correction) && l.source_port=="value" && l.coefficient==1,leaves)
                length(matching)==1 || throw(ArgumentError("material diffusion source identity is ambiguous"))
                key=eid*"|"*only(matching).id
                haskey(terms,key) || throw(ArgumentError("material diffusion energy source contribution is missing"))
                correction_rates=terms[key]["rates_W"]
                diffusive .+= correction_rates
                delete!(terms,key)
            end
            delete!(terms,akey);delete!(terms,dkey)
            bytime=Dict{String,Any}()
            for (part,category) in partspecs
                bid=get(declared_boundaries,part,nothing);bid isa AbstractString && !isempty(strip(bid)) || throw(ArgumentError("face partition boundary id is invalid"))
                rows=Dict{String,Any}[];rates=Float64[];incoming=0.0;outgoing=0.0
                for k in eachindex(widths)
                    actualrows=filter(x->Float64(x["time_s"])==Float64(samples[k+1].time),measured["samples"])
                    isempty(actualrows) && throw(ArgumentError("face partition lacks an accepted sample"))
                    parts=Float64[-Float64(row[part*"_power_out_W"]) for row in actualrows]
                    all(isfinite,parts) || throw(ArgumentError("face partition has nonfinite actual power"))
                    push!(rates,sum(parts));incoming+=sum(max(x,0.0) for x in parts)*widths[k];outgoing+=sum(max(-x,0.0) for x in parts)*widths[k]
                    push!(rows,Dict("time_s"=>samples[k+1].time,"signed_into_power_W_parts"=>parts))
                end
                tid="face_"*part;amount=sum(rates[k]*widths[k] for k in eachindex(widths))
                add_term(eid,tid,tid,amount,rates;face_component="partition_"*part,source_operator=eeq)
                partition_terms[eid*"|"*tid]=Dict("id"=>String(bid),"category"=>category,"input"=>incoming,"output"=>outgoing,"per_step"=>rows,"partition"=>String(pid))
                bytime[part]=rates
            end
            checks=get!(result,"material_face_partition_checks",Dict{String,Any}())
            checkrows=Dict{String,Any}[];checks[String(pid)]=checkrows
            eop=candidate.operators[eeq]
            ename=String(only([name for (name,node) in eop.ast if node.op==:spatial_balance]))
            for k in eachindex(widths)
                a=bytime["material_advection"][k]+(haskey(bytime,"thermal_advection") ? bytime["thermal_advection"][k] : 0.0)
                d=bytime["material_diffusion"][k]+bytime["thermal_diffusion"][k]
                actualrows=filter(x->Float64(x["time_s"])==Float64(samples[k+1].time),measured["samples"])
                etrace=samples[k+1].equation_traces[eeq]
                totalface=Float64.(vec(etrace[ename*".face_flux_integrals"]))
                advface=Float64.(vec(etrace[ename*".relative_advection_flux_integrals"]))
                faceids=Int[row["face"] for row in actualrows]
                all(f->1<=f<=length(totalface) && f<=length(advface),faceids) ||
                    throw(ArgumentError("material partition face ids differ from actual energy traces"))
                gross_adv=sum(abs(Float64(row["material_advection_power_out_W"]))+
                              abs(Float64(row["thermal_advection_power_out_W"])) for row in actualrows)
                gross_parts=sum(abs(Float64(row["material_diffusion_power_out_W"]))+
                                abs(Float64(row["thermal_diffusion_power_out_W"])) for row in actualrows)
                # The saved diffusive face term is evaluated as total minus
                # advection. Both can be large even when the difference is
                # small; use their actual per-face magnitudes for roundoff.
                cancellation_gross=sum(abs(totalface[f])+abs(advface[f]) for f in faceids)
                if correction!==nothing
                    cop=candidate.operators[String(correction)]
                    cellsource=Float64.(vec(samples[k+1].operator_traces[cop.id][String(cop.root)]))
                    volumes=Float64.(vec(etrace[ename*".cell_measures"]))
                    length(cellsource)==length(volumes) || throw(DimensionMismatch("material diffusion source and actual cell geometry differ"))
                    factor=unit_conversion_factor(cop.outputs["value"].type.physical.unit,parse_si_unit("W/m^3"))
                    cancellation_gross+=sum(abs.(cellsource.*volumes.*factor))
                end
                atol=32eps(Float64)*cancellation_gross
                advection_limit=1e-9*max(abs(a),abs(advective[k]),gross_adv,1e-12)+atol
                diffusion_limit=1e-9*max(abs(d),abs(diffusive[k]),gross_parts,1e-12)+atol
                push!(checkrows,Dict("time_s"=>samples[k+1].time,"advection_difference_W"=>a-advective[k],
                    "diffusion_difference_W"=>d-diffusive[k],"advection_limit_W"=>advection_limit,
                    "diffusion_limit_W"=>diffusion_limit,"actual_cancellation_gross_W"=>cancellation_gross))
                abs(a-advective[k])<=advection_limit || throw(ArgumentError("material advection partition differs from actual face energy"))
                abs(d-diffusive[k])<=diffusion_limit || throw(ArgumentError("diffusion partitions differ from actual face energy"))
            end
            partition_data[String(pid)]=Dict("material_equation"=>mid,"energy_inventory"=>eid,"report"=>measured)
        end
        claims=get(contract,"component_claims",nothing)
        claims isa AbstractDict && Set(String.(keys(claims)))==Set(keys(inventories)) || throw(ArgumentError("component claims must cover all energy inventories"))
        function upstream(anchor)
            visited=Set{String}();todo=[anchor]
            while !isempty(todo)
                node=pop!(todo);node in visited && continue;push!(visited,node)
                for edge in candidate.connections;edge.target.operator==node && push!(todo,edge.source.operator);end
            end
            visited
        end
        dependencies=Dict(id=>upstream(anchor) for (id,anchor) in anchors)
        allclaims=String[];groups_by_id=Dict{String,String}();roles=Dict{String,String}()
        for (id,claim) in claims
            claim isa AbstractDict || throw(ArgumentError("energy component claim must be a table"))
            role=String(get(claim,"role",""));role in ("independent","field_component","interaction") ||
                throw(ArgumentError("energy component role requires independent, field_component or interaction"))
            group=get(claim,"group",role=="independent" ? String(id) : nothing)
            group isa AbstractString && !isempty(strip(group)) && lowercase(strip(group))!="unknown" ||
                throw(ArgumentError("grouped field energy requires a physical group"))
            derived_role=haskey(derived,id) ? String(get(derived[id],"role","")) :
                haskey(magnetic_owned,id) ? String(get(magnetic_owned[id],"role","")) : ""
            (role=="interaction") == (derived_role=="interaction") ||
                throw(ArgumentError("interaction claim does not match its actual derived inventory role"))
            roles[String(id)]=role;groups_by_id[String(id)]=String(group)
            parts=get(claim,"components",nothing);b=get(claim,"basis",nothing)
            parts isa AbstractVector && !isempty(parts) && all(x->x isa AbstractString && !isempty(strip(x)),parts) &&
                b isa AbstractString && !isempty(strip(b)) && lowercase(strip(b))!="unknown" || throw(ArgumentError("physical component claims need a basis"))
            append!(allclaims,String.(parts))
        end
        length(unique(allclaims))==length(allclaims) || throw(ArgumentError("physical component is owned more than once"))
        for id in keys(inventories)
            roles[id]=="interaction" || continue
            members=[other for other in keys(inventories) if groups_by_id[other]==groups_by_id[id] && roles[other]=="field_component"]
            length(members)>=2 || throw(ArgumentError("interaction energy requires at least two field components in its ownership group"))
            for member in members
                common=intersect(dependencies[id],dependencies[member])
                any(node->haskey(candidate.operators,node) && candidate.operators[node].kind==:state,common) ||
                    throw(ArgumentError("interaction and field component lack an actual shared state dependency"))
            end
        end
        component_records=get(get(native,"component_energy_account",Dict()),"components",Dict())
        function inventory_samples(id)
            if haskey(owned,id)
                inv=owned[id];eq=String(inv["equation"]);state=String(inv["state_operator"])
                op=candidate.operators[eq];nodes=[name for (name,node) in op.ast if node.op==:spatial_balance]
                length(nodes)==1 || throw(ArgumentError("owned spatial inventory has ambiguous geometry"));node=only(nodes)
                dim=Int(native["equations"][eq]["spatial_dimension"])
                factor=unit_conversion_factor(unit_multiply(candidate.operators[state].outputs["value"].type.physical.unit,
                    unit_power(parse_si_unit("m"),dim)),parse_si_unit("J"))
                spatial_values=Float64[]
                for s in samples
                    block=only(filter(b->b.operator_id==state,s.state_index.blocks))
                    q=Float64.(s.y[block.value_range]);v=Float64.(vec(s.equation_traces[eq][node*".cell_measures"]))
                    length(q)==length(v) && all(isfinite,q) && all(x->isfinite(x)&&x>0,v) || throw(ArgumentError("spatial inventory sample is invalid"))
                    push!(spatial_values,sum(q.*v)*factor)
                end
                return spatial_values
            elseif haskey(pointwise_owned,id)
                rows=get(pointwise_owned[id],"inventory_samples",nothing)
            elseif haskey(derived,id)
                rows=get(derived[id],"samples",nothing)
            elseif haskey(component_records,id)
                rows=get(component_records[id],"inventory_samples",nothing)
            elseif haskey(magnetic_owned,id)
                rows=get(magnetic_owned[id],"samples",nothing)
            else
                throw(ArgumentError("owned inventory has no actual sample provenance"))
            end
            rows isa AbstractVector && length(rows)==length(samples) || throw(ArgumentError("inventory sample count differs"))
            values=Float64[]
            for k in eachindex(samples)
                row=rows[k];t=Float64(row["time_s"]);v=Float64(row["value_J"])
                isfinite(t) && isfinite(v) && abs(t-samples[k].time)<=64eps(Float64)*max(abs(t),abs(samples[k].time),1.0) ||
                    throw(ArgumentError("inventory sample time or value differs"))
                push!(values,v)
            end
            values
        end
        sample_values=Dict(id=>inventory_samples(id) for id in keys(inventories))
        for group in unique(collect(values(groups_by_id)))
            members=[id for id in keys(inventories) if groups_by_id[id]==group]
            any(id->roles[id]=="interaction",members) || continue
            for k in eachindex(samples)
                components=[sample_values[id][k] for id in members];total=sum(components)
                total>=-1e-10*max(sum(abs,components),1e-12) || throw(ArgumentError("grouped field and interaction energy is negative"))
            end
        end
        views=get(contract,"derived_energy_views",Any[]);views isa AbstractVector || throw(ArgumentError("derived energy views must be an array"))
        verified_views=Dict{String,Any}[];view_ids=Set{String}()
        for view in views
            view isa AbstractDict || throw(ArgumentError("derived energy view must be a table"))
            all(k->haskey(view,k) && view[k] isa AbstractString && !isempty(strip(view[k])) && lowercase(strip(view[k]))!="unknown",("id","source_operator","source_port","basis")) ||
                throw(ArgumentError("derived energy view needs identity, source and physical basis"))
            vid=String(view["id"]);vid in view_ids && throw(ArgumentError("duplicate derived energy view"));push!(view_ids,vid)
            haskey(inventories,vid) && throw(ArgumentError("a derived view cannot also be an owned inventory"))
            members=get(view,"members",nothing)
            members isa AbstractVector && !isempty(members) && length(unique(members))==length(members) && all(id->haskey(inventories,id),members) ||
                throw(ArgumentError("derived energy view members must be unique actual inventories"))
            sid=String(view["source_operator"]);port=String(view["source_port"])
            haskey(candidate.operators,sid) && haskey(candidate.operators[sid].outputs,port) || throw(ArgumentError("derived view source is missing"))
            op=candidate.operators[sid];op.kind==:ast && length(op.outputs)==1 || throw(ArgumentError("derived view must be an actual typed scalar expression"))
            spec=op.outputs[port].type.physical;spec.shape.location==:global && isempty(spec.shape.component_extents) || throw(ArgumentError("derived energy view is not scalar"))
            unit_conversion_factor(spec.unit,parse_si_unit("J"));sid in values(anchors) && throw(ArgumentError("derived view source is already an owned inventory"))
            source_deps=upstream(sid)
            for id in members
                common=intersect(source_deps,dependencies[id]);any(n->haskey(candidate.operators,n) && candidate.operators[n].kind==:state,common) ||
                    throw(ArgumentError("derived view is not connected to each owned component state"))
            end
            leaf=(kind=:port,source_operator=sid,source_port=port,coefficient=1.0);worst=0.0
            for k in eachindex(samples)
                actual=only(sample_source_matrix(candidate,op,samples[k],leaf,1,1,parse_si_unit("J")))
                member_values=[sample_values[id][k] for id in members];expected=sum(member_values)
                relative=abs(actual-expected)/max(abs(actual),sum(abs,member_values),1e-12)
                relative<=1e-10 || throw(ArgumentError("derived view does not equal the actual component inventories"));worst=max(worst,relative)
            end
            push!(verified_views,Dict("id"=>vid,"source_operator"=>sid,"source_port"=>port,"members"=>String.(members),
                "basis"=>String(view["basis"]),"maximum_relative_difference"=>worst,"counted_as_inventory"=>false))
        end
        coverage=get(contract,"state_coverage",nothing)
        states=Set(b.operator_id for b in first(samples).state_index.blocks)
        coverage isa AbstractDict && Set(String.(keys(coverage)))==states || throw(ArgumentError("every actual state needs an explicit energy coverage declaration"))
        covered_inventories=Set{String}()
        for (state,item) in coverage
            item isa AbstractDict || throw(ArgumentError("state coverage must be a table"))
            b=get(item,"basis",nothing);b isa AbstractString && !isempty(strip(b)) && lowercase(strip(b))!="unknown" || throw(ArgumentError("state coverage needs a physical basis"))
            role=get(item,"role","")
            if role=="accounted"
                ids=get(item,"inventories",nothing)
                ids isa AbstractVector && !isempty(ids) && all(id->haskey(dependencies,id) && String(state) in dependencies[id],ids) ||
                    throw(ArgumentError("accounted state must connect to each named energy inventory"))
                union!(covered_inventories,String.(ids))
            elseif role!="no_energy_inventory"
                throw(ArgumentError("unknown state coverage role"))
            else
                op=candidate.operators[String(state)]
                signal=op.layer=="G3" && get(op.metadata,"account_class","") in ("sensor_state","actuator_state")
                if !signal && get(op.metadata,"state_role","")=="differential" &&
                        _law_energy_inventory(op.outputs["value"].type)
                    result["conservation_admission"]="unphysical_open_reservoir"
                    throw(ArgumentError("energy state $state requires a connected inventory balance"))
                end
            end
        end
        covered_inventories==Set(keys(inventories)) || throw(ArgumentError("every energy inventory needs at least one connected covered state"))
        for (id,inv) in owned
            state=String(inv["state_operator"]);item=coverage[state]
            get(item,"role","")=="accounted" && id in get(item,"inventories",String[]) ||
                throw(ArgumentError("owned spatial energy state must be covered by its actual inventory"))
        end
        point_material=native_inventory_declarations(candidate);spatial_material=native_spatial_material_source_declarations(candidate)
        isempty(intersect(Set(keys(point_material)),Set(keys(spatial_material)))) || throw(ArgumentError("material inventory ids overlap"))
        material_declarations=merge(point_material,spatial_material)
        material=get(native,"declared_inventory_account",nothing)
        material_source_links=Dict{String,Any}[];reaction_energy_links=Dict{String,Any}[];actual_reactions=nothing
        views=Dict{String,Any}("status"=>"not_applicable","views"=>Dict())
        isempty(material_declarations) && any(op->haskey(op.metadata,"native_material_aggregate_view"),values(candidate.operators)) &&
            throw(ArgumentError("aggregate material view requires actual declared component inventories"))
        if !isempty(material_declarations)
            material isa AbstractDict && get(material,"status","")=="partial" || throw(ArgumentError("declared material account is incomplete"))
            # Do not trust supplied summary totals to prove material is absent:
            # recompute from the actual state/rate samples and declarations.
            material=native_rebuild_material_account(candidate,samples)
            get(material,"status","")=="partial" || throw(ArgumentError("actual material account is incomplete"))
            views=native_material_aggregate_view_report(candidate,samples,material)
            get(views,"status","") in ("partial","not_applicable") || throw(ArgumentError("declared aggregate material view is incomplete"))
            result["material_aggregate_views"]=views
            kinetic=native_kinetic_identity_report(candidate,samples,material,views)
            result["kinetic_identity"]=kinetic
            get(kinetic,"status","") in ("partial","not_applicable") || throw(ArgumentError("actual kinetic identity is incomplete"))
            specific_views=native_material_specific_energy_view_report(candidate,samples,material,native)
            get(specific_views,"status","") in ("computed","not_applicable") || throw(ArgumentError("declared material-specific energy state identity is incomplete"))
            result["material_specific_energy_views"]=specific_views
            for r in values(get(material,"inventories",Dict()))
                get(r,"status","")=="computed" && get(r,"physical_source_categories","")=="declared" ||
                    throw(ArgumentError("material inventory source categories are unknown"))
            end
            alpha=native_alpha_collision_exchange_report(candidate,samples,material,decompositions)
            get(alpha,"status","") in ("partial","not_applicable") || throw(ArgumentError("actual alpha collision exchange is incomplete"))
            result["alpha_collision_exchange"]=alpha
            material_source_links=native_material_source_energy_links(candidate,samples,native,material,contract;
                prevalidated=get(alpha,"material_source_links",Dict{String,Any}[]))
            append!(material_source_links,get(kinetic,"material_source_links",Dict{String,Any}[]))
            reaction_declarations=native_reaction_declarations(candidate)
            isempty(reaction_declarations) || (actual_reactions=native_declared_reaction_report(candidate,material,reaction_declarations))
            reaction_energy_links=native_reaction_energy_links(candidate,samples,native,material,
                actual_reactions isa AbstractDict ? actual_reactions : Dict(),contract;
                prevalidated=get(alpha,"reaction_energy_links",Dict{String,Any}[]),
                include_zero=system_uses_fusion_q(native_objective_task(candidate)))
        elseif !isempty(get(contract,"material_source_links",Any[]))
            throw(ArgumentError("material source links require actual declared material inventories"))
        end
        partition_covered=Set{String}()
        for p in values(partition_data)
            meq=String(p["material_equation"]);op=candidate.operators[meq]
            if haskey(op.metadata,"native_spatial_material_inventory")
                material isa AbstractDict || throw(ArgumentError("face partition material inventory is absent"))
                mid=String(get(op.metadata["native_spatial_material_inventory"],"id",meq))
                haskey(material["inventories"],mid) || throw(ArgumentError("face partition material source account is absent"))
                push!(partition_covered,meq)
            else
                view=get(get(views,"views",Dict()),meq,nothing)
                view isa AbstractDict && get(view,"status","")=="computed" || throw(ArgumentError("face partition aggregate material view is not verified"))
                for mid in view["components"]
                    inv=material["inventories"][mid];push!(partition_covered,String(inv["equation"]))
                end
            end
        end
        material_face_links=native_material_face_energy_links(candidate,samples,native,contract;
            source_links=material_source_links,material_account=material,reaction_account=actual_reactions,partition_covered=partition_covered)
        boundaries=get(get(native,"energy_boundary_account",Dict()),"boundaries",Dict())
        links=get(get(native,"energy_boundary_inventory_links",Dict()),"links",Dict())
        Set(keys(boundaries))==Set(keys(links)) || throw(ArgumentError("native boundary links are incomplete"))
        categories=get(contract,"boundary_categories",nothing)
        categories isa AbstractDict && Set(String.(keys(categories)))==Set(["electric","heat","mechanical","material"]) ||
            throw(ArgumentError("all four boundary categories require explicit declarations"))
        boundary_records=Dict{String,Any}()
        for (id,b) in boundaries
            link=links[id];get(b,"status","")=="computed" && get(link,"status","")=="computed" || throw(ArgumentError("native boundary or its inventory link is incomplete"))
            boundary_records[String(id)]=Dict("status"=>"computed","unit"=>"J","processes"=>String[],
                "energy_input_J"=>Float64(b["input"]),"energy_output_J"=>Float64(b["output"]),"category"=>String(b["category"]),"domain"=>String(b["category"]))
        end
        classifications=get(contract,"contributions",nothing)
        classifications isa AbstractVector || throw(ArgumentError("system contribution classification is missing"))
        seen=Set{String}();boundary_claims=Set{String}();groups=Dict{String,Any}();boundary_series=Dict{String,Any}();process_sources=Dict{String,Set{String}}()
        boundary_roundoff_bounds=Dict{String,Float64}()
        for item in classifications
            item isa AbstractDict || throw(ArgumentError("contribution classification must be a table"))
            inv=String(get(item,"inventory",""));tid=String(get(item,"term",""));key=inv*"|"*tid
            haskey(terms,key) && !(key in seen) || throw(ArgumentError("unknown or duplicate actual contribution $key"));push!(seen,key)
            process=String(get(item,"process",""));kind=String(get(item,"kind",""));b=get(item,"basis",nothing)
            !isempty(process) && kind in ("boundary","internal_exchange","numerical_exchange","release","closed_face","zero_source") && b isa AbstractString && !isempty(strip(b)) && lowercase(strip(b))!="unknown" ||
                throw(ArgumentError("contribution requires process, physical kind and basis"))
            term=terms[key];bid=String(get(item,"boundary_id",""))
            sourceid=String(get(term,"source_operator",""))
            if !isempty(sourceid) && haskey(candidate.operators,sourceid)
                push!(get!(process_sources,process,Set{String}()),sourceid)
            end
            component=term["face_component"]
            material_link=filter(x->x["energy_inventory"]==inv && x["energy_term"]==tid,material_source_links)
            if !isempty(material_link)
                length(material_link)==1 && isempty(component) && process==only(material_link)["process"] ||
                    throw(ArgumentError("linked material energy must be the same declared material process"))
                category=only(material_link)["material_category"]
                if category=="material_boundary"
                    kind=="boundary" && haskey(boundary_records,bid) && boundary_records[bid]["category"]=="material" ||
                        throw(ArgumentError("linked material energy must be the same declared material boundary process"))
                else
                    kind=="internal_exchange" && isempty(bid) || throw(ArgumentError("internal material energy must be an internal exchange"))
                end
            elseif kind=="boundary" && isempty(component) && haskey(boundary_records,bid) && boundary_records[bid]["category"]=="material"
                kinetic_face=get(get(result,"kinetic_identity",Dict()),"status","")=="partial" &&
                    get(get(boundaries,bid,Dict()),"source_kind","")=="kinetic_face_integral" &&
                    get(get(links,bid,Dict()),"inventory_id","")==inv && get(get(links,bid,Dict()),"term_lineage","")==term["lineage"]
                kinetic_face || throw(ArgumentError("material energy boundary lacks a verified source association"))
            end
            !isempty(component) && !(kind in ("boundary","closed_face")) && throw(ArgumentError("open-face energy must be a boundary contribution"))
            if kind=="zero_source"
                isempty(component) && isempty(bid) && all(iszero,term["rates_W"]) && iszero(term["amount_J"]) ||
                    throw(ArgumentError("zero-source claim must match every actual source sample"))
                continue
            end
            if kind=="closed_face"
                !isempty(component) && isempty(bid) || throw(ArgumentError("closed face needs an actual face component and no boundary"))
                startswith(component,"partition_") && throw(ArgumentError("an open partition cannot be classified as a closed face"))
                equation=String(faces[inv]["equation"])
                all(x->x!="open",get(candidate.operators[equation].metadata,"boundary_kinds",String[])) ||
                    throw(ArgumentError("closed face claim conflicts with declared open faces"))
                all(s->all(iszero,s[component*"_signed_into_W"]),faces[inv]["per_step"]) ||
                    throw(ArgumentError("closed face has nonzero actual flux"))
                continue
            end
            if kind=="boundary"
                series=nothing
                if !isempty(component)
                    category=String(get(item,"category",""));category in ("heat","material","mechanical") || throw(ArgumentError("boundary needs an explicit physical category"))
                    !isempty(bid) && !haskey(boundary_records,bid) || throw(ArgumentError("face boundary id is missing or repeated"))
                    if component=="magnetic_geometry"
                        category=="mechanical" || throw(ArgumentError("moving magnetic geometry must be a mechanical boundary"))
                        part=get(magnetic_boundaries,bid,nothing)
                        part isa AbstractDict && part["inventory"]==inv && part["term"]==tid || throw(ArgumentError("moving field work boundary differs from actual geometry"))
                        boundary_records[bid]=Dict("status"=>"computed","unit"=>"J","processes"=>String[],
                            "energy_input_J"=>Float64(part["input"]),"energy_output_J"=>Float64(part["output"]),"category"=>category,"domain"=>category)
                        series=part["per_step"]
                    elseif startswith(component,"partition_")
                        part=get(partition_terms,key,nothing)
                        part isa AbstractDict && get(part,"id","")==bid && get(part,"category","")==category ||
                            throw(ArgumentError("face partition boundary does not match the actual declared component"))
                        boundary_records[bid]=Dict("status"=>"computed","unit"=>"J","processes"=>String[],
                            "energy_input_J"=>Float64(part["input"]),"energy_output_J"=>Float64(part["output"]),"category"=>category,"domain"=>category)
                        series=part["per_step"]
                    else
                        category in ("heat","material") || throw(ArgumentError("FV face boundary needs heat or material category"))
                        component=="advection" && category!="material" && throw(ArgumentError("advected energy needs material-flow association"))
                        verified=filter(x->x["energy_inventory"]==inv && x["energy_term"]==tid,material_face_links)
                        category=="material" && length(verified)!=1 &&
                            throw(ArgumentError("material face energy is not linked to a verified material flow"))
                        category!="material" && !isempty(verified) && throw(ArgumentError("verified material face must use the material boundary category"))
                        channel=faces[inv]["components"][component]
                        boundary_records[bid]=Dict("status"=>"computed","unit"=>"J","processes"=>String[],
                            "energy_input_J"=>Float64(channel["input"]),"energy_output_J"=>Float64(channel["output"]),"category"=>category,"domain"=>category)
                        series=[Dict("time_s"=>row["time_s"],"signed_into_power_W_parts"=>row[component*"_signed_into_W"]) for row in faces[inv]["per_step"]]
                    end
                else
                    haskey(boundary_records,bid) && haskey(links,bid) || throw(ArgumentError("contribution has no actual boundary link"))
                    link=links[bid]
                    get(link,"inventory_id","")==inv && get(link,"term_lineage","")==term["lineage"] || throw(ArgumentError("boundary link does not identify the actual contribution"))
                    recorded=get(boundaries[bid],"per_step",nothing)
                    recorded isa AbstractVector && length(recorded)==length(widths) || throw(ArgumentError("boundary power samples are missing"))
                    series=recorded
                    for k in eachindex(widths)
                        row=recorded[k];time=Float64(row["time_s"]);sampletime=Float64(samples[k+1].time)
                        abs(time-sampletime)<=64eps(Float64)*max(abs(time),abs(sampletime),1.0) || throw(ArgumentError("boundary and contribution times differ"))
                        parts=Float64.(row["signed_into_power_W_parts"]);all(isfinite,parts) || throw(ArgumentError("boundary sample is nonfinite"))
                        actual=term["rates_W"][k]
                        comparison=_native_boundary_step_comparison(candidate,samples[k+1],boundaries[bid],actual,parts)
                        if abs(comparison.difference)>comparison.limit
                            result["boundary_failure_context"]=Dict("boundary"=>bid,"inventory"=>inv,"term"=>tid,
                                "time_s"=>time,"actual_W"=>actual,"boundary_W"=>comparison.power,
                                "difference_W"=>comparison.difference,"limit_W"=>comparison.limit,
                                "relative_tolerance"=>comparison.relative_tolerance,
                                "actual_source_gross_W"=>comparison.actual_source_gross_W,"roundoff_bound_W"=>comparison.roundoff_bound_W)
                            throw(ArgumentError("boundary and actual contribution differ on an accepted step"))
                        end
                    end
                end
                bid in boundary_claims && throw(ArgumentError("an external boundary is claimed by multiple contributions"))
                push!(boundary_claims,bid)
                series isa AbstractVector && length(series)==length(widths) || throw(ArgumentError("boundary series is missing actual steps"))
                roundoff_J=0.0
                for k in eachindex(widths)
                    row=series[k];time=Float64(row["time_s"]);parts=Float64.(row["signed_into_power_W_parts"])
                    abs(time-samples[k+1].time)<=64eps(Float64)*max(abs(time),abs(samples[k+1].time),1.0) && all(isfinite,parts) ||
                        throw(ArgumentError("boundary series does not match actual accepted samples"))
                    actual=term["rates_W"][k]
                    comparison=_native_boundary_step_comparison(candidate,samples[k+1],get(boundaries,bid,nothing),actual,parts)
                    if abs(comparison.difference)>comparison.limit
                        result["boundary_failure_context"]=Dict("boundary"=>bid,"inventory"=>inv,"term"=>tid,
                            "time_s"=>time,"actual_W"=>actual,"boundary_W"=>comparison.power,
                            "difference_W"=>comparison.difference,"limit_W"=>comparison.limit,
                            "relative_tolerance"=>comparison.relative_tolerance,
                            "actual_source_gross_W"=>comparison.actual_source_gross_W,"roundoff_bound_W"=>comparison.roundoff_bound_W)
                        throw(ArgumentError("boundary series differs from the actual contribution"))
                    end
                    roundoff_J+=comparison.roundoff_bound_W*widths[k]
                end
                roundoff_J>0 && (boundary_roundoff_bounds[bid]=roundoff_J)
                boundary_series[bid]=series
            else
                isempty(bid) || throw(ArgumentError("non-boundary process cannot name an external boundary"))
            end
            group=get!(groups,process) do;Dict{String,Any}("kind"=>kind,"amounts_J"=>Float64[],"rates"=>Vector{Float64}[],"boundary_ids"=>String[]);end
            group["kind"]==kind || throw(ArgumentError("process contributions disagree on kind"))
            push!(group["amounts_J"],term["amount_J"]);push!(group["rates"],term["rates_W"])
            kind=="boundary" && !(bid in group["boundary_ids"]) && push!(group["boundary_ids"],bid)
        end
        seen==Set(keys(terms)) || throw(ArgumentError("actual native energy contributions are missing classifications"))
        for (name,item) in categories
            item isa AbstractDict && get(item,"basis",nothing) isa AbstractString && !isempty(strip(item["basis"])) &&
                lowercase(strip(item["basis"]))!="unknown" || throw(ArgumentError("boundary category $name lacks a basis"))
            ids=sort!([id for (id,b) in boundary_records if b["category"]==name]);declared=get(item,"boundaries",nothing)
            declared isa AbstractVector && Set(String.(declared))==Set(ids) && length(unique(declared))==length(declared) ||
                throw(ArgumentError("boundary category $name does not cover its actual boundaries"))
        end
        exchanges=Dict{String,Any}();numerical_exchanges=Dict{String,Any}();releases=Dict{String,Float64}();processes=Dict{String,Any}()
        for (id,g) in groups
            amounts=g["amounts_J"];kind=g["kind"]
            if kind in ("internal_exchange","numerical_exchange")
                if kind=="numerical_exchange"
                    verified=[x for x in values(get(get(result,"kinetic_identity",Dict()),"identities",Dict()))
                        if get(x,"status","")=="computed" && get(x,"numerical_exchange_verified",false)===true &&
                           get(x,"numerical_exchange_process","")==id]
                    length(verified)==1 && length(amounts)==2 ||
                        throw(ArgumentError("numerical exchange lacks one verified actual kinetic/thermal pair"))
                    Set(get(process_sources,id,Set{String}()))==Set(String.(verified[1]["numerical_exchange_sources"])) ||
                        throw(ArgumentError("numerical exchange sources differ from the verified actual pair"))
                end
                for k in eachindex(widths)
                    values=[r[k] for r in g["rates"]];abs(sum(values))<=tolerance*max(sum(abs,values),1e-12) ||
                        throw(ArgumentError("internal exchange $id does not cancel on every actual step"))
                end
                target=kind=="numerical_exchange" ? numerical_exchanges : exchanges
                target[id]=Dict("net_J"=>sum(amounts),"gross_J"=>sum(abs,amounts),
                    "kind"=>kind,"basis"=>(kind=="numerical_exchange" ? "explicit numerical transfer; not a physical loss or release" : "actual internal exchange"))
            elseif kind=="release";releases[id]=sum(amounts);end
            if kind=="boundary"
                for bid in g["boundary_ids"];push!(boundary_records[bid]["processes"],id);end
            end
            processes[id]=Dict("kind"=>kind,"amounts_J"=>amounts,"boundary_ids"=>g["boundary_ids"])
        end
        ids=sort!(collect(keys(inventories)));bids=sort!(collect(keys(boundary_records)))
        result["boundary_process_roundoff_bounds_J"]=boundary_roundoff_bounds
        snapshot=system_accounting_snapshot(inventories,[boundary_records[id] for id in bids],
            merge(exchanges,numerical_exchanges),releases,groups_by_id;
            tolerance,processes,boundary_ids=bids,boundary_roundoff_bounds)
        category_totals=Dict(name=>Dict("input_J"=>sum((r["energy_input_J"] for r in values(boundary_records) if r["category"]==name);init=0.0),
            "output_J"=>sum((r["energy_output_J"] for r in values(boundary_records) if r["category"]==name);init=0.0),
            "basis"=>String(categories[name]["basis"])) for name in ("electric","heat","mechanical","material"))
        uses=get(contract,"boundary_uses",nothing)
        definitions=get(contract,"gains",nothing)
        merge!(result,system_energy_summary(snapshot,boundary_records,uses,definitions,releases))
        if haskey(native_objective_task(candidate),"cycle_evaluation")
            result["cycle_inventory_samples_J"]=Dict(group=>sum(sample_values[id] for id in keys(inventories)
                if groups_by_id[id]==group) for group in unique(values(groups_by_id)))
        end
        merge!(result,Dict("scope"=>String(scope),"basis"=>String(basis),
            "inventories"=>inventories,"boundaries"=>boundary_records,"boundary_series"=>boundary_series,
            "boundary_categories"=>category_totals,
            "boundary_uses"=>(uses isa AbstractDict ? uses : "unknown"),
            "resource_identity_projection"=>get(contract,"resource_identity_projection","not_declared"),
            "fixed_resource_contract"=>get(contract,"fixed_resource_contract","not_declared"),
            "gain_definitions"=>(definitions isa AbstractVector ? definitions : Any[]),
            "gain_definitions_status"=>(definitions===nothing || isempty(definitions) ? "not_evaluated" : "declared"),
            "internal_exchange"=>exchanges,"numerical_exchange"=>numerical_exchanges,"numerical_exchange_gross_J"=>snapshot.numerical_gross_J,
            "derived_energy_views"=>verified_views,
            "process_sources"=>Dict(k=>sort!(collect(v)) for (k,v) in process_sources),
            "material_source_links"=>material_source_links,
            "reaction_energy_links"=>reaction_energy_links,
            "reaction_accounts"=>get(something(actual_reactions,Dict()),"reactions",Dict()),
            "material_face_partitions"=>partition_data,
            "material_face_links"=>material_face_links,
            "note"=>"declared model boundary only; finite-window external net includes waste and excludes reset; no cycle or full evaluation inferred"))
    catch err
        (is_physical_input_error(err) || err isa KeyError) || rethrow()
        result["reason"]=sprint(showerror,err);push!(issues,result["reason"])
    end
    result["issues"]=issues;result
end
