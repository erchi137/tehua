"""Read and check the input step consumed by the later actual sample."""
function _native_kinetic_interval_step(candidate::Candidate,previous::Evaluation,sample::Evaluation,
                                       source_id::AbstractString,port::AbstractString)
    dt=sample.time-previous.time
    dt>0 && isfinite(dt) || throw(ArgumentError("numerical exchange has an invalid actual step"))
    stepop=candidate.operators[String(source_id)]
    stepleaf=(kind=:port,source_operator=String(source_id),source_port=String(port),coefficient=1.0)
    declared=only(sample_source_matrix(candidate,stepop,sample,stepleaf,1,1,parse_si_unit("s")))
    declared isa Real && isapprox(Float64(declared),dt;rtol=1e-10,atol=0) ||
        throw(ArgumentError("numerical exchange step differs from the actual trajectory"))
    dt
end

"""Verify a derived bulk-kinetic identity against both actual solved residuals.

The adapter checks every component source association, actual
number/momentum open-face flux, pressure and mixing connections, derived energy
and the complete weighted residual at every accepted sample. It supplies
provenance, not invented loss terms or a device-level conclusion.
"""
function native_kinetic_identity_report(candidate::Candidate,samples::AbstractVector{<:Evaluation},material::AbstractDict,views::AbstractDict;
                                        tolerance::Real=1e-9)
    records=Dict{String,Any}();issues=String[];linked=Dict{String,Any}[]
    source(id,port)=begin
        edges=filter(e->e.target.operator==id && e.target.port==port,candidate.connections)
        length(edges)==1 || throw(ArgumentError("kinetic identity connection is missing or ambiguous"));only(edges).source
    end
    same(a,b)=a.operator==b.operator && a.port==b.port
    for (id,op) in candidate.operators
        spec=get(op.metadata,"native_kinetic_identity",nothing);spec===nothing && continue
        record=Dict{String,Any}("status"=>"incomplete");records[id]=record
        try
            spec isa AbstractDict && all(k->get(spec,k,nothing) isa AbstractString && !isempty(strip(spec[k])),
                ("particle_equation","momentum_equation","mixing_operator","face_operator","energy_operator","storage_operator","inventory_id","material_momentum_port","basis")) ||
                throw(ArgumentError("kinetic identity declaration is incomplete"))
            np=String(spec["particle_equation"]);mp=String(spec["momentum_equation"])
            ne=candidate.operators[np];me=candidate.operators[mp]
            ne.kind==:equation && me.kind==:equation && ne.ast[ne.root].op==:spatial_balance && me.ast[me.root].op==:spatial_balance ||
                throw(ArgumentError("kinetic identity requires actual spatial number and momentum equations"))
            material_view=get(get(views,"views",Dict()),np,nothing)
            material_view isa AbstractDict && get(material_view,"status","")=="computed" || throw(ArgumentError("kinetic ion composition view is not verified"))
            faceid=String(spec["face_operator"]);face=candidate.operators[faceid]
            face.kind==:ast && face.root!==nothing && face.ast[face.root].op==:spatial_kinetic_boundary_power ||
                throw(ArgumentError("actual kinetic boundary primitive is missing"))
            for (owner,port,kport) in ((np,"field","number"),(mp,"momentum","momentum"),(np,"boundary","boundary_number"),
                (mp,"boundary","boundary_momentum"),(mp,"coordinates","coordinates"),(mp,"connectivity","connectivity"),
                (mp,"velocity","velocity"),(mp,"mesh_velocity","mesh_velocity"),(np,"diffusivity","number_diffusion"),(mp,"diffusivity","momentum_diffusion"))
                same(source(owner,port),source(faceid,kport)) || throw(ArgumentError("kinetic boundary primitive does not consume actual residual inputs"))
            end
            _native_kinetic_boundary_match(ne,me,face)
            momentum_state=source(mp,"momentum");number_state=source(np,"field");vref=source(mp,"velocity")
            vop=candidate.operators[vref.operator]
            vop.kind==:ast && vop.root!==nothing && vop.ast[vop.root].op==:matter_velocity || throw(ArgumentError("kinetic velocity is not the actual matter closure"))
            vargs=vop.ast[vop.root].args;length(vargs)==3 && all(x->startswith(String(x),"\$"),vargs) || throw(ArgumentError("kinetic velocity operands are missing"))
            same(source(vop.id,String(vargs[1])[2:end]),number_state) && same(source(vop.id,String(vargs[2])[2:end]),momentum_state) &&
                same(source(vop.id,String(vargs[3])[2:end]),source(faceid,"ion_mass")) || throw(ArgumentError("kinetic velocity state or mass connection differs"))
            materialref=source(mp,String(spec["material_momentum_port"]));materialop=candidate.operators[materialref.operator]
            materialop.kind==:ast && materialop.root!==nothing && materialop.ast[materialop.root].op==:matter_comoving_momentum_source &&
                same(source(materialop.id,"rate"),source(np,"source")) && same(source(materialop.id,"velocity"),vref) &&
                same(source(materialop.id,"mass"),source(faceid,"ion_mass")) ||
                throw(ArgumentError("kinetic material momentum does not consume the actual ion source, velocity and mass"))
            processes=get(spec,"processes",nothing);processes isa AbstractVector && !isempty(processes) || throw(ArgumentError("kinetic process list is missing"))
            leaves=equation_source_leaves(candidate,op,String(op.root));storage=filter(x->x.reference=="\$storage" && x.coefficient==1.0,leaves)
            length(storage)==1 && same(source(id,"storage"),(operator=String(spec["storage_operator"]),port="value")) ||
                throw(ArgumentError("kinetic storage term is not actual connected storage"))
            actualterms=Dict{String,Any}();kinetic_components=Dict{String,String}()
            for process in processes
                process isa AbstractDict || throw(ArgumentError("kinetic process must be a table"))
                all(k->get(process,k,nothing) isa AbstractString && !isempty(strip(process[k])),("port","source","process","kind")) ||
                    throw(ArgumentError("kinetic process declaration is incomplete"))
                port=String(process["port"]);ref=source(id,port)
                ref.operator*"."*ref.port==process["source"] || throw(ArgumentError("kinetic process source differs from actual connection"))
                rows=filter(x->x.kind==:port && x.reference=="\$"*port,leaves);length(rows)==1 || throw(ArgumentError("kinetic process must occur once"))
                coefficient=get(process,"coefficient",nothing)
                coefficient isa Real && isfinite(coefficient) && only(rows).coefficient == -Float64(coefficient) ||
                    throw(ArgumentError("kinetic identity process sign differs"))
                haskey(actualterms,port) && throw(ArgumentError("duplicate kinetic process port"));actualterms[port]=only(rows)
                if get(process,"kind","")=="boundary" && haskey(process,"boundary_id")
                    power=candidate.operators[ref.operator]
                    declarations=get(power.metadata,"native_energy_boundaries",Any[])
                    rows_boundary=filter(x->x isa AbstractDict && get(x,"id","")==process["boundary_id"] &&
                        get(x,"source_kind","")=="kinetic_face_integral",declarations)
                    if !isempty(rows_boundary)
                        length(rows_boundary)==1 && power.kind==:ast && power.root!==nothing &&
                            power.ast[power.root].op==:cell_integral || throw(ArgumentError("kinetic face boundary power is ambiguous"))
                        density=source(power.id,"density");part=candidate.operators[density.operator]
                        part.kind==:ast && part.root!==nothing && density.port=="value" &&
                            haskey(part.outputs,density.port) && part.ast[part.root].op==:spatial_kinetic_boundary_power ||
                            throw(ArgumentError("kinetic boundary does not consume a face-power primitive"))
                        _native_kinetic_boundary_match(ne,me,part)
                        same(source(part.id,"ion_mass"),source(faceid,"ion_mass")) ||
                            throw(ArgumentError("kinetic boundary component uses a different mass"))
                        for (owner,input,kport) in ((np,"field","number"),(mp,"momentum","momentum"),
                            (np,"boundary","boundary_number"),(mp,"boundary","boundary_momentum"),
                            (mp,"coordinates","coordinates"),(mp,"connectivity","connectivity"),
                            (mp,"velocity","velocity"),(mp,"mesh_velocity","mesh_velocity"),
                            (np,"diffusivity","number_diffusion"),(mp,"diffusivity","momentum_diffusion"))
                            same(source(owner,input),source(part.id,kport)) ||
                                throw(ArgumentError("kinetic boundary component does not use the actual residual inputs"))
                        end
                        component=String(get(part.metadata,"kinetic_boundary_component","all"))
                        component in ("all","matched","mixed") && !haskey(kinetic_components,component) ||
                            throw(ArgumentError("kinetic boundary component is invalid or duplicated"))
                        category=String(get(only(rows_boundary),"category",""))
                        category==(component=="mixed" ? "mechanical" : "material") ||
                            throw(ArgumentError("kinetic boundary category differs from its actual face component"))
                        kinetic_components[component]=part.id
                    end
                end
            end
            length(actualterms)+1==length(leaves) || throw(ArgumentError("kinetic identity has undeclared terms"))
            number_kinds=String.(ne.metadata["boundary_kinds"]);momentum_kinds=String.(me.metadata["boundary_kinds"])
            has_mixed=any(((a=="open")!=(b=="open")) for (a,b) in zip(number_kinds,momentum_kinds))
            has_matched=any(a==b=="open" for (a,b) in zip(number_kinds,momentum_kinds))
            expected_components=has_mixed ? Set(has_matched ? ("mixed","matched") : ("mixed",)) : Set(("all",))
            Set(keys(kinetic_components))==expected_components ||
                throw(ArgumentError("kinetic face categories do not cover actual mixed and material boundaries exactly once"))
            links=get(spec,"material_links",nothing);links isa AbstractVector || throw(ArgumentError("kinetic material source associations are missing"))
            expected=Set{Tuple{String,String}}()
            for iid in material_view["components"],entry in material["inventories"][iid]["declared_source_classifications"]
                push!(expected,(String(iid),String(entry["lineage"])))
            end
            seen=Set{Tuple{String,String}}();local_links=Dict{String,Any}[]
            for link in links
                iid=String(link["material_inventory"]);line=String(link["material_lineage"]);pair=(iid,line)
                pair in expected && !(pair in seen) || throw(ArgumentError("kinetic material source is missing or repeated"));push!(seen,pair)
                inventory=material["inventories"][iid];entry=only(filter(x->get(x,"lineage","")==line,inventory["declared_source_classifications"]))
                productid=String(link["energy_product"]);product=candidate.operators[productid]
                product.kind==:ast && product.root!==nothing && product.ast[product.root].op==:multiply || throw(ArgumentError("kinetic material source must be an actual product"))
                flow=source(productid,"flow");flow.operator==entry["source_operator"] && flow.port==entry["source_port"] ||
                    throw(ArgumentError("kinetic material product does not consume its actual particle source"))
                Float64(link["coefficient"])==Float64(entry["coefficient"]) || throw(ArgumentError("kinetic material source coefficient differs"))
                powerid=String(link["power_operator"]);power=candidate.operators[powerid]
                power.kind==:ast && power.root!==nothing && power.ast[power.root].op==:cell_integral && same(source(powerid,"density"),(operator=productid,port="value")) ||
                    throw(ArgumentError("kinetic material power is not the actual integral of its source"))
                matches=filter(x->get(x,"source","")==powerid*".value",processes);length(matches)==1 || throw(ArgumentError("kinetic material power is not one identity process"))
                item=only(matches);String(item["process"])==String(link["process"]) && Float64(item["coefficient"])==Float64(link["coefficient"]) ||
                    throw(ArgumentError("kinetic material process classification differs"))
                if entry["category"] in ("material_boundary","internal_exchange")
                    push!(local_links,Dict("material_inventory"=>iid,"material_lineage"=>line,"energy_inventory"=>String(spec["inventory_id"]),
                        "energy_term"=>actualterms[String(item["port"])].id,"species"=>String(inventory["species"]),
                        "process"=>String(entry["process"]),"material_category"=>String(entry["category"]),"basis"=>String(spec["basis"])))
                end
            end
            seen==expected || throw(ArgumentError("kinetic identity omits a declared actual ion source"))
            temporal=get(spec,"numerical_temporal_exchange",nothing)
            if temporal!==nothing
                temporal isa AbstractDict && all(k->get(temporal,k,nothing) isa AbstractString && !isempty(strip(temporal[k])),
                    ("operator","power_operator","thermal_equation","thermal_port","storage_port","identity_port","step_source","process","basis")) ||
                    throw(ArgumentError("numerical temporal exchange declaration is incomplete"))
                qid=String(temporal["operator"]);qid in keys(candidate.operators) || throw(ArgumentError("actual numerical exchange operator is missing"))
                same(source(qid,"number"),number_state) && same(source(qid,"momentum"),momentum_state) &&
                    same(source(qid,"number_rate"),source(np,"rate")) && same(source(qid,"momentum_rate"),source(mp,"rate")) &&
                    same(source(qid,"velocity"),vref) && same(source(qid,"mass"),source(faceid,"ion_mass")) ||
                    throw(ArgumentError("numerical exchange does not consume actual kinetic states and rates"))
                stepref=source(qid,"dt")
                stepref.operator*"."*stepref.port==String(temporal["step_source"]) || throw(ArgumentError("numerical step source differs"))
                qref=(operator=qid,port="value")
                same(source(String(temporal["thermal_equation"]),String(temporal["thermal_port"])),qref) ||
                    throw(ArgumentError("numerical exchange does not reach the actual thermal balance"))
                storage_integral=candidate.operators[String(spec["storage_operator"])]
                storage_integral.kind==:ast && storage_integral.root!==nothing &&
                    storage_integral.ast[storage_integral.root].op==:cell_integral ||
                    throw(ArgumentError("kinetic storage is not the actual cell integral"))
                storage_density=source(String(spec["storage_operator"]),"density").operator
                same(source(storage_density,String(temporal["storage_port"])),qref) ||
                    throw(ArgumentError("kinetic storage does not consume the actual numerical exchange"))
                powerid=String(temporal["power_operator"])
                same(source(powerid,"density"),qref) &&
                    same(source(id,String(temporal["identity_port"])),(operator=powerid,port="value")) ||
                    throw(ArgumentError("kinetic numerical process does not consume the actual exchange integral"))
            end
            worst=0.0;energyleaf=(kind=:port,source_operator=String(spec["energy_operator"]),source_port="value",coefficient=1.0)
            energyop=candidate.operators[energyleaf.source_operator]
            vleaf=(kind=:port,source_operator=vref.operator,source_port=vref.port,coefficient=1.0)
            massref=source(faceid,"ion_mass");massop=candidate.operators[massref.operator]
            mleaf=(kind=:port,source_operator=massref.operator,source_port=massref.port,coefficient=1.0)
            for (sample_index,sample) in enumerate(samples)
                record["checked_sample_index"]=sample_index
                record["checked_time_s"]=sample.time
                nt=sample.equation_traces[np];mt=sample.equation_traces[mp];ft=sample.operator_traces[faceid]
                nk=String(ne.root);mk=String(me.root);fk=String(face.root)
                volume=Float64.(vec(nt[nk*".cell_measures"]));ncell=length(volume)
                volume_rate=Float64.(vec(nt[nk*".cell_measure_rate"]))
                momentum_volume=Float64.(vec(mt[mk*".cell_measures"]))
                momentum_volume_rate=Float64.(vec(mt[mk*".cell_measure_rate"]))
                length(volume_rate)==length(momentum_volume)==length(momentum_volume_rate)==ncell ||
                    throw(DimensionMismatch("kinetic equation geometries differ"))
                for i in 1:ncell
                    isfinite(volume[i]) && volume[i]>0 && isfinite(volume_rate[i]) &&
                        isapprox(volume[i],momentum_volume[i];rtol=1e-12,atol=0) &&
                        isapprox(volume_rate[i],momentum_volume_rate[i];rtol=1e-12,atol=1e-300) ||
                        throw(ArgumentError("kinetic particle and momentum geometry traces differ"))
                end
                velocity=sample_source_matrix(candidate,vop,sample,vleaf,3,ncell,parse_si_unit("m/s"))
                mass=only(vec(sample_source_matrix(candidate,massop,sample,mleaf,1,1,parse_si_unit("kg"))))
                nb=only(filter(x->x.operator_id==number_state.operator,sample.state_index.blocks))
                pb=only(filter(x->x.operator_id==momentum_state.operator,sample.state_index.blocks))
                # State vectors retain their declared units; the kinetic
                # primitives, mass and velocity above are in SI. Convert
                # both endpoints before forming extensive energy or checking
                # them against the already SI-converted state rates.
                ns=candidate.operators[number_state.operator];ps=candidate.operators[momentum_state.operator]
                nfactor=unit_conversion_factor(ns.outputs["value"].type.physical.unit,parse_si_unit("1/m^3"))
                pfactor=unit_conversion_factor(ps.outputs["value"].type.physical.unit,parse_si_unit("kg/(m^2 s)"))
                n=Float64.(sample.y[nb.value_range]).*nfactor
                p=reshape(Float64.(sample.y[pb.value_range]).*pfactor,3,ncell)
                if temporal isa AbstractDict && sample_index>1
                    nb.rate_range!==nothing && pb.rate_range!==nothing ||
                        throw(ArgumentError("numerical exchange requires actual number and momentum rates"))
                    previous=samples[sample_index-1]
                    stepref=source(String(temporal["operator"]),"dt")
                    dt=_native_kinetic_interval_step(candidate,previous,sample,stepref.operator,stepref.port)
                    oldn=Float64.(previous.y[nb.value_range]).*nfactor
                    oldp=reshape(Float64.(previous.y[pb.value_range]).*pfactor,3,ncell)
                    all(>(0),oldn) || throw(ArgumentError("previous actual ion density is not positive"))
                    oldvolume=Float64.(vec(previous.equation_traces[np][nk*".cell_measures"]))
                    moving=get(temporal,"moving_geometry",false)===true
                    if moving
                        previous_trace=Float64.(vec(nt[nk*".previous_cell_measures"]))
                        length(previous_trace)==ncell && all(i->isapprox(previous_trace[i],oldvolume[i];rtol=1e-10,atol=0),1:ncell) ||
                            throw(ArgumentError("moving kinetic exchange does not use actual previous cell measures"))
                        qratio=source(String(temporal["operator"]),"previous_volume_fraction")
                        storageid=source(String(spec["storage_operator"]),"density").operator
                        sratio=source(storageid,"previous_volume_fraction")
                        same(qratio,sratio) || throw(ArgumentError("moving kinetic exchange and storage use different volume ratios"))
                        ratioop=candidate.operators[qratio.operator]
                        ratioleaf=(kind=:port,source_operator=qratio.operator,source_port=qratio.port,coefficient=1.0)
                        ratio=vec(sample_source_matrix(candidate,ratioop,sample,ratioleaf,1,ncell,SI_UNITY))
                        all(i->isapprox(ratio[i],oldvolume[i]/volume[i];rtol=1e-10,atol=0),1:ncell) ||
                            throw(ArgumentError("moving kinetic exchange volume ratio differs from actual geometry"))
                    else
                        all(i->isapprox(oldvolume[i],volume[i];rtol=1e-12,atol=0),1:ncell) ||
                            throw(ArgumentError("fixed-volume temporal exchange is not valid on moving geometry"))
                    end
                    nf=unit_conversion_factor(candidate.operators[number_state.operator].outputs["rate"].type.physical.unit,parse_si_unit("1/(m^3 s)"))
                    pf=unit_conversion_factor(candidate.operators[momentum_state.operator].outputs["rate"].type.physical.unit,parse_si_unit("N/m^3"))
                    ndot=Float64.(sample.ydot[nb.rate_range]).*nf
                    pdot=reshape(Float64.(sample.ydot[pb.rate_range]).*pf,3,ncell)
                    for i in 1:ncell
                        abs((n[i]-dt*ndot[i])-oldn[i])<=tolerance*max(abs(n[i]),abs(oldn[i]),1.0) ||
                            throw(ArgumentError("number rate does not reconstruct the actual previous step"))
                        for j in 1:3
                            abs((p[j,i]-dt*pdot[j,i])-oldp[j,i])<=tolerance*max(abs(p[j,i]),abs(oldp[j,i]),1e-12) ||
                                throw(ArgumentError("momentum rate does not reconstruct the actual previous step"))
                        end
                    end
                    qid=String(temporal["operator"]);qop=candidate.operators[qid]
                    qleaf=(kind=:port,source_operator=qid,source_port="value",coefficient=1.0)
                    actualq=vec(sample_source_matrix(candidate,qop,sample,qleaf,1,ncell,parse_si_unit("W/m^3")))
                    independent=[0.5mass*oldn[i]*sum(abs2,velocity[:,i]-oldp[:,i]./(mass*oldn[i]))/dt*
                        (moving ? oldvolume[i]/volume[i] : 1.0) for i in 1:ncell]
                    for i in 1:ncell
                        limit=tolerance*max(abs(actualq[i]),abs(independent[i]),1e-10)
                        if abs(actualq[i]-independent[i])>limit
                            record["failure_comparison"]=Dict("cell"=>i,"actual"=>actualq[i],"reference"=>independent[i],
                                "difference"=>actualq[i]-independent[i],"limit"=>limit,"unit"=>"W/m^3",
                                "scope"=>"actual numerical kinetic exchange against successive saved states")
                            throw(ArgumentError("numerical kinetic exchange differs from actual successive states"))
                        end
                    end
                    powerid=String(temporal["power_operator"]);powerop=candidate.operators[powerid]
                    powerleaf=(kind=:port,source_operator=powerid,source_port="value",coefficient=1.0)
                    power=only(vec(sample_source_matrix(candidate,powerop,sample,powerleaf,1,1,parse_si_unit("W"))))
                    target=sum(independent.*volume)
                    abs(power-target)<=tolerance*max(abs(power),abs(target),sum(abs,independent.*volume),1e-10) ||
                        throw(ArgumentError("numerical kinetic exchange integral differs from actual cells"))
                end
                energy=only(vec(sample_source_matrix(candidate,energyop,sample,energyleaf,1,1,parse_si_unit("J"))))
                expected_energy=sum(0.5*dot(p[:,i],velocity[:,i])*volume[i] for i in 1:ncell)
                abs(energy-expected_energy)<=tolerance*max(abs(energy),abs(expected_energy),1e-12) ||
                    throw(ArgumentError("kinetic inventory does not match actual momentum and velocity"))
                if any(!iszero,volume_rate)
                    nb.rate_range!==nothing && pb.rate_range!==nothing || throw(ArgumentError("moving kinetic states need actual rates"))
                    ns=candidate.operators[number_state.operator];ps=candidate.operators[momentum_state.operator]
                    nf=unit_conversion_factor(ns.outputs["rate"].type.physical.unit,parse_si_unit("1/(m^3 s)"))
                    pf=unit_conversion_factor(ps.outputs["rate"].type.physical.unit,parse_si_unit("N/m^3"))
                    ndot=Float64.(sample.ydot[nb.rate_range]).*nf
                    pdot=reshape(Float64.(sample.ydot[pb.rate_range]).*pf,3,ncell)
                    storageid=String(spec["storage_operator"]);storageop=candidate.operators[storageid]
                    storageleaf=(kind=:port,source_operator=storageid,source_port="value",coefficient=1.0)
                    actual_storage=only(vec(sample_source_matrix(candidate,storageop,sample,storageleaf,1,1,parse_si_unit("W"))))
                    moving_discrete=temporal isa AbstractDict && get(temporal,"moving_geometry",false)===true
                    previous_volume=moving_discrete ? Float64.(vec(nt[nk*".previous_cell_measures"])) : volume
                    qdensity=if moving_discrete
                        qid=String(temporal["operator"]);qop=candidate.operators[qid]
                        qleaf=(kind=:port,source_operator=qid,source_port="value",coefficient=1.0)
                        vec(sample_source_matrix(candidate,qop,sample,qleaf,1,ncell,parse_si_unit("W/m^3")))
                    else
                        zeros(ncell)
                    end
                    pieces=[(dot(velocity[:,i],pdot[:,i])-0.5mass*dot(velocity[:,i],velocity[:,i])*ndot[i])*previous_volume[i]+
                            0.5*dot(p[:,i],velocity[:,i])*volume_rate[i]-qdensity[i]*volume[i] for i in 1:ncell]
                    target=sum(pieces)
                    abs(actual_storage-target)<=tolerance*max(abs(actual_storage),abs(target),sum(abs,pieces),1e-12) ||
                        throw(ArgumentError("moving kinetic storage omits or misstates actual geometry work"))
                end
                netref=source(np,"source");netop=candidate.operators[netref.operator]
                netleaf=(kind=:port,source_operator=netref.operator,source_port=netref.port,coefficient=1.0)
                net=vec(sample_source_matrix(candidate,netop,sample,netleaf,1,ncell,parse_si_unit("1/(m^3 s)")))
                forceleaf=(kind=:port,source_operator=materialref.operator,source_port=materialref.port,coefficient=1.0)
                force=sample_source_matrix(candidate,materialop,sample,forceleaf,3,ncell,parse_si_unit("N/m^3"))
                for i in 1:ncell,j in 1:3
                    target=mass*net[i]*velocity[j,i]
                    abs(force[j,i]-target)<=tolerance*max(abs(force[j,i]),abs(target),1e-300) ||
                        throw(ArgumentError("actual material momentum does not match the connected ion source"))
                end
                for link in links
                    product=candidate.operators[String(link["energy_product"])];specific=source(product.id,"specific")
                    specificop=candidate.operators[specific.operator]
                    specificleaf=(kind=:port,source_operator=specific.operator,source_port=specific.port,coefficient=1.0)
                    value=vec(sample_source_matrix(candidate,specificop,sample,specificleaf,1,ncell,parse_si_unit("J")))
                    for i in 1:ncell
                        target=0.5mass*dot(velocity[:,i],velocity[:,i])
                        abs(value[i]-target)<=tolerance*max(abs(value[i]),abs(target),1e-300) ||
                            throw(ArgumentError("material kinetic energy does not use the actual fluid velocity"))
                    end
                end
                sample.time==first(samples).time && continue
                nbr=Int.(vec(nt[nk*".face_neighbor"]));nbr==Int.(vec(mt[mk*".face_neighbor"])) || throw(ArgumentError("kinetic face neighbors differ"))
                actualn=Float64.(vec(nt[nk*".face_flux_integrals"]));actualp=Matrix{Float64}(mt[mk*".face_flux_integrals"])
                reconstructedn=Float64.(vec(ft[fk*".face_number_flux_per_s"]));reconstructedp=Matrix{Float64}(ft[fk*".face_momentum_flux_N"])
                faces=[f for f in eachindex(nbr) if nbr[f]==0 && !(f in Set(Int(x) for pair in ft[fk*".periodic_face_pairs"] for x in pair))]
                mixingop=candidate.operators[String(spec["mixing_operator"])]
                mixingtrace=sample.operator_traces[mixingop.id];mixroot=String(mixingop.root)
                fullpower=Float64.(vec(mixingtrace[mixroot*".face_kinetic_power_out_W"]))
                number_face_kinds=String.(vec(ft[fk*".number_boundary_kinds"]))
                momentum_face_kinds=String.(vec(ft[fk*".momentum_boundary_kinds"]))
                for f in faces
                    total=0.0
                    for (component,partid) in kinetic_components
                        part=candidate.operators[partid];trace=sample.operator_traces[partid]
                        power=Float64(trace[String(part.root)*".face_kinetic_power_out_W"][f])
                        mixed=(number_face_kinds[f]=="open")!=(momentum_face_kinds[f]=="open")
                        selected=component=="all" || (component=="mixed" && mixed) || (component=="matched" && !mixed)
                        expected=selected ? fullpower[f] : 0.0
                        abs(power-expected)<=tolerance*max(abs(power),abs(expected),1e-300) ||
                            throw(ArgumentError("kinetic boundary component does not match its actual face work"))
                        total+=power
                    end
                    abs(total-fullpower[f])<=tolerance*max(abs(total),abs(fullpower[f]),1e-300) ||
                        throw(ArgumentError("kinetic boundary components do not reconstruct actual face work"))
                end
                for f in faces
                    for (a,b) in ((actualn[f],reconstructedn[f]),(view(actualp,:,f),view(reconstructedp,:,f)))
                        av=a isa Number ? [Float64(a)] : Float64.(a);bv=b isa Number ? [Float64(b)] : Float64.(b)
                        for j in eachindex(av)
                            rel=abs(av[j]-bv[j])/max(abs(av[j]),abs(bv[j]),1e-300)
                            if rel>tolerance
                                record["failure_comparison"]=Dict("face"=>f,"component"=>j,"actual"=>av[j],"reference"=>bv[j],
                                    "relative_difference"=>rel,"relative_tolerance"=>tolerance,
                                    "unit"=>(a isa Number ? "1/s" : "N"),"scope"=>"actual solved kinetic boundary flux")
                                throw(ArgumentError("kinetic boundary flux differs from actual solved residual"))
                            end
                            worst=max(worst,rel)
                        end
                    end
                end
                nr=Float64.(vec(nt[nk]));pr=Matrix{Float64}(mt[mk])
                momentum_pieces=[dot(velocity[:,i],pr[:,i]) for i in 1:ncell]
                particle_pieces=[-0.5mass*dot(velocity[:,i],velocity[:,i])*nr[i] for i in 1:ncell]
                expected_residual=sum(momentum_pieces[i]+particle_pieces[i] for i in 1:ncell)
                actual_residual=Float64(sample.operator_traces[id][String(op.root)])
                # The identity AST sums actual, potentially large energy
                # processes before producing a small residual. Account only
                # for floating-point cancellation of those connected terms;
                # retain the original relative identity tolerance.
                function connected_power(port)
                    ref=source(id,port);owner=candidate.operators[ref.operator]
                    leaf=(kind=:port,source_operator=ref.operator,source_port=ref.port,coefficient=1.0)
                    only(vec(sample_source_matrix(candidate,owner,sample,leaf,1,1,parse_si_unit("W"))))
                end
                identity_gross=abs(connected_power("storage"))+
                    sum(abs(Float64(process["coefficient"])*connected_power(String(process["port"]))) for process in processes)
                weighted_gross=sum(abs,momentum_pieces)+sum(abs,particle_pieces)
                roundoff_operations=length(op.ast)+4ncell+4
                roundoff_bound=roundoff_operations*eps(Float64)*(identity_gross+weighted_gross)
                limit=tolerance*max(abs(actual_residual),abs(expected_residual),1e-10)+roundoff_bound
                if abs(actual_residual-expected_residual)>limit
                    record["failure_comparison"]=Dict("actual"=>actual_residual,"reference"=>expected_residual,
                        "difference"=>actual_residual-expected_residual,"limit"=>limit,"unit"=>"W",
                        "gross_weighted_residual_W"=>weighted_gross,"gross_connected_identity_terms_W"=>identity_gross,
                        "roundoff_operation_count"=>roundoff_operations,"roundoff_bound_W"=>roundoff_bound,
                        "scope"=>"actual weighted momentum and particle residuals")
                    throw(ArgumentError("kinetic identity does not reconstruct the actual weighted momentum and particle residuals"))
                end
            end
            append!(linked,local_links)
            merge!(record,Dict("status"=>"computed","particle_equation"=>np,"momentum_equation"=>mp,
                "energy_operator"=>String(spec["energy_operator"]),"maximum_relative_difference"=>worst,"basis"=>String(spec["basis"])))
            if temporal isa AbstractDict
                record["numerical_exchange_verified"]=true
                record["numerical_exchange_process"]=String(temporal["process"])
                record["numerical_exchange_basis"]=String(temporal["basis"])
                record["numerical_exchange_sources"]=[String(temporal["operator"]),String(temporal["power_operator"])]
            end
        catch err
            record["reason"]=sprint(showerror,err);push!(issues,"$id: $(record["reason"])")
        end
    end
    Dict{String,Any}("status"=>(isempty(records) ? "not_applicable" : isempty(issues) ? "partial" : "incomplete"),
        "identities"=>records,"material_source_links"=>linked,"issues"=>issues,
        "scope"=>"derived kinetic inventory and actual momentum/number identity on the sampled mesh only")
end
