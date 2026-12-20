# Phase 07 bounded revision, training data only until explicit model freeze.
using LinearAlgebra
function phase07_revision_diagnostic(args)
    length(args)==5 || error("usage: --phase07-revision-diagnostic GRAPH REF MODEL OUTDIR")
    candidate=load_candidate(args[2]); reference=phase07_reference_vector(args[3]); model=TOML.parsefile(args[4]); w=Float64(model["weight"])
    mkpath(args[5]); results=Dict{String,Any}(); vals=Any[]
    for n in (8,16)
        started=time_ns(); v=phase07_source_basis(candidate;source_subdivisions=n,edge_subdivisions=n)
        B=w.*v.ra.B+(1-w).*v.rb.B
        flux=w.*v.ra.flux+(1-w).*v.rb.flux
        mutual=w.*v.ra.mutual+(1-w).*v.rb.mutual
        self=5e6*(w*w*v.la+2*w*(1-w)*v.lab+(1-w)^2*v.lb)
        push!(vals,(B=B,flux=flux,mutual=mutual,self=[self]))
        results["n$n"]=Dict("elapsed_s"=>(time_ns()-started)/1e9,"self"=>self,"gram_H"=>[[v.la,v.lab],[v.lab,v.lb]])
    end
    comparisons=Dict{String,Any}()
    for name in (:B,:flux,:mutual,:self)
        x=getproperty(vals[1],name);y=getproperty(vals[2],name)
        ref=name==:self ? [reference.self] : getproperty(reference,name)
        comparisons[string(name)]=Dict("quadrature_change_scaled"=>norm(x-y)/max(norm(ref),1.),
            "n8_error_scaled"=>norm(x-ref)/max(norm(ref),1.),"n16_error_scaled"=>norm(y-ref)/max(norm(ref),1.))
    end
    result=Dict("status"=>"computed_training_only","n8_n16"=>results,"comparison"=>comparisons,
        "source_model"=>"unchanged failed four-loop weight","weight"=>w,"reference"=>abspath(args[3]))
    open(joinpath(args[5],"quadrature_diagnostic.toml"),"w") do io;TOML.print(io,result);end
    println("quadrature diagnostic saved")
end

function phase07_revision_basis(candidate)
    F=FusionConceptStage01; op=candidate.operators
    field=only(F.IR.operators_using_primitive(candidate,:em_field_biot_savart))
    incoming(port)=F.IR.connected_source(candidate,F.PortRef(field.id,port))
    value(ref)=op[ref.operator].outputs[ref.port].value
    X=Float64.(value(incoming("coordinates")))
    C=round.(Int,value(incoming("connectivity")))
    mesh=F.simplex_geometry(X,C)
    source=op[incoming("segments").operator]; spec=source.metadata["semantic_mesh_identity_context"]["surface_spec"]
    ids=Int.(spec["cross_section_vertex_ids"]); L=Float64(spec["periodic_length_m"]); radius=Float64(value(incoming("core_radius")))
    length(ids)==3 && L==1 && radius==0.025 || error("unsupported revision source geometry")
    bottom=X[:,ids]; source_subdivisions=16; edge_subdivisions=16
    function wire(fractions,signs)
        seg=zeros(3,2*length(fractions)*3*source_subdivisions); col=1
        for (z,sign) in zip(fractions,signs)
            idx=sign==1 ? [1,2,3] : [1,3,2]
            for j in 1:3
                pstart=copy(bottom[:,idx[j]]);pend=copy(bottom[:,idx[mod1(j+1,3)]])
                pstart[3]+=z*L;pend[3]+=z*L
                for k in 0:source_subdivisions-1
                    seg[:,col]=pstart+(k/source_subdivisions)*(pend-pstart)
                    seg[:,col+1]=pstart+((k+1)/source_subdivisions)*(pend-pstart);col+=2
                end
            end
        end
        seg
    end
    a=wire([1/16,7/16,9/16,15/16],[1,1,-1,-1])
    b=wire([3/16,5/16,11/16,13/16],[1,1,-1,-1])
    offsets=[zeros(3)]
    function response(segs)
        wd=F.Geometry.em_segments(segs); edgeA=zeros(size(mesh.edge_vertices,2))
        for e in eachindex(edgeA)
            i,j=mesh.edge_vertices[:,e]; x0=mesh.coordinates[:,i]; dl=mesh.coordinates[:,j]-x0
            for sub in 0:edge_subdivisions-1, (ξ,weight) in zip(F.Physics.LAW_EM_GAUSS_T,F.Physics.LAW_EM_GAUSS_W)
                x=x0.+((sub+ξ)/edge_subdivisions).*dl
                point=F.Physics.em_coil_potential_at_points(reshape(x,3,1),wd,radius,F.Physics.LAW_EM_MU0,offsets)
                edgeA[e]+=weight/edge_subdivisions*dot(view(point,:,1),dl)
            end
        end
        curl=F.Physics.em_curl_edge_potential(mesh,edgeA,zeros(length(edgeA)))
        energyA=F.Physics.em_coil_energy_potential_per_amp(mesh,wd,radius,F.Physics.LAW_EM_MU0,offsets)
        (B=vec(curl.coil_field_per_amp .* (100/1e-5)), flux=curl.coil_face_flux_per_amp .* (100/1e-5),
         mutual=vec(energyA .* reshape(mesh.cell_measures,1,:)).*1e7,
         edge_A_per_amp=edgeA,energy_A_per_amp=energyA)
    end
    ra=response(a); rb=response(b)
    la=F.em_coil_self_inductance(a,radius);lb=F.em_coil_self_inductance(b,radius)
    lab=(F.em_coil_self_inductance(hcat(a,b),radius)-la-lb)/2
    (mesh=mesh,coords=X,connectivity=C,a=a,b=b,ra=ra,rb=rb,la=la,lb=lb,lab=lab)
end

function phase07_revision_metrics(v,target,a)
    b=0.5-a; values=Dict{String,Any}(); pass=true; margin=true
    for key in (:B,:flux,:mutual)
        pred=a.*getproperty(v.ra,key)+b.*getproperty(v.rb,key);ref=getproperty(target,key)
        e=norm(pred-ref)/max(norm(ref),1.); localerr=0.
        if key==:B
            P=reshape(pred,3,:);R=reshape(ref,3,:)
            localerr=maximum(norm(P[:,i]-R[:,i])/max(norm(R[:,i]),1.) for i in axes(P,2))
        elseif key==:flux
            localerr=maximum(abs(pred[i]-ref[i])/max(abs(ref[i]),1.) for i in eachindex(ref))
        end
        good=e<=.05 && localerr<=.10; room=e<=.04 && localerr<=.08
        values[string(key)]=Dict("scaled_l2_error"=>e,"max_local_error"=>localerr,"pass"=>good,"margin_pass"=>room,
                                 "prediction"=>pred,"reference"=>ref)
        pass &= good; margin &= room
    end
    gram=[v.la v.lab;v.lab v.lb]; eig=eigvals(Symmetric(gram))
    self=5e6*(a*a*v.la+2*a*b*v.lab+b*b*v.lb)
    err=abs(self-target.self)/max(abs(target.self),1.)
    physical=self>=0 && minimum(eig)>=-1e-12*maximum(abs,eig)
    values["self"]=Dict("scaled_l2_error"=>err,"pass"=>(physical && err<=.05),"margin_pass"=>(physical && err<=.04),
      "prediction"=>self,"reference"=>target.self,"gram_H"=>[collect(row) for row in eachrow(gram)],"gram_eigenvalues_H"=>eig)
    pass &= physical && err<=.05; margin &= physical && err<=.04
    (values=values,pass=pass,margin=margin)
end

function phase07_revision_train(args)
    length(args)==10 || error("usage: --phase07-revision-train OUT G0 R0 G1 R1 G2 R2 G3 R3")
    out=abspath(args[2]); ispath(out) && !isempty(readdir(out)) && error("refusing overwrite");mkpath(out)
    coeff=zeros(5); cases=Any[]
    function add(r0,r1,r2)
        for i in eachindex(r0),j in 0:2,k in 0:2
            c=(r0[i],r1[i],r2[i]);coeff[j+k+1]+=c[j+1]*c[k+1]
        end
    end
    for i in 0:3
        graph=abspath(args[3+2i]);ref=abspath(args[4+2i]);started=time_ns()
        v=phase07_revision_basis(load_candidate(graph));target=phase07_reference_vector(ref)
        for key in (:B,:flux,:mutual)
            A=getproperty(v.ra,key);B=getproperty(v.rb,key);y=getproperty(target,key); scale=max(norm(y),1.)
            add((0.5.*B-y)./scale,(A-B)./scale,zeros(length(y)))
        end
        scale=max(abs(target.self),1.)
        add([(5e6*.25*v.lb-target.self)/scale],[5e6*(v.lab-v.lb)/scale],[5e6*(v.la-2v.lab+v.lb)/scale])
        push!(cases,(graph=graph,reference=ref,v=v,target=target))
        println("training basis ",i," elapsed_s=",(time_ns()-started)/1e9);flush(stdout)
    end
    derivative=[coeff[2],2coeff[3],3coeff[4],4coeff[5]]
    while length(derivative)>1 && abs(last(derivative))<1e-14*max(maximum(abs,derivative),1.);pop!(derivative);end
    n=length(derivative)-1; roots=ComplexF64[]
    if n==1;push!(roots,complex(-derivative[1]/derivative[2]))
    elseif n>1
        mat=zeros(n,n);for i in 2:n;mat[i,i-1]=1;end
        mat[:,n].=-derivative[1:n]./derivative[n+1];roots=eigvals(mat)
    end
    options=vcat([0.,.5],[real(r) for r in roots if abs(imag(r))<1e-9 && 0<=real(r)<=.5])
    objective(x)=sum(coeff[i]*x^(i-1) for i in eachindex(coeff)); a=options[argmin(objective.(options))]
    case_data=Dict{String,Any}[]; allpass=true;allmargin=true
    for (i,c) in enumerate(cases)
        m=phase07_revision_metrics(c.v,c.target,a);allpass &= m.pass;allmargin &= m.margin
        push!(case_data,Dict("training_index"=>i-1,"graph"=>c.graph,"reference"=>c.reference,
            "coordinates"=>[collect(row) for row in eachrow(c.v.coords)],
            "connectivity"=>[collect(row) for row in eachrow(c.v.connectivity)],"quantities"=>m.values,
            "pass"=>m.pass,"margin_pass"=>m.margin))
    end
    model=Dict("status"=>(allpass && allmargin ? "frozen_training_gate_passed" : "training_gate_failed_not_frozen"),
        "source_model"=>"symmetric_eight_loop_v1","a"=>a,"b"=>.5-a,
        "fractions"=>[1/16,3/16,5/16,7/16,9/16,11/16,13/16,15/16],
        "source_weights"=>[a,.5-a,.5-a,a,-a,-(.5-a),-(.5-a),-a],
        "source_subdivisions"=>16,"edge_subdivisions"=>16,"objective_coefficients"=>coeff,
        "stationary_candidates"=>options,"training_cases"=>case_data,"training_gate_passed"=>allpass,
        "training_margin_passed"=>allmargin,"holdout_used_in_fit"=>false,
        "domain"=>"convex hull of registered corresponding geometry, matching connectivity and source assumptions")
    open(joinpath(out,"trained_model.toml"),"w") do io;TOML.print(io,model);end
    println("a=",a," training_gate=",allpass," margin=",allmargin);flush(stdout)
    allpass && allmargin || error("training margin failed; no holdout authorized")
end

function phase07_revision_validate(args)
    length(args)==5 || error("usage: --phase07-revision-validate MODEL GRAPH REFERENCE OUTDIR")
    model=TOML.parsefile(args[2]);get(model,"status","")=="frozen_training_gate_passed" || error("model is not frozen")
    get(model,"training_gate_passed",false) && get(model,"training_margin_passed",false) || error("training gate not satisfied")
    candidate=load_candidate(args[3]);v=phase07_revision_basis(candidate);ok,why,bary=phase07_domain(model,v.coords,v.connectivity)
    ok || error("not_computable: $why")
    target=phase07_reference_vector(args[4]); a=Float64(model["a"]); 0<=a<=.5 || error("invalid weight")
    m=phase07_revision_metrics(v,target,a)
    report=Dict("status"=>(m.pass ? "passed" : "failed"),"source_model"=>String(model["source_model"]),
        "a"=>a,"b"=>.5-a,"domain_status"=>why,"barycentric_weights"=>bary,"quantities"=>m.values,
        "training_fit_modified"=>false,"validation_acceptance"=>"original 5 percent L2 and 10 percent local gates")
    out=abspath(args[5]);ispath(out) && !isempty(readdir(out)) && error("refusing overwrite");mkpath(out)
    open(joinpath(out,"holdout_validation.toml"),"w") do io;TOML.print(io,report);end
    println("holdout status=",report["status"]);m.pass || error("frozen model failed independent holdout; promotion stops")
end

"""Select the bounded sheet model from physical graph declarations, not candidate ID."""
function phase07_revision_domain(candidate,model)
    F=FusionConceptStage01; ops=candidate.operators
    get(model,"source_model","")=="symmetric_eight_loop_v1" &&
       get(get(model,"phase07_validation",Dict()),"status","")=="independent_holdouts_passed" ||
        throw(F.SemanticAssemblyError("not_computable","phase07_sheet_source","not_computable: missing validated sheet model",Dict{String,Any}()))
    field=only(F.IR.operators_using_primitive(candidate,:em_field_biot_savart))
    incoming(port)=F.IR.connected_source(candidate,F.PortRef(field.id,port))
    value(ref)=ops[ref.operator].outputs[ref.port].value
    X=Float64.(value(incoming("coordinates"))); C=round.(Int,value(incoming("connectivity")))
    source=ops[incoming("segments").operator]
    context=get(source.metadata,"semantic_mesh_identity_context",nothing)
    context isa AbstractDict || throw(F.SemanticAssemblyError("not_computable","phase07_sheet_source","not_computable: missing surface declaration",Dict{String,Any}()))
    spec=context["surface_spec"]
    radius=Float64(value(incoming("core_radius")))
    conditions=Int(spec["periodic_axis_component"])==3 && Int(spec["harmonic_number"])==1 &&
        Float64(spec["periodic_length_m"])==1.0 && String(spec["gauge"])=="zero_mean" &&
        abs(radius-.025)<1e-12 && Int(get(field.metadata,"periodic_image_layers",-1))==0 &&
        length(spec["cross_section_vertex_ids"])==3
    conditions || throw(F.SemanticAssemblyError("not_computable","phase07_sheet_source","not_computable: surface, finite core or free-space conditions do not match",Dict{String,Any}()))
    ok,reason,bary=phase07_domain(model,X,C)
    ok || throw(F.SemanticAssemblyError("not_computable","phase07_sheet_source","not_computable: $reason",Dict{String,Any}("reason"=>reason,"weights"=>bary)))
    ids=Int.(spec["cross_section_vertex_ids"]); pairs=Dict(Int(p[1])=>Int(p[2]) for p in spec["periodic_vertex_pairs"])
    Set(keys(pairs))==Set(ids) || throw(F.SemanticAssemblyError("not_computable","phase07_sheet_source","not_computable: invalid periodic source pairs",Dict{String,Any}()))
    for id in ids
        isapprox(X[:,pairs[id]]-X[:,id],[0.,0.,1.];rtol=1e-10,atol=1e-12) ||
            throw(F.SemanticAssemblyError("not_computable","phase07_sheet_source","not_computable: non-prismatic geometry",Dict{String,Any}()))
    end
    F.IR.validate_periodic_surface(X,C,field.metadata,ids,pairs)
    (field=field,coordinates=X,connectivity=C,source_ref=incoming("segments"),radius=radius,bary=bary,spec=spec)
end

function phase07_apply_model!(candidate,spec,modelpath)
    F=FusionConceptStage01; model=TOML.parsefile(modelpath); d=phase07_revision_domain(candidate,model)
    ops=candidate.operators; v=phase07_revision_basis(candidate); a=Float64(model["a"]);b=Float64(model["b"])
    0<=a<=.5 && isapprox(a+b,.5;atol=1e-14) || error("invalid frozen source weights")
    oldsegments=Matrix{Float64}(ops[d.source_ref.operator].outputs[d.source_ref.port].value)
    oldgeo=F.em_coil_self_inductance(oldsegments,d.radius)
    newgeo=a*a*v.la+2*a*b*v.lab+b*b*v.lb
    newgeo>0 || error("nonpositive source geometric self inductance")
    segments=hcat(v.a,v.b); energy=a.*v.ra.energy_A_per_amp+b.*v.rb.energy_A_per_amp
    edge=a.*v.ra.edge_A_per_amp+b.*v.rb.edge_A_per_amp
    offsets=[zeros(3)]
    center=a.*F.Physics.em_coil_potential_at_points(v.mesh.cell_centers,F.Geometry.em_segments(v.a),d.radius,F.Physics.LAW_EM_MU0,offsets) .+
           b.*F.Physics.em_coil_potential_at_points(v.mesh.cell_centers,F.Geometry.em_segments(v.b),d.radius,F.Physics.LAW_EM_MU0,offsets)
    rows(x)=[collect(row) for row in eachrow(x)]
    sourceinfo=Dict{String,Any}("contract_version"=>"sheet_first_harmonic_8loop_1","weight_a"=>a,"weight_b"=>b,
      "coordinates"=>rows(d.coordinates),"connectivity"=>rows(d.connectivity),"segments"=>rows(segments),
      "edge_A_per_amp"=>edge,"center_A_per_amp"=>rows(center),"energy_A_per_amp"=>rows(energy),
      "wire_radius_m"=>d.radius,"geometric_self_inductance_H"=>newgeo,
      "source_weights"=>Float64.(model["source_weights"]),"model_uncertainty"=>String(model["phase07_validation"]["uncertainty"]))
    F.IR.set_graph_output!(candidate,d.source_ref,F.TypeSpec("m",:tensor;component_extents=(3,size(segments,2))),segments)
    for formula in (:em_field_biot_savart,:em_electric_field,:em_flux_linkage)
        operators=F.IR.operators_using_primitive(candidate,formula)
        length(operators)==1 || error("sheet source needs one connected $formula")
        op=only(operators)
        ref=F.IR.connected_source(candidate,F.PortRef(op.id,"segments"))
        (ref.operator==d.source_ref.operator && ref.port==d.source_ref.port) || error("sheet source connections differ")
        Int(get(op.metadata,"periodic_image_layers",-1))==0 || error("sheet source requires free-space kernels")
        md=copy(op.metadata);md["phase07_sheet_source"]=sourceinfo
        ops[op.id]=F.IR.copy_graph_operator(op;metadata=md)
    end
    rl=only(F.IR.operators_using_primitive(candidate,:em_circuit_rl))
    lref=F.IR.connected_source(candidate,F.PortRef(rl.id,"inductance")); lp=ops[lref.operator].outputs[lref.port]
    oldtotal=Float64(lp.value); newtotal=oldtotal-oldgeo+newgeo
    newtotal>0 || error("new lumped inductance nonpositive")
    F.IR.set_graph_output!(candidate,lref,lp.type,newtotal)
    flux=only(F.IR.operators_using_primitive(candidate,:em_flux_linkage))
    jref=F.IR.connected_source(candidate,F.PortRef(flux.id,"current")); J=Matrix{Float64}(ops[jref.operator].outputs[jref.port].value)
    linkage=sum(dot(view(energy,:,c),view(J,:,c))*v.mesh.cell_measures[c] for c in eachindex(v.mesh.cell_measures))
    targets=[e.target for e in candidate.connections if e.source.operator==flux.id && e.source.port=="value"]
    length(targets)==1 || error("expected one plasma-flux constraint")
    state=F.IR.connected_source(candidate,F.PortRef(only(targets).operator,"state"))
    oldflux=Float64(ops[state.operator].outputs[state.port].value)
    F.IR.set_graph_state!(candidate,state,linkage)
    report=Dict{String,Any}("status"=>"selected_by_physical_domain","contract_version"=>"sheet_first_harmonic_8loop_1",
       "model_path"=>abspath(modelpath),"source_weights"=>Float64.(model["source_weights"]),"barycentric_weights"=>d.bary,
       "wire_radius_m"=>d.radius,"old_geometric_inductance_H"=>oldgeo,"new_geometric_inductance_H"=>newgeo,
       "old_total_inductance_H"=>oldtotal,"new_total_inductance_H"=>newtotal,"external_inductance_H"=>oldtotal-oldgeo,
       "old_derived_flux_Wb"=>oldflux,"new_derived_flux_Wb"=>linkage,
       "edge_A_per_amp"=>edge,"energy_A_per_amp"=>rows(energy),"unknown_physics"=>model["phase07_validation"]["uncovered_physics"],
       "boundary"=>"static geometry, free space, image_layers=0; no mesh B2 added to source energy")
    report
end

function phase07_revision_integration_audit(args)
    length(args)==4 || error("usage: --phase07-revision-integration-audit SEMANTIC MODEL OUTDIR")
    F=FusionConceptStage01; semantic=abspath(args[2]);modelpath=abspath(args[3]);out=abspath(args[4])
    ispath(out) && !isempty(readdir(out)) && error("refusing overwrite");mkpath(out)
    model=TOML.parsefile(modelpath)
    compile=F.load_semantic_candidate(semantic;run_dir=out,
        sheet_model_transform=(c,s)->phase07_apply_model!(c,s,modelpath))
    candidate=compile.candidate
    state=F.initial_state(candidate);rate=F.initial_rate(candidate)
    ev=F.assemble_residual(candidate,rate,state,0.0)
    field=only(F.IR.operators_using_primitive(candidate,:em_field_biot_savart))
    flux=only(F.IR.operators_using_primitive(candidate,:em_flux_linkage))
    ft=ev.operator_traces[field.id];lt=ev.operator_traces[flux.id]
    actual=vec(Float64.(ft["root.coil_field_T"])) ./ 1e-5
    X=Float64.(candidate.operators[F.IR.connected_source(candidate,F.PortRef(field.id,"coordinates")).operator].outputs["value"].value)
    match_index=findfirst(c->maximum(abs,phase07_rows(c["coordinates"]).-X;init=0.)<1e-12,model["training_cases"])
    match_index===nothing && error("audit requires a saved training geometry")
    expected=Float64.(model["training_cases"][match_index]["quantities"]["B"]["prediction"])
    diff=norm(actual-expected)/max(norm(expected),1.)
    diff<1e-9 || error("assembled source field differs from frozen model by $diff")
    info=compile.report["selected_source_closure"]
    Jref=F.IR.connected_source(candidate,F.PortRef(flux.id,"current"))
    J=Float64.(candidate.operators[Jref.operator].outputs[Jref.port].value)
    A=phase07_rows(info["energy_A_per_amp"])
    Cref=F.IR.connected_source(candidate,F.PortRef(field.id,"connectivity"))
    C=round.(Int,candidate.operators[Cref.operator].outputs[Cref.port].value)
    mesh=F.simplex_geometry(X,C)
    expected_flux=sum(dot(view(A,:,i),view(J,:,i))*mesh.cell_measures[i] for i in eachindex(mesh.cell_measures))
    actual_flux=Float64(lt["root.plasma_flux_linkage_Wb"])
    ferr=abs(actual_flux-expected_flux)/max(abs(expected_flux),1e-12)
    ferr<1e-9 || error("assembled reciprocal flux differs")
    bad=deepcopy(candidate)
    xref=F.IR.connected_source(bad,F.PortRef(field.id,"coordinates"))
    badx=copy(Float64.(bad.operators[xref.operator].outputs[xref.port].value));badx[1,:].+=0.2
    bad.operators[xref.operator].outputs[xref.port].value=badx
    domain_status="unexpected_success";message=""
    try
        phase07_revision_domain(bad,model)
    catch e
        if e isa F.SemanticAssemblyError
            domain_status=e.code;message=sprint(showerror,e)
        else
            rethrow()
        end
    end
    domain_status=="not_computable" || error("outside-domain candidate was not rejected")
    runtime_status="unexpected_success"
    movedmesh=F.simplex_geometry(badx,C)
    sref=F.IR.connected_source(candidate,F.PortRef(field.id,"segments"));segs=candidate.operators[sref.operator].outputs[sref.port].value
    try
        F.Physics.phase07_sheet_runtime_response(movedmesh,segs,0.025,0,field.metadata)
    catch e
        e isa F.SemanticAssemblyError || rethrow()
        runtime_status=e.code
    end
    runtime_status=="not_computable" || error("runtime geometry change was not rejected")
    report=Dict("status"=>"passed_no_state_advance","model"=>modelpath,"semantic_input"=>semantic,
       "field_operator"=>field.id,"flux_operator"=>flux.id,"selected_closure"=>ft["root.selected_source_closure"],
       "training_field_relative_difference"=>diff,"flux_relative_difference"=>ferr,
       "out_of_domain_assembly"=>domain_status,"out_of_domain_message"=>message,"runtime_geometry_change"=>runtime_status,
       "initial_residual_max_unscaled"=>maximum(abs,ev.residual),"new_trajectory_steps"=>0,"closure_report"=>info)
    open(joinpath(out,"integration_audit.toml"),"w") do io;TOML.print(io,report);end
    println("integration and out-of-domain contract audit passed")
end

function phase07_domain_production_audit(args)
    length(args)==4 || error("usage: --phase07-domain-production-audit SEMANTIC MODEL OUTDIR")
    F=FusionConceptStage01; semantic=abspath(args[2]);model=abspath(args[3]);out=abspath(args[4])
    ispath(out) && !isempty(readdir(out)) && error("refusing overwrite");mkpath(out)
    sem=TOML.parsefile(semantic);original=String(sem["semantic_graph"]["base_config"])
    base=isabspath(original) ? original : normpath(joinpath(dirname(semantic),original))
    candidate=F.load_candidate(base);field=only(F.IR.operators_using_primitive(candidate,:em_field_biot_savart))
    xref=F.IR.connected_source(candidate,F.PortRef(field.id,"coordinates"))
    p=candidate.operators[xref.operator].outputs[xref.port]; shift=copy(Float64.(p.value));shift[1,:].+=0.2;p.value=shift
    graphpath=joinpath(out,"outside_graph.toml");F.save_candidate(candidate,graphpath)
    sem["semantic_graph"]["base_config"]=graphpath
    sempath=joinpath(out,"outside_semantic.toml")
    open(sempath,"w") do io;TOML.print(io,sem);end
    code="unexpected_success";message=""
    try
        F.load_semantic_candidate(sempath;run_dir=joinpath(out,"common_overlay"),
            sheet_model_transform=(c,s)->phase07_apply_model!(c,s,model))
    catch e
        e isa F.SemanticAssemblyError || rethrow()
        code=e.code;message=sprint(showerror,e)
    end
    code=="not_computable" || error("common semantic overlay did not reject outside input")
    compiled=isfile(joinpath(out,"common_overlay","compiled_candidate.toml"))
    compiled && error("out-of-domain input unexpectedly compiled")
    result=Dict("status"=>"passed","common_overlay_result"=>code,"message"=>message,
      "geometry_translation_m"=>[0.2,0.,0.],"model"=>model,"input_graph"=>graphpath,
      "compiled_or_solved"=>false,"new_trajectory_steps"=>0)
    open(joinpath(out,"domain_production_audit.toml"),"w") do io;TOML.print(io,result);end
    println("common semantic overlay rejected out-of-domain source: ",code)
end
