# Training-only source-space fit for the fixed Phase 07 model. Invoked from run.jl.
using LinearAlgebra
function phase07_source_basis(candidate; source_subdivisions::Int=8, edge_subdivisions::Int=8)
    F=FusionConceptStage01; op=candidate.operators
    X=Float64.(op["mesh_position"].outputs["value"].value)
    C=round.(Int,op["space_data"].outputs["connectivity"].value)
    mesh=F.simplex_geometry(X,C)
    pi=op["physical_inputs"]; spec=pi.metadata["semantic_mesh_identity_context"]["surface_spec"]
    ids=Int.(spec["cross_section_vertex_ids"]); L=Float64(spec["periodic_length_m"])
    radius=Float64(pi.outputs["wire_radius"].value)
    length(ids)==3 && L==1 && radius==0.025 || error("basis geometry outside declared source")
    bottom=X[:,ids]
    function wire(za,zb)
        source_subdivisions>0 && edge_subdivisions>0 || error("positive quadrature subdivisions required")
        seg=zeros(3,12*source_subdivisions); col=1
        for (z,idx) in ((za,[1,2,3]),(zb,[1,3,2]))
            for j in 1:3
                a=copy(bottom[:,idx[j]]); b=copy(bottom[:,idx[mod1(j+1,3)]])
                a[3]+=z*L; b[3]+=z*L
                for k in 0:source_subdivisions-1
                    seg[:,col]=a+(k/source_subdivisions)*(b-a)
                    seg[:,col+1]=a+((k+1)/source_subdivisions)*(b-a)
                    col+=2
                end
            end
        end
        seg
    end
    a,b=wire(0.125,0.875),wire(0.375,0.625)
    offsets=[zeros(3)]
    function response(segs)
        wiredata=F.Geometry.em_segments(segs)
        edgeA=zeros(size(mesh.edge_vertices,2))
        for e in eachindex(edgeA)
            i,j=mesh.edge_vertices[:,e]; x0=mesh.coordinates[:,i]
            dl=mesh.coordinates[:,j]-x0
            for sub in 0:edge_subdivisions-1, (ξ,weight) in zip(F.Physics.LAW_EM_GAUSS_T,F.Physics.LAW_EM_GAUSS_W)
                x=x0.+((sub+ξ)/edge_subdivisions).*dl
                point=F.Physics.em_coil_potential_at_points(reshape(x,3,1),wiredata,radius,F.Physics.LAW_EM_MU0,offsets)
                edgeA[e]+=weight/edge_subdivisions*dot(view(point,:,1),dl)
            end
        end
        field=F.Physics.em_curl_edge_potential(mesh,edgeA,zeros(length(edgeA)))
        A=F.Physics.em_coil_energy_potential_per_amp(mesh,wiredata,radius,F.Physics.LAW_EM_MU0,offsets)
        mutual=vec(A .* reshape(mesh.cell_measures,1,:)) .* 1e7
        (B=vec(field.coil_field_per_amp .* (100/1e-5)),
         flux=field.coil_face_flux_per_amp .* (100/1e-5), mutual=mutual)
    end
    ra,rb=response(a),response(b)
    la=F.em_coil_self_inductance(a,radius); lb=F.em_coil_self_inductance(b,radius)
    lab=(F.em_coil_self_inductance(hcat(a,b),radius)-la-lb)/2
    (mesh=mesh,coords=X,connectivity=C,a=a,b=b,ra=ra,rb=rb,la=la,lb=lb,lab=lab)
end
function phase07_reference_vector(path)
    d=TOML.parsefile(joinpath(path,"reference.toml"))
    # TOML nested rows are component-major; Julia vec is cell-major.
    B=permutedims(reduce(hcat,[Float64.(row) for row in d["cell_B_at_100A_over_B0"]]))
    (B=vec(B),flux=Float64.(d["face_flux_at_100A_over_flux0"]),
     mutual=Float64.(d["mutual_basis_over_W0"]),self=Float64(d["self_energy_at_100A_over_W0"]))
end
function phase07_fit_dispatch(args)
    length(args)==10 || error("usage: --phase07-fit OUTPUT GRAPH0 REF0 GRAPH1 REF1 GRAPH2 REF2 GRAPH3 REF3")
    out=abspath(args[2]); ispath(out) && !isempty(readdir(out)) && error("fit output not empty");mkpath(out)
    coeff=zeros(5); metadata=Dict{String,Any}[]
    function add(residual0,residual1,residual2)
        for i in eachindex(residual0)
            c=(residual0[i],residual1[i],residual2[i])
            for j in 0:2,k in 0:2; coeff[j+k+1]+=c[j+1]*c[k+1]; end
        end
    end
    for j in 0:3
        graph=args[3+2j]; ref=args[4+2j]
        case=load_candidate(graph); v=phase07_source_basis(case); target=phase07_reference_vector(ref)
        for key in (:B,:flux,:mutual)
            A=getproperty(v.ra,key); B=getproperty(v.rb,key); y=getproperty(target,key)
            length(A)==length(y) || error("training response shape mismatch $key")
            scale=max(norm(y),1.0)
            add((B-y)./scale,(A-B)./scale,zeros(length(y)))
        end
        scale=max(abs(target.self),1.0); mult=5e6
        add([(mult*v.lb-target.self)/scale],[mult*2*(v.lab-v.lb)/scale],
            [mult*(v.la+v.lb-2*v.lab)/scale])
        push!(metadata,Dict("graph"=>abspath(graph),"reference"=>abspath(ref),
           "coordinates"=>[collect(row) for row in eachrow(v.coords)],
           "connectivity"=>[collect(row) for row in eachrow(v.connectivity)],
           "self_gram_H"=>[[v.la,v.lab],[v.lab,v.lb]]))
    end
    # All real critical points of the predeclared quartic objective, plus endpoints.
    derivative=[coeff[2],2coeff[3],3coeff[4],4coeff[5]]
    while length(derivative)>1 && abs(last(derivative))<1e-14*max(maximum(abs,derivative),1.0); pop!(derivative); end
    roots=ComplexF64[]; n=length(derivative)-1
    if n==1
        push!(roots,complex(-derivative[1]/derivative[2]))
    elseif n>1
        companion=zeros(n,n)
        for i in 2:n; companion[i,i-1]=1; end
        companion[:,n].=-derivative[1:n]./derivative[n+1]
        roots=eigvals(companion)
    end
    options=vcat([0.0,1.0],[real(r) for r in roots if abs(imag(r))<1e-9 && 0<=real(r)<=1])
    objective(w)=sum(coeff[i]*w^(i-1) for i in eachindex(coeff))
    w=options[argmin(objective.(options))]
    result=Dict("status"=>"frozen_training_only_pending_holdout", "source_model"=>"symmetric_four_loop_v1",
      "weight"=>w,"other_weight"=>1-w,"fractions"=>[0.125,0.375,0.625,0.875],
      "source_weights"=>[w,1-w,-(1-w),-w],"quartic_objective_coefficients"=>coeff,
      "candidate_stationary_points"=>options,"training_cases"=>metadata,
      "domain"=>"unique barycentric convex hull of registered coordinates, same connectivity, period=1 m, radius=0.025 m, free space",
      "holdout_used_in_fit"=>false,"reference_model_difference"=>"unknown outside sampled points",
      "source_and_energy"=>"same four closed loops and reciprocal field-energy Gram matrix")
    open(joinpath(out,"trained_model.toml"),"w") do io;TOML.print(io,result);end
    println("frozen training weight=",w," objective=",objective(w))
end

function phase07_rows(x)
    permutedims(reduce(hcat,[Float64.(r) for r in x]))
end
function phase07_domain(model,coords,connectivity)
    cases=model["training_cases"]
    matrices=[phase07_rows(c["coordinates"]) for c in cases]
    all(size(m)==size(coords) for m in matrices) || return (false,"geometry_shape",Float64[])
    C=round.(Int,phase07_rows(cases[1]["connectivity"]))
    C==connectivity || return (false,"connectivity",Float64[])
    M=hcat([vec(matrices[i]-matrices[1]) for i in 2:4]...)
    rank(M;atol=1e-12)==3 || return (false,"ambiguous_barycentric_map",Float64[])
    v=vec(coords-matrices[1]); z=M\v; err=norm(M*z-v)
    weights=vcat(1-sum(z),z)
    ok=err<=1e-10 && minimum(weights)>=-1e-10 && maximum(weights)<=1+1e-10
    (ok,ok ? "in_domain" : "outside_convex_hull",weights)
end
function phase07_predict_dispatch(args)
    length(args)==5 || error("usage: --phase07-validate MODEL GRAPH REFERENCE OUTPUT")
    model=TOML.parsefile(args[2]); candidate=load_candidate(args[3]); target=phase07_reference_vector(args[4])
    v=phase07_source_basis(candidate); ok,why,weights=phase07_domain(model,v.coords,v.connectivity)
    ok || error("not_computable: $why")
    w=Float64(model["weight"]); 0<=w<=1 || error("source weight outside domain")
    values=Dict{String,Any}(); pass=true
    for key in (:B,:flux,:mutual)
        pred=w.*getproperty(v.ra,key)+(1-w).*getproperty(v.rb,key); ref=getproperty(target,key)
        error_scaled=norm(pred-ref)/max(norm(ref),1.0)
        local_error=0.0
        if key==:B
            P=reshape(pred,3,:); R=reshape(ref,3,:)
            local_error=maximum(norm(P[:,i]-R[:,i])/max(norm(R[:,i]),1.) for i in axes(P,2))
        elseif key==:flux
            local_error=maximum(abs(pred[i]-ref[i])/max(abs(ref[i]),1.) for i in eachindex(ref))
        end
        category_pass=error_scaled<=.05 && local_error<=.10
        values[string(key)]=Dict("scaled_l2_error"=>error_scaled,"max_local_error"=>local_error,"pass"=>category_pass,
                                 "prediction"=>pred,"reference"=>ref)
        pass &= category_pass
    end
    gram=[v.la v.lab; v.lab v.lb]; λ=eigvals(Symmetric(gram))
    self=5e6*(w*w*v.la+2*w*(1-w)*v.lab+(1-w)^2*v.lb)
    err=abs(self-target.self)/max(abs(target.self),1.)
    selfok=self>=0 && minimum(λ)>=-1e-12*maximum(abs,λ) && err<=.05
    values["self"]=Dict("scaled_l2_error"=>err,"pass"=>selfok,"prediction"=>self,"reference"=>target.self,"gram_H"=>[collect(row) for row in eachrow(gram)],"gram_eigenvalues_H"=>λ)
    pass &= selfok
    report=Dict("status"=>(pass ? "passed" : "failed"), "weight"=>w,"domain_status"=>why,"barycentric_weights"=>weights,
                "quantities"=>values,"training_fit_modified"=>false)
    mkpath(args[5]);open(joinpath(args[5],"holdout_validation.toml"),"w") do io;TOML.print(io,report);end
    println("holdout status=",report["status"]); pass || error("preregistered holdout failed; no refit permitted")
end

function phase07_holdout_input_dispatch(args)
    length(args)==4 || error("usage: --phase07-holdout-input GRAPH1 GRAPH2 OUTPUT_GRAPH")
    a=load_candidate(args[2]); b=load_candidate(args[3]); out=abspath(args[4]); ispath(out) && error("refusing overwrite")
    X=Float64.(a.operators["mesh_position"].outputs["value"].value)
    Y=Float64.(b.operators["mesh_position"].outputs["value"].value)
    ca=round.(Int,a.operators["space_data"].outputs["connectivity"].value)
    cb=round.(Int,b.operators["space_data"].outputs["connectivity"].value)
    ca==cb && size(X)==size(Y) || error("holdout topology mismatch")
    pi=a.operators["physical_inputs"]; pj=b.operators["physical_inputs"]
    sa=pi.metadata["semantic_mesh_identity_context"]["surface_spec"]
    sb=pj.metadata["semantic_mesh_identity_context"]["surface_spec"]
    for key in ("periodic_axis_component","periodic_vertex_pairs","harmonic_number","periodic_length_m","cross_section_vertex_ids")
        sa[key]==sb[key] || error("holdout source physical declaration differs: $key")
    end
    pi.outputs["wire_radius"].value==pj.outputs["wire_radius"].value || error("holdout core mismatch")
    H=(X+Y)/2
    function signedvol(Z,c)
        p=Z[:,c];det(hcat(p[:,2]-p[:,1],p[:,3]-p[:,1],p[:,4]-p[:,1]))/6
    end
    for c in eachcol(ca)
        va=signedvol(X,c);vb=signedvol(Y,c);vh=signedvol(H,c)
        va*vb>0 && va*vh>0 && abs(vh)>1e-12 || error("invalid holdout signed cell geometry")
    end
    a.operators["mesh_position"].outputs["value"].value=H
    a.operators["physical_inputs"].metadata["phase07_reference_geometry_only"] = Dict(
      "left"=>abspath(args[2]),"right"=>abspath(args[3]),"interpolation_fraction"=>0.5,
      "notice"=>"only geometry, connectivity and sheet parameters are reference inputs; inherited old wire values are not used")
    mkpath(dirname(out)); save_candidate(a,out)
    println("holdout reference geometry saved: ",out)
end

function phase07_holdout_reference_dispatch(args)
    length(args)==11 || error("usage: --phase07-holdout-reference LEFT RIGHT DERIVED --run-dir DIR --reference-tol N --energy-order N PYTHON")
    args[5]=="--run-dir" && args[7]=="--reference-tol" && args[9]=="--energy-order" || error("invalid holdout reference options")
    phase07_holdout_input_dispatch(["--phase07-holdout-input",args[2],args[3],args[4]])
    phase07_reference_dispatch(["--phase07-reference",args[4],"--run-dir",args[6],"--reference-tol",args[8],"--energy-order",args[10],args[11]])
end
