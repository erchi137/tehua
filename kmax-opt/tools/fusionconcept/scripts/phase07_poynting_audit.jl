# Independent no-advance audit of weighted Poynting sources and scalar field evaluation.
using LinearAlgebra
function phase07_poynting_audit(args)
    length(args)==4 || error("usage: --phase07-poynting-audit COMPILED_CANDIDATE OPERATOR_ROLES_TOML OUTDIR")
    F=FusionConceptStage01;candidate=load_candidate(args[2]);settings=TOML.parsefile(args[3])
    out=abspath(args[4]);ispath(out) && !isempty(readdir(out)) && error("refusing overwrite");mkpath(out)
    y=F.initial_state(candidate);dy=F.initial_rate(candidate); ev=F.assemble_residual(candidate,dy,y,0.0)
    s=F.Physics.law_poynting_sources(candidate,ev,settings)
    field=only(F.IR.operators_using_primitive(candidate,:em_field_biot_savart)); info=field.metadata["phase07_sheet_source"]
    sref=F.IR.connected_source(candidate,F.PortRef(field.id,"segments"));segments=candidate.operators[sref.operator].outputs[sref.port].value
    wire=F.Geometry.em_segments(segments);nc=length(s.mesh.cell_measures)
    iref=F.IR.connected_source(candidate,F.PortRef(field.id,"current"));current=Float64(candidate.operators[iref.operator].outputs[iref.port].value)
    errors=Float64[]
    for seg in (1,size(wire,2)÷2,size(wire,2)÷2+1,size(wire,2))
        group=seg<=size(wire,2)÷2 ? "weight_a" : "weight_b"
        dl=wire[4:6,seg]-wire[1:3,seg]
        expected=current*Float64(info[group])*F.Physics.LAW_EM_GAUSS_W[1]*dl
        observed=s.strengths[:,nc+(seg-1)*length(F.Physics.LAW_EM_GAUSS_T)+1]
        push!(errors,norm(observed-expected)/max(norm(expected),1e-20))
    end
    maximum(errors)<1e-12 || error("Poynting source weights mismatch")
    # Exercise all original analytic terms, including source motion and rates,
    # by a deterministic diagnostic copy (not a simulated physical state).
    vel=copy(s.velocities);qd=copy(s.strength_rates);radot=copy(s.radius_rates)
    for j in eachindex(radot)
        vel[:,j].=[1e-3*(j%3-1),-2e-3*(j%5-2),1e-3]
        qd[:,j].=0.37.*s.strengths[:,j].+[1e-8,-2e-8,3e-8]
        radot[j]=1e-5
    end
    probe=F.Physics.LawPoyntingSources(s.mesh,s.vertex_velocity,s.volume_rate,s.positions,vel,s.strengths,qd,s.radii,radot,
        s.electrostatic,s.face_potential,s.cell_bubble,s.cell_faces,s.barycentric_gradients)
    function vector_reference(x,wpoint,source)
        B=zeros(3);E=zeros(3);J=zeros(3);Bdot=zeros(3);pref=1e-7
        for j in eachindex(source.radii)
            r=x.-view(source.positions,:,j);q=view(source.strengths,:,j);qd=view(source.strength_rates,:,j)
            ws=view(source.velocities,:,j);a=source.radii[j];ad=source.radius_rates[j]
            R2=dot(r,r)+a*a;invR=inv(sqrt(R2));g3=invR/R2;g5=g3/R2
            qr=cross(q,r);rel=wpoint.-ws;dr=dot(r,rel)+a*ad
            B .+= pref.*qr.*g3
            E .-= pref.*(qd.*invR .+ q.*((dot(r,ws)-a*ad)*g3))
            J .+= (1/(4π)).*(3 .* r .* dot(q,r) .+ (2a*a-dot(r,r)).*q).*g5
            Bdot .+= pref.*(cross(qd,r).*g3 .+ cross(q,rel).*g3 .- 3 .* qr .* dr .* g5)
        end
        (B,E,J,Bdot)
    end
    diffs=Float64[]
    for (x,w) in [([.12,.21,.38],[.001,-.002,.003]),([.7,.1,.8],[-.004,.005,.002]),([-.12,.3,.1],[.0,.001,-.003])]
        expected=vector_reference(x,w,probe); actual=F.Physics.law_poynting_field(x,w,probe)
        append!(diffs,[norm(actual[i]-expected[i])/max(norm(expected[i]),1e-20) for i in 1:4])
    end
    maximum(diffs)<1e-10 || error("scalar Poynting field differs from vector reference")
    report=Dict("status"=>"passed_no_advance","source_weight_relative_errors"=>errors,
      "optimized_field_relative_errors"=>diffs,"source_segment_count"=>size(wire,2),
      "checks"=>"four boundary source segments in both groups; B,E,J,Bdot against original vector formula at three nontrivial moving/rate points",
      "new_trajectory_steps"=>0)
    open(joinpath(out,"poynting_audit.toml"),"w") do io;TOML.print(io,report);end
    println("weighted Poynting and optimized field audit passed")
end
