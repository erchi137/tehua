"""Direct finite-mesh Poynting audit for the declared softened Green fields.

This integrates the analytic curl field and its effective source current over
actual tetrahedra, and E×B/μ₀ over actual exterior faces. The energy-dual
cell electrostatic gradient is an energy-dual degree of freedom, not a point
field. A continuous scalar-potential reconstruction preserves each cell's
electric-field average and potential value, including periodic face traces.
Its internal face jump is reported and never credited as a physical sink. This mesh-volume
ledger is distinct from the all-space source/circuit ledger and is not added
to that ledger. It supports linearly moving simplex geometry; quadrature uses
candidate geometry, source strengths, velocities and core sizes.
"""
struct LawPoyntingSources
    mesh::SimplexMeshGeometry
    vertex_velocity::Matrix{Float64}
    volume_rate::Vector{Float64}
    positions::Matrix{Float64}
    velocities::Matrix{Float64}
    strengths::Matrix{Float64}
    strength_rates::Matrix{Float64}
    radii::Vector{Float64}
    radius_rates::Vector{Float64}
    electrostatic::Matrix{Float64}
    face_potential::Vector{Float64}
    cell_bubble::Vector{Float64}
    cell_faces::Matrix{Int}
    barycentric_gradients::Array{Float64,3}
end

"""Lift the cell-dual electrostatic field to a continuous scalar potential.

Each shared triangular face has one cubic bubble coefficient, including one
coefficient shared by periodic face pairs. A quartic cell bubble then preserves
the original potential cell value without changing the cell-average gradient.
The face coefficients solve the divergence-theorem moment equations. Thus for
every cell-current degree of freedom, the reconstructed and original dual
electrostatic powers agree exactly. No residual-dependent power is introduced.
"""
function _law_poynting_potential_lift(mesh, Ephi, phi, metadata)
    nc=length(mesh.cell_measures);nf=length(mesh.face_owner)
    length(phi)==nc || throw(DimensionMismatch("potential lift needs one value per cell"))
    A=zeros(3nc,nf); cell_faces=zeros(Int,4,nc); gradients=zeros(3,4,nc)
    for f in 1:nf
        a,b=mesh.face_owner[f],mesh.face_neighbor[f]
        A[3a-2:3a,f].=mesh.face_area_vectors[:,f]
        b!=0 && (A[3b-2:3b,f].=-mesh.face_area_vectors[:,f])
    end
    for c in 1:nc
        verts=mesh.cells[:,c]
        invT=inv(vcat(ones(1,4),mesh.coordinates[:,verts]))
        gradients[:,:,c].=transpose(invT[:,2:4])
        for k in 1:4
            fv=sort([verts[j] for j in 1:4 if j!=k])
            f=findfirst(i->sort(mesh.face_vertices[:,i])==fv,1:nf)
            f===nothing && throw(ArgumentError("tetrahedral potential lift lost a face"))
            cell_faces[k,c]=f
        end
    end
    paired=Dict{Int,Int}()
    for pair in get(metadata,"periodic_pairs",[])
        fa=findfirst(f->sort(mesh.face_vertices[:,f])==sort(Int.(pair["face_a"])),1:nf)
        fb=findfirst(f->sort(mesh.face_vertices[:,f])==sort(Int.(pair["face_b"])),1:nf)
        (fa===nothing || fb===nothing || fa==fb) && throw(ArgumentError("invalid periodic faces in potential lift"))
        paired[max(fa,fb)]=min(fa,fb)
    end
    groups=[get(paired,f,f) for f in 1:nf];labels=sort(unique(groups));P=zeros(nf,length(labels))
    for f in 1:nf;P[f,findfirst(==(groups[f]),labels)]=1;end
    C=A*P;b=vec(Ephi.*reshape(mesh.cell_measures,1,:))
    p=P*(pinv(C)*b)
    norm(A*p-b)<=1e-9*max(norm(b),1e-12) || throw(ArgumentError(
        "continuous potential reconstruction cannot preserve the declared cell-dual electric-field moments"))
    # The reconstructed scalar has gradient Ephi, so its mean equals -phi.
    bubble=[-phi[c]-0.5*sum(p[cell_faces[k,c]] for k in 1:4) for c in 1:nc]
    p,bubble,cell_faces,gradients
end

function _law_poynting_electrostatic(s::LawPoyntingSources,c::Int,λ)
    E=zeros(3)
    for omitted in 1:4
        p=s.face_potential[s.cell_faces[omitted,c]]
        for j in 1:4
            j==omitted && continue
            factor=60p
            for k in 1:4
                (k==omitted || k==j) || (factor*=λ[k])
            end
            E .+= factor.*view(s.barycentric_gradients,:,j,c)
        end
    end
    for j in 1:4
        factor=840s.cell_bubble[c]
        for k in 1:4; k==j || (factor*=λ[k]); end
        E .+= factor.*view(s.barycentric_gradients,:,j,c)
    end
    E
end

function _law_poynting_face_barycentric(mesh,c,verts,λface)
    λ=zeros(4)
    for k in 1:3
        j=findfirst(==(verts[k]),mesh.cells[:,c])
        j===nothing && throw(ArgumentError("face vertex missing from adjacent tetrahedron"))
        λ[j]=λface[k]
    end
    λ
end

function _law_poynting_rate(e::Evaluation, id::String, shape)
    k=findfirst(b->b.operator_id==id,e.state_index.blocks)
    k===nothing && throw(ArgumentError("$id has no state block for physical Poynting audit"))
    b=e.state_index.blocks[k]
    b.rate_range===nothing && throw(ArgumentError("$id has no differential rate for physical Poynting audit"))
    reshape(Float64.(e.ydot[b.rate_range]),shape)
end

function law_poynting_sources(c::Candidate,e::Evaluation,settings)
    gid=_law_eval_operator_id(settings,"green_field_solution"); gop=c.operators[gid]
    Int(get(e.operator_traces[gid],"root.periodic_image_layers",0))==0 || throw(ArgumentError(
        "finite-mesh Green Poynting audit currently requires the declared free-space field boundary"))
    X=Matrix{Float64}(_law_eval_cell_value(c,e,"mesh_position",settings))
    sid=_law_eval_operator_id(settings,"space_data");sp=c.operators[sid]
    conn=Int.(sp.outputs["connectivity"].value)
    regions=Int.(get(gop.metadata,"region_ids",ones(Int,size(conn,2))))
    mesh=simplex_geometry(X,conn;region_ids=regions); nc=length(mesh.cell_measures)
    wid=_law_eval_operator_id(settings,"mesh_position");wi=findfirst(b->b.operator_id==wid,e.state_index.blocks)
    W=if wi!==nothing && e.state_index.blocks[wi].rate_range!==nothing
        reshape(Float64.(e.ydot[e.state_index.blocks[wi].rate_range]),size(X))
    elseif haskey(sp.outputs,"mesh_velocity_target") && sp.outputs["mesh_velocity_target"].value!==nothing
        Matrix{Float64}(sp.outputs["mesh_velocity_target"].value)
    else
        zeros(size(X))
    end
    size(W)==size(X) || throw(DimensionMismatch("physical Poynting vertex velocity shape differs from geometry"))
    g=_em_source_geometry_rates(mesh,W)
    jid=_law_eval_operator_id(settings,"plasma_current_density")
    J=Matrix{Float64}(_law_eval_cell_value(c,e,"plasma_current_density",settings))
    Jdot=_law_poynting_rate(e,jid,size(J));V=mesh.cell_measures
    cid=_law_eval_operator_id(settings,"coil_current")
    I=_law_eval_scalar_state(c,e,"coil_current",settings)
    Idot=only(_law_poynting_rate(e,cid,(1,)))
    physical=_law_eval_operator(c,settings,"physical_inputs")
    wire=em_segments(physical.outputs["coil_segments"].value)
    radius=Float64(physical.outputs["wire_radius"].value)
    sheet=get(gop.metadata,"phase07_sheet_source",nothing)
    if sheet!==nothing
        phase07_sheet_runtime_response(mesh,physical.outputs["coil_segments"].value,radius,0,gop.metadata)
        size(wire,2)==384 || throw(DimensionMismatch("eight-loop sheet requires 384 ordered source segments"))
    end
    ns=nc+size(wire,2)*length(LAW_EM_GAUSS_T)
    positions=zeros(3,ns);velocities=zeros(3,ns);q=zeros(3,ns);qd=zeros(3,ns)
    radii=zeros(ns);radius_rates=zeros(ns)
    positions[:,1:nc].=mesh.cell_centers;velocities[:,1:nc].=g.cell_velocity
    q[:,1:nc].=J.*reshape(V,1,:)
    qd[:,1:nc].=Jdot.*reshape(V,1,:).+J.*reshape(g.volume_rate,1,:)
    radii[1:nc].=g.core_radius;radius_rates[1:nc].=g.core_rate
    k=nc
    for seg in axes(wire,2)
        x0=view(wire,1:3,seg);dl=view(wire,4:6,seg).-x0
        source_weight=sheet===nothing ? 1.0 : Float64(sheet[seg<=size(wire,2)÷2 ? "weight_a" : "weight_b"])
        for (ξ,w) in zip(LAW_EM_GAUSS_T,LAW_EM_GAUSS_W)
            k+=1;positions[:,k].=x0.+ξ.*dl;q[:,k].=I*source_weight*w.*dl;qd[:,k].=Idot*source_weight*w.*dl;radii[k]=radius
        end
    end
    eid=_law_eval_operator_id(settings,"electric_field_lab")
    haskey(c.operators,eid) || (eid=_law_eval_operator_id(settings,"electric_field"))
    trace=e.operator_traces[eid]
    Ephi=Matrix{Float64}(trace["root.electrostatic_electric_field_V_m"])
    size(Ephi)==(3,nc) || throw(DimensionMismatch("electrostatic field and cells differ"))
    phi=Float64.(vec(_law_eval_cell_value(c,e,"electric_potential",settings)))
    p,bubble,cell_faces,gradients=_law_poynting_potential_lift(mesh,Ephi,phi,c.operators[eid].metadata)
    LawPoyntingSources(mesh,W,g.volume_rate,positions,velocities,q,qd,radii,radius_rates,Ephi,
        p,bubble,cell_faces,gradients)
end

# B, laboratory E_ind, curl(B)/μ₀, and B time derivative following x(t).
function law_poynting_field(x,wpoint,s::LawPoyntingSources)
    bx=by=bz=ex=ey=ez=jx=jy=jz=dx=dy=dz=0.0
    pref=1e-7; inv4pi=1/(4π)
    @inbounds for j in eachindex(s.radii)
        rx=x[1]-s.positions[1,j]; ry=x[2]-s.positions[2,j]; rz=x[3]-s.positions[3,j]
        qx=s.strengths[1,j]; qy=s.strengths[2,j]; qz=s.strengths[3,j]
        vx=s.strength_rates[1,j]; vy=s.strength_rates[2,j]; vz=s.strength_rates[3,j]
        wx=s.velocities[1,j]; wy=s.velocities[2,j]; wz=s.velocities[3,j]
        a=s.radii[j]; ad=s.radius_rates[j]
        r2=rx*rx+ry*ry+rz*rz; R2=r2+a*a; invR=inv(sqrt(R2));g3=invR/R2;g5=g3/R2
        cx=qy*rz-qz*ry;cy=qz*rx-qx*rz;cz=qx*ry-qy*rx
        lx=wpoint[1]-wx;ly=wpoint[2]-wy;lz=wpoint[3]-wz
        dr=rx*lx+ry*ly+rz*lz+a*ad; adv=(rx*wx+ry*wy+rz*wz-a*ad)*g3
        qr=qx*rx+qy*ry+qz*rz; term=2*a*a-r2
        bx+=pref*cx*g3;by+=pref*cy*g3;bz+=pref*cz*g3
        ex-=pref*(vx*invR+qx*adv);ey-=pref*(vy*invR+qy*adv);ez-=pref*(vz*invR+qz*adv)
        jx+=inv4pi*(3*rx*qr+term*qx)*g5;jy+=inv4pi*(3*ry*qr+term*qy)*g5;jz+=inv4pi*(3*rz*qr+term*qz)*g5
        dx+=pref*((vy*rz-vz*ry+qy*lz-qz*ly)*g3-3*cx*dr*g5)
        dy+=pref*((vz*rx-vx*rz+qz*lx-qx*lz)*g3-3*cy*dr*g5)
        dz+=pref*((vx*ry-vy*rx+qx*ly-qy*lx)*g3-3*cz*dr*g5)
    end
    [bx,by,bz],[ex,ey,ez],[jx,jy,jz],[dx,dy,dz]
end

function _law_poynting_gauss(n::Int)
    n>=2 || throw(ArgumentError("Poynting quadrature needs at least two nodes"))
    off=[k/sqrt(4k*k-1) for k in 1:n-1]
    eig=eigen(SymTridiagonal(zeros(n),off))
    ((eig.values .+ 1)./2,vec(eig.vectors[1,:].^2))
end

# The rapidly varying curl of B needs finer sampling near a Green core than
# the far field does. Use a conservative box distance to the active sources.
function _law_poynting_order(vertices, sources::LawPoyntingSources, base::Int)
    lo=vec(minimum(vertices;dims=2)); hi=vec(maximum(vertices;dims=2))
    span=maximum(norm(a-b) for a in eachcol(vertices) for b in eachcol(vertices))
    order=Float64(base)
    for j in eachindex(sources.radii)
        all(iszero,view(sources.strengths,:,j)) && all(iszero,view(sources.strength_rates,:,j)) && continue
        p=view(sources.positions,:,j)
        distance=norm(max.(lo.-p,p.-hi,0.0))
        order=max(order,2.4*span/hypot(distance,sources.radii[j]))
    end
    ceil(Int,min(order,max(base,48)))
end

function _law_poynting_direct_step(previous::LawPoyntingSources,current::LawPoyntingSources,dt::Real;
                                   n::Int=12, resolve_cores::Bool=true)
    old,new=previous.mesh,current.mesh
    old.cells==new.cells || throw(ArgumentError("physical Poynting step changed connectivity"))
    old.face_vertices==new.face_vertices || throw(ArgumentError("physical Poynting step changed face topology"))
    quadrature=Dict(n=>_law_poynting_gauss(n)); μ=LAW_EM_MU0
    max_order=n
    function rule(order)
        max_order=max(max_order,order)
        get!(() -> _law_poynting_gauss(order),quadrature,order)
    end
    ΔU=0.0; remainder=0.0; work=0.0; boundary=0.0; jump=0.0
    for c in eachindex(new.cell_measures)
        verts=new.cells[:,c];V0=old.cell_measures[c];V1=new.cell_measures[c];Vdot=current.volume_rate[c]
        X0=old.coordinates[:,verts];X1=new.coordinates[:,verts];W=current.vertex_velocity[:,verts]
        order=resolve_cores ? max(_law_poynting_order(X0,previous,n),_law_poynting_order(X1,current,n)) : n
        nodes,weights=rule(order)
        for i in eachindex(nodes),j in eachindex(nodes),k in eachindex(nodes)
            r,s,t=nodes[i],nodes[j],nodes[k]
            λ=[(1-r)*(1-s)*(1-t),r,(1-r)*s,(1-r)*(1-s)*t]
            wf=6*weights[i]*weights[j]*weights[k]*(1-r)^2*(1-s)
            x0=X0*λ;x1=X1*λ;wp=W*λ
            B0,_,_,_=law_poynting_field(x0,zeros(3),previous)
            B,E,J,Bdot=law_poynting_field(x1,wp,current)
            E .+= _law_poynting_electrostatic(current,c,λ)
            u0=dot(B0,B0)/(2μ);u1=dot(B,B)/(2μ);dB=B.-B0
            ΔU+=wf*(V1*u1-V0*u0)
            remainder+=wf*(V1*(dot(B,dB.-dt.*Bdot)/μ-dot(dB,dB)/(2μ))+
                (V1-V0-dt*Vdot)*u0-dt*Vdot*(u1-u0))
            work+=wf*V1*dot(J,E)
        end
    end
    for f in eachindex(new.face_owner)
        verts=new.face_vertices[:,f];owner=new.face_owner[f];neighbor=new.face_neighbor[f]
        area=view(new.face_area_vectors,:,f)
        X=new.coordinates[:,verts];W=current.vertex_velocity[:,verts]
        nodes,weights=rule(resolve_cores ? _law_poynting_order(X,current,n) : n)
        for i in eachindex(nodes),j in eachindex(nodes)
            r,s=nodes[i],nodes[j];λ=[(1-r)*(1-s),r,(1-r)*s]
            wf=2*weights[i]*weights[j]*(1-r)
            x=X*λ;wp=W*λ
            B,E,_,_=law_poynting_field(x,wp,current);u=dot(B,B)/(2μ)
            λowner=_law_poynting_face_barycentric(new,owner,verts,λ)
            flux_owner=dot(cross(E.+_law_poynting_electrostatic(current,owner,λowner),B)./μ .- u.*wp,area)
            if neighbor==0
                boundary+=wf*flux_owner
            else
                λneighbor=_law_poynting_face_barycentric(new,neighbor,verts,λ)
                flux_neighbor=dot(cross(E.+_law_poynting_electrostatic(current,neighbor,λneighbor),B)./μ .- u.*wp,area)
                jump+=wf*(flux_owner-flux_neighbor)
            end
        end
    end
    raw=ΔU+dt*(work+boundary)-remainder
    with_jump=raw+dt*jump
    # Retain the original finite-control-volume comparison scale: compare
    # storage change against total absolute work and boundary exchange, with
    # the existing 1 J floor. Do not enlarge it by adding the same storage
    # change or the independent time remainder a second time.
    scale=max(abs(ΔU),dt*(abs(work)+abs(boundary)),1.0)
    (delta_energy_J=ΔU,remainder_J=remainder,effective_current_work_J=dt*work,
     exterior_poynting_J=dt*boundary,internal_electrostatic_jump_J=dt*jump,
     raw_defect_J=raw,defect_with_jump_J=with_jump,scale_J=scale,
     relative_defect=abs(raw)/scale,relative_jump=abs(dt*jump)/scale,max_quadrature_order=max_order)
end

function law_physical_poynting_audit(candidate::Candidate,samples,settings,widths;n::Int=12)
    sources=[law_poynting_sources(candidate,e,settings) for e in samples]
    steps=[_law_poynting_direct_step(sources[k],sources[k+1],widths[k];n) for k in eachindex(widths)]
    delta=sum(x.delta_energy_J for x in steps);rem=sum(x.remainder_J for x in steps)
    work=sum(x.effective_current_work_J for x in steps);boundary=sum(x.exterior_poynting_J for x in steps)
    jump=sum(x.internal_electrostatic_jump_J for x in steps);raw=delta+work+boundary-rem
    scale=max(abs(delta),abs(work)+abs(boundary),1.0)
    (steps=steps,delta_energy_J=delta,remainder_J=rem,effective_current_work_J=work,
     exterior_poynting_J=boundary,internal_jump_J=jump,raw_defect_J=raw,
     accumulated_relative_defect=abs(raw)/scale,
     max_step_relative_defect=maximum((x.relative_defect for x in steps);init=0.0),
     max_step_relative_jump=maximum((x.relative_jump for x in steps);init=0.0),
     quadrature_order=n,max_quadrature_order=maximum((x.max_quadrature_order for x in steps);init=n))
end
