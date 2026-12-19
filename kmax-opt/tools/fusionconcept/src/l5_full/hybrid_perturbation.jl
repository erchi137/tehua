# Antisymmetric velocity seeds avoid imposing a net axial impulse or
# changing either internal energy. Keep the unperturbed trajectory intact.
function axial_mode_seed(initial,g,m,relative;phase_weights=(1.,0.))
    M=GK.MHD3D.M
    nr,nz,nφ=g.cells
    m isa Integer && 0<2m<nφ && isfinite(relative) && 0<abs(relative)<1 ||
        throw(ArgumentError("unresolved mode or invalid perturbation amplitude"))
    s=M.copy_state!(GK.MHD3D.MHDState(g),initial)
    for j in 1:nz,i in 1:nr
        ρ=view(initial.mass,i,j,:)
        wave=map(1:nφ) do k
            q=M.primitive_at(initial,g,i,j,k)
            angle=(2k-1)*m/nφ
            relative*sqrt((q.ee+q.ei)/q.ρ)*(phase_weights[1]*sinpi(angle)+phase_weights[2]*cospi(angle))
        end
        mean=dot(ρ,wave)/sum(ρ)
        for k in 1:nφ
            du=wave[k]-mean
            dp=ρ[k]*du
            s.energy[i,j,k]+=du*(initial.axial_momentum[i,j,k]+dp/2)
            s.axial_momentum[i,j,k]+=dp
        end
    end
    M.check_state(s,g)
    s
end

# Half-differences in primitive velocity and in the face fluxes. The
# prescribed background cancels. The positive norm also accounts for
# compressive density and the two thermal responses. This is a response
# norm, not an addition to the physical energy inventory.
function hybrid_response_components!(flux,a,b,initial,g)
    M=GK.MHD3D.M
    for (x,y,z) in zip(M.face_arrays(flux),M.face_arrays(a.field),M.face_arrays(b.field))
        @. x=(y-z)/2
    end
    kinetic=magnetic=compressive=0.
    for index in CartesianIndices(g.cells)
        i,j,k=Tuple(index)
        x=M.primitive_at(a,g,i,j,k)
        y=M.primitive_at(b,g,i,j,k)
        base=M.primitive_at(initial,g,i,j,k)
        dV=g.volume[i]
        kinetic+=dV*base.ρ*sum(abs2,x.v.-y.v)/8
        magnetic+=dV*M.magnetic_energy_density(flux,g,i,j,k)
        compressive+=dV*((x.ee-y.ee)^2/base.ee+(x.ei-y.ei)^2/base.ei+
            (base.ee+base.ei)*((x.ρ-y.ρ)/base.ρ)^2)/8
    end
    value=sqrt(kinetic+magnetic+compressive)
    isfinite(value) && value>0 || throw(DomainError(value,"unresolved paired fluid response"))
    (;value,parts=Dict("kinetic_J"=>kinetic,"magnetic_J"=>magnetic,"compressive_J"=>compressive))
end

hybrid_response_norm!(args...)=hybrid_response_components!(args...).value

# Signed square-root-energy coordinates. Retain both faces of each
# component to reproduce the CT magnetic norm, including the axis limit.
function common_mode_coordinates(pair,run,m)
    H=GK.L5Hybrid
    M=H.MHD
    a,b=pair
    g=run.model.mhd.grid
    nr,nz,np=g.cells
    channels=(:density,:electron,:ion,:velocity,:magnetic,:particles)
    data=[Float64[] for _ in channels]
    faces(i,j,k)=begin
        kp=mod1(k+1,np)
        f(s)=(sqrt(g.rf[i]/g.r[i])*M.radial_field(s,g,i,j,k),
            sqrt(g.rf[i+1]/g.r[i])*M.radial_field(s,g,i+1,j,k),
            M.axial_field(s,g,i,j,k),M.axial_field(s,g,i,j+1,k),
            M.azimuthal_field(s,g,i,j,k),M.azimuthal_field(s,g,i,j,kp))
        (f(a.state.field).-f(b.state.field))./2
    end
    for j in 1:nz,i in 1:nr
        raw=zeros(12,np)
        for k in 1:np
            x=M.primitive_at(a.state,g,i,j,k)
            y=M.primitive_at(b.state,g,i,j,k)
            q=M.primitive_at(run.initial,g,i,j,k)
            w=sqrt(g.volume[i]/2)
            raw[1,k]=w*sqrt(q.ee+q.ei)*(x.ρ-y.ρ)/(2q.ρ)
            raw[2,k]=w*(x.ee-y.ee)/(2sqrt(q.ee))
            raw[3,k]=w*(x.ei-y.ei)/(2sqrt(q.ei))
            raw[4:6,k].=w*sqrt(q.ρ)/2 .* (x.v.-y.v)
            raw[7:12,k].=w/sqrt(2M.μ₀) .* faces(i,j,k)
        end
        for wave in (sinpi,cospi)
            coeff=raw*[sqrt(2/np)*wave((2k-1)*m/np) for k=1:np]
            for (u,r) in enumerate((1:1,2:2,3:3,4:6,7:12))
                append!(data[u],view(coeff,r))
            end
        end
    end
    # Lagrangian marker identity is shared, independent of cell crossing.
    a.p.active==b.p.active || throw(ArgumentError("wall event splits the perturbation pair"))
    for i in eachindex(a.p.active)
        iszero(a.p.active[i]) && continue
        factor=sqrt(a.p.weight[i]*a.p.species.mass_kg/8)
        append!(last(data),factor .* (H.velocity(a.p,i).-H.velocity(b.p,i)))
    end
    (;channels,vector=reduce(vcat,data),widths=length.(data))
end

"""Restricted axial sine/cosine SVD on the driven two-fluid map, then
independent nonlinear Hybrid replay of its lifted singular vector."""
function compare_axial_mode(run,m,duration;amplitude=1e-5,threaded=false,check_deadline=()->nothing)
    H=GK.L5Hybrid
    M=H.MHD3D
    card=run.model.mhd
    g=card.grid
    run.audit.passed && iszero(run.audit.numerical_floor_injection_J) &&
        isapprox(duration,run.duration_s;rtol=1e-12) && isapprox(duration,run.steps*card.dt;rtol=1e-12) &&
        all(==(1),run.particles.active) || throw(ArgumentError("requires common full clock and fixed marker launches"))
    function evolve(direction,hybrid)
        pair=map((-1.,1.)) do sign
            state=axial_mode_seed(run.initial,g,m,-sign*amplitude;phase_weights=direction)
            p=copy(run.particles)
            w=hybrid ? H.HybridWorkspace(g,run.background,p;measure_wall=true) :
                M.MHD3DWorkspace(g,run.background;measure_wall=true)
            (;state,p,w,initial=H.hybrid_inventory(state,p,g))
        end
        ledger=[H.HybridLedger(),H.HybridLedger()]
        snapshots=[common_mode_coordinates(pair,run,m)]
        for step in 1:run.steps
            check_deadline()
            for (j,u) in pairs(pair)
                if hybrid
                    ledger[j]+=H.hybrid_step!(u.state,u.p,u.w,run.model,step;threaded,fluid_solver=run.fluid_solver)
                else
                    M.step!(u.state,u.w,g,card.physics,card.wall,card.drive,(step-1)*card.dt,card.dt)
                end
            end
            push!(snapshots,common_mode_coordinates(pair,run,m))
        end
        if hybrid
            for (j,u) in pairs(pair)
                audit=H.independent_hybrid_balance(u.initial,H.hybrid_inventory(u.state,u.p,g),ledger[j])
                audit.passed && iszero(audit.numerical_floor_injection_J) ||
                    throw(ArgumentError("Hybrid paired balance failed"))
            end
        end
        snapshots
    end
    s=evolve((1.,0.),false)
    c=evolve((0.,1.),false)
    matrix(k)=hcat(s[k].vector,c[k].vector)
    mode=FusionConceptStage01.Solvers.law_projected_gain(matrix(1),matrix(length(s)))
    direction=mode.direction/norm(mode.direction)
    replay=evolve(direction,true)
    scale=norm(first(replay).vector)
    rows=map(eachindex(s)) do k
        a=matrix(k)*direction
        b=replay[k].vector
        nr=sum(s[k].widths[1:5])
        # The two-fluid map has no marker response, even if a marker exits.
        a=vcat(a[1:nr],zeros(length(b)-nr))
        ends=cumsum(replay[k].widths)
        parts=map(eachindex(ends)) do i
            r=(i==1 ? 1 : 1+ends[i-1]):ends[i]
            (;component=String(s[k].channels[i]),linear_J=sum(abs2,a[r]),
                hybrid_J=sum(abs2,b[r]),difference_J=sum(abs2,a[r].-b[r]))
        end
        (;time_s=(k-1)*card.dt,linear_gain=norm(a)/scale,hybrid_gain=norm(b)/scale,
            relative_distance=norm(a-b)/scale,parts)
    end
    first(rows).relative_distance<1e-6 || throw(ArgumentError("singular direction lift failed"))
    (;m,direction,mode.gain,amplitude,rows,scope="axial m subspace, two-fluid tangent vs Hybrid, not shell DAE")
end

function hybrid_mode_response(run,m,amplitude,refine;threaded,check_deadline)
    H=GK.L5Hybrid
    M=H.MHD3D
    base=run.model
    card=base.mhd
    g=card.grid
    model=H.HybridModel(M.TrajectoryModel3D(g,card.physics,card.wall,card.drive,card.dt/refine);
        particle_wall=base.particle_wall,collisions=base.collisions,seed=base.seed)
    pair=map((amplitude,-amplitude)) do signed
        state=axial_mode_seed(run.initial,g,m,signed)
        p=copy(run.particles)
        (;state,p,initial=H.hybrid_inventory(state,p,g),workspace=H.HybridWorkspace(g,run.background,p;measure_wall=true))
    end
    ledger=[H.HybridLedger(),H.HybridLedger()]
    flux=M.M.FaceFluxes(g)
    response()=hybrid_response_components!(flux,pair[1].state,pair[2].state,run.initial,g)
    initial=last_response=response()
    series=[1.]
    for step in 1:refine*run.steps
        check_deadline()
        for (i,q) in pairs(pair)
            ledger[i]+=H.hybrid_step!(q.state,q.p,q.workspace,model,step;threaded,fluid_solver=run.fluid_solver)
        end
        if step%refine==0
            last_response=response()
            push!(series,last_response.value/initial.value)
        end
    end
    defect=map(eachindex(pair)) do i
        q=pair[i]
        final=H.hybrid_inventory(q.state,q.p,g)
        check=H.independent_hybrid_balance(q.initial,final,ledger[i])
        check.passed && iszero(check.numerical_floor_injection_J) ||
            throw(DomainError(check.maximum_error,"perturbed Hybrid trajectory failed independent balance"))
        check.maximum_error
    end
    components=Dict{String,Any}("mode"=>m,"relative_seed_pair"=>[amplitude,-amplitude],
        "start_offset_s"=>0.0,"end_offset_s"=>model.mhd.dt*refine*run.steps,
        "step_s"=>model.mhd.dt,"steps"=>refine*run.steps,
        "initial"=>initial.parts,"final"=>last_response.parts)
    components["component_sha256"]=FusionConceptStage01.discovery_contract_digest(components)
    (;series,defect,step_s=model.mhd.dt,initial_norm=initial.value,components)
end

"""Measure finite-window response, separately from beta fixed-point convergence.

Probe resolved axial-velocity harmonics at two amplitudes and two time
resolutions, with paired particle random numbers at each resolution.
A few azimuthal modes do not certify stability against arbitrary perturbations.
"""
function hybrid_perturbation_window(run,requested_s;amplitude=1e-5,modes=(1,2),
        threaded=true,check_deadline=()->nothing)
    isfinite(requested_s) && requested_s>0 && isfinite(amplitude) && 0<amplitude<1 &&
        !isempty(modes) && allunique(modes) && all(m->m isa Integer && m>0,modes) ||
        throw(ArgumentError("invalid Hybrid perturbation request"))
    run.audit.passed && iszero(run.audit.numerical_floor_injection_J) ||
        throw(ArgumentError("an audited Hybrid trajectory is required"))
    nφ=run.model.mhd.grid.cells[3]
    rows=Dict{String,Any}[]
    obs=run.model.mhd.dt*run.steps
    isfinite(obs) && obs>0 && isapprox(obs,run.duration_s;rtol=1e-12,atol=0) ||
        throw(ArgumentError("Hybrid sample clock differs from the audited trajectory"))
    covers=isapprox(obs,requested_s;rtol=1e-12,atol=0)
    gaps=String[]
    report=Dict{String,Any}("status"=>"unavailable","decision"=>"unknown","modes"=>rows,
        "observed_duration_s"=>obs,"requested_duration_s"=>requested_s,"covers_window"=>covers,
        "sample_offsets_s"=>collect(0:run.steps).*run.model.mhd.dt,
        "direction_comparison"=>"unmapped",
        "component_weights"=>"initial rho, ee, ei per cell and physical volume; face flux half difference; no particle norm",
        "window_ratio"=>obs/requested_s,"requested_modes"=>collect(modes),
        "seed_basis"=>"mass-centered sin(m phi) axial velocity times sqrt((ee+ei)/rho)",
        "normalization"=>"paired fluid and magnetic half-difference norm divided by its initial value",
        "unresolved_modes"=>Int[m for m in modes if 2m>=nφ],"gaps"=>gaps,
        "scope"=>"paired axial velocity seeds on the same Hybrid trajectory, fluid and magnetic norm only")
    covers || push!(gaps,"trajectory does not cover the requested interval")
    isempty(report["unresolved_modes"]) || push!(gaps,"azimuthal grid does not resolve all requested modes")
    if !isempty(run.injections)
        push!(gaps,"time refinement needs independently time-resolved birth data")
        return report
    end
    for m in modes
        2m<nφ || continue
        response(a,r)=hybrid_mode_response(run,m,a,r;threaded,check_deadline)
        try
            full=response(amplitude,1)
            half=response(amplitude/2,1)
            fine=response(amplitude/2,2)
            amplitude_error=maximum(abs.(full.series.-half.series))
            step_error=maximum(abs.(half.series.-fine.series))
            growth=log(last(fine.series))/obs
            push!(rows,Dict{String,Any}("mode"=>m,"relative_seed"=>amplitude,
                "component_support"=>[q.components for q in (full,half,fine)],
                "initial_norm_sqrt_J"=>[full.initial_norm,half.initial_norm,fine.initial_norm],
                "growth_rate_support_s"=>[log(last(q.series))/obs for q in (full,half,fine)],
                "coarse_amplification"=>full.series,"half_seed_amplification"=>half.series,
                "refined_amplification"=>fine.series,"refined_step_s"=>fine.step_s,
                "amplitude_difference"=>amplitude_error,"time_step_difference"=>step_error,
                "window_growth_rate_s"=>growth,"peak_amplification"=>maximum(fine.series),
                "maximum_balance_defect"=>maximum(maximum(q.defect) for q in (full,half,fine))))
        catch err
            err isa DomainError || rethrow()
            push!(gaps,"mode $m: "*sprint(showerror,err))
        end
    end
    isempty(rows) && return report
    report["status"]=length(rows)==length(modes) ? "computed" : "partial"
    report["maximum_sampled_growth_rate_s"]=maximum(r["window_growth_rate_s"] for r in rows)
    report["maximum_sampled_amplification"]=maximum(r["peak_amplification"] for r in rows)
    report["coverage"]="finite seeds only, no global stability certificate"
    report
end
