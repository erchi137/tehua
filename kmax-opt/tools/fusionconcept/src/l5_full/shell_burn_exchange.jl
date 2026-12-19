# Spatial integration reuses the seven-species FP step, loss spectra and
# three-domain audit. A volume average is used only for reporting to the
# existing aggregate meters, never to seed the next reaction step.
const cylindrical_sheet_block=FusionConceptStage01.cylindrical_sheet_block
const cylindrical_sheet_drive=FusionConceptStage01.cylindrical_sheet_drive

# Independent material response to a prescribed trajectory, with a
# conserved conductor volume. Rs grows in proportion to radius. This is
# not the radial DAE: expose both the missing force and terminal work.
function cylindrical_sheet_history(rows,coils,length_m,n,mmax,angles,order;
        initial_sheet_ohm,initial_currents_A)
    !isempty(rows) && length(initial_currents_A)==mmax+1 &&
        isfinite(initial_sheet_ohm) && initial_sheet_ohm>0 ||
        throw(ArgumentError("invalid material sheet history"))
    function state(r)
        flux=cylindrical_sheet_drive(coils,r,length_m,n,mmax,angles,order)
        blocks=[cylindrical_sheet_block(r,length_m,n,m,max(order,2m+4)) for m=0:mmax]
        (;flux,blocks)
    end
    r0=first(rows).a.radius_m
    before=state(r0)
    i0=deepcopy(initial_currents_A)
    all(size(i0[j])==size(before.flux[j].psi) && all(isfinite,i0[j]) for j in eachindex(i0)) ||
        throw(ArgumentError("unknown initial current modes"))
    samples=NamedTuple[]
    previous=first(rows).start_s
    last_r=r0
    for row in rows
        r,s=row.a.radius_m,row.b.radius_m
        dt=row.end_s-row.start_s
        row.start_s==previous && r==last_r && dt>0 && isfinite(dt) ||
            throw(ArgumentError("sheet history discontinuity"))
        after=state(s)
        dr=s-r
        modes=map(eachindex(i0)) do j
            a,b=before.blocks[j],after.blocks[j]
            v,u=before.flux[j],after.flux[j]
            delta=u.psi-v.psi
            flux_B=dr.*(u.slope+v.slope)./2
            R=(initial_sheet_ohm/(2r0)).*(r*a.R+s*b.R)
            old=i0[j]
            # Solve for the current increment to preserve static states.
            dL=b.L-a.L
            rhs=-delta-dL*old-dt*(R*old)
            inc=cholesky(Symmetric(b.L+dt/2*R))\rhs
            new=old+inc
            avg=old+inc/2
            joule=dt*dot(avg,R*avg)
            stored=dot(new,b.L*new)/2
            change=stored-dot(old,a.L*old)/2
            work=dot(old,dL*new)/2+dot(avg,delta)
            supply=dot(new,u.psi)-dot(old,v.psi)
            cross=dot(inc,(u.psi+v.psi)/2)+dot(avg,flux_B)
            residual=b.L*new-a.L*old+delta+dt*(R*avg)
            joule>=0 && stored>=0 && all(isfinite,(work,joule,stored,supply,cross)) ||
                throw(DomainError(j,"invalid passive sheet energy"))
            i0[j]=new
            (;harmonic=j-1,current_A=copy(new),stored_J=stored,change_J=change,joule_J=joule,
                mechanical_J=work,winding_supply_J=supply,cross_change_J=cross,
                closure_J=joule+work+change,independent_J=joule+work+change+cross-supply,
                emf_V=-delta/dt,flux_B_difference_Wb=norm(delta-flux_B),faraday_residual_Wb=norm(residual))
        end
        total(k)=sum(getproperty(x,k) for x in modes)
        push!(samples,(;row.start_s,row.end_s,modes,mechanical_J=total(:mechanical_J),
            joule_J=total(:joule_J),winding_supply_J=total(:winding_supply_J),stored_J=total(:stored_J),
            change_J=total(:change_J),cross_change_J=total(:cross_change_J),
            absolute_closure_J=sum(abs(x.closure_J) for x in modes),
            absolute_independent_J=sum(abs(x.independent_J) for x in modes),
            maximum_emf_V=maximum(maximum(abs,x.emf_V) for x in modes)))
        before=after
        previous=row.end_s
        last_r=s
    end
    aggregate(k)=sum(getproperty(x,k) for x in samples)
    (;n,mmax,angles,order,initial_sheet_ohm,initial_currents_A,samples,final_currents_A=i0,
        joule_J=aggregate(:joule_J),mechanical_J=aggregate(:mechanical_J),
        winding_supply_J=aggregate(:winding_supply_J),change_J=aggregate(:change_J),
        absolute_closure_J=aggregate(:absolute_closure_J),absolute_independent_J=aggregate(:absolute_independent_J),
        maximum_emf_V=maximum(x.maximum_emf_V for x in samples),
        scope="isotropic thin passive surface in prescribed 3D windings, axial feed orthogonal, prescribed motion; no grid credit")
end

# Independent winding-linkage and swept-field integrals. The imposed
# windings use the same regularized segment Green field as the installation.
# The cylindrical current sheet remains an ideal material boundary. No
# finite-thickness eddy current or plasma response is inferred here.
function winding_annulus_integrals(coils,r0,r1,length_m,outer;order=8)
    F=FusionConceptStage01
    P=F.Physics
    mu=F.BENCHMARK_MU0
    !isempty(coils) && order>=2 && all(isfinite,(r0,r1,length_m,outer)) &&
        0<min(r0,r1)<=max(r0,r1)<=outer && length_m>0 ||
        throw(ArgumentError("invalid winding annulus"))
    q,w=P._law_poynting_gauss(order)
    z,h=P._law_poynting_gauss(2order)
    lines=P.prepare_coil_point_field(coils)
    # curl B for a closed regularized line is the convolution with
    # 3a²/[4π(|x-x'|²+a²)^(5/2)]. Endpoint gradients cancel at vertices.
    function current_z(point)
        value=0.
        for seg in lines
            iszero(seg.axis[3]) && continue
            offset=point.-seg.origin
            t=dot(seg.axis,offset)
            s=t-seg.length_m
            rho2=seg.radius2+sum(abs2,Neutronics.cross3(seg.axis,offset))
            u=t/hypot(t,sqrt(rho2))
            v=s/hypot(s,sqrt(rho2))
            value+=seg.factor*seg.axis[3]*seg.radius2*(u-v)*(3-u^2-u*v-v^2)/rho2^2
        end
        value/mu
    end
    # The independent line integral runs up the inner cylinder, across
    # the upper end, down the outer cylinder and across the lower end.
    total=absolute=background=work=contour=radial=0.
    m=2order+1
    for k in 1:m
        s,c=sincospi((2k-1)/m)
        at(r,y)=(r*c,r*s,y)
        Bphi=absB=stored=joule=0.
        path=zeros(3,2length(z)+2length(q))
        for (i,u) in enumerate(z)
            y=(u-.5)*length_m
            path[:,2i-1].=at(r0,y)
            path[:,2i].=at(r1,y)
            for (j,v) in enumerate(q)
                r=r0+(r1-r0)*v
                p=at(r,y)
                B=P.coil_point_magnetic_field(lines,p)
                measure=(r1-r0)*length_m*h[i]*w[j]
                b=c*B[2]-s*B[1]
                Bphi+=measure*b
                absB+=abs(measure*b)
                stored+=measure*π*r*dot(B,B)/mu
                joule-=measure*mu*r*log(outer/r)*current_z(p)
                radial+=measure/r/m
            end
        end
        for (j,v) in enumerate(q)
            r=r0+(r1-r0)*v
            path[:,2length(z)+2j-1].=at(r,length_m/2)
            path[:,2length(z)+2j].=at(r,-length_m/2)
        end
        A=P.curve_coil_field(path,coils).vector_potential_T_m
        az=sum(length_m*h[i]*(A[3,2i-1]-A[3,2i]) for i in eachindex(z))
        ar=sum((r1-r0)*w[j]*dot((c,s,0.),A[:,2length(z)+2j-1].-A[:,2length(z)+2j]) for j in eachindex(q))
        contour+=(az+ar)/m
        total+=Bphi/m
        absolute+=absB/m
        background+=stored/m
        work+=joule/m
    end
    (;flux_Wb=total,contour_Wb=contour,absolute_flux_Wb=absolute,
        static_J=background,induced_J_A=work,inductance_H=mu*radial/(2π))
end

function winding_surface_term(coils,r,length_m,outer,order)
    P=FusionConceptStage01.Physics
    segments=P.prepare_coil_point_field(coils)
    z,w=P._law_poynting_gauss(2order)
    result=0.
    m=2order+1
    for k in 1:m
        s,c=sincospi((2k-1)/m)
        for (i,u) in enumerate(z)
            B=P.coil_point_magnetic_field(segments,(r*c,r*s,(u-.5)*length_m))
            result+=w[i]*(c*B[2]-s*B[1])
        end
    end
    r*log(outer/r)*length_m*result/m
end

# In the annulus E_z=-mu*log(R/r)*dI/dt/(2pi). Use endpoint
# polarization for the induction power and a signed volume integral
# for moving-face storage. The fixed winding supply and the liner have
# distinct terminals. A nonzero mismatch is a required physical solve,
# never an after-the-fact adjustment of the grid account.
function winding_absorber_history(rows,coils,length_m,circuit;order=8)
    outer=circuit["return_radius_m"]
    first_state=first(rows).a
    q=winding_annulus_integrals(coils,first_state.radius_m,outer,length_m,outer;order)
    psi=q.flux_Wb
    line=q.contour_Wb
    induction=q.induced_J_A
    L=q.inductance_H
    previous_end=first(rows).start_s
    last_state=first_state
    first_surface=winding_surface_term(coils,first_state.radius_m,length_m,outer,order)
    records=NamedTuple[]
    for row in rows
        a,b=row.a,row.b
        a==last_state && row.start_s==previous_end && row.end_s>row.start_s && max(a.radius_m,b.radius_m)<outer ||
            throw(ArgumentError("discontinuous winding history"))
        sweep=winding_annulus_integrals(coils,a.radius_m,b.radius_m,length_m,outer;order)
        stop=winding_surface_term(coils,b.radius_m,length_m,outer,order)
        I=(a.current_A+b.current_A)/2
        dI=b.current_A-a.current_A
        L1=L-sweep.inductance_H
        psi1=psi-sweep.flux_Wb
        line1=line-sweep.contour_Wb
        induction1=induction-sweep.induced_J_A
        self_lab=dI*(a.current_A*L+b.current_A*L1)/2
        lab=self_lab+dI*(first_surface+stop)/2
        mutual=-I*sweep.flux_Wb
        pinch=-a.current_A*b.current_A*sweep.inductance_H/2
        moving=lab+pinch+mutual-sweep.static_J
        imposed=dI*(induction+induction1)/2
        change=dI*(psi+psi1)/2+mutual
        own=(b.current_A^2*L1-a.current_A^2*L)/2
        storage=own+change-sweep.static_J
        dt=row.end_s-row.start_s
        demand=I*((L1*b.current_A-L*a.current_A)-sweep.contour_Wb)
        measured=row.supply_J-row.joule_J-row.recovery_bus_J-row.switch_heat_J-row.capacitor_change_J
        mechanical=row.plasma_pdv_J+row.axial_work_J+row.actuator_J+pinch+mutual-row.drag_J
        push!(records,(;row.start_s,row.end_s,lab_J=lab,moving_J=moving,advected_static_J=sweep.static_J,
            magnetic_change_J=storage,self_change_J=own,cross_change_J=change,
            induced_work_J=imposed,field_defect_J=moving-imposed-storage,
            liner_work_J=pinch+mutual,mutual_work_J=mutual,mechanical_defect_J=mechanical,
            winding_supply_J=dI*(line+line1)/2-I*sweep.contour_Wb,
            circuit_defect_J=measured-demand,mutual_emf_V=-sweep.contour_Wb/dt,
            flux_discrepancy_Wb=psi1-line1,absolute_local_work_J=abs(I)*sweep.absolute_flux_Wb,
            self_defect_J=own-row.magnetic_change_J,switched_J=row.switch_heat_J,
            row.joule_J,row.recovery_bus_J,row.capacitor_change_J,row.supply_J))
        previous_end=row.end_s
        psi,line,L,induction,first_surface,last_state=psi1,line1,L1,induction1,stop,b
    end
    absolute(k)=sum(abs(getproperty(r,k)) for r in records)
    (;order,records,initial=q,absolute_field_defect_J=absolute(:field_defect_J),
        absolute_circuit_defect_J=absolute(:circuit_defect_J),absolute_mechanical_defect_J=absolute(:mechanical_defect_J),
        absolute_induced_work_J=absolute(:induced_work_J),absolute_winding_supply_J=absolute(:winding_supply_J),
        absolute_local_work_J=absolute(:absolute_local_work_J),
        net_winding_supply_J=sum(r.winding_supply_J for r in records),
        scope="imposed 3D winding field and ideal moving sheet, no plasma, skin effect or winding-current feedback")
end

"""Energy across the moving inner face of a thin coaxial annulus.
Positive face flux enters the field. Positive mechanical work goes to
the liner. The pressure quadrature is the volume average of B²/(2μ)
over the swept annulus with the two endpoint currents polarized.
"""
function moving_absorber_step(a,b,x,circuit,K,length_m,dt)
    r0,r1=a.radius_m,b.radius_m
    I0,I1=a.current_A,b.current_A
    outer=circuit["return_radius_m"]
    R=circuit["resistance_ohm"]
    all(v->isfinite(v) && v>0,(r0,r1,I0,I1,outer,K,length_m,R,dt)) &&
        max(r0,r1)<outer || throw(ArgumentError("invalid moving coaxial state"))
    dr=dt*x.speed
    abs(r1-r0-dr)<=1e-12*max(r1,r0) || throw(ArgumentError("absorber motion and accepted displacement differ"))
    area=π*length_m*(r0+r1)
    dV=area*dr
    # On a swept cylindrical volume dV=2π l r dr. The magnetic
    # pressure integral is logarithmic, regular also at a turning point.
    pressure=K*I0*I1/(2area)*(iszero(dr) ? inv(r0) : log1p(dr/r0)/dr)
    pinch=-pressure*dV
    I=(I0+I1)/2
    supply=dt*x.voltage*I
    joule=dt*R*I^2
    load=dt*x.recovery_ohm*I^2
    switched=dt*x.switch_W
    bus=dt*x.bus_W
    capacitor=b.capacitor_J-a.capacitor_J
    tau=get(x,:buffer_time_s,nothing)
    buffer_error=if tau===nothing
        iszero(x.recovery_ohm) && iszero(bus) && iszero(switched) && iszero(a.capacitor_J) && iszero(b.capacitor_J) ||
            throw(ArgumentError("unresolved recovery buffer"))
        0.
    else
        isfinite(tau) && tau>0 && 0<=switched<=load || throw(ArgumentError("invalid recovery conversion"))
        expected=-expm1(-dt/tau)*((load-switched)*tau/dt-a.capacitor_J)
        abs(capacitor-expected)/max(a.capacitor_J,b.capacitor_J,load,floatmin(Float64))
    end
    all(v->isfinite(v) && v>=0,(supply,joule,load,switched,bus,a.capacitor_J,b.capacitor_J)) ||
        throw(ArgumentError("invalid electric or recovery meter"))
    L0=K*log(outer/r0)
    L1=K*log(outer/r1)
    emf=dt*(x.voltage-(R+x.recovery_ohm)*I)
    flux=L1*I1-L0*I0
    field=b.magnetic_J-a.magnetic_J
    # E_lab=E_material-v×B. The lab Poynting flux contains twice
    # the advected field energy. Subtract the swept storage exactly once.
    lab=I*emf+2pressure*dV
    face=lab-pressure*dV
    pdv=x.pressure_force_N*dr
    actuator=dt*x.actuator_W
    drag=dt*x.drag_W
    axial=a.axial_J-b.axial_J
    eddy=dt*get(x,:sheet_work_W,0.)
    relative(y,z,scale...)=abs(y-z)/max(abs(y),abs(z),abs.(scale)...,floatmin(Float64))
    residuals=(;flux=relative(flux,emf,L0*I0,L1*I1),
        stored=max(relative(a.magnetic_J,L0*I0^2/2),relative(b.magnetic_J,L1*I1^2/2)),
        face=relative(face,field,a.magnetic_J,b.magnetic_J),
        pressure=relative(pdv,dt*x.pdv_W),pinch=relative(pinch,dt*x.pinch_W),
        winding=relative(joule,dt*x.ohmic_W),source=relative(supply,dt*x.supply_W),
        buffer=buffer_error,recovery=relative(load,switched+bus+capacitor,a.capacitor_J,b.capacitor_J),
        mechanics=relative(drag,pdv+pinch+axial+actuator+eddy,pdv,pinch,axial,actuator,a.axial_J,b.axial_J),
        total=relative(supply+pdv+axial+actuator+eddy,field+joule+switched+bus+capacitor+drag,
            supply,pdv,axial,actuator,field,joule,switched,bus,capacitor,drag))
    worst=maximum(values(residuals))
    isfinite(worst) || throw(ArgumentError("unresolved moving-face balance"))
    (;swept_m3=dV,lab_poynting_J=lab,moving_face_J=face,plasma_pdv_J=pdv,magnetic_work_J=pinch,
        axial_work_J=axial,actuator_J=actuator,drag_J=drag,magnetic_change_J=field,
        supply_J=supply,joule_J=joule,switch_heat_J=switched,capacitor_change_J=capacitor,
        recovery_bus_J=bus,flux_change_Wb=flux,residuals,worst)
end

function shell_exchange_substep!(state,g,dt)
    F=FusionConceptStage01
    p=state.populations
    closure=state.closure
    V=state.volumes
    n=length(V)
    temperatures=map(p) do pop
        ion=view(pop,:,1:3)
        e=view(pop,:,4)
        (2/3)*Edge.keV_J/F.BENCHMARK_KB*(Edge.energy_moment(g,ion)/sum(ion)+dot(g.energy,e)/sum(e))
    end
    chi=closure.scale.*(temperatures./closure.temperature_K).^1.5
    outward=[zero(first(p)) for _ in 1:n-1]
    inward=zero.(outward)
    rate=zeros(n,4)
    # The shell model transports heat, not net particles, across internal
    # faces. Exchange equal particle numbers in opposite directions using
    # the donor spectra. The energy moment is the FV conductive flux.
    for k in 1:4
        density=[sum(view(pop,:,k))*Edge.density_unit for pop in p]
        G=F.shell_diffusive_conductance(closure.geometry,chi.*density)
        for i in 1:n-1
            count=G[i+1]
            iszero(count) && continue
            for (donor,flux) in ((i,outward[i]),(i+1,inward[i]))
                spectrum=view(p[donor],:,k)
                rate[donor,k]+=count/(V[donor]*density[donor])
                flux[:,k].=spectrum.*(count/sum(spectrum))
            end
        end
    end
    # Recompute the nonlinear diffusivity at each positive explicit step.
    # Include both faces in the donor CFL bound, independent of net flux.
    h=min(dt,0.5/maximum(rate))
    isfinite(h) && h>0 && dt-h<dt || throw(DomainError(h,"unresolved shell exchange timescale"))
    exchanged=Edge.exchange_shell_spectra(g,p,V,outward,inward,h)
    for i in eachindex(p)
        p[i].=exchanged.populations[i]
    end
    h,exchanged.faces
end

function shell_exchange(state,g,dt)
    remaining=dt
    total=nothing
    count=0
    while remaining>0
        h,faces=shell_exchange_substep!(state,g,remaining)
        count+=1
        if total===nothing
            total=[(;particles_s=zeros(length(f.particles_s)),power_W=zeros(length(f.power_W))) for f in faces]
        end
        for (mean,instant) in zip(total,faces)
            mean.particles_s.+=instant.particles_s.*(h/dt)
            mean.power_W.+=instant.power_W.*(h/dt)
        end
        remaining-=h
    end
    [merge(f,(;substeps=count)) for f in total]
end

function shell_exterior_face(face,weight)
    face===nothing && return nothing
    pair=get(face,:directional_exchange,nothing)
    transfer=pair===nothing ? nothing : merge(pair,(;outward=pair.outward./weight,inward=pair.inward./weight,
        initial=pair.initial./weight,remaining=pair.remaining./weight))
    merge(face,(;particles_per_s=face.particles_per_s./weight,energy_keV_per_s=face.energy_keV_per_s./weight,
        directional_exchange=transfer,nodal_rates=face.nodal_rates===nothing ? nothing : face.nodal_rates./weight))
end

# For the scalar open-tube screen there is no measured energy spectrum.
# Use the declared thermal boundary for this face, once, instead of
# routing a second copy of its heat to the SOL. With a resolved kinetic
# spectrum the measured nodal face remains the sole radial exchange.
function shell_reservoir_exchange!(pop,g,closure,volume,dt)
    kb=FusionConceptStage01.BENCHMARK_KB
    Ti=2Edge.keV_J*Edge.energy_moment(g,view(pop,:,1:3))/(3kb*sum(view(pop,:,1:3)))
    Te=2Edge.keV_J*dot(g.energy,view(pop,:,4))/(3kb*sum(view(pop,:,4)))
    chi=last(closure.scale)*((Te+Ti)/closure.temperature_K)^1.5
    rate=chi/(volume*closure.outer_metric_m_inv)
    all(x->isfinite(x)&&x>=0,(rate,closure.reservoir_K)) ||
        throw(DomainError(rate,"invalid shell thermal boundary"))
    # Exponential update at the instantaneous diffusivity. The change of
    # the first energy moment is also the signed exterior heat transfer.
    fraction=-expm1(-dt*rate)
    function transfer(k)
        p=view(pop,:,k)
        before=dot(g.energy,p)
        reservoir=1.5kb*closure.reservoir_K*sum(p)/Edge.keV_J
        loss=Edge.passive_wall_partition(before,(before-reservoir)*fraction).absorbed
        if loss>0
            loss<before || throw(DomainError(loss,"thermal link exhausted its donor"))
            Edge.cool!(p,g,-log1p(-loss/before))
        end
        isapprox(before-dot(g.energy,p),loss;atol=128eps(max(before,abs(loss))),rtol=1e-12) ||
            error("outer-shell heat transfer differs from the resolved energy moment")
        loss
    end
    (;ion=sum(transfer,1:3),electron=transfer(4))
end

function sol_cell_channels(edge,mix,scale)
    raw=edge.channels
    Dict("upstream"=>mix.upstream.*scale,"gas_in"=>mix.gas_in.*scale,
        "target_incident"=>mix.target_incident.*scale,"recycled"=>mix.recycled.*scale,
        "ion"=>raw.ion.*scale,"cx"=>raw.cx.*scale,"target_cx"=>raw.target_cx.*scale,
        "capture"=>raw.capture.*scale,"survived"=>raw.survived.*scale,"flux"=>edge.flux.*scale)
end

function shell_burn_state(seed,s)
    n=length(seed.volumes)
    weights=seed.volumes./s.volume
    length(s.shell_cold_fuel.shell_pair_rates_s)==n || throw(DimensionMismatch("per-zone fuel"))
    all(p->length(p.incident_shell_W)==n,s.shell_cold_fuel.drives.rf_ports) ||
        throw(DimensionMismatch("per-zone RF"))
    # The measured outer radial face is debited once, from the exterior
    # reservoir. Internal radial transport is accounted in shell_exchange.
    exterior=shell_exterior_face(get(s,:radial_moments,nothing),last(weights))
    open_parallel=s.transport.loss_cone>0 && seed.closure.bulk=="gas_dynamic"
    !open_parallel && s.transport.loss_cone>0 &&
        throw(ArgumentError("open parallel loss on a closed shell"))
    to_wall=open_parallel && get(seed.closure,:outer,"")=="conducting_reservoir"
    reservoir_link=exterior===nothing && to_wall
    if to_wall && exterior!==nothing
        # The measured energy spectrum already contains conductive heat.
        # Only its advective share continues to the downstream SOL.
        exterior.open_parallel || throw(ArgumentError("expected an open radial spectrum"))
        flux=s.physical_fluxes
        # The signed kinetic heat is not itself the wall power. The SOL
        # owns the complete two-way spectrum until the step partitions it.
        exterior=merge(exterior,(;wall_conductive_W=(;ion=flux.ion_conductive_W,electron=flux.electron_conductive_W)))
    end
    merge(seed,(;neutral_stock=[zeros(4),zeros(4)],weights,populations=deepcopy(seed.populations),open_parallel,exterior,reservoir_link,
        edges=Any[nothing for _ in 1:n],fast=[zeros(length(s.fast_energy)) for _ in 1:n]))
end

function burn_shell_step!(pop,fast,recorded,x,book,dt,domains,state,a,b;compare=false)
    s=recorded.original
    p=state.populations
    faces=shell_exchange(state,s.g,dt)
    weights=state.weights
    n=length(p)
    rows=NamedTuple[]
    diagnostics=NamedTuple[]
    source=s.shell_cold_fuel
    active=book!==nothing
    beam=get(source.drives,:atomic_beam,nothing)
    flight=beam!==nothing && hasproperty(beam,:rays) ? ray_step(beam,a,b) : nothing
    for i in eachindex(p)
        w=weights[i]
        volume=state.volumes[i]
        outer=i==n
        interior=!outer && !state.open_parallel
        fraction=state.open_parallel ? w : Float64(outer)
        # The single declared exhaust/pump area is partitioned over parallel
        # tubes in proportion to represented volume. No extra ports are made.
        feed=merge(source,(;pairs_s=source.shell_pair_rates_s[i]))
        gas=get(source.drives,:atomic_gas,nothing)
        if gas!==nothing
            # One source enters the outermost volume, never every parallel tube.
            rate=outer ? gas.peak_pairs_s*rf_exposure(gas.schedule,a,b)/(b-a) : 0.
            feed=merge(feed,(;gas_pairs_s=rate))
            if outer && hasproperty(gas,:contract)
                neutral=neutral_step!(state.neutral_stock,gas,source,p[i],s.g,a,b)
                feed=merge(feed,(;neutral))
            end
        end
        if flight!==nothing
            ne=sum(p[i][:,4])
            drive_domain(beam.contract,1000*(2/3)*dot(s.g.energy,p[i][:,4])/ne,ne*Edge.density_unit)
            packets=flight.captures[i]
            feed=merge(feed,(;packets,beam_incident_J=sum((q.captured_J for q in packets);init=0.)))
        elseif beam!==nothing
            feed=merge(feed,(;beam_incident_J=beam.incident_shell_W[i]*rf_exposure(beam.schedule,a,b)))
        end
        ports=[merge(q,(;incident_shell_W=[q.incident_shell_W[i]])) for q in source.drives.rf_ports]
        heater=rf_step((;rf_ports=ports),a,b).heater
        face=outer ? state.exterior : nothing
        radial=outer ? 1/w : 0.
        wall=outer && state.reservoir_link ?
            shell_reservoir_exchange!(p[i],s.g,state.closure,volume,dt) : nothing
        cooling=wall===nothing ? radial : 0.
        local_support=merge(s,(;volume,area0=s.area0*fraction,pump_area_m2=get(s,:pump_area_m2,.002)*fraction,
            shell_cold_fuel=feed,auxiliary_heater=heater,radial_moments=face,
            particle_rate=s.particle_rate*radial,ion_cooling=s.ion_cooling*cooling,electron_cooling=s.electron_cooling*cooling))
        spectral=SpectralBurnSupport(local_support,NamedTuple[],NamedTuple[],recorded.sol_cells)
        local_ports=Dict{String,Vector{Float64}}()
        local_domains=active ? ntuple(_->Dict{String,Vector{Float64}}(),3) : nothing
        # Save the actual pre-deposition state used by core_step!. An
        # end-of-step electron inventory cannot resolve very small J²ηdt.
        current_input=if flight!==nothing && get(local_support.transport,:open_circuit,nothing)===nothing
            density=Edge.density_moment(p[i])
            (;dt_s=dt,current_density_A_m2=local_support.transport.Jbs_A_m2,
                electron_density_m3=density[4]*Edge.density_unit,
                electron_eV=1000*((2/3)*sum(s.g.energy.*p[i][:,4])/density[4]),
                ion_eV=1000*((2/3)*Edge.energy_moment(s.g,p[i][:,1:2])/(density[1]+density[2])))
        end
        result=Edge.core_step!(p[i],state.fast[i],spectral,x,state.edges[i],local_ports,dt;
            compare,domains=local_domains,interior)
        state.edges[i]=result.edge
        push!(rows,result)
        if active
            if wall!==nothing
                for (port,loss) in (("ion_radial_loss",wall.ion),("electron_radial_loss",wall.electron))
                    Edge.record!(local_ports,port,Edge.port(0,0,0,0,0,0,-loss))
                    Edge.record!(local_domains[1],port,[0.,0.,-loss])
                end
            end
            for (dest,src) in zip((book,domains...),(local_ports,local_domains...)), (name,v) in src
                Edge.record!(dest,name,w.*v)
            end
        end
        for loss in spectral.losses
            push!(recorded.losses,merge(loss,(;count=loss.count*w)))
        end
        birth=only(spectral.births)
        drag=hasproperty(birth,:alpha_energy_rate) ? (;birth.alpha_energy_rate) : (;)
        N=volume*Edge.density_unit
        neutron_count=-local_ports["escaping_neutrons"][5]*N
        isapprox(neutron_count,birth.count*N;rtol=1e-12,atol=0) || error("local D-T product imbalance")
        atomic=gas===nothing ? (;) : (;atomic_pairs=local_ports["edge_neutral_gas"][2]*N)
        hasproperty(feed,:neutral) && (atomic=(;neutral=feed.neutral))
        captured=beam===nothing ? (;) : (;beam_incident_J=feed.beam_incident_J,
            beam_D=local_ports["beam_particles_in"][1]*N,beam_escape_J=-local_ports["beam_shine_through"][7]*N*Edge.keV_J)
        if flight!==nothing
            captured=(;beam_D=local_ports["beam_particles_in"][1]*N,packets=feed.packets)
            outer && (captured=merge(captured,(;flight)))
        end
        dt_ports=active ? (;alpha_work_e_J=result.alpha_work.electron*N*Edge.keV_J,
            alpha_work_i_J=result.alpha_work.ion*N*Edge.keV_J,
            reactant_energy_J=-local_domains[1]["D_T_burn"][3]*N*Edge.keV_J,
            alpha_ash_J=-local_domains[2]["thermalization"][3]*N*Edge.keV_J) : (;)
        spectrum=hasproperty(result,:neutron_spectrum) ? (;result.neutron_spectrum) : (;)
        current=current_input===nothing ? (;) : (;resistive_return=merge(current_input,
            (;work_J=result.supplied_heat.return_work*N*Edge.keV_J)))
        push!(diagnostics,(;atomic...,captured...,dt_ports...,spectrum...,current...,birth.alpha_electron_drag,drag...,shell=i,volume_m3=volume,neutron_count,
            neutron_energy_J=-local_ports["escaping_neutrons"][7]*N*Edge.keV_J,
            alpha_count=birth.count*N,alpha_energy_J=birth.count*birth.energy_keV*N*Edge.keV_J,
            alpha_electron_J=result.metrics.alpha_e_MW*1e6dt,alpha_ion_J=result.metrics.alpha_i_MW*1e6dt,
            alpha_escape_J=-local_ports["fast_alpha_wall"][7]*N*Edge.keV_J,
            cold_pairs=feed.pairs_s*dt,cold_D_atoms=2*get(feed,:inlet_D_fraction,0.5)*feed.pairs_s*dt,
            cold_T_atoms=2(1-get(feed,:inlet_D_fraction,0.5))*feed.pairs_s*dt,rf_J=heater.total_power_W*dt,
            inventory=burn_window_inventory_moments(local_support,p[i],state.fast[i])))
    end
    if state.exterior!==nothing && state.exterior.directional_exchange!==nothing
        s.radial_moments.directional_exchange.remaining.=state.exterior.directional_exchange.remaining.*last(weights)
    end
    if active && flight!==nothing
        # The core injection kernel has already metered captured power.
        # Restore the incident meter and explicitly debit flight storage.
        unit=s.volume*Edge.density_unit*Edge.keV_J
        for (key,joules) in (("auxiliary_heating",flight.incident-flight.total),
                ("beam_shine_through",-flight.transmitted),("beam_flight_storage",flight.initial-flight.final))
            Edge.record!(book,key,Edge.port(0,0,0,0,0,0,joules/unit))
        end
    end
    births=sum(v.alpha_count for v in diagnostics)
    alpha_electron_drag=String(Edge.alpha_drag_model(s))
    all(z->z.alpha_electron_drag==alpha_electron_drag,diagnostics) || error("inconsistent shell drag laws")
    push!(recorded.births,(;alpha_electron_drag,count=births/(s.volume*Edge.density_unit),
        energy_keV=sum(v.alpha_energy_J for v in diagnostics)/(Edge.keV_J*births)))
    fill!(pop,0.);fill!(fast,0.)
    for i in eachindex(p)
        pop.+=weights[i].*p[i]
        fast.+=weights[i].*state.fast[i]
    end
    # Area-average the diagnostic SOL quantities. Preserve separate D and T
    # exhaust moments because the two isotope fractions may differ by shell.
    outlets=findall(i->state.edges[i]!==nothing,eachindex(p))
    boundary=last(rows)
    weighted(f)=sum(weights[i]*f(rows[i]) for i in eachindex(rows))
    flux(k)=sum(weights[i]*getproperty(state.edges[i],k) for i in outlets)
    isotopes(k)=sum(weights[i].*getproperty(rows[i].sol_isotopes,k) for i in outlets)
    sol_isotopes=(; (k=>isotopes(k) for k in keys(boundary.sol_isotopes) if k!=:first_ion_fraction)...)
    pumped=isotopes(:pumped)
    cold_escape=isotopes(:cold_escape)
    edge=merge(boundary.edge,(;target_incident=flux(:target_incident),recycled=flux(:recycled),
        pumped=flux(:pumped),cold_escape=flux(:cold_escape),
        number_error=flux(:number_error),power_in=flux(:power_in),power_out=flux(:power_out),
        target_heat=flux(:target_heat),iteration=maximum(state.edges[i].iteration for i in outlets)))
    additive=(:fusion_MW,:sputtered_s,:cx_sputtered_s,:auxiliary_MW,:core_heater_MW,
        :fuel_and_services_MW,:alpha_e_MW,:alpha_i_MW,:thermalized_He4_s,:neutron_MW,:line_and_brems_MW)
    combined=(; (k=>sum(get(row.metrics,k,0.) for row in rows) for k in additive)...)
    number=Edge.density_moment(pop)
    ash_fraction=number[3]/sum(number[1:3])
    impurity_fraction=sum(number[5:7])/sum(number[[1,2,3,5,6,7]])
    pollution=ash_fraction+sum(Edge.charge_numbers[k]*number[k] for k in 5:7)/number[4]
    target(k)=sum((state.open_parallel ? weights[i] : 1.)*getproperty(rows[i].metrics,k) for i in outlets)
    metrics=merge(boundary.metrics,combined,(;ash_fraction,impurity_fraction,pollution,
        q_target_MW_m2=target(:q_target_MW_m2),target_eV=target(:target_eV),ion_target_eV=target(:ion_target_eV),
        efficiency=combined.fusion_MW/combined.auxiliary_MW))
    radial=boundary.radial_outflow
    if radial!==nothing
        w=last(weights)
        radial=merge(radial,(;counts=w.*radial.counts,energies=w.*radial.energies,donor_volume_fraction=w,
            applied_shells=radial.applied_shells===nothing ? nothing : w.*radial.applied_shells))
    end
    supplied_heat=(;ion=weighted(r->r.supplied_heat.ion),electron=weighted(r->r.supplied_heat.electron),
        return_work=weighted(r->r.supplied_heat.return_work))
    parallel_species_work=boundary.parallel_species_work===nothing ? nothing : weighted(r->r.parallel_species_work)
    sol_channels=[sol_cell_channels(state.edges[i],rows[i].sol_isotopes,
        weights[i]*dt*s.volume*Edge.density_unit) for i in outlets]
    (;metrics,edge,sol_isotopes,sol_channels,radial_outflow=radial,pumped,cold_escape,supplied_heat,parallel_species_work,
        incident_by_species=isotopes(:target_incident),recycled_by_species=isotopes(:recycled),
        cx_target_by_species=isotopes(:target_cx),cx_other_by_species=isotopes(:other_cx),
        fast_error=maximum(r.fast_error for r in rows),sol_error=maximum(r.sol_error for r in rows),
        shell_observations=diagnostics,face_fluxes=faces)
end
