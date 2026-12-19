const Qalpha = FusionConceptStage01.DT_ALPHA_ENERGY_J/keV_J
const Qneutron = FusionConceptStage01.DT_NEUTRON_ENERGY_J/keV_J
# Mean bound-state work per stripped electron in the grouped W model (keV).
const W_ionization_keV = 0.9

function upstream_oracle(path)
    receipt = TOML.parsefile(path)
    verify_upstream(receipt)
end

function verify_upstream(receipt)
    p = receipt["payload"]
    p["schema"]==GK.GK_ORACLE_SCHEMA && p["full_physics_verified_net_gain"]===false &&
        Receipts.payload_sha256(p)==receipt["sha256"] || throw(ArgumentError("invalid upstream kinetic oracle"))
    length(p["rows"])>=2 || throw(ArgumentError("upstream Pareto set is incomplete"))
    receipt
end

"""Select a beta1 winding using independent current perturbations and hard-wall orbits."""
function burn_field()
    H,C=Hybrid,GK.Coils
    case=H.benchmark_e_case()
    a=H.initialise_windings(case,case.training_seed)
    a.passed || error("no manufacturable beta1 starting winding")
    c=case.configuration
    ids=[C.geom_indices(a.layout,i)[end-1] for i in 1:a.layout.coil_count]
    rng=MersenneTwister(914)
    launch=C.CylinderRegion(c.core_radius,c.core_half_length)
    markers=C.sample_particles(MersenneTwister(877),H.α,launch,40)
    best=nothing
    trials=NamedTuple[]
    for k in 1:20
        params=copy(a.parameters)
        if k>1
            factors=exp.(0.6randn(rng,length(ids)))
            params[ids].*=factors./maximum(factors)
        end
        wires=C.windings(a.layout,params)
        winding=C.prepare_field(wires)
        field(x)=C.magnetic_field(winding,x)
        peak=maximum(norm(field((0.0,0.0,z))) for z in range(-c.half_length,c.half_length;length=33))
        dt=0.28H.α.mass_kg/(H.α.charge_C*peak)
        n=ceil(Int,8c.duration/dt)
        o=C.boris_ensemble(field,H.α,markers,c.region;dt=8c.duration/n,steps=n,wall_tolerance_m=1e-8)
        feasible=false
        if o.unresolved==0 && o.retained>0 && (best===nothing || o.retained>best.retained)
            check=H.coil_screen(case,a.layout,params,a.certificate)
            feasible=check.passed
            if feasible
                best=(;case,layout=a.layout,parameters=params,winding,wires,field_T=peak,
                    retained=o.retained,trial=k,launch,manufacturing_margins=check.constraints.margins,
                    magnet_margin=check.hardware.result["worst_normalized_engineering_margin"])
            end
        end
        push!(trials,(;retained=o.retained,unresolved=o.unresolved,sampled_axis_peak_T=peak,qualified=feasible))
    end
    best===nothing && error("no admissible orbit support on the beta1 coil trials")
    (;best...,trials)
end

function mirror_tube(b,n)
    c=b.case.configuration
    GK.trace_flux_tube(b.winding,(0.42c.core_radius,0.0,0.0),(1.0,0.0,0.0);
        half_length_m=0.97c.half_length,points=n)
end

function mirror_orbit_support(b;fine)
    C=GK.Coils
    c=b.case.configuration
    energies=[80.,600.,3500.]
    rows=map(eachindex(energies)) do i
        sp=C.ParticleSpecies(Hybrid.α.mass_kg,Hybrid.α.charge_C,1000energies[i])
        particles=C.sample_particles(MersenneTwister((fine ? 4731 : 2937)+i),sp,b.launch,fine ? 128 : 64)
        # Same flight distance for the velocity groups and a doubled independent observation.
        duration=(fine ? 16 : 8)*c.duration*sqrt(3500/energies[i])
        steps=ceil(Int,duration*sp.charge_C*b.field_T/sp.mass_kg/(fine ? 0.27 : 0.35))
        field(x)=C.magnetic_field(b.winding,x)
        outcomes=Vector{NamedTuple}(undef,length(particles))
        Threads.@threads for j in eachindex(particles)
            r=C.boris_orbit(field,sp,particles[j],c.region;dt=duration/steps,steps,wall_tolerance_m=1e-8)
            outcomes[j]=(;r.lost,r.unresolved,time=duration*r.completed_steps/steps,r.max_energy_drift)
        end
        any(r->r.unresolved,outcomes) && error("unresolved high-field marker intersection")
        losses=filter(r->r.lost,outcomes)
        loss=length(losses)/length(outcomes)
        (;energy_keV=energies[i],n=length(outcomes),lost=length(losses),retention=1-loss,
            mean_loss_time_s=isempty(losses) ? 0.0 : sum(r.time for r in losses)/length(losses),
            duration_s=duration,wilson95=C.boris_wilson(length(losses),length(outcomes)),
            max_energy_drift=maximum(r->r.max_energy_drift,outcomes))
    end
    (;energies,loss=[r.lost/r.n for r in rows],rows)
end

function mirror_transport(b,row;fine)
    c=b.case.configuration
    t=mirror_tube(b,fine ? 193 : 97)
    B=t.strength_T[(length(t.arc_m)+1)÷2]
    input=row["refined"]
    T,n=input["temperature_J"],input["density_m3"]
    v=sqrt(T/3.3436e-27)
    ρ=3.3436e-27*v/(e_C*B)
    scales=GK.GKScales(B,ρ,T,v,n)
    species=GK.benchmark_g_species(scales)
    physical=[GK.NeoclassicalSpecies(p.mass*3.3436e-27,Int(p.charge),p.density*n,p.temperature*T,
        p.density_gradient/ρ,p.temperature_gradient/ρ,p.collision_frequency*v/ρ) for p in species]
    mono=GK.monoenergetic_transport(t;pitch_cells=fine ? 100 : 60,reference_radius_m=c.radius)
    neo=GK.ambipolar_transport(physical,mono.coefficient)
    bs=open_bootstrap(GK.sample_tube(t,2),physical,neo.electric_field_V_m;
        pitch_cells=fine ? 16 : 10,energy_cells=fine ? 16 : 10)
    tube=GK.sample_tube(t,12)
    kin=GK.benchmark_g_kinetics(tube,scales;fine)
    transit=c.half_length/ρ
    run=GK.evolve_gyrokinetic(kin,scales,GK.PerpendicularModes(fine ? 2 : 1,0.55,0.65);
        duration=40transit,maximum_step=(fine ? 0.003 : 0.006)*transit,
        amplitude=1/transit,maximum_delta_f=0.3,extend_until_stationary=true)
    damped=last(run.free_energy_J)<1e-12first(run.free_energy_J)
    (run.quasi_stationary || damped) && run.balance.relative_defect<1e-6 &&
        run.numerical_floor_injection_J==0 && neo.ambipolar_residual<1e-8 && bs.linear_residual<1e-8 ||
        error("mirror flux-tube response did not close")
    gamma=run.particle_m2_s[:,2]
    heat=run.heat_W_m2[:,2]
    χ=[(heat[i]-1.5physical[i].temperature_J*gamma[i])/
        (-n*physical[i].temperature_J*physical[i].temperature_gradient_m_inv)+neo.heat_diffusivity_m2_s[i] for i in 1:2]
    vr=(gamma[1]+neo.particle_flux_m2_s[1])/n
    loss_cone=1-sqrt(1-minimum(t.strength_T)/min(t.strength_T[1],t.strength_T[end]))
    (;chi_i_m2_s=χ[1],chi_e_m2_s=χ[2],radial_particle_speed_m_s=vr,
        Er_V_m=neo.electric_field_V_m,Jbs_A_m2=bs.current_A_m2,bs_residual=bs.linear_residual,
        ambipolar_residual=neo.ambipolar_residual,neo_chi_m2_s=neo.heat_diffusivity_m2_s,
        turbulent_heat_W_m2=heat,turbulent_particles_m2_s=gamma,
        field_T=B,peak_T=maximum(t.strength_T),loss_cone,ripple_3_2=mono.ripple_3_2,
        free_energy_J=run.free_energy_J,independent_balance=run.balance.relative_defect,
        damped,stationary=run.quasi_stationary,observed_transits=run.normalized_duration/transit)
end

function support_record(b,receipt;fine)
    upstream=argmin(r->r["refined"]["ion_heat_W_m2"],receipt["payload"]["rows"])
    transport=mirror_transport(b,upstream;fine)
    orbit=mirror_orbit_support(b;fine)
    (;transport,orbit,upstream_sha=receipt["sha256"],fine,field_trial=b.trial,
        winding_parameters=b.parameters,manufacturing_margins=b.manufacturing_margins,
        magnet_margin=b.magnet_margin,axis_peak_T=b.field_T)
end

function burn_support(record)
    fine=record.fine
    c=Hybrid.benchmark_e_case().configuration
    a,L=c.core_radius,c.core_half_length
    volume,area=2π*a^2*L,4π*a*L
    t=record.transport
    (;g=burn_grid(fine ? 48 : 32),sol_cells=fine ? 16 : 8,dt=fine ? 0.02 : 0.035,
        fast_energy=exp.(range(log(4.),log(4100.);length=fine ? 32 : 20)),
        orbit=record.orbit,volume,area,area0=2π*a^2*t.field_T/t.peak_T,
        particle_rate=area*t.radial_particle_speed_m_s/volume,half_length=L,
        ion_cooling=2area*t.chi_i_m2_s*8/(3volume*4.8),electron_cooling=2area*t.chi_e_m2_s*3.5/(3volume*4.8),
        transport=t,upstream_sha=record.upstream_sha,fine)
end

function linear_sample(x,y,q)
    i = clamp(searchsortedlast(x,real(q)),1,length(x)-1)
    t = (q-x[i])/(x[i+1]-x[i])
    (1-t)*y[i]+t*y[i+1]
end

function deposit_at!(dest,energy,number,E)
    first(energy)<=real(E)<=last(energy) || throw(DomainError(E,"particle outside energy grid"))
    i = clamp(searchsortedlast(energy,real(E)),1,length(energy)-1)
    f = (E-energy[i])/(energy[i+1]-energy[i])
    dest[i] += (1-f)*number
    dest[i+1] += f*number
end

# Positive, energy-conservative remap of the velocity drag characteristic.
function cool!(p,g,rate_dt)
    old = copy(p)
    fill!(p,zero(eltype(p)))
    factor = exp(-rate_dt)
    for k in eachindex(p)
        deposit_at!(p,g.energy,old[k],factor*g.energy[k])
    end
    sum(g.energy.*old)*(-expm1(-rate_dt))
end

"""Apply a thermal energy port without specifying an arbitrary fast component.

Add the difference of the two discrete Maxwellians with the measured
density and the old and requested energy moments. This preserves the
pre-existing kinetic residual bin by bin. It models bulk heating only.
A depleted spectrum that cannot supply the decrement is outside its domain.
"""
function deposit_thermal_work!(p,g,s,heat)
    iszero(heat) && return p
    n=sum(p)
    before=dot(g.energy,p)
    isfinite(heat) && real(heat)>0 && isfinite(n) && real(n)>0 && real(before)>0 ||
        throw(DomainError((;heat,n,before),"positive thermal inventory required"))
    target=before+heat
    limit=dot(g.energy,view(g.volumes,:,s))/sum(view(g.volumes,:,s))
    real(target/n)<limit || throw(DomainError(target/n,"thermal work exceeds the resolved energy grid"))
    residual=maxwell_population(g,s,n,equivalent_temperature(g,before/n))
    final=maxwell_population(g,s,n,equivalent_temperature(g,target/n))
    updated=p.+(final.-residual)
    minimum(real,updated)>=0 ||
        throw(DomainError(minimum(real,updated),"thermal work would exhaust a populated speed shell"))
    isapprox(sum(updated),n;rtol=1e-12,atol=0) && isapprox(dot(g.energy,updated),target;rtol=1e-12,atol=0) ||
        throw(ArgumentError("thermal work did not conserve the particle or energy moment"))
    copyto!(p,updated)
end

function absorb_heat!(p,g,s,heat)
    iszero(heat) && return p
    isfinite(heat) && real(heat)>=0 || throw(DomainError(heat,"invalid deposited thermal energy"))
    density=sum(p)
    target=maxwell_population(g,s,density,60.)
    capacity=sum(g.energy.*(target.-p))
    initial=p
    remaining=heat
    if real(heat)>real(capacity) || real(capacity)<=0
        # Continue the same number-conserving thermal remap above its reference
        # temperature. Constant occupancy per phase volume is the positive-
        # temperature Maxwellian limit on this particular finite grid.
        if real(capacity)>0
            initial=target
            remaining=heat-capacity
        end
        target=maxwell_population(g,s,density,Inf)
        capacity=sum(g.energy.*(target.-initial))
    end
    fraction=remaining/capacity
    isfinite(fraction) && 0<=real(fraction)<=1 ||
        throw(DomainError((;heat,remaining,capacity),"deposited energy exceeds the resolved thermal support"))
    @. p=initial+fraction*(target-initial)
end

function alpha_drag_model(s)
    mode=Hybrid.electron_drag_model(get(s,:alpha_electron_drag,Hybrid.STIX_LOW_SPEED))
    # The original Edge ion and pitch coefficients assume equimolar D–T.
    mode==Hybrid.MAXWELLIAN_SPEED && s.g.fuel!=Hybrid.MHD.DT_FUEL &&
        throw(ArgumentError("finite-speed coupled alpha model requires equimolar D-T"))
    mode
end

stix_rates(ne,Te,Ti,speed,mode=Hybrid.STIX_LOW_SPEED)=
    Hybrid.collision_rates(Hybrid.α,ne,Te,Ti,speed,16.,Hybrid.MHD.DT_FUEL,mode)

function alpha_transfer!(after,s,dt,j,amount,ne,Te,Ti,cutoff,first_fast,mode)
    E=s.fast_energy
    speed = sqrt(2E[j]*keV_J/masses[3])
    a,b,_ = stix_rates(ne,Te,Ti,speed,mode)
    mid = speed*exp(-0.5dt*(a+b))
    a,b,c = stix_rates(ne,Te,Ti,mid,mode)
    loss_cone = linear_sample(s.orbit.energies,s.orbit.loss,clamp(E[j],first(s.orbit.energies),last(s.orbit.energies)))
    loss = amount*(-expm1(-dt*c*loss_cone))
    count = amount-loss
    exponent=-2dt*(a+b)
    drop=E[j]*(-expm1(exponent))
    energy = E[j]*exp(exponent)
    lost = count*drop
    heat_e = lost*a/(a+b)
    heat_i = lost*b/(a+b)
    # On a picosecond clock the diagonal may round to one. Resolve the
    # outgoing probability from the characteristic drop, not 1 - Q[j,j].
    if real(drop)>=real(E[j]-cutoff)
        captured,entry=count,energy
    elseif j==first_fast
        captured=count*drop/(E[j]-cutoff)
        entry=cutoff
        after[j]+=count-captured
    elseif real(drop)<=E[j]-E[j-1]
        down=count*drop/(E[j]-E[j-1])
        after[j-1]+=down
        after[j]+=count-down
        captured,entry=zero(count),energy
    elseif real(energy)<E[first_fast]
        captured=count*(E[first_fast]-energy)/(E[first_fast]-cutoff)
        entry=cutoff
        after[first_fast]+=count-captured
    else
        deposit_at!(after,E,count,energy)
        captured,entry=zero(count),energy
    end
    (;loss,heat_e,heat_i,captured,entry)
end

# Solve for inventory immediately before drag (after prompt losses and births).
# With drag only to lower energies, the total outgoing probability is
# better conditioned than 1 - Q[j,j] on a short kinetic clock.
function alpha_stationary_inventory(Q,sinks,birth)
    n=length(birth)
    size(Q)==(n,n) && length(sinks)==n && all(isfinite,Q) && minimum(Q)>=0 &&
        all(v->isfinite(v)&&v>=0,sinks) && all(v->isfinite(v)&&v>=0,birth) ||
        throw(ArgumentError("invalid slowing kernel"))
    before=copy(birth)
    for j in n:-1:1
        iszero(sum(@view Q[j+1:end,j])) || error("upward alpha transition in drag operator")
        out=sinks[j]+sum(@view Q[1:j-1,j])
        abs(out+Q[j,j]-1)<=64eps() || error("alpha kernel loses particles")
        iszero(before[j]) && continue
        out>0 || throw(DomainError(j,"populated fast alpha bin has no steady sink"))
        before[j]/=out
        for i in 1:j-1
            before[i]+=Q[i,j]*before[j]
        end
    end
    after=Q*before
    all(isfinite,after) && isapprox(sum(before.*sinks),sum(birth);rtol=1e-11,atol=0) ||
        error("fast alpha source and loss rates do not balance")
    (;before,after)
end

function prompt_alpha_partition(s,ne,Te,Ti,mode,birth_E,number)
    speed=sqrt(2birth_E*keV_J/masses[3])
    a,b,_=stix_rates(ne,Te,Ti,speed,mode)
    energy=number*birth_E
    heat=energy*(-expm1(-2last(s.orbit.rows).mean_loss_time_s*(a+b)))
    (;wall=energy-heat,electron=heat*a/(a+b),ion=heat*b/(a+b))
end

"""Stationary response conditional on a fixed bath, source and orbit kernel.

Rates are per density unit per second, with energies in keV. This balance
is a shooting reference, not an evolved initial population or elapsed time.
"""
function equilibrium_alphas(s,pop,dt)
    isfinite(dt) && dt>0 || throw(ArgumentError("positive alpha step required"))
    g,E=s.g,s.fast_energy
    mode=alpha_drag_model(s)
    r=reaction_moments(g,pop)
    events=dt*r.events
    events>0 || throw(DomainError(events,"positive D-T birth rate required"))
    birth=zeros(length(E))
    prompt=events*last(s.orbit.loss)
    deposit_at!(birth,E,events-prompt,Qalpha+r.alpha_recoil/r.events)
    thermal=copy(pop)
    thermal[:,1].-=dt.*r.loss_d
    thermal[:,2].-=dt.*r.loss_t
    minimum(thermal)>=0 || throw(DomainError(dt,"fuel exhausted during equilibrium projection"))
    n=density_moment(thermal)
    ti=2energy_moment(g,thermal[:,1:2])/(3*(n[1]+n[2]))
    te=2sum(g.energy.*thermal[:,4])/(3n[4])
    Te,Ti=(keV_J/SI.SI_BOLTZMANN_J_K).*(te,ti)
    cutoff=max(1.5ti,first(E))
    first_fast=searchsortedfirst(E,cutoff)
    Q=zeros(length(E),length(E))
    orbit=zero(birth); ash=zero(birth)
    electron=zero(birth); ion=zero(birth); ash_energy=zero(birth)
    for j in eachindex(E)
        row=alpha_transfer!(view(Q,:,j),s,dt,j,1.,n[4]*density_unit,Te,Ti,cutoff,first_fast,mode)
        orbit[j]=row.loss
        ash[j]=row.captured
        electron[j]=row.heat_e; ion[j]=row.heat_i
        ash_energy[j]=row.captured*row.entry
    end
    eq=alpha_stationary_inventory(Q,orbit.+ash,birth)
    birth_E=Qalpha+r.alpha_recoil/r.events
    direct=prompt_alpha_partition(s,n[4]*density_unit,Te,Ti,mode,birth_E,prompt)
    channels=(;wall=(direct.wall+dot(orbit.*E,eq.before))/dt,
        electron=(direct.electron+dot(electron,eq.before))/dt,
        ion=(direct.ion+dot(ion,eq.before))/dt,ash=dot(ash_energy,eq.before)/dt)
    power=r.events*birth_E
    defect=abs(power-sum(values(channels)))/power
    all(x->isfinite(x)&&x>=0,channels) && defect<1e-11 ||
        throw(DomainError(defect,"stationary alpha energy ports do not balance"))
    (;fast=eq.after,birth=events/dt,wall=(prompt+sum(orbit.*eq.before))/dt,
        thermalized=sum(ash.*eq.before)/dt,energy=(;birth=power,channels...,relative_defect=defect))
end

function slow_alphas!(fast,pop,s,dt,events,recoil)
    g,E = s.g,s.fast_energy
    mode=alpha_drag_model(s)
    retained = one(events)-last(s.orbit.loss)
    birth_E = Qalpha+recoil/events
    lost_n = (1-retained)*events
    deposit_at!(fast,E,retained*events,birth_E)
    n = density_moment(pop)
    thermal_i = (energy_moment(g,pop[:,1:2])/(n[1]+n[2]))*2/3
    thermal_e = (sum(g.energy.*pop[:,4])/n[4])*2/3
    Te,Ti = (keV_J/SI.SI_BOLTZMANN_J_K).*(thermal_e,thermal_i)
    ne = n[4]*density_unit
    after = zero(fast)
    direct=prompt_alpha_partition(s,ne,Te,Ti,mode,birth_E,lost_n)
    lost_E=direct.wall
    heat_e=direct.electron
    heat_i=direct.ion
    ash = ash_energy = zero(events)
    cutoff=1.5real(thermal_i)>first(E) ? 1.5thermal_i : oftype(thermal_i,first(E))
    first_fast=searchsortedfirst(E,real(cutoff))
    for j in eachindex(E)
        real(fast[j])==0 && iszero(fast[j]) && continue
        row=alpha_transfer!(after,s,dt,j,fast[j],ne,Te,Ti,cutoff,first_fast,mode)
        lost_n+=row.loss
        lost_E+=row.loss*E[j]
        heat_e+=row.heat_e
        heat_i+=row.heat_i
        captured,entry=row.captured,row.entry
        iszero(captured) && continue
        deposit_at!(view(pop,:,3),g.energy,captured,entry)
        ash+=captured
        ash_energy+=captured*entry
    end
    copyto!(fast,after)
    absorb_heat!(view(pop,:,4),g,4,heat_e)
    for k in 1:2
        absorb_heat!(view(pop,:,k),g,k,heat_i*n[k]/(n[1]+n[2]))
    end
    (;lost_n,lost_E,heat_e,heat_i,ash,ash_energy,birth_E)
end

function impurity_fractions(Te)
    # Reduced coronal charge groups, with explicit transported ions and electrons.
    weights = [exp(-((Te-T)/7)^2) for T in (2.,9.,18.)]
    weights./sum(weights)
end

prescribed_core_radiation(grid,T_eV,electrons)=(zero(T_eV),zero(T_eV))

function radiation_rates(pop,g,sol_grid=nothing)
    n = density_moment(pop)
    T = 1000*(2/3)*sum(g.energy.*pop[:,4])/n[4]
    z2 = sum(n[k]*charge_numbers[k]^2 for k in (1,2,3,5,6,7))
    seed_line,seed_z2=prescribed_core_radiation(sol_grid,T,n[4])
    brems = 1.69e-38*density_unit*n[4]*(z2+seed_z2)*sqrt(T)/keV_J
    line = zero(T)
    for (s,E,upsilon) in ((5,900.,4.),(6,1700.,3.),(7,2600.,2.))
        excitation = 8.629e-12*upsilon*exp(-E/T)/sqrt(T*e_C/SI.SI_BOLTZMANN_J_K)
        line += density_unit*n[4]*n[s]*excitation*E/1000
    end
    (;brems,line,seed_line)
end

function core_inventory(g,pop,fast,E)
    n = density_moment(pop)
    helium = n[3]+sum(fast)
    impurity = sum(n[5:7])
    ionization=W_ionization_keV*sum(charge_numbers[k]*n[k] for k in 5:7)
    (;D=n[1],T=n[2],He=helium,W=impurity,
        baryons=2n[1]+3n[2]+4helium+184impurity,
        charge=sum(n.*collect(charge_numbers))+2sum(fast),
        energy=energy_moment(g,pop)+sum(E.*fast)+ionization,ionization_energy=ionization)
end

function record!(book,key,value)
    book===nothing && return
    book[key]=get(book,key,zero(value)).+value
end

# Columns: D, T, He, W, nucleon number, electric charge, kinetic energy.
port(d,t,h,w,b,z,e) = [d,t,h,w,b,z,e]

burn_neutral_puff(x,feed)=feed!==nothing && feed.status=="computed" &&
    (feed.drives.closed_valve || hasproperty(feed.drives,:atomic_gas)) ? zero(x[2]) : 1+20000x[2]^2

# Unilateral contact on a passive receiver. Preserve the signed energy
# of the measured spectrum: any counterflow remains on the SOL side.
function passive_wall_partition(total,conductive)
    isfinite(total) && isfinite(conductive) || throw(DomainError((total,conductive),"nonfinite wall flux"))
    absorbed=real(conductive)>0 ? conductive : zero(conductive)
    (;absorbed,downstream=total-absorbed)
end

const CORE_SHELL_CAPACITY_REASON="outward radial spectrum exhausts a discrete core donor shell"
const SOL_SHELL_CAPACITY_REASON="inward radial spectrum exhausts the finite upstream SOL donor shell"

# Split only a barycentric quadrature overdraw at E[i] between the two
# adjacent nodes with that mean. Reserve all original debits first. Neither
# concurrent incoming flux nor a second use of a neighbour finances a debit.
function adjacent_donor_projection(energy,requested,stock;splits=nothing)
    length(energy)==length(requested)==length(stock) && all(isfinite,energy) &&
        all(>(0),diff(energy)) && all(x->isfinite(x)&&x>=0,requested) &&
        all(x->isfinite(x)&&x>=0,stock) || throw(ArgumentError("invalid nodal donor"))
    applied=min.(requested,stock)
    for i in eachindex(requested)
        excess=requested[i]-applied[i]
        excess>0 || continue
        # Adjacent *available* nodes: reserve every other measured debit
        # before sweeping across a run of depleted cells. Each split either
        # saturates a donor or completes the deficit, so the sweep is finite.
        l=i-1; h=i+1
        while excess>0
            while l>=1 && applied[l]>=stock[l]; l-=1; end
            while h<=length(stock) && applied[h]>=stock[h]; h+=1; end
            1<=l<i<h<=length(stock) || throw(DomainError(i,CORE_SHELL_CAPACITY_REASON))
            a=(energy[h]-energy[i])/(energy[h]-energy[l]); b=1-a
            min(a,b)>0 || throw(DomainError(i,CORE_SHELL_CAPACITY_REASON))
            left=(stock[l]-applied[l])/a;right=(stock[h]-applied[h])/b
            amount=min(excess,left,right)
            amount>0 || throw(DomainError(i,CORE_SHELL_CAPACITY_REASON))
            applied[l]=amount==left ? stock[l] : applied[l]+amount*a
            applied[h]=amount==right ? stock[h] : applied[h]+amount*b
            if splits!==nothing
                push!(splits,(;node=i,lower=l,upper=h,cold=amount*a,hot=amount*b))
            end
            excess-=amount
        end
    end
    all(applied.<=stock) && isapprox(sum(applied),sum(requested);rtol=1e-12) &&
        isapprox(dot(energy,applied),dot(energy,requested);rtol=1e-12) ||
        throw(DomainError(sum(requested),CORE_SHELL_CAPACITY_REASON))
    applied
end

function closed_radial_outflow!(pop,g,face,dt)
    exchange=get(face,:directional_exchange,nothing)
    projections=NamedTuple[]
    withdrawals=map(eachindex(face.columns)) do j
        k=face.columns[j]
        donor=view(pop,:,k)
        count=dt*face.particles_per_s[j]
        energy=dt*face.energy_keV_per_s[j]
        try
            count<sum(donor) || throw(DomainError(count,"radial step exhausts a reacting or electron population"))
            if face.nodal_rates===nothing
                outward_shell_withdrawal(g.energy,donor,count,energy)
            elseif exchange!==nothing
                outgoing=dt.*view(exchange.outward,:,j)
                incoming=dt.*view(exchange.inward,:,j)
                if !all(outgoing.<=donor)
                    get(exchange,:adjacent_projection,false) || throw(DomainError(count,CORE_SHELL_CAPACITY_REASON))
                    requested=outgoing
                    splits=NamedTuple[]
                    outgoing=try
                        adjacent_donor_projection(g.energy,requested,donor;splits)
                    catch err
                        err isa DomainError && err.msg==CORE_SHELL_CAPACITY_REASON || rethrow()
                        i=err.val isa Int ? err.val : findfirst(requested.>donor)
                        throw(DomainError((;column=j,node=i,energy_keV=g.energy[i],step_s=dt,
                            requested_m3=requested[i]*density_unit,available_m3=donor[i]*density_unit,
                            gross_m3=sum(requested)*density_unit,inventory_m3=sum(donor)*density_unit),
                            CORE_SHELL_CAPACITY_REASON))
                    end
                    push!(projections,(;column=j,stock=copy(donor),requested,applied=outgoing,splits))
                end
                remaining=view(exchange.remaining,:,j)
                all(incoming.<=remaining) || throw(DomainError(count,SOL_SHELL_CAPACITY_REASON))
                debit=outgoing.-incoming
                abs(sum(debit)-count)<=1e-10*sum(outgoing.+incoming) &&
                    abs(dot(g.energy,debit)-energy)<=1e-10*dot(g.energy,outgoing.+incoming) ||
                    throw(DomainError(count,"directional shell exchange differs from the requested net moments"))
                debit
            else
                debit=dt.*view(face.nodal_rates,:,j)
                all((0 .<= debit).&(debit .<= donor)) ||
                    throw(DomainError(count,"measured outward shell flux exceeds a discrete donor shell"))
                isapprox(sum(debit),count;rtol=1e-10,atol=0) && isapprox(dot(g.energy,debit),energy;rtol=1e-10,atol=0) ||
                    throw(DomainError(count,"measured shell debits differ from the requested radial moments"))
                debit
            end
        catch err
            err isa DomainError || rethrow()
            if face.on_flux_rejection!==nothing
                face.on_flux_rejection((;face.face...,discrete_burn_inventory_available=true,
                    rejection_reason=err.msg,species_id=string(species_ids[k]),actual_burn_step_s=dt,
                    requested_density_m3=count*density_unit,requested_energy_J_m3=energy*density_unit*keV_J,
                    shell_energy_keV=g.energy,shell_density_m3=donor.*density_unit,
                    remaining_edge_shell_density_per_core_volume_m3=exchange===nothing ? Float64[] : exchange.remaining[:,j].*density_unit))
            end
            rethrow()
        end
    end
    counts=sum.(withdrawals)
    energies=[dot(g.energy,w) for w in withdrawals]
    # For a given mean, adjacent occupied nodes bound variance below and the
    # outer occupied nodes bound it above. Finite shell capacities can narrow
    # this interval. These bounds describe the outgoing spectrum at this step.
    variance_bounds=map(eachindex(withdrawals)) do j
        if exchange!==nothing
            outward=view(exchange.outward,:,j)
            sum(outward)>0 || return (0.,0.)
            if hasproperty(exchange,:outward_variance_keV2)
                variance=exchange.outward_variance_keV2[j]
                return (variance,variance)
            end
            mean_out=dot(g.energy,outward)/sum(outward)
            variance=dot((g.energy.-mean_out).^2,outward)/sum(outward)
            return (variance,variance)
        end
        iszero(counts[j]) && return (0.,0.)
        donor=view(pop,:,face.columns[j])
        occupied=g.energy[donor.>0]
        mean_keV=energies[j]/counts[j]
        below=occupied[clamp(searchsortedlast(occupied,mean_keV),1,length(occupied))]
        above=occupied[clamp(searchsortedfirst(occupied,mean_keV),1,length(occupied))]
        (max(0.,(mean_keV-below)*(above-mean_keV)),
            max(0.,(mean_keV-first(occupied))*(last(occupied)-mean_keV)))
    end
    # Commit only after every core and edge donor passed its capacity test.
    exchange===nothing || (exchange.remaining .-= dt.*exchange.inward)
    for (k,w) in zip(face.columns,withdrawals)
        pop[:,k].-=w
    end
    (;counts,energies,variance_bounds,projections,applied_shells=face.nodal_rates===nothing ? nothing : withdrawals)
end

function mirror_escape_rate(ni,ti,te,s,dt;radial_rate=s.particle_rate)
    mass=s.g.fuel.effective_mass_kg
    vel=sqrt((ti+te)*keV_J/mass)
    pref=density_unit*e_C^4/(12π^1.5*SI.SI_VACUUM_PERMITTIVITY_F_M^2*
        sqrt(mass)*(ti*keV_J)^1.5)
    function rate_and_derivative(n)
        lnΛ=23-log(sqrt(2n*density_unit/1e6)/(1000ti)^1.5)
        ν=pref*n*lnΛ
        transit=1+ν*s.half_length/vel
        rate=s.transport.loss_cone*ν/transit+radial_rate
        derivative=s.transport.loss_cone*pref*(lnΛ-0.5)/transit^2
        rate,derivative
    end
    remaining=ni
    for _ in 1:30
        rate,derivative=rate_and_derivative(remaining)
        delta=(remaining*(1+dt*rate)-ni)/(1+dt*(rate+remaining*derivative))
        remaining-=delta
        abs(delta)<2e-14*real(ni) && break
    end
    escape_rate=first(rate_and_derivative(remaining))
    real(escape_rate)>0 || error("net mirror outflow reversed")
    escape_rate
end

function inject_shell_cold_fuel!(pop,s,source,dt)
    g=s.g
    pairs=dt*source.pairs_s/(s.volume*density_unit)
    enthalpy=source.ion_enthalpy_J_per_pair/keV_J
    cost=pairs*source.electron_ionization_J_per_pair/keV_J
    all(x->isfinite(x)&&x>=0,(pairs,enthalpy,cost)) || throw(ArgumentError("invalid cold-fuel particle or energy input"))
    p=view(pop,:,4)
    available=dot(g.energy,p)
    iszero(first(g.energy)) || throw(ArgumentError("cold electron injection needs a zero-energy cell"))
    0<=real(cost)<real(available) || throw(DomainError(cost,"cold fuel ionization exhausts the electron energy"))
    # The shell declares particle and enthalpy moments, without an inlet
    # spectrum. Deposit each isotope at the mean using two adjacent cells.
    f=get(source,:inlet_D_fraction,0.5)
    f isa Real && !(f isa Bool) && 0<f<1 || throw(ArgumentError("invalid inlet D atom fraction"))
    deuterium,tritium=2f*pairs,2(1-f)*pairs
    for (k,amount) in enumerate((deuterium,tritium))
        deposit_at!(view(pop,:,k),g.energy,amount,enthalpy/2)
    end
    p[1]+=2pairs
    if cost>0
        cool!(p,g,-log1p(-cost/available))
    end
    (;pairs,deuterium,tritium,enthalpy=pairs*enthalpy,ionization=cost)
end

# A captured atomic D contributes one ion at its declared kinetic energy
# and one cold electron. Debit the same ionization potential as the shell.
function inject_atomic_deuterium!(pop,s,feed)
    beam=feed.drives.atomic_beam
    energy=beam.energy_J/keV_J
    incident=feed.beam_incident_J/(s.volume*density_unit*keV_J)
    resolved=hasproperty(feed,:packets)
    bypass=resolved ? 0. : incident*beam.bypass
    captured=resolved ? incident : incident*(1-beam.bypass)
    number=resolved ? sum((q.captured_J/q.energy_J for q in feed.packets);init=0.)/(s.volume*density_unit) : captured/energy
    cost=number*feed.electron_ionization_J_per_pair/(2keV_J)
    e=view(pop,:,4)
    available=dot(e,s.g.energy)
    iszero(first(s.g.energy)) && 0<energy<=last(s.g.energy) && 0<=bypass<=incident &&
        isfinite(incident) && 0<=cost<available || throw(DomainError(energy,"beam exceeds spectral or electron inventory support"))
    if resolved
        for q in feed.packets
            E=q.energy_J/keV_J
            0<E<=last(s.g.energy) || throw(DomainError(E,"ray energy outside kinetic grid"))
            deposit_at!(view(pop,:,1),s.g.energy,q.captured_J/(q.energy_J*s.volume*density_unit),E)
        end
    else
        deposit_at!(view(pop,:,1),s.g.energy,number,energy)
    end
    e[1]+=number
    cost>0 && cool!(e,s.g,-log1p(-cost/available))
    (;incident,bypass,captured,number,cost)
end

function apply_parallel_circuit_work!(pop,g,circuit,dt)
    requested=circuit.species_work_W_m3.*(dt/(density_unit*keV_J))
    applied=map(circuit.columns,requested) do k,work
        p=view(pop,:,k)
        before=copy(p)
        available=dot(g.energy,before)
        if work<0
            -work<real(available) || throw(DomainError(work,"parallel field work exhausts a species donor"))
            cool!(p,g,-log1p(work/available))
        elseif work>0
            absorb_heat!(p,g,k,work)
        end
        actual=dot(g.energy,p.-before)
        abs(actual-work)<=128eps()*max(abs(available),abs(work)) ||
            error("parallel field work differs from the species energy change")
        actual
    end
    applied
end

function core_step!(pop,fast,s,x,edge0,book,dt;compare=false,domains=nothing,interior=false)
    g=s.g
    unit=zero(eltype(pop))
    n=density_moment(pop)
    Ti=(2/3)*energy_moment(g,pop[:,1:2])/(n[1]+n[2])
    Te=(2/3)*sum(g.energy.*pop[:,4])/n[4]
    d_fraction=g.fuel.deuterium_fraction
    fuel_mass=3-d_fraction
    shell_feed=hasproperty(s,:shell_cold_fuel) ? s.shell_cold_fuel : nothing
    bound_feed=shell_feed!==nothing && shell_feed.status=="computed"
    ionization_cost=unit
    if bound_feed
        injected=inject_shell_cold_fuel!(pop,s,shell_feed,dt)
        d_in,t_in=injected.deuterium,injected.tritium
        fuel=2injected.pairs
        feed_baryons=2d_in+3t_in
        feed_energy=injected.enthalpy
        ionization_cost=injected.ionization
        record!(book,"cold_fuel_ionization",port(0,0,0,0,0,0,-ionization_cost))
    else
        fuel=dt*(18+55x[1])*exp(-n[4])
        d_in=fuel*d_fraction; t_in=fuel*(1-d_fraction)
        feed_baryons=fuel_mass*fuel
        feed_energy=unit
        for (k,count,T) in ((1,d_in,8.0),(2,t_in,8.0),(4,fuel,0.2))
            source=maxwell_population(g,k,count,T)
            pop[:,k].+=source
            feed_energy+=sum(g.energy.*source)
        end
    end
    record!(book,"quasineutral_fuel",port(d_in,t_in,0,0,feed_baryons,0,feed_energy))
    gas_heat=unit
    if bound_feed && hasproperty(shell_feed.drives,:atomic_gas)
        hasproperty(shell_feed,:gas_pairs_s) || throw(ArgumentError("atomic gas requires resolved shell injection"))
        if hasproperty(shell_feed,:neutral)
            N=s.volume*density_unit
            count=zeros(2)
            transfer=0.
            swaps=zeros(2)
            for (i,row) in enumerate(shell_feed.neutral)
                count[i]=row.ionized/N
                donor=view(pop,:,i)
                fraction=row.cx/(N*sum(donor))
                0<=fraction<1 || throw(DomainError(fraction,"CX exhausts isotope donor"))
                # An ion donor j leaves with its measured energy. The cold
                # ion replacing it may belong to the other isotope.
                available=dot(g.energy,donor)
                removed=row.donor_keV*row.cx/N
                0<=removed<available || throw(DomainError(removed,"CX exhausts ion energy"))
                donor .*= 1-fraction
                correction=available*fraction-removed
                if correction<0
                    cool!(donor,g,-log1p(correction/(available*(1-fraction))))
                elseif correction>0
                    deposit_thermal_work!(donor,g,i,correction)
                end
                gained=(row.cx_self+row.cx_gain)/N
                deposit_at!(donor,g.energy,gained,row.cold_keV)
                swaps[i]=(row.cx_gain-row.cx_donor)/N
                transfer+=removed-gained*row.cold_keV
                if count[i]>0
                    mean=row.ion_J/(row.ionized*keV_J)
                    0<=mean<=last(g.energy) || throw(DomainError(mean,"neutral outside energy grid"))
                    deposit_at!(donor,g.energy,count[i],mean)
                end
                gas_heat+=row.ion_J/(N*keV_J)
            end
            cost=sum(count)*shell_feed.electron_ionization_J_per_pair/(2keV_J)
            e=view(pop,:,4)
            available=dot(g.energy,e)
            0<=cost<available || throw(DomainError(cost,"finite gas exhausts electron energy"))
            e[1]+=sum(count)
            cost>0 && cool!(e,g,-log1p(-cost/available))
            baryons=2count[1]+3count[2]
            record!(book,"edge_neutral_gas",port(count[1],count[2],0,0,baryons,0,gas_heat))
            swaps[1]==-swaps[2] || throw(ArgumentError("charge exchange created plasma charge"))
            swapped_baryons=2swaps[1]+3swaps[2]
            record!(book,"neutral_cx_transfer",port(swaps[1],swaps[2],0,0,swapped_baryons,0,-transfer))
            record!(book,"external_SOL_ionization",port(0,0,0,0,0,0,-cost))
            if domains!==nothing
                record!(first(domains),"atomic_gas",[baryons,0,gas_heat])
                record!(first(domains),"neutral_cx_transfer",[swapped_baryons,0,-transfer])
                record!(first(domains),"external_SOL_ionization",[0,0,-cost])
            end
        else
            gas_source=merge(shell_feed,(;pairs_s=shell_feed.gas_pairs_s,inlet_D_fraction=0.5))
            atomic=inject_shell_cold_fuel!(pop,s,gas_source,dt)
            gas_heat=atomic.enthalpy
            record!(book,"edge_neutral_gas",port(atomic.pairs,atomic.pairs,0,0,5atomic.pairs,0,gas_heat))
            record!(book,"external_SOL_ionization",port(0,0,0,0,0,0,-atomic.ionization))
            if domains!==nothing
                record!(first(domains),"atomic_gas",[5atomic.pairs,0,gas_heat])
                record!(first(domains),"external_SOL_ionization",[0,0,-atomic.ionization])
            end
        end
    end
    beam_draw=unit
    if bound_feed && hasproperty(shell_feed.drives,:atomic_beam)
        hasproperty(shell_feed,:beam_incident_J) || throw(ArgumentError("beam injection requires spatial resolution"))
        beam=inject_atomic_deuterium!(pop,s,shell_feed)
        beam_draw=beam.incident
        record!(book,"beam_particles_in",port(beam.number,0,0,0,2beam.number,0,0))
        record!(book,"auxiliary_heating",port(0,0,0,0,0,0,beam.incident))
        record!(book,"beam_shine_through",port(0,0,0,0,0,0,-beam.bypass))
        record!(book,"beam_ionization",port(0,0,0,0,0,0,-beam.cost))
        if domains!==nothing
            record!(first(domains),"captured_beam",[2beam.number,0,beam.captured])
            record!(first(domains),"beam_ionization",[0,0,-beam.cost])
        end
    end
    # Finite-power thermal and fast-ion actuators, with measured kinetic work.
    heat=unit
    heater=hasproperty(s,:auxiliary_heater) ? s.auxiliary_heater : nothing
    if heater===nothing
        for (k,rate,T) in ((1,8*(1-x[5]),18.),(2,8*(1-x[5]),18.),
                (1,8x[5],48.),(2,8x[5],48.),(4,6+8x[6],13.))
            p=view(pop,:,k)
            delta=(-expm1(-dt*rate)).*(maxwell_population(g,k,sum(p),T).-p)
            p.+=delta
            heat+=sum(g.energy.*delta)
        end
    else
        isfinite(heater.total_power_W) && heater.total_power_W>=0 &&
            isfinite(heater.ion_fraction) && 0<=heater.ion_fraction<=1 ||
            throw(ArgumentError("finite nonnegative auxiliary power and a bounded ion fraction required"))
        deposited=dt*heater.total_power_W/(s.volume*density_unit*keV_J)
        dep_i=deposited*heater.ion_fraction
        dep_e=deposited*(1-heater.ion_fraction)
        deposit! = get(heater,:bulk_thermal,false) ? deposit_thermal_work! : absorb_heat!
        if dep_e>0
            deposit!(view(pop,:,4),g,4,dep_e)
        end
        if dep_i>0
            for k in 1:2
                deposit!(view(pop,:,k),g,k,dep_i*n[k]/(n[1]+n[2]))
            end
        end
        heat+=dep_e+dep_i
    end
    circuit=get(s.transport,:open_circuit,nothing)
    parallel_species_work=nothing
    return_work=unit
    if circuit===nothing
        resistivity=1.03e-4*16/(1000Te)^1.5
        return_work=dt*resistivity*s.transport.Jbs_A_m2^2/(density_unit*keV_J)
        absorb_heat!(view(pop,:,4),g,4,return_work)
        heat+=return_work
    else
        parallel_species_work=apply_parallel_circuit_work!(pop,g,circuit,dt)
    end
    record!(book,"auxiliary_heating",port(0,0,0,0,0,0,heat))
    apply_fp_collisions!(g,pop,dt)
    r=reaction_moments(g,pop)
    comparison=compare ? maxwell_comparison(g,pop) : nothing
    events=dt*r.events
    spectrum=if hasproperty(s,:neutron_groups) && s.neutron_groups!==nothing
        (;neutron_spectrum=neutron_group_births(s.neutron_groups,pop,s.volume,dt))
    else
        (;)
    end
    pop[:,1].-=dt.*r.loss_d
    pop[:,2].-=dt.*r.loss_t
    minimum(real,pop)>=0 || throw(DomainError(dt,"burn step exhausted a reactant shell"))
    reactant_energy=dt*sum(g.energy.*(r.loss_d.+r.loss_t))
    old_fast=sum(s.fast_energy.*fast)
    old_fast_n=sum(fast)
    α=slow_alphas!(fast,pop,s,dt,events,dt*r.alpha_recoil)
    neutron=events*Qneutron+reactant_energy-dt*r.alpha_recoil
    record!(book,"nuclear_release_and_transmutation",port(-events,-events,events,0,0,0,events*(Qalpha+Qneutron)))
    record!(book,"escaping_neutrons",port(0,0,0,0,-events,0,-neutron))
    record!(book,"fast_alpha_wall",port(0,0,-α.lost_n,0,-4α.lost_n,-2α.lost_n,-α.lost_E))
    fast_energy_error=sum(s.fast_energy.*fast)-old_fast-
        (events*α.birth_E-α.lost_E-α.heat_e-α.heat_i-α.ash_energy)
    fast_n_error=sum(fast)-old_fast_n-(events-α.lost_n-α.ash)
    p=view(pop,:,4)
    electron_fraction=2α.lost_n/sum(p)
    wall_e=sum(g.energy.*p)*electron_fraction
    p.*=(1-electron_fraction)
    record!(book,"ambipolar_fast_loss_electrons",port(0,0,0,0,0,2α.lost_n,-wall_e))
    rad=radiation_rates(pop,g,s.sol_cells)
    total=rad.brems+rad.line+rad.seed_line
    radiation=cool!(p,g,total*dt/sum(g.energy.*p))
    record!(book,"bremsstrahlung",port(0,0,0,0,0,0,-radiation*rad.brems/total))
    record!(book,"impurity_line_radiation",port(0,0,0,0,0,0,-radiation*rad.line/total))
    if !iszero(rad.seed_line)
        record!(book,"exhaust_seed_core_radiation",port(0,0,0,0,0,0,-radiation*rad.seed_line/total))
    end
    if domains!==nothing
        core,fast_book,_=domains
        record!(core,"fuel", [feed_baryons,0,feed_energy])
        bound_feed && record!(core,"cold_fuel_ionization",[0,0,-ionization_cost])
        record!(core,"heating", [0,0,heat])
        record!(core,"D_T_burn", [-5events,-2events,-reactant_energy])
        record!(core,"alpha_deposition", [4α.ash,2α.ash,α.ash_energy+α.heat_e+α.heat_i])
        record!(core,"return_current_electrons", [0,2α.lost_n,-wall_e])
        record!(core,"photons", [0,0,-radiation])
        record!(fast_book,"birth", [4events,2events,events*α.birth_E])
        record!(fast_book,"wall", [-4α.lost_n,-2α.lost_n,-α.lost_E])
        record!(fast_book,"thermalization", [-4α.ash,-2α.ash,-α.ash_energy])
        record!(fast_book,"work_on_thermal_species", [0,0,-α.heat_e-α.heat_i])
    end
    fast_error=max(abs(real(fast_energy_error))/max(real(old_fast+events*α.birth_E),1e-30),
        abs(real(fast_n_error))/max(real(old_fast_n+events),1e-30))
    supplied_heat=heater===nothing ? nothing : (;ion=dep_i,electron=dep_e,return_work)
    # A closed interior cell has no direct radial boundary, pumping port
    # or SOL connection. Face exchange is advanced by the spatial caller.
    if interior
        iszero(s.transport.loss_cone) && bound_feed && heater!==nothing ||
            throw(ArgumentError("interior burn requires a closed, driven shell"))
        scale=s.volume*density_unit*keV_J/(dt*1e6)
        metrics=(;fusion_MW=events*(Qalpha+Qneutron)*scale,alpha_e_MW=α.heat_e*scale,
            alpha_i_MW=α.heat_i*scale,thermalized_He4_s=α.ash*s.volume*density_unit/dt,
            neutron_MW=neutron*scale,line_and_brems_MW=radiation*scale,
            core_heater_MW=heat*scale,fuel_and_services_MW=feed_energy*scale,
            auxiliary_MW=(heat+feed_energy)*scale)
        return (;edge=nothing,metrics,fast_error,sol_error=0.,comparison,radial_outflow=nothing,spectrum...,
            supplied_heat,parallel_species_work,alpha_work=(electron=α.heat_e,ion=α.heat_i))
    end
    out=zeros(eltype(pop),7)
    out_E=zero(out)
    face=hasproperty(s,:radial_moments) ? s.radial_moments : nothing
    measured=face===nothing ? nothing : closed_radial_outflow!(pop,g,face,dt)
    Qi=Qe=unit
    if measured===nothing
        for k in (1,2,3,5,6,7)
            Qi+=cool!(view(pop,:,k),g,s.ion_cooling*dt)
        end
        Qe=cool!(p,g,s.electron_cooling*dt)
    else
        for (j,k) in enumerate(face.columns)
            out[k]=measured.counts[j]
            out_E[k]=measured.energies[j]
        end
        Qe=out_E[4]
    end
    ni=sum(view(pop,:,1:2))
    ti=(2/3)*energy_moment(g,pop[:,1:2])/ni
    te=(2/3)*sum(g.energy.*p)/sum(p)
    open_face=face!==nothing && get(face,:open_parallel,false)
    escape_rate=if measured===nothing
        mirror_escape_rate(ni,ti,te,s,dt)
    elseif open_face && s.transport.loss_cone>0
        mirror_escape_rate(ni,ti,te,s,dt;radial_rate=0.)
    else
        zero(ti)
    end
    # Pump speed is the thermal effusion flux through a variable 20 cm² port.
    # Ion mass sets species selectivity; returned wall particles stay in inventory.
    pumped_species=measured===nothing || open_face ? (1,2,3,5,6,7) : (3,5,6,7)
    passing_fuel=zero(ti)
    funded=open_face && get(something(get(face,:directional_exchange,nothing),(;)),:axial_funding,false)
    passing_N=funded ? zeros(eltype(pop),3) : nothing
    passing_E=funded ? zeros(eltype(pop),3) : nothing
    for k in pumped_species
        pumping=(hasproperty(s,:pump_area_m2) ? s.pump_area_m2 : 0.002)*x[3]*sqrt(ti*keV_J/(2π*masses[k]))/s.volume
        rate = k<=2 ? escape_rate : k==3 ? 0.12escape_rate+pumping : 0.6escape_rate+pumping
        fraction=dt*rate/(1+dt*rate)
        removed=sum(pop[:,k])*fraction
        k<=2 && (passing_fuel+=removed)
        out[k]+=removed
        removed_energy=sum(g.energy.*pop[:,k])*fraction
        out_E[k]+=removed_energy
        if funded && k<=2
            passing_N[k]=removed;passing_E[k]=removed_energy
        end
        pop[:,k].*=(1-fraction)
    end
    fuel_out=out[1]+out[2]
    exhaust_charge=2out[3]+sum(charge_numbers[k]*out[k] for k in 5:7)
    e_mean=sum(g.energy.*p)/sum(p)
    if funded
        passing_N[3]=passing_fuel;passing_E[3]=passing_fuel*e_mean
        incoming=face.directional_exchange.inward
        unit_rate=s.volume*density_unit/dt
        supply_s=real.(passing_N).*unit_rate
        supply_W=real.(passing_E).*(unit_rate*keV_J)
        debit_s=vec(sum(incoming;dims=1)).*(s.volume*density_unit)
        debit_W=(incoming'*g.energy).*(s.volume*density_unit*keV_J)
        all(debit_s.<=supply_s) && all(debit_W.<=supply_W) || throw(DomainError(
            (;supply_s,supply_W,debit_s,debit_W),"gross return exceeds same-step axial replenishment"))
        measured=merge(measured,(;axial_funding=(;supply_s,supply_W,debit_s,debit_W)))
    end
    electron_exhaust=exhaust_charge+passing_fuel
    real(electron_exhaust)<=real(sum(p)) || throw(DomainError(electron_exhaust,"electron exhaust exceeds donor inventory"))
    p.*=1-electron_exhaust/sum(p)
    pump_E=out_E[3]+sum(out_E[5:7])+exhaust_charge*e_mean+
        W_ionization_keV*sum(charge_numbers[k]*out[k] for k in 5:7)
    pump_W=sum(out[5:7])
    record!(book,"ash_and_impurity_exhaust",port(0,0,-out[3],-pump_W,-4out[3]-184pump_W,-exhaust_charge,-pump_E))
    record!(book,"exhaust_electron_charge",port(0,0,0,0,0,exhaust_charge,0))
    out[4]+=passing_fuel
    Qe+=passing_fuel*e_mean
    Qi+=out_E[1]+out_E[2]
    if open_face && hasproperty(face,:wall_conductive_W)
        # The spectral outflow above debited total energy. Split its
        # measured heat and advected energy between the two receivers.
        wall=face.wall_conductive_W
        factor=dt/(s.volume*density_unit*keV_J)
        ion=passive_wall_partition(Qi,factor*wall.ion)
        electron=passive_wall_partition(Qe,factor*wall.electron)
        Qi,Qe=ion.downstream,electron.downstream
        for (name,loss) in (("ion_radial_loss",ion.absorbed),("electron_radial_loss",electron.absorbed))
            isfinite(loss) && real(loss)>=0 || throw(DomainError(loss,"a passive wall cannot supply inward conductive heat"))
            record!(book,name,port(0,0,0,0,0,0,-loss))
            domains===nothing || record!(first(domains),name,[0,0,-loss])
        end
    end
    # Gas rate is controlled continuously from the attached operating point.
    puff=burn_neutral_puff(x,shell_feed)
    if open_face
        real(fuel_out)>0 && real(Qe)>0 && real(Qi)>0 ||
            throw(DomainError((;fuel_out,Qe,Qi),"combined passing and radial streams cannot sustain the downstream SOL"))
        all(real(out[k]+r*puff*dt)>=0 for (k,r) in ((1,d_fraction),(2,1-d_fraction))) ||
            throw(DomainError(out[1:2],"combined streams exhaust an isotope in the SOL"))
    end
    expansion=1+16x[4]
    edge=solve_sol(fuel_out/dt,Qe/dt,Qi/dt,puff,expansion,s.volume,s.area0,s.sol_cells;previous=edge0,
        fuel_mass_kg=g.fuel.effective_mass_kg)
    sol_isotopes=sol_isotope_transport(edge,out[1:2]./dt,puff,d_fraction)
    fraction_D=(out[1]+d_fraction*puff*dt)/(fuel_out+puff*dt)
    gas=puff*dt
    record!(book,"edge_neutral_gas",port(gas*d_fraction,gas*(1-d_fraction),0,0,fuel_mass*gas,0,0.001gas))
    record!(book,"incoming_ionization_enthalpy",port(0,0,0,0,0,0,0.0136fuel_out))
    if !iszero(edge.impurity_radiated)
        record!(book,"sol_impurity_line_radiation",port(0,0,0,0,0,0,-dt*edge.impurity_radiated))
    end
    for (name,count,Eout) in (("target_heat",0,edge.target_heat),("surface_binding_work",0,edge.surface_work),
            ("neutral_excitation_photons",0,edge.radiated-edge.impurity_radiated-edge.capture_photons),
            ("recombination_photons",0,edge.capture_photons),("cx_neutrals",edge.cx,edge.cx_energy-edge.wall_cx),
            ("neutral_pump",edge.pumped+edge.cold_escape,0.001*(edge.pumped+edge.cold_escape)))
        stream=name=="neutral_pump" ? sol_isotopes.pumped.+sol_isotopes.cold_escape :
            name=="cx_neutrals" ? sol_isotopes.cx : (zero(count),zero(count))
        d,t = dt*stream[1],dt*stream[2]
        record!(book,name,port(-d,-t,0,0,-2d-3t,0,-Eout*dt))
    end
    # An isotropic eroded neutral must survive the edge column to enter the core.
    # The remaining material redeposits. Ionization work is an explicit supply.
    escape=0.008/(1+sum(edge.neutral_density_m3)/length(edge.te)/1e20)
    eroded=edge.sputtered*dt
    returned=escape*eroded
    T=2sum(g.energy.*p)/(3sum(p))
    frac=impurity_fractions(T)
    charge=unit
    Ein=unit
    for (i,k) in enumerate(5:7)
        N=returned*frac[i]
        source=maxwell_population(g,k,N,0.04)
        pop[:,k].+=source
        Ein+=sum(g.energy.*source)
        charge+=charge_numbers[k]*N
    end
    source=maxwell_population(g,4,charge,0.04)
    p.+=source
    Ein+=sum(g.energy.*source)+W_ionization_keV*charge
    record!(book,"wall_erosion",port(0,0,0,eroded,184eroded,0,0))
    record!(book,"wall_redeposition",port(0,0,0,-(eroded-returned),-184*(eroded-returned),0,0))
    record!(book,"ionized_impurity_return",port(0,0,0,0,0,charge,Ein))
    record!(book,"impurity_electrons",port(0,0,0,0,0,-charge,0))
    minimum(real,pop)>=0 || throw(DomainError(dt,"negative core reservoir"))
    if domains!==nothing
        core,fast_book,sol=domains
        record!(core,"fuel_to_SOL", [-2out[1]-3out[2],out[4]-fuel_out,-Qe-Qi])
        record!(core,"pumped_ash_and_W", [-4out[3]-184pump_W,0,-pump_E])
        record!(core,"wall_return", [184returned,0,Ein])
        baryons(v)=dt*(2v[1]+3v[2])
        ion_exit=last(edge.flux)*dt
        sh=bohm_sheath(edge.target_eV,edge.ion_target_eV;mass=g.fuel.effective_mass_kg)
        record!(sol,"core_ions", [2out[1]+3out[2],fuel_out,Qi])
        record!(sol,"core_electrons", [0,-out[4],Qe])
        record!(sol,"upstream_ionization_enthalpy", [0,0,0.0136fuel_out])
        record!(sol,"gas_in", [fuel_mass*gas,0,0.001gas])
        record!(sol,"recycled_wall_neutrals", [baryons(sol_isotopes.recycled),0,0])
        record!(sol,"incident_wall_ions", [-baryons(sol_isotopes.target_incident),-ion_exit,0])
        record!(sol,"incident_wall_electrons", [0,ion_exit*sh.electron_to_ion_flux,0])
        record!(sol,"escaping_neutrals", [-baryons(sol_isotopes.cold_escape.+sol_isotopes.cx),0,
            -dt*((edge.cx_energy-edge.wall_cx)+0.001*(edge.pumped+edge.cold_escape))])
        record!(sol,"wall_heat", [0,0,-dt*edge.target_heat])
        record!(sol,"sputter_binding", [0,0,-dt*edge.surface_work])
        record!(sol,"radiation", [0,0,-dt*edge.radiated])
    end
    n=density_moment(pop)
    fusion=events*(Qalpha+Qneutron)/dt
    scale_MW=s.volume*density_unit*keV_J/1e6
    # Work to dissociate/ionize returned sputter, fuel, transport gas and run the pump.
    service = (feed_energy+gas_heat+beam_draw)/dt + 0.020puff + (bound_feed ? zero(fuel) : 0.02fuel/dt) + (out[3]+pump_W)/dt*(4+12x[3]^2) +
        charge/dt*W_ionization_keV + 0.2*(expansion-1)^2 + 2x[3]^2
    ash=n[3]/sum(n[[1,2,3]])
    impurity=sum(n[5:7])/sum(n[[1,2,3,5,6,7]])
    metrics=(;fusion_MW=fusion*scale_MW,edge.q_target_MW_m2,edge.target_eV,edge.ion_target_eV,
        sputtered_s=edge.sputtered*s.volume*density_unit,cx_sputtered_s=edge.cx_sputtered*s.volume*density_unit,edge.yield,ash_fraction=ash,impurity_fraction=impurity,
        pollution=ash+sum(charge_numbers[k]*n[k] for k in 5:7)/n[4],
        efficiency=fusion/(heat/dt+service),auxiliary_MW=(heat/dt+service)*scale_MW,
        core_heater_MW=heat/dt*scale_MW,fuel_and_services_MW=service*scale_MW,
        alpha_e_MW=α.heat_e/dt*scale_MW,alpha_i_MW=α.heat_i/dt*scale_MW,thermalized_He4_s=α.ash*s.volume*density_unit/dt,
        neutron_MW=neutron/dt*scale_MW,line_and_brems_MW=radiation/dt*scale_MW)
    isotope_error=max(maximum(abs,real.(sol_isotopes.hot_error)),maximum(abs,real.(sol_isotopes.cold_error)))
    sol_error=max(isotope_error/real(puff+fuel_out/dt),abs(real(edge.number_error))/real(puff+fuel_out/dt),
        abs(real(edge.power_out-edge.power_in))/real(edge.power_in))
    (;edge,metrics,fast_error,sol_error,comparison,radial_outflow=measured,sol_deuterium_fraction=fraction_D,sol_isotopes,spectrum...,
        supplied_heat,parallel_species_work,alpha_work=(electron=α.heat_e,ion=α.heat_i))
end

function balance_rows(initial,final,book,s,quantities,units,factors)
    factors=s.volume*density_unit.*factors
    rows=map(eachindex(quantities)) do i
        id=quantities[i]
        factor=factors[i]
        P=FusionConceptStage01.Types.TypedPhysicalType(FusionConceptStage01.Types.parse_si_unit(units[i]),
            FusionConceptStage01.Types.FieldShape())
        typed(v)=FusionConceptStage01.TypedPhysicalValue(v*factor,P)
        terms=Dict(k=>typed(v[i]) for (k,v) in book)
        scale=max(abs(initial[id]),abs(final[id]),sum(abs(v[i]) for v in values(book)),1e-30)
        id==:charge && (scale=max(scale,abs(initial.baryons)/3,abs(final.baryons)/3))
        b=FusionConceptStage01.independent_balance(typed(initial[id]),typed(final[id]),terms;
            required=collect(keys(terms)),scale=scale*factor,tolerance=1e-6)
        (;quantity=string(id),unit=units[i],relative_defect=b.relative_defect,delta=b.delta,
            signed_total=b.signed_total,terms=b.signed_contributions)
    end
    rows
end

function material_audit(initial,final,book,s,fast_error,sol_error,fast,domains)
    rows=balance_rows(initial,final,book,s,(:D,:T,:He,:W,:baryons,:charge,:energy),
        ("1","1","1","1","kg","C","J"),(1.,1.,1.,1.,SI.SI_ATOMIC_MASS_KG,e_C,keV_J))
    # Atomic masses include bound electrons. Net positive charge removes
    # electron mass; the independent neutron port supplies the free nucleons.
    table=FusionConceptStage01.Physics.NUCLEAR_ATOMIC_MASS_U
    function rest_u(d,t,h,w,b,z)
        neutron=b-2d-3t-4h-184w
        table[(2,1)]*d+table[(3,1)]*t+table[(4,2)]*h+183.84w+
            table[(1,0)]*neutron-SI.SI_ELECTRON_MASS_KG/SI.SI_ATOMIC_MASS_KG*z
    end
    rest(v)=rest_u(v.D,v.T,v.He,v.W,v.baryons,v.charge)
    mass_terms=Dict(k=>[rest_u(v[1:6]...)] for (k,v) in book)
    append!(rows,balance_rows((rest_mass=rest(initial),),(rest_mass=rest(final),),mass_terms,s,
        (:rest_mass,),("kg",),(SI.SI_ATOMIC_MASS_KG,)))
    nuclear_Q=FusionConceptStage01.Physics.nuclear_mass_defect_J(((2,1)=>1,(3,1)=>1),((4,2)=>1,(1,0)=>1))
    mass_defect=(;atomic_mass_table_MeV=nuclear_Q/(1e3keV_J),mainline_MeV=(Qalpha+Qneutron)/1000)
    empty=(;baryons=0.,charge=0.,energy=0.)
    fast_final=(;baryons=4sum(fast),charge=2sum(fast),energy=sum(s.fast_energy.*fast))
    thermal_final=(;baryons=final.baryons-fast_final.baryons,charge=final.charge-fast_final.charge,
        energy=final.energy-fast_final.energy)
    domain_results=map(("thermal_core","fast_alpha","SOL_neutrals_wall"),(initial,empty,empty),
            (thermal_final,fast_final,empty),domains) do domain,a,b,terms
        checks=balance_rows(a,b,terms,s,(:baryons,:charge,:energy),("kg","C","J"),(SI.SI_ATOMIC_MASS_KG,e_C,keV_J))
        (;domain,checks,maximum_error=maximum(r->r.relative_defect,checks))
    end
    (;rows,mass_defect,domains=collect(domain_results),fast_error,sol_error,independent_balance=max(fast_error,sol_error,
        maximum(v->v.relative_defect,rows),maximum(r->r.maximum_error,domain_results)),
        numerical_floor_injection_J=0.0,full_physics_verified_net_gain=false)
end

function initial_burn(s,T)
    n=[0.43,0.43,0.07,0.,1e-5,1e-5,1e-5]
    n[4]=sum(n.*collect(charge_numbers))
    hcat((maxwell_population(s.g,k,convert(T,n[k]),k==4 ? 6.0 : 8.0) for k in 1:7)...)
end

function coupled_burn(s,x;duration=4.2,audit=false)
    length(x)==6 && all(v->0<=real(v)<=1,x) || throw(ArgumentError("invalid fuel/edge/exhaust/expansion/heating controls"))
    pop=initial_burn(s,eltype(x))
    fast=zeros(eltype(x),length(s.fast_energy))
    initial=core_inventory(s.g,pop,fast,s.fast_energy)
    book=audit ? Dict{String,Vector{Float64}}() : nothing
    domains=audit ? ntuple(_->Dict{String,Vector{Float64}}(),3) : nothing
    edge=nothing
    steps=ceil(Int,duration/s.dt)
    dt=duration/steps
    result=nothing
    previous=nothing
    startup=nothing
    fast_error=sol_error=0.0
    for k in 1:steps
        result=core_step!(pop,fast,s,x,edge,book,dt;compare=k==steps,domains)
        edge=result.edge
        if k==1
            ions=initial.D+initial.T+initial.He
            startup=(;seeded_ash_fraction=initial.He/ions,
                seeded_W_fraction=initial.W/(ions+initial.W),time_s=dt,
                q_target_MW_m2=result.metrics.q_target_MW_m2,sputtered_s=result.metrics.sputtered_s)
        end
        k==max(1,steps-steps÷6) && (previous=result.metrics)
        fast_error=max(fast_error,result.fast_error)
        sol_error=max(sol_error,result.sol_error)
    end
    m=result.metrics
    stability=maximum(abs(real((m[k]-previous[k])/(m[k]+1e-24))) for k in
        (:fusion_MW,:q_target_MW_m2,:ash_fraction))
    balance=audit ? material_audit(initial,core_inventory(s.g,pop,fast,s.fast_energy),book,s,fast_error,sol_error,fast,domains) : nothing
    (;metrics=m,stability,startup,comparison=result.comparison,balance,steps,duration,
        min_population=minimum(real,pop),edge=(;edge.te,edge.ti,edge.flux,edge.neutral_density_m3,
            edge.drop_V,edge.impact_eV,edge.iteration,edge.residual))
end

const H_INITIAL = [0.45,0.01,0.0,0.0,0.25,0.45]
h_objectives(m) = [m.fusion_MW,m.q_target_MW_m2,m.pollution,m.efficiency]

function h_gradient(s,x;duration=4.2,observable=h_objectives,outputs=4)
    h=1e-20
    jac=zeros(outputs,length(x))
    for k in eachindex(x)
        v=complex.(x)
        v[k]+=im*h
        jac[:,k].=imag.(observable(coupled_burn(s,v;duration).metrics))./h
    end
    jac
end

function h_gradient_check(s;duration=1.05)
    x=[0.43,0.36,0.42,0.46,0.33,0.41]
    jac=h_gradient(s,x;duration)
    h=1e-5
    central=similar(jac)
    for j in eachindex(x)
        d=zeros(length(x))
        d[j]=h
        central[:,j]=(h_objectives(coupled_burn(s,x+d;duration).metrics)-
            h_objectives(coupled_burn(s,x-d;duration).metrics))/(2h)
    end
    relative=[norm(jac[i,:]-central[i,:])/max(norm(central[i,:]),eps()) for i in axes(jac,1)]
    (;passed=maximum(relative)<1e-6,x,duration,step=h,relative,
        jacobian=[collect(row) for row in eachrow(jac)],central=[collect(row) for row in eachrow(central)])
end

function h_optimization(s,start,reference,weights;iterations=5,duration=1.05)
    function loss(m)
        v=h_objectives(m)
        b=h_objectives(reference)
        logv=log.(v./b)
        dot(weights,[-logv[1],logv[2],logv[3],-logv[4]])+
            0.9log1p((m.target_eV/10)^6)/6+1.25log1p((m.q_target_MW_m2/15)^6)/6
    end
    function evaluate(x,gradient,measurement=nothing)
        measured=measurement===nothing ? coupled_burn(s,x;duration).metrics : measurement
        value=loss(measured)
        gradient || return (;value,measurement=measured)
        g=vec(h_gradient(s,x;duration,observable=m->[loss(m)],outputs=1))
        (;value,measurement=measured,gradient=g)
    end
    result=GK.MHD3D.shared_projected_search(copy(start),x->clamp.(x,0.0,1.0),evaluate,iterations)
    (;start,weights,controls=result.coefficients,objective_trace=result.trace,duration,iterations)
end

function train_benchmark_h(s;seed=81173,iterations=5)
    rng=MersenneTwister(seed)
    weights=([.55,.12,.15,.18],[.11,.6,.18,.11],[.13,.12,.64,.11],
        [.18,.13,.15,.54],[.32,.22,.24,.22],[.4,.08,.46,.06])
    starts=[i==1 ? copy(H_INITIAL) : H_INITIAL+0.65*(rand(rng,6)-H_INITIAL) for i in eachindex(weights)]
    ref=coupled_burn(s,H_INITIAL;duration=1.05).metrics
    results=Vector{NamedTuple}(undef,length(weights))
    Threads.@threads for i in eachindex(results)
        results[i]=h_optimization(s,starts[i],ref,weights[i];iterations)
    end
    (;seed,results)
end

function h_assessment(s,x;duration)
    r=coupled_burn(s,x;duration,audit=true)
    c=r.comparison
    equivalent_power=r.metrics.fusion_MW*c.maxwell_m3_s/c.nonmaxwell_m3_s
    (;r.metrics,r.startup,r.stability,r.min_population,r.balance,r.steps,r.duration,r.edge,
        comparison=(;c...,maxwell_power_MW=equivalent_power,
            nonmaxwell_power_MW=r.metrics.fusion_MW,power_difference_MW=r.metrics.fusion_MW-equivalent_power))
end

function h_qualified(r,initial)
    m=r.metrics
    r.stability<0.015 && r.min_population>=0 && r.balance.independent_balance<1e-6 &&
        r.balance.numerical_floor_injection_J==0 && !r.balance.full_physics_verified_net_gain &&
        m.q_target_MW_m2<=15 && m.target_eV<=10 && m.fusion_MW>0 && m.alpha_e_MW+m.alpha_i_MW>0 &&
        m.thermalized_He4_s>0 && m.sputtered_s<initial.metrics.sputtered_s &&
        m.impurity_fraction<initial.metrics.impurity_fraction && m.ash_fraction<initial.metrics.ash_fraction
end

function benchmark_h(records,training;duration=4.2)
    began=time_ns()
    coarse,refined=burn_support.(records)
    initial=(;coarse=h_assessment(coarse,H_INITIAL;duration),refined=h_assessment(refined,H_INITIAL;duration))
    search=training.results
    rows=Vector{NamedTuple}(undef,length(search))
    Threads.@threads for i in eachindex(rows)
        v=search[i]
        a=h_assessment(coarse,v.controls;duration)
        b=h_assessment(refined,v.controls;duration)
        score=h_objectives(b.metrics)
        qualified=h_qualified(a,initial.coarse) && h_qualified(b,initial.refined) && length(v.objective_trace)>1
        rows[i]=(;v...,coarse=a,refined=b,score,qualified)
    end
    qualified=unique(i->Tuple(rows[i].controls),findall(r->r.qualified,rows))
    pareto=qualified[Receipts.pareto_indices([rows[i].score for i in qualified],[1,-1,-1,1])]
    violating=all(r->r.startup.seeded_ash_fraction>r.metrics.ash_fraction &&
        r.startup.q_target_MW_m2>15 && r.startup.sputtered_s>0 &&
        r.metrics.q_target_MW_m2>15 && r.metrics.sputtered_s>0 &&
        r.balance.independent_balance<1e-6 && r.stability<.015,values(initial))
    (;passed=violating && length(pareto)>=2,training.seed,duration,initial_controls=H_INITIAL,
        initial,rows,pareto,violating,elapsed_seconds=(time_ns()-began)*1e-9)
end
