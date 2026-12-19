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

function absorb_heat!(p,g,s,heat)
    target = maxwell_population(g,s,sum(p),60.0)
    capacity = sum(g.energy.*(target.-p))
    a = heat/capacity
    0<=real(a)<=1 || throw(DomainError(a,"deposited energy exceeds the resolved thermal support"))
    @. p += a*(target-p)
end

function stix_rates(ne,Te,Ti,speed)
    if ne isa Real && Te isa Real && Ti isa Real && speed isa Real
        return Hybrid.collision_rates(Hybrid.α,ne,Te,Ti,speed,16.0)
    end
    # Analytic tangent of the beta1 real-valued error function on the same branch.
    νe,ion,scatter = Hybrid.stix_coefficients(Hybrid.α,ne,Te,16.0)
    thermal = sqrt(2Hybrid.MHD.k_B*Ti/Hybrid.MHD.m_i)
    x = speed/thermal
    if real(x)>=6
        kernel = inv(speed^3)
    elseif real(x)<0.125
        y=x*x
        kernel=(4/sqrt(π))*(1/3+y*(-1/5+y*(1/14+y*(-1/54+y/264))))/thermal^3
    else
        erf = Hybrid.collision_erf(real(x))+im*imag(x)*2exp(-real(x)^2)/sqrt(π)
        kernel=(erf-2x*exp(-x^2)/sqrt(π))/speed^3
    end
    νe,ion*kernel,scatter*kernel
end

function slow_alphas!(fast,pop,s,dt,events,recoil)
    g,E = s.g,s.fast_energy
    retained = one(events)-last(s.orbit.loss)
    birth_E = Qalpha+recoil/events
    lost_n,lost_E = (1-retained)*events,(1-retained)*events*birth_E
    deposit_at!(fast,E,retained*events,birth_E)
    n = density_moment(pop)
    thermal_i = (energy_moment(g,pop[:,1:2])/(n[1]+n[2]))*2/3
    thermal_e = (sum(g.energy.*pop[:,4])/n[4])*2/3
    Te,Ti = (keV_J/SI.SI_BOLTZMANN_J_K).*(thermal_e,thermal_i)
    ne = n[4]*density_unit
    after = zero(fast)
    birth_speed=sqrt(2birth_E*keV_J/masses[3])
    prompt_e,prompt_i,_=stix_rates(ne,Te,Ti,birth_speed)
    prompt_heat=lost_E*(-expm1(-2last(s.orbit.rows).mean_loss_time_s*(prompt_e+prompt_i)))
    lost_E-=prompt_heat
    heat_e=prompt_heat*prompt_e/(prompt_e+prompt_i)
    heat_i=prompt_heat*prompt_i/(prompt_e+prompt_i)
    ash = ash_energy = zero(events)
    cutoff=1.5real(thermal_i)>first(E) ? 1.5thermal_i : oftype(thermal_i,first(E))
    first_fast=searchsortedfirst(E,real(cutoff))
    for j in eachindex(E)
        real(fast[j])==0 && iszero(fast[j]) && continue
        speed = sqrt(2E[j]*keV_J/masses[3])
        a,b,_ = stix_rates(ne,Te,Ti,speed)
        mid = speed*exp(-0.5dt*(a+b))
        a,b,c = stix_rates(ne,Te,Ti,mid)
        loss_cone = linear_sample(s.orbit.energies,s.orbit.loss,clamp(E[j],first(s.orbit.energies),last(s.orbit.energies)))
        loss = fast[j]*(-expm1(-dt*c*loss_cone))
        lost_n += loss
        lost_E += loss*E[j]
        count = fast[j]-loss
        energy = E[j]*exp(-2dt*(a+b))
        lost = count*(E[j]-energy)
        heat_e += lost*a/(a+b)
        heat_i += lost*b/(a+b)
        # Include the moving thermal boundary as a remap node. Flux which
        # reaches it is deposited even when the mean of a shell stays above it.
        if real(energy)<=real(cutoff)
            captured,entry=count,energy
        elseif real(energy)<E[first_fast]
            captured=count*(E[first_fast]-energy)/(E[first_fast]-cutoff)
            entry=cutoff
            after[first_fast]+=count-captured
        else
            deposit_at!(after,E,count,energy)
            continue
        end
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

function radiation_rates(pop,g)
    n = density_moment(pop)
    T = 1000*(2/3)*sum(g.energy.*pop[:,4])/n[4]
    z2 = sum(n[k]*charge_numbers[k]^2 for k in (1,2,3,5,6,7))
    brems = 1.69e-38*density_unit*n[4]*z2*sqrt(T)/keV_J
    line = zero(T)
    for (s,E,upsilon) in ((5,900.,4.),(6,1700.,3.),(7,2600.,2.))
        excitation = 8.629e-12*upsilon*exp(-E/T)/sqrt(T*e_C/SI.SI_BOLTZMANN_J_K)
        line += density_unit*n[4]*n[s]*excitation*E/1000
    end
    (;brems,line)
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

function core_step!(pop,fast,s,x,edge0,book,dt;compare=false,domains=nothing)
    g=s.g
    unit=zero(eltype(pop))
    n=density_moment(pop)
    Ti=(2/3)*energy_moment(g,pop[:,1:2])/(n[1]+n[2])
    Te=(2/3)*sum(g.energy.*pop[:,4])/n[4]
    fuel=dt*(18+55x[1])*exp(-n[4])
    d_fraction=g.fuel.deuterium_fraction
    fuel_mass=3-d_fraction
    feed_energy=unit
    for (k,count,T) in ((1,fuel*d_fraction,8.0),(2,fuel*(1-d_fraction),8.0),(4,fuel,0.2))
        source=maxwell_population(g,k,count,T)
        pop[:,k].+=source
        feed_energy+=sum(g.energy.*source)
    end
    record!(book,"quasineutral_fuel",port(fuel*d_fraction,fuel*(1-d_fraction),0,0,fuel_mass*fuel,0,feed_energy))
    # Finite-power thermal and fast-ion actuators, with measured kinetic work.
    heat=unit
    for (k,rate,T) in ((1,8*(1-x[5]),18.),(2,8*(1-x[5]),18.),
            (1,8x[5],48.),(2,8x[5],48.),(4,6+8x[6],13.))
        p=view(pop,:,k)
        delta=(-expm1(-dt*rate)).*(maxwell_population(g,k,sum(p),T).-p)
        p.+=delta
        heat+=sum(g.energy.*delta)
    end
    # The imposed zero-net-current boundary closes the bootstrap current
    # through a resistive return channel. Its electric work heats electrons.
    resistivity=1.03e-4*16/(1000Te)^1.5
    return_work=dt*resistivity*s.transport.Jbs_A_m2^2/(density_unit*keV_J)
    absorb_heat!(view(pop,:,4),g,4,return_work)
    heat+=return_work
    record!(book,"auxiliary_heating",port(0,0,0,0,0,0,heat))
    apply_fp_collisions!(g,pop,dt)
    r=reaction_moments(g,pop)
    comparison=compare ? maxwell_comparison(g,pop) : nothing
    events=dt*r.events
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
    rad=radiation_rates(pop,g)
    radiation=cool!(p,g,(rad.brems+rad.line)*dt/sum(g.energy.*p))
    record!(book,"bremsstrahlung",port(0,0,0,0,0,0,-radiation*rad.brems/(rad.brems+rad.line)))
    record!(book,"impurity_line_radiation",port(0,0,0,0,0,0,-radiation*rad.line/(rad.brems+rad.line)))
    Qi=unit
    for k in (1,2,3,5,6,7)
        Qi+=cool!(view(pop,:,k),g,s.ion_cooling*dt)
    end
    Qe=cool!(p,g,s.electron_cooling*dt)
    # Backward-Euler density closes the quadratic collisional loss rate.
    # An explicit start-of-step density can exhaust the entire fuel reservoir.
    ni=sum(view(pop,:,1:2))
    ti=(2/3)*energy_moment(g,pop[:,1:2])/ni
    te=(2/3)*sum(g.energy.*p)/sum(p)
    vel=sqrt((ti+te)*keV_J/g.fuel.effective_mass_kg)
    pref=density_unit*e_C^4/(12π^1.5*SI.SI_VACUUM_PERMITTIVITY_F_M^2*
        sqrt(g.fuel.effective_mass_kg)*(ti*keV_J)^1.5)
    remaining=ni
    for _ in 1:30
        lnΛ=23-log(sqrt(2remaining*density_unit/1e6)/(1000ti)^1.5)
        ν=pref*remaining*lnΛ
        transit=1+ν*s.half_length/vel
        rate=s.transport.loss_cone*ν/transit+s.particle_rate
        derivative=s.transport.loss_cone*pref*(lnΛ-0.5)/transit^2
        delta=(remaining*(1+dt*rate)-ni)/(1+dt*(rate+remaining*derivative))
        remaining-=delta
        abs(delta)<2e-14*real(ni) && break
    end
    escape_rate=(ni/remaining-1)/dt
    real(escape_rate)>0 || error("net mirror outflow reversed")
    out=zeros(eltype(pop),7)
    out_E=similar(out)
    # Pump speed is the thermal effusion flux through a variable 20 cm² port.
    # Ion mass sets species selectivity; returned wall particles stay in inventory.
    for k in (1,2,3,5,6,7)
        pumping=0.002x[3]*sqrt(ti*keV_J/(2π*masses[k]))/s.volume
        rate = k<=2 ? escape_rate : k==3 ? 0.12escape_rate+pumping : 0.6escape_rate+pumping
        fraction=dt*rate/(1+dt*rate)
        out[k]=sum(pop[:,k])*fraction
        out_E[k]=sum(g.energy.*pop[:,k])*fraction
        pop[:,k].*=(1-fraction)
    end
    fuel_out=out[1]+out[2]
    exhaust_charge=2out[3]+sum(charge_numbers[k]*out[k] for k in 5:7)
    e_mean=sum(g.energy.*p)/sum(p)
    p.*=1-(fuel_out+exhaust_charge)/sum(p)
    pump_E=out_E[3]+sum(out_E[5:7])+exhaust_charge*e_mean+
        W_ionization_keV*sum(charge_numbers[k]*out[k] for k in 5:7)
    pump_W=sum(out[5:7])
    record!(book,"ash_and_impurity_exhaust",port(0,0,-out[3],-pump_W,-4out[3]-184pump_W,-exhaust_charge,-pump_E))
    record!(book,"exhaust_electron_charge",port(0,0,0,0,0,exhaust_charge,0))
    Qe+=fuel_out*e_mean
    Qi+=out_E[1]+out_E[2]
    # Gas rate is controlled continuously from the attached operating point.
    puff=1+20000x[2]^2
    expansion=1+16x[4]
    edge=solve_sol(fuel_out/dt,Qe/dt,Qi/dt,puff,expansion,s.volume,s.area0,s.sol_cells;previous=edge0,
        fuel_mass_kg=g.fuel.effective_mass_kg)
    fraction_D=(out[1]+d_fraction*puff*dt)/(fuel_out+puff*dt)
    gas=puff*dt
    record!(book,"edge_neutral_gas",port(gas*d_fraction,gas*(1-d_fraction),0,0,fuel_mass*gas,0,0.001gas))
    record!(book,"incoming_ionization_enthalpy",port(0,0,0,0,0,0,0.0136fuel_out))
    for (name,count,Eout) in (("target_heat",0,edge.target_heat),("surface_binding_work",0,edge.surface_work),
            ("neutral_excitation_photons",0,edge.radiated),("cx_neutrals",edge.cx,edge.cx_energy-edge.wall_cx),
            ("neutral_pump",edge.pumped+edge.cold_escape,0.001*(edge.pumped+edge.cold_escape)))
        d,t = dt*count*fraction_D,dt*count*(1-fraction_D)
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
        record!(core,"fuel", [fuel_mass*fuel,0,feed_energy])
        record!(core,"heating", [0,0,heat])
        record!(core,"D_T_burn", [-5events,-2events,-reactant_energy])
        record!(core,"alpha_deposition", [4α.ash,2α.ash,α.ash_energy+α.heat_e+α.heat_i])
        record!(core,"return_current_electrons", [0,2α.lost_n,-wall_e])
        record!(core,"photons", [0,0,-radiation])
        record!(core,"fuel_to_SOL", [-2out[1]-3out[2],0,-Qe-Qi])
        record!(core,"pumped_ash_and_W", [-4out[3]-184pump_W,0,-pump_E])
        record!(core,"wall_return", [184returned,0,Ein])
        record!(fast_book,"birth", [4events,2events,events*α.birth_E])
        record!(fast_book,"wall", [-4α.lost_n,-2α.lost_n,-α.lost_E])
        record!(fast_book,"thermalization", [-4α.ash,-2α.ash,-α.ash_energy])
        record!(fast_book,"work_on_thermal_species", [0,0,-α.heat_e-α.heat_i])
        A=3-fraction_D
        ion_exit=last(edge.flux)*dt
        sh=bohm_sheath(edge.target_eV,edge.ion_target_eV;mass=g.fuel.effective_mass_kg)
        record!(sol,"core_ions", [2out[1]+3out[2],fuel_out,Qi])
        record!(sol,"core_electrons", [0,-fuel_out,Qe])
        record!(sol,"upstream_ionization_enthalpy", [0,0,0.0136fuel_out])
        record!(sol,"gas_in", [fuel_mass*gas,0,0.001gas])
        record!(sol,"recycled_wall_neutrals", [A*(ion_exit-dt*edge.pumped),0,0])
        record!(sol,"incident_wall_ions", [-A*ion_exit,-ion_exit,0])
        record!(sol,"incident_wall_electrons", [0,ion_exit*sh.electron_to_ion_flux,0])
        record!(sol,"escaping_neutrals", [-A*dt*(edge.cold_escape+edge.cx),0,
            -dt*((edge.cx_energy-edge.wall_cx)+0.001*(edge.pumped+edge.cold_escape))])
        record!(sol,"wall_heat", [0,0,-dt*edge.target_heat])
        record!(sol,"sputter_binding", [0,0,-dt*edge.surface_work])
        record!(sol,"radiation", [0,0,-dt*edge.radiated])
    end
    n=density_moment(pop)
    fusion=events*(Qalpha+Qneutron)/dt
    scale_MW=s.volume*density_unit*keV_J/1e6
    # Work to dissociate/ionize returned sputter, fuel, transport gas and run the pump.
    service = feed_energy/dt + 0.020puff + 0.02fuel/dt + (out[3]+pump_W)/dt*(4+12x[3]^2) +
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
    fast_error=max(abs(real(fast_energy_error))/max(real(old_fast+events*α.birth_E),1e-30),
        abs(real(fast_n_error))/max(real(old_fast_n+events),1e-30))
    sol_error=max(abs(real(edge.number_error))/real(puff+fuel_out/dt),
        abs(real(edge.power_out-edge.power_in))/real(edge.power_in))
    (;edge,metrics,fast_error,sol_error,comparison)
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
