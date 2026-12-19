"""Maxwellian electron effusion and warm-ion Bohm entry, with temperatures in eV."""
function bohm_sheath(Te,Ti;mass=2.5SI.SI_ATOMIC_MASS_KG,bias_V=0.0)
    min(real(Te),real(Ti))>0 || throw(DomainError((Te,Ti),"nonpositive sheath temperature"))
    cs = sqrt(e_C*(Te+Ti)/mass)
    drop = Te/2*log(mass/(2π*SI.SI_ELECTRON_MASS_KG)/(1+Ti/Te)) - bias_V
    re = sqrt(e_C*Te/(2π*SI.SI_ELECTRON_MASS_KG))*exp(-drop/Te)/cs
    (;drop_V=drop,sound_m_s=cs,electron_to_ion_flux=re,
        gamma_e=2+drop/Te,gamma_i=2.5+(1+Te/Ti)/2,
        electron_impact_eV=2Te,ion_impact_heat_eV=2.5Ti+(Te+Ti)/2+drop,
        sputtering_impact_eV=2Ti+3drop)
end

function tungsten_yield(E;projectile_u=2.5)
    target_u, binding = 183.84,8.68
    transfer = 4projectile_u*target_u/(projectile_u+target_u)^2
    threshold = binding/(transfer*(1-transfer))
    real(E)>threshold || return zero(E)
    screening = 1+74^0.23
    ε = 32.53*target_u/(projectile_u+target_u)*(E/1000)/(74screening)
    sn = 0.5log1p(1.2288ε)/(ε+0.1728sqrt(ε)+0.008ε^0.1504)
    stopping_eV = 8.462e-19*74*projectile_u/((projectile_u+target_u)*screening)*sn*(6.32e28)^(2/3)
    0.22stopping_eV/binding*(1-(threshold/E)^(2/3))*(1-threshold/E)^2
end

function atomic_coefficients(Te,Ti;ne_m3=0.0,fuel_mass_kg=GK.MHD3D.M.DT_FUEL.effective_mass_kg)
    u = 13.6/Te
    ionize = 2.91e-14*u^0.39*exp(-u)/(0.232+u)
    excite = FusionConceptStage01.Physics.hydrogen_excitation_m3_s(Te,ne_m3)
    # The incoming beam carries 1 eV. The resonant H CX fit uses keV/u.
    energy = (1+1.5Ti)/(1000fuel_mass_kg/SI.SI_ATOMIC_MASS_KG)
    σ = 3.2345e-20*log(235.88/energy+2.3713)/(1+0.038371energy+
        3.8068e-6energy^3.5+1.1832e-10energy^5.4)
    cx = σ*sqrt(2e_C*(1+1.5Ti)/fuel_mass_kg)
    (;ionize,excite,cx)
end

function neutral_reactions(Te,Ti,column,incoming;kwargs...)
    k = atomic_coefficients(Te,Ti;kwargs...)
    τ = column*(k.ionize+k.cx)
    atten = abs(real(τ))<1e-5 ? 1-τ/2+τ^2/6-τ^3/24 : -expm1(-τ)/τ
    exposure = incoming*column*atten
    (;ion=exposure*k.ionize,cx=exposure*k.cx,exc=exposure*k.excite,
        survived=incoming*exp(-τ))
end

# A bracketed implicit temperature solve. The last Newton step propagates the
# tangent of real or complex-step controls through the converged root.
function edge_temperature(f,upper,guess)
    lo,hi = 0.0,real(upper)
    x = clamp(real(guess),hi*1e-8,hi)
    previous_x=previous_residual=NaN
    function exact_slope(x,residual)
        h=1e-8*max(1.0,x)
        (imag(f(complex(x,h)))-imag(residual))/h
    end
    for _ in 1:70
        residual = f(x)
        slope=(real(residual)-previous_residual)/(x-previous_x)
        if !isfinite(slope) || slope<=0
            slope=exact_slope(x,residual)
        end
        if (abs(real(residual)) < 2e-13*max(1.0,real(upper)) ||
                hi-lo <= 8eps(max(1.0,x))) && slope>0
            return residual isa Real ? x-real(residual)/slope : x-residual/exact_slope(x,residual)
        end
        if real(residual)>0
            hi=x
        else
            lo=x
        end
        next = x-real(residual)/slope
        previous_x=x;previous_residual=real(residual)
        x = isfinite(next) && lo<next<hi ? next : (lo+hi)/2
    end
    throw(ErrorException("implicit neutral ionization temperature did not converge at T=$x, bracket=($lo,$hi), residual=$(f(x))"))
end

# Incoming passing characteristics at the two mirror throats come from
# Maxwellian reservoirs. Outgoing characteristics leave the tube. This is
# the open-end version of the beta2 Lorentz parallel response.
function open_bootstrap(tube,species,Er;pitch_cells=12,energy_cells=12,open_circuit=false)
    ns,np=length(tube.arc_m),pitch_cells
    ds=tube.arc_m[2]-tube.arc_m[1]
    dξ=2/np
    ξ=[-1+(k-0.5)*dξ for k in 1:np]
    w=1 ./ tube.strength_T
    face=(w[1:end-1]+w[2:end])/2
    wb=[w[1];face;w[end]]
    energies=range(12/energy_cells;step=24/energy_cells,length=energy_cells)
    weights=sqrt.(energies).*exp.(-energies)
    weights./=sum(weights)
    currents=zeros(length(species))
    conductivity=zeros(length(species))
    max_residual=0.
    for (p,sp) in pairs(species),(ie,x) in pairs(energies)
        v=sqrt(2sp.temperature_J*x/sp.mass_kg)
        ν=sp.thermal_scattering_s_inv/x^1.5
        q=sp.charge_number*e_C
        force=sp.density_gradient_m_inv+(x-1.5)*sp.temperature_gradient_m_inv-q*Er/sp.temperature_J
        row,col,val=Int[],Int[],Float64[]
        entry(a,b,z)=(push!(row,a);push!(col,b);push!(val,z))
        # A unit uniform parallel electric field drives the second response
        # through the same reservoirs, scattering operator and quadrature.
        rhs=zeros(ns*np,open_circuit ? 2 : 1)
        for k in 1:np,j in 1:ns
            a=j+(k-1)*ns
            if j<ns
                stream=v*ξ[k]*face[j]/ds
                donor=stream>=0 ? a : a+1
                entry(a,donor,stream);entry(a+1,donor,-stream)
            end
            j==1 && ξ[k]<0 && entry(a,a,-v*ξ[k]*w[j]/ds)
            j==ns && ξ[k]>0 && entry(a,a,v*ξ[k]*w[j]/ds)
            if k<np
                b=a+ns
                width=(1-(-1+k*dξ)^2)/2
                mirror=width*v*(wb[j+1]-wb[j])/(ds*dξ)
                donor=mirror>=0 ? a : b
                entry(a,donor,mirror);entry(b,donor,-mirror)
                scatter=w[j]*ν*width/dξ^2
                entry(a,a,scatter);entry(a,b,-scatter);entry(b,a,-scatter);entry(b,b,scatter)
            end
            drift=-(ξ[k]^2*tube.geodesic_curvature_m_inv[j]+(1-ξ[k]^2)*
                tube.binormal_log_strength_m_inv[j]/2)*sqrt(tube.contravariant_metric[1,j])*
                w[j]*sp.mass_kg*v^2/q
            rhs[a,1]=-w[j]*drift*force
            open_circuit && (rhs[a,2]=w[j]*q*v*ξ[k]/sp.temperature_J)
        end
        mat=GK.sparse(row,col,val,ns*np,ns*np)
        h=mat\rhs
        residual=mat*h-rhs
        for col in axes(rhs,2)
            max_residual=max(max_residual,norm(view(residual,:,col))/max(norm(view(rhs,:,col)),floatmin(Float64)))
            current=weights[ie]*q*sp.density_m3*v*sum(w[j]*ξ[k]*h[j+(k-1)*ns,col]
                for j in 1:ns,k in 1:np)/(np*sum(w))
            if col==1
                currents[p]+=current
            else
                conductivity[p]+=current
            end
        end
    end
    result=(;current_A_m2=sum(currents),species_current_A_m2=currents,linear_residual=max_residual)
    open_circuit || return result
    all(x->isfinite(x)&&x>0,conductivity) && max_residual<1e-8 ||
        throw(DomainError((conductivity,max_residual),"open parallel circuit has no resolved dissipative response"))
    field=-sum(currents)/sum(conductivity)
    net=currents.+field.*conductivity
    scale=sum(abs,currents)+abs(field)*sum(conductivity)
    abs(sum(net))<=64eps()*scale || error("open parallel circuit current does not balance")
    circuit=(;model="uniform_parallel_field_zero_mean_current",parallel_field_V_m=field,
        pressure_current_A_m2=currents,species_conductivity_S_m=conductivity,
        species_current_A_m2=net,species_work_W_m3=field.*net,
        current_residual_A_m2=sum(net),linear_residual=max_residual)
    (;result...,open_circuit=circuit)
end

"""Passive D and T in the converged counter-streaming SOL.

Rates and sheath temperature use the existing common fuel mass. Each cell
mixes ions before removal. Ionization and CX put the incoming cold nucleus
in that mixture. CX exports a *hot* nucleus, recombination sends a cold one
upstream. The target returns the incident composition. Neither of these
internal neutral returns crosses the reserve boundary.

Eliminate the downstream cells first. At cell i the cold composition is
(1-b[i])*hot[i]+b[i]*gas. The ion composition then follows from the ratio
of the entering ion stream to (ionization+CX)*b[i]. This linear elimination
works even if the number of exchanges exceeds the incoming ion flux.
"""
function sol_isotope_transport(edge,ions,puff,d_gas)
    length(ions)==2 && all(x->isfinite(x) && real(x)>=0,ions) && real(sum(ions))>0 &&
        isfinite(puff) && real(puff)>=0 && 0<=real(d_gas)<=1 ||
        throw(DomainError((ions,puff,d_gas),"two-stream SOL requires directed isotope inlets"))
    c=edge.channels
    n=length(edge.flux)
    T=promote_type(eltype(edge.flux),eltype(ions),typeof(d_gas),typeof(puff))
    b=zeros(T,n)
    injected=zeros(T,n)
    survive=zeros(T,n)
    mix(a,total)=iszero(total) ? zero(T) : a/total
    b[n]=mix(puff,puff+edge.recycled)
    for i in n:-1:1
        upstream=i==1 ? sum(ions) : edge.flux[i-1]
        fresh=(c.ion[i]+c.cx[i])*b[i]
        injected[i]=fresh/(upstream+fresh)
        survive[i]=mix(c.survived[i],c.survived[i]+c.capture[i])
        i>1 && (b[i-1]=injected[i]+(1-injected[i])*survive[i]*b[i])
    end
    gas=T[d_gas,1-d_gas]
    h=T.(collect(ions))./sum(ions)
    hot=zeros(T,2,n)
    for i in 1:n
        h=(1-injected[i]).*h.+injected[i].*gas
        hot[:,i].=h
    end
    incident=edge.target_incident.*h
    recycled=edge.recycled.*h
    pumped=edge.pumped.*h
    # Keep last creation events separate, even for a second wall visit.
    incident_cold=puff+edge.recycled
    wall=mix(edge.recycled,incident_cold).*h
    feed=b[n].*gas
    recomb=zeros(T,2)
    ionized_wall=zeros(T,2);ionized_feed=zeros(T,2);ionized_recombined=zeros(T,2)
    cx_ions=zeros(T,2)
    cx_wall=zeros(T,2);cx_feed=zeros(T,2);cx_recombined=zeros(T,2)
    cold=zeros(T,2,n)
    for i in n:-1:1
        cold[:,i].=wall.+feed.+recomb
        ionized_wall.+=c.ion[i].*wall
        ionized_feed.+=c.ion[i].*feed
        ionized_recombined.+=c.ion[i].*recomb
        cx_ions.+=c.cx[i].*view(cold,:,i)
        cx_wall.+=c.cx[i].*wall
        cx_feed.+=c.cx[i].*feed
        cx_recombined.+=c.cx[i].*recomb
        wall.*=survive[i];feed.*=survive[i]
        f=mix(c.capture[i],c.survived[i]+c.capture[i])
        recomb.=survive[i].*recomb.+f.*view(hot,:,i)
    end
    cold_escape=edge.cold_escape.*(wall.+feed.+recomb)
    escape_wall=edge.cold_escape.*wall
    escape_feed=edge.cold_escape.*feed
    escape_recombined=edge.cold_escape.*recomb
    cx=hot*c.cx
    target_cx=hot*c.target_cx
    other_cx=hot*(c.cx.-c.target_cx)
    recombined=hot*c.capture
    ionized=ionized_wall.+ionized_feed.+ionized_recombined
    gas_in=puff.*gas
    upstream=collect(ions)
    hot_error=upstream.+ionized.+cx_ions.-cx.-recombined.-incident
    cold_error=gas_in.+recycled.+recombined.-ionized.-cx_ions.-cold_escape
    all(isfinite,hot) && all(isfinite,cold) && min(minimum(real,hot),minimum(real,cold))>=0 ||
        throw(DomainError("nonphysical SOL isotope transport"))
    (;upstream,gas_in,first_ion_fraction=hot[:,1],target_incident=incident,recycled,pumped,cold_escape,
        cx,target_cx,other_cx,ionized,ionized_wall,ionized_feed,ionized_recombined,cx_ions,
        cx_wall,cx_feed,cx_recombined,escape_wall,escape_feed,escape_recombined,
        recombined,hot_error,cold_error)
end

"""Counter-streaming cold neutrals and two-temperature SOL energy fluxes.

Number flux is in core-density units per second and power in keV times those
units. Cold CX removes an incoming cold atom and a hot ion as an escaping
fast neutral, leaving one cold ion. Ionization energy is carried to the wall.
"""
function solve_sol(Γup,Pe,Pi,puff,expansion,volume,area0,cells;recycling=0.88,
        connection_m=14.0,previous=nothing,maximum_iterations::Int=360,
        fuel_mass_kg=GK.MHD3D.M.DT_FUEL.effective_mass_kg,impurity_radiation=nothing,impurity_audit=nothing)
    cells>=3 && real(puff)>=0 && 0<=recycling<1 && min(real(Γup),real(Pe),real(Pi),real(expansion))>0 ||
        throw(ArgumentError("invalid two-stream SOL input"))
    maximum_iterations>0 || throw(ArgumentError("positive SOL iteration limit required"))
    T = promote_type(typeof(Γup),typeof(Pe),typeof(Pi),typeof(puff),typeof(expansion))
    unit_W = density_unit*volume*keV_J
    area = [area0*(1+(expansion-1)*((i-0.5)/cells)) for i in 1:cells]
    isfinite(fuel_mass_kg) && fuel_mass_kg>0 || throw(ArgumentError("positive sheath fuel mass required"))
    projectile_u=fuel_mass_kg/SI.SI_ATOMIC_MASS_KG
    u0 = sqrt(2e_C/fuel_mass_kg)
    ds = connection_m/cells
    te = previous===nothing ? fill(convert(T,1000Pe/(5Γup)),cells) : T.(previous.te)
    ti = previous===nothing ? fill(convert(T,1000Pi/(3Γup)),cells) : T.(previous.ti)
    flux = previous===nothing ? fill(convert(T,Γup),cells) : T.(previous.flux)
    neutral_in,columns = similar(te),similar(te)
    capture=similar(te)
    channels=(;capture,ion=similar(te),cx=similar(te),survived=similar(te),target_cx=similar(te))
    momentum_loss_N=similar(te)
    new_te,new_ti,new_flux = similar(te),similar(ti),similar(flux)
    line_cells=impurity_audit===nothing ? nothing : similar(te)
    for iteration in 1:maximum_iterations
        incoming = puff + recycling*last(flux)
        for i in cells:-1:1
            # The subsonic upstream flow reaches the Bohm speed at the target.
            mach = 0.45+0.55i/cells
            density = flux[i]*density_unit*volume/(area[i]*mach*bohm_sheath(te[i],ti[i];mass=fuel_mass_kg).sound_m_s)
            # Case A: photons escape. The recombined atom thermalizes at
            # the wall and re-enters the upstream neutral stream at 1 eV.
            rr=FusionConceptStage01.Physics.hydrogen_rr_m3_s(te[i]*e_C/SI.SI_BOLTZMANN_J_K)
            capture[i]=density^2*rr*ds*area[i]/(density_unit*volume)
            columns[i] = density*ds/u0
            neutral_in[i] = incoming
            incoming = neutral_reactions(te[i],ti[i],columns[i],incoming;fuel_mass_kg,ne_m3=density).survived+capture[i]
        end
        Γ,qe,qi = Γup,Pe,Pi
        capture_photons = capture_wall = zero(T)
        ionized = cx = radiated = cx_energy = wall_cx = target_cx = cx_sputtered = impurity_radiated = zero(T)
        for i in 1:cells
            # In this energy partition 0.5 Te of directed Bohm energy comes
            # from the electron pressure, and 0.5 Ti from the ion pressure.
            gamma = 2.5+bohm_sheath(te[i],ti[i];mass=fuel_mass_kg).drop_V/te[i]
            real(gamma)>0 || throw(DomainError(gamma,"electron-repelling sheath branch lost"))
            remaining=Γ-capture[i]
            real(remaining)>0 || throw(DomainError(remaining,"recombination exhausts incident ion stream"))
            reactions(temp) = neutral_reactions(temp,ti[i],columns[i],neutral_in[i];fuel_mass_kg,ne_m3=columns[i]*u0/ds)
            impurity_loss(temp,ion_flux)=impurity_radiation===nothing ? zero(temp) :
                impurity_radiation(i,temp,ti[i],ion_flux,area[i],ds,unit_W)
            function equation(temp)
                r = reactions(temp)
                (remaining+r.ion)*gamma*temp + 1.5capture[i]*temp + 13.6r.ion + 10.2r.exc +
                    1000impurity_loss(temp,remaining+r.ion) - 1000qe
            end
            Tout = edge_temperature(equation,1000qe/(gamma*remaining+1.5capture[i]),te[i])
            r = reactions(Tout)
            Γ = remaining+r.ion
            # Incoming cold atoms carry 1 eV; a hot CX neutral leaves at 1.5 Ti.
            Tiout = (1000qi+r.ion+r.cx)/(3Γ+1.5*(r.cx+capture[i]))
            # The imposed Mach profile determines the upstream thrust
            # required to replace directed momentum lost to neutrals.
            velocity=(0.45+0.55i/cells)*bohm_sheath(Tout,Tiout;mass=fuel_mass_kg).sound_m_s
            momentum_loss_N[i]=fuel_mass_kg*velocity*(r.cx+capture[i])*density_unit*volume
            capture_photons += (0.0136+0.0015Tout)*capture[i]
            capture_wall += (0.0015Tiout-0.001)*capture[i]
            qe,qi = Γ*gamma*Tout/1000, 3Γ*Tiout/1000
            new_te[i],new_ti[i],new_flux[i] = Tout,Tiout,Γ
            radiation = 0.0102r.exc
            impurity = impurity_loss(Tout,Γ)
            line_cells===nothing || (line_cells[i]=impurity)
            hot = 0.0015Tiout*r.cx
            ionized += r.ion
            cx += r.cx
            radiated += radiation+impurity
            impurity_radiated += impurity
            cx_energy += hot
            # Isotropic fast neutrals see the target disk under this solid angle.
            distance = (cells-i+0.5)*ds
            view_factor = (1-distance/sqrt(distance^2+area0*expansion/π))/2
            wall_cx += view_factor*hot
            target_cx += view_factor*r.cx
            channels.ion[i]=r.ion;channels.cx[i]=r.cx
            channels.target_cx[i]=view_factor*r.cx;channels.survived[i]=r.survived
            cx_sputtered += view_factor*r.cx*tungsten_yield(1.5Tiout;projectile_u)
        end
        mismatch(a,b) = maximum(abs,real.((a.-b)./(abs.(real.(b)).+1e-8)))
        residual = max(mismatch(new_te,te),mismatch(new_ti,ti),mismatch(new_flux,flux))
        if residual<5e-11
            if impurity_audit!==nothing
                # The electron equation used the incoming iterate of Ti.
                # Check its actual debit and the simultaneously returned state.
                for i in 1:cells
                    impurity_audit(i,new_te[i],ti[i],new_ti[i],new_flux[i],area[i],ds,unit_W,line_cells[i])
                end
            end
            sh = bohm_sheath(last(new_te),last(new_ti);mass=fuel_mass_kg)
            impact = sh.sputtering_impact_eV
            ion_sputtered = Γ*tungsten_yield(impact;projectile_u)
            sputtered = ion_sputtered+cx_sputtered
            surface_work = 0.00868sputtered
            # Upon recombination the target returns an energetic neutral. Both
            # pumped and recycled exhaust carry this kinetic energy away.
            sheath_heat = Γ*(sh.electron_impact_eV+sh.ion_impact_heat_eV)/1000
            target_heat = sheath_heat + 0.0136Γ + wall_cx - surface_work - 0.001Γ
            target_heat += capture_wall
            radiated += capture_photons
            thrust=fuel_mass_kg*Γ*density_unit*volume*sh.sound_m_s
            neutral_inlet = puff+recycling*Γ
            number_error = Γup+puff - ((1-recycling)*Γ + incoming + cx)
            power_in = Pe+Pi+0.0136Γup+0.001puff
            power_out = target_heat + surface_work + radiated + (cx_energy-wall_cx) +
                0.001*((1-recycling)*Γ+incoming)
            return (;channels,te=copy(new_te),ti=copy(new_ti),flux=copy(new_flux),
                neutral_density_m3=neutral_in.*(density_unit*volume/u0)./area,
                target_eV=last(new_te),ion_target_eV=last(new_ti),drop_V=sh.drop_V,impact_eV=impact,
                yield=tungsten_yield(impact;projectile_u),ion_sputtered,cx_sputtered,sputtered,target_heat,q_target_MW_m2=target_heat*unit_W/(1e6*area0*expansion),
                recombined=sum(capture),capture_photons,capture_wall,momentum_loss_N,
                momentum_transmission=2thrust/(2thrust+sum(momentum_loss_N)),
                ionized,cx,cx_energy,wall_cx,target_cx,radiated,impurity_radiated,surface_work,pumped=(1-recycling)*Γ,recycled=recycling*Γ,target_incident=Γ,
                cold_escape=incoming,neutral_inlet,number_error,power_in,power_out,iteration,residual)
        end
        # Source iteration relaxes the recycling boundary and the local opacity together.
        damp = 0.38
        @. te += damp*(new_te-te)
        @. ti += damp*(new_ti-ti)
        @. flux += damp*(new_flux-flux)
    end
    throw(ErrorException("two-stream SOL boundary iteration did not converge"))
end
