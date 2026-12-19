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

function atomic_coefficients(Te,Ti;fuel_mass_kg=GK.MHD3D.M.DT_FUEL.effective_mass_kg)
    u = 13.6/Te
    ionize = 2.91e-14*u^0.39*exp(-u)/(0.232+u)
    excite = 4.59e-14*exp(-10.2/Te)/(1+sqrt(Te/8.6173))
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
function open_bootstrap(tube,species,Er;pitch_cells=12,energy_cells=12)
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
    max_residual=0.
    for (p,sp) in pairs(species),(ie,x) in pairs(energies)
        v=sqrt(2sp.temperature_J*x/sp.mass_kg)
        ν=sp.thermal_scattering_s_inv/x^1.5
        q=sp.charge_number*e_C
        force=sp.density_gradient_m_inv+(x-1.5)*sp.temperature_gradient_m_inv-q*Er/sp.temperature_J
        row,col,val=Int[],Int[],Float64[]
        entry(a,b,z)=(push!(row,a);push!(col,b);push!(val,z))
        rhs=zeros(ns*np)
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
            rhs[a]=-w[j]*drift*force
        end
        mat=GK.sparse(row,col,val,ns*np,ns*np)
        h=mat\rhs
        max_residual=max(max_residual,norm(mat*h-rhs)/max(norm(rhs),floatmin(Float64)))
        currents[p]+=weights[ie]*q*sp.density_m3*v*sum(w[j]*ξ[k]*h[j+(k-1)*ns]
            for j in 1:ns,k in 1:np)/(np*sum(w))
    end
    (;current_A_m2=sum(currents),species_current_A_m2=currents,linear_residual=max_residual)
end

"""Counter-streaming cold neutrals and two-temperature SOL energy fluxes.

Number flux is in core-density units per second and power in keV times those
units. Cold CX removes an incoming cold atom and a hot ion as an escaping
fast neutral, leaving one cold ion. Ionization energy is carried to the wall.
"""
function solve_sol(Γup,Pe,Pi,puff,expansion,volume,area0,cells;recycling=0.88,
        connection_m=14.0,previous=nothing,maximum_iterations::Int=360,
        fuel_mass_kg=GK.MHD3D.M.DT_FUEL.effective_mass_kg,impurity_radiation=nothing)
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
    new_te,new_ti,new_flux = similar(te),similar(ti),similar(flux)
    for iteration in 1:maximum_iterations
        incoming = puff + recycling*last(flux)
        for i in cells:-1:1
            # The subsonic upstream flow reaches the Bohm speed at the target.
            mach = 0.45+0.55i/cells
            density = flux[i]*density_unit*volume/(area[i]*mach*bohm_sheath(te[i],ti[i];mass=fuel_mass_kg).sound_m_s)
            columns[i] = density*ds/u0
            neutral_in[i] = incoming
            incoming = neutral_reactions(te[i],ti[i],columns[i],incoming;fuel_mass_kg).survived
        end
        Γ,qe,qi = Γup,Pe,Pi
        ionized = cx = radiated = cx_energy = wall_cx = cx_sputtered = impurity_radiated = zero(T)
        for i in 1:cells
            # In this energy partition 0.5 Te of directed Bohm energy comes
            # from the electron pressure, and 0.5 Ti from the ion pressure.
            gamma = 2.5+bohm_sheath(te[i],ti[i];mass=fuel_mass_kg).drop_V/te[i]
            real(gamma)>0 || throw(DomainError(gamma,"electron-repelling sheath branch lost"))
            reactions(temp) = neutral_reactions(temp,ti[i],columns[i],neutral_in[i];fuel_mass_kg)
            impurity_loss(temp,ion_flux)=impurity_radiation===nothing ? zero(temp) :
                impurity_radiation(i,temp,ti[i],ion_flux,area[i],ds,unit_W)
            function equation(temp)
                r = reactions(temp)
                (Γ+r.ion)*gamma*temp + 13.6r.ion + 10.2r.exc + 1000impurity_loss(temp,Γ+r.ion) - 1000qe
            end
            Tout = edge_temperature(equation,1000qe/(gamma*Γ),te[i])
            r = reactions(Tout)
            Γ += r.ion
            # Incoming cold atoms carry 1 eV; a hot CX neutral leaves at 1.5 Ti.
            Tiout = (1000qi+r.ion+r.cx)/(3Γ+1.5r.cx)
            qe,qi = Γ*gamma*Tout/1000, 3Γ*Tiout/1000
            new_te[i],new_ti[i],new_flux[i] = Tout,Tiout,Γ
            radiation = 0.0102r.exc
            impurity = impurity_loss(Tout,Γ)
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
            cx_sputtered += view_factor*r.cx*tungsten_yield(1.5Tiout;projectile_u)
        end
        mismatch(a,b) = maximum(abs,real.((a.-b)./(abs.(real.(b)).+1e-8)))
        residual = max(mismatch(new_te,te),mismatch(new_ti,ti),mismatch(new_flux,flux))
        if residual<5e-11
            sh = bohm_sheath(last(new_te),last(new_ti);mass=fuel_mass_kg)
            impact = sh.sputtering_impact_eV
            ion_sputtered = Γ*tungsten_yield(impact;projectile_u)
            sputtered = ion_sputtered+cx_sputtered
            surface_work = 0.00868sputtered
            # Upon recombination the target returns an energetic neutral. Both
            # pumped and recycled exhaust carry this kinetic energy away.
            sheath_heat = Γ*(sh.electron_impact_eV+sh.ion_impact_heat_eV)/1000
            target_heat = sheath_heat + 0.0136Γ + wall_cx - surface_work - 0.001Γ
            neutral_inlet = puff+recycling*Γ
            number_error = Γup+puff - ((1-recycling)*Γ + incoming + cx)
            power_in = Pe+Pi+0.0136Γup+0.001puff
            power_out = target_heat + surface_work + radiated + (cx_energy-wall_cx) +
                0.001*((1-recycling)*Γ+incoming)
            return (;te=copy(new_te),ti=copy(new_ti),flux=copy(new_flux),
                neutral_density_m3=neutral_in.*(density_unit*volume/u0)./area,
                target_eV=last(new_te),ion_target_eV=last(new_ti),drop_V=sh.drop_V,impact_eV=impact,
                yield=tungsten_yield(impact;projectile_u),ion_sputtered,cx_sputtered,sputtered,target_heat,q_target_MW_m2=target_heat*unit_W/(1e6*area0*expansion),
                ionized,cx,cx_energy,wall_cx,radiated,impurity_radiated,surface_work,pumped=(1-recycling)*Γ,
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
