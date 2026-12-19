# Shared shell and Maxwellian collision closures. All argument values are in SI.
const _PLASMA_SHELL_RATES = (:shell_thermal_conductance, :shell_outer_loss,
    :plasma_spitzer_exchange, :plasma_minimum_coulomb_log, :energetic_ion_electron_heating, :energetic_ion_ion_heating,
    :energetic_ion_downscatter, :optically_thin_impurity_lines, :density_impurity_lines, :shell_inventory_relaxation_flux,
    :shear_suppressed_diffusivity, :shell_reversal_diagnostic, :shell_boltzmann_transmission,
    :shell_toroidal_diagnostic, :shell_toroidal_3d_diagnostic, :shell_toroidal_vacuum_diagnostic,:shell_ray_peak,:critical_gradient_diffusivity,:shell_q_profile,
    :shell_recycled_sol,:shell_recycled_loss,:shell_reactive_sol, :shell_reactive_loss, :shell_density_sol, :shell_sol_fraction, :shell_sol_state_for_fraction, :shell_hydrogen_sol, :shell_hydrogen_loss, :shell_synchrotron, :shell_gas_dynamic_collisionality, :shell_spitzer_heating,
    :shell_pitch_scattering_loss, :shell_pitch_scattering_collisionality, :shell_checked_fraction, :shell_periodic_envelope, :shell_coaxial_inductance, :shell_coaxial_gradient, :shell_buffer_discharge,
    :shell_adiabatic_gradient, :shell_pulse_mean, :shell_cycle_duty, :shell_neutral_ion_frequency, :shell_neutral_cx_frequency,
    :shell_electron_neoclassical_diffusivity, :shell_sudo_density_ratio, :shell_mercier_minimum,
    :magnet_nb3sn_critical_density, :magnet_rebco_critical_density,
    :shell_normalized_log_gradient, :shell_magnetic_shear,:shell_ion_collisionality)

function nb3sn_critical_density(field,temperature,Tc,Bc,pinning)
    t=temperature/Tc
    t>=1 && return 0.0
    scale=1-t^1.52
    b=field/(Bc*scale)
    b>=1 && return 0.0
    pinning*scale*(1-t^2)*sqrt(b)*(1-b)^2/field
end

rebco_critical_density(field,temperature,jref,Bref,exponent,Tref,Tscale)=
    jref*(field/Bref)^(-exponent)*exp(-(temperature-Tref)/Tscale)

# Maxwellian H I electron-impact ionization, Voronov (1997), Table 1.
# The same H fit is used for D and T. This only describes the mobile
# population in the outer cell, not a molecular or excited-state model.
function shell_neutral_ion_frequency(temperature_K,density_m3,Tmin,Tmax,nmin,nmax)
    Te=last(temperature_K)*SI_BOLTZMANN_J_K/SI_ELEMENTARY_CHARGE_C
    ne=last(density_m3)
    all(isfinite,(Te,ne,Tmin,Tmax,nmin,nmax)) && 0<Tmin<=last(temperature_K)<=Tmax &&
        1<=Te<=2e4 && 0<nmin<=ne<=nmax ||
        throw(DomainError((Te,ne),"outer neutral ionization outside declared domain"))
    u=13.6/Te
    ne*2.91e-14*u^0.39*exp(-u)/(.232+u)
end

function shell_neutral_cx_frequency(T,n,mass)
    energy=1.5SI_BOLTZMANN_J_K*last(T)
    isfinite(last(n)) && last(n)>=0 && isfinite(mass) && mass>0 ||
        throw(DomainError((last(n),mass),"invalid outer charge-exchange donor"))
    sigma=hydrogen_resonant_cx_cross_section_m2(energy/(1e3SI_ELEMENTARY_CHARGE_C*mass))
    last(n)*sigma*sqrt(2energy/(mass*1.66053906660e-27))
end

function _plasma_shell_rate_signature(op)
    op == :shell_neutral_cx_frequency && return (("K","1/m^3","1"),(:cells,:cells,:global),"1/s",:scalar,0)
    op == :shell_neutral_ion_frequency && return (("K","1/m^3","K","K","1/m^3","1/m^3"),
        (:cells,:cells,:global,:global,:global,:global),"1/s",:scalar,0)
    op==:shell_normalized_log_gradient &&
        return (("1","m","m"),(:cells,:cells,:global),"1",:cells,1)
    op==:shell_magnetic_shear && return (("1","m"),(:cells,:cells),"1",:cells,1)
    op == :magnet_nb3sn_critical_density &&
        return (("T","K","K","T","A*T/m^2","1"),ntuple(_->:global,6),"A/m^2",:scalar,0)
    op == :magnet_rebco_critical_density &&
        return (("T","K","A/m^2","T","1","K","K","1"),ntuple(_->:global,8),"A/m^2",:scalar,0)
    op == :shell_electron_neoclassical_diffusivity &&
        return (("K","1/m^3","1","T","1","m","V/m","m","m","1"),
            (:cells,:cells,:scalar_or_cells,:cells,:cells,:cells,:cells,:cells,:global,:global),"m^2/s",:cells,1)
    op == :shell_sudo_density_ratio &&
        return (("1/m^3","W","T","m","m"),ntuple(_->:global,5),"1",:scalar,0)
    op == :shell_mercier_minimum &&
        return (("Pa","m","1","m/Pa","m^2/Pa^2","Pa/m","Pa/m"),ntuple(_->:cells,7),"1",:scalar,0)
    op == :shell_periodic_envelope && return (("s","s"),(:global,:global),"1",:scalar,0)
    op == :shell_cycle_duty && return (ntuple(_->"s",5),ntuple(_->:global,5),"1",:scalar,0)
    op == :shell_adiabatic_gradient && return (("m","m"),(:global,:global),"1/m",:scalar,0)
    op == :shell_pulse_mean && return (("s","s","s"),ntuple(_->:global,3),"1",:scalar,0)
    op == :shell_buffer_discharge && return (("J","W","s","s"),ntuple(_->:global,4),"W",:scalar,0)
    op == :shell_coaxial_gradient && return (("m","m","H"),(:global,:global,:global),"H/m",:scalar,0)
    op == :shell_coaxial_inductance && return (("m","m","H"),(:global,:global,:global),"H",:scalar,0)
    op == :shell_checked_fraction && return (("1",),(:global,),"1",:scalar,0)
    op == :shell_synchrotron &&
        return (("K","1/m^3","m^3","m","m","1","T","1"),
            (:cells,:cells,:cells,ntuple(_->:global,5)...),"W/m^3",:cells,1)
    op in (:shell_gas_dynamic_collisionality,:shell_pitch_scattering_collisionality) &&
        return (("K","1/m^3","kg","1","1","m","1"),
            (:cells,:cells,:global,:global,:cells,:cells,:cells),"1",:scalar,0)
    op == :shell_pitch_scattering_loss &&
        return (("K","1/m^3","kg","1","1","1","K"),
            (:cells,:cells,:global,:global,:cells,:cells,:global),"1/s",:cells,1)
    op == :shell_spitzer_heating &&
        return (("K","K","1/m^3","1/m^3","kg","1","A/m^2"),
            (:cells,:cells,:cells,:cells,:global,:scalar_or_cells,:cells),"W/m^3",:cells,1)
    op == :shell_boltzmann_transmission && return (("1",),(:cells,),"1",:cells,1)
    op == :shell_ray_peak && return (("W/m^3","m^3","1/m^2"),(:cells,:cells,:coefficient_vector),"W/m^2",:scalar,0)
    if op in (:shell_recycled_sol,:shell_recycled_loss,:shell_reactive_sol,:shell_reactive_loss,:shell_density_sol,:shell_sol_fraction,:shell_sol_state_for_fraction,:shell_hydrogen_sol,:shell_hydrogen_loss)
        units=("1/m^3","W","m","m^2","m^2","1","1/m^3","m^2","1","kg",
            "W/(m K)","K","1","1","K","W*m^3","m^2")
        locations=(:scalar_or_cells,ntuple(_->:global,13)...,:table,:table,:global)
        op==:shell_density_sol && return ((units...,"1/m^3"),(locations...,:table),"1",:scalar,0)
        if op in (:shell_recycled_sol,:shell_recycled_loss)
            return ((units...,"K","K","1/m^3","1/m^3","1/m^3","m^3/s","1","1/m^3","1/s","1","1"),
                (locations...,ntuple(_->:global,7)...,:table,:global,:global,:global),"1",:scalar,0)
        end
        if op in (:shell_reactive_sol,:shell_reactive_loss)
            return ((units...,"K","K","1/m^3","1/m^3","1/m^3","m^3/s","1","1/m^3"),
                (locations...,ntuple(_->:global,7)...,:table),"1",:scalar,0)
        end
        if op in (:shell_hydrogen_sol,:shell_hydrogen_loss)
            return ((units...,"K","K","1/m^3","1/m^3","1/m^3","m^3/s","1"),
                (locations...,ntuple(_->:global,7)...),"1",:scalar,0)
        end
        return op==:shell_sol_fraction ? (units,locations,"1",:scalar,0) :
            ((units...,"1"),(locations...,:global),"1",:scalar,0)
    end
    op == :shell_q_profile && return (("Pa","m","m^3","T","m","m","1","1","A","1"),
        (:cells,:cells,:cells,ntuple(_->:global,7)...),"1",:cells,1)
    op == :shell_reversal_diagnostic &&
        return (("Pa","m","1/m^3","K","m","Wb","T","m","kg","1"),
            (:cells,:cells,:cells,:cells,:global,:global,:global,:global,:global,:global),"T",:scalar,10)
    op == :shell_toroidal_vacuum_diagnostic && return (("Pa","m","T","m","1","1","1","m","1","1/m","1"),
        (:cells,:cells,:global,:global,:global,:global,:cells,:cells,:cells,:cells,:cells),"1",:scalar,0)
    if op in (:shell_toroidal_diagnostic,:shell_toroidal_3d_diagnostic)
        extra=op==:shell_toroidal_3d_diagnostic ? ("m","1","A","m") : ()
        return (("Pa","m","m^3","T","m","m","1","1","A","1","1","1",extra...),
            (:cells,:cells,:cells,ntuple(_->:global,9)...,ntuple(_->:table,length(extra))...),"1",:scalar,7)
    end
    op == :shell_thermal_conductance &&
        return (("W/(m K)", "1/m", "1/m"), (:cells,:faces,:faces), "W/K", :faces, 2)
    op == :shell_outer_loss &&
        return (("W/(m K)", "K", "m^3", "1/m", "K"), (:cells,:cells,:cells,:global,:global), "W/m^3", :cells, 1)
    op == :energetic_ion_downscatter &&
        return (("W/m^3", "W/m^3", "J", "J"), (:cells,:cells,:global,:global), "W/m^3", :cells, 1)
    op == :density_impurity_lines &&
        return (("K","1/m^3","1/m^3","K","W*m^3","1/m^3"),
            (:cells,:cells,:cells,:table,:table,:table),"W/m^3",:cells,1)
    op == :optically_thin_impurity_lines &&
        return (("K", "1/m^3", "1/m^3", "K", "W*m^3"),
            (:cells,:cells,:cells,:table,:table), "W/m^3", :cells, 1)
    op == :shell_inventory_relaxation_flux &&
        return (("J/m^3", "m^3", "1", "s"), (:cells,:cells,:cells,:global), "W", :faces, 0)
    base = ("K","K","1/m^3","1/m^3","kg","1")
    locations = (:cells,:cells,:cells,:cells,:global,:global)
    if op == :critical_gradient_diffusivity
        return ((base...,"T","m^2/s","1/s","m","1","Pa","m","1","1","1","1"),
            (locations...,:scalar_or_cells,:cells,:scalar_or_cells,:cells,:cells,:cells,
                :global,:global,:global,:global,:global),"m^2/s",:cells,1)
    end
    if op == :plasma_spitzer_exchange
        return (base, (locations[1:5]...,:scalar_or_cells), "W/m^3", :cells, 1)
    end
    if op == :plasma_minimum_coulomb_log
        return (base, (locations[1:5]...,:scalar_or_cells), "1", :scalar, 6)
    end
    op==:shell_ion_collisionality && return ((base...,"1/m"),(locations...,:global),"1",:cells,1)
    if op == :shear_suppressed_diffusivity
        return ((base...,"T","m^2/s","1/s","1/m"),
            (locations...,:scalar_or_cells,:cells,:scalar_or_cells,:global), "m^2/s", :cells, 1)
    end
    ((base...,"J/m^3","J","kg","1"), (locations[1:5]...,:scalar_or_cells,:cells,:global,:global,:global), "W/m^3", :cells, 1)
end

function _plasma_shell_rate_type(node,args,context)
    units, locations, output, location, shape_index = _plasma_shell_rate_signature(node.op)
    length(args)==length(units) || throw(ArgumentError("$context has wrong argument count"))
    shapes = map(zip(args,units,locations)) do (arg,unit,loc)
        unit_compatible(arg.physical.unit,parse_si_unit(unit)) ||
            throw(ArgumentError("$context expected $unit"))
        shape=arg.physical.shape
        if loc in (:table,:coefficient_vector)
            minimum_entries=loc==:table ? 2 : 1
            shape.location==:global && length(shape.component_extents)==1 && only(shape.component_extents)>=minimum_entries ||
                throw(DimensionMismatch("$context needs a global vector with at least $minimum_entries entries"))
        elseif loc==:global || (loc==:scalar_or_cells && shape.location==:global)
            _coupled_global_scalar(arg,unit,context)
        else
            _shell_ast_field(arg,loc==:scalar_or_cells ? :cells : loc,(),context)
        end
        shape
    end
    if node.op in (:shell_density_sol,:density_impurity_lines,:shell_recycled_sol,:shell_recycled_loss,:shell_reactive_sol,:shell_reactive_loss)
        t,l,n=node.op==:density_impurity_lines ? (4,5,6) : (15,16,node.op==:shell_density_sol ? 18 : 25)
        count(i)=only(shapes[i].component_extents)
        count(l)==count(t)*count(n) || throw(DimensionMismatch("$context needs one coefficient per density and temperature"))
    end
    cell = first(shapes)
    all(s->s.location!=:cells || s==cell,shapes) ||
        throw(DimensionMismatch("$context needs identical cell grids"))
    all(s->s.location!=:faces || (s.space==cell.space && only(s.spatial_extents)==only(cell.spatial_extents)+1),shapes) ||
        throw(DimensionMismatch("$context needs matching face and cell grids"))
    unit = parse_si_unit(node.unit)
    unit_compatible(unit,parse_si_unit(output)) && node.shape==location ||
        throw(ArgumentError("$context has wrong output type"))
    shape=location==:scalar ? FieldShape() : shape_index==0 ? FieldShape(;space=cell.space,location=:faces,spatial=(only(cell.spatial_extents)+1,)) :
        shapes[shape_index]
    TypeSpec(node.unit,node.shape,TypedPhysicalType(unit,shape))
end

function _plasma_shell_rate(node,args)
    units, _, output, _, _ = _plasma_shell_rate_signature(node.op)
    a = map(zip(args,units)) do (arg,unit)
        _spatial_convert(arg.value,arg.type.unit,parse_si_unit(unit))
    end
    rate = if node.op == :shell_electron_neoclassical_diffusivity
        broadcast(neoclassical_electron_diffusivity,a...)
    elseif node.op == :shell_sudo_density_ratio
        sudo_density_ratio(a...)
    elseif node.op == :shell_mercier_minimum
        local_mercier_minimum(a...)
    elseif node.op == :shell_neutral_cx_frequency
        shell_neutral_cx_frequency(a...)
    elseif node.op == :shell_neutral_ion_frequency
        shell_neutral_ion_frequency(a...)
    elseif node.op == :shell_cycle_duty
        time,t1,t2,t3,period=a
        all(isfinite,a) && 0<=time && 0<t1<t2<t3<period ||
            throw(DomainError(a,"nonmonotone RF phase clock"))
        t=mod(time,period)
        t<t1 ? t/t1 : t<t2 ? one(t) : t<t3 ? (t3-t)/(t3-t2) : zero(t)
    elseif node.op == :shell_periodic_envelope
        time,period=a
        isfinite(time) && isfinite(period) && period>0 || throw(DomainError(period,"pulse period must be positive"))
        sinpi(mod(time,period)/period)^2
    elseif node.op == :shell_adiabatic_gradient
        # U * V^(γ-1) is constant for a monatomic adiabatic step.
        # In a cylinder V ∝ r². Divide the exact expansion work by
        # the terminal energy and signed displacement for both species.
        r,dr=a
        r>0 && r-dr>0 || throw(DomainError(r,"nonpositive plasma radius"))
        iszero(dr) ? (4/3)/r : expm1((4/3)*log1p(dr/(r-dr)))/dr
    elseif node.op == :shell_pulse_mean
        t,period,dt=a
        all(isfinite,a) && 0<=dt<=t && period>0 || throw(DomainError(a,"invalid pulse interval"))
        h=dt/period
        z=abs2(π*h)
        small=h<1e-3 ? z*evalpoly(z,(1/6,-1/120,1/5040,-1/362880)) : 1-sinc(h)
        small/2+sinc(h)*sinpi(mod(t-dt/2,period)/period)^2
    elseif node.op == :shell_buffer_discharge
        # Mean discharge under a constant step-average charging power.
        # Integrate the exponential, resolving even dt ≪ relaxation time.
        initial,charge,dt,tau=a
        dt>=0 && tau>0 && all(isfinite,a) || throw(DomainError(a,"invalid buffer clock or input"))
        h=dt/tau
        g=iszero(h) ? 1. : -expm1(-h)/h
        fresh=h<1e-4 ? h*evalpoly(h,(1/2,-1/6,1/24,-1/120,1/720)) : 1-g
        g*(initial/tau)+fresh*charge
    elseif node.op == :shell_coaxial_gradient
        r,dr,K=a
        r>0 && r-dr>0 && K>0 || throw(DomainError(r,"nonpositive coaxial radius or inductance scale"))
        iszero(dr) ? -K/r : -K*log1p(dr/(r-dr))/dr
    elseif node.op == :shell_coaxial_inductance
        coaxial_inductance(a...)
    elseif node.op == :shell_checked_fraction
        fraction=only(a)
        isfinite(fraction) && 0<=fraction<=1 || throw(DomainError(fraction,"heat partition must be in [0,1]"))
        fraction
    elseif node.op == :shell_synchrotron
        shell_synchrotron(a...)
    elseif node.op == :shell_gas_dynamic_collisionality
        shell_gas_dynamic_collisionality(a...)
    elseif node.op == :shell_pitch_scattering_collisionality
        shell_gas_dynamic_collisionality(a...;reduce=maximum)
    elseif node.op == :shell_pitch_scattering_loss
        shell_pitch_scattering_loss(a...)
    elseif node.op == :magnet_nb3sn_critical_density
        nb3sn_critical_density(a[1:5]...)*a[6]
    elseif node.op == :magnet_rebco_critical_density
        rebco_critical_density(a[1:7]...)*a[8]
    elseif node.op == :shell_normalized_log_gradient
        profile,r,major=a
        -2major.*r.*radial_profile_derivative(log.(profile),r.^2)
    elseif node.op == :shell_magnetic_shear
        q,r=a
        r.*radial_profile_derivative(q,r)./q
    elseif node.op == :shell_q_profile
        toroidal_surface_profile(a...).q
    elseif node.op == :shell_ray_peak
        density,volumes,response=a
        all(>=(0),density) && all(>(0),volumes) && all(>=(0),response) ||
            throw(DomainError(density,"neutron ray peak needs nonnegative sources and response"))
        panel_map=reshape(response,length(volumes),:)
        maximum(transpose(panel_map)*(density.*volumes))
    elseif node.op == :shell_boltzmann_transmission
        all(x->isfinite(x) && x<=0,only(a)) || throw(ArgumentError("barrier exponent must be nonpositive"))
        exp.(only(a))
    elseif node.op == :shell_thermal_conductance
        k, left, right = a
        all(>(0),k) && all(>(0),left[2:end-1]) && all(>(0),right[2:end-1]) ||
            throw(ArgumentError("internal shell conductance needs positive conductivity and metric resistance"))
        [0.0; _shell_internal_conductance(k,left,right); 0.0]
    elseif node.op == :shell_outer_loss
        k, temperature, volume, resistance, exterior = a
        resistance>0 && all(>(0),volume) && k[end]>0 ||
            throw(ArgumentError("open shell conduction needs positive metric resistance, volume and conductivity"))
        result=zeros(length(k))
        result[end]=k[end]*(temperature[end]-exterior)/(volume[end]*resistance)
        result
    elseif node.op == :energetic_ion_downscatter
        _energetic_ion_downscatter(a...)
    elseif node.op == :density_impurity_lines
        _density_impurity_lines(a...)
    elseif node.op == :optically_thin_impurity_lines
        _optically_thin_impurity_lines(a...)
    elseif node.op == :shell_inventory_relaxation_flux
        _shell_inventory_relaxation_flux(a...)
    else
        te,ti,ne,ni,mi,z=a[1:6]
        all(x->all(isfinite,x) && all(>(0),x),(te,ti,ne,ni,z)) && mi>_LAW_PARTICLE_ME_KG ||
            throw(ArgumentError("Maxwellian collisions need positive temperatures, densities and ion mass/charge"))
        if node.op == :plasma_spitzer_exchange
            broadcast((Te,Ti,Ne,Ni,Z)->_plasma_spitzer_exchange(Te,Ti,Ne,Ni,mi,Z).power_density,te,ti,ne,ni,z)
        elseif node.op == :plasma_minimum_coulomb_log
            minimum(broadcast((Te,Ti,Ne,Z)->_plasma_coulomb_log(Te,Ti,Ne,mi,Z).log_lambda,te,ti,ne,z))
        elseif node.op == :shell_spitzer_heating
            j=a[7]
            broadcast(te,ti,ne,ni,z,j) do Te,Ti,Ne,Ni,Z,current
                log=_plasma_coulomb_log(Te,Ti,Ne,mi,Z)
                5.2e-5*(Ni*Z^2/Ne)*log.log_lambda/log.electron_eV^1.5*current^2
            end
        elseif node.op == :shell_ion_collisionality
            rate_per_speed=a[7]
            broadcast(te,ti,ne,ni,z) do Te,Ti,Ne,Ni,Z
                _shell_ion_scattering(Te,Ti,Ne,Ni,mi,Z)/(rate_per_speed*sqrt(_LAW_PARTICLE_KB_J_K*(Te+Ti)/mi))
            end
        elseif node.op == :shear_suppressed_diffusivity
            _shell_classical_shear_diffusivity(a...)
        elseif node.op == :critical_gradient_diffusivity
            _critical_gradient_diffusivity(a...)
        else
            inventory,energy,mass,charge=a[7:10]
            broadcast(inventory,te,ti,ne,ni,z) do u,Te,Ti,Ne,Ni,Z
                _energetic_ion_power(u,energy,mass,charge,Te,Ti,Ne,Ni,mi,Z,
                    node.op==:energetic_ion_electron_heating)
            end
        end
    end
    rate .* unit_conversion_factor(parse_si_unit(output),parse_si_unit(node.unit))
end

# Albajar et al. (2001), Eqs. 12–15, and Fidone et al. (2001).
# Match the shell peak-to-volume-mean ratios to the parabolic profile family.
function shell_synchrotron(temperature,density,volume,R,a,k,B,Rw)
    all(x->all(isfinite,x) && all(>(0),x),(temperature,density,volume,R,a,k,B)) && 0<=Rw<1 ||
        throw(DomainError(Rw,"invalid synchrotron geometry, plasma or wall reflectivity"))
    Te=temperature.*(_LAW_PARTICLE_KB_J_K/(1000*_LAW_PARTICLE_E_CHARGE_C))
    T=maximum(Te)
    n=maximum(density)*1e-20
    V=sum(volume)
    alpha_n=max(0.0,n/(dot(volume,density)*1e-20/V)-1)
    alpha_T=max(0.0,T/(dot(volume,Te)/V)-1)
    beta_T=2.0
    profile=(alpha_n+3.87alpha_T+1.46)^(-0.79)*(1.98+alpha_T)^1.36*
        beta_T^2.14*(beta_T^1.53+1.87alpha_T-0.16)^(-1.33)
    aspect=0.93*(1+0.85exp(-0.82R/a))
    opacity=6.04e3*a*n/B
    absorbed=1-Rw
    correction=absorbed^0.62/(1+0.12*T/opacity^0.41*absorbed^0.41)^1.51
    power=3.84e-2*correction*R*a^1.38*k^0.79*B^2.62*n^0.38*T*(16+T)^2.61*profile*aspect
    weights=density.*Te.*(16 .+ Te).^2.61
    power.*weights./dot(weights,volume)
end

function thermal_ion_pitch_frequency(Ti,ni,mass,charge)
    kb,e,eps0=_LAW_PARTICLE_KB_J_K,_LAW_PARTICLE_E_CHARGE_C,_LAW_PARTICLE_EPS0_F_M
    energy=kb*Ti
    all(isfinite,(energy,ni,mass,charge)) && min(energy,ni,mass,charge)>0 ||
        throw(DomainError((Ti,ni,mass,charge),"invalid thermal ion collision inputs"))
    log_ii=23-log(charge^3*sqrt(2ni/1e6)/(energy/e)^1.5)
    log_ii>0 || throw(DomainError(log_ii,"invalid ion–ion Coulomb logarithm"))
    ni*(charge*e)^4*log_ii/(12π^1.5*eps0^2*sqrt(mass)*energy^1.5)
end

function shell_gas_dynamic_collisionality(temperature,density,mass,charge,ratio,lengths,opened;reduce=minimum)
    active=findall(>(0),opened)
    isempty(active) && throw(ArgumentError("gas-dynamic applicability requires an open field line"))
    reduce(active) do i
        Ti=temperature[i]
        R,L=ratio[i],lengths[i]
        all(isfinite,(R,L)) && R>=1 && L>0 ||
            throw(DomainError((R,L),"invalid gas-dynamic geometry"))
        collision=thermal_ion_pitch_frequency(Ti,density[i],mass,charge)
        mean_free_path=sqrt(2*_LAW_PARTICLE_KB_J_K*Ti/mass)/collision
        L*R/(mean_free_path*(R==1 ? 1.0 : log(R)))
    end
end

# Lorentz pitch diffusion to the absorbing loss cone yields log(R)/ν
# for perpendicular launch. Average the accessible Maxwellian energies
# for a retarding barrier, using the thermal pitch-diffusion frequency.
const _PITCH_TAIL_QUADRATURE=let
    n=12
    rule=eigen(SymTridiagonal(collect(1.0:2:2n-1),collect(1.0:n-1)))
    nodes=rule.values
    weights=rule.vectors[1,:].^2
    (;nodes,weights=weights./dot(weights,sqrt.(nodes)))
end

function shell_pitch_scattering_loss(temperature,density,mass,charge,ratio,opened,barrier_temperature)
    isfinite(barrier_temperature) && barrier_temperature>=0 ||
        throw(DomainError(barrier_temperature,"invalid ion retarding potential"))
    broadcast(temperature,density,ratio,opened) do T,n,R,open
        iszero(open) && return 0.0
        isfinite(R) && R>1 || throw(DomainError(R,"empty loss cone needs a magnetic mirror"))
        collision=thermal_ion_pitch_frequency(T,n,mass,charge)
        barrier=charge*barrier_temperature/T
        iszero(barrier) && return collision/log(R)
        rule=_PITCH_TAIL_QUADRATURE
        transmitted=sum(w*sqrt(u+barrier)/(log(R)+log1p(barrier/u)) for (u,w) in zip(rule.nodes,rule.weights))
        collision*exp(-barrier)*transmitted
    end
end

function _shell_ion_scattering(te,ti,ne,ni,mi,z)
    kb,e,eps0=_LAW_PARTICLE_KB_J_K,_LAW_PARTICLE_E_CHARGE_C,_LAW_PARTICLE_EPS0_F_M
    log_lambda=_plasma_coulomb_log(te,ti,ne,mi,z).log_lambda
    ni*(z*e)^4*log_lambda/(12π^(3/2)*eps0^2*sqrt(mi)*(kb*ti)^(3/2))
end

function _shell_classical_shear_diffusivity(te,ti,ne,ni,mi,z,field,unsheared,shear,rate_per_speed)
    all(x->isfinite(x) && x>0,(mi,z,rate_per_speed)) &&
        all(x->isfinite(x) && x>0,field) ||
        throw(ArgumentError("transport requires positive ion properties, field and turbulence rate scale"))
    kb,e=_LAW_PARTICLE_KB_J_K,_LAW_PARTICLE_E_CHARGE_C
    broadcast(te,ti,ne,ni,field,unsheared,shear) do electron,ion,e_density,i_density,B,chi,shearing
        omega=z*e*B/mi
        # Ion thermal pitch-scattering scale; random gyromotion across a field.
        ti_J=kb*ion
        collision=_shell_ion_scattering(electron,ion,e_density,i_density,mi,z)
        classical=ti_J/mi*collision/(omega^2+collision^2)
        rate=rate_per_speed*sqrt(kb*(electron+ion)/mi)
        shear_suppressed_diffusivity(chi,classical,shearing,rate)
    end
end

"""Smooth shear decorrelation of the anomalous excess above the classical floor.

The unsheared input represents total unsheared transport. Away from the
smooth transition at the classical floor, the zero-shear limit recovers it
to the relative smoothing precision.
An unsheared estimate below the floor cannot suppress classical scattering.
"""
function shear_suppressed_diffusivity(unsheared,classical,shear,rate)
    all(isfinite,(unsheared,classical,shear,rate)) && unsheared>=0 && classical>=0 && rate>0 ||
        throw(ArgumentError("diffusivities must be nonnegative and the decorrelation rate positive"))
    # For state-dependent models, a smooth upper envelope retains the
    # classical floor even when it exceeds the mixing-length estimate.
    excess=unsheared-classical
    anomalous=(excess+hypot(excess,1e-6*unsheared))/2
    classical+anomalous/(1+(shear/rate)^2)
end

"""Conservative face power relaxing cell inventories towards prescribed normalized fractions."""
function _shell_inventory_relaxation_flux(density,volume,fraction,time)
    isfinite(time) && time>0 && all(x->isfinite(x)&&x>0,volume) &&
        all(x->isfinite(x)&&x>=0,fraction) && isapprox(sum(fraction),1.0) ||
        throw(ArgumentError("inventory redistribution needs positive volumes and time and normalized fractions"))
    energy=density.*volume
    surplus=(energy .- sum(energy).*fraction)./time
    split=length(energy)÷2
    # Sum from the nearer boundary to avoid artificial flux in inactive tails.
    [0.0; cumsum(surplus[1:split]); -reverse(cumsum(reverse(surplus[split+2:end]))); 0.0]
end

function _impurity_cooling_table(knots,coefficients)
    length(knots)==length(coefficients)>=2 && all(x->isfinite(x) && x>0,knots) &&
        all(>(0),diff(knots)) && all(x->isfinite(x) && x>0,coefficients) ||
        throw(ArgumentError("impurity cooling requires a positive, strictly ordered table"))
    (knots,log.(knots),log.(coefficients))
end

function _impurity_line_coefficient(t,table)
    knots,log_knots,log_coefficients=table
    i=min(searchsortedlast(knots,t),length(knots)-1)
    f=(log(t)-log_knots[i])/(log_knots[i+1]-log_knots[i])
    exp((1-f)*log_coefficients[i]+f*log_coefficients[i+1])
end

"""Coronal line emission nₑ nᵢ Λline(Tₑ) with no extrapolation beyond the atomic table."""
function _optically_thin_impurity_lines(temperature,electrons,impurity,knots,coefficients)
    table=_impurity_cooling_table(knots,coefficients)
    all(x->first(knots)<=x<=last(knots),temperature) ||
        throw(ArgumentError("electron temperature is outside the impurity cooling table"))
    all(x->isfinite(x) && x>0,electrons) && all(x->isfinite(x) && x>=0,impurity) ||
        throw(ArgumentError("impurity cooling requires positive electron and nonnegative impurity density"))
    map((t,ne,nz)->ne*nz*_impurity_line_coefficient(t,table),temperature,electrons,impurity)
end

"""Energy advected to the next representative energy on a drift-only grid.

For collisional loss power P and adjacent particle energies Eₕ > Eₗ, the
number flux is P/(Eₕ-Eₗ). Its remaining kinetic energy enters the lower
group. The separate signed electron and ion transfers already debit P.
"""
function _energetic_ion_downscatter(electron_power,ion_power,upper_energy,lower_energy)
    0 < lower_energy < upper_energy || throw(ArgumentError("energy groups must be positive and ordered"))
    power = electron_power .+ ion_power
    all(x->isfinite(x) && x>=0,power) ||
        throw(ArgumentError("upward collisional drift is outside the downscatter model domain"))
    power .* (lower_energy/(upper_energy-lower_energy))
end

function _plasma_coulomb_log(te,ti,ne,mi,z)
    kb,e,me=_LAW_PARTICLE_KB_J_K,_LAW_PARTICLE_E_CHARGE_C,_LAW_PARTICLE_ME_KG
    electron_eV = kb*te/e
    ion_eV = kb*ti/e
    transition=10z^2
    ion_eV*me/mi < min(electron_eV,transition) ||
        throw(ArgumentError("Spitzer exchange outside the electron-dominated Coulomb-log branches"))
    density_cgs_root=sqrt(ne/1e6)
    # NRL asymptotes with density in cm⁻³. The larger closest-approach scale
    # gives the smaller logarithm, matching continuously where both agree.
    classical_log=23-log(density_cgs_root*z/electron_eV^1.5)
    quantum_log=24-log(density_cgs_root/electron_eV)
    log_lambda=min(classical_log,quantum_log)
    log_lambda >= 5 || throw(ArgumentError("Spitzer exchange outside weak coupling"))
    (;log_lambda,electron_eV,ion_eV)
end

function _plasma_spitzer_exchange(te,ti,ne,ni,mi,z)
    kb, e, me, eps0 = _LAW_PARTICLE_KB_J_K,_LAW_PARTICLE_E_CHARGE_C,
        _LAW_PARTICLE_ME_KG,_LAW_PARTICLE_EPS0_F_M
    (;log_lambda,electron_eV,ion_eV)=_plasma_coulomb_log(te,ti,ne,mi,z)
    tau = 3*(4pi*eps0)^2*me*mi*(kb*te/me+kb*ti/mi)^(3/2) /
          (8sqrt(2pi)*ni*z^2*e^4*log_lambda)
    power_density=1.5*ne*kb*(te-ti)/tau
    isfinite(tau) && tau>0 && isfinite(power_density) ||
        throw(ArgumentError("Spitzer exchange produced a nonfinite rate"))
    (;power_density,tau,log_lambda,electron_eV,ion_eV)
end

function _energetic_ion_power(inventory,energy,mass,charge,te,ti,ne,ni,mi,z,electrons)
    e = _LAW_PARTICLE_E_CHARGE_C
    isfinite(inventory) && inventory>=0 && all(x->isfinite(x) && x>0,(energy,mass,charge)) ||
        throw(ArgumentError("test-ion drag needs finite, nonnegative inventory and positive ion properties"))
    iszero(inventory) && return 0.0
    lambda_d = _law_particle_debye_length_m(ne,te,[ni],[z],[ti])
    n,t,m,q = electrons ? (ne,te,_LAW_PARTICLE_ME_KG,-e) : (ni,ti,mi,z*e)
    ln = _law_particle_coulomb_log(lambda_d,energy,mass,charge*e,t,m,q)
    inventory * _law_particle_energy_loss_frequency_s(n,t,m,q,energy,ln;
        test_mass_kg=mass,test_charge_C=charge*e)
end

"""Ground-state H⁺ + H resonant charge exchange, with isotope scaling by speed.

Janev, Reiter and Samm, JUEL-4105, equation (44) and table 9, n=1.
The lab-frame kinetic energy per atomic mass unit is supplied in keV/u.
The cold target and ground-state approximation need separate validation
before application to a measured beam distribution in mixed neutrals.
"""
function hydrogen_resonant_cx_cross_section_m2(energy_keV_per_u::Real)
    E=energy_keV_per_u
    isfinite(E) && 1e-4<=E<=2e3 || throw(ArgumentError("charge exchange fit outside 0.1 eV/u to 2 MeV/u"))
    1e-20*3.2345*log(235.88/E+2.3713)/(1+0.038371*E+3.8068e-6*E^3.5+1.1832e-10*E^5.4)
end

# Density-major rows, temperature varying fastest. No extension of the
# table even when the impurity abundance vanishes at an out-of-domain point.
function density_line_table(T,L,n)
    valid(x)=x isa Real && !(x isa Bool) && isfinite(x) && x>0
    for axis in (T,n)
        length(axis)>=2 && all(valid,axis) && all(>(0),diff(axis)) && all(>(0),diff(log.(axis))) ||
            throw(ArgumentError("line table requires strictly increasing positive T and n"))
    end
    length(L)==length(T)*length(n) && all(valid,L) ||
        throw(ArgumentError("invalid density-major line coefficients"))
    (;T,n,z=reshape(log.(L),length(T),length(n)))
end

function density_line_value(t,n,table)
    function coordinate(axis,x)
        # The sheath Jacobian perturbs the accepted real coordinate.
        first(axis)<=real(x)<=last(axis) || throw(DomainError(x,"outside line table"))
        local i=min(searchsortedlast(axis,real(x)),length(axis)-1)
        i,log1p((x-axis[i])/axis[i])/log1p((axis[i+1]-axis[i])/axis[i])
    end
    i,u=coordinate(table.T,t)
    j,v=coordinate(table.n,n)
    z=table.z
    exp((1-v)*((1-u)*z[i,j]+u*z[i+1,j])+v*((1-u)*z[i,j+1]+u*z[i+1,j+1]))
end

function _density_impurity_lines(temperature,electrons,impurity,T,L,n)
    table=density_line_table(T,L,n)
    all(x->isfinite(x) && x>=0,impurity) || throw(DomainError(impurity,"invalid impurity density"))
    map((t,ne,nz)->ne*nz*density_line_value(t,ne,table),temperature,electrons,impurity)
end
