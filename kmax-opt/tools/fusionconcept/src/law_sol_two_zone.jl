const _SOL_DIAGNOSTIC_UNITS=Dict("target_temperature_K"=>"K","upstream_temperature_K"=>"K",
    "peak_heat_flux_W_m2"=>"W/m^2","upstream_density_m3"=>"1/m^3","upstream_pressure_Pa"=>"Pa",
    "target_pressure_Pa"=>"Pa","parallel_heat_flux_W_m2"=>"W/m^2","target_ion_flux_m2_s"=>"1/(m^2 s)",
    "target_density_m3"=>"1/m^3","neutral_drag"=>"1")

function two_zone_exhaust(ne,power,length_m,upstream_area,target_area,impurity_fraction,neutral_density,
        cross_section,radiating_length_fraction,mass,conductivity,reference_temperature,flux_limiter,sheath,
        knots,coefficients,parallel_area=target_area,fixed_fraction=nothing)
    n=ne isa Real ? ne : last(ne)
    all(>(0),(n,length_m,upstream_area,target_area,mass,conductivity,reference_temperature,flux_limiter,sheath)) &&
        0<parallel_area<=target_area && power>=0 && 0<=impurity_fraction<1 && neutral_density>=0 && cross_section>0 &&
        0<radiating_length_fraction<=1 || throw(DomainError(power,"invalid SOL two-zone inputs"))
    if fixed_fraction!==nothing
        isfinite(fixed_fraction) && 0<=fixed_fraction<=1 && (power>0 || iszero(fixed_fraction)) ||
            throw(DomainError(fixed_fraction,"invalid two-zone power partition"))
    end
    iszero(power) && return (;fraction=0.0,target_temperature=0.0,upstream_temperature=0.0,peak_flux=0.0,
        upstream_density=n,upstream_pressure=0.0,target_pressure=0.0,parallel_heat_flux=0.0,
        target_ion_flux=0.0,target_density=0.0,neutral_drag=1/(1+neutral_density*cross_section*length_m*radiating_length_fraction))
    table=_impurity_cooling_table(knots,coefficients)
    kb=_LAW_PARTICLE_KB_J_K
    q_up=power/upstream_area
    kappa0=conductivity/reference_temperature^2.5
    free_stream_coefficient=flux_limiter*n*kb*sqrt(kb/_LAW_PARTICLE_ME_KG)
    classical_rise=3.5q_up*length_m/kappa0
    free_stream_floor=(q_up/free_stream_coefficient)^(2/3)
    drag=1/(1+neutral_density*cross_section*length_m*radiating_length_fraction)
    pressure_balance(T)=begin
        # Invert the harmonic sum of integrated Spitzer–Härm conduction
        # and free streaming. At twice the requested flux in each term,
        # their harmonic sum is at least the requested parallel heat flux.
        target_power_law=T^3.5
        low=max((target_power_law+classical_rise)^(1/3.5),free_stream_floor)
        high=max((target_power_law+2classical_rise)^(1/3.5),2^(2/3)*free_stream_floor)
        for _ in 1:28
            trial=(low+high)/2
            inverse_flux=classical_rise/(trial^3.5-target_power_law)+(free_stream_floor/trial)^1.5
            if inverse_flux>1
                low=trial
            else
                high=trial
            end
        end
        upstream=(low+high)/2
        # Momentum flux is static electron plus ion pressure upstream,
        # and static pressure plus sonic ram pressure at the target.
        pressure=2n*kb*upstream
        target_density=pressure*drag/(4kb*T)
        cs=sqrt(2kb*T/mass)
        target_power=sheath*target_density*kb*T*cs*parallel_area
        rad_density=impurity_fraction*target_density^2*_impurity_line_coefficient(T,table)
        radiation=rad_density*parallel_area*length_m*radiating_length_fraction
        (;upstream,target_power,radiation,pressure,target_density,ion_flux=target_density*cs)
    end
    f(T)=begin
        s=pressure_balance(T)
        (s.target_power+s.radiation)/power-1
    end
    # Follow the highest-temperature locally stable branch across the cooling
    # table. A missing branch is outside the calibration domain.
    log_nodes=range(log(first(knots)),log(last(knots));length=49)
    temperatures=[first(knots);exp.(log_nodes[2:end-1]);last(knots)]
    upper=f(last(temperatures))
    bracket=nothing
    for i in length(temperatures)-1:-1:1
        lower=f(temperatures[i])
        if lower<=0<upper
            bracket=i
            break
        end
        upper=lower
    end
    bracket===nothing && throw(DomainError(power,"no stable two-zone exhaust solution within the atomic table"))
    lo,hi=temperatures[bracket],temperatures[bracket+1]
    for _ in 1:48
        mid=(lo+hi)/2
        if f(mid)<=0
            lo=mid
        else
            hi=mid
        end
    end
    T=(lo+hi)/2
    result=pressure_balance(T)
    fraction=result.radiation/power
    if fixed_fraction!==nothing && fixed_fraction!=fraction
        # Keep the built-in branch check and recover the sonic-sheath state
        # from the same split used at the radiative and conductive ports.
        required_target_power=(1-fixed_fraction)*power
        lo,hi=first(knots),last(knots)
        pressure_balance(lo).target_power<=required_target_power<=pressure_balance(hi).target_power ||
            throw(DomainError(required_target_power,"selected SOL split leaves the sonic sheath temperature domain"))
        for _ in 1:64
            mid=(lo+hi)/2
            lo<mid<hi || break
            if pressure_balance(mid).target_power<=required_target_power
                lo=mid
            else
                hi=mid
            end
        end
        T=(lo+hi)/2
        result=pressure_balance(T)
        fraction=fixed_fraction
    end
    (;fraction,target_temperature=T,upstream_temperature=result.upstream,
        peak_flux=result.target_power/target_area,upstream_density=n,upstream_pressure=result.pressure,
        target_pressure=result.pressure*drag,parallel_heat_flux=q_up,target_ion_flux=result.ion_flux,
        target_density=result.target_density,neutral_drag=drag)
end
