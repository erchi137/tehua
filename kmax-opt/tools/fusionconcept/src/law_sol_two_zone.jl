const _SOL_DIAGNOSTIC_UNITS=Dict("target_temperature_K"=>"K","upstream_temperature_K"=>"K",
    "connection_length_m"=>"m","upstream_area_m2"=>"m^2","parallel_target_area_m2"=>"m^2",
    "peak_heat_flux_W_m2"=>"W/m^2","upstream_density_m3"=>"1/m^3","upstream_pressure_Pa"=>"Pa",
    "target_pressure_Pa"=>"Pa","parallel_heat_flux_W_m2"=>"W/m^2","target_ion_flux_m2_s"=>"1/(m^2 s)",
    "target_density_m3"=>"1/m^3","neutral_drag"=>"1","target_area_m2"=>"m^2")

const _H_SOL_UNITS=merge(_SOL_DIAGNOSTIC_UNITS,Dict("hydrogen_EIR_s"=>"1/s","hydrogen_MAR_s"=>"1/s",
    "hydrogen_ionization_s"=>"1/s","hydrogen_required_upstream_s"=>"1/s","hydrogen_momentum_loss_Pa"=>"Pa",
    "hydrogen_ionization_W"=>"W","hydrogen_recombination_W"=>"W","hydrogen_CX_W"=>"W",
    "hydrogen_balance_defect"=>"1","hydrogen_excitation_W"=>"W","hydrogen_three_body_s"=>"1/s",
    "hydrogen_CX_s"=>"1/s","hydrogen_target_incident_s"=>"1/s"))
const _RECYCLED_SOL_UNITS=merge(_H_SOL_UNITS,Dict("hydrogen_cold_density_m3"=>"1/m^3"))

# Ground-state H, BEB (Kim et al., Eq. 1), Q=1 and U/B=1.
# Shift the Maxwellian integral to threshold before Gauss-Laguerre.
const SOL_BEB_RULE=let n=32
    rule=eigen(SymTridiagonal(Float64.(1:2:2n-1),Float64.(1:n-1)))
    collect(zip(rule.values,rule.vectors[1,:].^2))
end

function hydrogen_beb_rate(T_eV;reduced=false)
    binding=13.5984346
    threshold=binding/T_eV
    S=4π*(5.29177210903e-11*13.6056931/binding)^2
    integral=sum(SOL_BEB_RULE) do (x,w)
        t=1+x/threshold
        sigma=S/(t+2)*(.5log(t)*(1-inv(t^2))+1-inv(t)-log(t)/(t+1))
        w*(threshold+x)*sigma
    end
    sqrt(8SI_ELEMENTARY_CHARGE_C*T_eV/(π*SI_ELECTRON_MASS_KG))*(reduced ? one(threshold) : exp(-threshold))*integral
end

# Ground-state detailed balance in SI. The exponential in BEB cancels
# the Saha exponential before division. No excited-state LTE assumption.
function hydrogen_rr_m3_s(T)
    x=sqrt(T/3.148)
    7.982e-17/(x*(1+x)^.252*(1+sqrt(T/7.036e5))^1.748)
end

# Scholz & Walters (1991), eqs. 12,16,17. Remove the Boltzmann
# factor analytically in the inverse rates (g1:gs:gp = 1:1:3).
# Optically thin H, n=2 only. Draine table 14.4 sets the l-mixing
# normalization; the Coulomb T^-1/2 continuation neglects log variation.
function hydrogen_reduced_fit(T)
    b,c=if real(T)<6e4
        ((-32.99613,18.58848,-6.052265,.8603783,-.05717760,.001451330),
         (-163.0155,87.95711,-20.57117,2.359573,-.1339059,.003021507))
    elseif real(T)<6e6
        ((286.9759,-107.7956,15.24107,-1.080538,.03836975,-.0005467273),
         (527.9996,-193.9399,27.18982,-1.883399,.06462462,-.0008811076))
    else
        ((-2760.4708,793.39351,-91.198462,5.1993362,-.14685343,.0016404093),
         (-2813.3632,815.09685,-94.418414,5.4280565,-.15467120,.0017439112))
    end
    1e-6exp(evalpoly(log(T),b)),1e-6exp(evalpoly(log(T),c))
end

# Maxwellian, nonrelativistic. Only 2000..1e8 K is the S&W fit domain.
# Below it retain the leading activated tail: a smooth outgoing s-wave
# E*sigma ~ sqrt(E-Delta) has a constant Boltzmann-stripped rate.
# Endpoint matching does not resolve near-degenerate n=2 resonances.
# Above it use Bethe-Born (NSRDS-NBS 25, pp. 10-11): E*sigma tends to
# a constant for 2s and grows as 4pi*a0^2*Ry^2*f12/Delta * log(E) for
# 2p. Maxwellian averaging retains this slope in sqrt(kT)*q. Match the
# unknown additive constants at the endpoint, never fit holdout rates.
function hydrogen_reduced_rates(T)
    real(T)<2000 && return hydrogen_reduced_fit(2000.0)
    real(T)<=1e8 && return hydrogen_reduced_fit(T)
    qs,qp=hydrogen_reduced_fit(1e8)
    E0=1e8*SI_BOLTZMANN_J_K/SI_ELEMENTARY_CHARGE_C
    f12=8192/19683
    slope=4π*(5.29177210903e-11*13.6056931)^2*f12/10.20427 *
        sqrt(8SI_ELEMENTARY_CHARGE_C/(π*SI_ELECTRON_MASS_KG*E0))
    r=T/1e8
    qs/sqrt(r),(qp+slope*log(r))/sqrt(r)
end

function hydrogen_excitation_m3_s(eV,ne=0.0)
    T=eV*SI_ELEMENTARY_CHARGE_C/SI_BOLTZMANN_J_K
    isfinite(T) && 0<real(eV)<SI_ELECTRON_MASS_KG*299792458.0^2/SI_ELEMENTARY_CHARGE_C &&
        isfinite(ne) && real(ne)>=0 || throw(DomainError((T,ne),"invalid nonrelativistic H I state"))
    qs,qp=hydrogen_reduced_rates(T)
    As,Ap=8.229,6.265e8
    ds,dp=As+ne*qs,Ap+ne*qp/3
    sp=ne*5.31e-10*sqrt(1e4/T)
    ps=sp/3
    det=ds*dp+ds*ps+dp*sp
    factor=exp(-10.20427/eV)/det
    # Excited fractions per ground atom per electron. Expand determinant
    # to avoid cancellation when mixing is faster than radiative decay.
    s=factor*(qs*dp+(qs+qp)*ps)
    p=factor*(qp*ds+(qs+qp)*sp)
    (As*s+Ap*p)/(1+ne*(s+p))
end

function hydrogen_three_body_m6_s(eV)
    wavelength=6.62607015e-34/sqrt(2π*SI_ELECTRON_MASS_KG*SI_ELEMENTARY_CHARGE_C*eV)
    hydrogen_beb_rate(eV;reduced=true)*wavelength^3
end

function hydrogen_balance(T,pressure,mass,area,L,nH,sigma,h)
    kT=SI_BOLTZMANN_J_K*T
    eV=kT/SI_ELEMENTARY_CHARGE_C
    cs=sqrt(2kT/mass)
    # Verner & Ferland H II radiative recombination, cm^3/s to m^3/s.
    rr=hydrogen_rr_m3_s(T)
    reactive=get(h,:reactive,false)
    three=reactive ? hydrogen_three_body_m6_s(eV) : 0.0
    mar=h.molecules*h.rate*eV^h.exponent
    # Cold neutrals, sonic drift and thermal relative velocity. sigma is
    # the declared momentum-transfer area, not an opacity correction.
    cx=nH*sigma*(reactive ? sqrt(cs^2+3kT/mass) : cs)
    # Static + sonic ram pressure and integrated recombination/CX drag.
    linear=4kT+mass*cs*L*(mar+cx)
    quadratic=mass*cs*L*rr
    nt=2pressure/(linear+sqrt(linear^2+4quadratic*pressure))
    if three>0
        # Monotone cubic; the positive quadratic root bounds it above.
        cubic=mass*cs*L*three
        for _ in 1:32
            residual=nt*(linear+nt*(quadratic+nt*cubic))-pressure
            abs(residual)<=8eps(pressure) && break
            nt-=residual/(linear+nt*(2quadratic+3nt*cubic))
        end
    end
    V=area*L
    tbr=V*nt^3*three
    eir=V*nt^2*rr+tbr
    molecular=V*nt*mar
    exchange=V*nt*cx
    ion=V*nt*nH*hydrogen_beb_rate(eV)
    incident=nt*cs*area
    upstream=incident+eir+molecular-ion
    momentum=mass*cs*(eir+molecular+exchange)/area
    ionization=ion*13.5984346SI_ELEMENTARY_CHARGE_C
    excitation=reactive ? V*nt*nH*hydrogen_excitation_m3_s(eV,nt)*10.2SI_ELEMENTARY_CHARGE_C : 0.0
    # Radiative capture emits the binding energy from the potential
    # reservoir. Three-body capture returns it to the spectator electron.
    recombination=3kT*(eir+molecular)-13.5984346SI_ELEMENTARY_CHARGE_C*tbr
    fast_neutrals=(reactive ? 2.5 : 1.5)*kT*exchange
    loss=ionization+recombination+fast_neutrals+excitation
    (;nt,upstream,incident,eir,tbr,molecular,exchange,ion,momentum,ionization,excitation,
        recombination,fast_neutrals,loss)
end

# Recombination feeds the cold pool. CX creates a fast neutral, which
# either escapes or is reionized. Average exp(-n*ki*x/v) over a uniform
# birth slab. Escaping particles alone remove advected momentum and heat.
# All reionizations debit the ionization potential. The opacity is not a
# free multiplier. This one-flight closure has no molecular channels.
function recycled_hydrogen(T,mass,A,L,sigma,h)
    kT=SI_BOLTZMANN_J_K*T
    E=kT/SI_ELEMENTARY_CHARGE_C
    cs=sqrt(2kT/mass)
    speed=sqrt(5kT/mass)
    ki=hydrogen_beb_rate(E)
    kx=sigma*speed
    r=h.recycling
    x=kx/(ki+kx)
    op=ki*L/speed
    area_speed=A*cs
    a=(1-r)*area_speed
    b=A*L*hydrogen_rr_m3_s(T)
    c=A*L*hydrogen_three_body_m6_s(E)
    function flux(nt)
        depth=op*nt
        free=iszero(depth) ? nt : -expm1(-depth)/op
        # Fast neutrals striking the wall have already lost their
        # directed momentum and energy. Recycle their nuclei cold with
        # the same wall coefficient as incident ions. Eliminate the
        # repeated CX / wall return series exactly (r*x*P < 1).
        cold0=r*area_speed+nt*(b+c*nt)
        escape=free/nt
        denominator=1-r*x*escape
        cold=cold0/denominator
        value=a*nt+(1-r)*x*free*cold
        # Differentiate the full return denominator. For small depth
        # use the series of exp(-d) - (1-exp(-d))/d.
        delta=depth<1e-5 ? depth*(-.5+depth*(1/3-depth/8)) : exp(-depth)-escape
        slope=a+(1-r)*x*(exp(-depth)*cold+
            (free*(b+2c*nt)+r*x*escape*delta*cold)/denominator)
        (;value,slope,escape,cold)
    end
    lo=0.; hi=h.nmax
    nt=min(hi,h.core/(a+x*r*area_speed))
    if flux(hi).value<h.core
        # Extend only the algebraic bracket. Out-of-domain solutions
        # are excluded before any tabulated cooling curve is evaluated.
        hi=max(hi,min(h.core/a,2nt))
        for _ in 1:60
            flux(hi).value>=h.core && break
            hi*=2
        end
    end
    for _ in 1:64
        f=flux(nt)
        diff=f.value-h.core
        abs(diff)<=16eps(h.core) && break
        diff>0 ? (hi=nt) : (lo=nt)
        trial=f.slope>0 ? nt-diff/f.slope : (lo+hi)/2
        nt=lo<trial<hi ? trial : (lo+hi)/2
    end
    f=flux(nt)
    abs(f.value-h.core)<=1e-11*h.core || throw(DomainError(nt,"wall recycling balance unresolved"))
    nH=f.cold/(A*L*(ki+kx))
    incident=nt*area_speed
    tbr=c*nt^3
    eir=b*nt^2+tbr
    exchange=x*f.cold*nt
    escape=f.escape*exchange
    hot=exchange-escape
    cold=A*L*nt*nH*ki
    ion=cold+hot
    upstream=incident+eir-ion
    momentum=mass*cs*(eir+escape)/A
    pressure=4kT*nt+momentum
    ionization=ion*13.5984346SI_ELEMENTARY_CHARGE_C
    excitation=A*L*nt*nH*hydrogen_excitation_m3_s(E,nt)*10.2SI_ELEMENTARY_CHARGE_C
    recombination=3kT*eir-13.5984346SI_ELEMENTARY_CHARGE_C*tbr
    fast_neutrals=2.5kT*escape
    loss=ionization+recombination+fast_neutrals+excitation
    recycled=r*(incident+escape)+eir
    closure=max(abs(upstream/h.core-1),abs(recycled-cold-exchange)/max(recycled,h.core),
        abs((1-r)*(incident+escape)/h.core-1))
    (;nt,upstream,incident,eir,tbr,molecular=0.,exchange,ion,momentum,ionization,excitation,
        recombination,fast_neutrals,loss,nH,pressure,closure,escape,hot)
end

function hydrogen_sol_root(balance,power,knots,h,n,area,q_up,parallel_area;table=nothing)
    kb=SI_BOLTZMANN_J_K
    lo=max(h.Tmin,first(knots))
    hi=min(h.Tmax,last(knots))
    atomic=get(h,:reactive,false) && iszero(h.molecules) && iszero(h.rate)
    valid_rates=atomic ? h.Tmin>=0.3SI_ELEMENTARY_CHARGE_C/kb && h.Tmax<=1000SI_ELEMENTARY_CHARGE_C/kb :
        .5<=h.Tmin*kb/SI_ELEMENTARY_CHARGE_C && h.Tmax*kb/SI_ELEMENTARY_CHARGE_C<=5 && h.rate>0
    0<lo<hi && 0<h.nmin<=n<=h.nmax && valid_rates && h.molecules>=0 && isfinite(h.exponent) ||
        throw(DomainError(n,"outside low-temperature hydrogen contract"))
    residual(s)=s.target_power+s.radiation+s.hydrogen.loss-power
    # The old impurity-only log-convex argument is not valid for H sinks.
    # Scan isolated valid intervals. A positive slope is thermally stable
    # at fixed input power. The caller selects the hottest or coldest root.
    grid=table===nothing ? collect(range(lo,hi;length=129)) : exp.(range(log(lo),log(hi);length=193))[2:end-1]
    nodes=sort!(unique!([lo;grid;hi;filter(t->lo<t<hi,knots)]))
    coupled=haskey(h,:core)
    result=nothing
    upper=hi
    fhi=nothing
    # A zero at the upper table endpoint (or immediately after a
    # density-domain gap) is not by itself a stable branch. Check the
    # restoring sign on each supported side, without extrapolating a table.
    function restoring_zero(index)
        T=nodes[index]
        for direction in (-1,1)
            neighbor=index+direction
            checkbounds(Bool,nodes,neighbor) || continue
            delta=min(abs(nodes[neighbor]-T)/2,cbrt(eps(Float64))*T)
            trial=T+direction*delta
            trial!=T || return false
            if table!==nothing
                nt=balance(trial;refine=true,geometry_only=true).target_density
                first(table.n)<=nt<=last(table.n) || return false
            end
            direction*residual(balance(trial;refine=true))>0 || return false
        end
        true
    end
    for index in reverse(eachindex(nodes))
        lower=nodes[index]
        if table!==nothing
            nt=balance(lower;refine=true,geometry_only=true).target_density
            if !(first(table.n)<=nt<=last(table.n))
                fhi=nothing
                continue
            end
        end
        flo=residual(balance(lower;refine=true))
        if (iszero(flo) && restoring_zero(index)) || (fhi!==nothing && flo<0<fhi)
            a,b=lower,iszero(flo) ? lower : upper
            for _ in 1:64
                mid=(a+b)/2
                a<mid<b || break
                if residual(balance(mid;refine=true))<=0
                    a=mid
                else
                    b=mid
                end
            end
            T=(a+b)/2
            s=balance(T;refine=true)
            z=s.hydrogen
            if coupled && !(h.nmin<=z.nt<=h.nmax && z.upstream>=0 && z.loss>=0)
                upper,fhi=lower,flo
                continue
            end
            h.nmin<=z.nt<=h.nmax && z.upstream>=0 && z.loss>=0 ||
                throw(DomainError(z.nt,"hydrogen target density or required upstream flux outside domain"))
            particle=abs(z.upstream+z.ion-z.eir-z.molecular-z.incident)/max(z.incident,z.upstream+z.ion)
            momentum=abs(s.pressure-4kb*T*z.nt-z.momentum)/s.pressure
            if coupled && !(h.nmin<=s.nu<=min(n,h.nmax) && z.nH<=h.capacity)
                upper,fhi=lower,flo
                continue
            end
            defect=max(particle,momentum,abs(residual(s))/power,get(z,:closure,0.0))
            defect<1e-10 || throw(DomainError(defect,"hydrogen particle, momentum or energy imbalance"))
            result=(;fraction=(s.radiation+z.loss)/power,hydrogen_fraction=z.loss/power,
                target_area_m2=area,target_temperature=T,upstream_temperature=s.upstream,
                peak_flux=s.target_power/area,upstream_density=s.nu,upstream_pressure=s.pressure,
                target_pressure=4kb*T*z.nt,parallel_heat_flux=q_up,target_ion_flux=z.incident/parallel_area,
                target_density=z.nt,neutral_drag=4kb*T*z.nt/s.pressure,hydrogen=z,defect,
                experimental_calibration_status="unverified",model_contract_numerical_verified=defect<1e-10)
            (!coupled || h.branch==1) && return result
        end
        upper=lower
        fhi=flo
    end
    result===nothing || return result
    boundary=coupled ? (power_W=power,core_s=h.core,eV_per_ion=power/(h.core*SI_ELEMENTARY_CHARGE_C),
        temperature_domain_eV=(lo,hi).*(kb/SI_ELEMENTARY_CHARGE_C)) : power
    throw(DomainError(boundary,"no stable two-zone exhaust within hydrogen contract"))
end

function two_zone_exhaust(ne,power,length_m,upstream_area,target_area,impurity_fraction,neutral_density,
        cross_section,radiating_length_fraction,mass,conductivity,reference_temperature,flux_limiter,sheath,
        knots,coefficients,parallel_area=target_area,fixed_fraction=nothing;hydrogen=nothing,densities=nothing)
    n=ne isa Real ? ne : last(ne)
    all(>(0),(n,length_m,upstream_area,target_area,mass,conductivity,reference_temperature,flux_limiter,sheath)) &&
        0<parallel_area<=target_area && power>=0 && 0<=impurity_fraction<1 && neutral_density>=0 && cross_section>0 &&
        0<radiating_length_fraction<=1 || throw(DomainError(power,"invalid SOL two-zone inputs"))
    if fixed_fraction!==nothing
        isfinite(fixed_fraction) && 0<=fixed_fraction<=1 && (power>0 || iszero(fixed_fraction)) ||
            throw(DomainError(fixed_fraction,"invalid two-zone power partition"))
    end
    if densities!==nothing
        fixed_fraction===nothing || throw(ArgumentError("cannot substitute the density-dependent power split"))
        hydrogen===nothing || get(hydrogen,:reactive,false) ||
            throw(ArgumentError("density-dependent SOL requires an explicit reactive closure"))
    end
    table2=densities===nothing ? nothing : density_line_table(knots,coefficients,densities)
    hydrogen!==nothing && (iszero(power) || fixed_fraction!==nothing) && throw(DomainError(power,"hydrogen needs its own positive power balance"))
    iszero(power) && return (;fraction=0.0,target_area_m2=target_area,target_temperature=0.0,upstream_temperature=0.0,peak_flux=0.0,
        upstream_density=n,upstream_pressure=0.0,target_pressure=0.0,parallel_heat_flux=0.0,
        target_ion_flux=0.0,target_density=0.0,neutral_drag=1/(1+neutral_density*cross_section*length_m*radiating_length_fraction))
    table=densities===nothing ? _impurity_cooling_table(knots,coefficients) : nothing
    kb=_LAW_PARTICLE_KB_J_K
    q_up=power/upstream_area
    kappa0=conductivity/reference_temperature^2.5
    free_stream_coefficient=flux_limiter*n*kb*sqrt(kb/_LAW_PARTICLE_ME_KG)
    classical_rise=3.5q_up*length_m/kappa0
    free_stream_floor=(q_up/free_stream_coefficient)^(2/3)
    drag=1/(1+neutral_density*cross_section*length_m*radiating_length_fraction)
    coupled=hydrogen!==nothing && haskey(hydrogen,:core)
    if coupled
        h=hydrogen
        h.reactive && iszero(h.molecules) && iszero(h.rate) && 0<=h.recycling<1 &&
            h.branch in (-1,1) && isfinite(h.core) && h.core>0 && cross_section>0 &&
            neutral_density>0 || throw(ArgumentError("invalid recycled atomic boundary"))
        hydrogen=merge(h,(;capacity=neutral_density))
    end
    pressure_balance(T;lower_bound=false,refine=false,geometry_only=false)=begin
        # Invert the harmonic sum of integrated Spitzer–Härm conduction
        # and free streaming. At twice the requested flux in each term,
        # their harmonic sum is at least the requested parallel heat flux.
        target_power_law=T^3.5
        atoms=coupled ? recycled_hydrogen(T,mass,parallel_area,length_m*radiating_length_fraction,
            cross_section,hydrogen) : nothing
        # At prescribed pressure q_fs scales as sqrt(Tu), not Tu^(3/2).
        floor_T=coupled ? (2q_up/(flux_limiter*atoms.pressure))^2*_LAW_PARTICLE_ME_KG/kb : free_stream_floor
        exponent=coupled ? 0.5 : 1.5
        low=max((target_power_law+classical_rise)^(1/3.5),floor_T)
        high=max((target_power_law+2classical_rise)^(1/3.5),2^(1/exponent)*floor_T)
        for _ in 1:(refine ? 54 : 28)
            trial=(low+high)/2
            inverse_flux=classical_rise/(trial^3.5-target_power_law)+(floor_T/trial)^exponent
            if inverse_flux>1
                low=trial
            else
                high=trial
            end
        end
        upstream=lower_bound ? low : (low+high)/2
        # Momentum flux is static electron plus ion pressure upstream,
        # and static pressure plus sonic ram pressure at the target.
        pressure=coupled ? atoms.pressure : 2n*kb*upstream
        nu=coupled ? pressure/(2kb*upstream) : n
        atoms=coupled || hydrogen===nothing ? atoms : hydrogen_balance(T,pressure,mass,parallel_area,
            length_m*radiating_length_fraction,neutral_density,cross_section,hydrogen)
        target_density=atoms===nothing ? pressure*drag/(4kb*T) : atoms.nt
        cs=sqrt(2kb*T/mass)
        target_power=sheath*target_density*kb*T*cs*parallel_area
        geometry_only && return (;target_density,target_power)
        line=if table2!==nothing
            density_line_value(T,target_density,table2)
        elseif refine
            i=min(searchsortedlast(knots,T),length(knots)-1)
            weight=log1p((T-knots[i])/knots[i])/log1p((knots[i+1]-knots[i])/knots[i])
            exp((1-weight)*table[3][i]+weight*table[3][i+1])
        else
            _impurity_line_coefficient(T,table)
        end
        rad_density=impurity_fraction*target_density^2*line
        radiation=rad_density*parallel_area*length_m*radiating_length_fraction
        (;upstream,nu,target_power,radiation,pressure,target_density,ion_flux=target_density*cs,hydrogen=atoms)
    end
    hydrogen===nothing || return hydrogen_sol_root(pressure_balance,power,knots,hydrogen,n,target_area,q_up,parallel_area;table=table2)
    f(T;refine=false)=begin
        s=pressure_balance(T;refine)
        (s.target_power+s.radiation)/power-1
    end
    if table2!==nothing
        scale=impurity_fraction*parallel_area*length_m*radiating_length_fraction
        T=density_sol_root(pressure_balance,table2,scale,power)
        result=pressure_balance(T;refine=true)
        abs((result.target_power+result.radiation)/power-1)<=1e-10 ||
            throw(DomainError(T,"density-dependent SOL energy imbalance"))
        return (;fraction=result.radiation/power,target_area_m2=target_area,target_temperature=T,
            upstream_temperature=result.upstream,peak_flux=result.target_power/target_area,
            upstream_density=n,upstream_pressure=result.pressure,target_pressure=result.pressure*drag,
            parallel_heat_flux=q_up,target_ion_flux=result.ion_flux,target_density=result.target_density,neutral_drag=drag)
    end
    # U(T) increases: inverse flux decreases in U and increases in T.
    # The lower conduction bracket at Tmin therefore bounds U*sqrt(T)
    # over the entire table. Radiation is nonnegative. Keep a roundoff
    # guard and never turn this trial-local bound into a design veto.
    floor=pressure_balance(first(knots);lower_bound=true).target_power
    if isfinite(floor) && floor>power*(1+256eps(Float64))
        throw(DomainError(power,"SOL sheath floor: lower_W=$floor input_W=$power Tmin_K=$(first(knots))"))
    end
    # Keep the original bisection on ordinary branches. Its first
    # crossing only bounds the search below. A hotter narrow crossing
    # can be hidden between scan nodes.
    log_nodes=range(log(first(knots)),log(last(knots));length=49)
    temperatures=[first(knots);exp.(log_nodes[2:end-1]);last(knots)]
    upper=f(last(temperatures))
    bracket=nothing
    for i in length(temperatures)-1:-1:1
        lower=f(temperatures[i])
        if lower<=0<upper
            bracket=(temperatures[i],temperatures[i+1])
            break
        end
        upper=lower
    end
    function isolate(bounds,refine)
        lo,hi=bounds
        for _ in 1:48
            mid=(lo+hi)/2
            if f(mid;refine)<=0
                lo=mid
            else
                hi=mid
            end
        end
        T=refine ? argmin(t->abs(f(t;refine)),(lo,(lo+hi)/2,hi)) : (lo+hi)/2
        T,pressure_balance(T;refine)
    end
    ordinary=bracket===nothing ? nothing : isolate(bracket,false)
    # Within a single log-convex segment the upward crossing is unique.
    # At higher knots U cannot decrease: sheath alone can exclude them.
    first_segment=ordinary===nothing ? 1 : searchsortedlast(knots,first(ordinary))+1
    if first_segment<length(knots) && (ordinary===nothing ||
            last(ordinary).target_power*sqrt(knots[first_segment]/first(ordinary))<=power*(1+1e-8))
        bracket=nothing
        # log U is convex in log T: the inverse-flux sublevel set is
        # convex in (log T,log U). Both powers are thus log-convex on
        # each segment. A positive pair of endpoints may hide a minimum.
        last_segment=ordinary===nothing ? length(knots)-1 :
            min(length(knots)-1,searchsortedlast(knots,first(ordinary)*(power*(1+1e-8)/last(ordinary).target_power)^2))
        upper=f(knots[last_segment+1];refine=true)
        for i in last_segment:-1:first_segment
            a,b=knots[i],knots[i+1]
            lower=f(a;refine=true)
            if upper>0
                if lower<=0
                    bracket=(a,b)
                    break
                end
                # U and sheath increase. Bound L(T)/T² by the smaller
                # endpoint on this power-law segment before refining.
                left=pressure_balance(a;refine=true)
                ratio=(coefficients[i+1]/coefficients[i])*(a/b)^2
                if left.target_power+left.radiation*min(1.,ratio)<=power*(1+1e-8)
                    l,h=log(a),log(b)
                    for _ in 1:72
                        x,y=(2l+h)/3,(l+2h)/3
                        tx,ty=exp(x),exp(y)
                        a<tx<ty<b || break
                        fx,fy=f(tx;refine=true),f(ty;refine=true)
                        if min(fx,fy)<0
                            bracket=(fy<0 ? ty : tx,b)
                            break
                        end
                        fx<fy ? (h=y) : (l=x)
                    end
                    bracket===nothing || break
                end
            end
            upper=lower
        end
        if bracket!==nothing
            ordinary=isolate(bracket,true)
            state=last(ordinary)
            abs((state.target_power+state.radiation)/power-1)<=1e-10 ||
                throw(DomainError(power,"two-zone branch refinement failed energy balance"))
        end
    end
    ordinary===nothing && throw(DomainError(power,"no stable two-zone exhaust solution within the atomic table"))
    T,result=ordinary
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
    (;fraction,target_area_m2=target_area,target_temperature=T,upstream_temperature=result.upstream,
        peak_flux=result.target_power/target_area,upstream_density=n,upstream_pressure=result.pressure,
        target_pressure=result.pressure*drag,parallel_heat_flux=q_up,target_ion_flux=result.ion_flux,
        target_density=result.target_density,neutral_drag=drag)
end

# For fixed drag and positive heat input, 0 <= d log U / d log T <= 1:
# inverse flux rises at fixed U but falls at fixed U/T. Thus n_target
# decreases, while the sonic power grows with log slope in [1/2,3/2].
function density_sol_root(balance,table,scale,power)
    geometry(t)=balance(t;refine=true,geometry_only=true)
    density(t)=geometry(t).target_density
    lo,hi=first(table.T),last(table.T)
    lower,upper=first(table.n),last(table.n)
    density(lo)>=lower && density(hi)<=upper ||
        throw(DomainError(power,"SOL density and temperature supports do not intersect"))
    function cut(level)
        a,b=lo,hi
        for _ in 1:80
            m=a+(b-a)/2
            a<m<b || break
            density(m)>level ? (a=m) : (b=m)
        end
        a,b
    end
    density(lo)>upper && (lo=last(cut(upper)))
    density(hi)<lower && (hi=first(cut(lower)))
    lo<hi || throw(DomainError(power,"unresolved SOL density support"))
    function residual(t)
        s=balance(t;refine=true)
        s.target_power+s.radiation-power
    end
    function rising_root(a,b)
        for _ in 1:72
            mid=a+(b-a)/2
            a<mid<b || break
            residual(mid)<=0 ? (a=mid) : (b=mid)
        end
        argmin(t->abs(residual(t)),(a,b))
    end
    # Each interval lies in one temperature cell. Intersect it with
    # every density cell touched by the monotone target path. Bilinear
    # log L and both partial derivatives take extrema at the corners.
    visits=Ref(0)
    function search(a,b,idx,depth)
        visits[]+=1
        visits[]<=8192 || throw(DomainError(power,"unresolved density-table SOL isolation"))
        left,right=geometry(a),geometry(b)
        nl,nh=right.target_density,left.target_density
        lower<=nl<=nh<=upper || throw(DomainError((nl,nh),"unresolved target density interval"))
        margin=256eps(Float64)*power
        left.target_power>power+margin && return nothing
        lmin=smin=Inf
        lmax=smax=-Inf
        for j in max(1,searchsortedfirst(table.n,nl)-1):min(length(table.n)-1,searchsortedlast(table.n,nh))
            n1,n2=table.n[j],table.n[j+1]
            nlo,nhi=max(nl,n1),min(nh,n2)
            for n in (nlo,nhi), t in (a,b)
                v=density_line_value(t,n,table)
                lmin=min(lmin,v)
                lmax=max(lmax,v)
            end
            z=table.z
            dx=log1p((table.T[idx+1]-table.T[idx])/table.T[idx])
            dy=log1p((n2-n1)/n1)
            sx(k)=(z[idx+1,k]-z[idx,k])/dx
            sy(k)=(z[k,j+1]-z[k,j])/dy
            smin=min(smin,min(sx(j),sx(j+1))-max(0.,2+max(sy(idx),sy(idx+1))))
            smax=max(smax,max(sx(j),sx(j+1))+max(0.,-2-min(sy(idx),sy(idx+1))))
        end
        rmin=scale*nl^2*lmin
        rmax=scale*nh^2*lmax
        left.target_power+rmin>power+margin && return nothing
        right.target_power+rmax<power-margin && return nothing
        if left.target_power/2+min(0.,smin)*rmax>margin
            return residual(a)<=0<residual(b) ? rising_root(a,b) : nothing
        end
        1.5right.target_power+smax*(smax<0 ? rmin : rmax)<-margin && return nothing
        mid=a+(b-a)/2
        depth<60 && a<mid<b || throw(DomainError((a,b),"unresolved density-dependent SOL turning point"))
        hot=search(mid,b,idx,depth+1)
        hot===nothing ? search(a,mid,idx,depth+1) : hot
    end
    for i in length(table.T)-1:-1:1
        a,b=max(lo,table.T[i]),min(hi,table.T[i+1])
        a<b || continue
        root=search(a,b,i,0)
        root===nothing || return root
    end
    throw(DomainError(power,"no stable two-zone exhaust in the density-temperature table"))
end
