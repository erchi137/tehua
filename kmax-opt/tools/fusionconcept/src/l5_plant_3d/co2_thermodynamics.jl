"""Second-order analytic chain rule in reduced density and inverse temperature.

This tiny two-variable jet evaluates derivatives of the declared Helmholtz
equation. It does not approximate them with temperature or density steps.
"""
struct ThermoJet
    value::Float64
    d::Float64
    t::Float64
    dd::Float64
    dt::Float64
    tt::Float64
end
ThermoJet(x::Real)=ThermoJet(Float64(x),0.,0.,0.,0.,0.)
Base.:+(a::ThermoJet,b::ThermoJet)=ThermoJet(a.value+b.value,a.d+b.d,a.t+b.t,a.dd+b.dd,a.dt+b.dt,a.tt+b.tt)
Base.:+(a::ThermoJet,b::Real)=a+ThermoJet(b)
Base.:+(a::Real,b::ThermoJet)=ThermoJet(a)+b
Base.:-(a::ThermoJet)=ThermoJet(-a.value,-a.d,-a.t,-a.dd,-a.dt,-a.tt)
Base.:-(a::ThermoJet,b::ThermoJet)=a+(-b)
Base.:-(a::ThermoJet,b::Real)=a+(-b)
Base.:-(a::Real,b::ThermoJet)=ThermoJet(a)+(-b)
Base.:*(a::ThermoJet,b::ThermoJet)=ThermoJet(a.value*b.value,a.d*b.value+a.value*b.d,
    a.t*b.value+a.value*b.t,a.dd*b.value+2a.d*b.d+a.value*b.dd,
    a.dt*b.value+a.d*b.t+a.t*b.d+a.value*b.dt,a.tt*b.value+2a.t*b.t+a.value*b.tt)
Base.:*(a::ThermoJet,b::Real)=a*ThermoJet(b)
Base.:*(a::Real,b::ThermoJet)=ThermoJet(a)*b
function thermo_compose(a,value,first,second)
    ThermoJet(value,first*a.d,first*a.t,second*a.d^2+first*a.dd,
        second*a.d*a.t+first*a.dt,second*a.t^2+first*a.tt)
end
Base.exp(a::ThermoJet)=thermo_compose(a,exp(a.value),exp(a.value),exp(a.value))
Base.log(a::ThermoJet)=thermo_compose(a,log(a.value),inv(a.value),-inv(a.value^2))
function Base.:^(a::ThermoJet,p::Real)
    p==0 && return ThermoJet(1.)
    p==1 && return a
    thermo_compose(a,a.value^p,p*a.value^(p-1),p*(p-1)*a.value^(p-2))
end
function thermo_abs_power(a::ThermoJet,p)
    p>2 || throw(ArgumentError("nonanalytic term needs exponent above two"))
    x=abs(a.value)
    thermo_compose(a,x^p,p*sign(a.value)*x^(p-1),p*(p-1)*x^(p-2))
end

const CO2_EOS_DATA = TOML.parsefile(joinpath(@__DIR__,"data","co2_span_wagner.toml"))
const CO2_TC = Float64(CO2_EOS_DATA["critical_temperature_K"])
const CO2_RHOC = Float64(CO2_EOS_DATA["critical_density_mol_m3"]*CO2_EOS_DATA["molar_mass_kg_mol"])
const CO2_R = Float64(CO2_EOS_DATA["gas_constant_J_mol_K"]/CO2_EOS_DATA["molar_mass_kg_mol"])
const CO2_POWER = let a=CO2_EOS_DATA["alphar"][1]
    collect(zip(Float64.(a["n"]),Float64.(a["d"]),Float64.(a["t"]),Float64.(a["l"])))
end
const CO2_GAUSSIAN = let a=CO2_EOS_DATA["alphar"][2]
    collect(zip((Float64.(a[k]) for k in ("n","d","t","eta","epsilon","beta","gamma"))...))
end
const CO2_NONANALYTIC = let a=CO2_EOS_DATA["alphar"][3]
    collect(zip((Float64.(a[k]) for k in ("n","a","b","beta","A","B","C","D"))...))
end
const CO2_IDEAL_LEAD = (sum(Float64(get(a,"a1",0.)) for a in CO2_EOS_DATA["alpha0"]),
    sum(Float64(get(a,"a2",0.)) for a in CO2_EOS_DATA["alpha0"]))
const CO2_IDEAL_LOG = Float64(CO2_EOS_DATA["alpha0"][2]["a"])
const CO2_IDEAL_PLANCK = let a=CO2_EOS_DATA["alpha0"][3]
    collect(zip(Float64.(a["n"]),Float64.(a["t"])))
end

function co2_helmholtz(delta,tau)
    delta>0 && tau>0 || throw(ArgumentError("positive reduced coordinates required"))
    d=ThermoJet(delta,1.,0.,0.,0.,0.);t=ThermoJet(tau,0.,1.,0.,0.,0.)
    ideal=log(d)+CO2_IDEAL_LEAD[1]+CO2_IDEAL_LEAD[2]*t+CO2_IDEAL_LOG*log(t)
    for (n,theta) in CO2_IDEAL_PLANCK;ideal+=n*log(1-exp(-theta*t));end
    residual=ThermoJet(0.)
    for (n,p,q,l) in CO2_POWER
        residual+=n*d^p*t^q*(l==0 ? ThermoJet(1.) : exp(-d^l))
    end
    for (n,p,q,eta,epsilon,beta,gamma) in CO2_GAUSSIAN
        residual+=n*d^p*t^q*exp(-eta*(d-epsilon)^2-beta*(t-gamma)^2)
    end
    for (n,a,b,beta,A,B,C,D) in CO2_NONANALYTIC
        theta=(1-t)+A*thermo_abs_power(d-1,inv(beta))
        Delta=theta^2+B*thermo_abs_power(d-1,2a)
        psi=exp(-C*(d-1)^2-D*(t-1)^2)
        residual+=n*Delta^b*d*psi
    end
    (;ideal,residual)
end

"""Span-Wagner CO2 thermodynamics, explicit SI and a single supercritical phase.

All 42 residual terms, including critical nonanalytic terms, are retained.
The exact critical point and subcritical multiphase region are outside this
plant implementation. The upper implementation domain is 1100 K / 80 MPa.
The fitted equation is a reference fluid model, not a first-principles EOS.
Coefficient source and license are retained in the adjacent data directory.
"""
function co2_density_state(T_K,rho_kg_m3;check_stability=true)
    T,rho=Float64(T_K),Float64(rho_kg_m3)
    CO2_TC<T<=1100 && rho>0 && isfinite(rho) || throw(DomainError((T,rho),"CO2 single-phase implementation domain"))
    delta=rho/CO2_RHOC;tau=CO2_TC/T
    alpha=co2_helmholtz(delta,tau);a0,ar=alpha.ideal,alpha.residual
    Z=1+delta*ar.d
    compressibility=1+2delta*ar.d+delta^2*ar.dd
    expansion=1+delta*ar.d-delta*tau*ar.dt
    p=rho*CO2_R*T*Z
    h=CO2_R*T*(1+tau*(a0.t+ar.t)+delta*ar.d)
    s=CO2_R*(tau*(a0.t+ar.t)-a0.value-ar.value)
    cv=-CO2_R*tau^2*(a0.tt+ar.tt)
    cp=cv+CO2_R*expansion^2/compressibility
    if check_stability
        compressibility>0 && cv>0 && cp>0 && p>0 || throw(DomainError((T,rho),"unstable CO2 thermodynamic state"))
    end
    (;temperature_K=T,density_kg_m3=rho,pressure_Pa=p,enthalpy_J_kg=h,
        entropy_J_kg_K=s,cp_J_kg_K=cp,cv_J_kg_K=cv,
        pressure_density_derivative=CO2_R*T*compressibility,
        pressure_temperature_derivative=rho*CO2_R*expansion,
        internal_energy_J_kg=h-p/rho,
        speed_of_sound_m_s=sqrt(CO2_R*T*(compressibility+CO2_R*expansion^2/cv)))
end

function try_co2_state(T_K,p_Pa)
    T,p=Float64(T_K),Float64(p_Pa)
    valid=CO2_TC<T<=1100 && 0<p<=8e7
    (;valid,margin_T_K=min(T-CO2_TC,1100.0-T),margin_p_Pa=min(p,8e7-p),
        state=valid ? co2_state(T,p) : nothing)
end

function co2_state(T_K,p_Pa;initial_density_kg_m3=nothing)
    T,p=Float64(T_K),Float64(p_Pa)
    CO2_TC<T<=1100 && 0<p<=8e7 || throw(DomainError((T,p),"CO2 T-p implementation domain"))
    lo=1e-12;hi=3CO2_RHOC
    co2_density_state(T,hi;check_stability=false).pressure_Pa>=p || error("CO2 density root not bracketed")
    guess=initial_density_kg_m3===nothing ? p/(CO2_R*T) : initial_density_kg_m3
    rho=clamp(guess,lo,hi)
    for _ in 1:100
        state=co2_density_state(T,rho;check_stability=false)
        f=state.pressure_Pa-p
        abs(f)<=2e-12*p && return co2_density_state(T,rho)
        if f>0;hi=rho;else;lo=rho;end
        trial=rho-f/state.pressure_density_derivative
        rho=lo<trial<hi && isfinite(trial) ? trial : (lo+hi)/2
    end
    error("CO2 density inversion did not converge")
end

function co2_temperature(p,value,quantity::Symbol;minimum_K=nextfloat(CO2_TC),maximum_K=1100.)
    quantity in (:enthalpy_J_kg,:entropy_J_kg_K) || throw(ArgumentError("CO2 inversion quantity"))
    lo=Float64(minimum_K);hi=Float64(maximum_K)
    slo=co2_state(lo,p);shi=co2_state(hi,p)
    getproperty(slo,quantity)<=value<=getproperty(shi,quantity) || throw(DomainError(value,"CO2 caloric root outside single-phase range"))
    vlo,vhi=getproperty(slo,quantity),getproperty(shi,quantity)
    weight=vhi>vlo ? (value-vlo)/(vhi-vlo) : 0.5
    T=lo+weight*(hi-lo)
    rho=(1-weight)*slo.density_kg_m3+weight*shi.density_kg_m3
    for _ in 1:80
        state=co2_state(T,p;initial_density_kg_m3=rho);f=getproperty(state,quantity)-value
        if abs(f)<=2e-11*max(abs(value),1.)
            # Isenthalpic pressure drops and both recuperator outlets
            # telescope only to the accuracy of each caloric inversion.
            # Polish h(T,p) inside the bracket using dh/dT|p = cp. Keep
            # the better physical state, never add a residual heat port.
            if quantity===:enthalpy_J_kg
                for _ in 1:2
                    abs(f)<=16eps(Float64)*max(abs(value),1.) && break
                    trial=state.temperature_K-f/state.cp_J_kg_K
                    lo<trial<hi && trial!=state.temperature_K || break
                    refined=co2_state(trial,p;initial_density_kg_m3=state.density_kg_m3)
                    next=refined.enthalpy_J_kg-value
                    abs(next)<abs(f) || break
                    state=refined
                    f=next
                end
            end
            return state
        end
        if f>0;hi=T;else;lo=T;end
        slope=quantity==:enthalpy_J_kg ? state.cp_J_kg_K : state.cp_J_kg_K/T
        trial=T-f/slope;T=lo<trial<hi ? trial : (lo+hi)/2
        rho=state.density_kg_m3
    end
    error("CO2 caloric inversion did not converge")
end
