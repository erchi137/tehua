# Dilute D/T gas in a single exterior shell. The fourth inventory is
# fast-neutral kinetic energy ABOVE inlet enthalpy, in particle keV.
# Exchange swaps an ion and an atom without creating a plasma particle.
function drive_domain(c,Te,ne)
    for (key,x) in (("electron_eV",Te),("density_m3",ne))
        range=get(c,key,nothing)
        range isa AbstractVector && length(range)==2 &&
            all(FusionConceptStage01.card_number,range) && 0<first(range)<=x<=last(range)<Inf ||
            throw(DomainError(x,"missing or exceeded drive domain: "*key))
    end
end

function drive_bound(c,err)
    limit=get(c,"independent_error_bound",nothing)
    FusionConceptStage01.card_number(limit) && 0<limit<1e-10 && 0<=err<=limit
end

# Independent action by subinterval Taylor integration, no Padé or squaring.
function drive_reference(A,y)
    n=max(1,ceil(Int,opnorm(A,Inf)*2))
    n<=4096 || throw(DomainError(n,"drive holdout stiffness exceeds verification range"))
    B=A/n
    z=copy(y)
    for _ in 1:n
        term=copy(z)
        for j in 1:20
            term=(B*term)/j
            z .+= term
        end
    end
    z
end

const valve_remaining_pairs=FusionConceptStage01.valve_remaining_pairs

# For an isolated, well-mixed tank any finite speed per unit volume k
# imposes q <= k N. The sign of (q/N)' is that of q' N + q^2.
# On a falling ramp with slope -a, N=N_end+(q^2-q_end^2)/(2a).
# The interior maximum, if present, has q^2=2a N_end-q_end^2.
# At complete finite-time depletion the
# one-sided ratio diverges, even when q goes to zero at the endpoint.
function isolated_valve_requirement(gas,start,stop,initial)
    schedule=gas["schedule"]
    peak=gas["peak_pairs_s"]
    isfinite(initial) && initial>=0 && isfinite(peak) && peak>=0 && 0<=start<stop<Inf ||
        throw(ArgumentError("invalid isolated valve interval"))
    if haskey(schedule,"startup_s") && haskey(schedule,"shutdown_s")
        schedule["startup_s"]+schedule["startup_ramp_s"]<=schedule["shutdown_s"]-schedule["shutdown_ramp_s"] ||
            throw(ArgumentError("overlapping valve ramps are not piecewise linear"))
    end
    knots=[start,stop]
    for (key,s) in (("startup",1),("shutdown",-1))
        haskey(schedule,key*"_s") || continue
        p=schedule[key*"_s"]
        h=schedule[key*"_ramp_s"]
        isfinite(p) && isfinite(h) && h>0 || throw(ArgumentError("invalid valve ramp"))
        for x in (p,p+s*h)
            start<x<stop && push!(knots,x)
        end
    end
    sort!(unique!(knots))
    remaining(t)=valve_remaining_pairs(schedule,peak,initial,start,t)
    remaining(stop)>=0 || throw(DomainError(initial,"total valve withdrawal exceeds initial stock"))
    flow(t)=peak*prod(haskey(schedule,k*"_s") ?
        clamp(s*(t-schedule[k*"_s"])/schedule[k*"_ramp_s"],0.,1.) : 1.
        for (k,s) in (("startup",1),("shutdown",-1)))
    bound=0.
    previous=start
    rows=NamedTuple[]
    for t in knots
        left=remaining(t)
        q=flow(t)
        left>=0 || throw(DomainError(left,"negative isolated valve inventory"))
        push!(rows,(;time_s=t,remaining_pairs=left,requested_pairs_s=q))
        if iszero(left) && (q>0 || (t>previous && remaining(previous)>left))
            return (;rows,limit="unbounded",depletion_s=t)
        end
        left>0 && (bound=max(bound,q/left))
        q0=flow(previous)
        if q0>q && left>0
            # Form the root in flow coordinates to avoid subtracting
            # two nearly equal times or two large cumulative withdrawals.
            T=Rational{BigInt}
            a=(T(q0)-T(q))/(T(t)-T(previous))
            critical=2a*T(left)-T(q)^2
            if T(q)^2<critical<T(q0)^2
                bound=max(bound,Float64(sqrt(BigFloat(a^2/critical))))
            end
        end
        previous=t
    end
    (;rows,limit="finite",minimum_speed_per_volume_s_inv=bound)
end

# A valve plenum is a partition of the metered reserve, not a second
# external fuel source. Thin orifice, isothermal separated atomic gases,
# free molecular flow (CERN-2013-007, vacuum technology). With total R,
# plenum N and outlet q, the inflow is C((R-N)/Vu-N/Vp).
# Enclose all intrastep return and withdrawal timings, including the
# exact valve exposure. The isotope loss rate is the parent's rate.
function molecular_valve_trajectory(installed,gas,steps,initial,loss,mass,temperature)
    T=Plant.FuelFloat
    vu=installed["upstream_m3"]
    vp=installed["plenum_m3"]
    area=installed["aperture_m2"]
    outlet=installed["outlet_m2"]
    sigma=installed["collision_area_upper_m2"]
    rating=installed["pressure_limit_Pa"]
    all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>0,
        (vu,vp,area,outlet,sigma,rating,temperature,mass,initial,gas["initial_pairs"])) &&
        !isempty(steps) && isfinite(loss) && loss>=0 && 0<=gas["peak_pairs_s"]<Inf ||
        throw(ArgumentError("invalid atomic supply installation"))
    # Areas are total open areas. Conductances add for independent thin,
    # equal circular holes; the collision length is the individual diameter.
    holes=get(installed,"aperture_count",1)
    outlets=get(installed,"outlet_count",1)
    all(n->n isa Integer && !(n isa Bool) && 0<n<=typemax(Int),(holes,outlets)) ||
        throw(ArgumentError("positive integral aperture and outlet counts required"))
    diameter(A,n)=T(sqrt((4T(A)/(T(π)*T(n))).value))
    inlet_diameter=diameter(area,holes)
    outlet_diameter=diameter(outlet,outlets)
    width=max(inlet_diameter,outlet_diameter)
    kT=T(1.380649e-23)*T(temperature)
    speed=T(sqrt(8*Float64(kT)/(π*mass)))
    C=T(area)*speed/4
    a=C/T(vu)
    b=a+C/T(vp)+T(loss)
    lo=hi=T(gas["initial_pairs"])
    R=T(initial)
    0<lo<R || throw(DomainError(lo,"initial plenum exceeds installed reserve"))
    schedule=gas["schedule"]
    knots=Float64[]
    for (key,s) in (("startup",1),("shutdown",-1))
        haskey(schedule,key*"_s") || continue
        t=schedule[key*"_s"];h=schedule[key*"_ramp_s"]
        append!(knots,(t,t+s*h))
    end
    flow(t)=T(gas["peak_pairs_s"])*prod(haskey(schedule,k*"_s") ?
        clamp(s*(t-schedule[k*"_s"])/schedule[k*"_ramp_s"],0.,1.) : 1.
        for (k,s) in (("startup",1),("shutdown",-1)))
    start=0.
    results=NamedTuple[]
    for step in steps
        left,right=step.start_s,step.end_s
        left==start && right>left && all(x->isfinite(x)&&x>=0,
            (step.admitted,step.supplied,step.withdrawn,step.reserve_end)) &&
            step.admitted<=step.withdrawn || throw(ArgumentError("unresolved reserve ports or clock"))
        dt=T(right-left)
        # The parent uses step-averaged delivery. Physical instantaneous
        # schedules can remove all withdrawals at the beginning of the step.
        lower=R*exp(-T(loss)*dt)-T(step.withdrawn)
        upper=R+T(step.supplied)
        if hasproperty(step,:lower) || hasproperty(step,:upper)
            lower=min(lower,T(step.lower))
            upper=max(upper,T(step.upper))
        end
        lower<=T(step.reserve_end)+T(1e-12)*R && T(step.reserve_end)<=upper+T(1e-12)*R ||
            throw(ArgumentError("inconsistent total reserve envelope"))
        initial_lo,initial_hi=lo,hi
        minimum_N,maximum_N=lo,hi
        peak=delivered=zero(T)
        times=sort!(unique!([left;filter(t->left<t<right,knots);right]))
        for (l,r) in zip(times,Iterators.drop(times,1))
            h=T(r-l);z=b*h
            m=if z<T(1e-5)
                s=one(T)/12
                for j=11:-1:3
                    s=(one(T)-z*s)/j
                end
                (one(T)-z*s)/2
            else
                (z-one(T)+exp(-z))/(z*z)
            end
            p=z<T(1e-5) ? one(T)-z*m : (one(T)-exp(-z))/z
            u,v=flow(l),flow(r)
            peak=max(peak,u,v)
            delivered+=h*(u+v)/2
            # Positive convolution of a piecewise linear outlet waveform.
            advance(y,s)=y+h*(p*(a*s-b*y-u)-m*(v-u))
            minimum_N=min(minimum_N,lo,advance(lo,lower)+h*m*(v-u)-h*p*(max(u,v)-u))
            maximum_N=max(maximum_N,hi,advance(hi,upper)+h*m*(v-u)+h*p*(u-min(u,v)))
            lo=advance(lo,lower);hi=advance(hi,upper)
            minimum_N=min(minimum_N,lo);maximum_N=max(maximum_N,hi)
        end
        isapprox(delivered,T(step.admitted);rtol=1e-10,atol=0) ||
            throw(ArgumentError("valve schedule differs from admitted isotope meter"))
        upstream_min=lower-maximum_N
        0<minimum_N<=lo<=hi<=maximum_N && upstream_min>0 ||
            throw(DomainError((minimum_N,upstream_min),"valve or upstream stock not continuously positive"))
        nmin=upstream_min/T(vu);nmax=(upper-minimum_N)/T(vu)
        pmin=minimum_N/T(vp);pmax=maximum_N/T(vp)
        max_density=max(nmax,pmax)
        kn=one(T)/(T(sqrt(2.))*max_density*T(sigma)*width)
        maxflow=T(outlet)*speed*pmin/4
        # Inventory and pressure bounds are necessary conditions only.
        # Availability destruction is not a wall plug metering credit.
        transfer_min=C*(nmin-pmax)*dt
        transfer_max=C*(nmax-pmin)*dt
        balance_low=lo-initial_hi+delivered+minimum_N*T(loss)*dt
        balance_high=hi-initial_lo+delivered+maximum_N*T(loss)*dt
        fmin,fmax=max(transfer_min,balance_low),min(transfer_max,balance_high)
        fmin<=fmax+eps(T)*max(R,one(T))*64 ||
            throw(ArgumentError("pressure and mass transfer intervals are disjoint"))
        push!(results,(;start_s=left,end_s=right,admitted_atoms=Float64(delivered),
            supplied_atoms=Float64(step.supplied),
            initial_atoms=Float64.((initial_lo,initial_hi)),final_atoms=Float64.((lo,hi)),
            plenum_extrema_atoms=Float64.((minimum_N,maximum_N)),
            upstream_lower_atoms=Float64(upstream_min),transfer_atoms=Float64.((fmin,max(fmin,fmax))),
            pressure_upper_Pa=Float64(max_density*kT),outlet_ceiling_lower_atoms_s=Float64(maxflow),
            requested_peak_atoms_s=Float64(peak),knudsen_lower=Float64(kn),
            pressure_head_lower_Pa=Float64((nmin-pmax)*kT),
            availability_loss_lower_J=Float64(nmin>pmax ? max(fmin,zero(T))*kT*log(nmin/pmax) : zero(T)),
            hydraulic_limits=kn>=10 && peak<=maxflow && max_density*kT<=rating && nmin>=pmax))
        R=T(step.reserve_end)
        start=right
    end
    (;rows=results,aperture_count=holes,outlet_count=outlets,
        aperture_diameter_m=Float64(inlet_diameter),outlet_diameter_m=Float64(outlet_diameter),
        conductance_m3_s=Float64(C),maximum_pressure_Pa=maximum(r.pressure_upper_Pa for r in results),
        minimum_upstream_atoms=minimum(r.upstream_lower_atoms for r in results),
        minimum_knudsen=minimum(r.knudsen_lower for r in results),
        availability_loss_lower_J=sum(r.availability_loss_lower_J for r in results),
        scope="passive atomic free-molecular aperture, necessary capacity only; no dissociation, thermalization, compression or efficiency credit")
end

function neutral_interval(initial,feed0,feed1,dt,ion,cx,h,E,c)
    rates=[c[k] for k in ("wall_s_inv","return_s_inv","pump_s_inv","escape_s_inv")]
    all(x->FusionConceptStage01.card_number(x) && x>=0,(initial...,rates...,feed0,feed1,ion,cx,h,E)) &&
        dt>0 && isfinite(dt) && E>=h && length(initial)==4 &&
        (initial[2]>0 || iszero(initial[4])) || throw(ArgumentError("invalid atomic inventory, clock or energy"))
    wall,back,pump,escape=rates
    loss=wall+pump+escape+ion
    A=zeros(15,15)
    A[1,1]=-loss-cx; A[1,3]=back
    A[2,1]=cx; A[2,2]=-loss
    A[3,1:3]=[wall,wall,-back]
    A[4,1]=cx*(E-h); A[4,4]=-loss
    A[5,1]=A[6,2]=A[7,4]=ion
    A[8,1]=cx
    A[9,1:2].=pump; A[10,1:2].=escape
    A[11,4]=pump; A[12,4]=escape; A[13,4]=wall
    A .*= dt
    A[1,14]=A[14,15]=1.
    y=[initial;zeros(9);dt*feed0;dt*(feed1-feed0)]
    ref=drive_reference(A,y)
    z=exp(A)*y
    total=sum(initial[1:3])+dt*(feed0+feed1)/2
    energy=total*h+initial[4]+z[8]*(E-h)
    remain=sum(z[1:3])+z[5]+z[6]+z[9]+z[10]
    output=h*remain+z[4]+z[7]+sum(z[11:13])
    scale=max(total,floatmin(Float64))
    escale=max(energy,floatmin(Float64))
    defect=max(abs(total-remain)/scale,abs(energy-output)/escale)
    err=maximum(abs(z[i]-ref[i])/(i in (4,7,11,12,13) ? escale : scale) for i=1:13)
    all(isfinite,z) && minimum(z[1:13])>=0 && defect<1e-10 ||
        throw(DomainError(defect,"neutral particle or energy balance failed"))
    (;state=z[1:4],ionized=z[5]+z[6],cx=z[8],pump=z[9],escape=z[10],
        wall_J=z[13]*Edge.keV_J,pump_J=(h*z[9]+z[11])*Edge.keV_J,
        escape_J=(h*z[10]+z[12])*Edge.keV_J,ion_J=(h*(z[5]+z[6])+z[7])*Edge.keV_J,
        cx_J=z[8]*(E-h)*Edge.keV_J,defect,err)
end

# Conditional comparison on a measured collision-frequency support. The
# first six coordinates are cold, fast and wall D/T; the last eight are
# ionization, pumping, escape and unlike-isotope gains (one pair each).
# Use nonnegative transfer counters so that both comparison systems remain
# cooperative. Signed CX is formed only after enclosing both directions.
function neutral_transfer_box(initial,seconds,source,ion,cx,contract,upper)
    T=Rational{BigInt}
    valid(x)=x isa Real && !(x isa Bool) && isfinite(x) && x>=0
    length(initial)==14 && all(valid,initial) && length(source)==length(ion)==2 && all(valid,source) &&
        seconds>0 && valid(seconds) && length(cx)==2 &&
        all(v->length(v)==2 && all(valid,v) && v[1]<=v[2],(ion,cx...)) ||
        throw(ArgumentError("invalid neutral comparison data"))
    A=neutral_transfer_matrix(ion,cx,contract,upper)
    h=T(seconds)
    B=h*A
    shift=-minimum(diag(B))
    B+=shift*I
    all(>=(0),B) || error("nonpositive comparison propagator")
    radius=max(shift,maximum(sum(B;dims=1)))
    if radius>1
        mid=(T(source[1])+T(source[2]))/2
        y=neutral_transfer_box(initial,h/2,(source[1],mid),ion,cx,contract,upper)
        return neutral_transfer_box(y,h/2,(mid,source[2]),ion,cx,contract,upper)
    end
    # exp(-shift) exp((1-u)B) exp(u*shift), u in [0,1].
    # Integrate both linear inlet basis functions analytically. Truncate
    # by total degree, bounding the omitted positive tail in the 1-norm.
    degree=14
    tail(r)=r^(degree+1)/factorial(big(degree+1))/(1-r/(degree+2))
    norm0=sum(T,initial)
    u,v=h*T(source[1]),h*T(source[2])
    coeff=zeros(T,degree+1)
    c=one(T)
    normal=zero(T)
    for n in 0:degree
        n>0 && (c*=n)
        normal+=shift^n/c
        for k in 0:n
            coeff[k+1]+=shift^(n-k)*((k+1)*u+(n-k+1)*v)/(c*(n+1)*(n+2))
        end
    end
    y=zeros(T,14)
    for k in degree:-1:0
        if k<degree
            next=zeros(T,14)
            for j in 1:14,i in 1:14
                iszero(B[i,j]) || (next[i]+=B[i,j]*y[j])
            end
            y=next
        end
        y.+=T.(initial)./factorial(big(k))
        y[1]+=coeff[k+1];y[2]+=coeff[k+1]
    end
    if upper
        y.+=tail(radius)*(norm0+u+v)
    else
        normal+=tail(shift)
    end
    map(x->Float64(x/normal,upper ? RoundUp : RoundDown),y)
end

function neutral_transfer_matrix(ion,cx,contract,upper)
    valid(x)=FusionConceptStage01.card_number(x) && x>=0
    T=Rational{BigInt}
    gain=upper ? 2 : 1
    loss=3-gain
    wall,release,pump,escape=map(("wall","return","pump","escape")) do key
        x=contract[key*"_s_inv"]
        valid(x) || throw(ArgumentError("invalid neutral transfer coefficient"))
        T(x)
    end
    A=zeros(T,14,14)
    for i in 1:2
        j=3-i
        A[i,4+i]=release
        A[4+i,4+i]=-release
        for k in (i,i+2)
            A[k,k]=-(wall+pump+escape+T(ion[loss]))
            A[4+i,k]=wall
            A[6+i,k]=T(ion[gain])
            A[8+i,k]=pump
            A[10+i,k]=escape
        end
        A[i,i]-=T(cx[i][loss])+T(cx[j][loss])
        A[i+2,i]=T(cx[i][gain])
        A[j+2,i]=T(cx[j][gain])
        A[12+i,i]=T(cx[j][gain])
    end
    A
end

# Enclose the continuous coefficient functions, not just their end
# samples. Densities, donor energies, electron temperatures and the
# receiving volume may vary independently within their recorded ranges.
# This is a numerical support, not an atomic cross-section uncertainty.
function neutral_rate_support(r,s,ratio)
    T=Rational{BigInt}
    positive(x)=FusionConceptStage01.card_number(x) && x>0 ||
        throw(ArgumentError("invalid neutral state for comparison"))
    function density(lo,hi,mesh)
        foreach(positive,(lo,hi,mesh))
        low,high=extrema((T(lo),T(hi),T(mesh)/ratio))
        low*min(one(T),ratio),high*max(one(T),ratio)
    end
    # Prove rational powers by integer comparison. The floating estimate
    # locates a bracket only, and cannot certify its own endpoints.
    function power(x,p,q)
        y=Float64(x)^(p/q)
        l=h=y
        target=x^p
        isfinite(y) && y>0 || throw(DomainError(y,"invalid rate factor"))
        while T(l)^q>target
            l=prevfloat(l)
        end
        while T(h)^q<target
            h=nextfloat(h)
        end
        T(l),T(h)
    end
    # Positive series for log(v), 1 <= v <= 2.
    function small_log(v)
        z=(v-1)/(v+1)
        total=zero(T)
        term=z
        for i in 1:18
            total+=2term/(2i-1)
            term*=z*z
        end
        total,total+2term/(37*(1-z*z))
    end
    function log_range(x)
        k=0
        while x>2
            x/=2
            k+=1
        end
        z=small_log(x).+k.*small_log(T(2))
        T(Float64(z[1],RoundDown)),T(Float64(z[2],RoundUp))
    end
    function decay(x)
        k=0
        while x>1//2
            x/=2
            k+=1
        end
        term=value=one(T)
        for i in 1:16
            term*=x/i
            value+=term
        end
        lo=inv(value+term*x/17/(1-x/18))
        hi=inv(value)
        for _ in 1:k
            lo=T(Float64(lo^2,RoundDown))
            hi=T(Float64(hi^2,RoundUp))
        end
        lo,hi
    end
    function outer(l,h,obs)
        all(x->FusionConceptStage01.card_number(x) && x>=0,obs) ||
            throw(ArgumentError("invalid measured frequency"))
        min(minimum(obs),Float64(l,RoundDown)),max(maximum(obs),Float64(h,RoundUp))
    end
    a,b=s["initial_electrons"],s["final_electrons"]
    nl,nh=density(a["ne_m3"],b["ne_m3"],r[1]["ne_m3"])
    t0,t1=extrema((a["Te_eV"],b["Te_eV"],r[1]["Te_eV"]))
    1<=t0<=t1<=2e4 || throw(ArgumentError("outside neutral ionization support"))
    u0,u1=T(13.6)/T(t1),T(13.6)/T(t0)
    ion=outer(nl*T(2.91e-14)*power(u0,39,100)[1]*decay(u1)[1]/(T(.232)+u1),
        nh*T(2.91e-14)*power(u1,39,100)[2]*decay(u0)[2]/(T(.232)+u0),
        (a["ion_s_inv"],b["ion_s_inv"],r[1]["ion_s_inv"]))
    cx=map(enumerate(("D","T"))) do (i,label)
        x,y=s[label]["donor_before"],s[label]["donor_after"]
        n0,n1=density(x["density_m3"],y["density_m3"],r[i]["donor_m3"])
        m=T((2.014,3.016)[i])
        e(t)=3T(1.380649e-23)*T(t)/(2T(Edge.keV_J)*m)
        l,h=extrema((e(x["temperature_K"]),e(y["temperature_K"]),T(r[i]["donor_keV"])/m))
        1//10000<=l<=h<=2000 || throw(ArgumentError("outside neutral CX support"))
        speed(E)=power(2*E*T(Edge.keV_J)/T(1.66053906660e-27),1,2)
        denom(E,j)=1+T(.038371)*E+T(3.8068e-6)*power(E,7,2)[j]+T(1.1832e-10)*power(E,27,5)[j]
        numerator(E,j)=T(3.2345e-20)*log_range(T(235.88)/E+T(2.3713))[j]
        outer(n0*numerator(h,1)*speed(l)[1]/denom(h,2),n1*numerator(l,2)*speed(h)[2]/denom(l,1),
            (x["cx_s_inv"],y["cx_s_inv"],r[i]["cx_s_inv"]))
    end
    (;ion,cx)
end

# For the trapezoidal comparison use the actual admitted pairs on
# each accepted step. Positivity of I+B and strict diagonal dominance
# of the Z-matrix I-B justify monotonicity separately at each endpoint.
function neutral_discrete_box(initial,seconds,admitted,ion,cx,contract,upper)
    T=Rational{BigInt}
    B=neutral_transfer_matrix(ion,cx,contract,upper)*(T(seconds)/2)
    B0=B[1:6,1:6]
    all(>=(0),I+B0) && all(i->1-B0[i,i]>sum(B0[i,j] for j in 1:6 if i!=j),1:6) ||
        throw(ArgumentError("nonpositive neutral trapezoid or unverified inverse"))
    y=T.(initial)
    rhs=(I+B0)*y[1:6]
    rhs[1]+=T(admitted)
    rhs[2]+=T(admitted)
    stock=(I-B0)\rhs
    counters=y[7:end]+B[7:end,1:6]*(stock+y[1:6])
    map(x->Float64(x,upper ? RoundUp : RoundDown),[stock;counters])
end

function neutral_effective_enclosure(main,windows,history,drive;projection=nothing)
    steps=main["steps"]
    !isempty(steps) && length(history)==length(windows)>0 &&
        all(iszero(main[k]["initial_atoms"]) for k in ("D","T")) ||
        throw(ArgumentError("missing common neutral start"))
    schedule=drive["schedule"]
    T=Rational{BigInt}
    cuts=T[]
    for (k,d) in (("startup",1),("shutdown",-1))
        haskey(schedule,k*"_s") || continue
        t=T(schedule[k*"_s"])
        ramp=T(schedule[k*"_ramp_s"])
        ramp>0 || throw(ArgumentError("invalid valve ramp"))
        append!(cuts,d>0 ? (t,t+ramp) : (t-ramp,t))
    end
    issorted(cuts) || throw(ArgumentError("overlapping neutral ramps"))
    flux(t)=T(drive["peak_pairs_s"])*prod(haskey(schedule,k*"_s") ?
        clamp(s*(T(t)-T(schedule[k*"_s"]))/T(schedule[k*"_ramp_s"]),zero(T),one(T)) : one(T)
        for (k,s) in (("startup",1),("shutdown",-1)))
    lo=zeros(14);hi=zeros(14)
    discrete_lo=zeros(14);discrete_hi=zeros(14)
    ratio=if projection!==nothing
        v=last(projection["initial_shell_sources"])["volume_m3"]
        mesh=last(projection["actual_shell_volumes_m3"])
        all(x->FusionConceptStage01.card_number(x) && x>0,(v,mesh)) ||
            throw(ArgumentError("invalid receiving volume"))
        T(v)/T(mesh)
    end
    index=1
    same(x,y)=isapprox(x,y;rtol=1e-12,atol=0)
    cursor=0.
    result=map(eachindex(history)) do j
        w=windows[j];r=history[j]
        substeps=NamedTuple[]
        continuous=zero(T)
        w["l5_steps"]==1 && w["mainline_steps"]>0 &&
            same(steps[index]["start_s"],w["start_s"]) && r[1]["ion_s_inv"]==r[2]["ion_s_inv"] ||
            throw(ArgumentError("misaligned neutral comparison"))
        for _ in 1:w["mainline_steps"]
            s=steps[index];index+=1
            a=s["start_s"];b=s["end_s"]
            a==cursor && b>a || throw(ArgumentError("discontinuous neutral clock"))
            cursor=b
            rates=extrema((r[1]["ion_s_inv"],s["initial_electrons"]["ion_s_inv"],s["final_electrons"]["ion_s_inv"]))
            cx=map(enumerate(("D","T"))) do (i,label)
                extrema((r[i]["cx_s_inv"],s[label]["donor_before"]["cx_s_inv"],s[label]["donor_after"]["cx_s_inv"]))
            end
            if ratio!==nothing
                support=neutral_rate_support(r,s,ratio)
                rates=support.ion
                cx=support.cx
                admitted=s["admitted_pairs"]
                s["step_method"]=="implicit_trapezoid" && FusionConceptStage01.card_number(admitted) && admitted>=0 ||
                    throw(ArgumentError("unsupported neutral time integrator or admission"))
                expected=(flux(a)+flux(b))*(T(b)-T(a))/2
                same(admitted,Float64(expected)) || throw(ArgumentError("unbound mainline valve admission"))
                discrete_lo=neutral_discrete_box(discrete_lo,T(b)-T(a),admitted,rates,cx,drive["contract"],false)
                discrete_hi=neutral_discrete_box(discrete_hi,T(b)-T(a),admitted,rates,cx,drive["contract"],true)
                push!(substeps,(;start_s=a,end_s=b,ion_s_inv=rates,cx_s_inv=cx,lo=discrete_lo,hi=discrete_hi))
            end
            # The exact sum of a break time and a ramp need not coincide
            # with its rounded output clock. Split before integration.
            left=T(a)
            for right in [filter(x->left<x<T(b),cuts);T(b)]
                left==right && continue
                q=(flux(left),flux(right))
            continuous+=sum(q)*(right-left)/2
                lo=neutral_transfer_box(lo,right-left,q,rates,cx,drive["contract"],false)
                hi=neutral_transfer_box(hi,right-left,q,rates,cx,drive["contract"],true)
                left=right
            end
        end
        same(steps[index-1]["end_s"],w["end_s"]) || throw(ArgumentError("incomplete common window"))
        if ratio!==nothing
            all(o->same(o["admitted"],Float64(continuous)),r) ||
                throw(ArgumentError("unbound L5 valve admission"))
        end
        eff(x,y,i)=T(x[6+i])+T(x[12+i])-T(y[15-i])
        effective=[(Float64(eff(lo,hi,i),RoundDown),Float64(eff(hi,lo,i),RoundUp)) for i in 1:2]
        ratio===nothing ? (;lo,hi,effective) : (;lo,hi,effective,substeps)
    end
    index==length(steps)+1 || throw(ArgumentError("trailing neutral steps"))
    scope=ratio===nothing ? "conditional on measured rate extrema and linear valve segments, no model or calibration bound" :
        "independent volume, density and temperature ranges, continuous linear valve and accepted trapezoid admissions; conditional model support only"
    (;steps=result,scope)
end

function neutral_support_audit(main,windows,history,drive,projection)
    support=neutral_effective_enclosure(main,windows,history,drive;projection)
    steps=main["steps"]
    count=0
    main_ports=zeros(8)
    l5_ports=zeros(8)
    l5_effective=zeros(2)
    outside=String[]
    function check(l,x,h,k)
        isfinite(x) && l<=x<=h || push!(outside,k)
    end
    for (j,v) in pairs(support.steps)
        for d in v.substeps
            count+=1
            for (i,k) in enumerate(("D","T"))
                obs=steps[count][k]
                for (n,key) in enumerate(("cold_atoms","fast_atoms","wall_atoms"))
                    pos=i+2(n-1)
                    check(d.lo[pos],obs[key],d.hi[pos],"main/$count/$k/$key")
                end
                for (n,key) in enumerate(("ionized","pump","escape","cx_gain"))
                    pos=i+2(n-1)
                    main_ports[pos]+=obs[key]
                    check(d.lo[pos+6],main_ports[pos],d.hi[pos+6],"main/$count/$k/$key")
                end
                peer=steps[count][i==1 ? "T" : "D"]
                obs["cx_donor"]==peer["cx_gain"] || push!(outside,"main/$count/$k/cx_transfer")
            end
        end
        for i in 1:2
            obs=history[j][i]
            for n in 1:3
                pos=i+2(n-1)
                check(v.lo[pos],obs["after"][n],v.hi[pos],"l5/$j/$i/$n")
            end
            for (n,key) in enumerate(("ionized","pump","escape","cx_gain"))
                pos=i+2(n-1)
                l5_ports[pos]+=obs[key]
                check(v.lo[pos+6],l5_ports[pos],v.hi[pos+6],"l5/$j/$i/$key")
            end
            obs["cx_donor"]==history[j][3-i]["cx_gain"] || push!(outside,"l5/$j/$i/cx_transfer")
            l5_effective[i]+=obs["ionized"]+obs["cx_gain"]-obs["cx_donor"]
            check(v.effective[i][1],l5_effective[i],v.effective[i][2],"l5/$j/$i/effective")
        end
    end
    (;support...,outside,mainline_steps=count,l5_steps=length(history),within_support=isempty(outside))
end

# Cold target approximation to resonant charge exchange. A cold atom of
# species i becomes an ion; the donor ion j becomes a fast neutral j.
# Integrate the full coupled state and its exposures on each ramp segment.
function neutral_isotope_interval(initial,feed0,feed1,dt,ion,cx,h,E,c;reference=nothing)
    wall,back,pump,escape=[c[k] for k in ("wall_s_inv","return_s_inv","pump_s_inv","escape_s_inv")]
    length(initial)==length(cx)==length(E)==2 && all(v->length(v)==4,initial) &&
        all(x->FusionConceptStage01.card_number(x) && x>=0,
            (initial[1]...,initial[2]...,wall,back,pump,escape,feed0,feed1,ion,cx...,h,E...)) &&
        all(>=(h),E) && all(v->v[2]>0 || iszero(v[4]),initial) && 0<dt<Inf ||
        throw(ArgumentError("invalid coupled neutral exposure"))
    loss=wall+pump+escape+ion
    A=zeros(18,18)
    for i=1:2
        k=4(i-1)
        A[k+1,k+1]=-loss-sum(cx)
        A[k+1,k+3]=back
        A[k+2,k+2]=-loss
        A[k+3,k+1:k+2].=wall
        A[k+3,k+3]=-back
        A[k+4,k+4]=-loss
        for j in (1,5)
            A[k+2,j]=cx[i]
            A[k+4,j]=cx[i]*(E[i]-h)
        end
    end
    A .*= dt
    for j=1:8
        A[j+8,j]=1.
    end
    A[1,17]=A[5,17]=A[17,18]=1.
    y=[initial[1];initial[2];zeros(8);dt*feed0;dt*(feed1-feed0)]
    z=exp(A)*y
    ref=drive_reference(A,y)
    admitted=dt*(feed0+feed1)/2
    map(1:2) do i
        k=4(i-1)
        other=3-i
        cold,fast,stored,excess=dt.*z[k+9:k+12]
        self=cold*cx[i]
        gain=cold*cx[other]
        donor=dt*z[4(other-1)+9]*cx[i]
        captured=self+donor
        state=z[k+1:k+4]
        mobile=cold+fast
        before=sum(initial[i][1:3])+admitted+donor
        after=sum(state[1:3])+mobile*(ion+pump+escape)+gain
        energy=initial[i][4]+captured*(E[i]-h)
        remaining=state[4]+excess*loss
        scale=max(before,floatmin(Float64))
        escale=max(energy,h*scale,floatmin(Float64))
        defect=max(abs(before-after)/scale,abs(energy-remaining)/escale)
        reference===nothing || push!(reference,(;state=ref[k+1:k+4],scale,escale))
        err=maximum(abs(z[k+j]-ref[k+j])/(j in (4,12) ? escale : scale) for j in (1,2,3,4,9,10,11,12))
        all(isfinite,z) && minimum(z[1:16])>=0 && defect<1e-10 ||
            throw(DomainError(defect,"coupled neutral isotope or energy imbalance"))
        (;state,ionized=ion*mobile,cx=captured,cx_self=self,cx_gain=gain,cx_donor=donor,
            wall_adsorbed=wall*mobile,wall_released=back*stored,
            pump=pump*mobile,escape=escape*mobile,wall_J=wall*excess*Edge.keV_J,
            pump_J=pump*(h*mobile+excess)*Edge.keV_J,escape_J=escape*(h*mobile+excess)*Edge.keV_J,
            ion_J=ion*(h*mobile+excess)*Edge.keV_J,cx_J=captured*(E[i]-h)*Edge.keV_J,defect,err)
    end
end

neutral_swap(r)=get(r,:cx_gain,0.)-get(r,:cx_donor,0.)

function neutral_step!(stock,gas,source,pop,g,a,b)
    c=gas.contract
    n=Edge.density_moment(pop)
    Te=1000*(2/3)*dot(g.energy,pop[:,4])/n[4]
    ne=n[4]*Edge.density_unit
    drive_domain(c,Te,ne)
    1<=Te<=2e4 || throw(DomainError(Te,"outside adopted Voronov H I range"))
    u=13.6/Te
    ion=ne*2.91e-14*u^0.39*exp(-u)/(.232+u)
    h=source.ion_enthalpy_J_per_pair/(2Edge.keV_J)
    knots=[a,b]
    for (key,sign) in (("startup",1),("shutdown",-1))
        haskey(gas.schedule,key*"_s") || continue
        t=gas.schedule[key*"_s"]
        for point in (t,t+sign*gas.schedule[key*"_ramp_s"])
            a<point<b && push!(knots,point)
        end
    end
    sort!(unique!(knots))
    valve(t)=gas.peak_pairs_s*prod(haskey(gas.schedule,k*"_s") ?
        clamp(s*(t-gas.schedule[k*"_s"])/gas.schedule[k*"_ramp_s"],0.,1.) : 1.
        for (k,s) in (("startup",1),("shutdown",-1)))
    E=[dot(g.energy,pop[:,i])/n[i] for i=1:2]
    cx=map(1:2) do i
        mass=(2.014,3.016)[i]
        sigma=FusionConceptStage01.hydrogen_resonant_cx_cross_section_m2(E[i]/mass)
        n[i]*Edge.density_unit*sigma*sqrt(2E[i]*Edge.keV_J/(mass*1.66053906660e-27))
    end
    before=deepcopy(stock)
    pieces=map(2:length(knots)) do j
        l,r=knots[j-1],knots[j]
        z=neutral_isotope_interval(stock,valve(l),valve(r),r-l,ion,cx,h,E,c)
        for i=1:2
            stock[i].=z[i].state
        end
        z
    end
    map(1:2) do i
        rows=getindex.(pieces,i)
        totals=(:ionized,:cx,:cx_self,:cx_gain,:cx_donor,:pump,:escape,:wall_adsorbed,:wall_released,
            :wall_J,:pump_J,:escape_J,:ion_J,:cx_J)
        sums=NamedTuple{totals}(Tuple(sum(getproperty(row,k) for row in rows) for k in totals))
        (;before=before[i],after=copy(stock[i]),admitted=gas.peak_pairs_s*rf_exposure(gas.schedule,a,b),sums...,
            Te_eV=Te,ne_m3=ne,ion_s_inv=ion,cx_s_inv=cx[i],donor_m3=n[i]*Edge.density_unit,donor_keV=E[i],cold_keV=h,
            defect=maximum(r.defect for r in rows),err=maximum(r.err for r in rows))
    end
end

function neutral_evidence!(gaps,gas,source,observations,ports,powers,elapsed,expected,before)
    rows=[last(r.shell_observations).neutral for r in observations]
    total(k,i)=sum(getproperty(row[i],k) for row in rows)
    number=[total(:ionized,i) for i=1:2]
    ionization=sum(number)*source.electron_ionization_J_per_pair/2
    heat=sum(total(:ion_J,i) for i=1:2)
    cx=sum(total(:cx_J,i) for i=1:2)
    measured=ports["edge_neutral_gas"]
    swaps=[sum(neutral_swap(r[i]) for r in rows) for i=1:2]
    swap_port=ports["neutral_cx_transfer"]
    all(isapprox(swap_port[i]*elapsed,swaps[i];rtol=1e-10,
        atol=1e-12*total(:cx,i)) for i=1:2) && iszero(swap_port[6]) ||
        throw(ArgumentError("wrong signed D/T charge exchange"))
    same(x,y)=isapprox(x,y;rtol=1e-10,atol=0)
    defect=maximum(z.defect for row in rows for z in row)
    err=maximum(z.err for row in rows for z in row)
    for i=1:2
        initial=sum(first(rows)[i].before[1:3])
        final=sum(last(rows)[i].after[1:3])
        defect=max(defect,abs(initial+expected-final-number[i]-swaps[i]-total(:pump,i)-total(:escape,i))/
            max(initial+expected,floatmin(Float64)))
    end
    conserved=defect<1e-10 && all(same.(measured[[1,2,5,6]].*elapsed,[number;2number[1]+3number[2];0.])) &&
        same(heat,powers["edge_neutral_gas"]*elapsed) && same(cx,-powers["neutral_cx_transfer"]*elapsed) &&
        same(ionization,-powers["external_SOL_ionization"]*elapsed)
    conserved || push!(gaps,"finite neutral particle, charge, CX or energy residual")
    bounded=drive_bound(gas.contract,err)
    bounded || push!(gaps,"finite neutral independent numerical error bound missing or exceeded")
    left=valve_remaining_pairs(gas.schedule,gas.peak_pairs_s,gas.initial_pairs,0.,last(observations).time_end_s)
    left>=0 || throw(DomainError(left,"atomic gas reservoir exhausted"))
    Dict{String,Any}("model"=>gas.model,"initial_pairs"=>before,"remaining_pairs"=>left,
        "admitted_pairs"=>expected,"ionized_atoms"=>number,"cx_net_ions"=>swaps,
        "effective_ions"=>number.+swaps,"cx_scope"=>"cold neutral targets, ion mean speed, hydrogenic velocity scaling",
        "electron_ionization_W"=>-ionization/elapsed,
        "inlet_enthalpy_W"=>heat/elapsed,"cx_W"=>cx/elapsed,"wall_W"=>sum(total(:wall_J,i) for i=1:2)/elapsed,
        "isotope_order"=>["D","T"],"state_units"=>["atoms","atoms","atoms","particle keV"],
        "trajectory"=>Receipts.portable_mhd(rows),"maximum_defect"=>defect,"independent_error"=>err,
        "model_contract_numerical_verified"=>conserved && bounded,"experimental_calibration_status"=>"unverified")
end

function ray_gauss(n)
    q=eigen(SymTridiagonal(zeros(n),[i/sqrt(4i^2-1) for i=1:n-1]))
    collect(zip((q.values.+1)./2,q.vectors[1,:].^2))
end
const RAY_QUADRATURE=ray_gauss(16)

# Fixed optical coefficient within each segment. Integrate the retarded
# pulse in space, splitting at every wavefront and ramp corner. A distinct
# flux-in minus flux-out minus line inventory calculation checks capture.
function ray_step(beam,a,b)
    t=beam.schedule
    peak=sum(beam.incident_shell_W)
    knots=[0.]
    for (key,sign) in (("startup",1),("shutdown",-1))
        haskey(t,key*"_s") || continue
        push!(knots,t[key*"_s"],t[key*"_s"]+sign*t[key*"_ramp_s"])
    end
    intensity(x)=x<0 ? 0. : prod(haskey(t,k*"_s") ?
        clamp(s*(x-t[k*"_s"])/t[k*"_ramp_s"],0.,1.) : 1.
        for (k,s) in (("startup",1),("shutdown",-1)))
    exposure(delay)=b<=delay ? 0. : rf_exposure(t,max(0.,a-delay),b-delay)
    captures=[NamedTuple[] for _ in beam.incident_shell_W]
    initial=final=transmitted=error_J=0.
    for ray in beam.rays
        P=peak*ray.weight
        v=ray.speed
        transmitted+=P*exp(-ray.tau)*exposure(ray.stop/v)
        for q in ray.segments
            cuts=[q.l,q.r]
            for time in (a,b),k in knots
                s=v*(time-k)
                q.l<s<q.r && push!(cuts,s)
            end
            pieces=ceil(Int,(q.r-q.l)*q.k/4)
            pieces<=512 || throw(DomainError(pieces,"optical quadrature exceeds supported thickness"))
            append!(cuts,[q.l+(q.r-q.l)*i/pieces for i=1:pieces-1])
            sort!(unique!(cuts))
            start=stop=captured=0.
            flux(s)=P*exp(-q.tau-q.k*(s-q.l))
            for (l,r) in zip(cuts,Iterators.drop(cuts,1)),(x,w) in RAY_QUADRATURE
                s=l+(r-l)*x
                dP=flux(s)*(r-l)*w
                captured+=dP*q.k*exposure(s/v)
                start+=dP*intensity(a-s/v)/v
                stop+=dP*intensity(b-s/v)/v
            end
            balance=flux(q.l)*exposure(q.l/v)-flux(q.r)*exposure(q.r/v)+start-stop
            error_J+=abs(balance-captured)
            initial+=start
            final+=stop
            captured>0 && b<=q.l/v && throw(DomainError(b,"premature ray capture"))
            push!(captures[q.shell],(;energy_J=ray.energy,captured_J=captured,pitch=ray.pitch,
                nearest_s=q.l/v,arrival_s=q.r/v))
        end
    end
    incident=peak*exposure(0.)
    total=sum(z.captured_J for rows in captures for z in rows)
    scale=max(initial+incident,floatmin(Float64))
    defect=abs(initial+incident-total-final-transmitted)/scale
    defect<1e-10 || throw(DomainError(defect,"ray flight energy residual"))
    (;captures,initial,final,incident,transmitted,total,defect,err=error_J/scale)
end

# At fixed geometry and speed the unknown absorption measure on one
# chord is nonnegative and has mass 1-exp(-tau). Its location is shared
# by every observation. Use exact rational arithmetic for the pulse and
# its delay breakpoints, including nearly coincident window boundaries.
_ray_q(x)=Rational{BigInt}(x)

function ray_pulse_kernel(schedule)
    haskey(schedule,"sin2_period_s") && throw(ArgumentError("ray kernel requires a ramp schedule"))
    knots=[_ray_q(0)]
    ramps=Tuple{Rational{BigInt},Rational{BigInt}}[]
    for (name,sign) in (("startup",1),("shutdown",-1))
        haskey(schedule,name*"_s") || continue
        start=_ray_q(schedule[name*"_s"])
        width=_ray_q(schedule[name*"_ramp_s"])
        width>0 || throw(ArgumentError("nonpositive beam ramp duration"))
        push!(ramps,(start,sign*width))
        push!(knots,start,start+sign*width)
    end
    sort!(unique!(filter!(x->x>=0,knots)))
    function intensity(t)
        t<0 && return zero(t)
        p=one(t)
        for (start,width) in ramps
            p*=clamp((t-start)/width,0,1)
        end
        p
    end
    # The product of two affine ramps can be quadratic. Simpson is
    # exact on each interval, including an overlap of the two ramps.
    area(a,b)=(b-a)*(intensity(a)+4intensity((a+b)/2)+intensity(b))/6
    cumulative=[zero(first(knots))]
    for i in 2:length(knots)
        push!(cumulative,last(cumulative)+area(knots[i-1],knots[i]))
    end
    function primitive(t)
        t<=0 && return zero(t)
        i=searchsortedlast(knots,t)
        cumulative[i]+area(knots[i],t)
    end
    (;knots,primitive)
end

# Bernstein coefficients enclose a cubic. Subdivide only pieces that
# can have interior extrema. Even at the depth limit retain the hull.
function ray_cubic_range(a,b,c,d,depth=0)
    lo,hi=minmax(a,d)
    if lo<=b<=hi && lo<=c<=hi
        return lo,hi
    elseif depth>=40
        return min(lo,b,c),max(hi,b,c)
    end
    u,v,w=(a+b)/2,(b+c)/2,(c+d)/2
    x,y=(u+v)/2,(v+w)/2
    mid=(x+y)/2
    l1,h1=ray_cubic_range(a,u,x,mid,depth+1)
    l2,h2=ray_cubic_range(mid,y,w,d,depth+1)
    min(l1,l2),max(h1,h2)
end

function ray_delay_range(pulse,events,left,right)
    cuts=[left,right]
    for (t,_) in events,k in pulse.knots
        left<t-k<right && push!(cuts,t-k)
    end
    sort!(unique!(cuts))
    value(d)=sum((w*pulse.primitive(t-d) for (t,w) in events);init=zero(d))
    lo=hi=value(left)
    for i in 2:length(cuts)
        l,r=cuts[i-1],cuts[i]
        a,b,c,d=value(l),value((2l+r)/3),value((l+2r)/3),value(r)
        lo=min(lo,a,d)
        hi=max(hi,a,d)
        if d-3c+3b-a==0
            # Quadratic on x in [-1,1], including the linear case.
            mid=(9*(b+c)-(a+d))/16
            q=(a+d)/2-mid
            slope=(d-a)/2
            if abs(slope)<2abs(q)
                stationary=mid-slope^2/(4q)
                lo=min(lo,stationary)
                hi=max(hi,stationary)
            end
        else
            u,v=27b-8a-d,27c-a-8d
            low,high=ray_cubic_range(a,(2u-v)/18,(2v-u)/18,d)
            lo=min(lo,low)
            hi=max(hi,high)
        end
    end
    lo,hi
end

"""Conditional bounds on a signed sum of step/shell captured energies.

Rows of weights correspond to windows (a,b); columns to physical shells.
Endpoint events cancel for adjoining equal weights. No independence of
shell opacities or repeated use of the same intercepted energy is assumed.
"""
function ray_joint_capture(beam,windows,weights)
    n=length(beam.incident_shell_W)
    size(weights)==(length(windows),n) && !isempty(windows) && n>0 &&
        all(FusionConceptStage01.card_number,weights) || throw(ArgumentError("invalid ray kernel weights"))
    pulse=ray_pulse_kernel(beam.schedule)
    events=[Dict{Rational{BigInt},Rational{BigInt}}() for _ in 1:n]
    for (i,(a,b)) in enumerate(windows)
        all(FusionConceptStage01.card_number,(a,b)) && 0<=a<b || throw(ArgumentError("invalid ray window"))
        for (time,sign) in ((a,-1),(b,1)),j in 1:n
            t=_ray_q(time)
            events[j][t]=get(events[j],t,zero(t))+sign*_ray_q(weights[i,j])
        end
    end
    foreach(e->filter!(kv->!iszero(last(kv)),e),events)
    sigma=beam.contract["relative_cross_section_error"]
    err=beam.contract["independent_error_bound"]
    0<sigma<1 && 0<err<1e-10 || throw(ArgumentError("missing optical or numerical bound"))
    peak=sum(_ray_q,beam.incident_shell_W)
    low=high=guard=zero(peak)
    for ray in beam.rays
        power=peak*_ray_q(ray.weight)
        v=_ray_q(ray.speed)
        ranges=[ray_delay_range(pulse,events[q.shell],_ray_q(q.l)/v,_ray_q(q.r)/v) for q in ray.segments]
        lo=minimum(first,ranges)
        hi=maximum(last,ranges)
        # Outward guard for conversion of optical depth and expm1.
        mass(x)=-expm1(-Float64(_ray_q(ray.tau)*(1+x)))
        m0=_ray_q(max(0.,prevfloat(mass(-_ray_q(sigma)),8)))
        m1=_ray_q(min(1.,nextfloat(mass(_ray_q(sigma)),8)))
        low+=power*lo*(lo<0 ? m1 : m0)
        high+=power*hi*(hi<0 ? m0 : m1)
        # Bound the absolute kernel before signed cancellation, counting
        # a shared incident exposure only once for unit partition weights.
        maximum_weight=maximum(sum((abs(w) for w in values(e));init=zero(peak))/2 for e in events)
        first_t=minimum(first,windows)
        last_t=maximum(last,windows)
        span=pulse.primitive(_ray_q(last_t))-pulse.primitive(_ray_q(first_t)-_ray_q(ray.stop)/v)
        guard+=power*maximum_weight*span*_ray_q(err)
    end
    Dict("lower_J"=>prevfloat(Float64(low-guard)),"upper_J"=>nextfloat(Float64(high+guard)),
        "numerical_allowance_J"=>nextfloat(Float64(guard)))
end

# Irrespective of how opacity varies in space or time, a straight ray
# captured in [a,b] must have left in [a-L/v,b]. One launch can be
# captured at most once. Union the support before summing over shells
# or times. No lower estimate of stopping or local calibration is used.
function ray_capture_support(beam,a,b)
    0<=a<b && isfinite(b) && !isempty(beam.rays) || throw(ArgumentError("invalid beam interval"))
    pulse=ray_pulse_kernel(beam.schedule)
    power=sum(_ray_q,beam.incident_shell_W)
    energy=zero(power)
    for r in beam.rays
        isfinite(r.speed) && isfinite(r.stop) && r.speed>0 && r.stop>0 &&
            isfinite(r.weight) && r.weight>0 || throw(ArgumentError("invalid beam launch"))
        earliest=_ray_q(a)-_ray_q(r.stop)/_ray_q(r.speed)
        energy+=power*_ray_q(r.weight)*(pulse.primitive(_ray_q(b))-pulse.primitive(earliest))
    end
    energy>=0 || throw(ArgumentError("negative beam support"))
    iszero(energy) ? 0. : nextfloat(Float64(energy))
end

function ray_joint_evidence(beam,observations,steps)
    windows=[(r.time_start_s,r.time_end_s) for r in observations]
    n=length(beam.incident_shell_W)
    m=length(steps)
    if any(i->last(windows[i-1])!=first(windows[i]),2:m)
        return Dict("status"=>"unavailable","reason"=>"noncontiguous beam observations")
    end
    shell=[sum((z.captured_J for z in step.captures[j]);init=0.) for step in steps,j in 1:n]
    function support(weights)
        interval=ray_joint_capture(beam,windows,weights)
        measured=sum(shell.*weights)
        Dict{String,Any}("weights"=>[collect(row) for row in eachrow(weights)],"observed_J"=>measured,
            "within_interval"=>interval["lower_J"]<=measured<=interval["upper_J"],interval...)
    end
    report=Dict{String,Any}("status"=>"conditional",
        "shared_opacity_source"=>get(beam.contract,"cross_section_source","unidentified"),
        "correlation"=>"one chord opacity per ray across all flight windows",
        "time_windows_s"=>[collect(w) for w in windows],
        "step_shell_capture_J"=>[collect(row) for row in eachrow(shell)],
        "whole_window"=>support(ones(Int,m,n)),
        "relative_chord_depth_error"=>beam.contract["relative_cross_section_error"],
        "scope"=>"shared nonnegative chord absorption, fixed speed and geometry; conditional capture only, no local calibration or electric credit")
    if m>1
        report["early_minus_late"]=support([i<=m÷2 ? 1 : -1 for i in 1:m,j in 1:n])
    end
    if n>1
        report["inner_minus_outer"]=support([j==1 ? 1 : j==n ? -1 : 0 for i in 1:m,j in 1:n])
    end
    report
end


# Reconstruct the installed resistive-return model from independent
# primitive ports. The transverse Spitzer coefficient is the one in
# Edge.core_step!, not a calibration of a parallel supply. See NRL
# Plasma Formulary (2023), pp. 30 and 35. The density-dependent
# alternative is only a Z=1 sensitivity at the measured state.
function ray_resistive_meter(observations,return_J)
    same(x,y)=isapprox(x,y;rtol=1e-12,atol=0)
    number=FusionConceptStage01.card_number
    positive(x)=number(x) && x>0
    energy=alternate=0.
    valid=true
    count=0
    for row in observations
        local_J=0.
        for (i,r) in enumerate(row.shell_observations)
            q=get(r,:resistive_return,nothing)
            q!==nothing && r.shell==i && all(positive,(q.electron_density_m3,q.electron_eV,q.ion_eV,q.dt_s,r.volume_m3)) &&
                number(q.current_density_A_m2) && number(q.work_J) && q.work_J>=0 &&
                isapprox(row.time_end_s-row.time_start_s,q.dt_s;rtol=1e-12,atol=4eps(row.time_end_s)) ||
                throw(ArgumentError("invalid resistive current state or clock"))
            weighted=q.current_density_A_m2^2*r.volume_m3*q.dt_s
            base=1.03e-4*weighted/(q.electron_eV*sqrt(q.electron_eV))
            same(16base,q.work_J) || throw(ArgumentError("resistive shell work differs"))
            local_J+=16base
            count+=1
            # n_e in cm^-3. The proton mass gives a conservative domain
            # check on Ti*me/mi for D and T. Do not extrapolate this branch.
            coulomb=24-log(sqrt(q.electron_density_m3/1e6)/q.electron_eV)
            valid &= q.ion_eV/1836 < 10 < q.electron_eV && coulomb>0 && isfinite(coulomb)
            alternate+=coulomb*base
        end
        same(local_J,row.heat.return_J) || throw(ArgumentError("resistive step work differs"))
        energy+=local_J
    end
    count>0 && same(energy,return_J) || throw(ArgumentError("integrated resistive work differs"))
    Dict{String,Any}("shell_steps"=>count,"resistive_work_J"=>energy,
        "Z1_variable_log_work_J"=>valid ? alternate : "outside_domain",
        "scope"=>"fixed kinetic state, transverse resistivity comparison only, included once in auxiliary heating")
end

function ray_supply_envelope(beam,steps,a,b,elapsed,return_J)
    c=beam.contract
    sigma=c["relative_cross_section_error"]
    eta=c["efficiency_absolute_error"]
    work=c["return_work_bound_J"]
    provenance=c["cross_section_source"]
    efficiency=beam.wall_plug_efficiency
    captured=sum(s.total for s in steps)
    incident=sum(s.incident for s in steps)
    same(x,y)=isapprox(x,y;rtol=1e-10,atol=0)
    tau=maximum(r.tau for r in beam.rays)
    factor=max((1+sigma)*exp(sigma*tau)-1,1-(1-sigma)*exp(-sigma*tau))
    uniform_W=min(captured*factor,incident+first(steps).initial*exp(sigma*tau))/elapsed
    # A chord-integrated opacity bound gives no local bound. For a ray
    # with flight time d, every delay samples [a,b-d], and none can
    # sample outside [a-d,b]. Integrate the common and union intervals
    # against the two Beer-Lambert limits, without assuming uniformity.
    0<=a<b && same(b-a,elapsed) || throw(ArgumentError("inconsistent beam exposure clock"))
    lower_J=upper_J=0.
    peak=sum(beam.incident_shell_W)
    for ray in beam.rays
        d=ray.stop/ray.speed
        common=b-d>a ? rf_exposure(beam.schedule,a,b-d) : 0.
        span=rf_exposure(beam.schedule,max(0.,a-d),b)
        guard=span*c["independent_error_bound"]
        lower_J+=peak*ray.weight*(common*(-expm1(-(1-sigma)*ray.tau))-guard)
        upper_J+=peak*ray.weight*(span*(-expm1(-(1+sigma)*ray.tau))+guard)
    end
    chord_W=nextfloat(max(captured-lower_J,upper_J-captured)/elapsed)
    capture_W=max(uniform_W,chord_W)
    efficiency_W=incident/elapsed*(inv(efficiency-eta)-inv(efficiency))
    return_W=(work+abs(return_J))/elapsed/(efficiency-eta)
    isfinite(capture_W+efficiency_W+return_W) || throw(ArgumentError("nonfinite beam envelope"))
    support_J=ray_capture_support(beam,a,b)
    support_error=_ray_q(c["independent_error_bound"])*_ray_q(support_J)
    cap=_ray_q(captured)
    unlimited=nextfloat(Float64((max(cap,_ray_q(support_J)-cap)+support_error)/_ray_q(elapsed)))
    # The supply meters incident energy, regardless of capture. Return
    # current is measured work, not a second grid export or beam refund.
    no_fit=Dict("capture_W"=>unlimited,"support_J"=>support_J,
        "efficiency_W"=>efficiency_W,"return_W"=>return_W,
        "electric_W"=>nextfloat(efficiency_W+return_W),
        "scope"=>"arbitrary single-pass absorption; conditional efficiency and return work")
    Dict{String,Any}("source"=>provenance,"capture_W"=>capture_W,"efficiency_W"=>efficiency_W,"return_W"=>return_W,
        "unrestricted_absorption"=>no_fit,
        "electric_W"=>efficiency_W+return_W+capture_W/(efficiency-eta),
        "uniform_opacity_W"=>uniform_W,"chord_opacity_W"=>chord_W,
        "scope"=>"fixed geometry and flight times, per-ray total optical depth; conditional total capture, not a shell calibration or joint plant bound")
end

function ray_evidence!(gaps,beam,source,observations,ports,powers,elapsed,return_J)
    steps=[last(r.shell_observations).flight for r in observations]
    c=beam.contract
    count=sum(z.captured_J/z.energy_J for s in steps for rows in s.captures for z in rows)
    incident=sum(s.incident for s in steps)
    transmitted=sum(s.transmitted for s in steps)
    captured=sum(s.total for s in steps)
    stored=last(steps).final-first(steps).initial
    cost=count*source.electron_ionization_J_per_pair/2
    d=ports["beam_particles_in"]
    same(x,y)=isapprox(x,y;rtol=1e-10,atol=0)
    conserved=all(same.(d.*elapsed,[count,0.,0.,0.,2count,0.])) &&
        same(-powers["beam_ionization"]*elapsed,cost) &&
        same(-powers["beam_shine_through"]*elapsed,transmitted) &&
        abs(powers["beam_flight_storage"]*elapsed+stored)<1e-10*max(incident+first(steps).initial,floatmin(Float64)) &&
        all(i->same(steps[i].initial,steps[i-1].final),2:length(steps))
    conserved || push!(gaps,"ray particle, charge, energy or flight storage mismatch")
    err=maximum(s.err for s in steps)
    bounded=drive_bound(c,err)
    bounded || push!(gaps,"ray independent numerical error bound missing or exceeded")
    sigma=get(c,"relative_cross_section_error",NaN)
    eta=get(c,"efficiency_absolute_error",NaN)
    work=get(c,"return_work_bound_J",NaN)
    efficiency=beam.wall_plug_efficiency
    provenance=get(c,"cross_section_source",nothing)
    optical=provenance isa AbstractString && !isempty(strip(provenance)) &&
        FusionConceptStage01.card_number(sigma) && 0<sigma<1
    optical || push!(gaps,"ray cross section provenance or uncertainty unavailable")
    supply=FusionConceptStage01.card_number(eta) && 0<eta<efficiency && efficiency+eta<=1
    supply || push!(gaps,"ray wall-plug uncertainty missing or outside efficiency domain")
    current=FusionConceptStage01.card_number(work) && 0<=abs(return_J)<=work
    current || push!(gaps,"ray return work unbounded or over budget")
    # For fixed absorber, pitch and speed, a fractional opacity change
    # multiplies the retarded local capture density by (1+d)exp(-d*tau).
    # Envelope all depths, retaining flight storage even after shutoff.
    envelope=if conserved && bounded && optical && supply && current
        ray_supply_envelope(beam,steps,first(observations).time_start_s,last(observations).time_end_s,elapsed,return_J)
    end
    result=Dict{String,Any}("incident_W"=>incident/elapsed,"captured_D_s"=>count/elapsed,
        "captured_kinetic_W"=>captured/elapsed,"shine_through_W"=>transmitted/elapsed,
        "initial_inflight_J"=>first(steps).initial,"final_inflight_J"=>last(steps).final,
        "electron_ionization_W"=>-cost/elapsed,"wall_plug_W"=>incident/elapsed/efficiency,
        "maximum_defect"=>maximum(s.defect for s in steps),"independent_error"=>err,
        "experimental_calibration_status"=>"unverified","return_work_bounded"=>current,
        "model_contract_numerical_verified"=>conserved && bounded && optical && supply && current)
    envelope===nothing || (result["power_envelope"]=envelope)
    envelope===nothing || (result["joint_chord_capture"]=ray_joint_evidence(beam,observations,steps))
    if get(source.drives,:parallel_circuit,"resistive_return")=="resistive_return"
        result["resistive_meter"]=ray_resistive_meter(observations,return_J)
    end
    result
end

function beam_power_allowance(w;unrestricted_absorption=false)
    feed=get(w,:fuel_input,nothing)
    feed isa AbstractDict && haskey(feed,"atomic_beam") || return (electric_W=0.,capture_W=0.)
    e=get(feed["atomic_beam"],"power_envelope",nothing)
    e===nothing && return nothing
    if unrestricted_absorption
        band=get(e,"unrestricted_absorption",nothing)
        band===nothing && return nothing
        return (;electric_W=band["electric_W"],capture_W=band["capture_W"],
            source=get(e,"source",nothing),support_J=band["support_J"],scope=band["scope"],
            efficiency_W=band["efficiency_W"],return_W=band["return_W"])
    end
    (;electric_W=e["electric_W"],capture_W=e["capture_W"],source=get(e,"source",nothing))
end
