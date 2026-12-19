const TRITIUM_ATOM_KG = 3.01604928132*1.66053906660e-27
const FUEL_YEAR_S = 365.25*86400.
const TRITIUM_COMPARTMENTS = (:plasma,:exhaust,:blanket_extraction,:processing,:reserve,:retention)
include("fuel_precision.jl")

"""Six physical inventories, prescribed constant operating demand and losses.

The burn rate and TBR must come from the burn and neutronics solvers. The
plasma starts at its required operating inventory; all downstream process
pools start empty. Injection compensates the actual burn, exhaust, plasma
decay and permeation. Retention is an explicit irrecoverable sixth pool;
its later radioactive decay is still counted. No tritium is recycled from
that pool. All residence times, losses and the reserve floor are inputs.

This linear model resolves inventory transients for constant reactor duty.
It does not assert that a changing requested burn can be sustained without
transient plasma dynamics; a duty change requires a new forcing segment.
"""
struct TritiumFuelCycle
    burn_atoms_s::Float64
    TBR::Float64
    burn_fraction::Float64
    residence_s::NTuple{4,Float64}
    permeation_s_inv::NTuple{5,Float64}
    half_life_s::Float64
    reserve_floor_kg::Float64
    edge_feed_atoms_s::Float64
    exhaust_recovery_fraction::Float64
    function TritiumFuelCycle(;burn_atoms_s,TBR,burn_fraction,residence_s,
        permeation_s_inv=(0.,0.,0.,0.,0.),half_life_s=12.32FUEL_YEAR_S,reserve_floor_kg=0.,
        edge_feed_atoms_s=0.,exhaust_recovery_fraction=1.)
        length(residence_s)==4 && length(permeation_s_inv)==5 &&
            all(x->isfinite(x)&&x>0,(burn_atoms_s,half_life_s,residence_s...)) &&
            isfinite(TBR) && TBR>=0 && isfinite(burn_fraction) && 0<burn_fraction<=1 &&
            0<=exhaust_recovery_fraction<=1 &&
            all(x->isfinite(x)&&x>=0,(reserve_floor_kg,edge_feed_atoms_s,permeation_s_inv...)) ||
            throw(ArgumentError("invalid tritium fuel-cycle inputs"))
        new(burn_atoms_s,TBR,burn_fraction,Tuple(Float64.(residence_s)),
            Tuple(Float64.(permeation_s_inv)),half_life_s,reserve_floor_kg,edge_feed_atoms_s,exhaust_recovery_fraction)
    end
end

function fuel_cycle_matrix(model::TritiumFuelCycle,::Type{T}=Float64) where {T<:AbstractFloat}
    lambda=log(T(2))/T(model.half_life_s)
    p,x,b,r=inv.(T.(model.residence_s));k=T.(model.permeation_s_inv)
    fraction=T(model.burn_fraction);breeding=T(model.TBR)
    burn_kg_s=T(model.burn_atoms_s)*T(TRITIUM_ATOM_KG)
    plasma=burn_kg_s/(fraction*p)
    core_feed=plasma*(p+lambda+k[1])
    edge_feed=T(model.edge_feed_atoms_s)*T(TRITIUM_ATOM_KG)
    feed=core_feed+edge_feed
    recover=T(model.exhaust_recovery_fraction)
    # Six pools + three independently integrated counters + affine one.
    A=zeros(T,10,10)
    for i in 1:6;A[i,i]=-lambda;A[9,i]=lambda;end
    for i in 1:5;A[i,i]-=k[i];A[6,i]+=k[i];end
    A[1,1]-=p;A[2,1]=(1-fraction)*p
    A[3,1]=breeding*fraction*p
    A[7,1]=fraction*p;A[8,1]=breeding*fraction*p
    A[2,2]-=x;A[4,2]=recover*x;A[6,2]+=(1-recover)*x;A[3,3]-=b;A[4,3]=b
    A[4,4]-=r;A[5,4]=r;A[1,10]=core_feed;A[2,10]=edge_feed;A[5,10]=-feed
    invariant=vcat(ones(T,6),T[1,-1,1,0])
    defect=vec(invariant'*A)
    norm(defect,Inf)<=16eps(T)*max(norm(A,Inf),floatmin(T)) ||
        error("fuel-cycle atomic invariant failed at assembly")
    (;A,lambda,plasma_kg=plasma,feed_kg_s=feed,core_feed_kg_s=core_feed,edge_feed_kg_s=edge_feed,burn_kg_s,invariant)
end

"""Stationary inventories of the six constant-duty pools, retaining any reserve deficit."""
function tritium_stationary_inventory(model,system=fuel_cycle_matrix(model,FuelFloat))
    A=system.A
    state=zeros(eltype(A),6)
    # Flow is lower triangular in compartment order. The affine column carries
    # both actual injections and their common debit to the reserve.
    for i in eachindex(state)
        state[i]=-(dot(A[i,1:i-1],state[1:i-1])+A[i,10])/A[i,i]
    end
    rates=A[1:6,1:6]*state+A[1:6,10]
    throughput=abs.(A[1:6,1:6])*abs.(state)+abs.(A[1:6,10])
    defect=maximum(abs.(rates)./max.(throughput,floatmin(eltype(A))))
    reserve_margin=state[5]-model.reserve_floor_kg
    processing_supply=A[5,4]*state[4]
    # Unit breeding response after extraction and processing losses.
    # The reserve floor itself also decays and permeates.
    extracted=A[4,3]/(-A[3,3])
    processed=A[5,4]/(-A[4,4])
    recovered=processed*A[4,2]*state[2]
    required=system.feed_kg_s-A[5,5]*model.reserve_floor_kg
    minimum_TBR=(required-recovered)/(system.burn_kg_s*extracted*processed)
    (;inventory_kg=Float64.(state),compartments=TRITIUM_COMPARTMENTS,
        processing_supply_kg_s=Float64(processing_supply),minimum_TBR=Float64(minimum_TBR),
        reserve_floor_surplus_kg_s=Float64(processing_supply-required),
        available_surplus_kg_s=Float64(processing_supply-system.feed_kg_s),
        reserve_margin_kg=Float64(reserve_margin),maximum_relative_rate_residual=Float64(defect),
        recoverable_exhaust_fraction=model.exhaust_recovery_fraction,
        sustainable=all(isfinite,state) && minimum(state)>=0 && reserve_margin>=0 && defect<1e-12)
end

"""Small stiff matrix exponential without clipping or conservation repair.

Binary scaling and a converged Taylor series are evaluated at 192 bits.
The elevated precision prevents repeated squaring across seconds-to-years
time scales from corrupting the independently integrated decay counters.
The generator and state propagation stay at elevated precision when the
physical recirculation is much larger than the net tritium consumption.
"""
function fuel_matrix_exponential(A,time_s)
    isfinite(time_s) && time_s>=0 || throw(ArgumentError("invalid fuel propagation time"))
    M=FuelFloat.(A).*FuelFloat(time_s);n=size(A,1)
    magnitude=opnorm(M,Inf)
    scaling=magnitude<=0.5 ? 0 : exponent(magnitude.value)+2
    M .= fuel_ldexp.(M,-scaling)
    term=Matrix{FuelFloat}(I,n,n);result=copy(term);converged=false
    for order in 1:256
        term=(term*M)/order;result+=term
        if opnorm(term,Inf)<=eps(FuelFloat)*opnorm(result,Inf)/8
            converged=true;break
        end
    end
    converged || error("fuel-cycle exponential did not converge")
    for _ in 1:scaling;result=result*result;end
    convert.(eltype(A),result)
end

function tritium_inventory_audit(initial_kg,final_kg,bred_kg,burned_kg,decayed_kg)
    F=FusionConceptStage01;SI=F.Types
    unit=SI.TypedPhysicalType(SI.parse_si_unit("1"),SI.FieldShape())
    atoms(kg)=F.TypedPhysicalValue(Float64(kg)/TRITIUM_ATOM_KG,unit)
    terms=Dict("bred_tritium"=>atoms(bred_kg),"burned_tritium"=>atoms(-burned_kg),
        "radioactive_decay"=>atoms(-decayed_kg))
    F.independent_balance(atoms(initial_kg),atoms(final_kg),terms;required=collect(keys(terms)),
        scale=max(initial_kg,final_kg,bred_kg,burned_kg,decayed_kg,floatmin(Float64))/TRITIUM_ATOM_KG,
        tolerance=1e-12)
end

# Time-weighted physical fluxes in kg/s, kept at fuel-model precision
# through the loss and cancellation terms.
# Keep incident and exhaust components in atoms until conversion in the
# precision of the fuel operator. A rate-only declaration still describes
# a constant forcing. The rate mirror cannot replace original counts.
# Component-resolved endpoint inventories and isotope exchange are
# integrated in atoms. Rate * duration can lose even a whole particle.
function tritium_port_parts(raw,k)
    raw isa AbstractDict ? raw[String(k)] : getproperty(raw,k)
end
function tritium_count_rate(parts,k,dt)
    value=if k==:neutral_storage_s
        a,ion,gain,donor,p,e=parts
        a-ion-(gain-donor)-p-e
    else
        foldl(+,parts)
    end
    value/dt
end
function tritium_integrated_parts(parts,k,T)
    if k==:neutral_storage_s
        a,ion,gain,donor,p,e=T.(parts)
        a-ion-gain+donor-p-e
    else
        sum(T,parts)
    end
end
function tritium_neutral_state(step,k)
    raw=get(step,:port_atoms,nothing)
    raw===nothing && return FuelFloat[getproperty(step,k),0.,0.]
    v=tritium_port_parts(raw,k)
    length(v)==3 && all(x->isfinite(x) && x>=0,v) && sum(v)==getproperty(step,k) ||
        throw(ArgumentError("inconsistent T neutral endpoint"))
    FuelFloat.(v)
end
function tritium_step_count(s,k)
    T=FuelFloat
    raw=get(s,:port_atoms,nothing)
    if raw!==nothing && k!=:bred_s
        parts=tritium_port_parts(raw,k)
        lengths=(;feed_s=2,pumped_s=2,escape_s=3,burn_s=1,neutral_storage_s=6)
        length(parts)==getproperty(lengths,k) && all(x->isfinite(x) && x>=0,parts) &&
            tritium_count_rate(parts,k,s.dt_s)==getproperty(s,k) ||
            throw(ArgumentError("T source components disagree with the step rate"))
        return tritium_integrated_parts(parts,k,T)
    end
    T(s.dt_s)*T(getproperty(s,k))
end

function tritium_port_means(steps)
    T=FuelFloat
    !isempty(steps) && all(s->isfinite(s.dt_s) && s.dt_s>0 &&
        all(x->isfinite(x) && x>=0,(s.feed_s,s.pumped_s,s.escape_s,s.burn_s)),steps) ||
        throw(ArgumentError("invalid tritium period or flux"))
    period=sum(T(s.dt_s) for s in steps)
    rate(k)=sum(tritium_step_count(s,k) for s in steps)*T(TRITIUM_ATOM_KG)/period
    feed,pump,escape,burn=rate.((:feed_s,:pumped_s,:escape_s,:burn_s))
    neutral=hasproperty(first(steps),:neutral_storage_s)
    all(s->all(k->hasproperty(s,k)==neutral,(:neutral_storage_s,:neutral_before,:neutral_after)),steps) ||
        throw(ArgumentError("partial neutral storage history"))
    max_defect=peak=variation=integral=endpoint_change=zero(T)
    component_change=zeros(T,3)
    if neutral
        all(s->isfinite(s.neutral_storage_s) && all(x->isfinite(x) && x>=0,(s.neutral_before,s.neutral_after)),steps) ||
            throw(ArgumentError("invalid neutral storage history"))
        origin=prior=tritium_neutral_state(first(steps),:neutral_before)
        previous=sum(origin)
        for s in steps
            start=tritium_neutral_state(s,:neutral_before)
            stop=tritium_neutral_state(s,:neutral_after)
            all(abs.(start.-prior).<=T(1e-10).*max.(start,prior)) ||
                throw(ArgumentError("discontinuous T neutral components"))
            prior=stop
            before,after=sum(start),sum(stop)
            change=tritium_step_count(s,:neutral_storage_s)
            residual=abs(before+change-after)
            residual<=T(1e-10)*max(before,after) ||
                throw(ArgumentError("neutral step transfer differs from inventory"))
            abs(previous-before)<=T(1e-10)*max(previous,before) ||
                throw(ArgumentError("discontinuous neutral storage history"))
            max_defect=max(max_defect,residual,abs(previous-before))
            previous=after
            peak=max(peak,before,after)
            variation+=abs(change)
            integral+=change
        end
        component_change=prior.-origin
        endpoint_change=sum(component_change)
    end
    storage=integral*T(TRITIUM_ATOM_KG)/period
    reset=iszero(integral) && all(iszero,component_change)
    # Residuals below measurement resolution cannot certify a fixed point
    # and are not evidence of a physically resolved secular drift either.
    resolved=max(abs(integral),abs(endpoint_change),maximum(abs,component_change))>T(1e-10)*max(peak,variation)
    (;period,feed,pump,escape,burn,storage,reset,resolved,max_defect,integral,endpoint_change)
end

function tritium_forcing_means(steps)
    m=tritium_port_means(steps)
    all(s->isfinite(s.bred_s) && s.bred_s>=0,steps) || throw(ArgumentError("invalid tritium breeding flux"))
    T=FuelFloat
    bred=sum(T(s.dt_s)*T(s.bred_s) for s in steps)*T(TRITIUM_ATOM_KG)/m.period
    merge(m,(;bred))
end

"""Necessary feed interval for repeated measured ports, never a feasible trajectory."""
function tritium_supply_interval(model::TritiumFuelCycle,steps;plasma_floor_kg=0.)
    supply_interval_from_means(model,tritium_forcing_means(steps),plasma_floor_kg)
end

# Unit response of the three downstream first-order pools. For a repeated
# duty the integral of each storage derivative vanishes. This threshold
# needs no guessed TBR and can therefore precede neutron transport.
function tritium_port_requirement(model,burn,pump,escape,plasma_floor_kg)
    isfinite(plasma_floor_kg) && plasma_floor_kg>=0 || throw(ArgumentError("invalid plasma floor"))
    T=FuelFloat
    half_life=hasproperty(model,:half_life_s) ? model.half_life_s : 12.32FUEL_YEAR_S
    floor=hasproperty(model,:reserve_floor_kg) ? model.reserve_floor_kg : 0.
    length(model.residence_s)==4 && length(model.permeation_s_inv)==5 &&
        all(x->isfinite(x)&&x>0,(half_life,model.residence_s...)) &&
        all(x->isfinite(x)&&x>=0,(floor,burn,pump,escape,model.permeation_s_inv...)) ||
        throw(ArgumentError("invalid tritium boundary or process rates"))
    λ=log(T(2))/T(half_life)
    k=T.(model.permeation_s_inv)
    u,v,w=(T(model.residence_s[i])*(λ+k[i]) for i in 2:4)
    ax,ab,ar=inv.((1+u,1+v,1+w))
    # Evaluate 1-ax*ar without subtracting nearly equal numbers.
    pump_loss=(u+w+u*w)*ax*ar
    p=(λ+k[1])*T(plasma_floor_kg)
    r=(λ+k[5])*T(floor)
    exhaust=pump+escape
    minimum_feed=exhaust+burn+p
    all_pumped_cost=burn+p+r+exhaust*pump_loss
    required=burn+p+r+escape+pump*pump_loss
    (;ax,ab,ar,p,r,exhaust,minimum_feed,required,all_pumped_cost)
end

"""Necessary conditions for the strictly positive periodic fuel solve, before neutron response.
The mean plasma and pumped pools are forced independently of blanket production.
Unknown breeding is left open. Never apply this test to a charged finite startup.
"""
function periodic_port_requirement(parameters,steps)
    m=tritium_port_means(steps)
    p=tritium_port_requirement(parameters,m.burn,m.pump,m.escape,0.)
    plasma=m.feed-p.minimum_feed-m.storage
    demand=max(zero(m.feed),m.feed+p.r-p.ax*p.ar*m.pump)/(p.ab*p.ar)
    status=!m.reset ? (m.resolved ? "neutral_drift" : "neutral_reset_unproven") :
        plasma<=0 ? "nonpositive_mean_plasma" : iszero(m.pump) ? "empty_pumped_pool" :
        "breeding_response_required"
    (;status,period_s=Float64(m.period),plasma_replenishment_kg_s=Float64(plasma),
        required_breeding_kg_s=Float64(demand),
        required_TBR=iszero(m.burn) ? "undefined_without_burn" : Float64(demand/m.burn))
end

"""Necessary pump handoff before neutron transport, independent of breeding.

For dN/dt=q-kN and q≥0 the periodic start is at least
exp(-kP)∫q dt/(1-exp(-kP)). Use exp(-u)≥1-u and kP≤u. During
startup the stock cannot exceed installed stock plus all measured pumping.
"""
function periodic_pump_reachability(parameters,warm,period,initial_pumped_kg)
    T=Rational{BigInt}
    isfinite(initial_pumped_kg) && initial_pumped_kg>=0 || throw(ArgumentError("invalid installed pump stock"))
    half_life=hasproperty(parameters,:half_life_s) ? parameters.half_life_s : 12.32FUEL_YEAR_S
    k=inv(T(parameters.residence_s[2]))+T(parameters.permeation_s_inv[2])+inv(T(half_life))
    u=k*sum(T(s.dt_s) for s in period)
    u>0 || throw(ArgumentError("invalid pump period or process rate"))
    function mass(s)
        raw=get(s,:port_atoms,nothing)
        atoms=raw===nothing ? T(s.pumped_s)*T(s.dt_s) : sum(T,tritium_port_parts(raw,:pumped_s))
        atoms>=0 || throw(ArgumentError("negative pump transfer"))
        atoms*T(TRITIUM_ATOM_KG)
    end
    available=T(initial_pumped_kg)+sum(mass,warm;init=zero(T))
    required=max(0,1-u)*sum(mass,period)/u
    upper=electric_endpoint(available,RoundUp)
    lower=electric_endpoint(required,RoundDown)
    (;startup_upper_kg=upper,periodic_lower_kg=lower,
        excluded=T(upper)<(1-T(1e-12))*T(lower),scope="necessary pumped subset only; no breeding credit")
end

function tritium_recovery_screen(parameters;burn_s,pump_s,cold_escape_s,cx_s,feed_s,plasma_floor_kg=0.)
    T=FuelFloat
    all(x->isfinite(x) && x>=0,(burn_s,pump_s,cold_escape_s,cx_s,feed_s)) ||
        throw(ArgumentError("invalid isotope ports"))
    burn,pump,cold,cx,feed=T.((burn_s,pump_s,cold_escape_s,cx_s,feed_s)).*T(TRITIUM_ATOM_KG)
    m=tritium_port_requirement(parameters,burn,pump,cold+cx,plasma_floor_kg)
    (;ax,ab,ar,r,required,minimum_feed,all_pumped_cost)=m
    ratio(x)=iszero(burn) ? "undefined_without_burn" : Float64(x/(ab*ar*burn))
    recovered=pump*ax*ar
    (;minimum_feed_kg_s=Float64(minimum_feed),measured_feed_kg_s=Float64(feed),
        plasma_loss_kg_s=Float64(m.p),reserve_floor_loss_kg_s=Float64(r),
        exhaust_survival=Float64(ax),extraction_survival=Float64(ab),processing_survival=Float64(ar),
        pump_return_kg_s=Float64(recovered),required_breeding_kg_s=Float64(required/(ab*ar)),
        minimum_TBR=ratio(required),measured_feed_required_TBR=ratio(max(zero(T),feed+r-recovered)),
        all_cx_collected_required_TBR=ratio(all_pumped_cost+cold*ax*ar),
        all_cold_collected_required_TBR=ratio(all_pumped_cost+cx*ax*ar),
        all_pumped_required_TBR=ratio(all_pumped_cost),
        scope="Necessary at repeated mean ports. Additional collection is hypothetical, not installed or credited.")
end

"""Necessary direct return capacity at fixed repeated mean exhaust.

An additional collector can intercept at most the specified part of the
loss stream. Captured gas outside the bypass goes to conventional treatment.
Per kg routed directly the gain over this optimistic reference is the
difference in survival, never the gross return. Capacity is measured in
incident T only. A mixed D/T stream requires additional throughput.
"""
function direct_return_requirement(model;burn_kg_s,pump_kg_s,escape_kg_s,bred_kg_s=nothing,
        plasma_floor_kg,collectable_kg_s=0.,survival=1.)
    T=FuelFloat
    valid(x)=isfinite(x) && x>=0 && !(x isa Bool)
    all(valid,(burn_kg_s,pump_kg_s,escape_kg_s,collectable_kg_s,survival)) &&
        (bred_kg_s===nothing || valid(bred_kg_s)) &&
        collectable_kg_s<=escape_kg_s && survival<=1 ||
        throw(ArgumentError("inconsistent direct return stream"))
    b,p,e,c,h=T.((burn_kg_s,pump_kg_s,escape_kg_s,collectable_kg_s,survival))
    m=tritium_port_requirement(model,b,p,e,plasma_floor_kg)
    available=p+c
    through=m.ax*m.ar
    increase=max(zero(T),h-through)
    # The conventional reference includes every potentially collected atom.
    demand=m.all_pumped_cost+(e-c)*through
    ratio(x)=iszero(b) ? "undefined_without_burn" : Float64(x/(b*m.ab*m.ar))
    limit=(;available_kg_s=Float64(available),additional_collection_kg_s=Float64(c),
        conventional_survival=Float64(through),bypass_survival=Float64(h),
        conventional_required_TBR=ratio(demand),best_required_TBR=ratio(demand-available*increase),
        scope="Conditional lower requirement for a repeated plasma with minimum feed. No bypass or additional recovery credited.")
    bred_kg_s===nothing && return limit
    shortfall=demand-T(bred_kg_s)*m.ab*m.ar
    remaining=shortfall-available*increase
    minimum_incident=shortfall<=0 ? 0. : remaining>0 ? "unattainable" : Float64(shortfall/increase)
    merge(limit,(;conventional_shortfall_kg_s=Float64(shortfall),best_shortfall_kg_s=Float64(remaining),
        minimum_incident_kg_s=minimum_incident))
end

function supply_interval_from_means(model,m,plasma_floor_kg)
    T=FuelFloat
    (;period,feed,pump,escape,burn,bred,storage,reset)=m
    (;ax,ab,ar,r,exhaust,minimum_feed,required,all_pumped_cost)=
        tritium_port_requirement(model,burn,pump,escape,plasma_floor_kg)
    maximum_feed=ar*(ax*pump+ab*bred)-r
    surplus=ab*ar*bred-required
    recovered_margin=ab*ar*bred-all_pumped_cost
    option(c)=direct_return_requirement(model;burn_kg_s=burn,pump_kg_s=pump,escape_kg_s=escape,
        bred_kg_s=bred,plasma_floor_kg,collectable_kg_s=c)
    ratio(x)=iszero(burn) ? "undefined_without_burn" : Float64(x/burn)
    escape_limit=iszero(exhaust) ? "no_exhaust" : recovered_margin<0 ? "none" :
        Float64(min(one(T),recovered_margin/(ax*ar*exhaust)))
    (;scope="necessary mean balance at fixed ports under hypothetical repetition, not a closed operating point",
        period_s=Float64(period),plasma_floor_kg=Float64(plasma_floor_kg),reserve_floor_kg=model.reserve_floor_kg,
        neutral_storage_kg_s=Float64(storage),neutral_reset=reset,
        neutral_integrated_change_atoms=Float64(m.integral),neutral_endpoint_change_atoms=Float64(m.endpoint_change),
        maximum_neutral_step_residual_atoms=Float64(m.max_defect),
        status=!reset ? (m.resolved ? "neutral_drift" : "neutral_reset_unproven") :
            surplus<0 ? "empty_interval" : "necessary_interval_only",
        actual_feed_kg_s=Float64(feed),minimum_feed_kg_s=Float64(minimum_feed),
        maximum_feed_kg_s=Float64(maximum_feed),supply_margin_kg_s=Float64(surplus),
        actual_feed_in_interval=reset && minimum_feed<=feed<=maximum_feed,
        pumped_kg_s=Float64(pump),escape_kg_s=Float64(escape),burn_kg_s=Float64(burn),bred_kg_s=Float64(bred),
        measured_TBR=ratio(bred),required_breeding_kg_s=Float64(required/(ab*ar)),
        required_TBR=ratio(required/(ab*ar)),all_pumped_required_breeding_kg_s=Float64(all_pumped_cost/(ab*ar)),
        all_pumped_required_TBR=ratio(all_pumped_cost/(ab*ar)),maximum_escape_fraction=escape_limit,
        ideal_bypass_of_pumped=option(zero(T)),ideal_bypass_with_full_collection=option(escape),
        lossless_all_pumped_margin_kg_s=Float64(bred-burn))
end

"""Necessary cycle averages for the measured, prescribed tritium ports.

Integrate the linear driven equations over a hypothetical repeated period.
All inventory changes, including the pumped subset, must vanish. A negative
mean precludes repetition. Positive means alone prove neither pointwise
supply nor recovery of the measured initial state.
"""
function tritium_periodic_mean(model::TritiumFuelCycle,steps)
    T=FuelFloat
    m=tritium_forcing_means(steps)
    (;period,feed,pump,escape,burn,bred,storage)=m
    λ=log(T(2))/T(model.half_life_s)
    k=T.(model.permeation_s_inv)
    _,x,b,r=inv.(T.(model.residence_s))
    plasma=(feed-pump-escape-burn-storage)/(λ+k[1])
    exhaust=(pump+escape)/(x+λ+k[2])
    pumped=pump/(x+λ+k[2])
    blanket=bred/(b+λ+k[3])
    processing=(x*pumped+b*blanket)/(r+λ+k[4])
    reserve=(r*processing-feed)/(λ+k[5])
    pools=[plasma,exhaust,blanket,processing,reserve]
    retention=(dot(collect(k),pools)+x*escape/(x+λ+k[2]))/λ
    push!(pools,retention)
    all(isfinite,Float64.(pools)) || throw(OverflowError("cycle mean tritium inventory"))
    (;inventory_kg=Float64.(pools),pumped_kg=Float64(pumped),period_s=Float64(period),
        supply_interval=supply_interval_from_means(model,m,0.),
        reserve_floor_surplus_kg_s=Float64(r*processing-feed-(λ+k[5])*T(model.reserve_floor_kg)),
        nonnegative_with_reserve_floor=minimum(pools)>=0 && reserve>=T(model.reserve_floor_kg))
end

function driven_fuel_operator(model,neutral)
    T=FuelFloat
    base=fuel_cycle_matrix(model,T)
    # 1:6 remain physical pools. 7:9 are counters. 10 is a subset of 2.
    # Constant columns 11:15 carry feed, pump, escape, burn and breeding.
    # An upstream valve can fill a separate finite neutral inventory.
    # Its measured signed accumulation is unavailable to plasma and pumps.
    # Passive integrals for pumped exhaust entering processing and the
    # mixed processing stream actually delivered back to the reserve.
    n=neutral ? 19 : 17
    A=zeros(T,n,n)
    if neutral
        A[1,16]=-1
        A[17,16]=1
    end
    A[1:9,1:9].=base.A[1:9,1:9]
    x=one(T)/T(model.residence_s[2])
    A[1,1]=-base.lambda-T(model.permeation_s_inv[1])
    A[2,1]=A[3,1]=A[7,1]=A[8,1]=0
    A[4,2]=0
    A[6,2]=T(model.permeation_s_inv[2])+x
    A[10,10]=A[2,2]
    A[4,10]=x
    A[n-1,10]=x
    A[n,4]=A[5,4]
    A[6,10]=-x
    A[1,11]=1;A[5,11]=-1
    A[1,12]=-1;A[2,12]=1;A[10,12]=1
    A[1,13]=-1;A[2,13]=1
    A[1,14]=-1;A[7,14]=1
    A[3,15]=1;A[8,15]=1
    invariant=vcat(base.invariant,zeros(T,n-10))
    neutral && (invariant[17]=1)
    norm(invariant'*A,Inf)<=16eps(T)*opnorm(A,Inf) || error("forced tritium invariant")
    A
end

function set_driven_ports!(y,step,neutral)
    T=FuelFloat
    atom=T(TRITIUM_ATOM_KG)
    rates=(step.feed_s,step.pumped_s,step.escape_s,step.burn_s,step.bred_s)
    dt=step.dt_s
    all(a->isfinite(a) && a>=0,rates) && isfinite(dt) && dt>0 ||
        throw(ArgumentError("invalid directed tritium flux or duration"))
    y[11:15].=T.(rates).*atom
    if hasproperty(step,:port_atoms)
        for (i,k) in enumerate((:feed_s,:pumped_s,:escape_s,:burn_s))
            y[10+i]=tritium_step_count(step,k)*atom/T(dt)
        end
    end
    hasproperty(step,:neutral_storage_s)==neutral || throw(ArgumentError("incomplete neutral history"))
    neutral && (y[16]=tritium_step_count(step,:neutral_storage_s)*atom/T(dt))
    dt
end

"""Fixed point of a repeated measured forcing, never an installed initial condition."""
function tritium_periodic_phase(model,steps)
    avg=tritium_periodic_mean(model,steps)
    reject(reason)=(;avg,established=false,reason)
    avg.supply_interval.neutral_reset || return reject(avg.supply_interval.status)
    avg.nonnegative_with_reserve_floor || return reject("infeasible_mean")
    neutral=hasproperty(first(steps),:neutral_storage_s)
    T=FuelFloat
    if neutral
        drift=sum(T(s.dt_s)*T(s.neutral_storage_s) for s in steps)
        isapprox(first(steps).neutral_before,last(steps).neutral_after;rtol=1e-10) &&
            abs(drift)<=T(1e-10)*T(first(steps).neutral_before) || return reject("neutral_drift")
    end
    A=driven_fuel_operator(model,neutral)
    # Only physical coordinates recur. Pumped exhaust is a subset, and
    # counters and imposed port amplitudes never enter the fixed point.
    ix=[1,2,10,3,4,5,6]
    M=Matrix{T}(I,7,7)
    y=zeros(T,size(A,1))
    previous=0.
    P=zeros(T,0,0)
    for s in steps
        dt=set_driven_ports!(y,s,neutral)
        if dt!=previous
            P=fuel_matrix_exponential(A,dt)
            previous=dt
        end
        M=P[ix,ix]*M
        y=P*y
    end
    initial=zeros(T,7)
    for i in eachindex(ix)
        gap=one(T)-M[i,i]
        gap>0 || return reject("unresolved_decay")
        initial[i]=(y[ix[i]]+dot(view(M,i,1:i-1),view(initial,1:i-1)))/gap
    end
    all(isfinite,Float64.(initial)) || return reject("unresolved_inventory")
    initial_kg=initial[[1,2,4,5,6,7]]
    initial_pumped_kg=initial[3]
    candidate=(;avg,initial_kg=Float64.(initial_kg),initial_pumped_kg=Float64(initial_pumped_kg))
    minimum(initial)>=0 || return (;candidate...,established=false,reason="negative_fixed_point")
    initial[3]<=initial[2] || return (;candidate...,established=false,reason="pump_partition")
    endpoint=copy(initial)
    minima=copy(initial)
    function sample(_,before,operator,after)
        endpoint.=after[ix]
        minima.=min.(minima,endpoint)
    end
    tr=try
        tritium_driven_trajectory(model,steps;initial_kg,initial_pumped_kg,overlap=sample)
    catch err
        err isa DomainError || rethrow()
        return (;candidate...,established=false,reason="infeasible_phase_inventory")
    end
    defect=maximum(abs.(endpoint.-initial)./max.(abs.(initial),floatmin(T)))
    reason=defect>=T(1e-12) || tr.maximum_atomic_relative_defect>=1e-12 ? "unresolved_balance" :
        !tr.sampled_supply_feasible ? "reserve_shortage" :
        !tr.continuous_supply_established ? "unresolved_continuous_supply" : "computed"
    (;candidate...,established=reason=="computed",reason,
        minimum_sampled_kg=Float64.(minima[[1,2,4,5,6,7]]),minimum_pumped_kg=Float64(minima[3]),
        fixed_point_relative_defect=Float64(defect),tr.maximum_atomic_relative_defect,
        tr.continuous_reserve_lower_kg)
end

"""Necessary test for two measured drives to share one installed blanket.

For B' = q - k B the initial contribution cancels exactly between
warmups. Over a repeated period the response to the nonnegative source
difference is D/(1-exp(-kP)), where D is its decay-weighted integral.
Only forward integrals are used. An inconclusive test never certifies
startup, supply or recurrence.
"""
function tritium_common_handoff(model,steps,lower,cycles,preheat)
    length(steps)==length(lower) && 1<=preheat<=length(cycles)-2 ||
        throw(ArgumentError("common handoff needs warmup and two observation periods"))
    cursor=1
    for ix in cycles
        first(ix)==cursor && issorted(ix) && allunique(ix) && last(ix)>cursor ||
            throw(ArgumentError("noncontiguous common handoff"))
        cursor=last(ix)
    end
    cursor==length(steps)+1 || throw(ArgumentError("incomplete common handoff"))
    T=Rational{BigInt}
    valid(x)=x isa Real && !(x isa Bool) && isfinite(x)
    all(valid(r.dt_s) && r.dt_s>0 && valid(r.bred_s) && valid(l) && 0<=l<=r.bred_s
        for (r,l) in zip(steps,lower)) || throw(ArgumentError("invalid lower blanket history"))
    i=last(cycles[preheat])
    j=last(cycles[preheat+1])-1
    diff_atoms(n)=T(steps[n].dt_s)*(T(steps[n].bred_s)-T(lower[n]))
    warm=sum(diff_atoms,1:i-1)
    delta=sum(diff_atoms,i:j)
    both=sum(T(steps[n].dt_s)*(T(steps[n].bred_s)+T(lower[n])) for n in i:j)
    period=sum(T(steps[n].dt_s) for n in i:j)
    # 1/2 < log(2) < 1. For v <= kP <= u, exp(-kP) >= 1-u,
    # and v/(1+v) <= 1-exp(-kP) <= u.
    drain=inv(T(model.residence_s[3]))+T(model.permeation_s_inv[3])
    v=period*(drain+inv(2T(model.half_life_s)))
    u=period*(drain+inv(T(model.half_life_s)))
    gap=max(0,(1-u)*delta/u-warm)
    tolerance=T(1e-12)*both*(1+v)/v
    # Both original handoffs must meet the strict relative tolerance.
    # This bound concerns the exact physical trajectories with the
    # recorded rates. Numerical proximity never certifies a handoff.
    lo=electric_endpoint(T(gap),RoundDown)
    hi=electric_endpoint(tolerance,RoundUp)
    (;excluded=lo>hi,required_separation_lower_atoms=lo,permitted_separation_upper_atoms=hi,
        warm_difference_upper_atoms=electric_endpoint(warm,RoundUp),
        period_s=Float64(period),first_observed_step=i,last_observed_step=j,
        scope="necessary shared blanket handoff for these two piecewise constant histories")
end

"""Compare independent fixed points with the declared physical startup.

Never infer installed stocks by inverting a dissipative warmup. Replay all
ports from the same installed state under nominal and adverse breeding.
"""
function tritium_periodic_start(model,steps,cycles;preheat_cycles,rtol,initial_kg,initial_pumped_kg)
    1<=preheat_cycles<=length(cycles)-2 && 0<rtol<=1e-2 ||
        throw(ArgumentError("periodic startup needs warmup and two observation cycles"))
    cursor=1
    for ix in cycles
        first(ix)==cursor && last(ix)>cursor || throw(ArgumentError("discontinuous fuel periods"))
        cursor=last(ix)
    end
    cursor==length(steps)+1 || throw(ArgumentError("incomplete fuel clock"))
    observed=view(cycles,preheat_cycles+1:length(cycles))
    periods=map(observed) do ix
        part=view(steps,first(ix):last(ix)-1)
        interval=tritium_supply_interval(model,part)
        interval.actual_feed_in_interval || throw(DomainError(interval,"measured feed outside supply interval"))
        q=tritium_periodic_phase(model,part)
        q.established || throw(DomainError(q.reason,"unresolved fuel fixed point"))
        min(minimum(q.minimum_sampled_kg),q.minimum_pumped_kg,q.continuous_reserve_lower_kg)>0 ||
            throw(DomainError(q.minimum_sampled_kg,"strictly positive continuous fuel inventory required"))
        q
    end
    seed=first(periods)
    stop=last(cycles[preheat_cycles])-1
    length(initial_kg)==6 && all(x->isfinite(x) && x>=0,initial_kg) &&
        isfinite(initial_pumped_kg) && 0<=initial_pumped_kg<=initial_kg[2] &&
        initial_kg[5]>=model.reserve_floor_kg ||
        throw(DomainError(initial_kg,"invalid installed fuel inventory"))
    tr=tritium_driven_trajectory(model,steps;initial_kg,initial_pumped_kg)
    target=[seed.initial_kg;seed.initial_pumped_kg]
    reached=[tr.states[stop].inventory_kg;tr.states[stop].pumped_kg]
    handoff=maximum(abs.(reached.-target)./target)
    handoff<1e-12 || throw(DomainError(handoff,"warmup misses the periodic phase"))
    tr.continuous_supply_established && tr.continuous_reserve_lower_kg>0 &&
        tr.maximum_atomic_relative_defect<1e-12 &&
        all(r->min(minimum(r.inventory_kg),r.pumped_kg)>0,tr.states) ||
        throw(DomainError(tr.minimum_sampled_reserve_kg,"nonpositive or unbalanced fuel replay"))
    mismatch=maximum(eachindex(observed)) do i
        j=first(observed[i])-1
        actual=[tr.states[j].inventory_kg;tr.states[j].pumped_kg]
        needed=[periods[i].initial_kg;periods[i].initial_pumped_kg]
        maximum(abs.(actual.-needed)./max.(actual,needed))
    end
    mismatch<=rtol || throw(DomainError(mismatch,"replayed inventory differs from periodic demand"))
    (;initial_kg,initial_pumped_kg,warmup_target_kg=target,warmup_relative_defect=handoff,maximum_phase_mismatch=mismatch,
        minimum_reserve_kg=tr.continuous_reserve_lower_kg,
        maximum_map_defect=maximum(x.fixed_point_relative_defect for x in periods))
end

# Propagate disjoint source contributions through exactly the same delayed
# stages as the physical trajectory. The output coordinate is a passive
# counter, reset for each interval. These tracers never feed the plant.
function processing_sources(P,before,after,tagged,stages,drives,counter)
    T=FuelFloat
    output=zeros(T,size(tagged,2))
    n=length(stages)
    for (i,k) in enumerate(drives)
        tagged[n+i,n+i]=before[k]
    end
    cols=[stages;drives]
    # Separating the counters here avoids subtracting a large accumulated
    # return to estimate a small new pulse.
    output.=vec(P[counter:counter,cols]*tagged)
    tagged[1:n,:].=P[stages,cols]*tagged
    minimum(tagged)>=0 && minimum(output)>=0 ||
        throw(DomainError("negative processing contribution"))
    for (j,k) in enumerate(stages)
        isapprox(sum(@view tagged[j,:]),after[k];rtol=1e-12,atol=zero(T)) ||
            error("processing inventory differs from source sum")
    end
    abs(sum(output)-(after[counter]-before[counter]))<=
        128eps(T)*max(after[counter],before[counter])+T(1e-12)*sum(output) ||
        error("reserve transfer differs from source sum")
    output
end

# y' >= diagonal*y + source, diagonal < 0. Keep the small-step
# integral accurate even when the decay time is many years.
function fuel_step_floor(initial,diagonal,source,dt)
    initial+min(zero(initial),diagonal*initial+source)*(expm1(diagonal*dt)/diagonal)
end

# With measured pump and processing rates held piecewise constant, the
# reserve is scalar with loss k. A nonnegative pulse of integral W debits
# between W exp(-k dt) and W at the endpoint. Carry both extremes forward,
# including across startup. At an interior time no delivery is guaranteed.
function fuel_pulse_envelope(lo,hi,decay,credit,withdrawn,delivered)
    zero(decay)<=decay<=one(decay) && credit>=0 && withdrawn>=0 ||
        throw(ArgumentError("invalid nonnegative reserve inputs"))
    lower=min(lo,lo*decay)-withdrawn
    # Credit is discounted to the endpoint. A fast processor can
    # deliver most of its charge before that time.
    upper=max(hi,hi*decay)+delivered
    (;lower,upper,lo=lo*decay+credit-withdrawn,hi=hi*decay+credit-decay*withdrawn)
end

"""Propagate the existing six tritium pools on measured piecewise constant fluxes.

The kinetic ledger replaces the constant-duty plasma throughput law during
this replay. The first residence time is then an independent consistency
check at the caller. Downstream residence, decay and permeation retain the
same operator. Track the recoverable share of the exhaust separately so that
a change in today's pump fraction cannot reclassify trapped material.
"""
function tritium_driven_trajectory(model::TritiumFuelCycle,steps;initial_kg,initial_pumped_kg,overlap=nothing,resume=nothing,reserve_ports=nothing)
    length(initial_kg)==6 && !isempty(steps) && all(x->isfinite(x) && x>=0,initial_kg) &&
        isfinite(initial_pumped_kg) && 0<=initial_pumped_kg<=initial_kg[2] ||
        throw(ArgumentError("invalid initial cycle inventory or pump partition"))
    T=FuelFloat
    neutral=hasproperty(first(steps),:neutral_storage_s)
    A=driven_fuel_operator(model,neutral)
    n=size(A,1)
    y=zeros(T,n)
    y[1:6].=initial_kg;y[10]=initial_pumped_kg
    neutral && (y[17]=sum(tritium_neutral_state(first(steps),:neutral_before))*T(TRITIUM_ATOM_KG))
    initial=sum(y[1:6])+(neutral ? y[17] : zero(T))
    rows=NamedTuple[]
    atom=T(TRITIUM_ATOM_KG)
    previous=0.
    propagator=zeros(T,0,0)
    tags=zeros(T,5,5)
    for (i,j) in enumerate((10,3,4))
        tags[i,i]=y[j]
    end
    pulse_history=neutral || any(step->get(step,:pulsed_inlet,false),steps)
    minimum_reserve=continuous_lower=lo=hi=y[5]
    maximum_defect=0.
    for step in steps
        dt=set_driven_ports!(y,step,neutral)
        if neutral
            all(x->isfinite(x) && x>=0,(step.neutral_before,step.neutral_after)) &&
                isapprox(y[17],sum(tritium_neutral_state(step,:neutral_before))*atom;rtol=1e-10) ||
                throw(ArgumentError("neutral inventory discontinuity"))
            isapprox(step.neutral_before+step.neutral_storage_s*dt,step.neutral_after;
                rtol=1e-10,atol=1e-10*step.neutral_before) ||
                throw(ArgumentError("neutral storage differs from the directed transfer"))
        end
        if dt!=previous
            propagator=fuel_matrix_exponential(A,dt)
            previous=dt
        end
        processed=y[n-1]
        before=y
        y=propagator*y
        if resume!==nothing
            restored=resume(length(rows)+1,before,propagator,y)
            if restored!==nothing
                isequal(restored,y) || throw(ArgumentError("changed fuel continuation"))
                y=restored
            end
        end
        # With constant measured ports the pumped subset and blanket
        # each approach their own equilibrium monotonically. Feeding their
        # minima into the processor and its minimum into the reserve gives
        # two scalar comparison solutions, each monotone over the step.
        # Unpumped exhaust never enters this bound.
        input_floor=A[4,10]*min(before[10],y[10])+A[4,3]*min(before[3],y[3])
        processor=fuel_step_floor(before[4],A[4,4],input_floor,T(dt))
        lower=min(y[5],fuel_step_floor(before[5],A[5,5],A[5,4]*processor-before[11],T(dt)))
        if pulse_history
            # The aperture can cross a waveform knot inside this step.
            credit=sum(propagator[5,j]*before[j] for j in (3,4,10,12,15))
            delivered=sum(propagator[n,j]*before[j] for j in (3,4,10,12,15))
            withdrawn=tritium_step_count(step,:feed_s)
            pulse=fuel_pulse_envelope(lo,hi,propagator[5,5],credit,withdrawn*atom,delivered)
            lo,hi=pulse.lo,pulse.hi
            lower=min(lower,pulse.lower)
            reserve_ports===nothing || push!(reserve_ports,(;lower=pulse.lower/atom,upper=pulse.upper/atom,withdrawn,supplied=delivered/atom,reserve_end=y[5]/atom))
        end
        continuous_lower=min(continuous_lower,lower)
        overlap===nothing || overlap(length(rows)+1,before,propagator,y)
        all(isfinite,y) && minimum(y[[1,2,3,4,6,7,8,9,10]])>=0 && y[2]>=y[10] ||
            throw(DomainError(Float64.(y[1:10]),"negative tritium pool or pump partition"))
        if neutral
            isapprox(y[17],sum(tritium_neutral_state(step,:neutral_after))*atom;rtol=1e-10,atol=T(1e-10)*T(step.neutral_before)*atom) ||
                throw(ArgumentError("neutral flow differs from measured storage"))
        end
        audit=tritium_inventory_audit(Float64(initial),Float64(sum(y[1:6])+(neutral ? y[17] : zero(T))),Float64(y[8]),Float64(y[7]),Float64(y[9]))
        maximum_defect=max(maximum_defect,audit.relative_defect)
        minimum_reserve=min(minimum_reserve,y[5])
        flow=processing_sources(propagator,before,y,tags,[10,3,4],[12,15],n)
        processing_sources_kg=(;initial_pump=Float64(flow[1]),initial_blanket=Float64(flow[2]),
            initial_processor=Float64(flow[3]),pumped=Float64(flow[4]),bred=Float64(flow[5]))
        push!(rows,(;inventory_kg=Float64.(y[1:6]),pumped_kg=Float64(y[10]),reserve_change_kg=Float64(y[5]-before[5]),
            plasma_change_kg=Float64(y[1]-before[1]),
            reserve_lower_kg=Float64(lower.value,RoundDown),
            exhaust_to_processing_kg=Float64(y[n-1]-processed),processing_to_reserve_kg=Float64(sum(flow)),processing_sources_kg,
            burned_kg=Float64(y[7]),bred_kg=Float64(y[8]),decayed_kg=Float64(y[9])))
    end
    (;states=rows,minimum_sampled_reserve_kg=Float64(minimum_reserve),
        sampled_supply_feasible=minimum_reserve>=T(model.reserve_floor_kg),
        continuous_reserve_lower_kg=Float64(continuous_lower.value,RoundDown),
        continuous_supply_established=continuous_lower>=T(model.reserve_floor_kg),
        maximum_atomic_relative_defect=maximum_defect)
end

# The stable isotope has neither a breeder nor a decay channel. A pump
# enters the delayed exhaust, never the reserve. Use atom counts for D
# so the atomic mass in the tritium propagator is not reused.
# Preserve component-scale withdrawals even when a pulse is smaller than
# one ulp of the core inlet. Aggregate-only callers use the given totals.
function deuterium_meter(s,::Type{T}) where T
    fields=(:core_atoms,:admitted_atoms,:incident_atoms,:sol_pump_atoms,:wall_pump_atoms)
    if any(k->hasproperty(s,k),fields)
        all(k->hasproperty(s,k) && isfinite(getproperty(s,k)) && getproperty(s,k)>=0,fields) &&
            s.withdrawal_atoms==s.core_atoms+s.admitted_atoms+s.incident_atoms &&
            s.pump_atoms==s.sol_pump_atoms+s.wall_pump_atoms ||
            throw(ArgumentError("inconsistent D source components"))
        injected=if hasproperty(s,:beam_meter)
            r=s.beam_meter
            r.energy_J>0 && isfinite(r.energy_J) && all(x->isfinite(x) && x>=0,r.incident_J) &&
                sum(r.incident_J)/r.energy_J==s.incident_atoms ||
                throw(ArgumentError("invalid D beam meter"))
            sum(T.(r.incident_J))/T(r.energy_J)
        else
            T(s.incident_atoms)
        end
        return (T(s.core_atoms)+T(s.admitted_atoms)+injected,T(s.sol_pump_atoms)+T(s.wall_pump_atoms))
    end
    (T(s.withdrawal_atoms),T(s.pump_atoms))
end

function deuterium_supply_trajectory(steps,installation;reserve_ports=nothing)
    T=FuelFloat
    initial=installation["initial_atoms"]
    tau=installation["residence_s"]
    k=installation["permeation_s_inv"]
    floor=installation["reserve_floor_atoms"]
    purchase=installation["external_feed_atoms_s"]
    valid(x)=x isa Real && !(x isa Bool) && isfinite(x) && x>=0
    !isempty(steps) && length(initial)==length(k)==3 && length(tau)==2 &&
        all(valid,(initial...,k...,floor,purchase,tau...)) && minimum(tau)>0 &&
        initial[3]>=floor || throw(ArgumentError("invalid D exhaust, processor or reserve"))
    # Exhaust, processor, reserve, losses, delivered, recovered, three drives.
    A=zeros(T,9,9)
    A[2,1]=inv(T(tau[1])); A[3,2]=inv(T(tau[2]))
    A[1,1]=-A[2,1]-k[1]; A[2,2]=-A[3,2]-k[2]; A[3,3]=-T(k[3])
    A[4,1:3].=k
    A[5,2]=A[3,2]; A[6,1]=A[2,1]
    A[1,7]=A[3,8]=1; A[3,9]=-1
    y=zeros(T,9)
    y[1:3].=initial
    y[8]=T(purchase)
    tags=zeros(T,3,3)
    tags[1,1]=y[1];tags[2,2]=y[2]
    lower=lo=hi=y[3]
    rows=NamedTuple[]
    previous=0.
    propagator=zeros(T,0,0)
    for s in steps
        all(valid,(s.dt_s,s.pump_atoms,s.withdrawal_atoms)) && s.dt_s>0 ||
            throw(ArgumentError("invalid D meter or time interval"))
        if s.dt_s!=previous
            propagator=fuel_matrix_exponential(A,s.dt_s)
            previous=s.dt_s
        end
        dt=T(s.dt_s)
        withdrawal,pump=deuterium_meter(s,T)
        y[7]=pump/dt
        y[9]=withdrawal/dt
        # Withhold all return and makeup until the end for this lower
        # test, including the entire incident beam pulse at the inlet.
        credit=sum(propagator[3,j]*y[j] for j in (1,2,7,8))
        delivered=sum(propagator[5,j]*y[j] for j in (1,2,7))+dt*T(purchase)
        pulse=fuel_pulse_envelope(lo,hi,propagator[3,3],credit,withdrawal,delivered)
        bound=pulse.lower
        lo,hi=pulse.lo,pulse.hi
        lower=min(lower,bound)
        before=y
        y=propagator*before
        delta=y.-before
        balance=sum(delta[1:4])+withdrawal-pump-dt*T(purchase)
        scale=max(sum(abs,before[1:4]),withdrawal,pump,dt*T(purchase),T(floatmin(Float64)))
        err=abs(balance)/scale
        all(isfinite,y) && minimum(y[1:2])>=0 && err<1e-12 ||
            throw(DomainError(Float64(err),"invalid D pool balance"))
        reserve_ports===nothing || push!(reserve_ports,(;withdrawn=withdrawal,
            supplied=delivered,reserve_end=y[3],pulse.lower,pulse.upper))
        flow=processing_sources(propagator,before,y,tags,[1,2],[7],5)
        processing_sources_atoms=(;initial_pump=Float64(flow[1]),initial_processor=Float64(flow[2]),
            pumped=Float64(flow[3]))
        push!(rows,(;inventory_atoms=Float64.(y[1:3]),change_atoms=Float64.(delta[1:3]),
            reserve_lower_atoms=Float64(bound.value,RoundDown),processing_to_reserve_atoms=Float64(sum(flow)),processing_sources_atoms,
            exhaust_to_processing_atoms=Float64(delta[6]),permeated_atoms=Float64(delta[4]),
            external_feed_atoms=Float64(dt*T(purchase)),defect=Float64(err)))
    end
    (;states=rows,order=["pumped","processing","reserve"],continuous_reserve_lower_atoms=Float64(lower.value,RoundDown),
        continuous_supply_established=lower>=floor)
end

"""Exact finite-window inventory trajectory, including separate mass counters."""
function tritium_trajectory(model::TritiumFuelCycle,times_s;initial_reserve_kg)
    times=Float64.(times_s)
    !isempty(times) && first(times)>=0 && all(isfinite,times) && all(>(0),diff(times)) &&
        isfinite(initial_reserve_kg) && initial_reserve_kg>=0 || throw(ArgumentError("invalid fuel trajectory"))
    system=fuel_cycle_matrix(model,FuelFloat);initial=zeros(FuelFloat,10)
    initial[1]=system.plasma_kg;initial[5]=initial_reserve_kg;initial[10]=1.
    propagation=reduce(hcat,[fuel_matrix_exponential(system.A,t)*initial for t in times])
    states=Float64.(propagation)
    initial_total=Float64(sum(initial[1:6]))
    audits=NamedTuple[]
    for c in eachcol(states)
        push!(audits,tritium_inventory_audit(initial_total,sum(c[1:6]),c[8],c[7],c[9]))
    end
    scale=max(initial_total,maximum(abs,states[1:9,:]),floatmin(Float64))
    minimum(states[setdiff(1:9,[5]),:])>=-64eps(Float64)*scale ||
        error("negative non-reserve fuel inventory; no clipping applied")
    (;times_s=times,inventory_kg=states[1:6,:],compartments=TRITIUM_COMPARTMENTS,
        burned_kg=vec(states[7,:]),bred_kg=vec(states[8,:]),decayed_kg=vec(states[9,:]),
        initial_inventory_kg=initial_total,minimum_reserve_kg=minimum(states[5,:]),
        reserve_margin_kg=minimum(states[5,:])-model.reserve_floor_kg,
        supply_feasible=minimum(states[5,:])>=model.reserve_floor_kg,
        actual_burn_atoms_s=vec(states[1,:])./model.residence_s[1].*model.burn_fraction./TRITIUM_ATOM_KG,
        balance=audits,maximum_atomic_relative_defect=maximum(a.relative_defect for a in audits),
        numerical_floor_injection_J=0.)
end

"""Minimum startup inventory over the entire continuous operating horizon.

With empty downstream pools and a constant equilibrium plasma, the supply
from processing increases monotonically. The required initial reserve has
at most one interior maximum. We find that extremum from the actual ODE,
not from a sampled minimum, and propagate the resulting state independently.
The reported doubling time is the first time the reserve contains an extra
complete startup inventory (enough to start a second identical plant).
It is returned as `nothing` if it is not attained within the stated horizon.
"""
function tritium_startup_inventory(model::TritiumFuelCycle;horizon_s,root_relative_tolerance=1e-12)
    isfinite(horizon_s) && horizon_s>0 && isfinite(root_relative_tolerance) &&
        0<root_relative_tolerance<=1e-8 || throw(ArgumentError("invalid inventory horizon or root tolerance"))
    tritium_startup_inventory_precise(model,horizon_s,root_relative_tolerance)
end

function tritium_startup_inventory_precise(model,horizon_s,root_relative_tolerance)
    system=fuel_cycle_matrix(model,FuelFloat);A=system.A;initial=zeros(FuelFloat,10)
    initial[1]=system.plasma_kg;initial[10]=1.
    cache=Dict{Float64,Vector{FuelFloat}}()
    function particular(t)
        get!(cache,Float64(t)) do
            fuel_matrix_exponential(A,t)*initial
        end
    end
    reserve_rate=system.lambda+model.permeation_s_inv[5]
    processing_rate=inv(model.residence_s[4])
    derivative_sign(t)=system.feed_kg_s+reserve_rate*model.reserve_floor_kg-processing_rate*particular(t)[4]
    function bisect(f,left,right)
        fl=f(left);fr=f(right);fl*fr<=0 || throw(ArgumentError("unbracketed fuel root"))
        for _ in 1:160
            middle=(left+right)/2;fm=f(middle)
            right-left<=root_relative_tolerance*max(1.,abs(middle)) && return middle
            if signbit(fm)==signbit(fl);left=middle;fl=fm;else;right=middle;fr=fm;end
        end
        error("fuel inventory root did not converge")
    end
    extremum=derivative_sign(horizon_s)>=0 ? Float64(horizon_s) : bisect(derivative_sign,0.,Float64(horizon_s))
    required(t)=exp(reserve_rate*t)*(model.reserve_floor_kg-particular(t)[5])
    S0=max(model.reserve_floor_kg,required(extremum),required(horizon_s))
    isfinite(S0) || throw(OverflowError("startup reserve over requested horizon"))
    I0=system.plasma_kg+S0
    reserve(t)=particular(t)[5]+exp(-reserve_rate*t)*S0
    margin=reserve(extremum)-model.reserve_floor_kg
    # Once processing exceeds demand, reserve rises monotonically toward
    # its steady state; therefore an upward doubling crossing is unique.
    target=S0+I0
    doubling=reserve(horizon_s)<target ? nothing : bisect(t->reserve(t)-target,extremum,Float64(horizon_s))
    samples=sort!(unique([0.,extremum,Float64(horizon_s)]))
    trajectory=tritium_trajectory(model,samples;initial_reserve_kg=S0)
    stationary=tritium_stationary_inventory(model,system)
    (;startup_inventory_kg=Float64(I0),initial_reserve_kg=Float64(S0),plasma_inventory_kg=Float64(system.plasma_kg),
        inventory_minimum_time_s=extremum,continuous_reserve_margin_kg=Float64(margin),
        doubling_time_s=doubling,doubling_horizon_s=Float64(horizon_s),
        stationary,steady_processing_supply_kg_s=stationary.processing_supply_kg_s,injection_demand_kg_s=Float64(system.feed_kg_s),
        core_injection_kg_s=Float64(system.core_feed_kg_s),edge_injection_kg_s=Float64(system.edge_feed_kg_s),
        steady_available_surplus_kg_s=stationary.available_surplus_kg_s,
        trajectory,assumption="constant prescribed reactor burn; empty startup process pools",
        doubling_definition="reserve increases by one complete startup inventory after startup")
end

"""Absolute TBR envelope for fractional nuclear-data perturbations.
Rows correspond to source shells followed by the integrated source.
The covariance ellipsoid and independent transport bias add adversarially.
"""
function breeding_systematic_bound(c,nominal)
    c isa AbstractDict || throw(ArgumentError("missing breeding uncertainty contract"))
    for k in ("data_source","sensitivity_method","validation_source","spectrum_geometry_id")
        v=get(c,k,nothing)
        v isa AbstractString && !isempty(strip(v)) || throw(ArgumentError("missing breeding $k"))
    end
    lowercase(strip(c["data_source"]))!=lowercase(strip(c["validation_source"])) || throw(ArgumentError("reused breeding calibration"))
    c["nominal_tbr"]==nominal || throw(ArgumentError("different neutron response"))
    number(x)=x isa Real && !(x isa Bool) && isfinite(x)
    for k in ("absolute_bias_bound","holdout_reference","holdout_prediction","nominal_tbr")
        x=get(c,k,nothing)
        x isa AbstractVector && all(number,x) || throw(ArgumentError("invalid breeding vector $k"))
    end
    function matrix(rows)
        rows isa AbstractVector && !isempty(rows) && all(row->row isa AbstractVector &&
            length(row)==length(first(rows)) && all(number,row),rows) ||
            throw(ArgumentError("invalid breeding matrix"))
        reduce(vcat,[permutedims(Float64.(row)) for row in rows])
    end
    C=matrix(c["fractional_covariance"])
    J=matrix(c["tbr_jacobian"])
    bias=Float64.(c["absolute_bias_bound"])
    truth=Float64.(c["holdout_reference"])
    estimate=Float64.(c["holdout_prediction"])
    n=length(nominal)
    size(C,1)==size(C,2)==size(J,2)>0 && size(J,1)==n &&
        length(bias)==length(truth)==length(estimate)==n || throw(DimensionMismatch("breeding response"))
    all(isfinite,C) && all(isfinite,J) && issymmetric(C) && eigmin(Symmetric(C))>=0 &&
        all(x->isfinite(x) && x>=0,vcat(bias,truth,estimate)) && all(abs.(truth.-estimate).<=bias) ||
        throw(ArgumentError("invalid covariance or independent breeding error exceeds bound"))
    radius=c["coverage_radius"]
    number(radius) && radius>=3 || throw(ArgumentError("nuclear coverage below three sigma"))
    bound=radius.*sqrt.(diag(J*C*J')).+bias
    all(isfinite,bound) || throw(ArgumentError("nonfinite breeding uncertainty"))
    bound
end

"""Compare the measured, forced six-pool transient to constant-duty residence.
A unit change in an external feed affects both plasma and reserve. Pump
and escape each transfer one atom between two pools. The positive internal
transfer semigroup cannot amplify the resulting physical L1 error.
"""
function tritium_overlap(model,rates,c)
    length(rates)>=2 || throw(ArgumentError("overlap needs multiple measured intervals"))
    clock=sum(r.dt_s for r in rates)
    isapprox(clock,c["duration_s"];rtol=1e-12,atol=0) || throw(ArgumentError("overlap clock mismatch"))
    initial=c["initial_kg"]
    pumped=c["initial_pumped_kg"]
    fixed=tritium_stationary_inventory(model)
    fixed.sustainable || throw(DomainError(fixed.reserve_margin_kg,"unsustainable stationary reference"))
    tr=tritium_driven_trajectory(model,rates;initial_kg=initial,initial_pumped_kg=pumped)
    measured_tritium_overlap(model,rates,c,tr,fixed)
end

# The prefix is integrated on the same clock, including all withdrawals.
# Bound uncertain transfers on BOTH sides of the cut, but compare only the
# observed forcing and the actual checkpoint against the stationary solution.
function measured_tritium_overlap(model,history,c,tr,fixed=tritium_stationary_inventory(model);
        plasma_step_errors_kg=nothing)
    fixed.sustainable || throw(DomainError(fixed.reserve_margin_kg,"unsustainable stationary reference"))
    length(history)==length(tr.states) || throw(ArgumentError("incomplete fuel history"))
    warm=get(c,"preheat_end_s",nothing)
    full=sum(r.dt_s for r in history)
    isapprox(full,c["duration_s"];rtol=1e-12,atol=0) || throw(ArgumentError("overlap clock mismatch"))
    cut=0
    if warm!==nothing
        warm isa Real && !(warm isa Bool) && 0<warm<full || throw(ArgumentError("invalid fuel preheat"))
        cut=only(findall(x->isapprox(x,warm;rtol=1e-12,atol=0),cumsum([r.dt_s for r in history])))
    end
    rates=view(history,cut+1:length(history))
    length(rates)>=2 || throw(ArgumentError("overlap needs multiple measured intervals"))
    clock=sum(r.dt_s for r in rates)
    initial=cut==0 ? c["initial_kg"] : tr.states[cut].inventory_kg
    pumped=cut==0 ? c["initial_pumped_kg"] : tr.states[cut].pumped_kg
    sys=fuel_cycle_matrix(model)
    feed=sys.feed_kg_s/TRITIUM_ATOM_KG
    exhaust=(1-model.burn_fraction)*model.burn_atoms_s/model.burn_fraction+model.edge_feed_atoms_s
    recovered=model.exhaust_recovery_fraction*exhaust
    target=[feed,recovered,exhaust-recovered,model.burn_atoms_s,model.TBR*model.burn_atoms_s]
    relative(x,y)=abs(x-y)/max(abs(x),abs(y),floatmin(Float64))
    fraction=model.exhaust_recovery_fraction
    function inventory(x,y)
        max(maximum(relative.(x,fixed.inventory_kg)),relative(y,fixed.inventory_kg[2]*fraction))
    end
    worst=inventory(initial,pumped)
    port=drift=0.
    uncertainty=c["port_absolute_errors_atoms_s"]
    length(uncertainty)==5 && all(x->x isa Real && !(x isa Bool) && isfinite(x)&&x>=0,uncertainty) ||
        throw(ArgumentError("invalid five-port uncertainty"))
    neutral=hasproperty(first(rates),:neutral_storage_s)
    error_key="neutral_storage_absolute_error_atoms_s"
    neutral_error=get(c,error_key,nothing)
    missing_neutral=neutral && neutral_error===nothing
    if neutral_error!==nothing
        neutral && neutral_error isa Real && !(neutral_error isa Bool) && isfinite(neutral_error) && neutral_error>=0 ||
            throw(ArgumentError("invalid or unmatched neutral storage error"))
    end
    # Signed accumulation is a transfer between the plasma and neutral
    # inventories. Opposite rates can cancel in net storage but not in L1.
    T=Rational{BigInt}
    up(x)=electric_endpoint(x,RoundUp)
    atom=T(TRITIUM_ATOM_KG)
    span=sum(T(r.dt_s) for r in history)
    neutral_change=neutral ? sum(2abs(T(r.neutral_storage_s))*T(r.dt_s)*atom for r in rates) : zero(T)
    neutral_uncertainty=neutral && !missing_neutral ? 2T(neutral_error)*span*atom : zero(T)
    l1(v)=dot([2,2,2,1,1],v)
    # Positive, mass-substochastic evolution in the split pump/bypass
    # coordinates. Each external transfer is charged on both affected pools.
    prefix=sum(r.dt_s for r in view(history,1:cut);init=0.)
    # This is a separate inventory mismatch, evaluated with the very
    # same ports on both sides. Opposite increments must not cancel.
    errors=plasma_step_errors_kg
    if errors!==nothing
        length(errors)==length(history) && all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>=0,errors) ||
            throw(ArgumentError("incomplete plasma storage errors"))
    end
    prefix_storage=errors===nothing ? zero(T) : sum(T,view(errors,1:cut);init=zero(T))
    observed_storage=errors===nothing ? zero(T) : sum(T,view(errors,cut+1:length(history)))
    startup_error=sum((T(r.dt_s) for r in view(history,1:cut));init=zero(T))*atom*l1(T.(uncertainty))
    bound=startup_error+prefix_storage+observed_storage+sum(abs,T.(initial).-T.(fixed.inventory_kg))+
        2abs(T(pumped)-T(initial[2])*T(fraction))
    for (r,row) in zip(rates,view(tr.states,cut+1:length(history)))
        actual=[tritium_step_count(r,k)/T(r.dt_s) for k in (:feed_s,:pumped_s,:escape_s,:burn_s,:bred_s)]
        port=max(port,maximum(relative.(Float64.(actual),target)))
        worst=max(worst,inventory(row.inventory_kg,row.pumped_kg))
        bound+=T(r.dt_s)*atom*l1(abs.(T.(actual).-T.(target)).+T.(uncertainty))
        drift=max(drift,abs(row.reserve_change_kg)/(r.dt_s*sys.feed_kg_s))
    end
    bound+=neutral_change+neutral_uncertainty
    limit=c["inventory_error_bound_kg"]
    rtol=c["relative_error_bound"]
    0<rtol<=1e-3 && 0<limit<=rtol*minimum(fixed.inventory_kg[1:5]) ||
        throw(ArgumentError("invalid steady overlap error envelope"))
    verified=!missing_neutral && tr.continuous_supply_established && tr.maximum_atomic_relative_defect<1e-12 &&
        max(worst,port,drift)<=rtol && bound<=T(limit) &&
        T(tr.continuous_reserve_lower_kg)-bound>=T(model.reserve_floor_kg)
    (;verified,duration_s=clock,preheat_s=prefix,initial_kg=initial,initial_pumped_kg=pumped,
        startup_port_error_kg=up(startup_error),plasma_storage_startup_kg=up(prefix_storage),
        plasma_storage_observed_kg=up(observed_storage),inventory_error=worst,port_error=port,reserve_drift=drift,
        neutral_storage_variation_kg=up(neutral_change),
        duration_upper_s=up(span),inventory_error_limit_kg=limit,
        reserve_margin_lower_kg=electric_endpoint(T(tr.continuous_reserve_lower_kg)-T(model.reserve_floor_kg),RoundDown),
        neutral_storage_uncertainty_kg=missing_neutral ? "unknown" : up(neutral_uncertainty),
        missing_inputs=missing_neutral ? [error_key] : String[],
        propagated_error_kg=missing_neutral ? "unknown" : up(bound),maximum_atomic_relative_defect=tr.maximum_atomic_relative_defect)
end

# Per-block covariance factors use incident energy, not source energy.
# Unknown inter-isotope correlations are bounded by the triangle inequality.
function grouped_breeding_band(response,blocks;burn_s,extraction_efficiency)
    length(response.responses)==length(blocks)>0 && isfinite(burn_s) && burn_s>0 &&
        isfinite(response.sampling_se) && response.sampling_se>=0 &&
        isfinite(response.tbr) && response.tbr>=0 &&
        0<extraction_efficiency<=1 || throw(ArgumentError("invalid breeding exposure"))
    terms=map(response.responses,blocks) do r,b
        (r.isotope,r.mt,r.edges)==(b["isotope"],b["MT"],b["edges_eV"]) ||
            throw(ArgumentError("unmatched reaction or spectrum partition"))
        get(r,:members,[r.mt])==get(b,"members",[b["MT"]]) ||
            throw(ArgumentError("unmatched MF33 lump members"))
        L=reduce(vcat,permutedims.(b["factor"]))
        deficit=b["negative_radius"]
        size(L,1)==length(r.derivative)==length(r.derivative_se)==length(r.edges)-1 &&
            all(isfinite,r.derivative) && all(isfinite,L) && all(>(0),diff(r.edges)) &&
            isfinite(deficit) && deficit>=0 && all(x->isfinite(x) && x>=0,r.derivative_se) &&
            occursin(r"^[0-9a-f]{64}$",b["source_sha256"]) || throw(ArgumentError("invalid MF33 response"))
        sigma=norm(L'*r.derivative)
        rounding=sqrt(deficit)*norm(r.derivative)
        # Separate MC error on the response Jacobian. Marginal 3 sigma
        # shifts are a sensitivity scenario, not a simultaneous confidence.
        noisy=3sum(r.derivative_se[i]*(norm(view(L,i,:))+sqrt(deficit)) for i in axes(L,1))
        (;r.isotope,r.mt,source=b["source_sha256"],sigma,rounding,noisy)
    end
    # Rows from the same diagonalization have common columns. Sum
    # sensitivities before taking their norm to retain cross-MT terms.
    # Unknown inter-file correlation uses the adverse triangle bound.
    joint=Dict{Tuple{String,String,String},Vector{Float64}}()
    covariance=0.
    for (r,b,t) in zip(response.responses,blocks,terms)
        covariance+=t.rounding
        if haskey(b,"factor_basis_sha256")
            basis=b["factor_basis_sha256"]
            occursin(r"^[0-9a-f]{64}$",basis) || throw(ArgumentError("invalid joint MF33 basis"))
            direction=reduce(vcat,permutedims.(b["factor"]))'*r.derivative
            key=(t.isotope,t.source,basis)
            z=get!(joint,key,zeros(length(direction)))
            length(z)==length(direction) || throw(DimensionMismatch("MF33 factor rank"))
            z .+= direction
        else
            covariance+=t.sigma
        end
    end
    covariance=3*(covariance+sum(norm,values(joint);init=0.))
    sampling=3response.sampling_se
    jacobian=3sum(t.noisy for t in terms)
    halfwidth=covariance+sampling+jacobian
    tbr=(max(0.,response.tbr-halfwidth),response.tbr+halfwidth)
    (;terms,covariance,sampling,jacobian,tbr,extracted_atoms_s=(burn_s*extraction_efficiency).*tbr,
        scope="partial MF33 linearized analog response, missing reactions and model bias not bounded",
        full_supply_certified=false)
end
