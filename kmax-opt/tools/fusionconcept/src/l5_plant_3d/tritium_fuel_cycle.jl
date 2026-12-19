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
    function TritiumFuelCycle(;burn_atoms_s,TBR,burn_fraction,residence_s,
        permeation_s_inv=(0.,0.,0.,0.,0.),half_life_s=12.32FUEL_YEAR_S,reserve_floor_kg=0.)
        length(residence_s)==4 && length(permeation_s_inv)==5 &&
            all(x->isfinite(x)&&x>0,(burn_atoms_s,half_life_s,residence_s...)) &&
            isfinite(TBR) && TBR>=0 && isfinite(burn_fraction) && 0<burn_fraction<=1 &&
            all(x->isfinite(x)&&x>=0,(reserve_floor_kg,permeation_s_inv...)) ||
            throw(ArgumentError("invalid tritium fuel-cycle inputs"))
        new(burn_atoms_s,TBR,burn_fraction,Tuple(Float64.(residence_s)),
            Tuple(Float64.(permeation_s_inv)),half_life_s,reserve_floor_kg)
    end
end

function fuel_cycle_matrix(model::TritiumFuelCycle,::Type{T}=Float64) where {T<:AbstractFloat}
    lambda=log(T(2))/T(model.half_life_s)
    p,x,b,r=inv.(T.(model.residence_s));k=T.(model.permeation_s_inv)
    fraction=T(model.burn_fraction);breeding=T(model.TBR)
    burn_kg_s=T(model.burn_atoms_s)*T(TRITIUM_ATOM_KG)
    plasma=burn_kg_s/(fraction*p)
    feed=plasma*(p+lambda+k[1])
    # Six pools + three independently integrated counters + affine one.
    A=zeros(T,10,10)
    for i in 1:6;A[i,i]=-lambda;A[9,i]=lambda;end
    for i in 1:5;A[i,i]-=k[i];A[6,i]+=k[i];end
    A[1,1]-=p;A[2,1]=(1-fraction)*p
    A[3,1]=breeding*fraction*p
    A[7,1]=fraction*p;A[8,1]=breeding*fraction*p
    A[2,2]-=x;A[4,2]=x;A[3,3]-=b;A[4,3]=b
    A[4,4]-=r;A[5,4]=r;A[1,10]=feed;A[5,10]=-feed
    invariant=vcat(ones(T,6),T[1,-1,1,0])
    defect=vec(invariant'*A)
    norm(defect,Inf)<=16eps(T)*max(norm(A,Inf),floatmin(T)) ||
        error("fuel-cycle atomic invariant failed at assembly")
    (;A,lambda,plasma_kg=plasma,feed_kg_s=feed,burn_kg_s,invariant)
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
    p,x,b,r=inv.(FuelFloat.(model.residence_s));lambda=system.lambda;k=FuelFloat.(model.permeation_s_inv)
    exhaust_ss=(1-model.burn_fraction)*p*system.plasma_kg/(x+lambda+k[2])
    blanket_ss=model.TBR*system.burn_kg_s/(b+lambda+k[3])
    processing_ss=(x*exhaust_ss+b*blanket_ss)/(r+lambda+k[4])
    (;startup_inventory_kg=Float64(I0),initial_reserve_kg=Float64(S0),plasma_inventory_kg=Float64(system.plasma_kg),
        inventory_minimum_time_s=extremum,continuous_reserve_margin_kg=Float64(margin),
        doubling_time_s=doubling,doubling_horizon_s=Float64(horizon_s),
        steady_processing_supply_kg_s=Float64(r*processing_ss),injection_demand_kg_s=Float64(system.feed_kg_s),
        steady_available_surplus_kg_s=Float64(r*processing_ss-system.feed_kg_s),
        trajectory,assumption="constant prescribed reactor burn; empty startup process pools",
        doubling_definition="reserve increases by one complete startup inventory after startup")
end
