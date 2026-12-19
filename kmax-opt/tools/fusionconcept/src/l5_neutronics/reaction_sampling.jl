"""A discrete/continuous evaluated probability measure.

The supplied CDF determines interval probabilities. Within each continuous
interval the supplied PDF determines the shape. This preserves the tabulated
probabilities despite finite precision in separately stored PDF/CDF arrays;
`normalization` records the original terminal CDF instead of hiding it.
"""
struct NuclearProbability
    x::Vector{Float64}
    density::Vector{Float64}
    cumulative::Vector{Float64}
    interpolation::Int
    discrete_lines::Int
    normalization::Float64
    function NuclearProbability(x,p,c,interpolation,discrete_lines=0)
        xx,pp,cc=Float64.(x),Float64.(p),Float64.(c)
        n=length(xx);nd=Int(discrete_lines);law=Int(interpolation)
        n>0 && length(pp)==length(cc)==n && 0<=nd<=n && law in (1,2) ||
            throw(ArgumentError("invalid evaluated probability dimensions or interpolation"))
        all(isfinite,xx) && all(isfinite,pp) && all(isfinite,cc) &&
            all(>=(0),pp) && all(>=(0),cc) && issorted(cc) && last(cc)>0 ||
            throw(ArgumentError("invalid evaluated probability values"))
        nd<n && (!issorted(xx[nd+1:end]) || n-nd<2) &&
            throw(ArgumentError("invalid continuous probability grid"))
        nd==0 && first(cc)!=0 && throw(ArgumentError("continuous CDF must start at zero"))
        normalization=last(cc)
        new(xx,pp,cc./normalization,law,nd,normalization)
    end
end

"""Inverse-CDF sampling, also returning the interval needed by joint laws."""
function probability_quantile(p::NuclearProbability,u::Real)
    0<=u<1 || throw(DomainError(u,"probability must lie in [0,1)"))
    nd=p.discrete_lines
    if nd>0 && u<p.cumulative[nd]
        i=searchsortedlast(view(p.cumulative,1:nd),u)+1
        return (;value=p.x[i],index=i,fraction=0.0,cdf_fraction=0.0,discrete=true)
    end
    i=min(searchsortedlast(p.cumulative,Float64(u)),length(p.x)-1)
    i>=nd+1 || error("uncovered continuous probability")
    c0,c1=p.cumulative[i],p.cumulative[i+1]
    c1>c0 || error("zero-probability interval selected")
    fraction=(u-c0)/(c1-c0)
    h=p.x[i+1]-p.x[i]
    h>0 || error("nonzero probability at a zero-width continuous interval")
    if p.interpolation==1
        p.density[i]>0 || error("positive CDF increment with zero density")
        position=fraction
    else
        a,b=p.density[i],p.density[i+1]
        a+b>0 || error("positive CDF increment with zero endpoint densities")
        # Solve a*z + (b-a)*z^2/2 = fraction*(a+b)/2 using
        # a rationalized root, which remains stable for a nearly flat PDF.
        scaled=fraction*(a+b)
        discriminant=muladd(b-a,scaled,a*a)
        discriminant>=0 || error("invalid probability inversion discriminant")
        denominator=a+sqrt(discriminant)
        position=scaled==0 ? 0.0 : scaled/denominator
    end
    0<=position<=1+16eps(Float64) || error("probability inversion left its interval")
    (;value=muladd(min(position,1.0),h,p.x[i]),index=i,fraction=min(position,1.0),cdf_fraction=fraction,discrete=false)
end

function processed_probability_slices(data::ProcessedNuclearData,path)
    array=data.arrays[path];attributes=data.attributes[path]
    size(array,1)>=3 || error("probability table has fewer than three rows")
    offsets=Int.(attributes["offsets"])
    laws=Int.(attributes["interpolation"])
    discrete=Int.(get(attributes,"n_discrete_lines",zeros(Int,length(offsets))))
    length(offsets)==length(laws)==length(discrete) && first(offsets)==0 &&
        all(>(0),diff(offsets)) && last(offsets)<size(array,2) || error("invalid probability offsets")
    [NuclearProbability(array[1,offsets[i]+1:(i==length(offsets) ? size(array,2) : offsets[i+1])],
        array[2,offsets[i]+1:(i==length(offsets) ? size(array,2) : offsets[i+1])],
        array[3,offsets[i]+1:(i==length(offsets) ? size(array,2) : offsets[i+1])],laws[i],discrete[i])
        for i in eachindex(offsets)]
end

"""Incident-energy interpolation with explicitly constant endpoint extension."""
function incident_bracket(energies,E)
    isfinite(E) && E>=0 || throw(DomainError(E,"invalid incident energy"))
    E<first(energies) && return 1,0.0
    E>=last(energies) && return length(energies)-1,1.0
    # Duplicate incident energies encode jumps. searchsortedlast selects
    # their right side without deleting either evaluated distribution.
    i=searchsortedlast(energies,E)
    r=(E-energies[i])/(energies[i+1]-energies[i])
    i,r
end

struct NuclearAngularLaw
    energies::Vector{Float64}
    measures::Vector{NuclearProbability}
    function NuclearAngularLaw(energies,measures)
        length(energies)==length(measures)>=2 && all(isfinite,energies) &&
            all(>=(0),energies) && issorted(energies) || error("invalid incident angular grid")
        new(Float64.(energies),measures)
    end
end

function NuclearAngularLaw(data::ProcessedNuclearData,path)
    energies=Float64.(data.arrays[path*"/energy"])
    measures=processed_probability_slices(data,path*"/mu")
    length(energies)==length(measures) || error("angular-law dimension mismatch")
    all(p->minimum(p.x)>=-1 && maximum(p.x)<=1,measures) || error("invalid angular cosine")
    NuclearAngularLaw(energies,measures)
end

function sample_angle(law::NuclearAngularLaw,E,rng)
    i,r=incident_bracket(law.energies,E)
    j=rand(rng)<r ? i+1 : i
    probability_quantile(law.measures[j],rand(rng)).value
end

struct NuclearTabularEnergy
    energies::Vector{Float64}
    breakpoints::Vector{Int}
    interpolation::Vector{Int}
    measures::Vector{NuclearProbability}
    function NuclearTabularEnergy(energies,breakpoints,interpolation,measures)
        length(energies)==length(measures)>=2 && all(isfinite,energies) &&
            all(>=(0),energies) && issorted(energies) || error("invalid incident energy grid")
        !isempty(breakpoints) && length(breakpoints)==length(interpolation) &&
            first(breakpoints)>=2 && all(>(0),diff(breakpoints)) && last(breakpoints)==length(energies) ||
            error("invalid incoming interpolation regions")
        new(Float64.(energies),Int.(breakpoints),Int.(interpolation),measures)
    end
end

function NuclearTabularEnergy(data::ProcessedNuclearData,path;table="distribution")
    energies=Float64.(data.arrays[path*"/energy"])
    interpolation=data.attributes[path*"/energy"]["interpolation"]
    ends=Int.(interpolation[1]);laws=Int.(interpolation[2])
    measures=processed_probability_slices(data,path*"/"*table)
    length(energies)==length(measures) && last(ends)==length(energies) &&
        length(ends)==length(laws) && all(l->l in (1,2,12,22),laws) || error("unsupported incident-energy interpolation")
    all(p->minimum(p.x)>=0,measures) || error("negative outgoing energy")
    NuclearTabularEnergy(energies,ends,laws,measures)
end

"""Unit-base interpolation of an evaluated outgoing-energy distribution.

Discrete lines are sampled at their tabulated energies. Continuous support
endpoints interpolate with incident energy; the selected distribution is
mapped onto that support, preserving its probability mass.
"""
function sample_tabular_energy(law::NuclearTabularEnergy,E,rng)
    i,r=incident_bracket(law.energies,E)
    interpolation=law.interpolation[searchsortedfirst(law.breakpoints,i+1)]
    j=interpolation==1 ? i : (rand(rng)<r ? i+1 : i)
    sample=probability_quantile(law.measures[j],rand(rng))
    energy=sample.value
    if interpolation!=1 && !sample.discrete
        lower,upper=law.measures[i],law.measures[i+1];chosen=law.measures[j]
        lower.discrete_lines<length(lower.x) && upper.discrete_lines<length(upper.x) ||
            error("unit-base interpolation requires continuous support in both tables")
        a=muladd(r,upper.x[upper.discrete_lines+1]-lower.x[lower.discrete_lines+1],lower.x[lower.discrete_lines+1])
        b=muladd(r,last(upper.x)-last(lower.x),last(lower.x))
        origin=chosen.x[chosen.discrete_lines+1]
        energy=muladd((energy-origin)/(last(chosen.x)-origin),b-a,a)
    end
    (;energy_eV=energy,incident_index=j,interval=sample.index,fraction=sample.fraction,
        cdf_fraction=sample.cdf_fraction,discrete=sample.discrete)
end

abstract type NuclearEmission end

struct UncorrelatedEmission{E} <: NuclearEmission
    angle::Union{Nothing,NuclearAngularLaw}
    energy::E
end

struct ScalarEnergyLaw
    kind::Symbol
    energy_eV::Float64
    mass_factor::Float64
    temperature::Union{Nothing,ENDFTabulation}
end

struct KalbachEmission <: NuclearEmission
    energy::NuclearTabularEnergy
    offsets::Vector{Int}
    precompound::Vector{Float64}
    slopes::Vector{Float64}
end

struct CorrelatedEmission <: NuclearEmission
    energy::NuclearTabularEnergy
    offsets::Vector{Int}
    angles::Vector{NuclearProbability}
end

struct PhaseSpaceEmission <: NuclearEmission
    particles::Int
    total_mass::Float64
    target_mass::Float64
    Q_eV::Float64
end

struct NuclearProduct
    particle::Symbol
    yield_function::Any
    laws::Vector{NuclearEmission}
    applicability::Vector{Any}
    center_of_mass::Bool
    target_mass::Float64
end

function processed_emission(data::ProcessedNuclearData,path;elastic=false)
    attributes=data.attributes[path];kind=attributes["type"]
    if kind=="uncorrelated"
        angle=haskey(data.attributes,path*"/angle") ? NuclearAngularLaw(data,path*"/angle") : nothing
        ep=path*"/energy"
        energy=if !haskey(data.attributes,ep)
            elastic || error("missing outgoing-energy law for a nonelastic reaction")
            A=Float64(data.attributes[data.name]["atomic_weight_ratio"])
            ScalarEnergyLaw(:elastic,0.,(A/(A+1))^2,nothing)
        else
            a=data.attributes[ep];etype=a["type"]
            if etype=="continuous"
                NuclearTabularEnergy(data,ep)
            elseif etype=="discrete_photon"
                A=Float64(a["atomic_weight_ratio"])
                ScalarEnergyLaw(:photon,Float64(a["energy"]),a["primary_flag"]==2 ? A/(A+1) : 0.,nothing)
            elseif etype=="level"
                ScalarEnergyLaw(:level,Float64(a["threshold"]),Float64(a["mass_ratio"]),nothing)
            elseif etype=="evaporation"
                ScalarEnergyLaw(:evaporation,Float64(a["u"]),1.,processed_function(data,ep*"/theta"))
            else
                throw(ArgumentError("unsupported outgoing-energy distribution: "*etype))
            end
        end
        return UncorrelatedEmission(angle,energy)
    elseif kind=="kalbach-mann"
        energy=NuclearTabularEnergy(data,path)
        table=data.arrays[path*"/distribution"]
        offsets=Int.(data.attributes[path*"/distribution"]["offsets"])
        r,a=Float64.(table[4,:]),Float64.(table[5,:])
        all(x->0<=x<=1,r) && all(>=(0),a) || error("invalid Kalbach-Mann distribution parameters")
        return KalbachEmission(energy,offsets,r,a)
    elseif kind=="correlated"
        energy=NuclearTabularEnergy(data,path;table="energy_out")
        table=data.arrays[path*"/energy_out"];mu=data.arrays[path*"/mu"]
        offsets=Int.(data.attributes[path*"/energy_out"]["offsets"])
        mu_offsets=Int.(table[5,:])
        first(mu_offsets)==0 && all(>(0),diff(mu_offsets)) && last(mu_offsets)<size(mu,2) ||
            error("invalid joint angular distribution offsets")
        angles=map(eachindex(mu_offsets)) do i
            first_index=mu_offsets[i]+1
            last_index=i==length(mu_offsets) ? size(mu,2) : mu_offsets[i+1]
            law=NuclearProbability(mu[1,first_index:last_index],mu[2,first_index:last_index],
                mu[3,first_index:last_index],Int(table[4,i]))
            minimum(law.x)>=-1 && maximum(law.x)<=1 || error("invalid joint angular cosine")
            law
        end
        return CorrelatedEmission(energy,offsets,angles)
    elseif kind=="nbody"
        n=Int(attributes["n_particles"])
        3<=n<=5 || throw(ArgumentError("unsupported number of phase-space particles"))
        return PhaseSpaceEmission(n,Float64(attributes["total_mass"]),
            Float64(attributes["atomic_weight_ratio"]),Float64(attributes["q_value"]))
    end
    throw(ArgumentError("unsupported angle-energy distribution: "*kind))
end

function processed_product(data::ProcessedNuclearData,mt::Integer,index::Integer)
    reaction=data.name*"/reactions/reaction_"*lpad(string(mt),3,'0')
    path=reaction*"/product_"*string(index)
    attributes=data.attributes[path]
    attributes["emission_mode"]=="prompt" || error("delayed products need a time-dependent source")
    particle=Symbol(attributes["particle"])
    particle in (:neutron,:photon) || error("unsupported transported particle")
    count=Int(attributes["n_distribution"])
    count>0 || error("empty outgoing distribution")
    laws=NuclearEmission[];applicability=Any[]
    for i in 0:count-1
        distribution=path*"/distribution_"*string(i)
        push!(laws,processed_emission(data,distribution;elastic=mt==2))
        ap=distribution*"/applicability"
        push!(applicability,haskey(data.arrays,ap) ? processed_function(data,ap) : nothing)
        count>1 && last(applicability)===nothing && error("missing distribution applicability")
    end
    NuclearProduct(particle,processed_function(data,path*"/yield"),laws,applicability,
        particle==:neutron && data.attributes[reaction]["center_of_mass"]!=0,
        Float64(data.attributes[data.name]["atomic_weight_ratio"]))
end

sample_emission(law::UncorrelatedEmission,E,rng) =
    (;energy_eV=sample_energy(law.energy,E,rng),
      cosine=law.angle===nothing ? 2rand(rng)-1 : sample_angle(law.angle,E,rng))

sample_energy(law::NuclearTabularEnergy,E,rng)=sample_tabular_energy(law,E,rng).energy_eV

function sample_energy(law::ScalarEnergyLaw,E,rng)
    law.kind==:elastic && return law.mass_factor*E
    law.kind==:photon && return muladd(law.mass_factor,E,law.energy_eV)
    if law.kind==:level
        E>=law.energy_eV || throw(DomainError(E,"incident energy is below the kinematic level threshold"))
        return law.mass_factor*(E-law.energy_eV)
    end
    law.kind==:evaporation || error("unknown scalar energy law")
    theta=law.temperature(E);theta>0 || error("nonpositive evaporation temperature")
    maximum=(E-law.energy_eV)/theta
    maximum>0 || throw(DomainError(E,"incident energy is below the evaporation threshold"))
    # Invert the truncated Gamma(2,1) CDF; bounded bisection avoids rejection
    # stalls arbitrarily close to the threshold.
    cdf(x)=x<1e-3 ? x*x*(0.5+x*(-1/3+x*(1/8+x*(-1/30+x/144)))) : -expm1(-x)-x*exp(-x)
    target=rand(rng)*cdf(maximum);lo=0.;hi=maximum
    for _ in 1:64
        mid=(lo+hi)/2
        cdf(mid)<target ? (lo=mid) : (hi=mid)
    end
    theta*(lo+hi)/2
end

function sample_emission(law::KalbachEmission,E,rng)
    s=sample_tabular_energy(law.energy,E,rng)
    i=law.offsets[s.incident_index]+s.interval
    measure=law.energy.measures[s.incident_index]
    f=s.discrete || measure.interpolation==1 ? 0.0 : s.fraction
    r=f==0 ? law.precompound[i] : muladd(f,law.precompound[i+1]-law.precompound[i],law.precompound[i])
    a=f==0 ? law.slopes[i] : muladd(f,law.slopes[i+1]-law.slopes[i],law.slopes[i])
    (;energy_eV=s.energy_eV,cosine=sample_kalbach_cosine(r,a,rng))
end

function sample_emission(law::CorrelatedEmission,E,rng)
    s=sample_tabular_energy(law.energy,E,rng)
    i=law.offsets[s.incident_index]+s.interval
    measure=law.energy.measures[s.incident_index]
    # ACE's conditional angular convention: histogram chooses the lower
    # table, otherwise choose the nearest outgoing bin in cumulative mass.
    if !s.discrete && measure.interpolation!=1 && s.cdf_fraction>0.5
        i+=1
    end
    (;energy_eV=s.energy_eV,cosine=probability_quantile(law.angles[i],rand(rng)).value)
end

function sample_emission(law::PhaseSpaceEmission,E,rng)
    maximum=(law.total_mass-1)/law.total_mass*(law.target_mass/(law.target_mass+1)*E+law.Q_eV)
    maximum>=0 || throw(DomainError(E,"incident energy is below the phase-space threshold"))
    x=sum(abs2(randn(rng)) for _ in 1:3)
    y=sum(abs2(randn(rng)) for _ in 1:3law.particles-6)
    (;energy_eV=maximum*x/(x+y),cosine=2rand(rng)-1)
end

"""Sample a single inclusive product, then perform the neutron COM transform.

This samples one-particle marginal data. It does not assert that independently
sampled siblings constitute a microscopic energy-conserving nuclear event.
The transport heating estimator must handle that distinction explicitly.
"""
function sample_product(product::NuclearProduct,E,rng)
    selected=1
    if length(product.laws)>1
        weights=[f(E) for f in product.applicability]
        all(>=(0),weights) && abs(sum(weights)-1)<1e-6 || error("invalid distribution applicability sum")
        threshold=rand(rng)*sum(weights);cumulative=0.
        selected=length(weights)
        for i in eachindex(weights)
            cumulative+=weights[i]
            if threshold<cumulative
                selected=i
                break
            end
        end
    end
    sample=sample_emission(product.laws[selected],E,rng)
    s=if E isa Float64
        (energy_eV=Float64(sample.energy_eV)::Float64,cosine=Float64(sample.cosine)::Float64)
    else
        sample
    end
    if product.center_of_mass
        shift=sqrt(E)/(product.target_mass+1)
        speed=sqrt(s.energy_eV)
        parallel=muladd(speed,s.cosine,shift)
        transverse2=s.energy_eV*(1-s.cosine*s.cosine)
        energy=muladd(parallel,parallel,transverse2)
        cosine=energy==0 ? 1.0 : parallel/sqrt(energy)
        return (;energy_eV=energy,cosine)
    end
    s
end

"""Kalbach-Mann cosine from the normalized two-exponential mixture."""
function sample_kalbach_cosine(r,a,rng)
    isfinite(r) && isfinite(a) && 0<=r<=1 && a>=0 || throw(ArgumentError("invalid Kalbach-Mann parameters"))
    a<1e-8 && return 2rand(rng)-1
    sign=rand(rng)<(1+r)/2 ? 1.0 : -1.0
    u=1-rand(rng)
    sign*(1+log(u+(1-u)*exp(-2a))/a)
end
