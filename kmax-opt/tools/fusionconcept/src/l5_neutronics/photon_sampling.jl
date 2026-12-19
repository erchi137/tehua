const PHOTON_ELECTRON_REST_EV = 510998.95069
const PHOTON_FINE_STRUCTURE = 7.2973525693e-3
const PHOTON_HC_EV_ANGSTROM = 12398.419843320026
const PHOTON_INTERACTIONS = (:coherent,:incoherent,:photoelectric,
    :pair_production_electron,:pair_production_nuclear)

"""Symmetric Compton profile with a linear interior and exponential tail.

The tabulated profile is integrated by its stated piecewise-linear shape.
The last two samples define a decaying log-linear tail. Normalization
includes that tail; the original integral is retained for input auditing.
"""
struct ComptonProfile
    momentum::Vector{Float64}
    density::Vector{Float64}
    integral::Vector{Float64}
    tail_slope::Float64
    original_total::Float64
end

function ComptonProfile(momentum,density)
    p,j=Float64.(momentum),Float64.(density)
    length(p)==length(j)>=2 && first(p)==0 && all(isfinite,p) && all(isfinite,j) &&
        all(>(0),diff(p)) && all(>=(0),j) && j[end]>0 && j[end-1]>j[end] ||
        throw(ArgumentError("invalid Compton profile or nondecaying tail"))
    c=[0.;cumsum((j[1:end-1]+j[2:end]).*diff(p)./2)]
    slope=log(j[end]/j[end-1])/(p[end]-p[end-1])
    total=2(c[end]-j[end]/slope)
    ComptonProfile(p,j./total,c./total,slope,total)
end

function compton_half_integral(profile::ComptonProfile,p)
    p>=0 || throw(DomainError(p,"nonnegative profile momentum required"))
    if p>=last(profile.momentum)
        return last(profile.integral)+last(profile.density)*
            expm1(profile.tail_slope*(p-last(profile.momentum)))/profile.tail_slope
    end
    i=searchsortedlast(profile.momentum,p)
    h=p-profile.momentum[i];slope=(profile.density[i+1]-profile.density[i])/
        (profile.momentum[i+1]-profile.momentum[i])
    profile.integral[i]+h*(profile.density[i]+h*slope/2)
end

function compton_cdf(profile::ComptonProfile,p)
    if p < -last(profile.momentum)
        return -last(profile.density)*exp(profile.tail_slope*(-p-last(profile.momentum)))/profile.tail_slope
    end
    p<0 ? 0.5-compton_half_integral(profile,-p) : 0.5+compton_half_integral(profile,p)
end

function compton_quantile(profile::ComptonProfile,u)
    0<u<1 || throw(DomainError(u,"profile probability must lie strictly between zero and one"))
    sign=u<0.5 ? -1. : 1.;h=abs(u-0.5)
    if h>=last(profile.integral)
        # Using the survival probability avoids subtracting two numbers
        # close to one when sampling the negative momentum tail.
        survival=min(u,1-u)
        p=last(profile.momentum)+log(survival*(-profile.tail_slope)/last(profile.density))/profile.tail_slope
        return sign*p
    end
    i=min(searchsortedlast(profile.integral,h),length(profile.momentum)-1)
    area=h-profile.integral[i];width=profile.momentum[i+1]-profile.momentum[i]
    a,b=profile.density[i],profile.density[i+1];slope=(b-a)/width
    denominator=a+sqrt(max(0.0,a*a+2slope*area))
    distance=area==0 ? 0. : 2area/denominator
    sign*(profile.momentum[i]+distance)
end

function nuclear_choice(weights,rng)
    all(x->isfinite(x)&&x>=0,weights) || error("invalid categorical probabilities")
    total=sum(weights);total>0 || error("zero categorical probability")
    threshold=rand(rng)*total;cumulative=0.
    for i in eachindex(weights)
        cumulative+=weights[i]
        threshold<cumulative && return i
    end
    fallback=findlast(>(0),weights)
    fallback===nothing && error("zero categorical probability")
    fallback
end

"""Free-electron Klein-Nishina sampling using a 1/e + e proposal.

Here e is the outgoing/incoming photon-energy ratio. Both proposal
components have analytic inverse CDFs. The rejection factor lies in [1/2,1].
"""
function sample_klein_nishina(E,rng)
    isfinite(E) && E>0 || throw(DomainError(E,"positive photon energy required"))
    k=E/PHOTON_ELECTRON_REST_EV;minimum_ratio=inv(1+2k)
    log_weight=log1p(2k);linear_weight=(1-minimum_ratio)*(1+minimum_ratio)/2
    while true
        ratio=rand(rng)<log_weight/(log_weight+linear_weight) ?
            exp(-rand(rng)*log_weight) : sqrt(muladd(rand(rng),1-minimum_ratio^2,minimum_ratio^2))
        cosine=1-(1-ratio)/(k*ratio)
        rejection=1-(1-cosine^2)/(ratio+inv(ratio))
        rand(rng)<rejection && return (;energy_eV=E*ratio,cosine)
    end
end

function function_with_constant_ends(table::ENDFTabulation,x)
    x<=first(table.x) && return first(table.y)
    x>=last(table.x) && return last(table.y)
    table(x)
end

"""Rayleigh angle from evaluated integrated squared form factors.

As in the documented OpenMC treatment, anomalous scattering is not used.
Momentum transfer is in inverse Angstroms in the processed photoatomic data.
"""
function sample_coherent_angle(integral::ENDFTabulation,E,rng)
    xmax2=(E/PHOTON_HC_EV_ANGSTROM)^2
    limit=function_with_constant_ends(integral,xmax2)
    limit>0 || error("empty coherent scattering distribution")
    while true
        value=rand(rng)*limit
        i=min(searchsortedlast(integral.y,value),length(integral.y)-1)
        while integral.y[i+1]==integral.y[i]
            i+=1
        end
        x2=muladd((value-integral.y[i])/(integral.y[i+1]-integral.y[i]),
            integral.x[i+1]-integral.x[i],integral.x[i])
        cosine=1-2x2/xmax2
        -1-8eps()<=cosine<=1 || error("coherent angle outside its physical support")
        rand(rng)<(1+cosine^2)/2 && return max(-1.0,cosine)
    end
end

struct AtomicSubshell
    designator::String
    binding_eV::Float64
    cross_section::ENDFTabulation
    transitions::Matrix{Float64}
    transition_normalization::Float64
end

struct PhotonKernel
    name::String
    atomic_number::Int
    cross_sections::NTuple{5,ENDFTabulation}
    coherent_integral::ENDFTabulation
    incoherent_factor::ENDFTabulation
    profiles::Vector{ComptonProfile}
    profile_binding_eV::Vector{Float64}
    profile_electron_counts::Vector{Float64}
    profile_relaxation_index::Vector{Int}
    shells::Vector{AtomicSubshell}
end

function subshell_number(name)
    name=="K" && return 1
    principal=findfirst(==(first(name)),"KLMNOPQ")
    principal===nothing && throw(ArgumentError("unknown atomic subshell"))
    (principal-1)^2+parse(Int,name[2:end])
end

function PhotonKernel(data::ProcessedNuclearData)
    data.metadata["particle"]=="photon" || throw(ArgumentError("photoatomic data required"))
    prefix=data.name;energies=Float64.(data.arrays[prefix*"/energy"])
    names=String.(data.attributes[prefix*"/subshells"]["designators"])
    indices=Dict(subshell_number(name)=>i for (i,name) in enumerate(names));indices[0]=0
    shells=AtomicSubshell[]
    for name in names
        path=prefix*"/subshells/"*name
        offset=Int(data.attributes[path*"/xs"]["threshold_idx"])
        xs=Float64.(data.arrays[path*"/xs"])
        grid=energies[offset+1:offset+length(xs)]
        table=ENDFTabulation(grid,xs,collect(2:length(grid)),
            [xs[i]>0 && xs[i+1]>0 ? 5 : 2 for i in 1:length(grid)-1])
        transitions=haskey(data.arrays,path*"/transitions") ?
            copy(data.arrays[path*"/transitions"]) : zeros(0,4)
        normalization=isempty(transitions) ? 1. : sum(transitions[:,4])
        normalization>0 && all(>=(0),transitions) || error("invalid atomic transitions")
        if !isempty(transitions)
            transitions[:,4]./=normalization
            for row in axes(transitions,1),column in 1:2
                transitions[row,column]=indices[Int(transitions[row,column])]
            end
        end
        push!(shells,AtomicSubshell(name,Float64(data.attributes[path]["binding_energy"]),
            table,transitions,normalization))
    end
    pz=data.arrays[prefix*"/compton_profiles/pz"]
    profiles=[ComptonProfile(pz,row) for row in eachrow(data.arrays[prefix*"/compton_profiles/J"])]
    bindings=Float64.(data.arrays[prefix*"/compton_profiles/binding_energy"])
    counts=Float64.(data.arrays[prefix*"/compton_profiles/num_electrons"])
    length(profiles)==length(bindings)==length(counts) || error("Compton shell dimension mismatch")
    all(>(0),counts) && all(>=(0),bindings) || error("invalid Compton shell population")
    relaxation=map(bindings) do energy
        i=findfirst(s->isapprox(s.binding_eV,energy;rtol=1e-6,atol=0),shells)
        i===nothing ? 0 : i
    end
    coherent=processed_function(data,prefix*"/coherent/integrated_scattering_factor")
    incoherent=processed_function(data,prefix*"/incoherent/scattering_factor")
    issorted(coherent.y) && all(>=(0),incoherent.y) || error("invalid photon scattering factor")
    PhotonKernel(prefix,Int(data.attributes[prefix]["Z"]),
        ntuple(i->processed_photon_cross_section(data,PHOTON_INTERACTIONS[i]),5),
        coherent,incoherent,profiles,bindings,counts,relaxation,shells)
end

function compton_momentum(E,outgoing,cosine)
    numerator=E-outgoing-E*outgoing*(1-cosine)/PHOTON_ELECTRON_REST_EV
    denominator=PHOTON_FINE_STRUCTURE*sqrt((E-outgoing)^2+2E*outgoing*(1-cosine))
    -numerator/denominator
end

"""Bound-electron impulse approximation with evaluated Compton profiles.

Shell probabilities include their kinematically accessible momentum mass.
The extra outgoing-energy rejection supplies the impulse-approximation
Jacobian. Bisection solves the unsquared momentum equation and therefore
cannot choose the wrong branch of its squared quadratic.
"""
function sample_bound_compton(kernel::PhotonKernel,E,rng,lower_cdf=Float64[],upper_cdf=Float64[],weights=Float64[])
    xmax=E/PHOTON_HC_EV_ANGSTROM
    factor=kernel.incoherent_factor
    last_index=min(searchsortedlast(factor.x,xmax),length(factor.y))
    # Some evaluated scattering functions slightly overshoot their large-x
    # limit. Use the actual support maximum as the rejection bound; do not
    # replace those data by a monotone envelope in the sampled density.
    maximum_factor=max(function_with_constant_ends(factor,xmax),
        maximum(view(factor.y,1:max(last_index,1))))
    maximum_factor>0 || error("empty incoherent scattering distribution")
    cosine=0.0
    while true
        trial=sample_klein_nishina(E,rng)
        transfer=xmax*sqrt((1-trial.cosine)/2)
        if rand(rng)*maximum_factor<function_with_constant_ends(kernel.incoherent_factor,transfer)
            cosine=trial.cosine
            break
        end
    end
    lower=-inv(PHOTON_FINE_STRUCTURE)
    count=length(kernel.profiles)
    resize!(lower_cdf,count);resize!(upper_cdf,count);resize!(weights,count)
    fill!(weights,0)
    for i in eachindex(weights)
        lower_cdf[i]=compton_cdf(kernel.profiles[i],lower)
        binding=kernel.profile_binding_eV[i]
        E>binding || continue
        upper=compton_momentum(E,E-binding,cosine)
        upper_cdf[i]=compton_cdf(kernel.profiles[i],upper)
        weights[i]=kernel.profile_electron_counts[i]*(upper_cdf[i]-lower_cdf[i])
    end
    while true
        shell=nuclear_choice(weights,rng)
        u=muladd(rand(rng),upper_cdf[shell]-lower_cdf[shell],lower_cdf[shell])
        momentum=compton_quantile(kernel.profiles[shell],u)
        lo=0.;hi=E-kernel.profile_binding_eV[shell]
        for _ in 1:58
            mid=(lo+hi)/2
            compton_momentum(E,mid,cosine)<momentum ? (lo=mid) : (hi=mid)
        end
        outgoing=(lo+hi)/2
        rand(rng)*E<outgoing && return (;energy_eV=outgoing,cosine,shell,
            binding_eV=kernel.profile_binding_eV[shell],momentum)
    end
end

const PhotonSecondary = NamedTuple{(:energy_eV,:cosine,:azimuth),Tuple{Float64,Float64,Float64}}
isotropic_photon(E,rng)=(energy_eV=Float64(E),cosine=2rand(rng)-1,azimuth=2π*rand(rng))

struct PhotonEventWorkspace
    photons::Vector{PhotonSecondary}
    vacancies::Vector{Int}
    lower_cdf::Vector{Float64}
    upper_cdf::Vector{Float64}
    weights::Vector{Float64}
end
PhotonEventWorkspace()=PhotonEventWorkspace(PhotonSecondary[],Int[],Float64[],Float64[],Float64[])

"""Follow the evaluated radiative/Auger vacancy cascade to the valence shell.

Auger kinetic energy and terminal valence-hole energy are deposited locally.
Fluorescence photons are returned for transport. A tabulation energy defect
is retained independently; it is never added to or subtracted from heating.
"""
function atomic_relaxation(kernel::PhotonKernel,index,rng,photons=PhotonSecondary[],stack=Int[])
    1<=index<=length(kernel.shells) || throw(ArgumentError("invalid atomic vacancy"))
    first_secondary=length(photons)+1
    empty!(stack);push!(stack,index)
    charged=terminal=0.
    while !isempty(stack)
        current=pop!(stack);shell=kernel.shells[current];table=shell.transitions
        if isempty(table)
            terminal+=shell.binding_eV
            continue
        end
        row=nuclear_choice(view(table,:,4),rng)
        primary,secondary=Int(table[row,1]),Int(table[row,2]);energy=table[row,3]
        primary>current && (secondary==0 || current<secondary<=length(kernel.shells)) ||
            error("atomic cascade does not move toward the valence shells")
        push!(stack,primary)
        if secondary==0
            push!(photons,isotropic_photon(energy,rng))
        else
            push!(stack,secondary);charged+=energy
        end
    end
    total=sum(p.energy_eV for p in @view(photons[first_secondary:end]);init=0.)+charged+terminal
    (;photons,charged_heat_eV=charged,atomic_heat_eV=terminal,
        evaluation_defect_eV=kernel.shells[index].binding_eV-total)
end

"""One photon collision under a local charged-particle energy approximation.

Rayleigh, Doppler-broadened Compton, photoelectric fluorescence/Auger and
pair-annihilation photons are explicit. Charged-particle ranges and electron
bremsstrahlung are not represented here and must be bounded before reactor
heating is certified. For unmatched Compton/relaxation shell energies the
binding energy is local and separately reported, as the two evaluations do
not supply an identical vacancy. No artificial event energy correction is made.
"""
function sample_photon_event(kernel::PhotonKernel,E,interaction::Symbol,rng,work=PhotonEventWorkspace())
    isfinite(E) && E>0 || throw(DomainError(E,"positive photon energy required"))
    photons=work.photons;empty!(photons)
    charged=atomic=unmapped=0.
    primary_defect=cascade_defect=0.
    if interaction==:coherent
        push!(photons,(energy_eV=Float64(E),cosine=sample_coherent_angle(kernel.coherent_integral,E,rng),azimuth=2π*rand(rng)))
    elseif interaction==:incoherent
        s=sample_bound_compton(kernel,E,rng,work.lower_cdf,work.upper_cdf,work.weights)
        push!(photons,(energy_eV=s.energy_eV,cosine=s.cosine,azimuth=2π*rand(rng)))
        charged=(E-s.binding_eV)-s.energy_eV
        primary_defect=E-s.energy_eV-charged-s.binding_eV
        index=kernel.profile_relaxation_index[s.shell]
        if index==0
            atomic=s.binding_eV;unmapped=atomic
        else
            relaxation=atomic_relaxation(kernel,index,rng,photons,work.vacancies)
            charged+=relaxation.charged_heat_eV;atomic+=relaxation.atomic_heat_eV
            cascade_defect=relaxation.evaluation_defect_eV
        end
    elseif interaction==:photoelectric
        weights=resize!(work.weights,length(kernel.shells))
        for (i,s) in pairs(kernel.shells)
            weights[i]=E>s.binding_eV && E>=first(s.cross_section.x) ? s.cross_section(E) : 0.
        end
        index=nuclear_choice(weights,rng)
        charged=E-kernel.shells[index].binding_eV
        primary_defect=E-charged-kernel.shells[index].binding_eV
        relaxation=atomic_relaxation(kernel,index,rng,photons,work.vacancies)
        charged+=relaxation.charged_heat_eV;atomic+=relaxation.atomic_heat_eV
        cascade_defect=relaxation.evaluation_defect_eV
    elseif interaction in (:pair_production_nuclear,:pair_production_electron)
        threshold=(interaction==:pair_production_electron ? 4 : 2)*PHOTON_ELECTRON_REST_EV
        E>=threshold || throw(DomainError(E,"photon is below the pair-production threshold"))
        charged=E-2PHOTON_ELECTRON_REST_EV
        a=isotropic_photon(PHOTON_ELECTRON_REST_EV,rng)
        push!(photons,a,(energy_eV=a.energy_eV,cosine=-a.cosine,azimuth=mod(a.azimuth+π,2π)))
    else
        throw(ArgumentError("unknown photon interaction"))
    end
    charged>=0 && atomic>=0 || error("negative photon-event local heating")
    defect=E-charged-atomic-sum(p.energy_eV for p in photons;init=0.)
    interaction in (:coherent,:pair_production_nuclear,:pair_production_electron) && (primary_defect=defect)
    (;photons,charged_heat_eV=charged,atomic_heat_eV=atomic,
        unmapped_compton_binding_eV=unmapped,energy_defect_eV=defect,
        primary_energy_defect_eV=primary_defect,atomic_evaluation_defect_eV=cascade_defect,
        whole_atomic_history_conserves=abs(defect)/E<1e-12)
end
