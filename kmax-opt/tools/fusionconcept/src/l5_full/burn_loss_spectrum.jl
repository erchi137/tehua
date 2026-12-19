"""A diagnostic adapter; all burn equations remain in the original support."""
struct SpectralBurnSupport{S,C}
    original::S
    losses::Vector{NamedTuple}
    births::Vector{NamedTuple}
    sol_cells::C
end

function Base.getproperty(s::SpectralBurnSupport,name::Symbol)
    name in (:original,:losses,:births,:sol_cells) ? getfield(s,name) : getproperty(getfield(s,:original),name)
end

Base.propertynames(s::SpectralBurnSupport,private::Bool=false)=
    Tuple(unique((fieldnames(SpectralBurnSupport)...,propertynames(getfield(s,:original),private)...)))

"""Resolve the original slowing model's outgoing alpha energy measure.

The upstream step still performs every population update. This observer uses
the same input populations, published Stix rates and loss probabilities, then
checks its zeroth and first moments against the upstream returned loss. It
adds no angular law: the energy-only slowing model does not determine the
post-scattering parallel energy needed to certify an electrostatic collector.
"""
function Edge.slow_alphas!(fast,pop,s::SpectralBurnSupport,dt,events,recoil)
    base=s.original;grid=base.g;energies=base.fast_energy
    loss=last(base.orbit.loss);birth=Edge.Qalpha+recoil/events
    mode=Edge.alpha_drag_model(base)
    alpha_electron_drag=String(mode)
    before=copy(fast)
    Edge.deposit_at!(before,energies,(1-loss)*events,birth)
    n=Edge.density_moment(pop)
    Ti=(Edge.energy_moment(grid,pop[:,1:2])/(n[1]+n[2]))*(2/3)*Edge.keV_J/Edge.SI.SI_BOLTZMANN_J_K
    Te=(sum(grid.energy.*pop[:,4])/n[4])*(2/3)*Edge.keV_J/Edge.SI.SI_BOLTZMANN_J_K
    ne=n[4]*Edge.density_unit
    speed=sqrt(2birth*Edge.keV_J/Edge.masses[3])
    a,b,_=Edge.stix_rates(ne,Te,Ti,speed,mode)
    birth_speed=speed
    minimum_midpoint=Inf
    prompt_count=loss*events
    prompt_energy=birth*exp(-2last(base.orbit.rows).mean_loss_time_s*(a+b))
    bins=NamedTuple[]
    prompt_count>0 && push!(bins,(;count=Float64(prompt_count),energy_keV=Float64(prompt_energy),alpha_electron_drag,mechanism="prompt_orbit_loss"))
    for j in eachindex(energies)
        before[j]==0 && continue
        speed=sqrt(2energies[j]*Edge.keV_J/Edge.masses[3])
        a,b,_=Edge.stix_rates(ne,Te,Ti,speed,mode)
        midpoint=speed*exp(-.5dt*(a+b))
        minimum_midpoint=min(minimum_midpoint,midpoint)
        _,_,scatter=Edge.stix_rates(ne,Te,Ti,midpoint,mode)
        probability=Edge.linear_sample(base.orbit.energies,base.orbit.loss,
            clamp(energies[j],first(base.orbit.energies),last(base.orbit.energies)))
        count=before[j]*(-expm1(-dt*scatter*probability))
        count>0 && push!(bins,(;count=Float64(count),energy_keV=Float64(energies[j]),alpha_electron_drag,mechanism="pitch_scattering_loss"))
    end
    diagnostic=if mode==Edge.Hybrid.MAXWELLIAN_SPEED
        # Local energy rates are per alpha. They are never credited to heat or wall power.
        sample(v)=Edge.Hybrid.maxwellian_energy_loss(Edge.Hybrid.α,ne,Te,Ti,v,16.)
        occupied=isfinite(minimum_midpoint) ? (;lowest_occupied_midpoint=sample(minimum_midpoint)) : (;)
        (;alpha_energy_rate=(;ne_m3=ne,Te_K=Te,Ti_K=Ti,log_Lambda=16.,birth=sample(birth_speed),
            grid_floor=sample(sqrt(2first(energies)*Edge.keV_J/Edge.masses[3])),occupied...))
    else
        (;)
    end
    push!(s.births,(;count=Float64(events),energy_keV=Float64(birth),alpha_electron_drag,diagnostic...))
    result=Edge.slow_alphas!(fast,pop,base,dt,events,recoil)
    count=sum(b.count for b in bins;init=0.)
    energy=sum(b.count*b.energy_keV for b in bins;init=0.)
    isapprox(count,result.lost_n;rtol=1e-12,atol=0) &&
        isapprox(energy,result.lost_E;rtol=1e-12,atol=0) ||
        error("recorded alpha spectrum does not reproduce the unchanged slowing model")
    append!(s.losses,bins)
    result
end

function alpha_loss_spectrum(bins,number_unit,duration_s,mode)
    alpha_electron_drag=String(Edge.Hybrid.electron_drag_model(mode))
    all(b->b.alpha_electron_drag==alpha_electron_drag,bins) ||
        throw(ArgumentError("alpha losses from different electron drag laws"))
    rates=Float64[b.count*number_unit/duration_s for b in bins]
    energies=Float64[1000b.energy_keV for b in bins]
    (;alpha_electron_drag,energy_eV=energies,rate_s=rates,charge_number=fill(2.,length(bins)),
        mechanism=String[b.mechanism for b in bins],particle_rate_s=sum(rates),
        power_W=sum(rates.*energies)*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C,
        parallel_energy_resolved=false,collector_acceptance_resolved=false,
        source="energy-resolved losses of the unchanged seven-species burn/slowing solve")
end

"""Bind the same-window alpha losses to the declared collector entrance model.

Prompt operators use the highest-energy orbit cohort. Its end-aperture
fraction annotates those losses. Pitch-scattered losses retain unknown
direction. Their full power remains in the empirical upper scenario. No
collector inlet is certified by an aperture crossing alone, so the lower
plant case transfers zero and leaves the losses on the burn boundary.
"""
function burn_window_dec(window,declaration,orbit)
    get(orbit,:end_apertures_traced,false) || throw(ArgumentError("same-geometry end-aperture orbit tracing required"))
    spectrum=window.fast_alpha_loss_spectrum
    spectrum.alpha_electron_drag==window.alpha_electron_drag ||
        throw(ArgumentError("collector and alpha burn use different drag laws"))
    isempty(spectrum.energy_eV) && return nothing
    stages=declaration.collector_voltage_V
    cohort=last(orbit.rows)
    routed=count(o->o.entrance==:end_aperture,cohort.outcomes)
    uncertain=count(o->o.entrance==:unresolved || o.unresolved,cohort.outcomes)
    unresolved_trajectories=cohort.unresolved
    classified=cohort.lost+unresolved_trajectories
    conditional=cohort.lost==0 ? 0. : routed/cohort.lost
    upper=classified==0 ? 1. : last(GK.Coils.boris_wilson(routed+uncertain,classified))
    prompt=spectrum.mechanism.=="prompt_orbit_loss"
    e=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    prompt_W=sum(spectrum.energy_eV[prompt].*spectrum.rate_s[prompt])*e
    upper_rates=spectrum.rate_s.*ifelse.(prompt,upper,1.)
    function simulate(parallel,rates)
        Plant.electrostatic_dec(spectrum.energy_eV,parallel,rates,spectrum.charge_number,stages;
            stage_transmission=declaration.stage_transmission,
            secondary_loss_eV_per_ion=declaration.secondary_loss_eV_per_ion,
            dc_ac_efficiency=declaration.dc_ac_efficiency)
    end
    # Less parallel energy can select a stage with better survival or lower
    # secondary losses. Maximize attainable power over all eligible stages.
    survival=accumulate(*,declaration.stage_transmission)
    ideal_parallel=map(spectrum.energy_eV,spectrum.charge_number) do energy,charge
        eligible=findall(v->charge*v<=energy,stages)
        isempty(eligible) && return 0.
        stage=argmax(i->survival[i]*(charge*stages[i]-declaration.secondary_loss_eV_per_ion[i]),eligible)
        charge*stages[stage]
    end
    lower_result=simulate(zeros(length(upper_rates)),zeros(length(upper_rates)))
    upper_result=simulate(ideal_parallel,upper_rates)
    upper_result.incident_ion_power_W<=spectrum.power_W*(1+1e-12) &&
        lower_result.relative_energy_defect<1e-12 && upper_result.relative_energy_defect<1e-12 ||
        throw(ArgumentError("DEC does not conserve its same-window alpha power"))
    (;lower=lower_result,upper=upper_result,source=spectrum.source,collector_stage_count=length(stages),angular_acceptance_resolved=false,
        geometry_sha256=orbit.geometry_sha256,aperture_prompt_crossings=routed,aperture_route_uncertain=uncertain,
        prompt_loss_cohort=cohort.lost,prompt_aperture_power_estimate_W=prompt_W*conditional,
        prompt_aperture_fraction_upper_wilson95=upper,pitch_scattering_route_unresolved=true,
        gross_electric_interval_W=(lower_result.gross_electric_W,upper_result.gross_electric_W))
end
