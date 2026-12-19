"""Explicit D+T reaction closure for cell-local number-density states.

The rate is a Bosch–Hale Maxwellian reactivity fit (Bosch & Hale, Nuclear
Fusion 32 (1992), 611–631), expressed in SI after the cm³/s conversion. The
fit is used here as a low-order closure; no claim is made about non-Maxwellian
or out-of-range plasmas. Reaction energy is fixed to the D-T channel partition
3.5 MeV (He-4) + 14.1 MeV (neutron), not a candidate/search parameter.
"""
struct DTFusionModel
    alpha_deposition_fraction::Float64
    neutron_deposition_fraction::Float64
    function DTFusionModel(; alpha_deposition_fraction, neutron_deposition_fraction)
        fa, fn = Float64(alpha_deposition_fraction), Float64(neutron_deposition_fraction)
        all(isfinite, (fa, fn)) && 0.0 <= fa <= 1.0 && 0.0 <= fn <= 1.0 ||
            throw(ArgumentError("D-T deposition fractions must be explicitly supplied in [0,1]"))
        new(fa, fn)
    end
end

const DT_REACTION_STOICHIOMETRY = (D=-1.0, T=-1.0, He4=1.0, neutron=1.0)
const DT_ALPHA_ENERGY_J = 3.5e6 * SI_ELEMENTARY_CHARGE_C
const DT_NEUTRON_ENERGY_J = 14.1e6 * SI_ELEMENTARY_CHARGE_C
const DT_RELEASE_ENERGY_J = DT_ALPHA_ENERGY_J + DT_NEUTRON_ENERGY_J

function dt_event_channel()
    channel=TOML.parsefile(joinpath(@__DIR__,"..","models","law_core","dt_event_channel.toml"))
    isapprox(channel["event_energy_J"],DT_RELEASE_ENERGY_J;rtol=1e-12) ||
        throw(ArgumentError("D-T model channel differs from the executable energy partition"))
    channel
end
const _LAW_BOLTZMANN_J_K = SI_BOLTZMANN_J_K
const _LAW_KEV_J = 1.0e3 * SI_ELEMENTARY_CHARGE_C

function validate_state_driven_reaction_metadata(metadata)
    any(haskey(metadata, key) for key in ("birth_start_s", "birth_stop_s")) &&
        throw(ArgumentError("D-T reaction metadata cannot gate events by time; schedule external fuel or drive inputs"))
    nothing
end

"""Return fitted D-T Maxwellian reactivity in m³/s for ion temperature in K.

This implementation applies the published fit over 0.2 <= Ti < 100 keV;
temperatures outside the stated range are rejected instead of silently
extrapolated.
"""
function dt_bosch_hale_reactivity_m3_s(Ti_K::Real)
    T = Float64(Ti_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("ion temperature must be finite and positive"))
    Ti_keV = T * _LAW_BOLTZMANN_J_K / _LAW_KEV_J
    Ti_keV >= 0.2 || throw(ArgumentError("D-T Bosch-Hale closure requires Ti >= 0.2 keV"))
    Ti_keV < 100.0 || throw(ArgumentError("D-T Bosch-Hale closure is declared only for Ti < 100 keV"))

    # Bosch-Hale D-T coefficients and reduced-mass energy (keV); result is cm³/s.
    bg, mrc2 = 34.3827, 1_124_656.0
    c1, c2, c3 = 1.17302e-9, 0.0151361, 0.0751886
    c4, c5, c6, c7 = 0.00460643, 0.0135, -0.00010675, 1.366e-5
    theta_correction = Ti_keV * (c2 + Ti_keV * (c4 + Ti_keV * c6)) /
                       (1.0 + Ti_keV * (c3 + Ti_keV * (c5 + Ti_keV * c7)))
    theta = Ti_keV / (1.0 - theta_correction)
    isfinite(theta) && theta > 0.0 || throw(ArgumentError("D-T fit left its positive-temperature domain"))
    xi = (bg^2 / (4.0 * theta))^(1.0 / 3.0)
    value = 1.0e-6 * c1 * theta * sqrt(xi / (mrc2 * Ti_keV^3)) * exp(-3.0 * xi)
    isfinite(value) && value >= 0.0 || throw(ArgumentError("D-T reactivity fit returned a nonfinite value"))
    value
end

"""D-T event rate from an explicit Maxwellian reaction temperature.

`nD_m3`, `nT_m3`, `Ee_J_m3`, and `ne_m3` are cell vectors. The explicit
single-temperature approximation (`single_temperature=true`) uses `Te = 2 Ee / (3 ne kB)` as the
Maxwellian reaction temperature. Returns `(event_rate_m3_s, diagnostics)`;
the diagnostics provide all stoichiometric and energy channels for insertion
into the shared state residual. Reaction Q and alpha/neutron energies are fixed.
"""
function fusion_dt_rate(model::DTFusionModel, nD_m3, nT_m3, Ee_J_m3, ne_m3;
                        reaction_temperature_K=nothing, single_temperature::Bool=false)
    (reaction_temperature_K === nothing) == single_temperature ||
        throw(ArgumentError("D-T reaction requires either an explicit ion reaction temperature or single_temperature=true"))
    nD_m3 isa AbstractVector || throw(ArgumentError("nD_m3 must be a cell vector"))
    n = length(nD_m3)
    n > 0 || throw(ArgumentError("D-T reaction evaluation requires at least one cell"))
    nD = _law_reaction_vector("nD_m3", nD_m3, n)
    nT = _law_reaction_vector("nT_m3", nT_m3, n)
    Ee = _law_reaction_vector("Ee_J_m3", Ee_J_m3, n; strictly_positive=true)
    ne = _law_reaction_vector("ne_m3", ne_m3, n; strictly_positive=true)
    electron_temperature_K = (2.0 / (3.0 * _LAW_BOLTZMANN_J_K)) .* (Ee ./ ne)
    all(isfinite, electron_temperature_K) || throw(ArgumentError("electron temperature closure overflowed"))
    temperature_K = reaction_temperature_K === nothing ? electron_temperature_K :
        _law_reaction_vector("reaction temperature [K]", reaction_temperature_K, n;
                             strictly_positive=true)
    all(isfinite, temperature_K) || throw(ArgumentError("reaction temperature closure overflowed"))
    temperature_keV = temperature_K .* (_LAW_BOLTZMANN_J_K / _LAW_KEV_J)
    electron_temperature_keV = electron_temperature_K .* (_LAW_BOLTZMANN_J_K / _LAW_KEV_J)
    reactivity = dt_bosch_hale_reactivity_m3_s.(temperature_K)
    rate = nD .* nT .* reactivity
    all(isfinite, rate) || throw(ArgumentError("D-T event rate overflowed"))

    # Both reactants are consumed once per event; products are created once.
    D_source = -rate .* abs(DT_REACTION_STOICHIOMETRY.D)
    T_source = -rate .* abs(DT_REACTION_STOICHIOMETRY.T)
    He4_source = rate .* DT_REACTION_STOICHIOMETRY.He4
    neutron_source = rate .* DT_REACTION_STOICHIOMETRY.neutron
    release = rate .* DT_RELEASE_ENERGY_J
    alpha_deposited = rate .* DT_ALPHA_ENERGY_J .* model.alpha_deposition_fraction
    neutron_deposited = rate .* DT_NEUTRON_ENERGY_J .* model.neutron_deposition_fraction
    deposited = alpha_deposited .+ neutron_deposited
    escaped = release .- deposited
    all(isfinite, (release..., alpha_deposited..., neutron_deposited..., deposited..., escaped...)) ||
        throw(ArgumentError("D-T reaction energy channel overflowed"))
    diagnostics = (
        electron_temperature_K = electron_temperature_K,
        electron_temperature_keV = electron_temperature_keV,
        reaction_temperature_K = temperature_K,
        reaction_temperature_keV = temperature_keV,
        reactivity_m3_s = reactivity,
        D_consumption_rate_m3_s = D_source,
        T_consumption_rate_m3_s = T_source,
        He4_production_rate_m3_s = He4_source,
        neutron_production_rate_m3_s = neutron_source,
        species_source_m3_s = (D=D_source, T=T_source, He4=He4_source, neutron=neutron_source),
        fixed_Q_J_per_event = DT_RELEASE_ENERGY_J,
        release_power_density_W_m3 = release,
        alpha_deposition_fraction = model.alpha_deposition_fraction,
        alpha_deposition_power_density_W_m3 = alpha_deposited,
        neutron_deposition_fraction = model.neutron_deposition_fraction,
        neutron_deposition_power_density_W_m3 = neutron_deposited,
        deposition_power_density_W_m3 = deposited,
        escaped_power_density_W_m3 = escaped,
        escaped_energy_fraction = 1.0 -
            (DT_ALPHA_ENERGY_J * model.alpha_deposition_fraction +
             DT_NEUTRON_ENERGY_J * model.neutron_deposition_fraction) / DT_RELEASE_ENERGY_J,
        assumptions = (
            temperature_closure = reaction_temperature_K === nothing ?
                "single temperature: Te=2Ee/(3ne kB), used as Maxwellian reaction temperature" :
                "explicit Maxwellian reaction temperature supplied by the candidate; electron temperature remains Te=2Ee/(3ne kB)",
            rate_model = "Bosch-Hale D-T fit; 0.2 <= reaction temperature < 100 keV",
            channel = "D + T -> He4 + neutron",
            energy_partition_MeV = (alpha=3.5, neutron=14.1),
            product_transport = "not included in this local reaction source",
        ),
    )
    return rate, diagnostics
end

"""Evaluate D-T reaction rate from the supplied plasma state.

`time_s` is accepted only as an observation for time-indexed residual evaluation;
it never gates the reaction. Birth schedules belong on external fuel/drive
terms, not on the nuclear rate. Fuel densities and the declared Maxwellian
reaction temperature determine the rate.
"""
function dt_fusion_event_rate_at_time(model::DTFusionModel, nD_m3, nT_m3,
        Ee_J_m3, ne_m3; reaction_temperature_K=nothing, single_temperature::Bool=false, time_s=nothing)
    if time_s !== nothing
        t = Float64(time_s)
        isfinite(t) || throw(ArgumentError("reaction evaluation time must be finite"))
    end
    fusion_dt_rate(model, nD_m3, nT_m3, Ee_J_m3, ne_m3;
                   reaction_temperature_K, single_temperature)
end

"""Apply a declared conversion efficiency to nonnegative available power.

Efficiency is mandatory so an unspecified conversion stage cannot silently
be treated as ideal or lossless. Returns useful output and conversion loss in W.
"""
function explicit_power_conversion(input_power_W, efficiency::Real)
    eta = Float64(efficiency)
    isfinite(eta) && 0.0 <= eta <= 1.0 ||
        throw(ArgumentError("conversion efficiency must be explicitly declared in [0,1]"))
    input = input_power_W isa Real ? Float64(input_power_W) : Float64.(input_power_W)
    input_values = input isa Real ? (input,) : input
    all(x -> isfinite(x) && x >= 0.0, input_values) ||
        throw(ArgumentError("available power must be finite and nonnegative"))
    useful = eta .* input
    loss = (1.0 - eta) .* input
    (input_power_W=input, efficiency=eta, useful_output_W=useful,
     conversion_loss_W=loss, declared_assumption=true)
end

function _law_reaction_vector(name::AbstractString, values, n::Int; strictly_positive=false)
    values isa AbstractVector || throw(ArgumentError("$name must be a one-dimensional cell vector"))
    length(values) == n || throw(DimensionMismatch("$name has $(length(values)) cells; expected $n"))
    result = Float64.(values)
    all(isfinite, result) || throw(ArgumentError("$name contains nonfinite values"))
    all(x -> strictly_positive ? x > 0.0 : x >= 0.0, result) ||
        throw(ArgumentError("$name contains values outside its declared physical domain"))
    result
end

"""Evaluate D+T species sources and energy channels from the same cell states.

Arguments are cell vectors: D/T number density [m⁻³], ion temperature [K],
and cell volume [m³]. The event rate is `nD*nT*<σv>`; each event consumes one D
and one T and creates one He-4 and one neutron. Deposition fractions are
required constructor inputs. `escape` is the un-deposited part of the fixed
release energy. The returned deposited power is a total plasma thermal source;
splitting it between electron and ion equations is a separate, explicit
integration choice.
"""
function dt_fusion_sources(model::DTFusionModel, nD_m3, nT_m3, Ti_K, cell_volume_m3)
    nD_m3 isa AbstractVector || throw(ArgumentError("nD_m3 must be a cell vector"))
    n = length(nD_m3)
    nD = _law_reaction_vector("nD_m3", nD_m3, n)
    nT = _law_reaction_vector("nT_m3", nT_m3, n)
    Ti = _law_reaction_vector("Ti_K", Ti_K, n; strictly_positive=true)
    volume = _law_reaction_vector("cell_volume_m3", cell_volume_m3, n; strictly_positive=true)

    reactivity = dt_bosch_hale_reactivity_m3_s.(Ti)
    rate = nD .* nT .* reactivity
    all(isfinite, rate) || throw(ArgumentError("D-T reaction rate overflowed"))
    species_source = (
        D = -rate,
        T = -rate,
        He4 = rate,
        neutron = rate,
    )
    release = rate .* DT_RELEASE_ENERGY_J
    alpha_deposition = rate .* (DT_ALPHA_ENERGY_J * model.alpha_deposition_fraction)
    neutron_deposition = rate .* (DT_NEUTRON_ENERGY_J * model.neutron_deposition_fraction)
    deposited = alpha_deposition .+ neutron_deposition
    escaped = release .- deposited
    all(isfinite, (release..., alpha_deposition..., neutron_deposition..., escaped...)) ||
        throw(ArgumentError("D-T energy channel overflowed"))

    integrated_power(values) = sum(values .* volume)
    return (
        reactivity_m3_s = reactivity,
        reaction_rate_m3_s = rate,
        species_source_m3_s = species_source,
        release_power_density_W_m3 = release,
        alpha_deposition_power_density_W_m3 = alpha_deposition,
        neutron_deposition_power_density_W_m3 = neutron_deposition,
        deposition_power_density_W_m3 = deposited,
        escape_power_density_W_m3 = escaped,
        integrated_reaction_rate_s = integrated_power(rate),
        integrated_release_power_W = integrated_power(release),
        integrated_deposition_power_W = integrated_power(deposited),
        integrated_escape_power_W = integrated_power(escaped),
        energy_closure_error_W = integrated_power(release .- deposited .- escaped),
        fixed_channel_energy_J = DT_RELEASE_ENERGY_J,
        assumptions = (
            rate_model = "Bosch-Hale Maxwellian D-T fit; 0.2 <= Ti < 100 keV",
            channel = "D + T -> He4 + neutron",
            energy_partition_MeV = (alpha=3.5, neutron=14.1),
            alpha_deposition_fraction = model.alpha_deposition_fraction,
            neutron_deposition_fraction = model.neutron_deposition_fraction,
            product_transport = "not included in this local reaction source",
        ),
    )
end

# Ground-state atomic masses (u), AME2020 Table I. Electrons cancel
# for the charge-conserving channels audited here.
const NUCLEAR_ATOMIC_MASS_U=Dict(
    (1,0)=>1.00866491590, (1,1)=>1.00782503190, (2,1)=>2.01410177784,
    (3,1)=>3.01604928132, (3,2)=>3.01602932197, (4,2)=>4.00260325413,
    (6,3)=>6.0151228874, (7,3)=>7.016003434, (9,4)=>9.012183062,
    (10,5)=>10.012936862, (11,5)=>11.009305167, (12,6)=>12.0,
    (13,6)=>13.00335483534)


function nuclear_mass_defect_J(reactants,products)
    mass(inventory)=sum(count*NUCLEAR_ATOMIC_MASS_U[key] for (key,count) in inventory)
    (mass(reactants)-mass(products))*SI_ATOMIC_MASS_KG*SI_LIGHT_SPEED_M_S^2
end

const THERMAL_FUSION_CHANNELS=(
    dd_neutron=(reactants=((2,1),(2,1)),products=((3,2)=>1,(1,0)=>1),range_keV=(0.2,100.0),
        gamow_keV=31.3970^2,reduced_rest_keV=937814.0,coefficients=(5.43360e-18,5.85778e-3,7.68222e-3,0.,-2.96400e-6,0.,0.),
        source="https://doi.org/10.1088/0029-5515/32/4/I07"),
    dd_proton=(reactants=((2,1),(2,1)),products=((3,1)=>1,(1,1)=>1),range_keV=(0.2,100.0),
        gamow_keV=31.3970^2,reduced_rest_keV=937814.0,coefficients=(5.65718e-18,3.41267e-3,1.99167e-3,0.,1.05060e-5,0.,0.),
        source="https://doi.org/10.1088/0029-5515/32/4/I07"),
    d_he3=(reactants=((2,1),(3,2)),products=((4,2)=>1,(1,1)=>1),range_keV=(0.5,190.0),
        gamow_keV=68.7508^2,reduced_rest_keV=1124572.0,coefficients=(5.51036e-16,6.41918e-3,-2.02896e-3,-1.91080e-5,1.35776e-4,0.,0.),
        source="https://doi.org/10.1088/0029-5515/32/4/I07"),
    p_b11=(reactants=((1,1),(11,5)),products=((4,2)=>3,),range_keV=(10.0,500.0),
        gamow_keV=22589.0,reduced_rest_keV=859526.0,coefficients=(9.7827e-14,-5.1610e-2,1.3240e-1,3.8446e-4,1.2499e-3,-5.6715e-6,1.1615e-6),
        source="https://doi.org/10.1088/1741-4326/acda4b"))

function peres_maxwellian_rate(T,gamow_keV,reduced_rest_keV,coefficients)
    c1,c2,c3,c4,c5,c6,c7=coefficients
    θ=T/(1-T*(c2+T*(c4+T*c6))/(1+T*(c3+T*(c5+T*c7))))
    isfinite(θ) && θ>0 || throw(DomainError(θ,"fusion reactivity Padé temperature left its domain"))
    ξ=cbrt(gamow_keV/(4θ))
    c1*θ*sqrt(ξ/(reduced_rest_keV*T^3))*exp(-3ξ)
end

function proton_boron_low_temperature_rate(T,gamow_keV,reduced_rest_keV)
    # Tentori–Belloni Eqs. 9–15. Convert Table 1's MeV barn to keV m².
    mass=reduced_rest_keV*_LAW_KEV_J/SI_LIGHT_SPEED_M_S^2
    peak=cbrt(gamow_keV/4)*T^(2/3)
    width=4sqrt(T*peak/3)
    τ=3peak/T
    s=197*(1+5/(12τ))+0.269*(peak+35T/36)+2.54e-4*(peak^2+89peak*T/36)
    continuum=sqrt(2*_LAW_KEV_J/mass)*width*(s*1e-25)/T^1.5*exp(-τ)
    resonance=sqrt(8π*T*_LAW_KEV_J/mass)*(1.82e4*1e-25/2.35)/T^2*
        exp(-sqrt(gamow_keV/148)-148/T)
    continuum+resonance
end

"""Thermal Maxwellian reactivity in SI, within the evaluated fit range."""
function thermal_fusion_reactivity_m3_s(channel::Symbol,temperature_K::Real)
    model=getproperty(THERMAL_FUSION_CHANNELS,channel)
    T=temperature_K*(_LAW_BOLTZMANN_J_K/_LAW_KEV_J)
    lo,hi=model.range_keV
    isfinite(T) && lo<=T<=hi || throw(DomainError(T,"$channel ion temperature leaves its $(lo)–$(hi) keV fit"))
    if channel==:p_b11 && T<70
        return proton_boron_low_temperature_rate(T,model.gamow_keV,model.reduced_rest_keV)
    end
    peres_maxwellian_rate(T,model.gamow_keV,model.reduced_rest_keV,model.coefficients)
end

function nuclear_reactant_counts(model)
    a,b=model.reactants
    a==b ? (a=>2,) : (a=>1,b=>1)
end

function nuclear_product_energies(model)
    entrance=nuclear_reactant_counts(model)
    products=model.products
    release=nuclear_mass_defect_J(entrance,products)
    release>0 || throw(ArgumentError("thermal fusion channel requires a positive mass defect"))
    length(products)==1 && return (first(only(products))=>release,)
    a,b=first.(products)
    sum(last,products)==2 || throw(ArgumentError("kinetic partition needs a two-body channel or one product species"))
    mass((A,Z))=NUCLEAR_ATOMIC_MASS_U[(A,Z)]*SI_ATOMIC_MASS_KG-Z*SI_ELECTRON_MASS_KG
    m1,m2=mass(a),mass(b)
    incoming=sum(count*mass(k) for (k,count) in entrance)
    first_energy=release*(incoming-m1+m2)/(2incoming)
    (a=>first_energy,b=>(release-first_energy))
end

function thermal_fusion_event_channel(model)
    entrance=nuclear_reactant_counts(model)
    products=model.products
    totals(rows)=ntuple(i->sum(k[i]*n for (k,n) in rows),2)
    totals(entrance)==totals(products) || throw(ArgumentError("thermal fusion channel violates nucleon or charge conservation"))
    participant(rows)=[Dict("nucleon_number"=>k[1],"charge_number"=>k[2],"count"=>n) for (k,n) in rows]
    compound=(totals(entrance)=>1,)
    stages=[Dict("consumed"=>participant(a),"produced"=>participant(b)) for (a,b) in
        ((entrance,compound),(compound,products))]
    Dict("mechanism"=>"compound_nucleus","source"=>model.source,"event_energy_J"=>nuclear_mass_defect_J(entrance,products),
        "basis"=>"State-driven Maxwellian reactivity and evaluated ground-state endpoint masses","stages"=>stages)
end
