"""Local, SI-valued radiation and fast-alpha collision closures.

These functions return instantaneous cell-local source densities; they do not
advance states.  They assume fully ionized Maxwellian background species and
the weak-test-particle limit. The radiation closure combines electron-ion
and electron-electron thermal free-free emission.

The fast-alpha closure is deliberately a single energy group: its represented
particles are monoenergetic at the explicitly supplied representative energy.
The group inventory is divided by that energy to infer an effective group
number density.  Coulomb energy-loss rates are evaluated from the Maxwellian
test-particle energy-transfer formula, separately for electrons and each ion
species.  This is not a slowing-down distribution or a resolved trajectory in
particle energy; accuracy depends on the declared representative energy.
"""

const _LAW_PARTICLE_E_CHARGE_C = SI_ELEMENTARY_CHARGE_C
const _LAW_PARTICLE_KB_J_K = SI_BOLTZMANN_J_K
const _LAW_PARTICLE_EPS0_F_M = SI_VACUUM_PERMITTIVITY_F_M
const _LAW_PARTICLE_HBAR_J_S = SI_REDUCED_PLANCK_J_S
const _LAW_PARTICLE_ME_KG = SI_ELECTRON_MASS_KG
const _LAW_PARTICLE_ALPHA_MASS_KG = 6.6446573357e-27
const _LAW_PARTICLE_ALPHA_Z = 2.0
const _LAW_PARTICLE_C_M_S = SI_LIGHT_SPEED_M_S

function _law_particle_finite_positive(name::AbstractString, value::Real)
    x = Float64(value)
    isfinite(x) && x > 0.0 || throw(ArgumentError("$name must be finite and positive"))
    x
end

function _law_particle_finite_nonnegative(name::AbstractString, value::Real)
    x = Float64(value)
    isfinite(x) && x >= 0.0 || throw(ArgumentError("$name must be finite and nonnegative"))
    x
end

function _law_particle_vector(name::AbstractString, values; strictly_positive=false,
                              nonnegative=false)
    values isa AbstractVector || throw(ArgumentError("$name must be a one-dimensional vector"))
    result = Float64.(vec(values))
    isempty(result) && throw(ArgumentError("$name cannot be empty"))
    all(isfinite, result) || throw(ArgumentError("$name contains nonfinite values"))
    if strictly_positive
        all(>(0.0), result) || throw(ArgumentError("$name must be strictly positive"))
    elseif nonnegative
        all(>=(0.0), result) || throw(ArgumentError("$name must be nonnegative"))
    end
    result
end

"""Frequency-integrated optically thin bremsstrahlung power density [W m⁻³].

`n_i_m3` and `ion_charge_state` are matching species vectors. The low
temperature electron-ion normalization follows NRL (2023), Eq. (30).
The mildly relativistic electron-ion correction and independent
electron-electron cooling follow Svensson (1982), Eqs. (17) and (19).
The supported plasma is optically thin and fully ionized, with thermal
electrons, negligible positron density, and `0 < k_B T_e <= m_e c²`.
See https://doi.org/10.1086/160082.
"""
function law_optically_thin_bremsstrahlung_power_density_W_m3(
        n_e_m3::Real, T_e_K::Real, n_i_m3::AbstractVector,
        ion_charge_state::AbstractVector)
    ne = _law_particle_finite_positive("electron density [m^-3]", n_e_m3)
    te = _law_particle_finite_positive("electron temperature [K]", T_e_K)
    ni = _law_particle_vector("ion density [m^-3]", n_i_m3; nonnegative=true)
    zi = _law_particle_vector("ion charge state", ion_charge_state; strictly_positive=true)
    length(ni) == length(zi) || throw(DimensionMismatch("ion density and charge vectors must match"))
    all(z -> isinteger(z), zi) || throw(ArgumentError("fully stripped ion charge states must be positive integers"))

    sum(values(thermal_free_free_components(ne,te,sum((zi .^ 2) .* ni))))
end

function thermal_free_free_components(ne,te,charge_weighted_ion_density)
    all(isfinite,(ne,te,charge_weighted_ion_density)) && ne>0 && te>0 && charge_weighted_ion_density>=0 ||
        throw(DomainError((ne,te,charge_weighted_ion_density),"invalid free-free plasma state"))
    kT=SI_BOLTZMANN_J_K*te
    rest=SI_ELECTRON_MASS_KG*SI_LIGHT_SPEED_M_S^2
    θ=kT/rest
    θ<=1 || throw(DomainError(θ,"thermal free-free closure requires kT/mₑc² ≤ 1"))
    te_eV=kT/SI_ELEMENTARY_CHARGE_C
    electron_ion=1.69e-38*ne*sqrt(te_eV)*charge_weighted_ion_density*(1+1.781θ^1.34)
    radius=SI_ELEMENTARY_CHARGE_C^2/(4π*SI_VACUUM_PERMITTIVITY_F_M*rest)
    α=SI_ELEMENTARY_CHARGE_C^2/(4π*SI_VACUUM_PERMITTIVITY_F_M*SI_REDUCED_PLANCK_J_S*SI_LIGHT_SPEED_M_S)
    electron_electron=ne^2*SI_LIGHT_SPEED_M_S*radius^2*rest*α*
        (20/(9sqrt(π)))*(44-3π^2)*θ^1.5*(1+1.1θ+θ^2-1.25θ^2.5)
    all(isfinite,(electron_ion,electron_electron)) ||
        throw(ArgumentError("bremsstrahlung power density overflowed"))
    (;electron_ion,electron_electron)
end

function _law_particle_erf_positive(x::Float64)
    # Abramowitz-Stegun 7.1.26; max absolute error is about 1.5e-7.
    p = 0.3275911
    a1, a2, a3, a4, a5 = 0.254829592, -0.284496736, 1.421413741,
                         -1.453152027, 1.061405429
    t = 1.0 / (1.0 + p * x)
    polynomial = (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t
    1.0 - polynomial * exp(-x * x)
end

function _law_particle_maxwellian_psi(x::Float64)
    x > 0.0 && isfinite(x) || throw(ArgumentError("Maxwellian collision argument must be finite and positive"))
    if x < 0.1
        # Series for (2/sqrt(pi))*∫₀ˣ t^(1/2) exp(-t) dt avoids cancellation.
        term = x^(3 / 2) / (3 / 2)
        total = term
        k = 0
        while k < 64
            term *= -x / (k + 1) * (k + 3 / 2) / (k + 5 / 2)
            total += term
            k += 1
            abs(term) <= eps(Float64) * max(abs(total), floatmin(Float64)) && break
        end
        psi = (2 / sqrt(pi)) * total
        psi_prime = (2 / sqrt(pi)) * sqrt(x) * exp(-x)
    else
        psi_prime = (2 / sqrt(pi)) * sqrt(x) * exp(-x)
        psi = _law_particle_erf_positive(sqrt(x)) - psi_prime
    end
    isfinite(psi) && isfinite(psi_prime) && psi >= 0.0 && psi_prime >= 0.0 ||
        throw(ArgumentError("Maxwellian collision function became nonfinite"))
    psi, psi_prime
end

function _law_particle_debye_length_m(n_e_m3::Float64, T_e_K::Float64,
                                      n_i_m3::Vector{Float64}, z_i::Vector{Float64},
                                      T_i_K::Vector{Float64})
    charge_weighted_susceptibility = n_e_m3 / T_e_K +
                                     sum((n_i_m3 .* z_i .^ 2) ./ T_i_K)
    denominator = _LAW_PARTICLE_E_CHARGE_C^2 * charge_weighted_susceptibility
    lambda_d = sqrt(_LAW_PARTICLE_EPS0_F_M * _LAW_PARTICLE_KB_J_K / denominator)
    isfinite(lambda_d) && lambda_d > 0.0 ||
        throw(ArgumentError("Debye length is not finite and positive"))
    lambda_d
end

function _law_particle_coulomb_log(lambda_d_m::Float64, E_alpha_J::Float64,
                                   m_alpha_kg::Float64, q_alpha_C::Float64,
                                   T_field_K::Float64, m_field_kg::Float64,
                                   q_field_C::Float64)
    v_alpha = sqrt(2.0 * E_alpha_J / m_alpha_kg)
    # RMS relative speed for a monoenergetic test particle and Maxwellian field.
    v_relative = sqrt(v_alpha^2 + 3.0 * _LAW_PARTICLE_KB_J_K * T_field_K / m_field_kg)
    reduced_mass = m_alpha_kg * m_field_kg / (m_alpha_kg + m_field_kg)
    b_classical = abs(q_alpha_C * q_field_C) /
                  (4.0 * pi * _LAW_PARTICLE_EPS0_F_M * reduced_mass * v_relative^2)
    b_quantum = _LAW_PARTICLE_HBAR_J_S / (2.0 * reduced_mass * v_relative)
    b_min = max(b_classical, b_quantum)
    ratio = lambda_d_m / b_min
    isfinite(ratio) && ratio > 1.0 ||
        throw(ArgumentError("weak-coupling Coulomb-log closure invalid: Debye length must exceed closest-approach scale"))
    log(ratio)
end

function _law_particle_energy_loss_frequency_s(n_field_m3::Float64,
                                               T_field_K::Float64,
                                               m_field_kg::Float64,
                                               q_field_C::Float64,
                                               E_alpha_J::Float64,
                                               ln_lambda::Float64;
                                               test_mass_kg::Float64=_LAW_PARTICLE_ALPHA_MASS_KG,
                                               test_charge_C::Float64=_LAW_PARTICLE_ALPHA_Z * _LAW_PARTICLE_E_CHARGE_C)
    n_field_m3 == 0.0 && return 0.0
    v_alpha = sqrt(2.0 * E_alpha_J / test_mass_kg)
    x = m_field_kg * v_alpha^2 /
        (2.0 * _LAW_PARTICLE_KB_J_K * T_field_K)
    psi, psi_prime = _law_particle_maxwellian_psi(x)
    nu0 = n_field_m3 * ln_lambda *
          test_charge_C^2 * q_field_C^2 /
          (4.0 * pi * _LAW_PARTICLE_EPS0_F_M^2 *
           test_mass_kg^2 * v_alpha^3)
    nu_energy = 2.0 * ((test_mass_kg / m_field_kg) * psi - psi_prime) * nu0
    isfinite(nu_energy) || throw(ArgumentError("Coulomb energy-loss frequency is nonfinite"))
    nu_energy
end

"""Return a one-group D-T alpha energy source and Coulomb e/i transfer [W m⁻³].

Inputs are local SI state values: `U_fast_J_m3` is a nonnegative fast-alpha
energy inventory, `alpha_birth_rate_m3_s` is the D-T alpha birth rate,
`n_e_m3`, `T_e_K`, ion density/charge/mass, and ion temperature. Each ion is
modeled as a Maxwellian background species. The single group represents all
fast alpha energy at `representative_energy_J`; its effective group number
density is `U_fast/representative_energy_J`. `escape_rate_s` is required
explicitly (including when set to zero), because this function does not model
orbit loss or transport. The energy equation returned is

    dU_fast/dt = P_birth - P_to_e - P_to_i - P_escape.

`P_to_e/i` use the NRL Maxwellian test-particle energy-loss frequency
`nu_eps = 2[(m_alpha/m_beta) psi(x)-psi'(x)] nu0`, with the Debye-screened
classical/quantum Coulomb logarithm evaluated from the local state. This is an
energy-loss rate, not the test-particle speed slowing frequency. The closure
assumes a weak alpha beam, nonrelativistic alpha energy, a narrow monoenergetic
group, Maxwellian backgrounds, and a fast-particle energy well above thermal
energy (`E_rep >= 10 max(k_B T_e, k_B T_i)`). It does not evolve an alpha
spectrum or resolve the final near-thermal tail.
"""
function law_fast_alpha_collision_sources(
        U_fast_J_m3::Real, alpha_birth_rate_m3_s::Real,
        n_e_m3::Real, T_e_K::Real, n_i_m3::AbstractVector,
        ion_charge_state::AbstractVector, ion_mass_kg::AbstractVector,
        T_i_K,
        representative_energy_J::Real;
        escape_rate_s::Real)
    ufast = _law_particle_finite_nonnegative("fast-alpha energy inventory [J m^-3]", U_fast_J_m3)
    birth_rate = _law_particle_finite_nonnegative("alpha birth rate [m^-3 s^-1]", alpha_birth_rate_m3_s)
    ne = _law_particle_finite_positive("electron density [m^-3]", n_e_m3)
    te = _law_particle_finite_positive("electron temperature [K]", T_e_K)
    ni = _law_particle_vector("ion density [m^-3]", n_i_m3; nonnegative=true)
    zi = _law_particle_vector("ion charge state", ion_charge_state; strictly_positive=true)
    mi = _law_particle_vector("ion mass [kg]", ion_mass_kg; strictly_positive=true)
    length(ni) == length(zi) == length(mi) ||
        throw(DimensionMismatch("ion density, charge and mass vectors must match"))
    ti = T_i_K isa Real ? fill(_law_particle_finite_positive("ion temperature [K]", T_i_K), length(ni)) :
         _law_particle_vector("ion temperature [K]", T_i_K; strictly_positive=true)
    length(ti) == length(ni) || throw(DimensionMismatch("ion temperature needs one value per ion species"))
    escape_rate = _law_particle_finite_nonnegative("explicit escape rate [s^-1]", escape_rate_s)
    erep = _law_particle_finite_positive("representative alpha energy [J]", representative_energy_J)
    sum(ni) > 0.0 || throw(ArgumentError("at least one positive-density ion species is required"))

    alpha_rest_energy = _LAW_PARTICLE_ALPHA_MASS_KG * _LAW_PARTICLE_C_M_S^2
    erep < 0.1 * alpha_rest_energy ||
        throw(ArgumentError("nonrelativistic alpha slowing closure requires E_rep < 0.1*m_alpha*c^2"))
    thermal_energy_max = _LAW_PARTICLE_KB_J_K * max(te, maximum(ti))
    erep >= 10.0 * thermal_energy_max ||
        throw(ArgumentError("one-group fast-alpha closure requires E_rep >= 10*max(k_B*T_e,k_B*T_i)"))

    lambda_d = _law_particle_debye_length_m(ne, te, ni, zi, ti)
    alpha_charge = _LAW_PARTICLE_ALPHA_Z * _LAW_PARTICLE_E_CHARGE_C
    ln_lambda_e = _law_particle_coulomb_log(
        lambda_d, erep, _LAW_PARTICLE_ALPHA_MASS_KG, alpha_charge,
        te, _LAW_PARTICLE_ME_KG, -_LAW_PARTICLE_E_CHARGE_C)
    nu_energy_e = _law_particle_energy_loss_frequency_s(
        ne, te, _LAW_PARTICLE_ME_KG, -_LAW_PARTICLE_E_CHARGE_C,
        erep, ln_lambda_e)

    nu_energy_i = zeros(Float64, length(ni))
    ln_lambda_i = zeros(Float64, length(ni))
    for species in eachindex(ni)
        ni[species] == 0.0 && continue
        q_i = zi[species] * _LAW_PARTICLE_E_CHARGE_C
        ln_lambda_i[species] = _law_particle_coulomb_log(
            lambda_d, erep, _LAW_PARTICLE_ALPHA_MASS_KG, alpha_charge,
            ti[species], mi[species], q_i)
        nu_energy_i[species] = _law_particle_energy_loss_frequency_s(
            ni[species], ti[species], mi[species], q_i,
            erep, ln_lambda_i[species])
    end

    # The declared high-energy alpha domain must transfer energy to each
    # background, not extract it; outside it a different closure is needed.
    tolerance = 256eps(Float64) * max(abs(nu_energy_e), maximum(abs, nu_energy_i; init=0.0), 1.0)
    nu_energy_e >= -tolerance && all(x -> x >= -tolerance, nu_energy_i) ||
        throw(ArgumentError("representative alpha is not in the declared positive collisional energy-loss domain"))
    nu_energy_e = max(nu_energy_e, 0.0)
    nu_energy_i .= max.(nu_energy_i, 0.0)

    n_fast_group = ufast / erep
    birth_power = birth_rate * erep
    electron_power = ufast * nu_energy_e
    ion_power_by_species = ufast .* nu_energy_i
    ion_power = sum(ion_power_by_species)
    escape_power = escape_rate * ufast
    energy_rate = birth_power - electron_power - ion_power - escape_power
    closure_error = energy_rate - (birth_power - electron_power - ion_power - escape_power)
    all(isfinite, (lambda_d, ln_lambda_e, nu_energy_e, birth_power,
                   electron_power, ion_power, escape_power, energy_rate, closure_error)) &&
        all(isfinite, ln_lambda_i) && all(isfinite, ion_power_by_species) ||
        throw(ArgumentError("fast-alpha source calculation produced nonfinite values"))

    return (
        representative_energy_J=erep,
        effective_group_number_density_m3=n_fast_group,
        alpha_birth_rate_m3_s=birth_rate,
        alpha_birth_power_density_W_m3=birth_power,
        coulomb_log_e=ln_lambda_e,
        coulomb_log_i=ln_lambda_i,
        debye_length_m=lambda_d,
        energy_loss_frequency_e_s=nu_energy_e,
        energy_loss_frequency_i_s=nu_energy_i,
        energy_loss_time_e_s=(nu_energy_e > 0.0 ? inv(nu_energy_e) : Inf),
        energy_loss_time_i_s=map(x -> x > 0.0 ? inv(x) : Inf, nu_energy_i),
        power_to_electron_W_m3=electron_power,
        power_to_ion_by_species_W_m3=ion_power_by_species,
        power_to_ion_W_m3=ion_power,
        escape_rate_s=escape_rate,
        escape_power_density_W_m3=escape_power,
        fast_energy_rate_W_m3=energy_rate,
        energy_closure_error_W_m3=closure_error,
        assumptions=(
            fast_group="monoenergetic one-group inventory at representative energy; no resolved slowing spectrum or near-thermal tail",
            collision="Maxwellian test-particle Coulomb energy-transfer frequency evaluated separately against e and each ion species",
            coulomb_log="Debye screening with max(classical 90-degree impact parameter, quantum de Broglie impact parameter), using RMS relative speed",
            alpha_birth_energy="representative_energy_J is also the fixed D-T alpha birth energy for this group",
            escape="explicit escape_rate_s supplied by caller; zero is an explicit closed mathematical assumption, not a device escape prediction",
            omitted="fast-particle spatial transport, orbit loss, pitch-angle distribution and thermalized-alpha species bookkeeping",
        ),
    )
end
