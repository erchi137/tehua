"""
    DecayChain(nuclides; half_lives_s, daughter_fractions, recoverable_energy_J)

Describe radioactive cooling of a specified residual-nucleus inventory. Entry
`daughter_fractions[i,j]` is the probability that the decay of parent `j`
leaves residual nucleus `i`. Each unstable parent has one residual daughter
per decay on average. Include stable endpoints with infinite half-lives.
Nuclides may appear in any order.

The energy input is recoverable energy per disintegration, averaged over the
parent's branches. See the [ORNL decay data definition](https://scale-manual.ornl.gov/6.3.3/origen-data-resources/appendix/resource-formats.html).
"""
struct DecayChain
    nuclides::Vector{String}
    decay_rates_s_inv::Vector{Float64}
    daughter_fractions::Matrix{Float64}
    recoverable_energy_J::Vector{Float64}
    decay_order::Vector{Int}

    function DecayChain(nuclides; half_lives_s, daughter_fractions, recoverable_energy_J)
        names = String.(collect(nuclides))
        n = length(names)
        n > 0 && all(!isempty, names) && allunique(names) ||
            throw(ArgumentError("provide distinct, nonempty nuclide names"))
        length(half_lives_s) == length(recoverable_energy_J) == n &&
            size(daughter_fractions) == (n, n) ||
            throw(DimensionMismatch("supply one half-life, energy and daughter column per nuclide"))
        half_lives = Vector{Float64}(half_lives_s)
        all(>(0), half_lives) || throw(ArgumentError("half-lives must be positive"))
        rates = log(2.0) ./ half_lives
        all(isfinite, rates) || throw(ArgumentError("decay rates exceed the numeric range"))
        energies = Vector{Float64}(recoverable_energy_J)
        all(x -> isfinite(x) && x >= 0, energies) ||
            throw(ArgumentError("recoverable energies must be finite and nonnegative"))
        fractions = Matrix{Float64}(daughter_fractions)
        all(x -> 0 <= x <= 1, fractions) ||
            throw(ArgumentError("invalid daughter probability"))
        for j in 1:n
            total = sum(view(fractions, :, j))
            if isinf(half_lives[j])
                iszero(total) || throw(ArgumentError("stable nuclide $(names[j]) has a decay branch"))
            elseif !isapprox(total, 1.0; rtol=0, atol=8eps(Float64))
                throw(ArgumentError("incomplete decay branches for $(names[j])"))
            end
        end
        # Exact parent survival below uses the absence of return paths.
        incoming = vec(count(>(0), fractions; dims=2))
        order = findall(iszero, incoming)
        for parent in order, daughter in 1:n
            iszero(fractions[daughter, parent]) && continue
            incoming[daughter] -= 1
            iszero(incoming[daughter]) && push!(order, daughter)
        end
        length(order) == n || throw(ArgumentError("decay branches contain a cycle"))
        new(names, rates, fractions, energies, order)
    end
end

"""Build a decay chain from the requested nuclides and every residual daughter.

Small tabulation rounding in branch sums is explicitly returned in
`branch_normalizations`. Missing half-lives remain an error; no stable-endpoint
assumption is made for a radioactive nuclide with unknown decay rate.
"""
function evaluated_decay_chain(library::AbstractDict, requested)
    ids = collect(Tuple{Int,Int}, requested)
    isempty(ids) && throw(ArgumentError("supply at least one initial nuclide"))
    allunique(ids) || throw(ArgumentError("duplicate requested nuclide"))
    seen = Set(ids)
    for id in ids
        haskey(library, id) || throw(ArgumentError("missing evaluated decay nuclide $id"))
        row = library[id]
        row.half_life_known || throw(ArgumentError("missing evaluated half-life for $(row.name)"))
        for d in row.daughters
            daughter = (d.za, d.state)
            if daughter ∉ seen
                push!(seen, daughter)
                push!(ids, daughter)
            end
        end
    end
    sort!(ids)
    indices = Dict(id => i for (i, id) in pairs(ids))
    n = length(ids)
    fractions = zeros(n, n)
    records = [library[id] for id in ids]
    for (parent, row) in pairs(records), daughter in row.daughters
        fractions[indices[(daughter.za, daughter.state)], parent] +=
            daughter.fraction * row.branch_probability_normalization
    end
    eV_J = FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    chain = DecayChain([row.name for row in records];
        half_lives_s=[row.half_life_s for row in records], daughter_fractions=fractions,
        recoverable_energy_J=[row.recoverable_energy_eV * eV_J for row in records])
    (; chain, identifiers=ids,
       branch_normalizations=Dict(row.name=>row.branch_probability_normalization for row in records),
       evaluated_branch_sums=Dict(row.name=>row.evaluated_branch_sum for row in records))
end

"""One non-fission neutron reaction and its evaluated residual-nucleus branches.

Cross sections are microscopic m², averaged on the same incident groups as
the supplied flux. This descriptor does not infer isomeric branching from a
capture cross section. The caller must provide that branching explicitly.
"""
struct IrradiationChannel
    name::String
    parent::String
    daughters::Dict{String,Float64}
    cross_section_m2::Vector{Float64}

    function IrradiationChannel(name::AbstractString, parent::AbstractString,
                                daughters::AbstractDict, cross_section_m2)
        !isempty(name) && !isempty(parent) && !isempty(daughters) ||
            throw(ArgumentError("irradiation channel needs a name, parent and residual daughters"))
        products = Dict(String(k)=>Float64(v) for (k, v) in daughters)
        all(p -> !isempty(first(p)) && isfinite(last(p)) && last(p) > 0, products) &&
            isapprox(sum(values(products)), 1; rtol=0, atol=8eps(Float64)) ||
            throw(ArgumentError("residual-nucleus probabilities must be positive and sum to one"))
        haskey(products, parent) && throw(ArgumentError("unchanged target is not an activation channel"))
        xs = Float64.(collect(cross_section_m2))
        !isempty(xs) && all(x -> isfinite(x) && x >= 0, xs) ||
            throw(ArgumentError("irradiation cross sections must be finite and nonnegative"))
        new(String(name), String(parent), products, xs)
    end
end

struct ActivationSystem
    decay::DecayChain
    channels::Vector{IrradiationChannel}
    parent_indices::Vector{Int}
    daughter_indices::Vector{Vector{Pair{Int,Float64}}}
    groups::Int

    function ActivationSystem(chain::DecayChain, channels::AbstractVector{IrradiationChannel})
        index = Dict(name=>i for (i, name) in pairs(chain.nuclides))
        names = [row.name for row in channels]
        allunique(names) || throw(ArgumentError("duplicate activation channel name"))
        groups = isempty(channels) ? 0 : length(first(channels).cross_section_m2)
        parents = Int[]
        daughters = Vector{Pair{Int,Float64}}[]
        for channel in channels
            length(channel.cross_section_m2) == groups ||
                throw(DimensionMismatch("activation channels have different neutron groups"))
            haskey(index, channel.parent) && all(k -> haskey(index, k), keys(channel.daughters)) ||
                throw(ArgumentError("activation residual inventories must all be included"))
            push!(parents, index[channel.parent])
            push!(daughters, [index[k]=>channel.daughters[k] for k in sort!(collect(keys(channel.daughters)))])
        end
        new(chain, collect(channels), parents, daughters, groups)
    end
end

# BigFloat precision is process-global. Serialize only this small matrix solve;
# independent MC histories and other reactor modules remain parallel.
const ACTIVATION_PRECISION_LOCK = ReentrantLock()

"""Positive exponential and integrated residence operator of a closed network.

Uniformization gives positive Poisson sums. Extra precision absorbs the loss
from squaring over very stiff irradiation intervals; columns are not rescaled
and no negative inventory is clipped. Integrals double as G(2t)=G(t)+G(t)F(t).
"""
function activation_propagators(transition_rates::Matrix{Float64}, seconds::Float64)
    n = size(transition_rates, 1)
    size(transition_rates, 2) == n || throw(DimensionMismatch("activation transition matrix"))
    all(x -> isfinite(x) && x >= 0, transition_rates) && all(iszero, diag(transition_rates)) ||
        throw(ArgumentError("supply nonnegative off-diagonal transition rates"))
    isfinite(seconds) && seconds >= 0 || throw(ArgumentError("irradiation duration must be finite and nonnegative"))
    fastest = maximum(sum(transition_rates; dims=1); init=0.0)
    isfinite(fastest) || throw(OverflowError("total transition rate"))
    identity = Matrix{Float64}(I, n, n)
    (seconds == 0 || fastest == 0) && return (; evolution=identity, residence_s=seconds .* identity)
    levels_bound = max(0, last(frexp(fastest)) + last(frexp(seconds)) + 1)
    precision_bits = max(128, 80 + levels_bound + ceil(Int, log2(max(1, n))))
    lock(ACTIVATION_PRECISION_LOCK) do
        setprecision(BigFloat, precision_bits) do
            rates = BigFloat.(transition_rates)
            outgoing = vec(sum(rates; dims=1))
            frequency = maximum(outgoing)
            interval = BigFloat(seconds)
            mean = frequency * interval
            levels = 0
            while mean > BigFloat(0.5)
                mean /= 2
                interval /= 2
                levels += 1
            end
            jump = rates ./ frequency
            for j in 1:n
                jump[j, j] = 1 - outgoing[j]/frequency
            end
            power = Matrix{BigFloat}(I, n, n)
            evolution = zeros(BigFloat, n, n)
            residence = zeros(BigFloat, n, n)
            poisson = exp(-mean)
            target = eps(BigFloat)/16
            k = 0
            while true
                # Integral of the kth Poisson weight, using a positive series.
                integral_series = term = BigFloat(1)
                denominator = k + 2
                while true
                    term *= mean/denominator
                    integral_series += term
                    term <= target*integral_series && break
                    denominator += 1
                end
                evolution .+= poisson .* power
                residence .+= (interval*poisson*integral_series/(k+1)) .* power
                tail = poisson*mean/(k+1)/(1-mean/(k+2))
                k >= n-1 && tail <= target && break
                k += 1
                power = jump * power
                poisson *= mean/k
            end
            for _ in 1:levels
                residence = residence + residence*evolution
                evolution = evolution*evolution
            end
            F, G = Float64.(evolution), Float64.(residence)
            all(isfinite, F) && all(isfinite, G) || throw(OverflowError("activation propagator"))
            all(>=(0), F) && all(>=(0), G) || error("positive uniformization produced a negative coefficient")
            (; evolution=F, residence_s=G)
        end
    end
end

"""
    irradiate_inventory(system, initial_atoms_m3, seconds; neutron_group_flux_m2_s)

Evolve depletion, radioactive decay and neutron activation at a fixed supplied
group flux. Flux values are group-integrated n/(m² s), not spectral densities.
Outputs include reaction counts, integrated decay heat *emission*, and the
residual-nucleus conservation error. Charged decay-product and neutrino energy
transport are not folded into a local heat deposition assumption.
"""
function irradiate_inventory(system::ActivationSystem, initial_atoms_m3, seconds::Real;
                             neutron_group_flux_m2_s=zeros(system.groups))
    initial = Float64.(collect(initial_atoms_m3))
    n = length(system.decay.nuclides)
    length(initial) == n || throw(DimensionMismatch("initial activation inventory"))
    all(x -> isfinite(x) && x >= 0, initial) || throw(ArgumentError("invalid activation inventory"))
    total = sum(initial)
    isfinite(total) || throw(OverflowError("initial activation total"))
    flux = Float64.(collect(neutron_group_flux_m2_s))
    length(flux) == system.groups || throw(DimensionMismatch("neutron group flux"))
    all(x -> isfinite(x) && x >= 0, flux) || throw(ArgumentError("invalid neutron group flux"))
    chain = system.decay
    rates = chain.daughter_fractions .* transpose(chain.decay_rates_s_inv)
    channel_rates = [dot(channel.cross_section_m2, flux) for channel in system.channels]
    all(isfinite, channel_rates) || throw(OverflowError("neutron-induced reaction rate"))
    for (k, rate) in pairs(channel_rates), (daughter, probability) in system.daughter_indices[k]
        rates[daughter, system.parent_indices[k]] += probability*rate
    end
    propagation = activation_propagators(rates, Float64(seconds))
    atoms = propagation.evolution * initial
    residence = propagation.residence_s * initial
    decays = chain.decay_rates_s_inv .* residence
    reactions = channel_rates .* residence[system.parent_indices]
    all(isfinite, atoms) && all(isfinite, decays) && all(isfinite, reactions) ||
        throw(OverflowError("activation inventory or event count"))
    emissions = dot(chain.recoverable_energy_J, decays)
    isfinite(emissions) || throw(OverflowError("integrated decay heat emission"))
    residual = abs(sum(atoms) - total)
    balance = total > 0 ? residual/total : residual
    (; irradiation_s=Float64(seconds), atoms_m3=atoms, integrated_residence_s_m3=residence,
       decays_per_m3=decays, neutron_reactions_per_m3=reactions,
       recoverable_decay_energy_J_m3=emissions, relative_atom_balance=balance)
end

function decay_propagator(jump, rates, fastest, seconds)
    n = length(rates)
    # Scale the Poisson mean below one without overflowing fastest * seconds.
    levels = max(0, last(frexp(fastest)) + last(frexp(seconds)))
    mean = fastest * ldexp(seconds, -levels)
    term = exp(-mean) * Matrix{Float64}(I, n, n)
    evolution = copy(term)
    k = 0
    while true
        k += 1
        term = (mean / k) .* (jump * term)
        evolution .+= term
        # Allow every daughter to be reached before testing relative convergence.
        k >= n - 1 && all(i -> term[i] <= eps(Float64) * evolution[i], eachindex(term)) && break
    end
    for level in levels:-1:0
        level < levels && (evolution = evolution * evolution)
        interval = ldexp(seconds, -level)
        for j in eachindex(rates)
            evolution[j, j] = exp(-rates[j] * interval)
        end
    end
    evolution
end

"""
    shutdown_decay(chain, initial_atoms_m3, cooling_times_s)

Evolve the supplied inventory from shutdown to each requested time in seconds.
Columns follow the requested times, including repeated or unordered samples.
The result gives residual atoms per m³, activity in Bq/m³, recoverable heat
source in W/m³ and the relative residual of the initial total atom density.
Escaping decay radiation requires a separate deposition calculation.
"""
function shutdown_decay(chain::DecayChain, initial_atoms_m3, cooling_times_s)
    initial = Vector{Float64}(initial_atoms_m3)
    times = Vector{Float64}(cooling_times_s)
    rates = chain.decay_rates_s_inv
    length(initial) == length(rates) || throw(DimensionMismatch("initial inventory length"))
    all(x -> isfinite(x) && x >= 0, initial) ||
        throw(ArgumentError("initial densities must be finite and nonnegative"))
    all(t -> isfinite(t) && t >= 0, times) ||
        throw(ArgumentError("cooling times must be finite and nonnegative"))
    total = sum(initial)
    isfinite(total) || throw(OverflowError("total initial inventory"))
    fastest = maximum(rates)
    atoms = repeat(initial, 1, length(times))
    if fastest > 0 && total > 0
        relative_rates = rates ./ fastest
        jump = chain.daughter_fractions .* transpose(relative_rates)
        for j in eachindex(rates)
            jump[j, j] = 1 - relative_rates[j]
        end
        for (j, t) in pairs(times)
            iszero(t) && continue
            atoms[:, j] = decay_propagator(jump, rates, fastest, t) * initial
        end
    end
    activity = rates .* atoms
    heat = vec(transpose(chain.recoverable_energy_J) * activity)
    all(isfinite, activity) && all(isfinite, heat) || throw(OverflowError("activity or heat source"))
    atom_residual = vec(abs.(sum(atoms; dims=1) .- total))
    total > 0 && (atom_residual ./= total)
    (; cooling_times_s=times, atoms_m3=atoms, activity_Bq_m3=activity,
       recoverable_heat_W_m3=heat, relative_atom_balance=atom_residual)
end

"""
    bounded_shutdown_decay(library, initial_atoms_m3, cooling_times_s; half_life_limits)

Cool an evaluated inventory, with an explicit uncertainty bound where only an
experimental half-life lower limit is known. Initial keys are `(ZA, state)`.
All original daughter branches remain in the reachable inventory. The reference
trajectory suppresses only the unknown-rate transitions; it is not a claim that
those parents are stable. The ordinary evaluated-chain API still rejects them.

Coupling this reference process to any allowed process, the chance of at least
one omitted decay by time t is at most delta=1-exp(-lambda_max*t). Thus the
inventory L1 difference is at most 2*N*delta. For a known nonnegative emission
weight h, its expectation changes by at most N*delta*(max(h)-min(h)); the omitted
instantaneous emission is bounded separately by N*max(lambda_unknown*h_energy).
This bound includes daughter ingrowth without assuming monotonicity in rates.

Bounds cover ONLY the unknown-rate parameters, conditional on the supplied
evaluated branch/energy data. They are not numerical-roundoff bounds and do not
include the other nuclear-data uncertainties. Confidence is retained per limit;
the joint lower confidence uses the union bound, without independence assumptions.
The result is a radiation heat source, not local heat deposition.
"""
function bounded_shutdown_decay(library::AbstractDict, initial_atoms_m3::AbstractDict,
                                cooling_times_s;
                                half_life_limits=load_decay_half_life_limits())
    ids = sort!(collect(Tuple{Int,Int}, keys(initial_atoms_m3)))
    isempty(ids) && throw(ArgumentError("supply an initial nuclide inventory"))
    seen = Set(ids)
    for id in ids
        haskey(library, id) || throw(ArgumentError("missing evaluated decay nuclide $id"))
        for daughter in library[id].daughters
            next_id = (daughter.za, daughter.state)
            if next_id ∉ seen
                push!(seen, next_id)
                push!(ids, next_id)
            end
        end
    end
    reference_library = Dict{Tuple{Int,Int},NamedTuple}(id=>library[id] for id in ids)
    missing = sort!([id for id in ids if !library[id].half_life_known])
    limits = map(missing) do id
        row = library[id]
        haskey(half_life_limits, id) ||
            throw(ArgumentError("no experimental half-life limit for $(row.name)"))
        limit = half_life_limits[id]
        lower, confidence = limit.half_life_lower_s, limit.confidence_level
        isfinite(lower) && lower > 0 && 0 < confidence < 1 &&
            (startswith(limit.source, "https://") || startswith(limit.source, "doi:")) ||
            throw(ArgumentError("invalid sourced half-life limit for $(row.name)"))
        all(d -> d.mode in limit.covered_modes, row.daughters) ||
            throw(ArgumentError("half-life limit does not cover all decay modes of $(row.name)"))
        rate = log(2.0)/lower
        isfinite(rate) && rate > 0 || throw(ArgumentError("half-life bound outside numeric range"))
        reference_library[id] = merge(row, (; stable=true, half_life_s=Inf,
            half_life_known=true, daughters=empty(row.daughters),
            evaluated_branch_sum=0.0, branch_probability_normalization=1.0))
        (; identifier=id, name=row.name, decay_rate_upper_s_inv=rate,
           half_life_lower_s=lower, confidence_level=confidence, source=limit.source,
           recoverable_energy_J=row.recoverable_energy_eV*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C)
    end
    chain_data = evaluated_decay_chain(reference_library, ids)
    chain = chain_data.chain
    initial = [Float64(get(initial_atoms_m3, id, 0.0)) for id in chain_data.identifiers]
    reference = shutdown_decay(chain, initial, cooling_times_s)
    total = sum(initial)
    max_rate = maximum(row -> row.decay_rate_upper_s_inv, limits; init=0.0)
    delta = -expm1.(-max_rate .* reference.cooling_times_s)
    affected = total .* delta
    known_heat_weights = chain.decay_rates_s_inv .* chain.recoverable_energy_J
    known_activity_weights = chain.decay_rates_s_inv
    heat_error = affected .* (maximum(known_heat_weights)-minimum(known_heat_weights))
    activity_error = affected .* (maximum(known_activity_weights)-minimum(known_activity_weights))
    unknown_heat = total * maximum(row -> row.decay_rate_upper_s_inv*row.recoverable_energy_J,
                                  limits; init=0.0)
    unknown_activity = total*max_rate
    activity_reference = vec(sum(reference.activity_Bq_m3; dims=1))
    lower_heat = max.(0.0, reference.recoverable_heat_W_m3 .- heat_error)
    upper_heat = reference.recoverable_heat_W_m3 .+ heat_error .+ unknown_heat
    lower_activity = max.(0.0, activity_reference .- activity_error)
    upper_activity = activity_reference .+ activity_error .+ unknown_activity
    all(isfinite, upper_heat) && all(isfinite, upper_activity) && all(isfinite, 2 .* affected) ||
        throw(OverflowError("bounded decay inventory or emission"))
    (; reference, identifiers=chain_data.identifiers, unknown_rate_limits=limits,
       joint_confidence_lower=max(0.0, 1-sum(row->1-row.confidence_level, limits; init=0.0)),
       inventory_l1_error_bound_m3=2 .* affected,
       known_heat_change_bound_W_m3=heat_error, omitted_heat_upper_W_m3=unknown_heat,
       heat_source_lower_W_m3=lower_heat, heat_source_upper_W_m3=upper_heat,
       activity_lower_Bq_m3=lower_activity, activity_upper_Bq_m3=upper_activity,
       scope="unknown_rate_uncertainty_only_no_roundoff_or_other_nuclear_data_uncertainties")
end

"""
    clearance_history(chain, initial_atoms_m3, cooling_times_s; density_kg_m3, levels_Bq_kg)

Calculate the mixture index for a homogeneous material. Supply an applicable
activity-concentration level in Bq/kg keyed by name for each radioactive
nuclide. The index sums the activity concentration divided by its level.

`below_by_s` is the earliest sampled time at which a bound on the index,
including all future daughter ingrowth in this chain, falls strictly below
one. `nothing` means that the sampling window supplies no such upper time
bound. Waste acceptance criteria and the choice of material-specific levels
belong to the caller. See [IAEA GSR Part 3, Schedule I, para. I.14](https://nucleus.iaea.org/sites/nss-oui/Published%20Collections/m_3761d926-c16f-4477-a63b-741a9db1c16c/m_3761d926-c16f-4477-a63b-741a9db1c16c__31_0.Html).
"""
function clearance_history(chain::DecayChain, initial_atoms_m3, cooling_times_s;
                           density_kg_m3, levels_Bq_kg)
    density = Float64(density_kg_m3)
    isfinite(density) && density > 0 || throw(ArgumentError("bulk density must be finite and positive"))
    weights = zeros(length(chain.nuclides))
    for (j, name) in pairs(chain.nuclides)
        rate = chain.decay_rates_s_inv[j]
        iszero(rate) && continue
        raw_level = get(levels_Bq_kg, name, nothing)
        raw_level isa Real || throw(ArgumentError("missing activity-concentration level for $name"))
        level = Float64(raw_level)
        isfinite(level) && level > 0 ||
            throw(ArgumentError("supply a positive finite activity-concentration level for $name"))
        weights[j] = rate / level / density
        isfinite(weights[j]) && weights[j] > 0 || throw(OverflowError("index weight for $name"))
    end
    future = copy(weights)
    for parent in Iterators.reverse(chain.decay_order)
        daughters = view(chain.daughter_fractions, :, parent)
        # Replacing any parent by its daughters cannot increase this weighted
        # inventory. It therefore bounds the mixture index at every later time.
        future[parent] = max(weights[parent], dot(daughters, future))
    end
    cooling = shutdown_decay(chain, initial_atoms_m3, cooling_times_s)
    mixture_index = vec(transpose(weights) * cooling.atoms_m3)
    future_upper_bound = vec(transpose(future) * cooling.atoms_m3)
    all(isfinite, mixture_index) && all(isfinite, future_upper_bound) ||
        throw(OverflowError("activity-concentration index"))
    times = cooling.cooling_times_s
    below = times[future_upper_bound .< 1]
    exceeded = times[mixture_index .>= 1]
    (; cooling_times_s=times, mixture_index, future_upper_bound,
       below_by_s=isempty(below) ? nothing : minimum(below),
       last_at_or_above_s=isempty(exceeded) ? nothing : maximum(exceeded))
end
