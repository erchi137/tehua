"""Fixed-cell, two-moment fast-alpha collisional deposition through the common registry."""
module IterSpectralTrial
using FusionConceptStage01, TOML
const F = FusionConceptStage01
const BIRTH_J = F.DT_ALPHA_ENERGY_J
const BOLTZMANN = F.Types.SI_BOLTZMANN_J_K
const ION_MASSES_KG = [2.014101778, 3.016049282, 4.002603254, 20.1797] .* F.Types.SI_ATOMIC_MASS_KG
const ION_CHARGES = [1., 1., 2., 10.]
const CATEGORIES = Dict("local_alpha_spectrum_to_electron_power" => 1, "local_alpha_spectrum_to_ion_power" => 2)
const ORDER = ["inventory", "population", "electron_density", "electron_temperature_energy",
               "ion_temperature_energy", "deuterium", "tritium", "helium", "neon"]

function spectral_geometry(floor)
    # Dimensionless log-midpoint bins. This implementation is checked against
    # a separate Gauss–Legendre integration, using the same collision physics.
    bins = 64
    edges = exp.(range(log(floor), 0.; length=bins+1))
    nodes = (edges[1:end-1] .+ edges[2:end]) ./ 2
    masses = diff(edges) .* sqrt.(nodes)
    powers = nodes .^ 1.5
    nodes, masses, powers, (floor * 1e-6)^1.5, 1e9
end

function spectrum_mean(nodes, masses, powers, critical)
    normalization = 0.
    moment = 0.
    for i in eachindex(nodes)
        weight = masses[i] / (powers[i] + critical)
        normalization += weight
        moment += nodes[i] * weight
    end
    moment / normalization
end

function spectrum(energy, floor)
    nodes, masses, powers, low, high = spectral_geometry(floor)
    mean_at(critical) = spectrum_mean(nodes,masses,powers,critical)
    mean_at(low) < energy < mean_at(high) ||
        throw(ArgumentError("fast-alpha mean energy is outside the truncated slowing spectrum"))
    for _ in 1:52
        middle = sqrt(low * high)
        if mean_at(middle) < energy
            low = middle
        else
            high = middle
        end
    end
    weights = masses ./ (powers .+ sqrt(low * high))
    nodes, weights ./ sum(weights)
end

function physical_state(alpha, count, ne, te, ti, nd, nt, nhe, nne)
    all(isfinite, (alpha, count, ne, te, ti, nd, nt, nhe, nne)) &&
        ne > 0 && min(nd, nt, nhe, nne, alpha, count) >= 0 && nd + nt + nhe + nne > 0 &&
        te > 0 && ti > 0 && iszero(alpha) == iszero(count) && 10 * max(te,ti) < BIRTH_J
end

function in_domain(alpha, count, ne, te, ti, nd, nt, nhe, nne)
    physical_state(alpha,count,ne,te,ti,nd,nt,nhe,nne) || return false
    count == 0 && return true
    moment = alpha / (count * BIRTH_J)
    nodes, masses, powers, low, high = spectral_geometry(10 * max(te,ti) / BIRTH_J)
    spectrum_mean(nodes,masses,powers,low) < moment < spectrum_mean(nodes,masses,powers,high)
end

function powers(alpha, count, ne, te, ti, nd, nt, nhe, nne)
    physical_state(alpha,count,ne,te,ti,nd,nt,nhe,nne) ||
        throw(ArgumentError("nonphysical plasma state for the alpha slowing spectrum"))
    lower = 10 * max(te, ti) / BIRTH_J
    count == 0 && return (0., 0.)
    nodes, weights = spectrum(alpha / (count * BIRTH_J), lower)
    electron = 0.
    ion = 0.
    densities = [nd, nt, nhe, nne]
    for (x, fraction) in zip(nodes, weights)
        energy = x * BIRTH_J
        rate = F.Physics.law_fast_alpha_collision_sources(count * fraction * energy, 0., ne, te / BOLTZMANN,
            densities, ION_CHARGES, ION_MASSES_KG, ti / BOLTZMANN, energy; escape_rate_s=0.)
        electron += rate.power_to_electron_W_m3
        ion += rate.power_to_ion_W_m3
    end
    electron, ion
end

function register!(raw; publication_key="alpha_spectral_trial")
    model = F.IR.parse_semantic_model(raw)
    bindings = Dict(p.required_closure_category => p.inputs for p in values(model.conserved_processes)
        if haskey(CATEGORIES, p.required_closure_category))
    if isempty(bindings)
        for mechanism in get(raw["semantic"],"mechanism_subgraphs",[])
            for alternative in get(mechanism,"closure_alternative",[])
                category=alternative["category"]
                haskey(CATEGORIES,category) || continue
                bindings[category]=Dict(String(k)=>String(v) for (k,v) in alternative["inputs"])
            end
        end
    end
    isempty(bindings) && return false
    Set(keys(bindings)) == Set(keys(CATEGORIES)) || error("candidate needs both distinct spectral deposition channels")
    for (category, inputs) in bindings
        Set(keys(inputs)) == Set(ORDER) || error("candidate spectral input set differs")
        anchor_ref = inputs["inventory"]
        startswith(anchor_ref, "store:") || error("fast energy must be a differential inventory")
        anchor = model.stores[anchor_ref[7:end]]
        shape = anchor.type.physical.shape
        shape.location == :cells && isempty(shape.component_extents) ||
            error("spectral trial requires a local scalar field over cells")
        units = ["J/m^3", "1/m^3", "1/m^3", "J", "J", "1/m^3", "1/m^3", "1/m^3", "1/m^3"]
        typed(unit) = F.TypeSpec(unit, :cells, F.Types.TypedPhysicalType(F.Types.parse_si_unit(unit), shape))
        types = Dict(name => typed(unit) for (name, unit) in zip(ORDER, units))
        contract_id = F.IR.semantic_reaction_contract_id(publication_key * "_" * category, shape)
        contract = F.ClosureContract(contract_id, category, contract_id, types, ORDER, Dict{String,Float64}(),
            typed("W/m^3"), NaN, NaN, NaN, true, 0, "64-bin two-moment local spectral alpha stopping",
            "conditional physics; orbit loss and ash uncertain", "Moseev–Salewski and the local collisional kernel",
            ["isotropic spectrum in fixed cells", "D/T/thermal He/Ne background ions share temperature",
             "no escape or change in isotope inventory in this energy exchange"], Dict{String,Any}[])
        channel = CATEGORIES[category]
        function evaluate(values)
            outputs = [powers((field[i] for field in values)...)[channel] for i in eachindex(first(values))]
            outputs, Dict{String,Any}("quadrature_bins"=>64, "energy_exchange_channel"=>channel)
        end
        F.register_semantic_model!(contract, evaluate; applicability_check=state -> begin
            fields = [state[name] for name in ORDER]
            all(i -> in_domain((field[i] for field in fields)...), eachindex(first(fields)))
        end, applicability_description="positive thermal state and energy moment within the truncated birth spectrum")
    end
    true
end
end

