"""Composition of the singly charged deuterium–tritium closure."""
struct FuelSpec
    deuterium_fraction::Float64
    effective_mass_kg::Float64
    function FuelSpec(deuterium_fraction::Real=0.5)
        0<deuterium_fraction<1 || throw(DomainError(deuterium_fraction,"D–T fuel needs both reactants"))
        new(deuterium_fraction,(3-deuterium_fraction)*FusionConceptStage01.Types.SI_ATOMIC_MASS_KG)
    end
end

const DT_FUEL = FuelSpec()

function fuel_applicability(declaration=nothing)
    declaration isa FuelSpec && return (;applicable=true,reason="",fuel=declaration)
    declaration===nothing && return (;applicable=true,reason="",fuel=DT_FUEL)
    unsupported=(;applicable=false,reason="unsupported_l5_fuel_channel",fuel=nothing)
    declaration isa AbstractDict || return unsupported
    channels=get(declaration,"channels",["dt"])
    channels isa AbstractVector && length(channels)==1 && lowercase(string(only(channels)))=="dt" || return unsupported
    fractions=get(declaration,"number_fractions",nothing)
    if fractions!==nothing
        fractions isa AbstractDict && Set(keys(fractions))==Set(("2_1","3_1")) || return unsupported
        d,t=fractions["2_1"],fractions["3_1"]
        all(x->x isa Real && 0<x<1,(d,t)) && isapprox(d+t,1;rtol=0,atol=1e-12) || return unsupported
    else
        d=get(declaration,"deuterium_fraction",0.5)
        d isa Real && 0<d<1 || return unsupported
    end
    (;applicable=true,reason="",fuel=FuelSpec(d))
end
