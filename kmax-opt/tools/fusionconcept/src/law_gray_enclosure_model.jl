# Stefan–Boltzmann exchange for a diffuse gray surface viewed entirely by an
# isothermal enclosure, with the enclosure supplying blackbody irradiation.
let
    order = ["body_temperature", "surroundings_temperature", "surface_area", "emissivity"]
    types = Dict(name => TypeSpec(unit, :scalar) for (name, unit) in zip(order, ("K", "K", "m^2", "1")))
    contract = ClosureContract("stefan_boltzmann_uniform_enclosure",
        "gray_surface_radiation_to_uniform_enclosure", "stefan_boltzmann_uniform_enclosure",
        types, order, Dict{String,Float64}(), TypeSpec("W", :scalar), NaN, NaN, NaN, true, -100,
        "net radiative heat gain of a diffuse gray surface", "unknown for nonideal enclosure or coating",
        "Stefan–Boltzmann law, net exchange with blackbody irradiation",
        ["uniform-temperature enclosure fills the view", "diffuse gray surface with matching absorptivity",
         "nonparticipating medium"], Dict{String,Any}[])
    register_semantic_model!(contract, values -> begin
        body, surroundings, area, emissivity = values
        power = emissivity * area * SI_STEFAN_BOLTZMANN_W_M2_K4 *
            (surroundings - body) * (surroundings + body) * (surroundings^2 + body^2)
        power, Dict{String,Any}()
    end; applicability_check=v -> v["body_temperature"] > 0 &&
        v["surroundings_temperature"] > 0 && v["surface_area"] > 0 && 0 <= v["emissivity"] <= 1,
        applicability_description="positive temperatures and area, and emissivity in [0,1]")
end
