const THERMAL_FUSION_CATEGORY_PREFIX="thermal_fusion_"
const THERMAL_FUSION_INPUTS=("left_density","right_density","ion_temperature")

function thermal_fusion_channel(category::AbstractString)
    startswith(category,THERMAL_FUSION_CATEGORY_PREFIX) || return nothing
    channel=Symbol(category[length(THERMAL_FUSION_CATEGORY_PREFIX)+1:end])
    hasproperty(THERMAL_FUSION_CHANNELS,channel) ? channel : nothing
end

function register_thermal_fusion_contract!(channel::Symbol,input_types)
    model=getproperty(THERMAL_FUSION_CHANNELS,channel)
    order=collect(THERMAL_FUSION_INPUTS)
    Set(keys(input_types))==Set(order) || return nothing
    shape=input_types["ion_temperature"].shape
    shape.location==:cells && isempty(shape.component_extents) && length(shape.spatial_extents)==1 || return nothing
    units=("1/m^3","1/m^3","K")
    all(input_types[n].shape==shape && unit_compatible(input_types[n].unit,parse_si_unit(u))
        for (n,u) in zip(order,units)) || return nothing
    category=THERMAL_FUSION_CATEGORY_PREFIX*String(channel)
    key=semantic_reaction_contract_id(category,shape)
    haskey(semantic_model_registry(),key) && return key
    types=Dict(n=>TypeSpec(u,:cells,TypedPhysicalType(parse_si_unit(u),shape)) for (n,u) in zip(order,units))
    rate_unit="1/(m^3 s)"
    output=TypeSpec(rate_unit,:cells,TypedPhysicalType(parse_si_unit(rate_unit),shape))
    lo,hi=model.range_keV
    to_kelvin=parse_si_unit("keV").scale/SI_BOLTZMANN_J_K
    conditions=[Dict{String,Any}("input"=>n,"unit"=>u,"comparison"=>">=","value"=>v)
        for (n,u,v) in zip(order,units,(0.0,0.0,lo*to_kelvin))]
    push!(conditions,Dict("input"=>"ion_temperature","unit"=>"K","comparison"=>"<=","value"=>hi*to_kelvin))
    contract=ClosureContract(key,category,key,types,order,Dict{String,Float64}(),output,
        NaN,NaN,NaN,true,-100,"thermal Maxwellian fusion reactivity",
        "Fit validity domain; product spectra and non-Maxwellian corrections are unresolved",model.source,
        ["local Maxwellian ions at a common temperature","state-driven reaction"],conditions)
    pair_factor=first(model.reactants)==last(model.reactants) ? 0.5 : 1.0
    function rate(values)
        n1,n2,T=values
        reactivity=thermal_fusion_reactivity_m3_s.(channel,T)
        event_rate=pair_factor.*n1.*n2.*reactivity
        all(isfinite,event_rate) || throw(DomainError(event_rate,"nonfinite thermal fusion event rate"))
        event_rate,Dict("reactivity_m3_s"=>reactivity,"reaction_temperature_K"=>T)
    end
    register_semantic_model!(contract,rate;event_channel=thermal_fusion_event_channel(model))
    key
end
