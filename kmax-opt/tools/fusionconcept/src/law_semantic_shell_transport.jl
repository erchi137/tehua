"""Instantiate the shell transport contracts for the candidate's typed cell mesh."""
function _semantic_register_shell_transport_for_inputs!(category,inputs)
    category=="shell_radial_heat_diffusivity" || return nothing
    sheared=haskey(inputs,"shear")
    ports=sheared ?
        (("te","K"),("ti","K"),("ne","1/m^3"),("ni","1/m^3"),("ion_mass","kg"),("ion_charge","1"),
         ("field","T"),("unsheared","m^2/s"),("shear","1/s"),("rate_per_speed","1/m")) :
        (("te","K"),("ti","K"),("scale","m^2/s"),("temperature_scale","K"))
    order=collect(first.(ports))
    Set(order)==Set(keys(inputs)) && all(x->x isa TypedPhysicalValue,values(inputs)) || return nothing
    shape=inputs["te"].type.shape
    shape.location==:cells && isempty(shape.component_extents) && length(shape.spatial_extents)==1 || return nothing
    fields=("te","ti","ne","ni","unsheared")
    types=Dict(name=>(name in fields ?
        TypeSpec(unit,:cells,TypedPhysicalType(parse_si_unit(unit),shape)) :
        TypeSpec(unit,:scalar)) for (name,unit) in ports)
    model=sheared ? "classical_shear" : "local_gyro_bohm"
    key="shell_radial_"*model*"_"*repr((shape.space,shape.spatial_extents))
    haskey(semantic_model_registry(),key) && return nothing
    output=TypeSpec("m^2/s",:cells,TypedPhysicalType(parse_si_unit("m^2/s"),shape))
    assumptions=sheared ?
        ["magnetized, weakly coupled thermal plasma with a declared decorrelation scale",
         "externally supported effective shear, classical floor and local mixing length"] :
        ["magnetized plasma with radial scale separation and negligible E×B shear",
         "declared positive mixing-length scale based on a nonzero representative field"]
    domain=[Dict{String,Any}("input"=>name,"comparison"=>">","value"=>0.0,"unit"=>unit)
        for (name,unit) in ports if name!="shear"]
    domain_description=sheared ? "positive thermal and transport inputs; signed shear in inverse seconds" :
        "positive thermal and scale inputs; weak shear is a model assumption"
    contract=ClosureContract(semantic_reaction_contract_id(model,shape),category,key,types,order,
        Dict{String,Float64}(),output,NaN,NaN,NaN,true,-100,"local analytic radial heat diffusion",
        "model form and operating-input uncertainty require declared trajectory support",
        sheared ? "https://doi.org/10.1063/1.859529" : "https://doi.org/10.1016/j.crhy.2006.08.001",
        assumptions,domain)
    evaluate(v)=sheared ? _shell_classical_shear_diffusivity(v...) :
        v[3].*((v[1]+v[2])./v[4]).^1.5
    register_semantic_model!(contract,v->(evaluate(v),Dict{String,Any}());
        applicability_check=v->all(isfinite,Iterators.flatten(x isa AbstractArray ? x : (x,) for x in values(v))),
        applicability_description=domain_description)
    nothing
end
