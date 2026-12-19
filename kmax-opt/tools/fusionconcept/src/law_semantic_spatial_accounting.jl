"""Integrate a store-basis value using explicit positive cell volumes.

The volume parameter is part of the declared numerical task. Its mesh
consistency is an input assumption, not an inferred geometric verification.
Return per-cell contributions so inward and outward transfers do not cancel
before gross boundary flows are recorded.
"""
function _sem_integrated_store_parts(compilation::SemanticCompilation,store_id::AbstractString,value)
    store=compilation.model.stores[store_id]
    if store.type.shape==:scalar
        value isa Real && !(value isa Bool) && isfinite(value) || throw(ArgumentError("invalid scalar store value"))
        target=store.quantity=="energy" ? parse_si_unit("J") : store.type.physical.unit
        label=store.quantity=="energy" ? "J" : store.type.unit
        return ([Float64(value)*unit_conversion_factor(store.type.physical.unit,target)],label)
    end
    shape=store.type.physical.shape
    shape.location==:cells && isempty(shape.component_extents) || throw(ArgumentError("only scalar cell fields have an implemented spatial account"))
    if store.quantity=="energy" && unit_compatible(store.type.physical.unit,parse_si_unit("J"))
        values=Float64.(vec(value))
        all(isfinite,values) || throw(ArgumentError("invalid cell energy values"))
        return (values.*unit_conversion_factor(store.type.physical.unit,parse_si_unit("J")),"J")
    end
    measures=get(compilation.model.physical_task,"cell_volume_measures",nothing)
    measures isa AbstractDict && haskey(measures,store_id) || throw(ArgumentError("store $store_id has no declared cell volume measure"))
    measure=measures[store_id]
    weights=if measure isa AbstractString
        parameter_id=String(measure);haskey(compilation.model.parameters,parameter_id) || throw(ArgumentError("missing volume parameter $parameter_id"))
        parameter=compilation.model.parameters[parameter_id]
        parameter.type.physical.shape==shape || throw(ArgumentError("volume measure must match the store cell space and extents"))
        factor_volume=unit_conversion_factor(parameter.type.physical.unit,parse_si_unit("m^3"))
        Float64.(vec(parameter.value)).*factor_volume
    elseif measure isa AbstractDict
        String(get(measure,"space",""))==shape.space || throw(ArgumentError("mesh measure space must match the field space"))
        function parameter(key,unit)
            id=String(get(measure,key,""));haskey(compilation.model.parameters,id) || throw(ArgumentError("mesh measure requires parameter $key"))
            p=compilation.model.parameters[id]
            factor=unit_conversion_factor(p.type.physical.unit,parse_si_unit(unit))
            Float64.(p.value).*factor
        end
        coordinates=parameter("coordinates_parameter","m")
        connectivity=parameter("connectivity_parameter","1")
        regions=vec(parameter("region_ids_parameter","1"))
        ndims(coordinates)==2 && ndims(connectivity)==2 && all(isinteger,connectivity) && all(isinteger,regions) ||
            throw(ArgumentError("mesh measure needs matrix coordinates and integral connectivity and regions"))
        mesh=simplex_geometry(coordinates,Int.(connectivity);region_ids=Int.(regions))
        mesh.dimension==3 || throw(ArgumentError("cell volumes require three-dimensional geometry; no implicit extrusion"))
        mesh.cell_measures
    else
        throw(ArgumentError("cell volume measure must be an explicit parameter or declared simplex mesh"))
    end
    values=Float64.(vec(value))
    length(weights)==length(values) && all(x->isfinite(x)&&x>0,weights) && all(isfinite,values) ||
        throw(ArgumentError("invalid cell values or positive volume measures"))
    target,label=if store.quantity=="energy_density"
        (parse_si_unit("J"),"J")
    elseif store.quantity=="species_density"
        (parse_si_unit("1"),"1")
    elseif store.quantity=="charge_density"
        (parse_si_unit("C"),"C")
    else
        declared=get(compilation.model.physical_task,"cell_inventory_units",nothing)
        declared isa AbstractDict && haskey(declared,store_id) && declared[store_id] isa AbstractString && !isempty(declared[store_id]) ||
            throw(ArgumentError("spatial integral for quantity $(store.quantity) requires an explicit inventory unit"))
        label=String(declared[store_id])
        (parse_si_unit(label),label)
    end
    product_unit=unit_multiply(store.type.physical.unit,parse_si_unit("m^3"))
    factor=unit_conversion_factor(product_unit,target)
    (values.*weights.*factor,label)
end
