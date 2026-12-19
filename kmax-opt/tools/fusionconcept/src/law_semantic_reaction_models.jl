const _SEMANTIC_FAST_ALPHA_MODELS=Dict(
    "g9_fast_alpha_energy_rate"=>:fast_alpha_energy_rate,
    "fast_alpha_electron_heating"=>:fast_alpha_electron_power,
    "fast_alpha_ion_heating"=>:fast_alpha_ion_power)
const _SEMANTIC_FAST_ALPHA_INPUTS=("inventory","birth_rate","electron_energy","ion_energy",
    "electron_density","ion_density","ion_mass","representative_energy","escape_rate","charge")
const _ION_DT_RATE_CATEGORIES=("g9_dt_ion_temperature_rate","dt_ion_temperature_state_rate")

"""Whether the model library can instantiate a contract after inputs are bound."""
_semantic_library_category_available(category::AbstractString) = thermal_fusion_channel(category)!==nothing || haskey(_SEMANTIC_FAST_ALPHA_MODELS,category) || category in (
    "local_dt_single_temperature_event_rate",_ION_DT_RATE_CATEGORIES...,"g9_declared_species_rate",
    "g9_neutron_transit_loss","g9_fast_alpha_energy_rate")

"""A valid, collision-free semantic identifier for a fixed typed cell space."""
function semantic_reaction_contract_id(prefix::AbstractString,shape::FieldShape)
    encoded=join((string(Int(c);base=16,pad=6) for c in shape.space),"_")
    String(prefix)*"_s"*encoded*"_n"*join(shape.spatial_extents,"_")
end

"""Read the original formula-as-ID encoding of a typed built-in model.

Only the selected contract's identifier changed. The saved formula and every
operator, physical input, connection and domain still undergo normal checks.
"""
function _semantic_normalize_legacy_reaction_id!(op::HyperOperator)
    metadata=op.metadata
    formula=get(metadata,"semantic_formula",nothing)
    formula isa String && get(metadata,"semantic_closure_id",nothing)==formula &&
        any(prefix->startswith(formula,prefix),("builtin_dt_bosch_hale_","builtin_ion_dt_bosch_hale_","builtin_g9_species_")) ||
        return nothing
    get(metadata,"semantic_kind","") in ("conserved_process","computed_process") &&
        !haskey(metadata,"semantic_runtime_guards") || return nothing
    nodes=filter(n->n.op==:semantic_process_rate,collect(values(op.ast)))
    length(nodes)==1 || return nothing
    args=only(nodes).args
    all(ref->startswith(ref,"\$") && haskey(op.inputs,ref[2:end]),args) || return nothing
    input_names=[ref[2:end] for ref in args]
    types=[op.inputs[name] for name in input_names]
    haskey(semantic_model_registry(),formula) || _semantic_restore_reaction_contract!(formula,types)
    entry=get(semantic_model_registry(),formula,nothing)
    entry===nothing && return nothing
    contract=entry.contract
    input_names==contract.input_order && all(n->_compatible(op.inputs[n],contract.input_types[n]),input_names) ||
        return nothing
    metadata["semantic_closure_id"]=contract.id
    nothing
end

"""Materialize a D–T reaction library contract for the actual typed cell space.

The contract is selected through the ordinary model registry, at lower priority
than an explicitly registered model. Only the event rate is supplied here;
the candidate's reaction contributions still declare all energy destinations.
"""
function _semantic_register_reaction_contract_for_inputs!(category::AbstractString,inputs::AbstractDict)
    channel=thermal_fusion_channel(category)
    channel===nothing || return register_thermal_fusion_contract!(channel,Dict(k=>v.type for (k,v) in inputs))
    category in _ION_DT_RATE_CATEGORIES &&
        return _semantic_register_ion_dt_contract_for_inputs!(inputs;with_time=category==first(_ION_DT_RATE_CATEGORIES))
    (category in ("g9_declared_species_rate","g9_neutron_transit_loss") || haskey(_SEMANTIC_FAST_ALPHA_MODELS,category)) &&
        return _semantic_register_g9_species_contract_for_inputs!(category,inputs)
    category=="local_dt_single_temperature_event_rate" || return nothing
    order=["nD","nT","Ee","ne"]
    Set(keys(inputs))==Set(order) || return nothing
    all(name->get(inputs,name,nothing) isa TypedPhysicalValue,order) || return nothing
    shape=inputs["nD"].type.shape
    shape.location==:cells && isempty(shape.component_extents) && length(shape.spatial_extents)==1 || return nothing
    units=Dict("nD"=>"1/m^3","nT"=>"1/m^3","Ee"=>"J/m^3","ne"=>"1/m^3")
    all(name->inputs[name].type.shape==shape && unit_compatible(inputs[name].type.unit,parse_si_unit(units[name])),order) || return nothing
    # The key records only the typed domain needed by the existing registry;
    # no candidate, device, source hash or saved-result identity is involved.
    key="builtin_dt_bosch_hale_"*repr((shape.space,shape.location,shape.spatial_extents))
    haskey(semantic_model_registry(),key) && return nothing
    types=Dict(name=>TypeSpec(units[name],:cells,TypedPhysicalType(parse_si_unit(units[name]),shape)) for name in order)
    output=TypeSpec("1/(m^3 s)",:cells,TypedPhysicalType(parse_si_unit("1/(m^3 s)"),shape))
    contract=ClosureContract(semantic_reaction_contract_id("builtin_dt_bosch_hale",shape),"local_dt_single_temperature_event_rate",key,types,order,Dict{String,Float64}(),output,
        NaN,NaN,NaN,true,-100,"local Maxwellian Bosch-Hale event rate",
        "unknown physical model error and non-Maxwellian correction","src/law_reaction.jl::fusion_dt_rate",
        ["single-temperature approximation: T_i = T_e from the electron thermal inventory",
         "fixed D-T channel energy partition is declared separately by the reaction process",
         "no transport or device feasibility is inferred"],
        [Dict{String,Any}("input"=>"ne","comparison"=>">","value"=>0.0,"unit"=>"1/m^3")])
    physics=DTFusionModel(alpha_deposition_fraction=0.0,neutron_deposition_fraction=0.0)
    register_semantic_model!(contract,v->begin
        rate,diagnostics=fusion_dt_rate(physics,v...;single_temperature=true)
        (rate,Dict{String,Any}("reaction_temperature_keV"=>diagnostics.reaction_temperature_keV))
    end;applicability_check=v->begin
        nd,nt,energy,ne=v["nD"],v["nT"],v["Ee"],v["ne"]
        all(>=(0.0),nd) && all(>=(0.0),nt) && all(>(0.0),energy) && all(>(0.0),ne) || return false
        temp=energy ./ (1.5 .* ne .* (1e3 * SI_ELEMENTARY_CHARGE_C))
        all(t->isfinite(t) && 0.2<=t<100.0,temp)
    end,applicability_description="nonnegative D/T, positive electron energy and density, and 0.2 <= electron reaction temperature < 100 keV",
        event_channel=dt_event_channel())
    nothing
end

"""Register the original species, neutron-transit and fast-alpha kernels by typed input."""
function _semantic_register_g9_species_contract_for_inputs!(category::AbstractString,inputs::AbstractDict)
    specs=if category=="g9_declared_species_rate"
        (["rate"],Dict("rate"=>"1/(m^3 s)"),Set(["rate"]),"1/(m^3 s)")
    elseif category=="g9_neutron_transit_loss"
        (["density","lifetime"],Dict("density"=>"1/m^3","lifetime"=>"s"),Set(["density"]),"1/(m^3 s)")
    elseif haskey(_SEMANTIC_FAST_ALPHA_MODELS,category)
        (collect(_SEMANTIC_FAST_ALPHA_INPUTS),
         Dict("inventory"=>"J/m^3","birth_rate"=>"1/(m^3 s)","electron_energy"=>"J/m^3","ion_energy"=>"J/m^3",
              "electron_density"=>"1/m^3","ion_density"=>"1/m^3","ion_mass"=>"kg","representative_energy"=>"J","escape_rate"=>"1/s","charge"=>"1"),
         Set(["inventory","birth_rate","electron_energy","ion_energy","electron_density","ion_density"]),"W/m^3")
    else
        return nothing
    end
    order,units,fields,outunit=specs
    Set(keys(inputs))==Set(order) && all(n->get(inputs,n,nothing) isa TypedPhysicalValue,order) || return nothing
    shape=inputs[first(order)].type.shape
    shape.location==:cells && isempty(shape.component_extents) && length(shape.spatial_extents)==1 || return nothing
    all(n->n in fields ? inputs[n].type.shape==shape : is_global_scalar(inputs[n].type.shape),order) || return nothing
    all(n->unit_compatible(inputs[n].type.unit,parse_si_unit(units[n])),order) || return nothing
    key="builtin_g9_species_"*category*"_"*repr((shape.space,shape.location,shape.spatial_extents))
    haskey(semantic_model_registry(),key) && return nothing
    types=Dict(n=>TypeSpec(units[n],n in fields ? :cells : :scalar,
        TypedPhysicalType(parse_si_unit(units[n]),inputs[n].type.shape)) for n in order)
    output=TypeSpec(outunit,:cells,TypedPhysicalType(parse_si_unit(outunit),shape))
    contract=ClosureContract(semantic_reaction_contract_id("builtin_g9_species_"*category,shape),String(category),key,types,order,Dict{String,Float64}(),output,
        NaN,NaN,NaN,true,-100,"original declared species or one-group alpha kernel",
        "unknown physical model error and omitted transport","src/law_particle_physics.jl and original species balance",
        ["original typed local kernel", "no full transport or device feasibility is inferred"],Dict{String,Any}[])
    function evaluate(v)
        if category=="g9_declared_species_rate"
            return (v[1],Dict{String,Any}("source"=>"explicit original input"))
        elseif category=="g9_neutron_transit_loss"
            v[2]>0 && all(>=(0),v[1]) || throw(ArgumentError("neutron density and lifetime are outside domain"))
            return (v[1]./v[2],Dict{String,Any}("lifetime_s"=>v[2]))
        end
        md=Dict{String,Any}("representative_energy_J"=>v[8],"escape_rate_s"=>v[9],"effective_ion_charge_number"=>v[10])
        op=HyperOperator("builtin_fast_alpha","G1",:ast,Dict{String,TypeSpec}(),Dict{String,PortSpec}(),Dict{String,ASTNode}(),"",md)
        node=ASTNode(_SEMANTIC_FAST_ALPHA_MODELS[category],String[],output.unit,output.shape,1.0)
        args=TypedPhysicalValue[TypedPhysicalValue(v[i],types[order[i]].physical) for i in 1:7]
        _evaluate_coupled_ast(op,node,args)
    end
    register_semantic_model!(contract,evaluate;applicability_check=v->begin
        try
            evaluate([v[n] for n in order]);true
        catch e
            e isa Union{ArgumentError,DimensionMismatch,BoundsError} || rethrow()
            false
        end
    end,applicability_description="actual declared species or fast-alpha kernel domain",
        prescribed_event_input=(category=="g9_declared_species_rate" ? "rate" : nothing))
    nothing
end

ion_dt_fields()=("nD","nT","Ee","ne","ion_energy","ion_density")
function ion_dt_inputs(with_time)
    leading=["nD","nT","Ee","ne"]
    with_time && push!(leading,"time")
    [leading;"ion_energy";"ion_density";"alpha_deposition";"alpha_inventory";"neutron_deposition"]
end

"""Register the same state-driven ion-temperature D–T kernel with optional clock observation."""
function _semantic_register_ion_dt_contract_for_inputs!(inputs::AbstractDict;with_time::Bool)
    order=ion_dt_inputs(with_time)
    Set(keys(inputs))==Set(order) && all(n->get(inputs,n,nothing) isa TypedPhysicalValue,order) || return nothing
    shape=inputs["nD"].type.shape
    shape.location==:cells && isempty(shape.component_extents) && length(shape.spatial_extents)==1 || return nothing
    fields=ion_dt_fields()
    all(n->n in fields ? inputs[n].type.shape==shape : is_global_scalar(inputs[n].type.shape),order) || return nothing
    units=Dict("nD"=>"1/m^3","nT"=>"1/m^3","Ee"=>"J/m^3","ne"=>"1/m^3","time"=>"s",
        "ion_energy"=>"J/m^3","ion_density"=>"1/m^3","alpha_deposition"=>"1",
        "alpha_inventory"=>"1","neutron_deposition"=>"1")
    all(n->unit_compatible(inputs[n].type.unit,parse_si_unit(units[n])),order) || return nothing
    prefix=with_time ? "builtin_ion_dt_bosch_hale_" : "builtin_ion_dt_bosch_hale_autonomous_"
    key=prefix*repr((shape.space,shape.location,shape.spatial_extents))
    haskey(semantic_model_registry(),key) && return nothing
    types=Dict(n=>TypeSpec(units[n],n in fields ? :cells : :scalar,
        TypedPhysicalType(parse_si_unit(units[n]),inputs[n].type.shape)) for n in order)
    output=TypeSpec("1/(m^3 s)",:cells,TypedPhysicalType(parse_si_unit("1/(m^3 s)"),shape))
    id=semantic_reaction_contract_id(chop(prefix;tail=1),shape)
    category=with_time ? first(_ION_DT_RATE_CATEGORIES) : last(_ION_DT_RATE_CATEGORIES)
    contract=ClosureContract(id,category,key,types,order,Dict{String,Float64}(),output,
        NaN,NaN,NaN,true,-100,"original ion-temperature D-T event kernel",
        "unknown physical model error and non-Maxwellian correction","src/law_coupled.jl::fusion_dt_rate",
        ["ion temperature from energy and ion density","state-driven reaction","0.2 <= Ti < 100 keV"],Dict{String,Any}[])
    function event(v)
        md=Dict{String,Any}("alpha_deposition_fraction"=>v[end-2],"alpha_inventory_fraction"=>v[end-1],
            "neutron_deposition_fraction"=>v[end],"semantic_reaction_event_timing_policy"=>"state_driven")
        op=HyperOperator("builtin_ion_dt","G1",:ast,Dict{String,TypeSpec}(),Dict{String,PortSpec}(),Dict{String,ASTNode}(),"",md)
        node=ASTNode(:fusion_dt_rate,String[],output.unit,output.shape,1.0)
        args=TypedPhysicalValue[TypedPhysicalValue(v[i],types[order[i]].physical) for i in 1:length(v)-3]
        _evaluate_coupled_ast(op,node,args)
    end
    register_semantic_model!(contract,event;applicability_check=v->begin
        try
            event([v[n] for n in order]);true
        catch e
            e isa Union{ArgumentError,DimensionMismatch,BoundsError} || rethrow()
            false
        end
    end,applicability_description="actual ion-temperature D-T kernel and explicit deposition/inventory fractions",
        event_channel=dt_event_channel())
    nothing
end

"""Restore a typed library contract when a self-contained saved graph is loaded.

Only the formula family and declared input types are used. The generated key
must match the saved formula exactly; numerical applicability is still checked
against the actual state at every evaluation.
"""
function _semantic_restore_reaction_contract!(formula::AbstractString,args::AbstractVector{<:TypeSpec})
    if startswith(formula,THERMAL_FUSION_CATEGORY_PREFIX)
        category=first(split(formula,"_s";limit=2))
        channel=thermal_fusion_channel(category)
        channel===nothing && throw(ArgumentError("saved thermal fusion channel is unsupported"))
        length(args)==length(THERMAL_FUSION_INPUTS) || throw(ArgumentError("saved thermal fusion input count differs"))
        key=register_thermal_fusion_contract!(channel,Dict(name=>arg.physical for (name,arg) in zip(THERMAL_FUSION_INPUTS,args)))
        key==formula || throw(ArgumentError("saved thermal fusion formula differs from its declared inputs"))
        return nothing
    end
    for (category,names,field_indices) in (
        ("g9_declared_species_rate",("rate",),(1,)),
        ("g9_neutron_transit_loss",("density","lifetime"),(1,)),
        ((name,_SEMANTIC_FAST_ALPHA_INPUTS,(1,2,3,4,5,6)) for name in keys(_SEMANTIC_FAST_ALPHA_MODELS))...)
        startswith(formula,"builtin_g9_species_"*category*"_") || continue
        length(args)==length(names) || throw(ArgumentError("saved species kernel input count differs"))
        shape=args[1].physical.shape
        shape.location==:cells && isempty(shape.component_extents) && length(shape.spatial_extents)==1 || return nothing
        all(i->i in field_indices ? args[i].physical.shape==shape : is_global_scalar(args[i].physical.shape),eachindex(args)) || return nothing
        typed=Dict(names[i]=>TypedPhysicalValue(i in field_indices ? ones(shape_data_extents(shape)) : 1.0,args[i].physical) for i in eachindex(args))
        _semantic_register_g9_species_contract_for_inputs!(category,typed)
        haskey(semantic_model_registry(),String(formula)) || throw(ArgumentError("saved species formula does not match its declared typed input space"))
        return nothing
    end
    if startswith(formula,"builtin_ion_dt_bosch_hale_")
        with_time=!startswith(formula,"builtin_ion_dt_bosch_hale_autonomous_")
        names=ion_dt_inputs(with_time)
        length(args)==length(names) || throw(ArgumentError("saved ion D-T kernel input count differs"))
        shape=args[1].physical.shape
        shape.location==:cells && isempty(shape.component_extents) && length(shape.spatial_extents)==1 || return nothing
        fields=ion_dt_fields()
        typed=Dict(name=>TypedPhysicalValue(name in fields ? ones(shape_data_extents(shape)) : 1.0,arg.physical)
            for (name,arg) in zip(names,args))
        _semantic_register_ion_dt_contract_for_inputs!(typed;with_time)
        haskey(semantic_model_registry(),String(formula)) || throw(ArgumentError("saved ion D-T formula does not match its declared typed input space"))
        return nothing
    end
    (startswith(formula,"builtin_dt_bosch_hale_") || formula=="r01_dt_checked") && length(args)==4 || return nothing
    shape=args[1].physical.shape
    shape.location==:cells && isempty(shape.component_extents) && length(shape.spatial_extents)==1 || return nothing
    all(x->x.physical.shape==shape,args) || return nothing
    names=("nD","nT","Ee","ne")
    typed=Dict(names[i]=>TypedPhysicalValue(ones(shape_data_extents(shape)),args[i].physical) for i in 1:4)
    _semantic_register_reaction_contract_for_inputs!("local_dt_single_temperature_event_rate",typed)
    if formula=="r01_dt_checked" && !haskey(semantic_model_registry(),String(formula))
        # This is the previously published fixed-shape closure contract, not
        # a new candidate-specific shortcut. Preserve its original domain,
        # units, priority and model identity when reading old saved graphs.
        shape.space=="burn_cells" && shape.spatial_extents==(2,) ||
            throw(ArgumentError("saved legacy D-T formula differs from its original typed space"))
        key="builtin_dt_bosch_hale_"*repr((shape.space,shape.location,shape.spatial_extents))
        haskey(semantic_model_registry(),key) || throw(ArgumentError("saved legacy D-T formula has incompatible units"))
        entry=semantic_model_registry()[key];base=entry.contract
        legacy=ClosureContract("dt_local_checked","local_dt_single_temperature_event_rate","r01_dt_checked",
            deepcopy(base.input_types),copy(base.input_order),Dict{String,Float64}(),deepcopy(base.output_type),
            NaN,NaN,NaN,true,10,"local Maxwellian Bosch-Hale","unknown outside declared model",
            "src/law_reaction.jl",["reaction temperature from electron energy", "fixed electron-density parameter", "no spatial transport"],
            [Dict{String,Any}("input"=>"ne","comparison"=>">","value"=>0.0,"unit"=>"1/m^3")])
        register_semantic_model!(legacy,entry.evaluate;applicability_check=entry.applicability_check,
            applicability_description="D/T nonnegative; electron energy and density positive; 0.2 <= electron reaction temperature < 100 keV",
            event_channel=entry.event_channel)
    end
    haskey(semantic_model_registry(),String(formula)) || throw(ArgumentError("saved D-T formula does not match its declared typed input space"))
    nothing
end
