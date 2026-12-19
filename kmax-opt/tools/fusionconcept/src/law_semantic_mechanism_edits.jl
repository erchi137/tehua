"""An interface on the existing semantic graph, not another candidate model.

Roles are declared physical meanings (for example, a particle source or a
heat exchange), not device names.  Types are taken from the compiled graph,
never from the declaration.  The view retains the actual model objects and
their initial-state construction.  It is useful independently of any
particular closure formula.
"""
struct SemanticMechanismPort
    role::String
    direction::Symbol
    type::TypeSpec
    quantity::String
    sign::Int
    conservation_laws::Vector{String}
    process_id::String
    port::String
    source::String
end

struct SemanticMechanismView
    model::SemanticModel
    stores::Set{String}
    parameters::Set{String}
    conserved::Set{String}
    computed::Set{String}
    boundaries::Set{String}
    ports::Vector{SemanticMechanismPort}
    required_conditions::Set{String}
    dependencies::Vector{NamedTuple}
end

function _mechanism_member_set(spec, key, objects)
    raw=get(spec,key,Any[])
    raw isa AbstractVector || throw(ArgumentError("mechanism $key must be a list"))
    ids=String.(raw)
    length(unique(ids))==length(ids) || throw(ArgumentError("duplicate mechanism $key member"))
    all(id->haskey(objects,id),ids) || throw(ArgumentError("unknown mechanism $key member"))
    Set(ids)
end

# The surface declaration is a semantic graph member. Its discretization
# creates these typed objects together, so ownership must include the whole
# generated operator subgraph rather than just the surface label.
function mechanism_generated_surface(surface::SemanticSurfaceSource)
    prefix="g2_"*surface.id; n=length(surface.current_states)
    params=Set{String}();processes=Set([prefix*"_field",prefix*"_induced"])
    for i in 1:n
        push!(params,prefix*"_field_basis_$i",prefix*"_induced_basis_$i")
        for j in 1:n
            push!(params,prefix*"_L_$(i)_$(j)",prefix*"_inverse_L_$(i)_$(j)")
        end
    end
    (parameters=params,computed=processes)
end

function mechanism_surfaces(view::SemanticMechanismView)
    ids=Set(String(d.id) for d in view.dependencies if d.kind=="surface")
    [s for s in view.model.surface_sources if s.id in ids]
end

function mechanism_source_type(compilation::SemanticCompilation, ref::String)
    model=compilation.model; candidate=compilation.candidate
    if startswith(ref,"store:") || startswith(ref,"rate:") || startswith(ref,"temperature:")
        kind,id=split(ref,":";limit=2)
        row=compilation.source_map["stores"][id]
        op=String(row[kind=="temperature" ? "temperature_operator" : "state_operator"])
        port=kind=="rate" ? "rate" : "value"
    elseif startswith(ref,"parameter:")
        id=ref[length("parameter:")+1:end]
        op="semantic_parameter_$(_sem_safe_id(id))";port="value"
    elseif startswith(ref,"process:")
        id=ref[length("process:")+1:end]
        op=String(compilation.source_map["computed_processes"][id]["operator"]);port="value"
    elseif ref=="time"
        return TypeSpec("s",:scalar)
    else
        throw(ArgumentError("unsupported mechanism source $ref"))
    end
    candidate.operators[op].outputs[port].type
end

function mechanism_source_type(model::SemanticModel,ref::String)
    ref=="time" && return TypeSpec("s",:scalar)
    part=split(ref,":";limit=2);length(part)==2 || throw(ArgumentError("invalid semantic source $ref"))
    kind,id=String.(part)
    if kind=="parameter"
        return model.parameters[id].type
    elseif kind=="store"
        return model.stores[id].type
    elseif kind=="temperature"
        model.stores[id].thermal || throw(ArgumentError("$ref is not a thermal store"))
        return TypeSpec("K",:scalar)
    elseif kind=="rate"
        store=model.stores[id];store.state_role=="differential" || throw(ArgumentError("$ref is not a differential state"))
        unit=store.type.unit*"/s"
        return TypeSpec(unit,store.type.shape,TypedPhysicalType(parse_si_unit(unit),store.type.physical.shape))
    elseif kind=="process"
        throw(SemanticAssemblyError("missing_closure",id,
            "an unassembled external process source requires its declared output type",Dict{String,Any}("source"=>ref)))
    end
    throw(ArgumentError("unsupported semantic source $ref"))
end

function _mechanism_boundary_type(model::SemanticModel,p::SemanticConservedProcess)
    p.balance_kind=="reaction" && return TypeSpec("W",:scalar)
    types=TypeSpec[]
    for c in p.contributions
        unit_compatible(parse_si_unit(c.coefficient_unit),parse_si_unit("1")) ||
            throw(ArgumentError("unassembled boundary needs dimensionless contribution coefficients"))
        s=model.stores[c.store_id];unit=s.type.unit*"/s"
        push!(types,TypeSpec(unit,s.type.shape,TypedPhysicalType(parse_si_unit(unit),s.type.physical.shape)))
    end
    isempty(types) && throw(ArgumentError("boundary process $(p.id) has no typed contributions"))
    all(t->_compatible(first(types),t),types) || throw(DimensionMismatch("boundary contributions have different physical types"))
    first(types)
end

"""Parse a semantic input without requiring every model closure to exist."""
function semantic_unassembled_model(raw::AbstractDict)
    prepared=raw
    if haskey(prepared,"semantic_g2_basis_add")
        prepared,_=apply_declared_surface_basis(prepared)
    end
    if haskey(prepared,"semantic") && (haskey(prepared["semantic"],"g2_revolved") || haskey(prepared["semantic"],"g2_surface"))
        prepared,_=_r3_expand_revolved(prepared)
    end
    if haskey(prepared,"semantic") && haskey(prepared["semantic"],"radial_wall_expansions")
        prepared,_=_sem_expand_radial_walls(prepared)
    end
    model=parse_semantic_model(prepared)
    if haskey(prepared,"semantic_g3_rewire")
        spec=prepared["semantic_g3_rewire"]
        spec isa AbstractDict && Set(String.(keys(spec)))==Set(["process","input","source"]) ||
            throw(ArgumentError("G3 rewire requires process, input and source"))
        id=String(spec["process"]);port=String(spec["input"]);ref=String(spec["source"])
        haskey(model.computed_processes,id) || throw(ArgumentError("G3 input site does not exist"))
        process=model.computed_processes[id]
        process.layer=="G3" && haskey(process.inputs,port) || throw(ArgumentError("G3 input site does not exist"))
        process.inputs[port]!=ref || throw(ArgumentError("rewire must actually change the connection"))
        part=split(ref,":";limit=2);length(part)==2 || throw(ArgumentError("invalid G3 source"))
        kind,source=String.(part)
        available=kind=="store" ? haskey(model.stores,source) :
            kind=="parameter" ? haskey(model.parameters,source) :
            kind=="process" ? (haskey(model.computed_processes,source) && source!=id) : false
        available || throw(ArgumentError("missing G3 rewire source"))
        inputs=copy(process.inputs);inputs[port]=ref
        computed=copy(model.computed_processes)
        computed[id]=rebuild_mechanism(process,Dict(:inputs=>inputs))
        _r3_check_computed_dag(computed)
        # The source/port type and closure applicability remain unresolved
        # here; the normal lowerer must check both before any evaluation.
        model=rebuild_mechanism(model,Dict(:computed_processes=>computed))
    end
    model
end

function mechanism_internal_source(ref, stores, parameters, computed)
    ref=="time" && return false
    parts=split(ref,":";limit=2)
    length(parts)==2 || throw(ArgumentError("invalid semantic source $ref"))
    kind,id=parts
    kind in ("store","temperature","rate") && return id in stores
    kind=="parameter" && return id in parameters
    kind=="process" && return id in computed
    throw(ArgumentError("unsupported mechanism source $ref"))
end

"""Build a checked subgraph view from an explicit member/interface declaration.

`input_roles` maps `(process, input)` to a physical role; `effect_roles`
maps `(conserved process, external store)` to its physical effect; and
`output_roles` maps an exported semantic source to its physical role.
All actual graph crossings must be named. The result holds no copied genome.
"""
function semantic_mechanism_view(compilation::Union{SemanticCompilation,SemanticModel}, spec::AbstractDict;
        input_roles::AbstractDict, effect_roles::AbstractDict, output_roles::AbstractDict=Dict(),
        boundary_roles::AbstractDict=Dict(), constraint_roles::AbstractDict=Dict())
    model=compilation isa SemanticCompilation ? compilation.model : compilation
    stores=_mechanism_member_set(spec,"stores",model.stores)
    parameters=_mechanism_member_set(spec,"parameters",model.parameters)
    conserved=_mechanism_member_set(spec,"conserved_processes",model.conserved_processes)
    computed=_mechanism_member_set(spec,"computed_processes",model.computed_processes)
    boundaries=_mechanism_member_set(spec,"boundaries",model.boundaries)
    algebraic=_mechanism_member_set(spec,"algebraic_relations",model.algebraic_relations)
    residual=_mechanism_member_set(spec,"residual_relations",model.residual_relations)
    derived=_mechanism_member_set(spec,"derived_relations",model.derived_relations)
    surface_members=get(spec,"surface_sources",Any[])
    surface_members isa AbstractVector || throw(ArgumentError("mechanism surface_sources must be a list"))
    source_ids=String.(surface_members)
    length(unique(source_ids))==length(source_ids) || throw(ArgumentError("duplicate mechanism surface member"))
    sources=[s for s in model.surface_sources if s.id in source_ids]
    length(sources)==length(source_ids) || throw(ArgumentError("unknown mechanism surface member"))
    for surface in sources
        generated=mechanism_generated_surface(surface)
        all(id->haskey(model.parameters,id),generated.parameters) &&
            all(id->haskey(model.computed_processes,id),generated.computed) ||
            throw(ArgumentError("surface generated graph is incomplete"))
        union!(parameters,generated.parameters);union!(computed,generated.computed)
    end
    isempty(conserved) && isempty(computed) && isempty(algebraic) && isempty(residual) && isempty(derived) &&
        throw(ArgumentError("mechanism must contain processes or relations"))
    for id in stores
        s=model.stores[id]
        if s.initial_role=="independent"
            s.initial_value===nothing && throw(ArgumentError("mechanism state $id lacks declared initial value"))
        elseif s.initial_role=="constructed"
            isempty(s.initial_construction) && throw(ArgumentError("mechanism state $id lacks initial construction"))
        end
    end
    roles(dict,key)=begin
        haskey(dict,key) || throw(ArgumentError("undeclared mechanism graph crossing $key"))
        role=String(dict[key]); isempty(strip(role)) && throw(ArgumentError("empty physical role for $key"));role
    end
    function output_role(id,port,ref)
        endpoint=(id,port,ref);key=haskey(output_roles,endpoint) ? endpoint : ref
        role=roles(output_roles,key);push!(used_outputs,key);role
    end
    ports=SemanticMechanismPort[]; dependencies=NamedTuple[]
    append!(dependencies,[(kind="surface",id=s.id,layer="G2") for s in sources])
    used_inputs=Set{Any}();used_effects=Set{Any}();used_outputs=Set{Any}();used_boundaries=Set{Any}();used_constraints=Set{Any}()
    for surface in sources
        id=surface.initial_magnetic_energy_store
        (isempty(id) || id in stores) && continue
        key=(surface.id,id);role=roles(effect_roles,key);push!(used_effects,key)
        store=model.stores[id]
        store.initial_role=="constructed" || throw(ArgumentError("surface magnetic inventory must be constructed"))
        push!(ports,SemanticMechanismPort(role,:effect,store.type,store.quantity,1,
            ["initial_construction:g2_magnetic_energy"],surface.id,id,"store:"*id))
    end
    for (kind, ids, processes) in ((:conserved,conserved,model.conserved_processes),
                                   (:computed,computed,model.computed_processes))
        for id in sort!(collect(ids))
            p=processes[id]
            layer=kind==:computed ? p.layer : "G1"
            push!(dependencies,(kind=String(kind),id=id,layer=layer))
            for (port,ref) in p.inputs
                mechanism_internal_source(ref,stores,parameters,computed) && continue
                key=(id,port);role=roles(input_roles,key);push!(used_inputs,key)
                push!(ports,SemanticMechanismPort(role,:input,mechanism_source_type(compilation,ref),
                    "",0,String[],id,port,ref))
            end
            kind==:conserved || continue
            if !isempty(p.boundary_id) && !(p.boundary_id in boundaries)
                throw(ArgumentError("mechanism process $id has undeclared boundary $(p.boundary_id)"))
            end
            if !isempty(p.boundary_id)
                key=(id,p.boundary_id);role=roles(boundary_roles,key);push!(used_boundaries,key)
                isempty(p.contributions) && throw(ArgumentError("boundary process $id has no contribution"))
                prompt_escape=p.balance_kind=="reaction"
                signs=prompt_escape ? [-1] : unique(sign(c.coefficient) for c in p.contributions)
                length(signs)==1 && only(signs)!=0 || throw(ArgumentError("boundary process $id has ambiguous exchange direction"))
                typ=if compilation isa SemanticCompilation
                    entry=compilation.source_map["processes"][id]
                    flow=String(entry[prompt_escape ? "prompt_escape_operator" : "model_operator"])
                    compilation.candidate.operators[flow].outputs["value"].type
                else
                    _mechanism_boundary_type(model,p)
                end
                boundary=model.boundaries[p.boundary_id]
                push!(ports,SemanticMechanismPort(role,:boundary,typ,boundary.exchange_type,Int(only(signs)),
                    ["balance:"*p.balance_kind],id,p.boundary_id,"boundary:"*p.boundary_id))
            end
            for c in p.contributions
                c.store_id in stores && continue
                key=(id,c.store_id);role=roles(effect_roles,key);push!(used_effects,key)
                s=model.stores[c.store_id]
                sign=c.coefficient>0 ? 1 : c.coefficient<0 ? -1 : 0
                sign==0 && throw(ArgumentError("zero mechanism effect $key"))
                laws=sort!(vcat(["balance:"*p.balance_kind],copy(p.conservation_laws)))
                push!(ports,SemanticMechanismPort(role,:effect,s.type,s.quantity,sign,
                    laws,id,c.store_id,"store:"*c.store_id))
            end
        end
    end
    for (kind,ids,relations) in ((:algebraic,algebraic,model.algebraic_relations),
                                  (:residual,residual,model.residual_relations))
        for (id,relation) in relations
            if id in ids
                relation.state_id in stores || throw(ArgumentError("mechanism relation $id must own its governed state"))
                push!(dependencies,(kind=String(kind),id=id,layer=model.stores[relation.state_id].layer))
                for (port,ref) in relation.inputs
                    mechanism_internal_source(ref,stores,parameters,computed) && continue
                    key=(id,port);role=roles(input_roles,key);push!(used_inputs,key)
                    push!(ports,SemanticMechanismPort(role,:input,mechanism_source_type(compilation,ref),
                        "",0,String[],id,port,ref))
                end
            else
                if relation.state_id in stores
                    ref="store:"*relation.state_id;role=output_role(id,"@state",ref)
                    push!(ports,SemanticMechanismPort(role,:output,mechanism_source_type(compilation,ref),
                        "",0,String[],id,"@state",ref))
                end
                for (port,ref) in relation.inputs
                    mechanism_internal_source(ref,stores,parameters,computed) || continue
                    role=output_role(id,port,ref)
                    push!(ports,SemanticMechanismPort(role,:output,mechanism_source_type(compilation,ref),
                        "",0,String[],id,port,ref))
                end
            end
        end
    end
    for (id,relation) in model.derived_relations
        if id in derived
            relation.state_id in stores && relation.source_process in computed ||
                throw(ArgumentError("mechanism derived relation $id requires its state and source"))
            push!(dependencies,(kind="derived",id=id,layer=model.stores[relation.state_id].layer))
        else
            if relation.state_id in stores
                ref="store:"*relation.state_id;role=output_role(id,"@state",ref)
                push!(ports,SemanticMechanismPort(role,:output,mechanism_source_type(compilation,ref),
                    "",0,String[],id,"@state",ref))
            end
            if relation.source_process in computed
                ref="process:"*relation.source_process;role=output_role(id,"@source",ref)
                push!(ports,SemanticMechanismPort(role,:output,mechanism_source_type(compilation,ref),
                    "",0,String[],id,"@source",ref))
            end
        end
    end
    for (kind, processes, members) in ((:conserved,model.conserved_processes,conserved),
                                       (:computed,model.computed_processes,computed))
        for (id,p) in processes
            id in members && continue
            for (port,ref) in p.inputs
                mechanism_internal_source(ref,stores,parameters,computed) || continue
                role=output_role(id,port,ref)
                push!(ports,SemanticMechanismPort(role,:output,mechanism_source_type(compilation,ref),
                    "",0,String[],id,port,ref))
            end
            if kind==:conserved
                for c in p.contributions
                    c.store_id in stores || continue
                    ref="store:"*c.store_id;role=output_role(id,"contribution:"*c.store_id,ref)
                    s=model.stores[c.store_id]
                    push!(ports,SemanticMechanismPort(role,:output,s.type,s.quantity,
                        c.coefficient>0 ? 1 : c.coefficient<0 ? -1 : 0,
                        sort!(copy(p.conservation_laws)),id,"contribution:"*c.store_id,ref))
                end
            end
        end
    end
    for p in values(model.processes)
        (p.from_store in stores || p.to_store in stores ||
         any(ref->(ref=="time" || any(prefix->startswith(ref,prefix),
             ("store:","rate:","temperature:","parameter:","process:"))) &&
             mechanism_internal_source(ref,stores,parameters,computed),values(p.input_sources))) &&
            throw(ArgumentError("legacy process $(p.id) needs explicit mechanism rebinding"))
    end
    for surface in model.surface_sources
        surface.id in source_ids && continue
        for (i,id) in enumerate(surface.current_states)
            id in stores || continue
            ref="store:"*id;role=output_role(surface.id,"current:"*string(i),ref)
            push!(ports,SemanticMechanismPort(role,:output,model.stores[id].type,"",0,String[],
                surface.id,"current:"*string(i),ref))
        end
        surface.initial_magnetic_energy_store in stores &&
            throw(ArgumentError("mechanism owns a G2-constructed magnetic inventory without its surface source"))
    end
    # A declaration may export a typed member even when its original donor
    # graph had no consumer; it can then be connected to a new consumer.
    for (key,role_value) in output_roles
        key in used_outputs && continue
        key isa AbstractString || throw(ArgumentError("unused mechanism output endpoint $key"))
        ref=String(key);mechanism_internal_source(ref,stores,parameters,computed) ||
            throw(ArgumentError("declared mechanism output is not an internal source: $ref"))
        role=String(role_value);isempty(strip(role)) && throw(ArgumentError("empty mechanism output role"))
        push!(used_outputs,key)
        push!(ports,SemanticMechanismPort(role,:output,mechanism_source_type(compilation,ref),"",0,String[],"","",ref))
    end
    members=union(stores,conserved,computed)
    for c in model.constraints
        c.process_id in members || continue
        role=roles(constraint_roles,c.id);push!(used_constraints,c.id)
        signature=["required:"*string(c.required),"aggregation:"*c.aggregation,"basis:"*c.threshold_basis]
        push!(ports,SemanticMechanismPort(role,:constraint,TypeSpec(c.unit,:scalar),c.diagnostic,
            c.comparison==">=" ? 1 : -1,signature,c.process_id,c.id,"constraint:"*c.id))
    end
    Set(keys(input_roles))==used_inputs || throw(ArgumentError("input role declaration has unused entries"))
    Set(keys(effect_roles))==used_effects || throw(ArgumentError("effect role declaration has unused entries"))
    Set(keys(output_roles))==used_outputs || throw(ArgumentError("output role declaration has unused entries"))
    Set(keys(boundary_roles))==used_boundaries || throw(ArgumentError("boundary role declaration has unused entries"))
    Set(keys(constraint_roles))==used_constraints || throw(ArgumentError("constraint role declaration has unused entries"))
    conditions=Set(String.(get(spec,"required_conditions",String[])))
    SemanticMechanismView(model,stores,parameters,conserved,computed,boundaries,ports,conditions,dependencies)
end

function mechanism_relation_sets(view::SemanticMechanismView)
    ids(kind)=Set(String(row.id) for row in view.dependencies if row.kind==kind)
    (algebraic=ids("algebraic"),residual=ids("residual"),derived=ids("derived"))
end

"""Match physical roles, typed ports, conservation and explicitly known conditions.

This is only a structural proposal; assembly must still select applicable
closures and a complete coupled solve must be performed on the edited model.
"""
function _mechanism_port_groups(view::SemanticMechanismView)
    groups=Dict{Tuple{Symbol,String},SemanticMechanismPort}()
    for p in view.ports
        key=(p.direction,p.role)
        if haskey(groups,key)
            prior=groups[key]
            # Several internal consumers can bind the same interface port.
            # A role with two distinct external sources is ambiguous and must
            # be declared as two distinct roles rather than guessed.
            prior.source==p.source && prior.quantity==p.quantity && prior.sign==p.sign &&
                prior.conservation_laws==p.conservation_laws && _compatible(prior.type,p.type) ||
                throw(ArgumentError("ambiguous mechanism physical role $key"))
        else
            groups[key]=p
        end
    end
    groups
end

function _mechanism_port_compatible(a::SemanticMechanismView,b::SemanticMechanismView,p,q)
    _compatible(p.type,q.type) && return true
    left=mechanism_surfaces(a);right=mechanism_surfaces(b)
    length(left)==1 && length(right)==1 || return false
    l=only(left);r=only(right)
    # The fixed computational domain is constructed deterministically from
    # these physical bounds, interfaces and cell extents. A shared unit alone
    # does not establish a correspondence between two fields.
    l.region_bounds_m==r.region_bounds_m && l.interfaces_x_m==r.interfaces_x_m &&
        length(l.region_names)==length(r.region_names) || return false
    x=p.type.physical.shape;y=q.type.physical.shape
    x.space=="g2_"*l.id*"_cells" && y.space=="g2_"*r.id*"_cells" || return false
    x.location==y.location && x.component_extents==y.component_extents &&
        x.spatial_extents==y.spatial_extents || return false
    mapped=TypeSpec(q.type.unit,q.type.shape,TypedPhysicalType(q.type.physical.unit,
        FieldShape(y.component_extents,x.space,y.location,y.spatial_extents)))
    _compatible(p.type,mapped)
end

function semantic_mechanism_compatible(a::SemanticMechanismView,b::SemanticMechanismView;
                                       conditions=Set{String}())
    issubset(b.required_conditions,Set(String.(conditions))) || return false
    left=_mechanism_port_groups(a);right=_mechanism_port_groups(b)
    Set(keys(left))==Set(keys(right)) || return false
    for (key,p) in left
        q=right[key]
        p.quantity==q.quantity && p.sign==q.sign &&
            p.conservation_laws==q.conservation_laws && _mechanism_port_compatible(a,b,p,q) || return false
        if p.direction==:constraint
            pc=only(filter(x->x.id==p.port,a.model.constraints))
            qc=only(filter(x->x.id==q.port,b.model.constraints))
            converted=qc.threshold*unit_conversion_factor(parse_si_unit(qc.unit),parse_si_unit(pc.unit))
            isapprox(pc.threshold,converted;rtol=1e-12,atol=0.0) || return false
        end
    end
    true
end

"""Resolve a replacement's interface to actual typed semantic references.

All uses of one external store must map to the same store, including its
temperature, state, derivative and conserved effects.  Returning a binding is
not equivalent to applying an edit or establishing closure applicability.
"""
function semantic_mechanism_bindings(parent::SemanticMechanismView, donor::SemanticMechanismView;
                                     conditions=Set{String}())
    semantic_mechanism_compatible(parent,donor;conditions) ||
        throw(ArgumentError("mechanism physical interfaces or declared conditions are incompatible"))
    a=_mechanism_port_groups(parent);b=_mechanism_port_groups(donor)
    inputs=Dict{String,String}();effects=Dict{String,String}();outputs=Dict{String,String}();constraints=Dict{String,String}()
    stores=Dict{String,String}();boundaries=Dict{String,String}()
    function remember!(dict,key,value)
        haskey(dict,key) && dict[key]!=value && throw(ArgumentError("mechanism interface maps $key inconsistently"))
        dict[key]=value
    end
    function store_binding!(source,target)
        l=split(source,":";limit=2);r=split(target,":";limit=2)
        length(l)==2 && length(r)==2 || return
        l[1] in ("store","temperature","rate") || return
        l[1]==r[1] || throw(ArgumentError("semantic source kinds do not agree"))
        remember!(stores,String(l[2]),String(r[2]))
    end
    for (key,p) in a
        q=b[key]
        if p.direction==:input
            remember!(inputs,q.source,p.source)
            store_binding!(q.source,p.source)
        elseif p.direction==:effect
            remember!(effects,q.port,p.port)
            store_binding!(q.source,p.source)
        elseif p.direction==:output
            remember!(outputs,p.source,q.source)
        elseif p.direction==:boundary
            remember!(boundaries,p.port,q.port)
        elseif p.direction==:constraint
            remember!(constraints,p.port,q.port)
        else
            throw(ArgumentError("unknown mechanism interface direction"))
        end
    end
    (;inputs,effects,outputs,stores,constraints,boundaries)
end

rebuild_mechanism(x,updates::AbstractDict) = typeof(x)(
    (haskey(updates,name) ? updates[name] : getfield(x,name) for name in fieldnames(typeof(x)))...)

"""Replace a closed declared mechanism in the same typed semantic model.

Declared conserved, computed and relation members retain their typed graph,
state construction, accounts and constraints. Spatial flux metadata,
reaction-channel destinations and declared G2 surface sources are rebound
with their corresponding graphs. The result is an unevaluated model and its
name/binding map; affected physics must be reassembled and solved.
"""
function semantic_replace_mechanism(parent::SemanticMechanismView,donor::SemanticMechanismView;
                                    child_id::String,conditions=Set{String}())
    isempty(child_id) && throw(ArgumentError("mechanism child needs an id"))
    bindings=semantic_mechanism_bindings(parent,donor;conditions)
    m=parent.model; d=donor.model
    parent_surfaces=mechanism_surfaces(parent);donor_surfaces=mechanism_surfaces(donor)
    length(parent_surfaces)<=1 && length(donor_surfaces)<=1 ||
        throw(ArgumentError("one declared composite surface source is supported by the semantic input"))
    !isempty(donor_surfaces) && isempty(parent_surfaces) && !isempty(m.surface_sources) &&
        throw(ArgumentError("the existing semantic input already has an outside surface source"))
    for v in (parent,donor)
        vm=v.model
        for surface in vm.surface_sources
            surface in mechanism_surfaces(v) && continue
            surface.initial_magnetic_energy_store in v.stores &&
                throw(ArgumentError("mechanism owns a G2 magnetic inventory without its surface source"))
        end
        for (id,p) in vm.conserved_processes
            id in v.conserved && continue
            p.boundary_id in v.boundaries && throw(ArgumentError("mechanism boundary is shared by an external process"))
        end
    end
    used=Set{String}()
    for dict in (m.regions,m.stores,m.parameters,m.boundaries,m.conserved_processes,m.computed_processes,
                 m.algebraic_relations,m.residual_relations,m.derived_relations,m.processes)
        union!(used,keys(dict))
    end
    union!(used,(c.id for c in m.constraints));union!(used,(s.id for s in m.surface_sources))
    names=Dict{String,String}()
    parent_relations=mechanism_relation_sets(parent);donor_relations=mechanism_relation_sets(donor)
    if !isempty(donor_surfaces)
        surface=only(donor_surfaces)
        new_id=isempty(parent_surfaces) ? unique_operator_id(used,"mechanism_"*surface.id) : only(parent_surfaces).id
        names[surface.id]=new_id;push!(used,new_id)
        generated=mechanism_generated_surface(surface)
        oldprefix="g2_"*surface.id;newprefix="g2_"*new_id
        removable=union(parent.parameters,parent.computed)
        for id in union(generated.parameters,generated.computed)
            startswith(id,oldprefix) || throw(ArgumentError("invalid generated surface member"))
            new=newprefix*id[length(oldprefix)+1:end]
            new in used && !(new in removable) && throw(ArgumentError("surface-generated id collides with retained graph"))
            names[id]=new;push!(used,new)
        end
    end
    for ids in (donor.stores,donor.parameters,donor.boundaries,donor.computed,donor.conserved,
                donor_relations.algebraic,donor_relations.residual,donor_relations.derived)
        for id in sort!(collect(ids))
            haskey(names,id) && continue
            new=unique_operator_id(used,"mechanism_"*id);push!(used,new);names[id]=new
        end
    end
    # Region correspondence follows the explicitly matched external stores.
    # A genuinely new internal region is copied from the donor declaration.
    regions=copy(m.regions);region_map=Dict{String,String}()
    if !isempty(parent_surfaces) && !isempty(donor_surfaces)
        a=only(parent_surfaces);b=only(donor_surfaces)
        if a.region_bounds_m==b.region_bounds_m && a.interfaces_x_m==b.interfaces_x_m &&
           length(a.region_names)==length(b.region_names)
            for (from,to) in zip(b.region_names,a.region_names);region_map[from]=to;end
        end
    end
    for (did,pid) in bindings.stores
        dr=d.stores[did].region_id;pr=m.stores[pid].region_id
        haskey(region_map,dr) && region_map[dr]!=pr && throw(ArgumentError("ambiguous mechanism region binding"))
        region_map[dr]=pr
    end
    for (old_ref,new_ref) in bindings.outputs
        oldparts=split(old_ref,":";limit=2);newparts=split(new_ref,":";limit=2)
        length(oldparts)==2 && length(newparts)==2 || continue
        oldparts[1] in ("store","temperature","rate") && newparts[1] in ("store","temperature","rate") || continue
        oldid=String(oldparts[2]);newid=String(newparts[2])
        oldid in parent.stores && newid in donor.stores || continue
        dr=d.stores[newid].region_id;pr=m.stores[oldid].region_id
        haskey(region_map,dr) && region_map[dr]!=pr && throw(ArgumentError("ambiguous mechanism output region binding"))
        region_map[dr]=pr
    end
    for id in donor.stores
        old=d.stores[id].region_id
        haskey(region_map,old) && continue
        new=unique_operator_id(used,"mechanism_"*old);push!(used,new)
        region_map[old]=new;regions[new]=rebuild_mechanism(d.regions[old],Dict(:id=>new))
    end
    for surface in donor_surfaces, old in surface.region_names
        haskey(region_map,old) && continue
        new=unique_operator_id(used,"mechanism_"*old);push!(used,new)
        region_map[old]=new;regions[new]=rebuild_mechanism(d.regions[old],Dict(:id=>new))
    end
    stores=copy(m.stores);parameters=copy(m.parameters);boundaries=copy(m.boundaries)
    conserved=copy(m.conserved_processes);computed=copy(m.computed_processes)
    algebraic=copy(m.algebraic_relations);residual=copy(m.residual_relations);derived=copy(m.derived_relations)
    for (ids,dict) in ((parent.stores,stores),(parent.parameters,parameters),
                       (parent.boundaries,boundaries),(parent.conserved,conserved),(parent.computed,computed),
                       (parent_relations.algebraic,algebraic),(parent_relations.residual,residual),(parent_relations.derived,derived))
        for id in ids; delete!(dict,id); end
    end
    for id in donor.stores
        s=d.stores[id]
        if s.initial_role=="derived"
            any(r->r.state_id==id && r.id in donor_relations.derived,values(d.derived_relations)) ||
                throw(ArgumentError("derived mechanism state $id lacks its declared construction"))
        end
        stores[names[id]]=rebuild_mechanism(s,Dict(:id=>names[id],:region_id=>region_map[s.region_id]))
    end
    for id in donor.parameters
        parameter=d.parameters[id];typ=parameter.type
        if !isempty(donor_surfaces)
            oldspace="g2_"*only(donor_surfaces).id*"_cells"
            newspace="g2_"*names[only(donor_surfaces).id]*"_cells"
            shape=typ.physical.shape
            if shape.space==oldspace
                mapped=FieldShape(shape.component_extents,newspace,shape.location,shape.spatial_extents)
                typ=TypeSpec(typ.unit,typ.shape,TypedPhysicalType(typ.physical.unit,mapped))
            end
        end
        parameters[names[id]]=rebuild_mechanism(parameter,Dict(:id=>names[id],:type=>typ))
    end
    for id in donor.boundaries
        boundaries[names[id]]=rebuild_mechanism(d.boundaries[id],Dict(:id=>names[id]))
    end
    function source(ref)
        haskey(bindings.inputs,ref) && return bindings.inputs[ref]
        ref=="time" && return ref
        part=split(ref,":";limit=2);length(part)==2 || throw(ArgumentError("invalid donor source $ref"))
        kind,id=String.(part)
        if kind in ("store","temperature","rate") && haskey(bindings.stores,id)
            return kind*":"*bindings.stores[id]
        end
        haskey(names,id) || throw(ArgumentError("donor source $ref has no mechanism binding"))
        kind*":"*names[id]
    end
    mapped_store(id)=haskey(names,id) ? names[id] : get(bindings.stores,id) do
        throw(ArgumentError("donor contribution store $id has no binding"))
    end
    output_map=Dict(old=>source(new) for (old,new) in bindings.outputs)
    function rebound_id(kind,id)
        mapped=get(output_map,kind*":"*id,kind*":"*id)
        startswith(mapped,kind*":") || throw(ArgumentError("relation $kind source changed kind"))
        mapped[length(kind)+2:end]
    end
    for relations in (algebraic,residual)
        for (id,relation) in collect(relations)
            state=rebound_id("store",relation.state_id)
            inputs=Dict(k=>get(output_map,v,v) for (k,v) in relation.inputs)
            (state==relation.state_id && inputs==relation.inputs) ||
                (relations[id]=rebuild_mechanism(relation,Dict(:state_id=>state,:inputs=>inputs)))
        end
    end
    for (id,relation) in collect(derived)
        state=rebound_id("store",relation.state_id);process=rebound_id("process",relation.source_process)
        (state==relation.state_id && process==relation.source_process) ||
            (derived[id]=rebuild_mechanism(relation,Dict(:state_id=>state,:source_process=>process)))
    end
    for (id,p) in collect(computed)
        inputs=Dict(k=>get(output_map,v,v) for (k,v) in p.inputs)
        inputs==p.inputs || (computed[id]=rebuild_mechanism(p,Dict(:inputs=>inputs)))
    end
    for (id,p) in collect(conserved)
        inputs=Dict(k=>get(output_map,v,v) for (k,v) in p.inputs)
        cs=SemanticContribution[]
        for c in p.contributions
            ref="store:"*c.store_id
            mapped=get(output_map,ref,ref)
            startswith(mapped,"store:") || throw(ArgumentError("a conserved contribution must target a store"))
            push!(cs,SemanticContribution(mapped[7:end],c.coefficient,c.coefficient_unit))
        end
        spatial=Dict{String,String}()
        for (key,value) in p.spatial_relation
            if key in ("volume_input","volume_ratio_input")
                spatial[key]=value
            elseif key in ("face_flux","divergence")
                mapped=get(output_map,"process:"*value,"process:"*value)
                startswith(mapped,"process:") || throw(ArgumentError("spatial $key must bind a computed process"))
                spatial[key]=mapped[length("process:")+1:end]
            else
                spatial[key]=get(output_map,value,value)
            end
        end
        channels=deepcopy(p.reaction_channels)
        for channel in channels, destination in get(channel,"destinations",Any[])
            haskey(destination,"boundary") && continue
            ref="store:"*String(destination["store"]);mapped=get(output_map,ref,ref)
            startswith(mapped,"store:") || throw(ArgumentError("reaction channel destination must bind a store"))
            destination["store"]=mapped[length("store:")+1:end]
        end
        (inputs==p.inputs && all(cs[i].store_id==p.contributions[i].store_id for i in eachindex(cs)) &&
         spatial==p.spatial_relation && channels==p.reaction_channels) ||
            (conserved[id]=rebuild_mechanism(p,Dict(:inputs=>inputs,:contributions=>cs,
                :spatial_relation=>spatial,:reaction_channels=>channels)))
    end
    for id in donor.computed
        p=d.computed_processes[id]
        computed[names[id]]=rebuild_mechanism(p,Dict(:id=>names[id],
            :inputs=>Dict(k=>source(v) for (k,v) in p.inputs)))
    end
    for id in donor.conserved
        p=d.conserved_processes[id]
        cs=[SemanticContribution(mapped_store(c.store_id),c.coefficient,c.coefficient_unit) for c in p.contributions]
        bid=isempty(p.boundary_id) ? "" : names[p.boundary_id]
        spatial=Dict{String,String}()
        for (key,value) in p.spatial_relation
            if key in ("volume_input","volume_ratio_input")
                # This is a local input-port name, not a semantic object ID.
                spatial[key]=value
            elseif key in ("face_flux","divergence")
                mapped=source("process:"*value)
                startswith(mapped,"process:") || throw(ArgumentError("spatial $key must bind a computed process"))
                spatial[key]=mapped[length("process:")+1:end]
            else
                spatial[key]=source(value)
            end
        end
        channels=deepcopy(p.reaction_channels)
        for channel in channels, destination in get(channel,"destinations",Any[])
            if haskey(destination,"boundary")
                destination["boundary"]=names[String(destination["boundary"])]
            else
                destination["store"]=mapped_store(String(destination["store"]))
            end
        end
        conserved[names[id]]=rebuild_mechanism(p,Dict(:id=>names[id],:inputs=>Dict(k=>source(v) for (k,v) in p.inputs),
            :contributions=>cs,:boundary_id=>bid,:spatial_relation=>spatial,:reaction_channels=>channels))
    end
    for (ids,source_relations,target_relations) in ((donor_relations.algebraic,d.algebraic_relations,algebraic),
                                                      (donor_relations.residual,d.residual_relations,residual))
        for id in ids
            relation=source_relations[id]
            target_relations[names[id]]=rebuild_mechanism(relation,Dict(:id=>names[id],
                :state_id=>names[relation.state_id],:inputs=>Dict(k=>source(v) for (k,v) in relation.inputs)))
        end
    end
    for id in donor_relations.derived
        relation=d.derived_relations[id]
        derived[names[id]]=rebuild_mechanism(relation,Dict(:id=>names[id],
            :state_id=>names[relation.state_id],:source_process=>names[relation.source_process]))
    end
    constraint_names=Dict{String,String}()
    constraints=copy(m.constraints)
    donor_constraints=Dict(c.id=>c for c in d.constraints)
    for (old_id,donor_id) in bindings.constraints
        position=findfirst(c->c.id==old_id,constraints)
        position===nothing && throw(ArgumentError("parent constraint $old_id disappeared"))
        old=constraints[position];new=donor_constraints[donor_id]
        haskey(names,new.process_id) || throw(ArgumentError("donor constraint source is not a mechanism member"))
        constraints[position]=rebuild_mechanism(old,Dict(:process_id=>names[new.process_id]))
        constraint_names[donor_id]=old_id
    end
    task=deepcopy(m.physical_task)
    donor_task=d.physical_task
    for observed in values(get(task,"physical_observations",Dict()))
        haskey(observed,"source") || continue
        ref=String(observed["source"])
        observed["source"]=get(output_map,ref,ref)
        if haskey(observed,"cell_integral_parameter")
            measure="parameter:"*String(observed["cell_integral_parameter"])
            mapped=get(output_map,measure,measure)
            startswith(mapped,"parameter:") || throw(ArgumentError("physical observation measure must remain a parameter"))
            observed["cell_integral_parameter"]=mapped[length("parameter:")+1:end]
        end
    end
    function contribution_list!(dest,src,key)
        haskey(dest,key) || !haskey(src,key) || throw(ArgumentError("donor requires missing account $key"))
        haskey(dest,key) || return
        rows=String[]
        for old in String.(dest[key])
            parts=split(old,":";limit=2);length(parts)==2 || throw(ArgumentError("invalid contribution account"))
            String(parts[1]) in parent.conserved && continue
            mapped=get(output_map,"store:"*String(parts[2]),"store:"*String(parts[2]))
            startswith(mapped,"store:") || throw(ArgumentError("account contribution must target a store"))
            push!(rows,String(parts[1])*":"*mapped[7:end])
        end
        for row in get(src,key,String[])
            parts=split(String(row),":";limit=2);length(parts)==2 || throw(ArgumentError("invalid contribution account"))
            String(parts[1]) in donor.conserved || continue
            push!(rows,names[String(parts[1])]*":"*mapped_store(String(parts[2])))
        end
        dest[key]=unique(rows)
    end
    ec=get(task,"system_energy_contract",nothing);dec=get(donor_task,"system_energy_contract",nothing)
    ec isa AbstractDict && dec isa AbstractDict || throw(ArgumentError("mechanism edit needs both energy contracts"))
    replaced_boundaries=filter(kv->first(kv) in parent.boundaries,bindings.boundaries)
    boundary_names=Dict(old=>names[new] for (old,new) in replaced_boundaries)
    for (old,new) in replaced_boundaries, key in ("boundary_categories","boundary_uses")
        a=get(get(task,key,Dict()),old,nothing)
        b=get(get(donor_task,key,Dict()),new,nothing)
        a==b || throw(ArgumentError("mechanism boundary $old changes its $key contract"))
    end
    gain=get(ec,"engineering_gain",Dict())
    for key in ("delivered_drive_inputs","conditioned_fuel_enthalpy_inputs","thermal_outputs",
                "auxiliary_inputs","gross_electric_outputs","recirculating_inputs")
        haskey(gain,key) || continue
        gain[key]=[get(boundary_names,id,id) for id in String.(gain[key])]
    end
    meters=get(task,"ledger_uncertainty",Dict());donor_meters=get(donor_task,"ledger_uncertainty",Dict())
    for (old,new) in replaced_boundaries, direction in ("input","output")
        prior="$direction:$old";next="$direction:$(names[new])";measurement="$direction:$new"
        haskey(meters,prior) || continue
        haskey(donor_meters,measurement) || throw(ArgumentError("replacement boundary $new lacks meter uncertainty for $direction"))
        pop!(meters,prior)
        meters[next]=deepcopy(donor_meters[measurement])
    end
    contribution_list!(ec,dec,"required_contributions")
    if haskey(ec,"release_processes") || haskey(dec,"release_processes")
        retained=filter(id->!(id in parent.conserved),String.(get(ec,"release_processes",String[])))
        inserted=[names[String(id)] for id in get(dec,"release_processes",String[]) if String(id) in donor.conserved]
        ec["release_processes"]=unique(vcat(retained,inserted))
    end
    owners=get(ec,"inventory_owners",Dict()); donor_owners=get(dec,"inventory_owners",Dict())
    for id in parent.stores;pop!(owners,id,nothing);end
    for id in donor.stores
        haskey(donor_owners,id) || continue
        label=donor_owners[id]
        owners[names[id]]=label==id ? names[id] : label
    end
    ec["inventory_owners"]=owners
    contribution_list!(task,donor_task,"required_material_contributions")
    # A retained consumer can identify the same cell inventory on both sides
    # even when its volume measure is used only by the accounting contract.
    # Reuse that explicit measure without copying or renaming a fixed service.
    function cell_measure_source(store_id, parameter_id)
        ref="parameter:"*parameter_id
        (haskey(bindings.inputs,ref) || haskey(names,parameter_id)) && return source(ref)
        measures=get(m.physical_task,"cell_volume_measures",Dict())
        candidates=Set{String}()
        for (old,new) in bindings.outputs
            new=="store:"*store_id && startswith(old,"store:") || continue
            parent_id=old[7:end]
            parent_id in parent.stores || continue
            measure=get(measures,parent_id,nothing)
            measure isa AbstractString && haskey(m.parameters,measure) && !(measure in parent.parameters) || continue
            push!(candidates,String(measure))
        end
        length(candidates)==1 || throw(ArgumentError("donor cell measure $parameter_id has no unique retained binding"))
        retained=only(candidates)
        a=m.parameters[retained];b=d.parameters[parameter_id]
        a.type.unit==b.type.unit && a.type.physical.shape==b.type.physical.shape && a.value==b.value ||
            throw(ArgumentError("donor cell measure $parameter_id differs from retained geometry"))
        "parameter:"*retained
    end
    # Preserve the actual mesh measures and oriented-face accounting attached
    # to moved spatial inventories/processes, including their geometry sources.
    for (key,oldids,newids) in (("cell_volume_measures",parent.stores,donor.stores),
                                ("spatial_face_accounts",parent.conserved,donor.conserved))
        table=get(task,key,Dict{String,Any}()); donor_table=get(donor_task,key,Dict())
        for id in oldids; pop!(table,id,nothing); end
        for id in newids
            haskey(donor_table,id) || continue
            entry=deepcopy(donor_table[id])
            if key=="cell_volume_measures"
                if entry isa AbstractString
                    mapped=cell_measure_source(id,String(entry))
                    startswith(mapped,"parameter:") || throw(ArgumentError("mesh measure requires a parameter"))
                    entry=mapped[length("parameter:")+1:end]
                elseif entry isa AbstractDict
                    for field in ("coordinates_parameter","connectivity_parameter","region_ids_parameter")
                        haskey(entry,field) || continue
                        mapped=source("parameter:"*String(entry[field]))
                        startswith(mapped,"parameter:") || throw(ArgumentError("mesh measure requires a parameter"))
                        entry[field]=mapped[length("parameter:")+1:end]
                    end
                else
                    throw(ArgumentError("cell volume measure must be a parameter or mesh declaration"))
                end
            elseif haskey(entry,"boundary_id")
                boundary=String(entry["boundary_id"])
                if haskey(names,boundary)
                    entry["boundary_id"]=names[boundary]
                else
                    uses=get(task,"boundary_uses",Dict())
                    haskey(uses,boundary) || throw(ArgumentError("spatial face account needs a declared external boundary"))
                end
            end
            table[names[id]]=entry
        end
        isempty(table) || (task[key]=table)
    end
    if haskey(task,"material_inventories")
        ids=filter(id->!(id in parent.stores),String.(task["material_inventories"]))
        append!(ids,[names[String(id)] for id in get(donor_task,"material_inventories",String[]) if String(id) in donor.stores])
        task["material_inventories"]=unique(ids)
    end
    energy_boundaries=Set(p.boundary_id for p in values(d.conserved_processes)
        if !isempty(p.boundary_id) && (p.balance_kind=="reaction" ||
            any(c->d.stores[c.store_id].quantity in ("energy","energy_density"),p.contributions)))
    for key in ("boundary_categories","boundary_uses")
        table=get(task,key,Dict{String,Any}());source_table=get(donor_task,key,Dict())
        for id in parent.boundaries;pop!(table,id,nothing);end
        for id in donor.boundaries
            key=="boundary_uses" && !(id in energy_boundaries) && continue
            haskey(source_table,id) || throw(ArgumentError("donor boundary $id lacks $key"))
            table[names[id]]=source_table[id]
        end
        task[key]=table
    end
    absent=get(task,"absent_boundary_categories",nothing)
    if absent isa AbstractDict
        for id in donor.boundaries
            category=String(task["boundary_categories"][names[id]])
            pop!(absent,category,nothing)
        end
    end
    for key in ("legacy_selected_closures","legacy_runtime_guards")
        table=get(task,key,Dict{String,Any}());source_table=get(donor_task,key,Dict())
        for id in parent.conserved;pop!(table,id,nothing);end
        for id in donor.conserved
            haskey(source_table,id) || continue
            value=deepcopy(source_table[id])
            if key=="legacy_runtime_guards"
                value["process_id"]=names[id]
                for prefix in ("from","to")
                    skey=prefix*"_store";sid=String(get(value,skey,""));isempty(sid) && continue
                    mapped=mapped_store(sid);value[skey]=mapped
                    if haskey(value,prefix*"_capacity") && stores[mapped].thermal
                        value[prefix*"_capacity"]=stores[mapped].heat_capacity
                    end
                end
            end
            table[names[id]]=value
        end
        task[key]=table
    end
    if !isempty(bindings.constraints)
        diagnostic_units=get(task,"constraint_diagnostic_units",Dict{String,Any}())
        donor_units=get(donor_task,"constraint_diagnostic_units",Dict())
        for (old_id,donor_id) in bindings.constraints
            old=only(filter(c->c.id==old_id,m.constraints));new=donor_constraints[donor_id]
            new.diagnostic=="value" && continue
            source_units=get(donor_units,new.process_id,nothing)
            source_units isa AbstractDict && haskey(source_units,new.diagnostic) ||
                throw(ArgumentError("donor constraint lacks its diagnostic unit contract"))
            dest=get!(diagnostic_units,names[new.process_id],Dict{String,Any}())
            dest[new.diagnostic]=source_units[new.diagnostic]
            if !any(c->c.process_id==old.process_id,constraints)
                pop!(diagnostic_units,old.process_id,nothing)
            end
        end
        task["constraint_diagnostic_units"]=diagnostic_units
    end
    closures=copy(m.closures)
    selected=get(donor_task,"legacy_selected_closures",Dict())
    for id in donor.conserved
        haskey(selected,id) || continue
        closure=only(filter(c->c.id==selected[id],d.closures))
        any(c->c.id==closure.id,closures) && throw(ArgumentError("donor local closure id collides with parent"))
        push!(closures,closure)
    end
    # Limitations are retained conservatively; they are not numerical inputs.
    previous=get(task,"missing_physics",String[])
    task["missing_physics"]=unique(vcat(
        ["Parent task before mechanism replacement; applicability to child must be checked: "*String(x) for x in previous],
        String.(get(donor_task,"missing_physics",String[]))))
    task["scope"]="Mechanism-edited task with retained external system and inserted declared mechanism; resource and physical limits are recorded in the input and missing_physics."
    if haskey(donor_task,"required_material_contributions_basis")
        task["required_material_contributions_basis"]="Retained external material accounts plus inserted mechanism: "*
            String(donor_task["required_material_contributions_basis"])
    end
    removed=union(parent.stores,parent.parameters,parent.boundaries,parent.conserved,parent.computed,
                  parent_relations.algebraic,parent_relations.residual,parent_relations.derived)
    function stale_reference(value,path)
        if value isa AbstractDict
            for (key,item) in value
                path!="physical_task.physical_observations" && String(key) in removed &&
                    throw(ArgumentError("unrebound task reference $path.$key"))
                stale_reference(item,path*"."*String(key))
            end
        elseif value isa AbstractVector
            foreach(item->stale_reference(item,path),value)
        elseif value isa AbstractString
            # Structured semantic references and contribution pairs are
            # exact tokens; prose is retained as documented context above.
            tokens=split(String(value),':')
            any(token->String(token) in removed,tokens) &&
                throw(ArgumentError("unrebound task reference at $path: $value"))
        end
    end
    stale_reference(task,"physical_task")
    surface_sources=SemanticSurfaceSource[]
    for surface in m.surface_sources
        surface in parent_surfaces && continue
        currents=String[]
        for old in surface.current_states
            mapped=get(output_map,"store:"*old,"store:"*old)
            startswith(mapped,"store:") || throw(ArgumentError("G2 current must remain a declared state"))
            push!(currents,mapped[7:end])
        end
        if currents!=surface.current_states
            length(unique(currents))==length(currents) || throw(ArgumentError("G2 current bindings must be distinct"))
            energy_id=surface.initial_magnetic_energy_store
            if !isempty(energy_id)
                haskey(stores,energy_id) || throw(ArgumentError("G2 magnetic inventory is missing"))
                energy=stores[energy_id]
                energy.initial_role=="constructed" || throw(ArgumentError("G2 magnetic initial inventory must be constructed"))
                currents_A=Float64[]
                for id in currents
                    s=stores[id];_compatible(s.type,TypeSpec("A",:scalar)) || throw(DimensionMismatch("G2 current must have current units"))
                    push!(currents_A,Float64(s.initial_value)*unit_conversion_factor(s.type.physical.unit,parse_si_unit("A")))
                end
                inductance=Matrix{Float64}(undef,length(currents),length(currents))
                for i in eachindex(currents),j in eachindex(currents)
                    key="g2_"*surface.id*"_L_$(i)_$(j)"
                    haskey(m.parameters,key) || throw(ArgumentError("G2 source lacks declared inductance $key"))
                    inductance[i,j]=Float64(m.parameters[key].value)*unit_conversion_factor(m.parameters[key].type.physical.unit,parse_si_unit("H"))
                end
                # Use the same symmetric inductance construction as the G2
                # source lowering, including its numerical symmetrization.
                physical_L=Symmetric((inductance+transpose(inductance))/2)
                energy_J=0.5*dot(currents_A,physical_L*currents_A)
                isfinite(energy_J) && energy_J>0 || throw(ArgumentError("G2 constructed magnetic energy is invalid"))
                value=energy_J/unit_conversion_factor(energy.type.physical.unit,parse_si_unit("J"))
                stores[energy_id]=rebuild_mechanism(energy,Dict(:initial_value=>value))
            end
            push!(surface_sources,rebuild_mechanism(surface,Dict(:current_states=>currents)))
        else
            push!(surface_sources,surface)
        end
    end
    for surface in donor_surfaces
        currents=[mapped_store(id) for id in surface.current_states]
        length(unique(currents))==length(currents) || throw(ArgumentError("G2 current bindings must be distinct"))
        energy=isempty(surface.initial_magnetic_energy_store) ? "" : mapped_store(surface.initial_magnetic_energy_store)
        if !isempty(energy)
            store=stores[energy]
            store.initial_role=="constructed" && _compatible(store.type,TypeSpec("J",:scalar)) ||
                throw(ArgumentError("G2 magnetic initial inventory must be constructed energy"))
            currents_A=Float64[]
            for id in currents
                current=stores[id];_compatible(current.type,TypeSpec("A",:scalar)) ||
                    throw(DimensionMismatch("G2 current must have current units"))
                push!(currents_A,Float64(current.initial_value)*
                    unit_conversion_factor(current.type.physical.unit,parse_si_unit("A")))
            end
            inductance=Matrix{Float64}(undef,length(currents),length(currents))
            for i in eachindex(currents),j in eachindex(currents)
                key="g2_"*surface.id*"_L_$(i)_$(j)";parameter=d.parameters[key]
                inductance[i,j]=Float64(parameter.value)*unit_conversion_factor(parameter.type.physical.unit,parse_si_unit("H"))
            end
            physical_L=Symmetric((inductance+transpose(inductance))/2)
            energy_J=0.5*dot(currents_A,physical_L*currents_A)
            isfinite(energy_J) && energy_J>0 || throw(ArgumentError("G2 constructed magnetic energy is invalid"))
            value=energy_J/unit_conversion_factor(store.type.physical.unit,parse_si_unit("J"))
            stores[energy]=rebuild_mechanism(store,Dict(:initial_value=>value))
        end
        push!(surface_sources,rebuild_mechanism(surface,Dict(:id=>names[surface.id],:current_states=>currents,
            :initial_magnetic_energy_store=>energy,:region_names=>[region_map[id] for id in surface.region_names])))
    end
    child=SemanticModel(m.model_id,child_id,m.candidate_name,m.format_version,regions,stores,boundaries,
        m.processes,closures,m.declared_g3,constraints,parameters,conserved,algebraic,computed,
        residual,derived,task,surface_sources)
    (model=child,names=names,bindings=bindings,region_map=region_map,constraint_names=constraint_names)
end
