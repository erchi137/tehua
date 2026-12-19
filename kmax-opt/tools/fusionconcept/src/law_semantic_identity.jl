"""Direct, bounded structural comparison of pre-discretization semantic inputs.

This compares declarations and their labeled physical references modulo object
IDs and declaration order. It is not an e-graph, output-based equivalence or a
hash admission key. A bounded search that cannot decide returns `unknown`.
"""
const _SEM_ID_GROUPS=("regions","stores","boundaries","parameters","computed_processes",
    "conserved_processes","algebraic_relations","residual_relations","derived_relations",
    "processes","closures","constraints","drivers","sensors","controls","reactions")
const _SEM_REF_GROUPS=Dict("store"=>"stores","temperature"=>"stores","rate"=>"stores",
    "process"=>"computed_processes","parameter"=>"parameters")
const _SEM_DIRECT_REFS=Dict("region_id"=>"regions","store"=>"stores","state"=>"stores",
    "boundary_id"=>"boundaries","current_states"=>"stores","region_names"=>"regions",
    "initial_magnetic_energy_store"=>"stores","current_state"=>"stores",
    "surface_component"=>"__surface_components","space"=>"__spaces")

_sem_identity_dimension(unit::AbstractString)=Tuple(parse_si_unit(unit).dimension.exponents)
function _sem_identity_scale(value,scale)
    value isa Real && !(value isa Bool) && return Float64(value)*scale
    value isa AbstractVector && return [_sem_identity_scale(v,scale) for v in value]
    throw(ArgumentError("identity physical quantity has unsupported payload"))
end

function _sem_identity_units(value)
    value isa AbstractVector && return [_sem_identity_units(v) for v in value]
    value isa AbstractDict || return value
    out=Dict{String,Any}(String(k)=>_sem_identity_units(v) for (k,v) in value)
    if haskey(value,"unit") && value["unit"] isa AbstractString
        unit=parse_si_unit(String(value["unit"]));out["unit"]=_sem_identity_dimension(String(value["unit"]))
        for name in ("value","initial_value","lower_bound","upper_bound","coefficient","threshold")
            haskey(value,name) && (out[name]=_sem_identity_scale(value[name],unit.scale))
        end
        if haskey(value,"domain")
            for name in ("lower","upper")
                haskey(value["domain"],name) && (out["domain"][name]=_sem_identity_scale(value["domain"][name],unit.scale))
            end
        end
    end
    if haskey(value,"heat_capacity")
        unit=String(get(value,"heat_capacity_unit","J/K"));parsed=parse_si_unit(unit)
        out["heat_capacity"]=_sem_identity_scale(value["heat_capacity"],parsed.scale)
        out["heat_capacity_unit"]=_sem_identity_dimension(unit)
    end
    out
end

function _sem_identity_expression(entry::AbstractDict)
    haskey(entry,"expression") || return deepcopy(entry)
    object=deepcopy(entry);expr=object["expression"];nodes=expr["nodes"];bindings=object["inputs"]
    visiting=Set{String}()
    function expand(id::String)
        haskey(nodes,id) || throw(ArgumentError("identity expression has missing AST node"))
        id in visiting && throw(ArgumentError("identity expression has AST cycle"))
        push!(visiting,id);node=nodes[id];args=Any[]
        for rawarg in get(node,"args",String[])
            arg=String(rawarg)
            if startswith(arg,"\$")
                port=arg[2:end];haskey(bindings,port) || throw(ArgumentError("identity expression has missing binding"))
                push!(args,Dict("bound_source"=>bindings[port]))
            else
                push!(args,expand(arg))
            end
        end
        delete!(visiting,id)
        Dict("op"=>String(node["op"]),"unit"=>_sem_identity_dimension(String(node["unit"])),"shape"=>String(node["shape"]),
             "factor"=>Float64(get(node,"factor",1.0)),"exponent"=>Int(get(node,"exponent",1)),"args"=>args)
    end
    object["expression"]=expand(String(expr["root"]))
    delete!(object,"inputs")
    object
end

function _sem_identity_graph(identity::AbstractDict)
    sem=deepcopy(identity["semantic"]);idgroups=Dict{String,String}();objects=Dict{String,Any}()
    for group in _SEM_ID_GROUPS
        entries=pop!(sem,group,Any[])
        entries isa AbstractVector || throw(ArgumentError("semantic $group is not an array"))
        # Engineering thresholds describe the evaluation task, not a change
        # to physical equations or geometry. Older identity records may have
        # stored them in the design; normalize them away for design matching.
        group=="constraints" && continue
        for entry in entries
            entry isa AbstractDict && haskey(entry,"id") || throw(ArgumentError("semantic identity object requires an id"))
            # Older R3 records placed classification annotations in design
            # identity. Their physics stays comparable; evaluation identity
            # remains unknown if those annotations were not separately saved.
            group=="stores" && pop!(entry,"account_class",nothing)
            group=="conserved_processes" && pop!(entry,"account_role",nothing)
            id=String(entry["id"]);haskey(idgroups,id) && throw(ArgumentError("duplicate semantic id in identity graph"))
            idgroups[id]=group;objects[id]=_sem_identity_units(_sem_identity_expression(entry))
        end
    end
    g2=get(sem,"g2_surface",nothing)
    g2 isa AbstractDict || throw(ArgumentError("surface design is absent from semantic identity"))
    source_id=String(g2["id"]);g2["id"]="<source>"
    physical=g2["design"];currents=String.(pop!(physical,"current_states"))
    kind=String(get(physical,"kind","revolved_polyline"))
    if kind=="composite"
        components=pop!(physical,"components")
        pop!(physical,"wire_radius_m",nothing)
    else
        component=Dict{String,Any}()
        for key in ("kind","profile_rz_m","closed","polygon_xy_m","z_knots_m","center_m","wire_radius_m","potential_basis")
            haskey(physical,key) && (component[key]=pop!(physical,key))
        end
        components=[component]
    end
    physical["kind"]="surface_collection";physical["component_count"]=length(components)
    modes=String[];offset=0
    for (i,entry) in enumerate(components)
        component=deepcopy(entry);pop!(component,"id",nothing)
        basis=_r3_rows(pop!(component,"potential_basis"),"identity basis")
        component_id="@surface_component:"*string(i)
        idgroups[component_id]="__surface_components"
        objects[component_id]=Dict("id"=>component_id,"geometry"=>component)
        for j in axes(basis,2)
            offset+=1;offset<=length(currents) || throw(ArgumentError("surface identity lacks a current binding"))
            mode_id="@surface_mode:"*string(offset);push!(modes,mode_id)
            idgroups[mode_id]="__surface_modes"
            objects[mode_id]=Dict("id"=>mode_id,"surface_component"=>component_id,
                "current_state"=>currents[offset],"potential_coefficients"=>collect(basis[:,j]))
        end
    end
    offset==length(currents) || throw(ArgumentError("surface identity has extra current bindings"))
    physical["mode_count"]=offset
    spaces=Set{String}()
    function collect_spaces(value)
        if value isa AbstractDict
            for (k,v) in value
                String(k)=="space" && v isa AbstractString && !isempty(v) && push!(spaces,String(v))
                collect_spaces(v)
            end
        elseif value isa AbstractVector
            foreach(collect_spaces,value)
        end
    end
    collect_spaces(sem);foreach(collect_spaces,values(objects))
    for space in spaces
        id="@space:"*space;idgroups[id]="__spaces";objects[id]=Dict("id"=>id)
    end
    root="__ROOT__";idgroups[root]="root";objects[root]=sem
    function ref_group(target)
        target==root && return "root"
        get(idgroups,target,"")
    end
    function tagged_reference(value::String,key::String)
        if occursin(":",value)
            prefix,target=split(value,":";limit=2)
            if haskey(_SEM_REF_GROUPS,prefix)
                expected=_SEM_REF_GROUPS[prefix]
                if prefix=="parameter" && startswith(target,"g2_"*source_id*"_")
                    suffix=target[length("g2_"*source_id*"_")+1:end]
                    return (root,"generated_parameter:"*suffix)
                end
                haskey(idgroups,target) && idgroups[target]==expected ||
                    throw(ArgumentError("unresolved or mistyped semantic reference $value"))
                return (target,prefix)
            end
        end
        if haskey(_SEM_DIRECT_REFS,key) && !isempty(value)
            expected=_SEM_DIRECT_REFS[key]
            target=key=="space" ? "@space:"*value : value
            haskey(idgroups,target) && idgroups[target]==expected ||
                throw(ArgumentError("unresolved or mistyped semantic $key reference $value"))
            return (target,key)
        end
        nothing
    end
    function build_node(object,id)
        edges=Tuple{String,String}[]
        function stripvalue(value,path::String,key::String;skip_id=false)
            if value isa AbstractDict
                out=Dict{String,Any}()
                for (rawk,v) in value
                    k=String(rawk)
                    skip_id && k=="id" && continue
                    out[k]=stripvalue(v,isempty(path) ? k : path*"/"*k,k;skip_id=false)
                end
                return out
            elseif value isa AbstractVector
                if key=="contributions"
                    # Contribution ordering is not physical. Target edges carry
                    # the coefficient/unit label; multiplicity is preserved.
                    entries=Any[]
                    for contribution in value
                        contribution isa AbstractDict || throw(ArgumentError("identity contribution must be a table"))
                        label=repr((get(contribution,"coefficient",nothing),get(contribution,"unit",nothing)))
                        push!(entries,stripvalue(contribution,path*"/item:"*label,"item"))
                    end
                    sort!(entries;by=repr);return entries
                end
                return [stripvalue(v,path*"/"*string(i),key) for (i,v) in enumerate(value)]
            elseif value isa AbstractString
                generated_prefix="parameter:g2_"*source_id*"_"
                if startswith(value,generated_prefix)
                    suffix=String(value[length(generated_prefix)+1:end])
                    matrix_match=match(r"^(inverse_L|L)_(\d+)_(\d+)$",suffix)
                    basis_match=match(r"^(field_basis|induced_basis)_(\d+)$",suffix)
                    if matrix_match!==nothing
                        i=parse(Int,matrix_match.captures[2]);j=parse(Int,matrix_match.captures[3])
                        1<=i<=length(modes) && 1<=j<=length(modes) || throw(ArgumentError("generated matrix references missing source mode"))
                        kind=String(matrix_match.captures[1]);push!(edges,(path*"/matrix:"*kind*":row",modes[i]));push!(edges,(path*"/matrix:"*kind*":column",modes[j]))
                        return "<generated_matrix:"*kind*">"
                    elseif basis_match!==nothing
                        i=parse(Int,basis_match.captures[2]);1<=i<=length(modes) || throw(ArgumentError("generated field references missing source mode"))
                        kind=String(basis_match.captures[1]);push!(edges,(path*"/basis:"*kind,modes[i]));return "<generated_basis:"*kind*">"
                    end
                end
                ref=tagged_reference(String(value),key)
                if ref!==nothing
                    target,kind=ref
                    push!(edges,(path*"/"*kind,target))
                    return "<reference:"*kind*":"*ref_group(target)*">"
                end
                return String(value)
            end
            value
        end
        clean=stripvalue(object,"","";skip_id=(id!=root))
        signatures=sort!([(label,ref_group(target)) for (label,target) in edges])
        (group=idgroups[id],attributes=clean,edges=edges,signatures=signatures)
    end
    Dict(id=>build_node(obj,id) for (id,obj) in objects)
end

"""Compare two design identity records without treating labels as new physics.

Returns `same`, `different`, or `unknown` when the bounded direct graph search
cannot decide. It compares candidate-declared inputs and equations, not model
validity or numerical outputs. Local AST names are removed by expanding the
declared roots and bindings; no algebraic equivalence rewrites are applied.
"""
function semantic_design_relation(a::AbstractDict,b::AbstractDict;max_visits::Integer=100000)
    max_visits>0 || throw(ArgumentError("max_visits must be positive"))
    A=try _sem_identity_graph(a) catch err; (is_physical_input_error(err) || err isa KeyError) || rethrow(); return (status="unknown",reason="unsupported or unresolved first design reference",visits=0) end
    B=try _sem_identity_graph(b) catch err; (is_physical_input_error(err) || err isa KeyError) || rethrow(); return (status="unknown",reason="unsupported or unresolved second design reference",visits=0) end
    length(A)==length(B) || return (status="different",reason="different semantic object count",visits=0)
    root="__ROOT__"
    function compatible(u,v)
        A[u].group==B[v].group && A[u].attributes==B[v].attributes && A[u].signatures==B[v].signatures
    end
    compatible(root,root) || return (status="different",reason="different physical source or root semantics",visits=0)
    choices=Dict(u=>[v for v in keys(B) if compatible(u,v)] for u in keys(A))
    any(isempty,values(choices)) && return (status="different",reason="different physical declarations",visits=0)
    forward=Dict(root=>root);reverse=Dict(root=>root);visits=Ref(0);exhausted=Ref(false)
    function mapped_edges_match()
        for (u,v) in forward
            left=sort!([(label,forward[target]) for (label,target) in A[u].edges if haskey(forward,target)])
            right=sort!([(label,target) for (label,target) in B[v].edges if haskey(reverse,target)])
            left==right || return false
        end
        true
    end
    function search()
        length(forward)==length(A) && return true
        remaining=[u for u in keys(A) if !haskey(forward,u)]
        sort!(remaining;by=u->(count(v->!haskey(reverse,v),choices[u]),-length(A[u].edges),u))
        u=first(remaining)
        for v in sort!(copy(choices[u]))
            haskey(reverse,v) && continue
            visits[]+=1
            if visits[]>max_visits
                exhausted[]=true;return false
            end
            forward[u]=v;reverse[v]=u
            if mapped_edges_match() && search();return true;end
            delete!(forward,u);delete!(reverse,v)
            exhausted[] && return false
        end
        false
    end
    mapped_edges_match() || return (status="different",reason="different physical connections",visits=0)
    same=search()
    same ? (status="same",reason="direct labeled structural correspondence",visits=visits[],mapping=copy(forward)) :
        exhausted[] ? (status="unknown",reason="bounded structural search exhausted",visits=visits[]) :
        (status="different",reason="no semantic structural correspondence",visits=visits[])
end

function semantic_evaluation_relation(a,b;max_visits::Integer=100000)
    design=semantic_design_relation(a.design,b.design;max_visits)
    design.status=="different" && return (status="different",reason="different physical design",visits=design.visits)
    design.status=="unknown" && return (status="unknown",reason=design.reason,visits=design.visits)
    aa=deepcopy(a.evaluation);bb=deepcopy(b.evaluation);pop!(aa,"design",nothing);pop!(bb,"design",nothing)
    # Evaluation contracts can refer to the same renamed physical objects.
    # Rewrite declared references through the verified semantic correspondence;
    # arbitrary prose is not treated as an identifier.
    function rewrite(value,key="")
        if value isa AbstractDict
            return Dict(String(k)=>rewrite(v,String(k)) for (k,v) in value)
        elseif value isa AbstractVector
            return [rewrite(v,key) for v in value]
        elseif value isa AbstractString
            text=String(value)
            direct=endswith(key,"_parameter") || endswith(key,"_store") || endswith(key,"_process") ||
                key in ("state","state_id","store_id","process_id","relation_id","region_id","boundary_id","current_states","region_names")
            direct && haskey(design.mapping,text) && return design.mapping[text]
            if occursin(":",text)
                prefix,target=split(text,":";limit=2)
                prefix in keys(_SEM_REF_GROUPS) && haskey(design.mapping,target) && return prefix*":"*design.mapping[target]
            end
            return text
        end
        value
    end
    aa=Dict{String,Any}(String(k)=>v for (k,v) in rewrite(aa))
    bb=Dict{String,Any}(String(k)=>v for (k,v) in bb)
    # Older identity records kept engineering constraints inside the design.
    # Recover that declared content for evaluation comparison without treating
    # it as a new physical design.
    if !haskey(aa,"engineering_constraints")
        aa["engineering_constraints"]=rewrite(get(get(a.design,"semantic",Dict{String,Any}()),"constraints",Any[]))
    end
    if !haskey(bb,"engineering_constraints")
        bb["engineering_constraints"]=get(get(b.design,"semantic",Dict{String,Any}()),"constraints",Any[])
    end
    function sort_selections(value,key="")
        if value isa AbstractDict
            return Dict(String(k)=>sort_selections(v,String(k)) for (k,v) in value)
        elseif value isa AbstractVector
            items=[sort_selections(v,key) for v in value]
            key in ("selected_models","store_roles","process_roles","states","rows","engineering_constraints") && sort!(items;by=repr)
            return items
        end
        value
    end
    aa=sort_selections(aa);bb=sort_selections(bb)
    for key in ("discretization","physical_task","engineering_constraints")
        get(aa,key,nothing)==get(bb,key,nothing) || return (status="different",reason="same design but different $key",visits=design.visits)
    end
    roles_a=get(aa,"accounting_annotations",nothing);roles_b=get(bb,"accounting_annotations",nothing)
    function unclassified(roles)
        roles isa AbstractDict || return true
        any(v->get(v,"account_class","unclassified")=="unclassified",get(roles,"store_roles",Any[])) ||
        any(v->get(v,"account_role","unclassified")=="unclassified",get(roles,"process_roles",Any[]))
    end
    (unclassified(roles_a) || unclassified(roles_b)) && return (status="unknown",reason="accounting annotations are incomplete",visits=design.visits)
    roles_a==roles_b || return (status="different",reason="same design but different accounting annotations",visits=design.visits)
    ta=get(aa,"numerical_task",Dict{String,Any}());tb=get(bb,"numerical_task",Dict{String,Any}())
    required=("model","solver","dt_s","steps","tolerance","trajectory_tolerance",
              "max_iterations","linear_solver","initialization_solver","start_time_s","initial_conditions","effective_scales")
    all(k->haskey(ta,k)&&haskey(tb,k),required) || return (status="unknown",reason="model or numerical task identity is incomplete",visits=design.visits)
    function complete_model(model,design_identity)
        model isa AbstractDict && get(model,"schema","")=="selected_models_v2" || return false
        counts=get(model,"counts",nothing); items=get(model,"selected_models",nothing)
        counts isa AbstractDict && items isa AbstractVector || return false
        groups=("computed_processes","processes","algebraic_relations","residual_relations")
        all(g->haskey(counts,g) && counts[g] isa Integer && counts[g]>=0 &&
            count(x->x isa AbstractDict && get(x,"kind","")==g,items)==counts[g],groups) || return false
        length(items)==sum(counts[g] for g in groups) || return false
        for item in items
            get(item,"selection","") in ("typed_expression","registered_closure") || return false
            idkey=item["kind"] in ("algebraic_relations","residual_relations") ? "relation_id" : "process_id"
            get(item,idkey,"") isa AbstractString && !isempty(item[idkey]) || return false
            if item["selection"]=="registered_closure"
                all(k->get(item,k,"") isa AbstractString && !isempty(item[k]),
                    ("closure_id","formula","category","fidelity","source")) || return false
            elseif item["kind"] in ("algebraic_relations","residual_relations")
                return false
            end
        end
        sem=get(design_identity,"semantic",Dict{String,Any}())
        for (group,design_group) in (("computed_processes","computed_processes"),
            ("processes","conserved_processes"),("algebraic_relations","algebraic_relations"),
            ("residual_relations","residual_relations"))
            idkey=group in ("algebraic_relations","residual_relations") ? "relation_id" : "process_id"
            ids=[item[idkey] for item in items if item["kind"]==group]
            length(ids)==length(unique(ids)) || return false
            all(x->get(x,"id",nothing) in ids,get(sem,design_group,Any[])) || return false
        end
        !isempty(String(get(model,"surface_kernel","")))
    end
    function complete_scales(task,design_identity)
        scales=task["effective_scales"]
        scales isa AbstractDict && get(scales,"schema","")=="solver_scales_v1" || return false
        steps=get(scales,"steps",nothing); init=get(scales,"initialization",nothing)
        steps isa AbstractVector && task["steps"] isa Integer && length(steps)==task["steps"] || return false
        function valid_snapshot(x)
            x isa AbstractDict || return false
            states=get(x,"states",nothing); rows=get(x,"rows",nothing)
            states isa AbstractVector && !isempty(states) && rows isa AbstractVector && !isempty(rows) || return false
            function values_valid(v)
                v isa AbstractVector && !isempty(v) && all(n->n isa Real && !(n isa Bool) && isfinite(n) && n>0,v)
            end
            all(e->e isa AbstractDict && get(e,"state_id","") isa AbstractString && !isempty(e["state_id"]) &&
                get(e,"unit","") isa AbstractString && !isempty(e["unit"]) && values_valid(get(e,"value",nothing)) && (!haskey(e,"rate") || values_valid(e["rate"])),states) || return false
            sem=get(design_identity,"semantic",Dict{String,Any}())
            stores=get(sem,"stores",Any[])
            state_ids=[get(e,"state_id","") for e in states]
            length(unique(state_ids))==length(state_ids) || return false
            all(e->get(e,"id",nothing) in state_ids,stores) || return false
            state_by_id=Dict(e["state_id"]=>e for e in states)
            for store in stores
                state=state_by_id[store["id"]]
                if get(store,"state_role","differential")=="differential"
                    haskey(state,"rate") && length(state["rate"])==length(state["value"]) || return false
                end
            end
            all(e->e isa AbstractDict && (haskey(e,"state_id") != haskey(e,"relation_id")) &&
                get(e,"unit","") isa AbstractString && !isempty(e["unit"]) && values_valid(get(e,"value",nothing)) && get(e,"origin","") in ("declared","initial_residual_fallback"),rows) || return false
            row_keys=[haskey(e,"state_id") ? ("state",e["state_id"]) : ("relation",e["relation_id"]) for e in rows]
            length(unique(row_keys))==length(row_keys) || return false
            relations=reduce(vcat,(get(sem,g,Any[]) for g in ("algebraic_relations","residual_relations","derived_relations"));init=Any[])
            for store in stores
                sid=store["id"]
                governed=[r for r in relations if get(r,"state",nothing)==sid]
                length(governed)<=1 || return false
                key=isempty(governed) ? ("state",sid) : ("relation",only(governed)["id"])
                row_index=findfirst(==(key),row_keys)
                row_index===nothing && return false
                length(rows[row_index]["value"])==length(state_by_id[sid]["value"]) || return false
            end
            true
        end
        constraint_scales=init isa AbstractDict ? get(init,"constraint_rate_scales",nothing) : nothing
        valid_constraint_scales=constraint_scales isa AbstractDict && all(v->v isa AbstractVector &&
            !isempty(v) && all(n->n isa Real && !(n isa Bool) && isfinite(n) && n>0,v),values(constraint_scales))
        valid_snapshot(init) && valid_constraint_scales && all(valid_snapshot,steps)
    end
    complete_model(ta["model"],b.design) && complete_model(tb["model"],b.design) || return (status="unknown",reason="selected model record is incomplete",visits=design.visits)
    complete_scales(ta,b.design) && complete_scales(tb,b.design) || return (status="unknown",reason="effective numerical scales are incomplete",visits=design.visits)
    ta["initial_conditions"]=="declared_semantics" && tb["initial_conditions"]=="declared_semantics" ||
        return (status="unknown",reason="external initial state is not represented in evaluation identity",visits=design.visits)
    aa==bb ? (status="same",reason="same design, selected model and numerical task",visits=design.visits) :
        (status="different",reason="same design but different selected model or numerical task",visits=design.visits)
end
