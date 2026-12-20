"""Enumerate typed, explicitly prescribed cell-velocity scenarios.

Changing carrier velocity changes the task boundary scenario.  The operation
only applies where the mechanical driver is already excluded and every spatial
transport process shares the same declared velocity field and geometry.  It
does not assert fluid momentum, incompressibility or driver energetics.
"""
function prescribed_flow_variants(raw::AbstractDict)
    sem=raw["semantic"];task=sem["physical_task"]
    get(get(task,"absent_boundary_categories",Dict()),"mechanical",nothing) isa AbstractString || return []
    get(get(task,"system_energy_contract",Dict()),"complete_boundary",false)===true || return []
    processes=get(sem,"computed_processes",Any[])
    fluxes=filter(p->get(p,"required_closure_category","") in
        ("r02_fv_face_flux_energy","r02_fv_face_flux_species"),processes)
    isempty(fluxes) && return []
    all(p->all(k->haskey(get(p,"inputs",Dict()),k),("velocity","coordinates","connectivity")),fluxes) || return []
    refs=unique(String(p["inputs"]["velocity"]) for p in fluxes)
    coords=unique(String(p["inputs"]["coordinates"]) for p in fluxes)
    cells=unique(String(p["inputs"]["connectivity"]) for p in fluxes)
    length(refs)==length(coords)==length(cells)==1 || return []
    ref=only(refs);startswith(ref,"parameter:") || return []
    params=Dict(String(p["id"])=>p for p in sem["parameters"])
    id=split(ref,':';limit=2)[2];haskey(params,id) || return []
    field=params[id]
    get(field,"shape","")=="cells" && get(field,"unit","")=="m/s" || return []
    get(field,"component_extents",[])==[3] || return []
    ext=get(field,"spatial_extents",[]);length(ext)==1 && ext[1] isa Integer && ext[1]>=2 || return []
    values=get(field,"value",nothing);values isa AbstractVector && length(values)==3 || return []
    all(row->row isa AbstractVector && length(row)==ext[1] && all(x->x isa Real && isfinite(x),row),values) || return []
    for p in processes
        inp=get(p,"inputs",Dict())
        for (port,source) in inp
            source==ref || continue
            port=="velocity" && get(inp,"coordinates",nothing)==only(coords) &&
                get(inp,"connectivity",nothing)==only(cells) || return []
        end
    end
    # Produce alternatives from the same typed operation; selection is made by
    # the existing search RNG, without consulting model availability.
    variants=NamedTuple[]
    for cell in 1:ext[1], factor in (0.9,1.1)
        any(i->!iszero(values[i][cell]),1:3) || continue
        child=deepcopy(raw);sem2=child["semantic"]
        target=only(filter(p->String(p["id"])==id,sem2["parameters"]))
        target["value"]=[[Float64(values[i][j])*(j==cell ? factor : 1.0) for j in 1:ext[1]] for i in 1:3]
        task2=sem2["physical_task"]
        motion=get(task2,"mesh_motion",nothing)
        motion isa AbstractDict && pop!(motion,"carrier_velocity_fraction",nothing)
        task2["prescribed_flow_edit"]=Dict("velocity"=>ref,"cell"=>cell,"factor"=>factor,
            "meaning"=>"time-independent prescribed carrier velocity for this cell",
            "scope"=>"new flow and boundary scenario; external carrier dynamics and drive remain outside the restricted subsystem")
        push!(get!(task2,"missing_physics",String[]),"cellwise carrier velocity is prescribed; carrier momentum, continuity and drive are not solved")
        push!(variants,(child=child,process=id,port="cell_velocity",source="cell=$(cell);scale=$(factor)"))
    end
    variants
end

"""Enumerate changed uniform external traces as separate boundary tasks."""
function prescribed_boundary_variants(raw::AbstractDict)
    sem=raw["semantic"];task=sem["physical_task"]
    get(get(task,"system_energy_contract",Dict()),"complete_boundary",false)===true || return []
    processes=get(sem,"computed_processes",Any[])
    fluxes=filter(p->get(p,"required_closure_category","") in
        ("r02_fv_face_flux_energy","r02_fv_face_flux_species"),processes)
    isempty(fluxes) && return []
    refs=unique(String(get(get(p,"inputs",Dict()),"boundary","")) for p in fluxes)
    params=Dict(String(p["id"])=>p for p in sem["parameters"])
    variants=NamedTuple[]
    for ref in refs
        startswith(ref,"parameter:") || continue
        id=split(ref,':';limit=2)[2];haskey(params,id) || continue
        field=params[id];get(field,"shape","")=="faces" || continue
        values=get(field,"value",nothing)
        values isa AbstractVector && !isempty(values) && all(x->x isa Real && isfinite(x) && x==values[1],values) || continue
        iszero(values[1]) && continue
        safe=true
        for p in processes
            for (port,source) in get(p,"inputs",Dict())
                source==ref && port!="boundary" && (safe=false)
            end
        end
        safe || continue
        for factor in (0.9,1.1)
            child=deepcopy(raw);sem2=child["semantic"]
            target=only(filter(p->String(p["id"])==id,sem2["parameters"]))
            target["value"]=[Float64(x)*factor for x in values]
            task2=sem2["physical_task"]
            task2["prescribed_boundary_edit"]=Dict("boundary"=>ref,"factor"=>factor,
                "scope"=>"new external boundary trace; input and output remain accounted in the declared subsystem")
            push!(get!(task2,"missing_physics",String[]),"external boundary reservoir dynamics are not modeled")
            push!(variants,(child=child,process=id,port="uniform_boundary",source="scale=$(factor)"))
        end
    end
    variants
end
