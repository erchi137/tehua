"""Generate a translating control volume from an explicitly uniform flow.

This is a new boundary scenario: the physical velocity remains unchanged and
the grid translates rigidly at a declared fraction of the carrier flow. It preserves the
parent's declared material/thermal inventories and boundary traces and records
that the prescribed mechanical drive remains outside the restricted subsystem.
"""
function uniform_flow_translation(raw::AbstractDict; fraction::Float64=0.5)
    isfinite(fraction) && 0 < fraction <= 1 || throw(ArgumentError("translation fraction must be in (0,1]"))
    sem=raw["semantic"]; task=sem["physical_task"]
    prior_motion=get(task,"mesh_motion",nothing)
    prior_motion===nothing || (prior_motion isa AbstractDict && get(prior_motion,"mode","")=="rigid_translation") || return nothing
    get(get(task,"absent_boundary_categories",Dict()),"mechanical",nothing) isa AbstractString || return nothing
    get(get(task,"system_energy_contract",Dict()),"complete_boundary",false)===true || return nothing
    processes=get(sem,"computed_processes",Any[])
    fluxes=filter(p->get(p,"required_closure_category","") in ("r02_fv_face_flux_energy","r02_fv_face_flux_species"),processes)
    isempty(fluxes) && return nothing
    inputs=[p["inputs"] for p in fluxes]
    all(x->all(k->haskey(x,k),("velocity","mesh_velocity","coordinates","boundary")),inputs) || return nothing
    meshrefs=unique(String(x["mesh_velocity"]) for x in inputs)
    flowrefs=unique(String(x["velocity"]) for x in inputs)
    coordrefs=unique(String(x["coordinates"]) for x in inputs)
    length(meshrefs)==length(flowrefs)==length(coordrefs)==1 || return nothing
    all(x->startswith(x,"parameter:"),vcat(meshrefs,flowrefs,coordrefs)) || return nothing
    params=Dict(String(p["id"])=>p for p in sem["parameters"])
    param(ref)=params[split(ref,':';limit=2)[2]]
    mesh=param(only(meshrefs)); flow=param(only(flowrefs)); coords=param(only(coordrefs))
    get(mesh,"unit","")==get(flow,"unit","")=="m/s" && get(coords,"unit","")=="m" || return nothing
    w=mesh["value"];u=flow["value"];x=coords["value"]
    length(w)==length(u)==length(x) && !isempty(w) || return nothing
    all(i->length(w[i])==length(x[i]) && !isempty(u[i]) && !isempty(w[i]) &&
        all(v->v isa Real && isfinite(v) && v==w[i][1],w[i]) &&
        all(v->v isa Real && isfinite(v) && v==u[i][1],u[i]),eachindex(w)) || return nothing
    if prior_motion===nothing
        all(row->all(iszero,row),w) || return nothing
        new_fraction=fraction
    else
        get(prior_motion,"mesh_velocity","")==only(meshrefs) || return nothing
        get(prior_motion,"coordinates_at_initial_time","")==only(coordrefs) || return nothing
        old_fraction=get(prior_motion,"carrier_velocity_fraction",nothing)
        old_fraction isa Real && isfinite(old_fraction) && 0<old_fraction<=1 || return nothing
        all(i->w[i][1]==old_fraction*u[i][1],eachindex(w)) || return nothing
        new_fraction=Float64(old_fraction)*fraction
        0<new_fraction<Float64(old_fraction) || return nothing
    end
    vector=Float64[new_fraction*u[i][1] for i in eachindex(u)]
    any(!iszero,vector) || return nothing
    # Existing spatial processes that use these coordinates must all share the
    # same physical and mesh velocities; divergence nodes need neither.
    for p in processes
        q=get(p,"inputs",Dict())
        if get(q,"coordinates",nothing)==only(coordrefs) && haskey(q,"mesh_velocity")
            get(q,"mesh_velocity",nothing)==only(meshrefs) && get(q,"velocity",nothing)==only(flowrefs) || return nothing
        end
    end
    # Constant traces follow the moving open faces without requiring an
    # undeclared spatial boundary field or time interpolation.
    for p in processes
        q=get(p,"inputs",Dict())
        get(q,"coordinates",nothing)==only(coordrefs) && haskey(q,"boundary") || continue
        ref=String(q["boundary"]);startswith(ref,"parameter:") || return nothing
        b=param(ref)["value"]; b isa AbstractVector && !isempty(b) && all(v->v isa Real && v==b[1],b) || return nothing
    end
    child=deepcopy(raw);sem2=child["semantic"];task2=sem2["physical_task"]
    target=only(filter(p->String(p["id"])==split(only(meshrefs),':';limit=2)[2],sem2["parameters"]))
    target["value"]=[fill(vector[i],length(w[i])) for i in eachindex(vector)]
    prior_motion===nothing && (task2["scope"]=String(get(task2,"scope",""))*"; rigid translating control volume")
    task2["mesh_motion"]=Dict("mode"=>"rigid_translation","coordinates_at_initial_time"=>only(coordrefs),
        "mesh_velocity"=>only(meshrefs),"time_law"=>"x(t)=x_initial+mesh_velocity*(t-t_initial)",
        "carrier_velocity_fraction"=>new_fraction,
        "boundary_frame"=>"comoving",
        "boundary_traces"=>"declared uniform traces move with the control-volume faces",
        "driving_mechanics"=>"prescribed translation; mechanical work remains outside the restricted subsystem")
    prior_motion===nothing && push!(get!(task2,"missing_physics",String[]),"rigid boundary translation is prescribed; its mechanical drive and hardware are outside this restricted subsystem")
    child
end
