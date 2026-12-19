function _r3_normalize_surface_basis!(physical::AbstractDict)
    kind=Symbol(get(physical,"kind","revolved_polyline"))
    if kind==:composite
        surface_design_from_declaration(Val(:composite),physical)
        for component in physical["components"]
            _r3_normalize_surface_basis!(component)
        end
    else
        design=surface_design_from_declaration(Val(kind),physical)
        physical["potential_basis"]=[collect(row) for row in eachrow(design.potential_basis)]
    end
    physical
end
"""Return separate pre-discretization semantic design and evaluation inputs.

This comparison uses declared physical values and structure, not mesh nodes,
candidate names, generated field matrices, or a hash. The caller must include
the actual solver and numerical task in `evaluation`; this is not an automatic
cache or a claim of physical equivalence under arbitrary reparameterization.
"""
function semantic_surface_identities(raw::AbstractDict; evaluation=Dict{String,Any}())
    physical=raw
    haskey(raw,"semantic_g2_basis_add") && ((physical,_)=apply_declared_surface_basis(raw))
    sem=deepcopy(physical["semantic"])
    if haskey(raw,"semantic_g3_rewire")
        edit=raw["semantic_g3_rewire"]
        process=only(filter(x->String(x["id"])==String(edit["process"]),get(sem,"computed_processes",Any[])))
        haskey(process["inputs"],String(edit["input"])) || throw(ArgumentError("identity rewire input is absent"))
        process["inputs"][String(edit["input"])]=String(edit["source"])
    end
    source_key=haskey(sem,"g2_surface") ? "g2_surface" : "g2_revolved"
    g2=pop!(sem,source_key)
    get!(g2["design"],"kind","revolved_polyline")
    # A constant streamfunction is a gauge choice, not a physical source.
    _r3_normalize_surface_basis!(g2["design"])
    sem["g2_surface"]=g2
    pop!(sem,"model_id",nothing)
    task=pop!(sem,"physical_task",Dict{String,Any}())
    engineering_constraints=pop!(sem,"constraints",Any[])
    disc=pop!(g2,"discretization")
    energy_id=String(get(g2["design"],"initial_magnetic_energy_store",""))
    store_roles=Dict{String,Any}[];process_roles=Dict{String,Any}[]
    for s in get(sem,"stores",[])
        push!(store_roles,Dict("store_id"=>String(s["id"]),"account_class"=>String(pop!(s,"account_class","unclassified"))))
        for k in ("reference_scale","reference_rate_scale","initial_rate_guess")
            pop!(s,k,nothing)
        end
        String(get(s,"id",""))==energy_id && pop!(s,"initial_value",nothing)
    end
    for process in get(sem,"conserved_processes",[])
        push!(process_roles,Dict("process_id"=>String(process["id"]),"account_role"=>String(pop!(process,"account_role","unclassified"))))
    end
    for group in ("residual_relations","derived_relations","algebraic_relations")
        for relation in get(sem,group,[])
            pop!(relation,"residual_scale",nothing)
        end
    end
    design=Dict{String,Any}("semantic"=>sem)
    (design=design,evaluation=Dict{String,Any}("design"=>deepcopy(design),
        "discretization"=>disc,"physical_task"=>task,
        "engineering_constraints"=>engineering_constraints,
        "accounting_annotations"=>Dict("store_roles"=>store_roles,"process_roles"=>process_roles),
        "numerical_task"=>deepcopy(evaluation)))
end
semantic_revolved_identities(raw::AbstractDict;kwargs...)=semantic_surface_identities(raw;kwargs...)

function surface_design_from_declaration(::Val{:revolved_polyline},physical)
    RevolvedSurfaceDesign(_r3_rows(physical["profile_rz_m"],"profile"),Bool(physical["closed"]),
        _r3_rows(physical["potential_basis"],"potential basis");
        center=Float64.(get(physical,"center_m",[0.,0.,0.])),wire_radius=Float64(physical["wire_radius_m"]))
end
function surface_design_from_declaration(::Val{:extruded_polygon},physical)
    ExtrudedSurfaceDesign(_r3_rows(physical["polygon_xy_m"],"polygon"),Float64.(physical["z_knots_m"]),
        _r3_rows(physical["potential_basis"],"potential basis");
        center=Float64.(get(physical,"center_m",[0.,0.,0.])),wire_radius=Float64(physical["wire_radius_m"]))
end
surface_design_from_declaration(::Val{kind},physical) where kind =
    throw(ArgumentError("unsupported physical surface representation $kind"))

"""Apply a typed surface-basis insertion before discretization and graph lowering.

The input supplies the new current state and all of its physical equations and
energy contributions. Missing or incompatible equations are rejected by the
ordinary semantic compiler; this operation does not invent a circuit or loss.
"""
function apply_declared_surface_basis(raw::AbstractDict)
    spec=raw["semantic_g2_basis_add"]
    spec isa AbstractDict && issubset(Set(["source","current_state","values"]),Set(String.(keys(spec)))) &&
        issubset(Set(String.(keys(spec))),Set(["source","current_state","values","component"])) ||
        throw(ArgumentError("G2 basis insertion requires source, current_state, values and an optional component"))
    edited=deepcopy(raw);sem=edited["semantic"]
    key=haskey(sem,"g2_surface") ? "g2_surface" : "g2_revolved"
    haskey(sem,key) || throw(ArgumentError("G2 basis insertion needs a declared surface"))
    surface=sem[key];id=String(spec["source"])
    String(surface["id"])==id || throw(ArgumentError("G2 basis insertion references the wrong source"))
    physical=surface["design"];kind=Symbol(get(physical,"kind","revolved_polyline"))
    old=surface_design_from_declaration(Val(kind),physical)
    current=String(spec["current_state"]);currents=String.(physical["current_states"])
    current in currents && throw(ArgumentError("new basis current is already bound"))
    candidates=filter(x->String(x["id"])==current,get(sem,"stores",Any[]))
    length(candidates)==1 || throw(ArgumentError("new G2 basis requires a declared current state"))
    state=only(candidates);typ=parse_port_type(state)
    _compatible(typ,TypeSpec("A",:scalar)) && String(get(state,"state_role","differential"))=="differential" && haskey(state,"initial_rate_guess") ||
        throw(ArgumentError("new G2 basis requires a scalar differential current and initial-rate guess"))
    if old isa CompositeSurfaceDesign
        component=Int(get(spec,"component",0))
        1<=component<=length(old.components) || throw(ArgumentError("composite basis insertion requires a valid component index"))
        part=old.components[component];new_part=semantic_add_surface_basis(part,Float64.(spec["values"]))
        physical["components"][component]["potential_basis"]=[collect(row) for row in eachrow(new_part.potential_basis)]
        insert_at=sum(surface_mode_count(old.components[i]) for i in 1:component)+1
        insert!(currents,insert_at,current)
    else
        Int(get(spec,"component",1))==1 || throw(ArgumentError("single surface has only component 1"))
        new_part=semantic_add_surface_basis(old,Float64.(spec["values"]))
        physical["potential_basis"]=[collect(row) for row in eachrow(new_part.potential_basis)]
        push!(currents,current)
    end
    physical["current_states"]=currents
    delete!(edited,"semantic_g2_basis_add")
    report=Dict{String,Any}("source"=>id,"current_state"=>current,"basis_count_before"=>surface_mode_count(old),
        "basis_count_after"=>surface_mode_count(old)+1,"rebuild"=>"all source quadrature, inductance and coupled solution recomputed",
        "accounting"=>"all equations and contributions supplied by candidate, not invented by edit")
    edited,report
end

"""Expand an explicitly declared surface source into the common semantic graph.

This is a discretization lowering, not a device template.  The caller declares
current states and physical equations. It must bind generated G2 field,
inductance and induction outputs to actual processes and explicit accounts; no
external energy, circuit, or plasma response is invented by this function.
"""
function _r3_expand_revolved(raw::AbstractDict)
    input=deepcopy(raw);sem=input["semantic"]
    source_key=haskey(sem,"g2_surface") ? "g2_surface" : "g2_revolved"
    spec=sem[source_key]
    spec isa AbstractDict || throw(ArgumentError("g2_revolved must be a table"))
    id=String(get(spec,"id",""));occursin(r"^[A-Za-z][A-Za-z0-9_]*$",id) || throw(ArgumentError("invalid G2 source id"))
    physical=get(spec,"design",nothing);disc=get(spec,"discretization",nothing)
    physical isa AbstractDict && disc isa AbstractDict || throw(ArgumentError("G2 source requires separate design and discretization tables"))
    kind=Symbol(get(physical,"kind","revolved_polyline"))
    design=surface_design_from_declaration(Val(kind),physical)
    currents=String.(physical["current_states"])
    length(currents)==surface_mode_count(design) && length(unique(currents))==length(currents) || throw(ArgumentError("each basis needs a distinct current state"))
    stores=Dict(String(v["id"])=>v for v in get(sem,"stores",[]))
    for current in currents
        haskey(stores,current) && _compatible(parse_port_type(stores[current]),TypeSpec("A",:scalar)) &&
            haskey(stores[current],"initial_rate_guess") || throw(ArgumentError("G2 current $current requires an A state and explicit initial rate guess"))
    end
    bounds=_r3_rows(physical["region_bounds_m"],"region bounds")
    interfaces=Float64.(get(physical,"region_interfaces_x_m",Float64[]))
    region_names=String.(get(physical,"region_names",String[]))
    if !isempty(interfaces)
        length(region_names)==length(interfaces)+1 && length(unique(region_names))==length(region_names) ||
            throw(ArgumentError("each physical partition requires a distinct declared region name"))
        declared_regions=Set(String(r["id"]) for r in get(sem,"regions",[]))
        all(r->r in declared_regions,region_names) || throw(ArgumentError("physical partition refers to an undeclared region"))
        mesh=surface_partitioned_box_mesh(bounds,Int(disc["box_subdivisions"]),interfaces)
    else
        isempty(region_names) || throw(ArgumentError("region_names require explicit physical interfaces"))
        mesh=revolved_box_mesh(bounds,Int(disc["box_subdivisions"]))
    end
    response=surface_source_response(design,mesh;meridian_subdivisions=Int(disc["meridian_subdivisions"]),
        azimuth_segments=Int(disc["azimuth_segments"]))
    inductance=Symmetric((response.inductance_H+transpose(response.inductance_H))/2)
    isposdef(inductance) || throw(ArgumentError("discretized inductance matrix must be positive definite"))
    inverse_inductance=inv(inductance)
    params=get!(sem,"parameters",Any[]);computed=get!(sem,"computed_processes",Any[])
    m=length(currents);nc=length(mesh.cell_measures);prefix="g2_"*id
    energy_store=String(get(physical,"initial_magnetic_energy_store",""))
    energy_initial=nothing
    if !isempty(energy_store)
        haskey(stores,energy_store) || throw(ArgumentError("G2 initial magnetic inventory store is missing"))
        e=stores[energy_store]
        String(get(e,"quantity",""))=="energy" && _compatible(parse_port_type(e),TypeSpec("J",:scalar)) &&
            String(get(e,"initial_role",""))=="constructed" && String(get(e,"energy_role",""))=="inventory" ||
            throw(ArgumentError("G2 magnetic initial inventory must explicitly declare constructed initial_role, not an independent value"))
        current_initial=Float64[Float64(stores[c]["initial_value"])*unit_conversion_factor(parse_port_type(stores[c]).physical.unit,parse_si_unit("A")) for c in currents]
        energy_initial=0.5*dot(current_initial,inductance*current_initial)
        isfinite(energy_initial) && energy_initial>0 || throw(ArgumentError("G2 magnetic initial energy must be positive"))
        # The semantic balance is independently evolved thereafter. Record this
        # discretization-derived initial value explicitly; it is not a runtime
        # constraint and must be checked against ½IᵀLI over the saved trajectory.
        e["initial_value"]=energy_initial/unit_conversion_factor(parse_port_type(e).physical.unit,parse_si_unit("J"))
        e["initial_construction"]="g2_inductance_and_initial_currents"
    end
    function field_parameter(name,unit,values)
        push!(params,Dict("id"=>name,"unit"=>unit,"shape"=>"cells","space"=>prefix*"_cells",
            "component_extents"=>[3],"spatial_extents"=>[nc],"value"=>[collect(row) for row in eachrow(values)]))
    end
    for i in 1:m
        field_parameter(prefix*"_field_basis_$i","T/A",response.field_per_A[:,:,i])
        field_parameter(prefix*"_induced_basis_$i","V s/(m A)",response.inductive_field_per_A_s[:,:,i])
        for j in 1:m
            push!(params,Dict("id"=>prefix*"_L_$(i)_$(j)","unit"=>"H","shape"=>"scalar","value"=>response.inductance_H[i,j]))
            push!(params,Dict("id"=>prefix*"_inverse_L_$(i)_$(j)","unit"=>"1/H","shape"=>"scalar","value"=>inverse_inductance[i,j]))
        end
    end
    function add_superposition(kind,unit,rate)
        bindings=Dict{String,String}();nodes=Dict{String,Any}();last=""
        for i in 1:m
            bindings["basis$i"]="parameter:"*prefix*"_"*kind*"_basis_$i"
            bindings["current$i"]=(rate ? "rate:" : "store:")*currents[i]
            term="term$i"; nodes[term]=Dict("op"=>"multiply","args"=>["\$basis$i","\$current$i"],"unit"=>unit,"shape"=>"cells")
            if i==1
                last=term
            else
                name="sum$i";nodes[name]=Dict("op"=>"add","args"=>[last,term],"unit"=>unit,"shape"=>"cells");last=name
            end
        end
        push!(computed,Dict("id"=>prefix*"_"*kind,"layer"=>"G2","inputs"=>bindings,
            "expression"=>Dict("root"=>last,"nodes"=>nodes)))
    end
    add_superposition("field","T",false);add_superposition("induced","V/m",true)
    haskey(sem,"_typed_surface_sources") && throw(ArgumentError("typed source objects are constructed internally from the declaration"))
    sem["_typed_surface_sources"]=[SemanticSurfaceSource(id,design,currents,bounds,region_names,interfaces,energy_store)]
    delete!(sem,source_key)
    report=Dict{String,Any}("kind"=>String(kind),
        "design"=>deepcopy(physical),"discretization"=>deepcopy(disc),
        "currents"=>currents,"field_process"=>prefix*"_field","induced_process"=>prefix*"_induced",
        "inductance_parameters"=>[prefix*"_L_$(i)_$(j)" for i in 1:m for j in 1:m],
        "inductance_H"=>response.inductance_H,
        "cell_count"=>nc,"assumptions"=>response.assumptions,
        "coverage"=>"fixed box region and declared fixed polygon-extruded or revolved source; no automatic plasma or system energy coupling")
    report["region_names"]=region_names
    report["region_interfaces_x_m"]=interfaces
    report["material_interface_face_count"]=length(mesh.material_interface_faces)
    report["mesh_coordinates_m"]=mesh.coordinates
    report["mesh_cells"]=mesh.cells
    report["cell_region_ids"]=mesh.region_ids
    report["interface_faces"]=[Dict("vertices"=>collect(mesh.face_vertices[:,f]),
        "owner_cell"=>mesh.face_owner[f],"neighbor_cell"=>mesh.face_neighbor[f],
        "region_ids"=>[mesh.region_ids[mesh.face_owner[f]],mesh.region_ids[mesh.face_neighbor[f]]])
        for f in mesh.material_interface_faces]
    identities=semantic_surface_identities(raw)
    report["design_identity"]=identities.design
    report["evaluation_identity_inputs"]=identities.evaluation
    report["identity_comparison"]="Use semantic_design_relation and semantic_evaluation_relation; raw records preserve object labels and must not be compared as canonical keys."
    if energy_initial!==nothing
        report["initial_magnetic_energy_store"]=energy_store
        report["initial_magnetic_energy_J"]=energy_initial
        report["initial_energy_rule"]="derived once from declared initial currents and discretized inductance; subsequent balance remains independent"
    end
    input,report
end
