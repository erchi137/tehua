"""Decide net gain from nominal scope, bounded uncertainty and live closure evidence."""
function compute_verified_net_gain(scope_net_gain,capabilities,hifi_review)
    scope_net_gain===true && capabilities isa AbstractDict && hifi_review isa AbstractDict || return false
    evaluation=get(capabilities,"full_evaluation",Dict())
    evaluation isa AbstractDict && get(evaluation,"status","")=="computed_for_declared_task" &&
        get(capabilities,"uncertainty_status","")=="bounded" &&
        get(capabilities,"physical_evidence_complete",false)===true &&
        get(hifi_review,"l5_full_all_physics_pillars_closed",false)===true &&
        get(hifi_review,"mainline_l5_roundtrip_passed",false)===true &&
        get(hifi_review,"assessment_mode","")=="mainline_live_solve"
end

function compute_expected_manifest_net_gain(record)
    compute_verified_net_gain(get(record,"model_scope_net_gain",false),get(record,"capabilities",nothing),
        get(record,"hifi_review",record))
end

"""Portable SI input and solved-state handoff for independent verification."""
function export_hifi_verification_bundle(config,assessment)
    supports=get(assessment,"support",[])
    !isempty(supports) && first(supports)["status"]=="computed" ||
        throw(ArgumentError("independent verification export needs a solved nominal trajectory"))
    row=first(supports)
    g=config["geometry"]
    coils=haskey(g,"curve_coils") ? shell_curve_coils(g) : CurveCoil[]
    geometry=Dict(k=>deepcopy(v) for (k,v) in g if k!="curve_coils")
    geometry["winding_paths"]=map(coils) do coil
        Dict("vertices_m"=>collect.(eachcol(coil.vertices_m)),"current_A"=>coil.current_A,
            "winding_core_radius_m"=>coil.radius_m)
    end
    profiles=get(row,"equilibrium_inputs",Dict())
    state=last(row["magnetic"])
    shape=get(state,"toroidal_equilibrium",state)
    fuel_key=haskey(config,"fuel_mixture") ? "fuel_mixture" : "dt_fuel"
    fuel=config[fuel_key]
    neutron_source=fuel_key=="dt_fuel" || shell_mixture_has_neutrons(shell_fuel_mixture(fuel))
    sol=merge(get(config,"sol_two_zone",Dict()),get(row,"sol",Dict()))
    haskey(config,"target") && (sol["target_geometry"]=deepcopy(config["target"]))
    loads=Dict(id=>row for (id,row) in assessment["constraints"] if
        startswith(id,"magnet_") || id=="coil_fast_neutron_fluence")
    gaps=String.(assessment["model_gaps"])
    modules=get(assessment,"mechanism_modules",[])
    attachments=get(config,"mechanism_modules",[])
    missing=String[]
    if Set(e["id"] for e in attachments)!=Set(m["id"] for m in modules)
        push!(missing,"mechanism_module_metadata")
    end
    isempty(coils) && push!(missing,"winding_paths")
    toroidal_profile=get(g,"metric","")=="toroidal" ?
        (get(g,"plasma_current_A",0)>0 ? haskey(shape,"enclosed_current_A") : haskey(shape,"iota_profile")) : true
    (isempty(profiles) || !toroidal_profile) && push!(missing,"equilibrium_profiles")
    open_exhaust=get(g,"metric",nothing)=="cylindrical" && haskey(config,"target") &&
        concept_parallel_bulk(g,get(config,"transport",Dict()))!="closed_field_core"
    (haskey(config,"sol_two_zone") || open_exhaust) && isempty(get(row,"sol",Dict())) &&
        push!(missing,"sol_solution")
    (!neutron_source || haskey(g,"neutron_transport")) || push!(missing,"blanket_and_shield_transport")
    isempty(loads) && push!(missing,"winding_loads")
    bundle=Dict{String,Any}("schema"=>"fusionconcept-hifi-verification/1","units"=>"SI",
        "coordinates"=>"Right-handed Cartesian x,y,z with toroidal angle atan(y,x) about the z-axis",
        "candidate_id"=>assessment["id"],"task"=>assessment["task"],"verification_status"=>"external_review_required",
        "candidate_configuration"=>deepcopy(config),"concept_fingerprint"=>discovery_contract_digest(config),
        "complete_inputs"=>isempty(missing),"missing_inputs"=>missing,"model_gaps"=>gaps,
        "mechanism_modules"=>modules,"mechanism_attachments"=>attachments,
        "active_cards"=>get(assessment,"active_model_cards",[]),
        "model_scope_net_gain"=>get(assessment,"model_scope_net_gain",false),
        "capabilities"=>get(assessment,"capabilities",Dict()),
        "hifi_review"=>get(assessment,"hifi_review",Dict()),
        "full_physics_verified_net_gain"=>compute_expected_manifest_net_gain(assessment),
        "geometry"=>geometry,"equilibrium"=>shape,"terminal_profiles"=>profiles,"temperatures"=>row["temperatures"],
        "fuel_reactions"=>Dict(fuel_key=>deepcopy(fuel),"neutron_source_in_declared_channels"=>neutron_source),
        "sol"=>sol,"winding_loads"=>loads,"physical_constraints"=>assessment["constraints"],
        "target_review"=>["free-boundary equilibrium and MHD","gyrokinetic transport","plasma-neutral exhaust",
            "coupled neutron-gamma transport and activation","winding and support finite element analysis"])
    require_portable_card(bundle)
    bundle
end

function export_hifi_verification_bundle(config,assessment,path::AbstractString)
    bundle=export_hifi_verification_bundle(config,assessment)
    mkpath(dirname(abspath(path)))
    write_model_toml(path,bundle)
    bundle
end
