"""A portable request assembled from registered contracts and archived evidence."""
struct ModelContractRequest
    kind::String
    target::String
    candidates::Vector{String}
    details::Dict{String,Any}
end

function model_request_record(request::ModelContractRequest)
    merge(request.details,Dict("kind"=>request.kind,"target"=>request.target,
        "affected_candidates"=>request.candidates,"frequency"=>length(request.candidates)))
end

const EXTERNAL_CONSTRAINT_REPLENISHMENT=Set(("partially_detached_target_load","divertor_peak_heat_flux",
    "magnet_structural_stress","field_ripple_island_screen","ballooning_s_alpha"))
const WINDING_REPLENISHMENT_SLOTS=Dict("magnet_critical_surface"=>"magnet_critical_current_density",
    "magnet_quench_protection"=>"magnet_quench_hotspot_index")

function replenishment_route(kind,target,signatures)
    (kind=="engineering_input" || isempty(signatures)) && return "hifi_external_only"
    kind=="process_closure" && target=="shell_toroidal_safety_factor_profile" &&
        return "hifi_external_only" # replacement needs independent 2D flux-surface geometry
    if kind=="process_closure" && target=="magnet_critical_current_density"
        required=("intrinsic_strain", "pinning_p", "pinning_q", "a15_area_fraction")
        any(signatures) do signature
            ports=union(keys(signature["inputs"]),keys(get(signature,"available_context_ports",Dict())))
            all(in(ports),required)
        end || return "hifi_external_only"
    end
    if kind=="physical_constraint" &&
            (target in EXTERNAL_CONSTRAINT_REPLENISHMENT || haskey(WINDING_REPLENISHMENT_SLOTS,target))
        return "hifi_external_only"
    end
    "card_replaceable"
end

card_replaceable(request)=get(request.details,"replenishment_route","card_replaceable")=="card_replaceable"

const ORACLE_REPLENISHMENT_SLOTS=Set(("shell_sol_radiated_fraction","shell_shear_suppressed_diffusivity"))
const ANALYTIC_CONSTRAINT_DEFINITIONS=Set(("greenwald_density","helium_ash_dilution","troyon_beta_n"))

function replenishment_tier(request)
    card_replaceable(request) || return "hifi_external_only"
    request.kind=="process_closure" && request.target in ORACLE_REPLENISHMENT_SLOTS && return "oracle_backed"
    request.kind=="physical_constraint" && request.target in ANALYTIC_CONSTRAINT_DEFINITIONS &&
        return "analytic_constraint_definition"
    "closure_replaceable"
end

const REPLENISHMENT_TIER_RANK=Dict("oracle_backed"=>1,"closure_replaceable"=>2,
    "analytic_constraint_definition"=>3,"hifi_external_only"=>4)

# Scheduling capacity and checkpoint provenance may change between segments.
# The physical and numerical contract must remain identical.
const DISCOVERY_MISSION_SCHEDULING_KEYS = (
    "budget", "generations", "budget_segments", "base_checkpoint", "base_checkpoint_files",
    "model_library_cards", "model_library_fingerprint", "reuse_process_cards")

function discovery_contract_digest(data)
    io=IOBuffer()
    TOML.print(io,data;sorted=true)
    card_sha(take!(io))
end

discovery_mission_digest(mission)=discovery_contract_digest(filter(p->first(p) ∉ DISCOVERY_MISSION_SCHEDULING_KEYS,mission))

function discovery_assessment_binding(proposal,mission,mission_digest=discovery_mission_digest(mission))
    Dict("proposal_sha256"=>discovery_contract_digest(proposal),
        "mission_sha256"=>mission_digest,
        "model_library_sha256"=>mission["model_library_fingerprint"])
end

function engineering_release(name,c)
    haskey(HIFI_ENGINEERING_UNITS,name) && c isa AbstractDict &&
        (haskey(c,"independent_measurement") ||
        (get(c,"model","")=="l5_plant_3d_fea_bop" &&
         (get(c,"status","")=="met" || card_number(get(c,"margin_lower",nothing)) ||
          haskey(get(c,"selection",Dict()),"correction_proof_sha256"))))
end

function uses_independent_release(row)
    get(get(row,"shear_transport_validation",Dict()),"status","")=="independently_enclosed" ||
        any(engineering_release(k,v) for (k,v) in get(row,"constraints",Dict()))
end

function verify_engineering_release(name,c,config,task)
    measured=get(c,"independent_measurement",nothing)
    measured isa AbstractDict || return false
    bound=measured["bound"]
    error=measured["model_error"]
    selected=get(c,"selection",Dict())
    subject=original_hifi_subject(config,get(selected,"input_case_label",nothing))
    error["concept_fingerprint"]==discovery_contract_digest(subject) &&
        error["mainline_task_sha256"]==concept_task_digest(task,config) &&
        bound["time_start_s"]==0 && bound["time_end_s"]==task.duration_s &&
        validated_engineering_upper(name,bound,error) || return false
    if !isempty(selected)
        selected["model_error"]==error && selected["id"]==c["hifi_attachment"] || return false
        if haskey(selected,"corrected_measurements")
            proof=error["validations"][name]
            get(selected,"correction_proof_sha256","")==discovery_contract_digest(proof) || return false
            corrections=get(proof["independent_reference"],"invalidated_measurements",Dict())
            all(id->haskey(corrections,id),selected["corrected_measurements"]) || return false
        end
    end
    actual=hifi_engineering_constraints(Dict(name=>bound),error,c["hifi_attachment"])[name]
    actual==filter(p->first(p)!="selection",c)
end

function verify_discovery_assessment(row,proposal,mission,mission_digest=discovery_mission_digest(mission))
    id=proposal["proposal"]["id"]
    config=get(proposal,"concept",Dict())
    if haskey(config,"radial_dynamics")
        cycle=concept_engineering_contract(config)["radial_cycle"]
        contracts=get(mission,"seed_engineering_contracts",[])
        any(c->get(get(c,"radial_cycle",Dict()),"volume_model",nothing)==cycle["volume_model"],contracts) ||
            throw(ArgumentError("checkpoint radial volume model differs for $id"))
        haskey(mission,"max_pulse_step_attempts") &&
            any(c->get(get(c,"radial_cycle",Dict()),"preparation",nothing)==cycle["preparation"],contracts) ||
            throw(ArgumentError("checkpoint periodic preparation contract differs for $id"))
        # Saved contracts before the format field used the original Euler step.
        # The original mission digest below still binds all saved fields.
        format_matches=any(contracts) do contract
            saved=get(contract,"radial_cycle",nothing)
            saved isa AbstractDict && merge(Dict("step_method"=>"backward_euler"),saved)==cycle
        end
        format_matches ||
            throw(ArgumentError("checkpoint pulse time discretization or cycle contract differs for $id"))
    end
    get(row,"assessment_binding",nothing)==discovery_assessment_binding(proposal,mission,mission_digest) ||
        throw(ArgumentError("checkpoint assessment binding differs for $id"))
    all(get(row,k,nothing)==v for (k,v) in proposal["proposal"]) ||
        throw(ArgumentError("checkpoint assessment lineage differs for $id"))
    for (name,c) in get(row,"constraints",Dict())
        engineering_release(name,c) || continue
        verify_engineering_release(name,c,config,discovery_concept_task(mission)) ||
            throw(ArgumentError("checkpoint engineering validation is missing or stale for $id/$name"))
    end
    evidence=get(row,"effective_evidence",Dict())
    complete=get(get(row,"joint_support_evidence",Dict()),"all_computed",false)===true
    if complete || (haskey(row,"support_plan") && get(evidence,"active_dependencies_known",false)===true)
        task=discovery_concept_task(mission)
        concept_dependency_support_complete(row;task,config) ||
            throw(ArgumentError("checkpoint support disagrees with the mission for $id"))
        cards=get(mission,"model_library_cards",nothing)
        if cards!==nothing && haskey(evidence,"active_dependencies")
            all(get(cards,k,nothing)==v for (k,v) in evidence["active_dependencies"]) ||
                throw(ArgumentError("checkpoint support uses different model cards for $id"))
        end
    end
    shear=get(get(config,"transport",Dict()),"radial_model","")=="classical_shear"
    if get(get(row,"shear_transport_validation",Dict()),"status","")=="independently_enclosed" ||
            (shear && concept_dependency_support_complete(row) &&
             !haskey(get(row,"process_model_gaps",Dict()),SHEAR_PROCESS_CATEGORY))
        shear && concept_dependency_support_complete(row) ||
            throw(ArgumentError("checkpoint shear support is incomplete for $id"))
        # Rebuild any claimed release from the mounted checkpoint index and
        # the current independent reference set, including after withdrawal.
        task=discovery_concept_task(mission)
        claimed=get(row,"shear_transport_validation",Dict())
        observations=[get(s["transport"],"shear_evidence",Dict()) for s in row["support"]]
        cards=get(mission,"model_library_cards",Dict())
        plan=[(;radial=p["radial"],error_sample=p["error_sample"]) for p in row["support_plan"]]
        get(claimed,"status","")=="independently_enclosed" &&
            all(length(get(x,"observations",[]))==s["step_count"]+1 for (x,s) in zip(observations,row["support"])) &&
            all(x->get(x,"status","")=="numerical_only" && haskey(cards,x["card_id"]) &&
                cards[x["card_id"]]==x["card_sha256"],observations) &&
            claimed==shear_observation_review(concept_config(config,task),task,plan,observations) ||
            throw(ArgumentError("checkpoint transport validation is missing or stale for $id"))
    end
    row
end

function discovery_checkpoint_relpath(path,base)
    relative=relpath(abspath(path),abspath(base))
    Sys.iswindows() ? replace(relative,'\\'=>'/') : relative
end

function discovery_checkpoint_path(base,reference)
    native=joinpath(base,reference)
    if !Sys.iswindows() && occursin('\\',reference) && !ispath(native)
        return joinpath(base,replace(reference,'\\'=>'/'))
    end
    native
end

function discovery_checkpoint_source(directory,id,name,read_mission)
    occursin(r"^candidate-[0-9]+$",id) || card_fail("invalid_candidate_path",id)
    visited=Set{String}()
    required=String[]
    while true
        root=abspath(directory)
        path=joinpath(root,id,name)
        isfile(path) && return (;path,required)
        root ∉ visited || card_fail("checkpoint_cycle",root)
        push!(visited,root)
        manifest=joinpath(root,"mission.toml")
        mission=isfile(manifest) ? read_mission(manifest) : Dict()
        base=get(mission,"base_checkpoint",nothing)
        if base===nothing
            isempty(required) || card_fail("missing_checkpoint_receipt","inherited $id/$name")
            return (;path,required)
        end
        digest=get(get(mission,"base_checkpoint_files",Dict()),id*"/"*name,nothing)
        digest===nothing && return (;path,required)
        push!(required,digest)
        directory=discovery_checkpoint_path(root,base)
    end
end

function discovery_checkpoint_file(directory,id,name)
    source=discovery_checkpoint_source(directory,id,name,TOML.parsefile)
    isempty(source.required) || all(==(card_sha(read(source.path))),source.required) ||
        card_fail("checkpoint_receipt_changed","inherited $id/$name")
    source.path
end

function plasma_model_card_usage(compilation,assessment)
    loaded=loaded_model_cards()
    used=Set{String}(m["id"] for m in get(compilation.model.physical_task,"mechanism_modules",[]))
    for op in values(compilation.candidate.operators)
        formula=get(op.metadata,"semantic_formula","")
        haskey(loaded,formula) && push!(used,formula)
    end
    for c in values(get(assessment,"constraints",Dict()))
        model=get(c,"model","")
        haskey(loaded,model) && push!(used,model)
    end
    sort!(collect(used))
end

function discovery_concept_task(mission)
    ConceptTask(;boundary=mission["boundary"],duration_s=mission["duration_s"],step_s=mission["step_s"],
        max_step_attempts=mission["max_step_attempts"],max_iterations=mission["max_iterations"],
        max_pulse_step_attempts=get(mission,"max_pulse_step_attempts",ConceptTask().max_pulse_step_attempts),
        radial_support=Tuple(mission["radial_support"]),joint_support_samples=get(mission,"joint_support_samples",0),
        target_rating_W_m2=mission["target_rating_W_m2"],
        meter_relative_error=mission["meter_relative_error"],
        require_engineering_bounds=get(mission,"require_engineering_bounds",false))
end

function checkpoint_semantic_input(directory,id,task)
    proposal=TOML.parsefile(discovery_checkpoint_file(directory,id,"proposal.toml"))
    proposal_semantic_input(proposal,task)
end

# The planner also needs the binding result. A signed assembly failure can
# carry the exact reduced input of the independent context compiler, even
# though it has no design fingerprint or usable physical trajectory.
function checkpoint_semantic_input(directory,id,task,verified_failure)
    verified_failure===nothing && return (checkpoint_semantic_input(directory,id,task),nothing)
    get(verified_failure,"semantic",nothing),verified_failure["signatures"]
end

function proposal_semantic_input(proposal,task)
    try
        cfg=concept_config(proposal["concept"],task)
        first(concept_shell_input(cfg,CONCEPT_NOMINAL))["semantic"]
    catch err
        err isa Union{SemanticAssemblyError,ArgumentError,DomainError,DimensionMismatch} || rethrow()
        nothing
    end
end

function compile_card_context(sem,id)
    try
        compile_plasma_concept(Dict("semantic"=>sem,"candidate"=>Dict("id"=>id,"name"=>id,"format_version"=>1)))
    catch err
        err isa Union{SemanticAssemblyError,ArgumentError,DimensionMismatch,DomainError} || rethrow()
        nothing
    end
end

function card_process_slots(sem)
    [p for name in ("computed_processes","conserved_processes","algebraic_relations","residual_relations")
        for p in get(sem,name,[]) if card_category(p)!=""]
end
card_category(p)=get(p,"model_card_category",get(p,"required_closure_category",""))

function observation_dependencies(sem,roles)
    observations=get(sem["physical_task"],"physical_observations",Dict())
    byref=Dict("process:"*p["id"]=>p for name in ("computed_processes","conserved_processes")
        for p in get(sem,name,[]))
    stack=String[observations[k]["source"] for k in roles if haskey(observations,k)]
    seen=Set{String}()
    slots=Dict{String,Any}[]
    while !isempty(stack)
        ref=pop!(stack)
        ref in seen && continue
        push!(seen,ref)
        p=get(byref,ref,nothing)
        p===nothing && continue
        isempty(card_category(p)) || push!(slots,p)
        append!(stack,values(p["inputs"]))
    end
    slots
end

function closure_request_signature(p,compilation)
    id=p["id"]
    for (section,key) in (("computed_processes","operator"),("processes","model_operator"),
                          ("algebraic_relations","equation"),("residual_relations","equation"))
        item=get(get(compilation.source_map,section,Dict()),id,Dict())
        haskey(item,key) || continue
        op=compilation.candidate.operators[item[key]]
        core=haskey(item,"baseline_input_types") ? Dict(k=>IR.parse_port_type(v) for (k,v) in item["baseline_input_types"]) : op.inputs
        row=Dict{String,Any}("inputs"=>card_signature(core),"output"=>card_port(only(values(op.outputs)).type),
            "fidelity"=>get(item,"fidelity","candidate-declared closure"))
        if haskey(item,"available_context_types")
            row["available_context_ports"]=card_signature(Dict(k=>IR.parse_port_type(v) for (k,v) in item["available_context_types"]))
        end
        model=get(op.metadata,"semantic_formula","")
        entry=get(IR.semantic_model_registry(),model,nothing)
        if entry!==nothing && !isempty(entry.card_digest)
            row["active_card"]=Dict("id"=>model,"sha256"=>entry.card_digest,"priority"=>entry.contract.priority,
                "source"=>entry.contract.source,"unquantified"=>entry.contract.model_error["unquantified"])
        end
        haskey(p,"expression") && (row["baseline_expression"]=p["expression"])
        return row
    end
    nothing
end

function model_contract_graph(semantic)
    task=semantic["physical_task"]
    reduced=Dict{String,Any}("model_id"=>semantic["model_id"],"physical_task"=>Dict(
        "physical_observations"=>get(task,"physical_observations",Dict()),
        "physical_constraint_models"=>Dict(k=>true for k in keys(get(task,"physical_constraint_models",Dict())))))
    for key in ("computed_processes","conserved_processes","algebraic_relations","residual_relations")
        reduced[key]=map(get(semantic,key,[])) do slot
            row=filter(p->first(p) in ("id","inputs","model_card_category","required_closure_category"),slot)
            if haskey(slot,"available_context_ports")
                row["available_context_ports"]=Dict(k=>true for k in keys(slot["available_context_ports"]))
            end
            row
        end
    end
    reduced
end

function model_contract_snapshot(semantic,compilation)
    reduced=model_contract_graph(semantic)
    reduced["context_compiled"]=compilation!==nothing
    signatures=Dict{String,Any}()
    if compilation!==nothing
        for slot in card_process_slots(semantic)
            signature=closure_request_signature(slot,compilation)
            signature===nothing || (signatures[slot["id"]]=signature)
        end
    end
    Dict("schema"=>2,"model_library_fingerprint"=>model_library_fingerprint(),
        "semantic"=>reduced,"signatures"=>signatures)
end

function usable_contract_snapshot(saved,fingerprint;allow_schema1=false)
    saved isa AbstractDict && get(saved,"model_library_fingerprint",nothing)==fingerprint &&
        get(saved,"signatures",nothing) isa AbstractDict || return nothing
    semantic=get(saved,"semantic",nothing)
    semantic isa AbstractDict || return nothing
    task=get(semantic,"physical_task",nothing)
    task isa AbstractDict && get(task,"physical_observations",nothing) isa AbstractDict &&
        all(k->get(semantic,k,nothing) isa AbstractVector,
            ("computed_processes","conserved_processes","algebraic_relations","residual_relations")) || return nothing
    schema=get(saved,"schema",0)
    allow_schema1 && schema==1 && return saved
    schema==2 && get(semantic,"model_id",nothing) isa AbstractString &&
        get(semantic,"context_compiled",nothing) isa Bool &&
        get(task,"physical_constraint_models",nothing) isa AbstractDict ? saved : nothing
end

function failed_model_contract_snapshot(config,task)
    sem=proposal_semantic_input(Dict("concept"=>config),task)
    if sem===nothing
        return Dict("schema"=>2,"model_library_fingerprint"=>model_library_fingerprint(),
            "semantic_available"=>false,"signatures"=>Dict{String,Any}())
    end
    # Try the same compiler as the legacy matcher. A full candidate failure
    # alone cannot prove how its lean compilation will bind a future card.
    saved=model_contract_snapshot(sem,compile_card_context(sem,sem["model_id"]))
    merge(saved,Dict("semantic_available"=>true))
end

function failed_contract_context(row,fingerprint)
    saved=get(row,"model_contract_failure_snapshot",nothing)
    saved isa AbstractDict && !haskey(row,"fingerprint") && get(row,"bucket","")=="hard_reject" &&
        get(get(row,"candidate_failure",Dict()),"phase","")=="assembly" &&
        get(saved,"schema",0)==2 && get(saved,"model_library_fingerprint",nothing)==fingerprint &&
        get(saved,"signatures",nothing) isa AbstractDict || return nothing
    available=get(saved,"semantic_available",nothing)
    available===true && return usable_contract_snapshot(saved,fingerprint)
    available===false && !haskey(saved,"semantic") && isempty(saved["signatures"]) ? saved : nothing
end

function constraint_request_signature(target)
    c=get(IR.physical_constraint_registry(),target,nothing)
    c===nothing && return nothing
    ports=Accounting.physical_prediction_ports(c)
    Dict{String,Any}("inputs"=>card_signature(Dict(k=>TypeSpec(u,:scalar) for (k,u) in ports)),
        "output"=>card_port(TypeSpec(c.unit,:scalar)),
        "domain"=>Dict(k=>collect(v) for (k,v) in c.domain if haskey(ports,k)),
        "category"=>c.category,"activation"=>c.activation,"comparison"=>c.comparison,"threshold"=>c.threshold,
        "fidelity"=>c.fidelity)
end

function registered_closure_signatures(category)
    [Dict("inputs"=>card_signature(c.input_types),"output"=>card_port(c.output_type),
        "domain"=>c.applicability,"fidelity"=>c.fidelity)
        for c in sort!([entry.contract for entry in values(IR.semantic_model_registry()) if
            entry.contract.category==category && isempty(entry.card_digest)];by=c->c.id)]
end

function unresolved_engineering_inputs(config)
    g=get(config,"geometry",Dict())
    missing=Tuple{String,String,String,Dict{String,Any}}[]
    g isa AbstractDict && all(k->haskey(g,k),("curve_coils","radial_build","magnet_engineering")) || return missing
    sol=get(config,"sol_two_zone",nothing)
    current=get(g,"plasma_current_A",0)
    if get(g,"metric","")=="toroidal" && finite_concept_value(current) && iszero(current) &&
            haskey(g,"toroidal_equilibrium") && sol isa AbstractDict && haskey(config,"target")
        target=config["target"]
        geometry_sha=vacuum_sol_geometry_digest(g,target)
        connection=get(sol,"vacuum_open_connection",nothing)
        if !(connection isa AbstractDict && get(connection,"geometry_sha256",nothing)==geometry_sha)
            push!(missing,("vacuum_open_field_connection",
                "The current-free core needs a connection to a physical collector on its open field lines.",
                "Trace the represented closed region and the open exhaust tubes on the same winding and collector geometry.",
                Dict{String,Any}("geometry_sha256"=>geometry_sha,
                    "geometry"=>g,"target"=>target,"bind_at"=>"sol_two_zone.vacuum_open_connection",
                    "response_ports"=>Dict("upstream_area_m2"=>"m^2","connection_length_m"=>"m",
                        "geometry_sha256"=>"digest","source"=>"reference"))))
        end
    end
    fuel=get(config,"fuel_mixture",nothing)
    if fuel isa AbstractDict
        births=shell_mixture_neutron_births(shell_fuel_mixture(fuel))
        if length(births)==1
            channel,energy=only(births)
            neutron_response_matches(get(g,"neutron_transport",nothing),channel,energy) && return missing
            push!(missing,("reaction_neutron_transport",
                "The represented neutron-producing reaction needs first-wall, blanket, shield and winding responses.",
                "Validate the response at the active neutron birth energy for the represented materials and geometry.",
                Dict{String,Any}("reaction_channel"=>String(channel),"source_neutron_energy_eV"=>energy,
                    "geometry"=>g,"shell_grid"=>config["run"],"bind_at"=>"geometry.neutron_transport",
                    "response_ports"=>Dict("reaction_channel"=>"identifier","source_neutron_energy_eV"=>"eV",
                        "first_wall_removal_m_inv"=>"1/m","blanket_removal_m_inv"=>"1/m","shield_removal_m_inv"=>"1/m",
                        "winding_removal_m_inv"=>"1/m","source"=>"reference","relative_error"=>"1",
                        "irradiation_time_s"=>"s","poloidal_panels"=>"1","toroidal_panels"=>"1",
                        "tritons_per_blanket_collision"=>"1"))))
        end
    end
    missing
end

"""In-process candidate signature cache. The digest keys bind both raw receipts and the active library."""
mutable struct ModelContractRequestCache
    entries::Dict{String,Any}
    assembled::Int
    hits::Int
end
ModelContractRequestCache()=ModelContractRequestCache(Dict{String,Any}(),0,0)

function request_receipts(derive,cache,directory,id,context,read_mission)
    sources=map(("proposal.toml","assessment.toml")) do name
        discovery_checkpoint_source(directory,id,name,read_mission)
    end
    stamp(source)=let info=stat(source.path)
        (source.path,source.required,info.mtime,info.size)
    end
    stat_stamp=map(stamp,sources)
    existing=get(cache.entries,id,nothing)
    if existing!==nothing && existing.key[3]==context && existing.stat_stamp==stat_stamp
        cache.hits+=1
        return existing.derived
    end
    bytes=map(s->read(s.path),sources)
    digests=map(card_sha,bytes)
    for (source,digest) in zip(sources,digests)
        all(==(digest),source.required) || card_fail("checkpoint_receipt_changed",source.path)
    end
    map(stamp,sources)==stat_stamp || card_fail("checkpoint_receipt_changed","$id changed during signature refresh")
    key=(digests...,context)
    derived=if existing!==nothing && existing.key==key
        cache.hits+=1
        existing.derived
    else
        row=TOML.parse(String(bytes[2]))
        # A released interval depends on mutable external originals, not
        # only on these two files. Revisit it even on byte-identical reuse.
        if uses_independent_release(row)
            delete!(cache.entries,id)
            return derive(TOML.parse(String(bytes[1])),row)
        end
        derive(TOML.parse(String(bytes[1])),row)
    end
    cache.entries[id]=(;key,stat_stamp,derived)
    derived
end

"""Consume the sparse or legacy summary and the original per-candidate receipts."""
function model_contract_requests(directory::AbstractString;attempt_budget=8,cache=nothing,summary=nothing)
    attempt_budget>0 || card_fail("round_budget","attempt budget must be positive")
    summary=@something summary TOML.parsefile(joinpath(directory,"summary.toml"))
    mission=TOML.parsefile(joinpath(directory,"mission.toml"))
    task=discovery_concept_task(mission)
    requests=Dict{Tuple{String,String},ModelContractRequest}()
    context=(get(mission,"model_library_fingerprint",""),model_library_fingerprint(),
        discovery_mission_digest(mission))
    working=cache===nothing ? ModelContractRequestCache() : cache
    if cache!==nothing
        cache.hits=cache.assembled=0
    end
    entries=Dict{String,Any}()
    manifests=Dict(joinpath(abspath(directory),"mission.toml")=>mission)
    read_mission(path)=get!(() -> TOML.parsefile(path),manifests,path)
    demanded=Set(id for d in get(summary,"model_gap_demand",[]) for id in d["examples"])
    function entry(id)
        get!(entries,id) do
            needs_graph=id in demanded
            request_receipts(working,directory,id,(context,needs_graph),read_mission) do proposal,row
                assembly_failure=task.require_engineering_bounds && get(row,"bucket","")=="hard_reject" &&
                    get(get(row,"candidate_failure",Dict()),"phase","")=="assembly"
                complete=get(get(row,"joint_support_evidence",Dict()),"all_computed",false)===true
                (complete || cache!==nothing || assembly_failure || uses_independent_release(row)) &&
                    verify_discovery_assessment(row,proposal,mission,context[3])
                supports=[s["temperatures"] for s in get(row,"support",[]) if haskey(s,"temperatures")]
                thermal=isempty(supports) ? nothing : Dict(k=>collect(extrema(v for s in supports if haskey(s,k)
                    for v in s[k])) for k in union(keys.(supports)...))
                data=Dict{Any,Any}(:thermal_support=>thermal,:gaps=>Dict(
                    k=>row[k] for k in ("process_model_gaps","constraint_model_gaps") if haskey(row,k)))
                if needs_graph
                    saved=usable_contract_snapshot(get(row,"model_contract_snapshot",nothing),context[1];allow_schema1=true)
                    saved===nothing && (saved=failed_contract_context(row,context[1]))
                    if cache!==nothing && saved!==nothing && context[1]==context[2]
                        data[:semantic],data[:signatures]=get(saved,"semantic",nothing),saved["signatures"]
                    else
                        working.assembled+=1
                        sem=proposal_semantic_input(proposal,task)
                        compiled=sem===nothing ? nothing : compile_card_context(sem,id)
                        if complete && context[1]==context[2] && compiled!==nothing &&
                                isempty(get(get(row,"effective_evidence",Dict()),"attachments",Dict()))
                            concept_dependency_support_complete(row;task,config=proposal["concept"],compilation=compiled) ||
                                throw(ArgumentError("model request support differs from compiled operators for $id"))
                        end
                        data[:signatures]=compiled===nothing ? Dict() :
                            Dict(p["id"]=>closure_request_signature(p,compiled) for p in card_process_slots(sem))
                        data[:semantic]=sem===nothing || cache===nothing ? sem : model_contract_graph(sem)
                    end
                end
                if assembly_failure
                    inputs=try
                        gaps=unresolved_engineering_inputs(proposal["concept"])
                        foreach(gap->require_portable_card(last(gap)),gaps)
                        gaps
                    catch err
                        err isa Union{ArgumentError,KeyError,DomainError,DimensionMismatch,SemanticAssemblyError} || rethrow()
                        ()
                    end
                    data[:engineering]=inputs
                    data[:binding]=row["assessment_binding"]
                end
                data
            end
        end
    end
    signature(id,p)=get(entry(id)[:signatures],p["id"],nothing)
    candidate_seen=Dict{Tuple{String,String},Set{String}}()
    signatures_seen=Dict{Tuple{String,String},Set{Any}}()
    registered_seen=Set{Tuple{String,String}}()
    function add!(kind,target,id,gap,sig,trigger)
        key=(kind,target)
        req=get!(requests,key) do
            ModelContractRequest(kind,target,String[],Dict{String,Any}("signatures"=>Dict{String,Any}[],
                "missing_physics"=>String[],"required_validation"=>String[],
                "trigger_gaps"=>String[],"trajectory_support"=>Dict{String,Any}(),"active_cards"=>Dict{String,Any}(),
                "attempt_budget"=>attempt_budget,
                "verification"=>["typed SI ports","executable domain and asymptotic limits",
                    "conservation through existing incidence","independent held-out reference points"]))
        end
        seen=get!(Set{String},candidate_seen,key)
        id in seen || (push!(seen,id); push!(req.candidates,id))
        if sig!==nothing
            signatures=get!(Set{Any},signatures_seen,key)
            sig in signatures || (push!(signatures,sig); push!(req.details["signatures"],sig))
        end
        if haskey(gap,"card_digest")
            req.details["active_cards"][id]=Dict("id"=>gap["card_id"],"sha256"=>gap["card_digest"],
                "priority"=>gap["card_priority"],"source"=>gap["source"])
        end
        for key in ("missing_physics","required_validation")
            value=get(gap,key,nothing)
            card_text(value) && !(value in req.details[key]) && push!(req.details[key],value)
        end
        trigger in req.details["trigger_gaps"] || push!(req.details["trigger_gaps"],trigger)
        support=entry(id)[:thermal_support]
        support===nothing || (req.details["trajectory_support"][id]=support)
        req
    end
    for demand in get(summary,"model_gap_demand",[])
        kind=get(demand,"kind",haskey(demand,"category") && !haskey(demand,"constraint") ? "process_closure" : "physical_constraint")
        target=haskey(demand,"target") ? demand["target"] : demand[kind=="physical_constraint" ? "constraint" : "category"]
        examples=String.(demand["examples"])
        length(unique(examples))==get(demand,"count",length(examples)) ||
            card_fail("demand_frequency","inconsistent examples for $target")
        for id in sort!(unique(examples))
            field=kind=="physical_constraint" ? "constraint_model_gaps" : "process_model_gaps"
            data=entry(id)
            gap=get(get(data[:gaps],field,Dict()),target,get(demand,"requirement",Dict()))
            sem=data[:semantic]
            if kind=="physical_constraint"
                haskey(gap,"card_digest") && !get(gap,"requires_higher_fidelity_card",false) && continue
                sig=constraint_request_signature(target)
                req=add!(kind,target,id,gap,sig,target)
                sem===nothing && continue
                available=get!(data,:observation_ports) do
                    observations=get(sem["physical_task"],"physical_observations",Dict())
                    limit_sources=Accounting.constraint_limit_sources(observations)
                    Dict(k=>Dict("unit"=>v["unit"],"shape"=>"scalar") for (k,v) in observations
                        if !Accounting.constraint_limit_port(k) && haskey(v,"unit") && v["source"] ∉ limit_sources)
                end
                get!(req.details,"observation_ports_by_candidate",Dict{String,Any}())[id]=sort!(collect(keys(available)))
                merge!(get!(req.details,"observation_ports",Dict{String,Any}()),available)
                roles=sig===nothing ? String[] : collect(keys(sig["inputs"]))
                sig!==nothing && haskey(WINDING_REPLENISHMENT_SLOTS,target) && sig["threshold"] isa String &&
                    push!(roles,sig["threshold"])
                dependencies=get!(() -> observation_dependencies(sem,roles),data,(:dependencies,target))
                for p in dependencies
                    if haskey(WINDING_REPLENISHMENT_SLOTS,target)
                        card_category(p)==WINDING_REPLENISHMENT_SLOTS[target] || continue
                    end
                    sig=signature(id,p)
                    category=card_category(p)
                    active=sig===nothing ? nothing : get(sig,"active_card",nothing)
                    # An active first-generation oracle is not evidence that
                    # the related constraint is resolved. Keep that measured
                    # demand as a typed second-generation request. Do not
                    # turn ordinary active analytic closures into new jobs.
                    active===nothing || category in ORACLE_REPLENISHMENT_SLOTS || continue
                    process_gap=active===nothing ? gap : merge(gap,Dict(
                        "card_id"=>active["id"],"card_digest"=>active["sha256"],
                        "card_priority"=>active["priority"],"source"=>active["source"]))
                    add!("process_closure",category,id,process_gap,sig,target)
                end
            elseif kind=="process_closure"
                req=add!(kind,target,id,gap,nothing,target)
                if (kind,target) ∉ registered_seen
                    push!(registered_seen,(kind,target))
                    registered=registered_closure_signatures(target)
                    append!(req.details["signatures"],registered)
                    union!(get!(Set{Any},signatures_seen,(kind,target)),registered)
                end
                if sem!==nothing
                    slots=get!(() -> card_process_slots(sem),data,:slots)
                    for p in filter(p->card_category(p)==target,slots)
                        add!(kind,target,id,gap,signature(id,p),target)
                    end
                end
            else
                card_fail("invalid_demand_kind",kind)
            end
        end
    end
    if task.require_engineering_bounds
        for id in get(summary,"hard_reject",String[])
            data=entry(id)
            for (target,missing,validation,inputs) in get(data,:engineering,())
                gap=Dict("missing_physics"=>missing,"required_validation"=>validation)
                req=add!("engineering_input",target,id,gap,nothing,target)
                bound=merge(inputs,Dict("assessment_binding"=>data[:binding]))
                get!(req.details,"candidate_inputs",Dict{String,Any}())[id]=bound
            end
        end
    end
    rows=collect(values(requests))
    for r in rows
        sort!(r.candidates)
        sort!(r.details["trigger_gaps"])
        unique!(r.details["signatures"])
        r.details["replenishment_route"]=replenishment_route(r.kind,r.target,r.details["signatures"])
        r.details["replenishment_tier"]=replenishment_tier(r)
        haskey(r.details,"observation_ports") &&
            (r.details["observation_roles"]=sort!(collect(keys(r.details["observation_ports"]))))
        r.details["candidate_operating_envelope"]=r.details["trajectory_support"]
        r.details["holdout_domain_basis"]=r.kind=="engineering_input" ?
            "Independent evidence must match the submitted geometry and source channel." :
            "Independent references support the card's declared physical domain. "*
                "Candidates outside that domain continue to report an applicability gap."
    end
    # A cache is scoped to one active checkpoint/pool. Drop abandoned rows.
    filter!(p->haskey(entries,first(p)),working.entries)
    sort!(rows;by=r->(REPLENISHMENT_TIER_RANK[r.details["replenishment_tier"]],-length(r.candidates),r.kind,r.target))
end

function compatible_process_card_signature(sig,inputs,output)
    core=sig["inputs"]
    context=get(sig,"available_context_ports",Dict())
    ports=merge(core,context)
    same_port(a,b)=IR._compatible(a,b) && a.physical.unit==b.physical.unit
    isempty(intersect(keys(core),keys(context))) && issubset(keys(core),keys(inputs)) &&
        all(k->haskey(ports,k) && (!haskey(context,k) || !IR._sem_context_is_limit(k,k,Dict())) &&
            same_port(inputs[k],card_type(ports[k];pointwise=true)),keys(inputs)) &&
        same_port(output,card_type(sig["output"];pointwise=true))
end

function validate_request_signature(request::ModelContractRequest,kind,target,inputs,output,formula,points)
    card_replaceable(request) || card_fail("external_verification",request.target)
    (request.kind,request.target)==(kind,target) || card_fail("request_target","card target differs from the request")
    matching=filter(request.details["signatures"]) do sig
        kind=="process_closure" && return compatible_process_card_signature(sig,inputs,output)
        ports=sig["inputs"]
        all(k->haskey(inputs,k) && IR._compatible(inputs[k],card_type(ports[k])),keys(ports)) &&
            IR._compatible(output,card_type(sig["output"]))
    end
    isempty(matching) && card_fail("request_signature","no compatible request signature")
    if kind=="physical_constraint"
        available=get(request.details,"observation_ports_by_candidate",nothing)
        if available!==nothing
            any(roles->all(k->haskey(first(matching)["inputs"],k) || k in roles,keys(inputs)),values(available)) ||
                card_fail("unbound_observation","no affected candidate carries the complete prediction binding")
        else
            roles=get(request.details,"observation_roles",nothing)
            roles===nothing || all(k->haskey(first(matching)["inputs"],k) || k in roles,keys(inputs)) ||
                card_fail("unbound_observation","new observation role is absent from the affected candidates")
        end
    end
    for sig in matching
        haskey(sig,"baseline_expression") || continue
        nodes,root=IR._sem_process_expression(target,sig["baseline_expression"])
        IR._card_expression_identity(nodes,root)==formula.identity &&
            card_fail("unchanged_model","card repeats the candidate's typed closure")
        changed=any(points) do x
            concrete=Dict(k=>TypeSpec(t.unit,t.shape,IR._runtime_physical_type(t,x[k])) for (k,t) in inputs)
            modeled=formula.evaluate(x)
            result_type=TypeSpec(output.unit,output.shape,IR._runtime_physical_type(output,modeled))
            probe=HyperOperator(target,"G1",:ast,concrete,Dict("value"=>PortSpec(result_type,nothing)),nodes,root)
            !isapprox(IR._value_ast(probe,root,x),modeled;rtol=1e-12,atol=0)
        end
        changed ||
            card_fail("unchanged_model","typed closure agrees with the baseline on all holdouts")
    end
end

function model_library_delta(directory,previous)
    index=library_index(directory)
    raw=library_bytes(directory,index)
    all(get(index,k,nothing)==v for (k,v) in previous) ||
        card_fail("non_additive_library_change","a model was removed or edited; start a new search round")
    [raw[id] for id in sort!(collect(setdiff(keys(index),keys(previous))))]
end

function affected_model_cards(cards,sem;existing=[],signatures=nothing)
    sem===nothing && return String[]
    task=sem["physical_task"]
    obs=get(task,"physical_observations",Dict())
    explicit=get(task,"physical_constraint_models",Dict())
    slots=card_process_slots(sem)
    selected=Dict{Tuple{String,String},Tuple{Int,String}}()
    matching_process_cards=Dict{Tuple{String,String},Vector{String}}()
    scoped_cards=Set{String}()
    compiled=Ref{Any}(missing)
    function matches(p,card)
        core=keys(p["inputs"])
        context=keys(get(p,"available_context_ports",Dict()))
        ports=keys(card["inputs"])
        card_category(p)==card["category"] && issubset(core,ports) && issubset(ports,union(core,context)) &&
            !any(Accounting.constraint_limit_port,setdiff(ports,core)) || return false
        contract=if signatures===nothing
            ismissing(compiled[]) && (compiled[]=compile_card_context(sem,sem["model_id"]))
            compiled[]===nothing && return isempty(setdiff(ports,core))
            closure_request_signature(p,compiled[])
        else
            get(sem,"context_compiled",true) || return isempty(setdiff(ports,core))
            get(signatures,p["id"],nothing)
        end
        contract===nothing && return true
        compatible_process_card_signature(contract,Dict(k=>card_type(v;pointwise=true) for (k,v) in card["inputs"]),
            card_type(card["outputs"]["value"];pointwise=true))
    end
    target(card)=card["kind"]=="physical_constraint" ? get(card,"replaces_constraint_id","") : get(card,"category","")
    changed=Set((c["kind"],target(c)) for c in cards)
    for card in [existing;cards]
        kind=card["kind"]
        (kind,target(card)) in changed || continue
        function select!(slot)
            key=(kind,slot)
            priority=card["priority"]
            priority>get(selected,key,(typemin(Int),""))[1] && (selected[key]=(priority,card["id"]))
        end
        if kind=="physical_constraint"
            constraint=card["replaces_constraint_id"]
            !haskey(explicit,constraint) && all(in(keys(obs)),keys(card["inputs"])) && select!(constraint)
        elseif kind=="process_closure"
            for p in slots
                matches(p,card) || continue
                select!(p["id"])
                push!(get!(Vector{String},matching_process_cards,(kind,p["id"])),card["id"])
                get(card,"verification_tier","")=="oracle_calibrated" && push!(scoped_cards,card["id"])
            end
        end
    end
    current=Set(last.(values(selected)))
    # A typed priority winner can be excluded by the host's static physics.
    # Reevaluate possible lower-priority bindings under the mounted registry.
    for (slot,(_,id)) in selected
        id in scoped_cards && union!(current,matching_process_cards[slot])
    end
    sort!([card["id"] for card in cards if card["id"] in current])
end

function write_model_toml(path,row)
    temp,io=mktemp(dirname(path))
    try
        TOML.print(io,row;sorted=true)
        close(io)
        Base.Filesystem.rename(temp,path)
    finally
        isopen(io) && close(io)
        isfile(temp) && rm(temp)
    end
end

"""Validate staged cards against requests and publish at most one per target per round."""
function replenish_model_library!(requests,staged,directory;attempt_budget=8)
    attempt_budget>0 || card_fail("round_budget","attempt budget must be positive")
    source=realpath(staged)
    ispath(directory) && realpath(directory)==source &&
        card_fail("staging_isolation","staged and published directories must be distinct")
    requests=filter(card_replaceable,requests)
    requested=Dict((r.kind,r.target)=>r for r in requests)
    lock(current_registry_context().lock) do
        index=isfile(joinpath(directory,"library.toml")) ? library_index(directory) : Dict{String,String}()
        attachment_index=hifi_attachment_index(directory)
        new_attachments=Dict{String,Vector{UInt8}}()
        accepted=Set{Tuple{String,String}}()
        published=isempty(index) ? Dict() : library_bytes(directory,index)
        cards=NamedTuple[prepare_model_card(raw,index[id];published_process=true) for (id,raw) in published if !haskey(loaded_model_cards(),id)]
        new_cards=Dict{String,Vector{UInt8}}()
        attempts=Dict{String,Any}[]
        used=Dict{Tuple{String,String},Int}()
        paths=filter(p->endswith(p,".toml") && isfile(p) && !islink(p),readdir(source;join=true))
        for path in Iterators.take(paths,attempt_budget)
            row=Dict{String,Any}("draft"=>basename(path),"status"=>"rejected")
            try
                bytes=read(path)
                raw=TOML.parse(String(copy(bytes)))
                kind=raw["kind"]
                if kind=="hifi_attachment_record"
                    card=prepare_hifi_attachment(raw,card_content_digest(bytes))
                    haskey(attachment_index,card.id) && card_fail("duplicate_id",card.id)
                    attachment_index[card.id]=card.digest
                    new_attachments[card.id]=bytes
                    merge!(row,Dict("status"=>"accepted","id"=>card.id,"sha256"=>card.digest,
                        "kind"=>card.kind,"target"=>card.target,"verification_tier"=>card.tier))
                    push!(attempts,row)
                    continue
                end
                target=kind=="physical_constraint" ? raw["replaces_constraint_id"] : raw["category"]
                key=(kind,target)
                row["kind"],row["target"]=key
                request=get(requested,key,nothing)
                request!==nothing || card_fail("unrequested_card","no active request for $target")
                priority_floor=maximum((c["priority"] for c in values(get(request.details,"active_cards",Dict())));init=0)
                raw["priority"]>priority_floor ||
                    card_fail("priority_conflict","draft must outrank the active card requested for replacement")
                used[key]=get(used,key,0)+1
                used[key]<=request.details["attempt_budget"] || card_fail("gap_budget","attempt cap for $target reached")
                key ∉ accepted || card_fail("gap_already_filled","this round accepted a card for $target")
                haskey(index,raw["id"]) && card_fail("duplicate_id",raw["id"])
                card=prepare_model_card(raw,card_content_digest(bytes);request)
                model_card_conflicts([loaded_card_priorities();cards;card])
                push!(cards,card)
                index[card.id]=card.digest
                new_cards[card.id]=bytes
                push!(accepted,key)
                merge!(row,Dict("status"=>"accepted","id"=>card.id,"sha256"=>card.digest,"holdouts"=>card.evidence,
                    "verification_tier"=>card.tier,"model_form_status"=>card.form_status))
                card.kind=="mechanism_module" && (row["isolated_host"]=card.audit)
            catch err
                err isa Union{ArgumentError,KeyError,DimensionMismatch,DomainError,TypeError,MethodError,TOML.ParserError} || rethrow()
                merge!(row,card_rejection(err))
            end
            push!(attempts,row)
        end
        if !isempty(new_attachments)
            folder=joinpath(directory,"attachments")
            mkpath(folder)
            for (id,bytes) in new_attachments
                path=joinpath(folder,id*".toml")
                isfile(path) && read(path)!=bytes && card_fail("unindexed_card_conflict",id)
                isfile(path) || write(path,bytes)
            end
        end
        if !isempty(new_cards) || !isempty(new_attachments)
            mkpath(directory)
            for (id,bytes) in new_cards
                path=joinpath(directory,id*".toml")
                if isfile(path)
                    read(path)==bytes || card_fail("unindexed_card_conflict",id)
                else
                    write(path,bytes)
                end
            end
            metadata=Dict{String,Any}("schema"=>1,"cards"=>index)
            isempty(attachment_index) || (metadata["attachments"]=attachment_index)
            write_model_toml(joinpath(directory,"library.toml"),metadata)
        end
        Dict("attempts"=>attempts,"attempt_budget"=>attempt_budget,"budget_exhausted"=>length(paths)>length(attempts),
            "accepted_count"=>length(accepted),"accepted_attachments"=>length(new_attachments),
            "model_library_fingerprint"=>model_library_fingerprint(index),
            "unfilled_gap"=>[Dict("kind"=>r.kind,"target"=>r.target,"count"=>length(r.candidates))
                for r in requests if (r.kind,r.target) ∉ accepted])
    end
end
