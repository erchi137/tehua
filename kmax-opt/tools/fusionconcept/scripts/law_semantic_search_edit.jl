using FusionConceptStage01, TOML, Random, SHA
const F=FusionConceptStage01
include("law_semantic_rejected_transfer.jl")
include("law_semantic_rigid_translation_edit.jl")
include("law_semantic_prescribed_flow_edit.jl")
include("law_semantic_diagnostic_edits.jl")
include("law_semantic_geometry_parameter_edit.jl")
include("law_semantic_mechanism_declarations.jl")
include("law_semantic_conserved_closure_alternatives.jl")
include("law_semantic_component_assembly.jl")
include("law_semantic_component_signal_edits.jl")

const SEARCH_EDIT_INCLUDES=true
include("law_semantic_optional_edit.jl")
include("law_semantic_transfer_crossover.jl")
include("law_semantic_recovery_insert.jl")
include("law_native_search_edits.jl")

function downstream(compilation, start, target)
    candidate=compilation.candidate
    pending=[start]; seen=Set{String}()
    while !isempty(pending)
        id=pop!(pending); id==target && return true
        id in seen && continue
        push!(seen,id)
        append!(pending,[e.target.operator for e in candidate.connections if e.source.operator==id])
        # A differential equation changes its state in the subsequent solve;
        # include that dynamic dependency as well as direct graph edges.
        for row in values(compilation.source_map["stores"])
            get(row,"residual_equation","")==id || continue
            push!(pending,String(row["state_operator"]))
        end
    end
    false
end

function mechanism_edit_input(input,raw=TOML.parsefile(input))
    overlay_path=get(ENV,"FUSIONCONCEPT_MECHANISM_INTERFACE_OVERLAY","")
    isempty(overlay_path) && return raw,F.load_semantic_candidate(input)
    bytes=read(input);raw=TOML.parse(String(copy(bytes)))
    original=F.load_semantic_candidate(input)
    merge_semantic_interface_overlay!(raw,bytes,overlay_path)
    updated=F.lower_semantic_model(raw)
    semantic_edit_graph_equal(original.candidate,updated.candidate) ||
        throw(ArgumentError("mechanism interface overlay changes the physical graph"))
    raw,updated
end

function completed_edit_counts()
    counts=Dict{String,Int}()
    for item in filter(!isempty,split(get(ENV,"FUSIONCONCEPT_EDIT_USAGE",""),','))
        parts=split(item,'=';limit=2);length(parts)==2 || error("invalid edit usage record")
        count=parse(Int,parts[2]);count>=0 || error("invalid edit usage count")
        counts[String(parts[1])]=count
    end
    counts
end

function edit(args)
    length(args)>=9 && (length(args)-9)%3==0 || error("usage: INPUT RESULT OUTPUT DECISION SEED G1_COUNT G2_COUNT G3_COUNT SUPPRESSED [PROCESS PORT SOURCE]...")
    input,result,out,decision,seed=args[1:5]
    usage=Dict("G1"=>parse(Int,args[6]),"G2"=>parse(Int,args[7]),"G3"=>parse(Int,args[8]))
    all(>=(0),values(usage)) || error("layer counts must be nonnegative")
    suppressed=Set(filter(x->!isempty(x),split(args[9],',')))
    visited=Set((args[i],args[i+1],args[i+2]) for i in 10:3:length(args))
    declaration=TOML.parsefile(input)
    if haskey(declaration,"semantic_graph")
        ispath(decision) && error("refusing to overwrite native edit decision")
        prior=TOML.parsefile(result)
        return edit_native_search_graph(input,declaration,prior,out,decision,seed,usage,suppressed,visited)
    end
    ispath(out) && error("refusing to overwrite offspring")
    prior=TOML.parsefile(result)
    raw,comp=mechanism_edit_input(input,declaration);model=comp.model
    report=get(prior,"semantic_reference",Dict())
    caps=get(report,"capabilities",Dict())
    diagnostic_objective=get(ENV,"FUSIONCONCEPT_DIAGNOSTIC_OBJECTIVE","")
    if !isempty(diagnostic_objective)
        evaluated_diagnostic_parent(model.physical_task,report,prior,TOML.parsefile(input),diagnostic_objective) ||
            error("parent lacks a verified declared diagnostic objective")
    else
        (get(get(caps,"full_evaluation",Dict()),"status","")=="computed_for_declared_task" ||
            (F.IR.system_uses_fusion_q(model.physical_task) && get(caps,"fusion_exploration_ready",false)===true)) ||
            error("parent lacks complete declared task evaluation")
    end
    causes=get(get(report,"failure_feedback",Dict()),"causes",Any[])
    targets=String[]; affected_stores=Set{String}()
    for cause in causes
        sid=String(get(cause,"editable_source","")); isempty(sid) || push!(affected_stores,sid)
        inventories=get(cause,"editable_inventories",Dict())
        inventories isa AbstractDict && union!(affected_stores,String.(keys(inventories)))
        get(cause,"kind","")=="engineering_limit_exceeded" || continue
        row=get(comp.source_map["stores"],sid,nothing)
        row isa AbstractDict && haskey(row,"residual_equation") && push!(targets,String(row["residual_equation"]))
    end
    choices=NamedTuple[];rejected=Dict{String,Any}[]
    for site in semantic_g3_editable_positions(comp)
        startswith(site.current_source,"store:") || continue
        oldid=site.current_source[7:end]; haskey(model.stores,oldid) || continue
        old=model.stores[oldid]
        old.account_class in ("sensor_state","actuator_state") || continue
        operator=String(comp.source_map["computed_processes"][site.process_id]["operator"])
        relevant=any(t->downstream(comp,operator,t),targets)
        for source in site.compatible_sources
            (site.process_id,site.input_port,source) in visited && continue
            startswith(source,"store:") || continue
            id=source[7:end]; haskey(model.stores,id) || continue
            new=model.stores[id]
            new.account_class==old.account_class && new.quantity==old.quantity && new.layer==old.layer || continue
            try
                child=semantic_rewire_g3(comp,site.process_id,site.input_port,source)
                push!(choices,(kind="G3",process=site.process_id,port=site.input_port,old=site.current_source,
                    source=source,relevant=relevant,child=child,match=nothing,new_connection=true))
            catch err
                err isa ArgumentError || rethrow()
            end
        end
    end
    childid=splitext(basename(out))[1]
    for match in F.IR.semantic_thermal_transfer_matches(comp)
        source=match.from_store*"->"*match.to_store
        any(v->v[2]=="insert_thermal_transfer" && v[3]==source,visited) && continue
        try
            child=F.IR.semantic_insert_thermal_transfer(comp,match;child_id=childid)
            relevant=match.from_store in affected_stores || match.to_store in affected_stores
            push!(choices,(kind="G1",process=match.donor,port="insert_thermal_transfer",old="absent",
                source=source,relevant=relevant,child=child,match=match,new_connection=true))
        catch err
            err isa Union{ArgumentError,F.SemanticAssemblyError,DimensionMismatch} || rethrow()
            rejected_path=splitext(out)[1]*".rejected-$(length(rejected)+1).toml"
            save_rejected_thermal(raw,model,match,rejected_path)
            failure=Dict{String,Any}("rule"=>"insert_typed_thermal_transfer","process"=>match.donor,
                "from"=>match.from_store,"to"=>match.to_store,
                "input_path"=>abspath(rejected_path),
                "code"=>err isa F.SemanticAssemblyError ? err.code : "incompatible_structure",
                "reason"=>sprint(showerror,err))
            if err isa F.SemanticAssemblyError && haskey(err.details,"observations")
                failure["selection_diagnostics"]=Dict("observations"=>err.details["observations"])
            end
            push!(rejected,failure)
        end
    end
    mechanism_choices,mechanism_rejected=semantic_declared_mechanism_choices(comp,raw,childid,visited,affected_stores)
    append!(choices,mechanism_choices);append!(rejected,mechanism_rejected)
    append!(choices,semantic_conserved_closure_alternatives(comp,raw,visited,affected_stores))
    component_choices,component_rejections=semantic_component_assembly_choices(comp,raw,childid,visited,affected_stores)
    append!(choices,component_choices);append!(rejected,component_rejections)
    surface_raw=get(raw["semantic"],"g2_surface",nothing)
    if surface_raw isa AbstractDict
        for match in F.IR.semantic_revolved_geometry_matches(comp)
            String(get(surface_raw,"id",""))==match.source_id || continue
            port="profile_$(match.axis)_$(match.knot)";source=string(match.displacement)
            (match.source_id,port,source) in visited && continue
            edited=F.IR.semantic_reshape_revolved(comp,match)
            relevant=edited.initial_magnetic_energy_store in affected_stores || any(s->s in affected_stores,edited.current_states)
            push!(choices,(kind="G2",process=match.source_id,port=port,old="physical_profile",
                source=source,relevant=relevant,child=edited,match=match))
        end
    end
    opportunities_path=get(ENV,"FUSIONCONCEPT_EDIT_OPPORTUNITIES","")
    external=isempty(opportunities_path) ? Dict() : TOML.parsefile(opportunities_path)
    for option in get(external,"extensions",[])
        port=option["operation"]
        push!(choices,(kind="G1",process=option["process"],port=port,old="absent",
            source=option["source"],relevant=option["relevant"],child=nothing,match=option,subkind="extension"))
    end
    if haskey(external,"ancestor")
        optional,rejections=optional_transfer_choices(TOML.parsefile(external["ancestor"]),raw,comp,affected_stores,visited,out;rejected_offset=length(rejected))
        for option in optional
            port=option.kind=="remove" ? "remove_optional_transfer" : "replace_optional_transfer"
            push!(choices,(kind="G1",process=option.old,port=port,old=option.old,
                source=option.source,relevant=option.relevant,child=nothing,match=option,subkind="optional"))
        end
        for failure in rejections
            failure["rule"]="replace_optional_thermal_transfer"
            push!(rejected,failure)
        end
    end
    for (rule,layer,variants) in (
            ("scale_declared_geometry_parameter","G2",semantic_geometry_parameter_variants(raw)),
            ("prescribed_cell_velocity_scale","G3",prescribed_flow_variants(raw)),
            ("prescribed_deposition_shutoff","G3",prescribed_deposition_shutoffs(raw)),
            ("prescribed_uniform_boundary_scale","G3",prescribed_boundary_variants(raw)))
        for variant in variants
            (variant.process,variant.port,variant.source) in visited && continue
            push!(choices,(kind=layer,process=variant.process,port=variant.port,old="prior_declaration",
                source=variant.source,relevant=false,child=variant.child,match=rule,subkind="scenario"))
        end
    end
    translation=uniform_flow_translation(raw)
    if translation !== nothing && !(("mesh_motion","rigid_translation","half_carrier_velocity") in visited)
        push!(choices,(kind="G2",process="mesh_motion",port="rigid_translation",old="prior_mesh_motion",
            source="half_carrier_velocity",relevant=false,child=translation,
            match="rigid_translation_with_uniform_carrier",subkind="scenario"))
    end
    filter!(x->!(x.kind in suppressed),choices)
    if isempty(choices)
        missing=findfirst(r->r["code"] in ("missing_closure","closure_domain_uncovered","applicability_unknown","ambiguous_closure"),rejected)
        missing===nothing || throw(F.SemanticAssemblyError(String(rejected[missing]["code"]),"search",
            "no executable closure for available edits",Dict{String,Any}("rejected"=>rejected)))
        throw(F.SemanticAssemblyError("no_legal_semantic_edit","search",
            "no legal untried typed semantic edit remains",Dict{String,Any}("rejected"=>rejected)))
    end
    sort!(choices;by=x->(x.process,x.port,x.source))
    equivalent_sources=Dict{String,Vector{String}}()
    distinct=NamedTuple[]
    for choice in choices
        key=get(choice,:physical_choice,"")
        if isempty(key)
            push!(distinct,choice)
            continue
        end
        sources=get!(equivalent_sources,key,String[])
        isempty(sources) && push!(distinct,choice)
        push!(sources,choice.source)
    end
    choices=distinct
    relevant=filter(x->x.relevant,choices)
    edit_usage=completed_edit_counts()
    edit_costs=Dict{String,Float64}()
    for item in filter(!isempty,split(get(ENV,"FUSIONCONCEPT_EDIT_COSTS",""),','))
        port,seconds=split(item,'=';limit=2)
        value=parse(Float64,seconds)
        isfinite(value) && value>=0 || error("invalid measured edit cost")
        edit_costs[port]=value
    end
    function lower_cost(pool)
        all(x->haskey(edit_costs,x.port),pool) || return pool
        minimum_cost=minimum(edit_costs[x.port] for x in pool)
        filter(x->edit_costs[x.port]==minimum_cost,pool)
    end
    coverage(x)=(usage[x.kind],get(edit_usage,x.port,0))
    scalar_variants=any(x->get(x,:subkind,"")=="scenario" && !get(x,:new_connection,false),choices)
    new_connections=scalar_variants ? filter(x->get(x,:new_connection,false),choices) : NamedTuple[]
    pool=isempty(new_connections) ? choices : new_connections
    lane(x)=get(x,:compute_lane,get(x,:subkind,"")=="scenario" ? "performance" : "structure")
    requested_lane=get(ENV,"FUSIONCONCEPT_EDIT_COMPUTE_LANE","")
    if !isempty(requested_lane)
        requested_lane in ("performance","structure") || error("unknown edit compute lane")
        matching=filter(x->lane(x)==requested_lane,choices)
        isempty(matching) || (pool=matching)
    end
    lowest=minimum(coverage(x) for x in pool)
    unguided=filter(x->coverage(x)==lowest,pool)
    associated=filter(x->x.relevant,unguided)
    rng=MersenneTwister(parse(Int,seed)); counterfactual=rand(deepcopy(rng),lower_cost(unguided))
    draw_pool=lower_cost(isempty(associated) ? unguided : associated)
    chosen=rand(rng,draw_pool)
    describe(x)=Dict("layer"=>x.kind,"process"=>x.process,"port"=>x.port,"new_source"=>x.source,
         "compute_lane"=>lane(x),
         "physical_choice"=>get(x,:physical_choice,""),
         "equivalent_sources"=>get(equivalent_sources,get(x,:physical_choice,""),[x.source]),
         "feedback_relevant"=>x.relevant,"layer_attempts"=>usage[x.kind],"port_attempts"=>get(edit_usage,x.port,0),
         "median_completed_dispatch_s"=>get(edit_costs,x.port,"unknown"))
    basis=isempty(new_connections) ? "least attempted layer and operation, then actual feedback, comparable measured cost and seeded tie break" :
        "new compatible conserved connections first, then coverage, actual feedback, comparable cost and seeded tie break"
    selection=Dict{String,Any}("opportunities"=>describe.(choices),"selected"=>describe(chosen),
        "excluded"=>rejected,"previously_attempted"=>length(visited),"without_feedback"=>describe(counterfactual),
        "draw_pool"=>describe.(draw_pool),"basis"=>basis)
    if !isempty(requested_lane)
        selection["requested_compute_lane"]=requested_lane
        selection["selected"]["compute_lane"]=lane(chosen)
        selection["basis"]="available work in the requested compute lane, then coverage, feedback, measured cost and seeded tie break"
    end
    subkind=get(chosen,:subkind,"")
    subkind=="extension" && (selection["extension"]=chosen.match)
    open(splitext(out)[1]*".selection.toml","w") do io; TOML.print(io,selection); end
    if subkind=="component"
        evidence=chosen.component
        scope=get(evidence,"redistributed_initial_resources",false) ? "new_task_group" : "verify_physical_scope"
        intent=Dict{String,Any}("rule"=>chosen.port,"layer"=>chosen.kind,"process"=>chosen.process,"port"=>chosen.port,
            "old_source"=>chosen.old,"new_source"=>chosen.source,"task_scope"=>scope,
            "compute_lane"=>"structure","physical_choice"=>chosen.physical_choice,"component"=>evidence,
            "component_effective_structure"=>chosen.physical_choice,
            "parent_component_effective_structure"=>chosen.parent_component_effective_structure,
            "rejected_edits"=>rejected,"parent_structure"=>F.IR.structural_identity(comp.candidate),
            "child_structure"=>chosen.child_structure)
        open(out,"w") do io; TOML.print(io,chosen.child);end
        open(splitext(out)[1]*".operation.toml","w") do io; TOML.print(io,intent);end
        open(decision,"w") do io; TOML.print(io,intent);end
        return
    elseif subkind=="extension"
        option=chosen.match
        if chosen.port=="automatic_recovery"
            edit_recovery([input,out,decision])
        else
            edit_transfer_crossover([option["ancestor"],input,option["co_parent_input"],out,decision])
        end
        return
    elseif subkind=="optional"
        candidate,intent=materialize_optional_transfer(chosen.match,comp,out)
        intent["rejected_incompatible_choices"]=rejected
        open(out,"w") do io; TOML.print(io,candidate);end
        open(decision,"w") do io; TOML.print(io,intent);end
        return
    elseif subkind=="scenario"
        candidate=chosen.child
        candidate["candidate"]["id"]=childid;candidate["semantic"]["model_id"]=childid
        task_scope="new_task_group"
        if F.IR.system_uses_fusion_q(model.physical_task)
            chosen.match=="scale_declared_geometry_parameter" && (task_scope="verify_physical_scope")
            haskey(chosen,:composition) && (task_scope="verify_fusion_mechanism_scope")
        end
        intent=Dict{String,Any}("rule"=>chosen.match,"layer"=>chosen.kind,"process"=>chosen.process,"port"=>chosen.port,
            "old_source"=>chosen.old,"new_source"=>chosen.source,"task_scope"=>task_scope)
        haskey(chosen,:composition) && (intent["composition"]=chosen.composition)
        if haskey(chosen,:composition) && haskey(chosen.composition,"donor_initial_root")
            intent["donor_input"]=chosen.composition["donor_source"]
        end
        open(out,"w") do io; TOML.print(io,candidate);end
        open(splitext(out)[1]*".operation.toml","w") do io; TOML.print(io,intent);end
        rebuilt=F.lower_semantic_model(candidate)
        intent["parent_structure"]=F.IR.structural_identity(comp.candidate)
        intent["child_structure"]=F.IR.structural_identity(rebuilt.candidate)
        open(decision,"w") do io; TOML.print(io,intent);end
        return
    end
    if chosen.kind=="G2"
        source,iso=F.IR.semantic_reshape_revolved_isoenergy(comp,chosen.match)
        chosen=merge(chosen,(child=source,iso_evidence=iso))
    end
    # Persist the typed operation in the same semantic input, then recompile.
    sem=raw["semantic"]
    if chosen.kind=="G3"
        if haskey(raw,"semantic_g3_rewire")
            existing=raw["semantic_g3_rewire"]
            prior=only(filter(p->p["id"]==existing["process"],sem["computed_processes"]))
            prior["inputs"][existing["input"]]=comp.model.computed_processes[existing["process"]].inputs[existing["input"]]
            delete!(raw,"semantic_g3_rewire")
        end
        row=only(filter(p->p["id"]==chosen.process,sem["computed_processes"]))
        row["inputs"][chosen.port]=chosen.child.computed_processes[chosen.process].inputs[chosen.port]
    elseif chosen.kind=="G1" && get(chosen,:subkind,"")=="mechanism"
        match=chosen.match
        mechanism_scope=F.IR.system_uses_fusion_q(model.physical_task) ? "verify_fusion_mechanism_scope" : "new_task_group"
        raw=serialize_mechanism_replacement(raw,match.donor_raw,match.serialization_parent_view,match.donor_view,match.edit;validate=false)
        save_rebased_mechanism!(raw,match;remove_parent=match.operation=="replace_mechanism")
        # Save the real proposal before model selection so a missing closure
        # remains a recoverable candidate rather than disappearing from search.
        intent=Dict("rule"=>match.operation=="replace_mechanism" ? "typed_mechanism_replacement" : "typed_mechanism_composition","layer"=>"G1","process"=>chosen.process,
            "port"=>chosen.port,"old_source"=>chosen.old,"new_source"=>chosen.source,
            "donor_input"=>match.donor_path,"member_names"=>match.edit.names,
            "declared_conditions"=>match.conditions,"task_scope"=>mechanism_scope)
        intent_path=splitext(out)[1]*".operation.toml"
        ispath(intent_path) && error("refusing to overwrite operation evidence")
        open(out,"w") do io;TOML.print(io,raw);end
        open(intent_path,"w") do io;TOML.print(io,intent);end
    elseif chosen.kind=="G1"
        ids=setdiff(Set(keys(chosen.child.conserved_processes)),Set(keys(model.conserved_processes)))
        length(ids)==1 || error("thermal insertion did not create exactly one typed process")
        id=only(ids); process=chosen.child.conserved_processes[id]
        donor=only(filter(p->p["id"]==chosen.process,sem["conserved_processes"]))
        entry=deepcopy(donor);entry["id"]=id;entry["inputs"]=copy(process.inputs)
        entry["contributions"]=[Dict("store"=>c.store_id,"coefficient"=>c.coefficient,
            "unit"=>c.coefficient_unit) for c in process.contributions]
        push!(sem["conserved_processes"],entry)
        sem["physical_task"]["system_energy_contract"]["required_contributions"] =
            chosen.child.physical_task["system_energy_contract"]["required_contributions"]
    else
        surface=sem["g2_surface"]
        surface["design"]["profile_rz_m"]=[collect(chosen.child.design.profile_rz[i,:]) for i in 1:2]
    end
    raw["candidate"]["id"]=childid
    raw["semantic"]["model_id"]=childid
    rebuilt=F.lower_semantic_model(raw)
    if chosen.kind=="G3"
        actual=rebuilt.model.computed_processes[chosen.process].inputs[chosen.port]
        actual==chosen.source || error("persisted typed binding differs from generated model")
    elseif chosen.kind=="G1"
        semantic_edit_graph_equal(F.lower_semantic_model(chosen.child).candidate,rebuilt.candidate) ||
            error("persisted mechanism edit differs from the typed model")
    else
        actual=only(filter(s->s.id==chosen.process,rebuilt.model.surface_sources))
        actual.design.profile_rz==chosen.child.design.profile_rz || error("persisted physical surface differs from typed geometry")
        old_energy=Float64(comp.source_map["g2_surface"]["initial_magnetic_energy_J"])
        new_energy=Float64(rebuilt.source_map["g2_surface"]["initial_magnetic_energy_J"])
        abs(new_energy-old_energy)<=1e-3*abs(old_energy) || error("reassembled magnetic inventory exceeds the original comparison tolerance")
    end
    ispath(out) || open(out,"w") do io;TOML.print(io,raw);end
    mechanism=get(chosen,:subkind,"")=="mechanism"
    details=Dict("rule"=>chosen.kind=="G3" ? "same_role_typed_signal_rewire" :
            mechanism ? (chosen.match.operation=="replace_mechanism" ? "typed_mechanism_replacement" : "typed_mechanism_composition") : chosen.kind=="G1" ? "insert_typed_thermal_transfer" : "reshape_revolved_isoenergy",
        "layer"=>chosen.kind,"process"=>chosen.process,
        "port"=>chosen.port,"old_source"=>chosen.old,"new_source"=>chosen.source,
        "parent_structure"=>F.IR.structural_identity(comp.candidate),
        "child_structure"=>F.IR.structural_identity(rebuilt.candidate),
        "feedback_target_equations"=>targets,"feedback_relevant_choices"=>length(relevant),
        "dependency_scope"=>"typed graph edges and equation-to-state time evolution",
        "rejected_edits"=>rejected,
        "completed_layer_usage"=>usage,
        "completed_edit_usage"=>edit_usage,
        "geometry_inventory_evidence"=>get(chosen,:iso_evidence,Dict{String,Any}()),
        "temporarily_suppressed_layers"=>sort!(collect(suppressed)),
        "all_legal_choices"=>length(choices),"visited_choices_excluded"=>length(visited),"chosen_relevant"=>chosen.relevant,
        "counterfactual_no_feedback"=>Dict("process"=>counterfactual.process,"port"=>counterfactual.port,"source"=>counterfactual.source),
        "selection_basis"=>isempty(associated) ? "underrepresented applicable layer and edit type; no direct feedback association established" :
            "underrepresented layer and edit type with an actual failed constraint or depleted inventory associated")
    if mechanism
        details["task_scope"]=mechanism_scope
        details["donor_input"]=chosen.match.donor_path
        details["member_names"]=chosen.match.edit.names
        details["donor_region_names"]=chosen.match.edit.region_map
        details["declared_conditions"]=chosen.match.conditions
        chosen.match.operation=="compose_mechanism" && (details["shared_inventories"]=chosen.match.edit.shared_inventories)
    end
    open(decision,"w") do io;TOML.print(io,details);end
end
try
    edit(ARGS)
catch err
    if length(ARGS)>=4 && !ispath(ARGS[4])
        code=err isa F.SemanticAssemblyError ? err.code : "structural_or_generation_failure"
        open(ARGS[4],"w") do io
            report=Dict{String,Any}("status"=>"failed","code"=>code,"reason"=>sprint(showerror,err))
            length(ARGS)>=3 && isfile(ARGS[3]) && (report["input_path"]=abspath(ARGS[3]))
            if length(ARGS)>=3
                intent_path=splitext(ARGS[3])[1]*".operation.toml"
                isfile(intent_path) && (report["operation"]=TOML.parsefile(intent_path))
            end
            if err isa F.SemanticAssemblyError
                report["error_process_id"]=err.process_id
                category=get(err.details,"required_closure_category",get(err.details,"category",nothing))
                category isa AbstractString && (report["required_closure_category"]=String(category))
                unknown=get(err.details,"unknown_inputs",nothing)
                unknown isa AbstractVector && (report["unknown_inputs"]=unknown)
            end
            if err isa F.SemanticAssemblyError && haskey(err.details,"rejected")
                report["rejected_edits"]=err.details["rejected"]
            end
            if err isa F.SemanticAssemblyError && haskey(err.details,"observations")
                report["selection_diagnostics"]=Dict("observations"=>err.details["observations"])
            end
            TOML.print(io,report)
        end
    end
    rethrow()
end
