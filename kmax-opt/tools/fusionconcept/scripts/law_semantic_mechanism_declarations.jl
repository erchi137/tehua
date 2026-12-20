include("law_semantic_mechanism_serialize.jl")
include("law_semantic_mechanism_composition.jl")
include("law_semantic_capture_composition.jl")
include("law_semantic_reaction_energy_edits.jl")
include("law_semantic_interface_overlay.jl")

using FusionConceptStage01: declared_mechanism

# Compare physical endpoints, so the replacement engine's generated names do
# not buy priority. Only conserved paths between declared inventory roles count.
function conserved_connection_roles(model)
    role(s)=(s.ownership,s.region_id,s.quantity,s.type.unit,F.Types.shape_label(s.type.physical.shape))
    Set((role(model.stores[from.store_id]),role(model.stores[to.store_id]))
        for p in values(model.conserved_processes) if p.balance_kind in ("internal_exchange","integrated_exchange")
        for from in p.contributions if from.coefficient<0
        for to in p.contributions if to.coefficient>0)
end

"""Discover typed mechanism edits from declarations attached to semantic inputs.

The paths are explicit search inputs, not a device-family rule table. A
declaration can be added without changing this function. Model assembly and
task applicability remain separate from this structural discovery.
"""
function semantic_declared_mechanism_choices(compilation,raw,childid,visited,affected_stores)
    sem=raw["semantic"];declarations=get(sem,"mechanism_subgraphs",Any[])
    sources=String.(get(sem,"mechanism_sources",String[]))
    separator=Sys.iswindows() ? ';' : ':'
    append!(sources,filter(!isempty,split(get(ENV,"FUSIONCONCEPT_MECHANISM_SOURCES",""),separator)))
    unique!(sources)
    conditions=Set(String.(get(sem,"mechanism_conditions",String[])))
    exclusive_effect_sets=Set(filter(!isempty,split(get(ENV,"FUSIONCONCEPT_EXCLUSIVE_MECHANISM_EFFECT_SETS",""),';')))
    choices=NamedTuple[];rejected=Dict{String,Any}[];capture_modules=NamedTuple[]
    provenance_file=get(ENV,"FUSIONCONCEPT_DYNAMIC_DONOR_PROVENANCE","")
    provenance=isempty(provenance_file) ? Dict() : TOML.parsefile(provenance_file)
    parent_connections=conserved_connection_roles(compilation.model)
    for path in sort!(String.(sources))
        origin=get(get(provenance,"donors",Dict()),abspath(path),Dict())
        donor_raw=try
            bytes=read(path)
            merge_semantic_interface_overlay!(TOML.parse(String(copy(bytes))),bytes,get(origin,"interface_overlay",""))
        catch err
            err isa InterruptException && rethrow()
            push!(rejected,Dict("rule"=>"typed_mechanism_replacement","donor"=>path,
                "code"=>"invalid_mechanism_input","reason"=>sprint(showerror,err)));continue
        end
        donor_comp=try F.lower_semantic_model(donor_raw) catch err
            if err isa F.SemanticAssemblyError && err.code in ("missing_closure","closure_domain_uncovered","applicability_unknown","closure_domain_exit")
                try F.IR.semantic_unassembled_model(donor_raw) catch parse_error
                    push!(rejected,Dict("rule"=>"typed_mechanism_replacement","donor"=>path,
                        "code"=>"invalid_mechanism_input","reason"=>sprint(showerror,parse_error)));continue
                end
            else
                code=err isa F.SemanticAssemblyError ? err.code : "mechanism_source_unassemblable"
                push!(rejected,Dict("rule"=>"typed_mechanism_replacement","donor"=>path,
                    "code"=>code,"reason"=>sprint(showerror,err)));continue
            end
        end
        for ddecl in get(donor_raw["semantic"],"mechanism_subgraphs",Any[])
            haskey(ddecl,"capture_module") || continue
            try
                push!(capture_modules,semantic_capture_module(donor_comp,donor_raw,ddecl,abspath(path)))
            catch err
                err isa Union{ArgumentError,F.SemanticAssemblyError,DimensionMismatch,KeyError} || rethrow()
                push!(rejected,Dict("rule"=>"compose_integrated_capture","donor"=>abspath(path),
                    "code"=>err isa F.SemanticAssemblyError ? err.code : "incompatible_structure",
                    "reason"=>sprint(showerror,err)))
            end
        end
        for pdecl in declarations, ddecl in get(donor_raw["semantic"],"mechanism_subgraphs",Any[])
            haskey(ddecl,"capture_module") && continue
            (haskey(pdecl,"closure_alternative") || haskey(ddecl,"closure_alternative")) && continue
            pid=String(pdecl["id"]);did=String(ddecl["id"]);src=abspath(path)*"#"*did
            parent_route=haskey(pdecl,"energy_destinations")
            donor_route=haskey(ddecl,"energy_destinations")
            if parent_route || donor_route
                parent_route && donor_route || continue
                parent_root=get(provenance,"parent_initial_root","")
                donor_root=get(origin,"initial_root","")
                !isempty(parent_root) && !isempty(donor_root) && parent_root!=donor_root || continue
                try
                    matches=semantic_reaction_route_choices(compilation,raw,pdecl,donor_comp,donor_raw,ddecl,path,
                        childid,visited,affected_stores)
                    for choice in matches
                        choice.composition["donor_initial_root"]=donor_root
                        choice.composition["parent_initial_root"]=parent_root
                        choice.composition["donor_member"]=origin["member"]
                    end
                    append!(choices,matches)
                catch err
                    err isa Union{ArgumentError,F.SemanticAssemblyError,DimensionMismatch,KeyError} || rethrow()
                    push!(rejected,Dict("rule"=>"compose_reaction_energy_routing","process"=>pid,"donor"=>path,
                        "donor_mechanism"=>did,"code"=>err isa F.SemanticAssemblyError ? err.code : "incompatible_structure",
                        "reason"=>sprint(showerror,err)))
                end
                continue
            end
            try
                pv=declared_mechanism(compilation,pdecl);dv=declared_mechanism(donor_comp,ddecl)
                missing=setdiff(dv.required_conditions,conditions)
                if !isempty(missing)
                    push!(rejected,Dict("rule"=>"mechanism_interface_match","process"=>pid,"donor"=>path,
                        "donor_mechanism"=>did,"code"=>"applicability_unknown",
                        "reason"=>"required declared conditions are unavailable: "*join(sort!(collect(missing)),", ")))
                    continue
                end
                relevant=!isempty(intersect(pv.stores,affected_stores))
                operations=get(ddecl,"allowed_operations",["replace_mechanism","compose_mechanism"])
                operations isa AbstractVector && !isempty(operations) && all(
                    op->op in ("replace_mechanism","compose_mechanism"),operations) &&
                    length(unique(operations))==length(operations) ||
                    throw(ArgumentError("mechanism allowed_operations must list distinct supported operations"))
                for operation in operations
                    (pid,operation,src) in visited && continue
                    effects=join(sort!([String(row["role"]) for row in get(pdecl,"effect_ports",Any[])]),",")
                    if operation=="compose_mechanism" && effects in exclusive_effect_sets
                        push!(rejected,Dict("rule"=>operation,"process"=>pid,"donor"=>path,
                            "donor_mechanism"=>did,"code"=>"incompatible_structure",
                            "reason"=>"these conserved effects represent alternative closures on the same physical interaction"))
                        continue
                    end
                    try
                        edit=operation=="replace_mechanism" ?
                            F.IR.semantic_replace_mechanism(pv,dv;child_id=childid,conditions) :
                            semantic_compose_mechanisms(pv,dv;child_id=childid,conditions)
                        serialized_parent=operation=="replace_mechanism" ? pv : edit.serialization_parent_view
                        match=(parent_view=pv,serialization_parent_view=serialized_parent,donor_view=dv,
                            parent_declaration=pdecl,donor_declaration=ddecl,donor_raw=donor_raw,
                            donor_path=abspath(path),edit=edit,operation=operation,conditions=sort!(collect(conditions)))
                        new_connection=!issubset(conserved_connection_roles(edit.model),parent_connections)
                        push!(choices,(kind="G1",process=pid,port=operation,old=pid,source=src,
                            relevant=relevant,child=edit.model,match=match,subkind="mechanism",new_connection))
                    catch err
                        err isa Union{ArgumentError,F.SemanticAssemblyError,DimensionMismatch,KeyError} || rethrow()
                        push!(rejected,Dict("rule"=>operation,"process"=>pid,"donor"=>path,
                            "donor_mechanism"=>did,"code"=>err isa F.SemanticAssemblyError ? err.code : "incompatible_structure",
                            "reason"=>sprint(showerror,err)))
                    end
                end
            catch err
                err isa Union{ArgumentError,F.SemanticAssemblyError,DimensionMismatch,KeyError} || rethrow()
                push!(rejected,Dict("rule"=>"typed_mechanism_replacement","process"=>pid,
                    "donor"=>path,"donor_mechanism"=>did,
                    "code"=>err isa F.SemanticAssemblyError ? err.code : "incompatible_structure",
                    "reason"=>sprint(showerror,err)))
            end
        end
    end
    if !isempty(capture_modules)
        combinations,failures=semantic_capture_choices(compilation,raw,capture_modules,childid,conditions,visited,affected_stores)
        append!(choices,combinations);append!(rejected,failures)
    end
    choices,rejected
end

function save_rebased_mechanism!(raw,match;remove_parent=true)
    sem=raw["semantic"];declarations=get!(sem,"mechanism_subgraphs",Any[])
    oldid=String(match.parent_declaration["id"])
    remove_parent && filter!(x->String(x["id"])!=oldid,declarations)
    item=deepcopy(match.donor_declaration);names=match.edit.names;bind=match.edit.bindings
    existing=Set(String(x["id"]) for x in declarations);base=String(item["id"]);name=base;i=1
    while name in existing;i+=1;name=base*"_"*string(i);end
    item["id"]=name
    for key in ("stores","parameters","conserved_processes","computed_processes","boundaries","surface_sources",
                "algebraic_relations","residual_relations","derived_relations")
        item[key]=[names[String(id)] for id in get(item,key,String[])]
    end
    for row in get(item,"input_ports",Any[]);row["process"]=names[String(row["process"])];end
    for row in get(item,"effect_ports",Any[])
        row["process"]=names[String(row["process"])];sid=String(row["store"])
        row["store"]=haskey(names,sid) ? names[sid] : bind.stores[sid]
    end
    for row in get(item,"boundary_ports",Any[])
        row["process"]=names[String(row["process"])];row["boundary"]=names[String(row["boundary"])]
    end
    if match.operation=="replace_mechanism"
        # The donor's original outside consumers are not transplanted.  Save
        # the actual retained parent endpoints, with their sources mapped to
        # the inserted donor members, so this child can itself be a parent.
        outputs=Dict{String,Any}[]
        for port in match.parent_view.ports
            port.direction==:output || continue
            donor_source=bind.outputs[port.source]
            parts=split(donor_source,":";limit=2)
            length(parts)==2 && haskey(names,String(parts[2])) ||
                error("unsupported inserted mechanism output source")
            row=Dict{String,Any}("source"=>String(parts[1])*":"*names[String(parts[2])],"role"=>port.role)
            if !isempty(port.process_id)
                row["process"]=port.process_id
                if startswith(port.port,"contribution:")
                    parts[1]=="store" || error("a contribution output must reference a store")
                    row["port"]="contribution:"*names[String(parts[2])]
                else
                    row["port"]=port.port
                end
            end
            push!(outputs,row)
        end
        item["output_ports"]=outputs
    else
        # The donor's external endpoints are not inserted by composition.
        # Export its new sources for future connections without claiming a
        # consumer that does not exist in the composed graph.
        roles=Dict{String,String}()
        for port in match.donor_view.ports
            port.direction==:output || continue
            parts=split(port.source,":";limit=2);length(parts)==2 || error("unsupported exported semantic source")
            source=String(parts[1])*":"*names[String(parts[2])]
            haskey(roles,source) && roles[source]!=port.role &&
                error("one unconnected donor output has ambiguous physical roles")
            roles[source]=port.role
        end
        item["output_ports"]=[Dict("source"=>source,"role"=>role) for (source,role) in sort!(collect(roles);by=first)]
    end
    for row in get(item,"constraint_ports",Any[])
        row["constraint"]=match.edit.constraint_names[String(row["constraint"])]
    end
    push!(declarations,item)
    raw
end
