"""Describe the actual registered closures and source kernel used by an evaluation."""
function semantic_selected_models(compilation::SemanticCompilation)
    selected=Dict{String,Any}[]
    counts=Dict{String,Int}()
    for group in ("computed_processes","processes","algebraic_relations","residual_relations")
        entries=get(compilation.source_map,group,Dict{String,Any}())
        counts[group]=length(entries)
        for (id,entry) in entries
            record=Dict{String,Any}("kind"=>group,
                (group in ("algebraic_relations","residual_relations") ? "relation_id" : "process_id")=>id)
            if haskey(entry,"closure_id")
                for key in ("closure_id","formula","category","fidelity","source")
                    record[key]=get(entry,key,"")
                end
                record["selection"]="registered_closure"
            else
                record["selection"]="typed_expression"
            end
            push!(selected,record)
        end
    end
    sort!(selected;by=repr)
    Dict{String,Any}("schema"=>"selected_models_v2", "counts"=>counts,
        "surface_kernel"=>"fixed_source_finite_core_free_space_green",
        "selected_models"=>selected,"typed_expressions"=>"included_in_semantic_design")
end

"""Complete identity inputs with selected models and the actual numerical task.

Physical solution values are never used as identity or reused. Callers must
mark unknown or externally overridden initialization explicitly.
"""
function semantic_evaluation_identity(compilation::SemanticCompilation; numerical_task::AbstractDict)
    keys_present=[k for k in ("g2_surface","g2_revolved") if haskey(compilation.source_map,k)]
    length(keys_present)==1 || throw(ArgumentError("evaluation identity requires one source record"))
    source=compilation.source_map[only(keys_present)]
    haskey(source,"design_identity") || throw(ArgumentError("source identity was invalidated and must be recomputed"))
    task=Dict{String,Any}(String(k)=>deepcopy(v) for (k,v) in numerical_task)
    task["model"]=semantic_selected_models(compilation)
    evaluation=deepcopy(source["evaluation_identity_inputs"]);evaluation["numerical_task"]=task
    (design=deepcopy(source["design_identity"]),evaluation=evaluation)
end
