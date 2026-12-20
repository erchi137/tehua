# Reconstruct the graph as it actually existed at evaluation time. A
# current-code assembly is a separate cross-check: changing the equations
# can change the graph, even for an identical proposal.
function stage6_archived_graph(config,row,mission,context)
    F=FusionConceptStage01
    haskey(row,"fingerprint") && haskey(row,"features") ||
        throw(ArgumentError("no archived graph in this assessment"))
    get(row,"structure_schema","")=="physical_graph_v2" ||
        throw(ArgumentError("unsupported archived structure schema"))
    counts=row["features"]
    features=String[]
    for (name,count) in counts
        count isa Integer && !(count isa Bool) && count>0 ||
            throw(ArgumentError("invalid archived feature multiplicity"))
        append!(features,fill(name,count))
    end
    F.concept_digest(sort!(features))==row["fingerprint"] ||
        throw(ArgumentError("archived graph does not match its fingerprint"))
    modules=F.with_registry_context(context) do
        F.shell_module_metadata(F.shell_module_bindings(config))
    end
    hashes=get(mission,"model_library_cards",Dict())
    all(m->get(hashes,m["id"],nothing)==m["sha256"],modules) ||
        throw(ArgumentError("mechanism card differs from the archived mission"))
    attachments=["attached_mechanism:"*F.concept_digest((m["id"],m["sha256"],m["connection"])) for m in modules]
    old=filter(f->startswith(f,"attached_mechanism:"),features)
    old==sort!(attachments) || throw(ArgumentError("archived mechanism connections differ"))
    filter!(f->!startswith(f,"attached_mechanism:"),features)
    F.physical_graph_identity!(features,config,modules)
end

# History is a read-only comparison of the actual structural representation.
# Old structure schemas cannot be compared by renaming their fingerprints.
# Bind the verified declaration and rebuild the target representation. There
# is no solver invocation and no reuse of an assessment as physical evidence.
function stage6_history_observation(proposal,row,mission,scope;context=current_registry_context(),include_features=false,archived=false,
        mission_digest=FusionConceptStage01.discovery_mission_digest(mission))
    F=FusionConceptStage01
    F.verify_discovery_assessment(row,proposal,mission,mission_digest)
    c=proposal["concept"]
    task=F.discovery_concept_task(mission)
    entry=Dict{String,Any}("pool"=>scope,"id"=>row["id"],"parents"=>row["parents"],
        "generation"=>row["generation"],"assessment_binding"=>row["assessment_binding"],
        "task"=>F.concept_task_digest(task,c),"original_scheme"=>get(row,"structure_schema","unknown"),
        "original_fingerprint"=>get(row,"fingerprint","unknown"))
    try
        structure=archived ? stage6_archived_graph(c,row,mission,context) :
            plasma_structure(plasma_concept(c,task;registry_context=context))
        entry["basis"]=archived ? "verified_archived_incidence" : "current_assembly"
        entry["fingerprint"]=structure.fingerprint
        entry["structure_schema"]="physical_graph_v3"
        include_features && (entry["features"]=structure.counts)
        entry["status"]="assembled"
    catch err
        err isa Union{InterruptException,OutOfMemoryError,StackOverflowError,UndefVarError,MethodError} && rethrow()
        entry["status"]="unresolved"
        entry["reason"]=sprint(showerror,err)
    end
    entry
end

function stage6_reference_scope(records)
    origins=Dict{String,Dict{String,String}}()
    total=missing=0
    keys_seen=Set{Tuple{String,String}}()
    for r in records
        key=(r["pool"],r["id"])
        key in keys_seen && throw(ArgumentError("duplicate reference entry"))
        push!(keys_seen,key)
        total+=1
        if get(r,"status","")!="assembled" || get(r,"structure_schema","")!="physical_graph_v3"
            missing+=1
            continue
        end
        isempty(r["fingerprint"]) && throw(ArgumentError("empty historical graph"))
        by_pool=get!(origins,r["fingerprint"],Dict{String,String}())
        get!(by_pool,r["pool"],r["id"])
    end
    (;origins,total,missing,pools=length(Set(k[1] for k in keys_seen)))
end

function stage6_history_comparison(records,reference)
    evidence=Dict{String,Any}("scope"=>"exact physical_graph_v3 matches in the supplied pools only",
        "independent_prior_art_review"=>"not_performed")
    reference===nothing && return merge(evidence,Dict("status"=>"history_unavailable"))
    rows=Dict{String,Any}()
    local_graphs=Set{String}()
    historical=unresolved=0
    distinct=Set{String}()
    seeds=Set(get(r,"fingerprint","") for r in records if r["generation"]==0)
    for r in records
        id=r["id"]
        haskey(rows,id) && throw(ArgumentError("duplicate local candidate"))
        if !haskey(r,"fingerprint") || get(r,"structure_schema","")!="physical_graph_v3"
            rows[id]=Dict("status"=>"structure_unavailable")
            unresolved+=1
            continue
        end
        fp=r["fingerprint"]
        prior=get(reference.origins,fp,nothing)
        state=prior!==nothing ? "seen_in_reference" :
            reference.total>0 && reference.missing==0 ? "absent_from_reference" : "incomplete_reference"
        historical+=prior!==nothing
        row=Dict{String,Any}("status"=>state,"fingerprint"=>fp,"repeat_in_pool"=>fp in local_graphs,
            "edit_level"=>get(r,"edit_level","unclassified"),"parents"=>get(r,"parents",String[]))
        prior===nothing || (row["reference_pools"]=prior)
        if state=="absent_from_reference" && fp ∉ seeds && r["generation"]>0 && row["edit_level"] in ("N1","N2","N3")
            push!(distinct,fp)
        end
        rows[id]=row
        push!(local_graphs,fp)
    end
    complete=reference.total>0 && reference.missing==0
    merge(evidence,Dict("status"=>(complete && unresolved==0 ? "compared" : "partial"),
        "reference_count"=>reference.total,"reference_pools"=>reference.pools,"reference_gaps"=>reference.missing,
        "reference_graphs"=>length(reference.origins),"local_gaps"=>unresolved,"matches"=>historical,
        "unique_nonseed_edits_absent_from_reference"=>(complete ? length(distinct) : "unknown"),"candidates"=>rows))
end
