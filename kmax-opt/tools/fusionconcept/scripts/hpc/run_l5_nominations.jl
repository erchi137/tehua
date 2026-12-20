using FusionConceptStage01, L5Full, TOML, SHA
using FileWatching.Pidfile: trymkpidlock

isdefined(@__MODULE__,:l5_saved_source_matches) || include("l5_nomination_source.jl")

"""Consume the durable Tier 2 ledger in a dedicated local or allocated HPC process."""
function run_l5_nominations(campaign,output;budget_s::Real,max_candidates::Int,diagnostic::Bool=false,
        preheat_anchors=Dict(),publish_preheat_pins=nothing)
    isfinite(budget_s) && budget_s>0 && max_candidates>0 || throw(ArgumentError("positive budget and candidate limit required"))
    deadline=time()+budget_s
    F=FusionConceptStage01
    ledger=TOML.parsefile(joinpath(campaign,"l5_fidelity3_nominations.toml"))
    ledger["schema"]=="fusionconcept_l5_fidelity3_nominations_v2" || throw(ArgumentError("Tier 3 requires reviewed nominations"))
    name=diagnostic ? "diagnostic_candidates" : "candidates"
    nominations=get(ledger,name,Dict())
    counts=Dict("computed"=>0,"incomplete"=>0,"reused"=>0,"busy"=>0)
    isempty(nominations) && return counts
    digest(path)=bytes2hex(open(sha256,path))
    inputs=Dict("fidelity"=>3,"queue"=>name,"verification_environment"=>L5Full.verification_environment_digest())
    for (nomination,nom) in sort!(collect(nominations);by=first)
        counts["computed"]+counts["incomplete"]>=max_candidates && break
        time()<deadline || break
        id=nom["id"]
        fp=nom["fingerprint"]
        task_sha=get(nom,"mainline_task_sha256",nothing)
        occursin(r"^[a-zA-Z0-9_-]+$",id) && F.hifi_nomination_key(fp,task_sha)==nomination ||
            throw(ArgumentError("invalid nomination subject"))
        library=nom["library"]
        digest(joinpath(library,"library.toml"))==nom["library_index_sha256"] || throw(ArgumentError("Tier 2 model library changed"))
        bytes=read(nom["bundle"])
        bytes2hex(sha256(bytes))==nom["bundle_sha256"] || throw(ArgumentError("Tier 2 bundle digest changed"))
        bundle=TOML.parse(String(copy(bytes)))
        bundle["candidate_id"]==id && bundle["concept_fingerprint"]==fp &&
            F.discovery_contract_digest(bundle["candidate_configuration"])==fp || throw(ArgumentError("Tier 2 input subject changed"))
        l5_bundle_task_matches(bundle,task_sha) ||
            throw(ArgumentError("Tier 2 comparison task changed"))
        diagnostic || l5_saved_source_matches(nom,bundle) ||
            throw(ArgumentError("inconsistent Tier 2 burn evidence"))
        scope=get(nom,"verification_context",nothing)
        if scope!==nothing
            scope["verification_environment"]==inputs["verification_environment"] &&
                scope["library_index_sha256"]==nom["library_index_sha256"] ||
                throw(ArgumentError("Tier 2 verification context changed"))
        end
        subject=merge(Dict{String,Any}(inputs),Dict("candidate_id"=>id,"fingerprint"=>fp,"bundle_sha256"=>nom["bundle_sha256"],
            "library_index_sha256"=>nom["library_index_sha256"]))
        subject["nomination_key"]=nomination
        if haskey(nom,"effective_evidence")
            subject["effective_evidence"]=nom["effective_evidence"]
        end
        key=F.discovery_contract_digest(subject)
        dir=mkpath(joinpath(output,name,key))
        result=trymkpidlock(joinpath(dir,"verify.lock");stale_age=max(60.,budget_s)) do
            live=TOML.parsefile(joinpath(campaign,"l5_fidelity3_nominations.toml"))
            get(live[name],nomination,nothing)==nom || throw(ArgumentError("nomination changed while claiming"))
            F.write_model_toml(joinpath(dir,"inputs.toml"),subject)
            F.write_model_toml(joinpath(dir,"source.toml"),Dict("campaign"=>abspath(campaign),
                "library"=>abspath(library),"nomination_sha256"=>F.discovery_contract_digest(nom)))
            bundles=mkpath(joinpath(dir,"bundles"))
            path=joinpath(bundles,id*".toml")
            if !isfile(path)
                mktempdir(bundles) do temporary
                    staged=joinpath(temporary,"input.toml")
                    write(staged,bytes)
                    Base.Filesystem.rename(staged,path)
                end
            end
            digest(path)==nom["bundle_sha256"] || throw(ArgumentError("staged Tier 3 input digest differs"))
            queue=joinpath(dir,"verification_queue.toml")
            F.write_model_toml(queue,Dict("priority_candidates"=>[id]))
            output_dir=mkpath(joinpath(dir,"verified"))
            receipt=joinpath(output_dir,"l5_verification_results.toml")
            prior=isfile(receipt) ? TOML.parsefile(receipt) : Dict()
            remaining=deadline-time()
            remaining>0 || return "incomplete"
            cost_path=joinpath(dir,"cost.toml")
            cost=isfile(cost_path) ? TOML.parsefile(cost_path) : Dict{String,Any}()
            attempt=Dict{String,Any}("started"=>time(),"deadline"=>deadline,"remaining_s"=>remaining,
                "lock"=>joinpath(dir,"verify.lock"),"status"=>"running","resume_key"=>key)
            push!(get!(cost,"attempts",Any[]),attempt)
            F.write_model_toml(cost_path,cost)
            current=F.with_registry_context(F.RegistryContext()) do
                F.load_model_library!(library)
                L5Full.run_verification_queue(queue,bundles,output_dir;fidelity=3,budget_s=remaining,deadline,
                    max_candidates=1,resume_key=key,preheat_anchors,publish_preheat_pins)
            end
            rows=current["records"]
            reused=current["complete"] && get(prior,"resume_key",nothing)==key &&
                get(prior,"records",nothing)==rows
            status=isempty(rows) || only(rows)["status"]!="computed" ? "incomplete" : "computed"
            merge!(attempt,Dict("status"=>status,"reused"=>reused,"receipt_sha256"=>digest(receipt),
                "remaining_s"=>max(0.,deadline-time()),"wall_s"=>time()-attempt["started"]))
            F.write_model_toml(cost_path,cost)
            reused ? "reused" : status
        end
        counts[result===false ? "busy" : result]+=1
    end
    counts
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS) in (4,5) && (length(ARGS)==4 || ARGS[5]=="--diagnostic") ||
        throw(ArgumentError("usage: run_l5_nominations.jl CAMPAIGN OUTPUT BUDGET_SECONDS MAX_CANDIDATES [--diagnostic]"))
    counts=run_l5_nominations(ARGS[1],ARGS[2];budget_s=parse(Float64,ARGS[3]),
        max_candidates=parse(Int,ARGS[4]),diagnostic=length(ARGS)==5)
    TOML.print(stdout,counts;sorted=true)
end
