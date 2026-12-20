using FusionConceptStage01, TOML, SHA, L5Full
using FileWatching.Pidfile: mkpidlock
isdefined(@__MODULE__,:stage7_reevaluate) || include("run_stage7_model_library.jl")

isdefined(@__MODULE__,:l5_saved_source_matches) || include("hpc/l5_nomination_source.jl")

l5_file_digest(path)=bytes2hex(open(sha256,path))

# The queue emits a separate vacuum orbit screen alongside the full
# transport, structure and (when present) equilibrium measurements.
# Never promote it to Tier 3 or lose a veto on the way to a new pool.
function verify_tier3_dependency(rec,attachment,row,inputs,review)
    raw=rec.raw
    rec.id==attachment && raw["candidate_id"]==row["id"]==inputs["candidate_id"] &&
        raw["concept_fingerprint"]==inputs["fingerprint"] &&
        raw["mainline_task_sha256"]==review.task_sha256 ||
        throw(ArgumentError("Tier 3 attachment identity differs"))
    level=get(raw,"l5_fidelity",nothing)
    level isa Integer && !(level isa Bool) || throw(ArgumentError("missing attachment fidelity"))
    if rec.target=="alpha_orbit_confinement"
        screen=get(row,"orbit_screen",nothing)
        level==1 && raw["oracle"]["id"]=="l5_alpha_orbits" && rec.form_status=="unknown" &&
            screen isa AbstractDict && rec.evidence[rec.target]==screen &&
            get(row,"orbit_vetoed",nothing)===(screen["resolved"] && screen["prompt_loss_lower"]>screen["prompt_loss_limit"]) ||
            throw(ArgumentError("orbit screen differs from its bound measurement or role"))
    else
        level==3 && rec.target in ("neutron_transport","plant_engineering","toroidal_equilibrium") ||
            throw(ArgumentError("expected a Tier 3 physical measurement"))
    end
    nothing
end

function publish_tier3_snapshot(library,path,manifest)
    F=FusionConceptStage01
    verified=dirname(dirname(realpath(path)))
    dir=dirname(verified)
    inputs=TOML.parsefile(joinpath(dir,"inputs.toml"))
    inputs["queue"]=="candidates" && inputs["fidelity"]==3 || throw(ArgumentError("formal Tier 3 required"))
    key=F.discovery_contract_digest(inputs)
    basename(dir)==key && basename(dirname(dir))=="candidates" || throw(ArgumentError("wrong queue"))
    source=TOML.parsefile(joinpath(dir,"source.toml"))
    original=realpath(source["library"])
    target=realpath(library)
    target!=original || throw(ArgumentError("publish into an independent snapshot"))
    index=joinpath(target,"library.toml")
    mkpidlock(joinpath(dir,"verify.lock")) do
        mkpidlock(index*".lock") do
            ledger=TOML.parsefile(joinpath(source["campaign"],"l5_fidelity3_nominations.toml"))
            key_in_ledger=get(inputs,"nomination_key",inputs["fingerprint"])
            nom=ledger["candidates"][key_in_ledger]
            F.hifi_nomination_key(inputs["fingerprint"],get(nom,"mainline_task_sha256",nothing))==key_in_ledger ||
                throw(ArgumentError("nomination task differs"))
            nom["id"]==inputs["candidate_id"] && nom["fingerprint"]==inputs["fingerprint"] &&
                nom["bundle_sha256"]==inputs["bundle_sha256"] && realpath(nom["library"])==original &&
                nom["library_index_sha256"]==inputs["library_index_sha256"] &&
                F.discovery_contract_digest(nom)==source["nomination_sha256"] &&
                l5_file_digest(joinpath(original,"library.toml"))==inputs["library_index_sha256"] &&
                l5_file_digest(nom["bundle"])==inputs["bundle_sha256"] || throw(ArgumentError("stale nomination"))
            receipt=joinpath(verified,"l5_verification_results.toml")
            result=TOML.parsefile(receipt)
            attempt=last(TOML.parsefile(joinpath(dir,"cost.toml"))["attempts"])
            result["complete"] && result["fidelity"]==3 && result["resume_key"]==key &&
                attempt["receipt_sha256"]==l5_file_digest(receipt) &&
                result["verification_environment"]==inputs["verification_environment"]==L5Full.verification_environment_digest() ||
                throw(ArgumentError("invalid Tier 3 receipt"))
            row=only(result["records"])
            id=inputs["candidate_id"]
            bundle=joinpath(dir,"bundles",id*".toml")
            name="reviews/"*row["review_id"]*".toml"
            row["status"]=="computed" && row["id"]==id && row["declared_window_matches_review"] &&
                row["bundle_sha256"]==inputs["bundle_sha256"]==l5_file_digest(bundle) &&
                realpath(path)==realpath(joinpath(verified,name)) || throw(ArgumentError("review binding differs"))
            for (file,digest) in row["evidence_files_sha256"]
                l5_file_digest(joinpath(verified,file))==digest || throw(ArgumentError("changed verification evidence"))
            end
            bytes=read(path)
            review=F.AuthenticatedHiFiReview(bytes,row["evidence_files_sha256"][name],manifest)
            evidence=TOML.parse(String(bytes))["evidence"]
            data=TOML.parsefile(bundle)
            cfg=data["candidate_configuration"]
            l5_saved_source_matches(nom,data) &&
                l5_roundtrip_source_matches(row,cfg,inputs["fingerprint"],get(nom,"mainline_task_sha256",nothing)) ||
                throw(ArgumentError("inconsistent Tier 2 or Tier 3 burn evidence"))
            task=F.concept_task_from_key(data["task"],cfg)
            evidence["input_concept_fingerprint"]==inputs["fingerprint"] && evidence["declared_task_matches_review"] &&
                review.task_sha256==F.concept_task_digest(task,cfg) && review.id==row["review_id"] ||
                throw(ArgumentError("review subject or task differs"))
            F.discovery_contract_digest(cfg)==inputs["fingerprint"] && task!==nothing &&
                get(nom,"mainline_task_sha256",nothing)==review.task_sha256 ||
                throw(ArgumentError("original declaration or task changed"))
            dependencies=Dict{String,Vector{UInt8}}()
            incoming=Any[]
            for attachment in get(row,"attachment_ids",String[])
                F.valid_card_id(attachment) || throw(ArgumentError("invalid Tier 3 attachment id"))
                relative="attachments/"*attachment*".toml"
                content=read(joinpath(verified,relative))
                bytes2hex(sha256(content))==row["evidence_files_sha256"][relative] ||
                    throw(ArgumentError("unbound Tier 3 attachment"))
                raw=TOML.parse(String(copy(content)))
                rec=F.prepare_hifi_attachment(raw,F.card_content_digest(content))
                verify_tier3_dependency(rec,attachment,row,inputs,review)
                dependencies[attachment]=content
                push!(incoming,rec)
            end
            roles=[a.target for a in incoming]
            allunique(roles) && "neutron_transport" in roles && "plant_engineering" in roles &&
                (("alpha_orbit_confinement" in roles)==haskey(row,"orbit_screen")) ||
                throw(ArgumentError("inconsistent Tier 3 feedback or missing evidence"))
            existing_records=F.load_hifi_attachments(target;manifest_path=manifest)
            retained=filter(a->!haskey(dependencies,a.id) && a.id!=review.id,existing_records)
            applied=F.apply_hifi_attachments(cfg,[retained;incoming;review];task)
            issubset(keys(dependencies),applied.applied) && applied.authenticated_hifi_review===review ||
                throw(ArgumentError("review subject cannot be reconstructed from its bound evidence"))
            F.authenticate_hifi_review(applied.config,review;task)
            log=joinpath(dir,"publication.toml")
            if isfile(log)
                saved=TOML.parsefile(log)
                saved["library"]==target && saved["review_sha256"]==review.digest &&
                    saved["index_sha256"]==l5_file_digest(index) && saved["resume_key"]==key ||
                    error("publication receipt differs")
            end
            prior=TOML.parsefile(joinpath(original,"library.toml"))
            after=deepcopy(prior)
            additions=get!(after,"attachments",Dict{String,String}())
            for (id,content) in dependencies
                additions[id]=F.card_content_digest(content)
            end
            additions[review.id]=review.digest
            l5_file_digest(index)==inputs["library_index_sha256"] || TOML.parsefile(index)==after ||
                throw(ArgumentError("stale destination snapshot"))
            for existing in existing_records
                existing isa F.AuthenticatedHiFiReview || continue
                existing.fingerprint==review.fingerprint && existing.task_sha256==review.task_sha256 &&
                    existing.id!=review.id && throw(ArgumentError("conflicting review for same task"))
            end
            F.library_bytes(target,F.library_index(target))
            published=F.publish_hifi_review_to_library!(target,path;manifest_path=manifest,attachments=dependencies)
            published.digest==review.digest && TOML.parsefile(index)==after || error("publication changed")
            isfile(log) && return published
            F.write_model_toml(log,Dict("resume_key"=>key,"library"=>target,
                "index_sha256"=>l5_file_digest(index),"review_sha256"=>published.digest,"review_id"=>published.id,
                "status"=>"published","reevaluation"=>"pending"))
            published
        end
    end
end

function comparable_review_inputs(a,b)
    a["task"]==b["task"] || return false
    # Older failed solves could mark an empty dependency set as known.
    for row in (a,b)
        if haskey(row,"support") || haskey(row,"support_plan")
            FusionConceptStage01.concept_comparison_support(row) || return false
        end
    end
    left,right=a["effective_evidence"],b["effective_evidence"]
    all(x->get(x,"active_dependencies_known",false)===true,(left,right)) || return false
    all(k->haskey(left,k) && haskey(right,k) && left[k]==right[k],
        ("physical_input","task","active_dependencies","attachments","evaluated_model_library"))
end

# Separate from search and publication. Compare only actual W07 checkpoint rows.
function reevaluate_tier3_snapshot(dir,base,output,fresh;budget_s)
    isfinite(budget_s) && budget_s>0 || throw(ArgumentError("finite reevaluation budget required"))
    realpath(base)!=realpath(fresh) || throw(ArgumentError("independent initial pool required"))
    mkpidlock(joinpath(dir,"verify.lock")) do
        log=joinpath(dir,"publication.toml")
        record=TOML.parsefile(log)
        record["status"]=="published" && record["resume_key"]==basename(normpath(dir)) ||
            throw(ArgumentError("unbound publication"))
        library=record["library"]
        index=joinpath(library,"library.toml")
        id=record["review_id"]
        l5_file_digest(index)==record["index_sha256"] &&
            l5_file_digest(joinpath(library,"attachments",id*".toml"))==record["review_sha256"] ||
            throw(ArgumentError("published snapshot changed"))
        report=with_registry_context(RegistryContext()) do
            stage7_reevaluate(base,library,output;resume=isdir(output),reevaluation_workers=1,
                wall_clock_limit=budget_s,candidate_timeout=budget_s)
        end
        phase=get(report,"phase","reevaluation")
        artifact=phase=="planning" ? "reevaluation_planning.toml" : "reevaluation.toml"
        result=Dict{String,Any}("status"=>report["status"],"output"=>abspath(output),
            "phase"=>phase,"artifact"=>artifact,"report_sha256"=>l5_file_digest(joinpath(output,artifact)),
            "cross_pool"=>"unknown")
        if report["status"]=="complete"
            function matches(row)
                evidence=get(row,"effective_evidence",Dict())
                get(get(evidence,"attachments",Dict()),id,nothing)==record["review_sha256"]
            end
            updated=filter(matches,stage7_checkpoint(output).records)
            independent=stage7_checkpoint(fresh)
            haskey(independent.mission,"base_checkpoint") && throw(ArgumentError("initial pool required"))
            initial=filter(matches,independent.records)
            # Bind each pool to its own proposal, mission and installed contracts.
            function bound_rows(directory,rows)
                with_registry_context(RegistryContext()) do
                    F=FusionConceptStage01
                    F.load_model_library!(library)
                    attachments=F.load_hifi_attachments(library)
                    mission=TOML.parsefile(joinpath(directory,"mission.toml"))
                    task=F.discovery_concept_task(mission)
                    filter(rows) do row
                        proposal=TOML.parsefile(F.discovery_checkpoint_file(directory,row["id"],"proposal.toml"))
                        applied=F.apply_hifi_attachments(proposal["concept"],attachments;task)
                        ev=row["effective_evidence"]
                        get(row,"assessment_binding",nothing)==F.discovery_assessment_binding(proposal,mission) &&
                            get(ev,"input",nothing)==F.discovery_contract_digest(proposal["concept"]) &&
                            get(ev,"effective_input",nothing)==F.discovery_contract_digest(applied.config) &&
                            get(ev,"evaluated_model_library",nothing)==F.model_library_fingerprint() &&
                            get(ev,"attachments",nothing)==Dict(a.id=>a.digest for a in attachments if a.id in applied.applied) ||
                            return false
                        config=applied.config
                        compiled=F.plasma_concept(config,task;authenticated_hifi_review=applied.authenticated_hifi_review)
                        F.concept_dependency_support_complete(row;task,config,compilation=compiled.compilation,require_bound=true)
                    end
                end
            end
            updated=bound_rows(output,updated)
            initial=bound_rows(fresh,initial)
            pairs=[(a,b) for a in updated for b in initial if
                comparable_review_inputs(a,b)]
            result["matched_pairs"]=length(pairs)
            if !isempty(pairs)
                fields=("bucket","constraints","gains","hard_reasons","constraint_model_gaps")
                consistent=all(pair->all(k->isequal(get(first(pair),k,nothing),get(last(pair),k,nothing)),fields),pairs)
                result["cross_pool"]=consistent ? "consistent" : "conflict"
            end
        end
        l5_file_digest(index)==record["index_sha256"] || error("snapshot changed during reevaluation")
        record["reevaluation"]=result
        FusionConceptStage01.write_model_toml(log,record)
        result
    end
end

function publish_l5_review_cli(args=ARGS)
    if length(args)==6 && args[1]=="--reevaluate"
        return reevaluate_tier3_snapshot(args[2:5]...;budget_s=parse(Float64,args[6]))
    end
    length(args) in (2,3) ||
        throw(ArgumentError("usage: publish_l5_review.jl LIBRARY REVIEW_TOML [--manifest=PATH]"))
    manifest=FusionConceptStage01.HIFI_REVIEW_MANIFEST
    if length(args)==3
        startswith(args[3],"--manifest=") && length(args[3])>11 ||
            throw(ArgumentError("expected --manifest=PATH"))
        manifest=split(args[3],'=';limit=2)[2]
    end
    review=publish_tier3_snapshot(args[1],args[2],manifest)
    println(review.id)
    review
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && publish_l5_review_cli()
