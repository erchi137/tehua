# Load validated expression models into the same registry before the existing
# reference-face loader and ordinary generation/evaluation entry point run.
# Source-tree fingerprints in publication records are historical provenance only.
module TypedReferenceExpressionLoader
using FusionConceptStage01, TOML, SHA
const F = FusionConceptStage01
include(joinpath(@__DIR__, "semantic_expression_registration.jl"))
filehash(path) = bytes2hex(sha256(read(path)))
function load_library!(library, input)
    isempty(library) && return
    isdir(library) || error("declared process model library does not exist")
    cards=filter(path->isfile(path) && endswith(path,".expression.toml"),readdir(library;join=true))
    isempty(cards) && return
    raw=TOML.parsefile(input)
    # Native graph overlays do not have semantic process ports to match here.
    haskey(raw,"semantic") || return
    # A generated child can introduce a process absent from its parent. Load
    # models matching explicitly declared donors before that structural edit;
    # the receiving task must also declare the model's physical conditions.
    separator=Sys.iswindows() ? ';' : ':'
    donor_paths=unique(vcat(String.(get(raw["semantic"],"mechanism_sources",String[])),
        filter(!isempty,split(get(ENV,"FUSIONCONCEPT_MECHANISM_SOURCES",""),separator))))
    donors=Dict{String,Any}[]
    for path in donor_paths
        try
            push!(donors,TOML.parsefile(path))
        catch err
            err isa InterruptException && rethrow()
            # The ordinary mechanism generator records invalid donor inputs.
        end
    end
    pool=vcat([raw],donors)
    for card_path in sort(cards)
      try
        proof_path=card_path[1:end-length(".expression.toml")]*".expression.proof.toml"
        # A stage artifact without a publication record is not a model.
        isfile(proof_path) || continue
        proof=TOML.parsefile(proof_path)
        get(proof,"schema","")=="validated_typed_expression_publication_v1" &&
            get(proof,"status","")=="validated" || error("invalid expression publication record")
        filehash(card_path)==proof["model_card_sha256"] || error("expression model card differs from publication")
        for (field,hash_field) in (("staged_model","staged_model_sha256"),
                                   ("validation","validation_sha256"),
                                   ("holdout_reference","holdout_reference_sha256"),
                                   ("reference_source_artifact","reference_source_artifact_sha256"),
                                   ("samples_result","samples_result_sha256"),
                                   ("model_reference_content","model_reference_content_sha256"),
                                   ("production_result","production_result_sha256"))
            path=String(proof[field]);isfile(path) && filehash(path)==proof[hash_field] ||
                error("expression model evidence missing or changed: $field")
        end
        # These cards execute typed data, not executable files supplied by the
        # publication. Re-check the current port/type contract below.
        card=TOML.parsefile(card_path)
        get(card,"status","")=="validated" || error("unvalidated expression card cannot enter formal selection")
        get(card,"reference_content_sha256","")==proof["model_reference_content_sha256"] ||
            error("expression source content does not match publication")
        validation=TOML.parsefile(String(proof["validation"]))
        get(validation,"schema","")=="independent_expression_validation_v1" &&
            get(validation,"status","")=="independent_holdout_passed_not_registered" ||
            error("expression validation did not pass")
        if haskey(card,"portable_admission")
            draft=String(proof["portable_draft"])
            isfile(draft) && filehash(draft)==proof["portable_draft_sha256"]==validation["portable_draft_sha256"] &&
                TOML.parsefile(draft)==portable_expression_card(card) || error("portable draft differs from the validated expression")
        end
        get(validation,"staged_model_sha256","")==proof["staged_model_sha256"] &&
            get(validation,"holdout_reference_sha256","")==proof["holdout_reference_sha256"] &&
            get(validation,"reference_source_artifact_sha256","")==proof["reference_source_artifact_sha256"] &&
            get(validation,"samples_result_sha256","")==proof["samples_result_sha256"] &&
            get(validation,"production_result_sha256","")==proof["production_result_sha256"] ||
            error("expression validation evidence is not bound to the publication")
        get(validation,"model_key","")==get(card,"model_key",nothing) || error("validated expression model key differs")
        for key in ("independent_reference_passed","input_changed","output_changed",
                    "outside_domain_rejected","production_complete","production_selected_model")
            get(validation,key,false)===true || error("expression validation lacks $key")
        end
        issubset(get(card,"required_conditions",String[]),get(raw["semantic"],"mechanism_conditions",String[])) || continue
        match=findfirst(candidate->expression_card_type_compatible(candidate,card),pool)
        match===nothing && continue
        register_expression_model!(pool[match],card)
      catch err
        err isa InterruptException && rethrow()
        @warn "Expression model could not be loaded; retaining other models" card=card_path reason=sprint(showerror,err)
      end
    end
end
end

module CorrectedReferenceFVLoader
using FusionConceptStage01, TOML, SHA
const F=FusionConceptStage01
include(joinpath(@__DIR__,"semantic_corrected_fv_registration.jl"))
filehash(path)=bytes2hex(sha256(read(path)))
function corrected_contract_compatible(raw)
    model=F.IR.parse_semantic_model(raw)
    base=Dict("coordinates"=>("m",:tensor),"connectivity"=>("1",:tensor),
              "velocity"=>("m/s",:cells),"mesh_velocity"=>("m/s",:tensor),
              "diffusivity"=>("m^2/s",:cells),"boundary_vertices"=>("1",:tensor),
              "boundary_kinds"=>("1",:vector),"periodic_pair_vertices"=>("1",:tensor),
              "region_ids"=>("1",:vector))
    found=false
    for process in values(model.computed_processes)
        family=process.required_closure_category
        family in ("r02_fv_face_flux_energy","r02_fv_face_flux_species") || continue
        found=true;unit=family=="r02_fv_face_flux_energy" ? "J/m^3" : "1/m^3"
        expected=merge(base,Dict("field"=>(unit,:cells),"boundary"=>(unit,:faces)))
        Set(keys(process.inputs))==Set(keys(expected)) || return false
        for (name,(expected_unit,expected_shape)) in expected
            ref=process.inputs[name]
            typ=if startswith(ref,"parameter:")
                model.parameters[ref[11:end]].type
            elseif startswith(ref,"store:")
                model.stores[ref[7:end]].type
            else
                return false
            end
            typ.unit==expected_unit && typ.shape==expected_shape || return false
        end
    end
    found
end
function load_library!(library,input)
    isempty(library) && return
    isdir(library) || error("declared process model library does not exist")
    raw=TOML.parsefile(input);haskey(raw,"semantic") || return
    for path in sort(filter(p->isfile(p) && endswith(p,".corrected_fv.toml"),readdir(library;join=true)))
        try
            proof_path=path[1:end-length(".corrected_fv.toml")]*".corrected_fv.proof.toml"
            isfile(proof_path) || continue
            proof=TOML.parsefile(proof_path);card=TOML.parsefile(path)
            get(proof,"schema","")=="validated_corrected_fv_publication_v1" && get(proof,"status","")=="validated" &&
                get(card,"status","")=="validated" && card["model_key"]==proof["model_key"] || error("invalid corrected FV publication")
            filehash(path)==proof["model_card_sha256"] || error("published corrected FV model changed")
            for field in ("validation","staged_model","stage_status","source_pdf","holdout_input","holdout_plan",
                          "holdout_reference","analytic_patch","domain_negative","production_result")
                evidence=String(proof[field]);isfile(evidence) && filehash(evidence)==proof[field*"_sha256"] ||
                    error("corrected FV evidence missing or changed: $field")
            end
            for name in ("semantic_corrected_fv_registration.jl", "semantic_fv_nonorthogonal_operator.jl")
                filehash(joinpath(@__DIR__,name))==proof["validation_sources_sha256"][name] ||
                    error("corrected FV model implementation changed: $name")
            end
            corrected_contract_compatible(raw) && register_corrected_fv!(raw,card)
        catch err
            err isa InterruptException && rethrow()
            @warn "Corrected FV model could not be loaded; retaining other models" card=path reason=sprint(showerror,err)
        end
    end
end
end

module SpectralAlphaLoader
using TOML, SHA
include(joinpath(@__DIR__, "semantic_spectral_alpha_registration.jl"))
include(joinpath(@__DIR__, "law_semantic_interface_overlay.jl"))
const REGISTRATION = joinpath(@__DIR__, "semantic_spectral_alpha_registration.jl")
filehash(path) = bytes2hex(sha256(read(path)))

function load_library!(library, input)
    isempty(library) && return
    cards=sort(filter(name->endswith(name,".spectral_alpha.toml"),readdir(library;join=true)))
    isempty(cards) && return
    bytes=read(input)
    raw=TOML.parse(String(copy(bytes)))
    haskey(raw,"semantic") || return
    merge_semantic_interface_overlay!(raw,bytes,get(ENV,"FUSIONCONCEPT_MECHANISM_INTERFACE_OVERLAY",""))
    for path in cards
        card=TOML.parsefile(path)
        card["schema"]=="validated_local_spectral_alpha_v1" &&
            card["status"]=="validated" && card["registration_sha256"]==filehash(REGISTRATION) ||
            error("invalid spectral alpha publication or changed registration source")
        proof=card["validation"]
        filehash(proof["path"])==proof["sha256"] || error("spectral alpha validation digest differs")
        validation=TOML.parsefile(proof["path"])
        validation["status"]=="passed_conditional_numerical_validation" &&
            validation["model_key"]==card["model_key"] || error("spectral alpha validation is incomplete")
        for evidence in values(validation["evidence"])
            filehash(evidence["path"])==evidence["sha256"] || error("spectral alpha validation evidence changed")
        end
        IterSpectralTrial.register!(raw; publication_key=card["model_key"]) && return
    end
end
end

length(ARGS)>=2 || error("usage: semantic_model_registry_dispatch.jl ENTRY SCRIPT_ARGUMENTS...")
forward=ARGS[2:end]
input_index=findfirst(==("--semantic-input"),forward)
input=input_index===nothing ? forward[1] : input_index<length(forward) ? forward[input_index+1] : error("semantic input missing")
using FusionConceptStage01: load_model_library!
library=get(ENV,"FUSIONCONCEPT_PROCESS_MODEL_LIBRARY","")
!isempty(library) && isfile(joinpath(library,"library.toml")) && load_model_library!(library)
TypedReferenceExpressionLoader.load_library!(library,input)
CorrectedReferenceFVLoader.load_library!(library,input)
SpectralAlphaLoader.load_library!(library,input)
include(joinpath(@__DIR__,"semantic_model_registry_bootstrap.jl"))
