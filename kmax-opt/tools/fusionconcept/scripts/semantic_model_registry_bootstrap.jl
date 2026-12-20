# Load independently validated reference model cards before invoking an ordinary
# semantic generation or evaluation entry point. Model applicability is still
# decided by the existing typed selection and executable predicates.
module ReferenceFaceModelLoader
using FusionConceptStage01, TOML, SHA
const F=FusionConceptStage01
include(joinpath(@__DIR__,"semantic_reference_model_library.jl"))
filehash(path)=bytes2hex(sha256(read(path)))
function load_library!(library,input)
    isempty(library) && return
    isdir(library) || error("declared process model library does not exist")
    raw=TOML.parsefile(input);sem=get(raw,"semantic",Dict());task=get(sem,"physical_task",Dict())
    get(get(task,"mesh_motion",Dict()),"mode","")=="rigid_translation" || return
    model=F.IR.parse_semantic_model(raw)
    registration_source=abspath(joinpath(@__DIR__,"semantic_reference_model_library.jl"))
    for entry in sort(readdir(library;join=true))
        isdir(entry) || continue
        proof_path=joinpath(entry,"proof.toml");card_path=joinpath(entry,"model.toml")
        isfile(proof_path) && isfile(card_path) || continue
        proof=TOML.parsefile(proof_path)
        get(proof,"schema","")=="validated_reference_model_publication_v1" && get(proof,"status","")=="validated" || error("invalid model publication proof")
        filehash(card_path)==proof["model_card_sha256"] || error("published model card hash mismatch")
        for (name,key) in (("staged_model","staged_model_sha256"),("holdout_plan","holdout_plan_sha256"),
                           ("validation","validation_sha256"))
            path=String(proof[name]);isfile(path) && filehash(path)==proof[key] || error("published model evidence mismatch: $name")
        end
        evidence_source=abspath(String(proof["registration_source"]))
        isfile(evidence_source) && filehash(evidence_source)==proof["registration_source_sha256"] ||
            error("published model registration evidence changed after validation")
        filehash(registration_source)==proof["registration_source_sha256"] || error("model registration implementation changed after validation")
        # Loader and full-source hashes describe the validation environment;
        # they do not determine whether a typed model can be loaded.
        card=TOML.parsefile(card_path)
        get(card,"status","")=="validated" || error("unvalidated card cannot enter formal selection")
        reference_card_type_compatible(model,card) || continue
        register_reference_face_operator!(model,card)
    end
end
end

length(ARGS)>=2 || error("usage: semantic_model_registry_bootstrap.jl ENTRY SCRIPT_ARGUMENTS...")
entry=abspath(ARGS[1]);forward=ARGS[2:end]
input_index=findfirst(==("--semantic-input"),forward)
input=input_index===nothing ? forward[1] : input_index<length(forward) ? forward[input_index+1] : error("semantic input missing")
ReferenceFaceModelLoader.load_library!(get(ENV,"FUSIONCONCEPT_PROCESS_MODEL_LIBRARY",""),input)
empty!(ARGS);append!(ARGS,forward)
include(entry)
basename(entry)=="run.jl" && main(ARGS)
