# Register a staged reference operator only inside this validation process.
# Formal search never invokes this entry point; the holdout goes through the
# ordinary semantic evaluator after process-local trial registration.
using FusionConceptStage01, TOML
const F=FusionConceptStage01

include(joinpath(@__DIR__,"semantic_reference_model_library.jl"))

length(ARGS) in (6,8) || error("usage: CARD_TOML INPUT OUTPUT DT STEPS TOL [TRAJECTORY_TOL NEGATIVE_REPORT]")
card_path,input,out,dt,steps,tol=ARGS[1:6]
raw=TOML.parsefile(input);model=F.IR.parse_semantic_model(raw);register_reference_face_operator!(model,TOML.parsefile(card_path);allow_unvalidated=true) || error("trial card is incompatible")
if length(ARGS)==8
    negative=deepcopy(raw)
    flux=first(filter(p->get(p,"required_closure_category","") in
        ("r02_fv_face_flux_energy","r02_fv_face_flux_species"),negative["semantic"]["computed_processes"]))
    ref=String(flux["inputs"]["mesh_velocity"]);startswith(ref,"parameter:") || error("negative requires mesh parameter")
    param=only(filter(p->String(p["id"])==ref[11:end],negative["semantic"]["parameters"]))
    param["value"][1][1]=Float64(param["value"][1][1])+1.0
    code=try
        F.lower_semantic_model(negative)
        "accepted"
    catch err
        err isa F.SemanticAssemblyError || rethrow()
        err.code
    end
    code in ("closure_domain_uncovered","applicability_unknown","port_type_mismatch") || error("out-of-domain trial was not rejected: $code")
    ispath(ARGS[8]) && error("refusing to overwrite negative report")
    open(ARGS[8],"w") do io
        TOML.print(io,Dict("status"=>"rejected","code"=>code,"input_change"=>"one mesh-velocity vertex changed"))
    end
end
include(joinpath(@__DIR__,"run.jl"))
trajectory_tol=length(ARGS)==8 ? ARGS[7] : tol
main(["--semantic-input",input,"--run-dir",out,"--solve","implicit","--dt",dt,"--steps",steps,
      "--tol",tol,"--trajectory-tol",trajectory_tol])
