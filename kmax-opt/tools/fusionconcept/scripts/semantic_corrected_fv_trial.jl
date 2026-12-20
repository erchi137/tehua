# Isolated unvalidated-model trial; this entry never publishes a model.
using FusionConceptStage01,TOML
const F=FusionConceptStage01
include(joinpath(@__DIR__,"semantic_corrected_fv_registration.jl"))
length(ARGS)==7 || error("usage: CARD INPUT NEW_RUN_DIR DT STEPS TOL TRAJECTORY_TOL")
card,input,out,dt,steps,tol,trajectory_tol=ARGS
raw=TOML.parsefile(input);modelcard=TOML.parsefile(card)
register_corrected_fv!(raw,modelcard;allow_unvalidated=true) || error("model card did not match semantic candidate")
comp=F.lower_semantic_model(raw)
function has_model(node,prefix)
    node isa AbstractDict && return any(has_model(v,prefix) for v in values(node))
    node isa AbstractVector && return any(has_model(v,prefix) for v in node)
    node isa AbstractString && return startswith(node,prefix)
    false
end
has_model(comp.report,String(modelcard["model_key"])) || error("ordinary selector did not choose trial model")
include(joinpath(@__DIR__,"run.jl"))
main(["--semantic-input",input,"--run-dir",out,"--solve","implicit","--dt",dt,"--steps",steps,
      "--tol",tol,"--trajectory-tol",trajectory_tol])
