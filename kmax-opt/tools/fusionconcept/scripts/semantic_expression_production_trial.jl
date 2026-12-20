# Evaluate an unvalidated expression only in this isolated trial process.
# No result here publishes the model or establishes an error bound.
using FusionConceptStage01, TOML
const F=FusionConceptStage01
include(joinpath(@__DIR__,"semantic_expression_registration.jl"))

length(ARGS) in (6,7) || error("usage: CARD INPUT OUTPUT DT STEPS TOL [TRAJECTORY_TOL]")
card_path,input,out,dt,steps,tol=ARGS[1:6]
card=TOML.parsefile(card_path);raw=TOML.parsefile(input)
register_expression_model!(raw,card;allow_unvalidated=true) || error("trial card does not match candidate")
comp=F.lower_semantic_model(raw)
function contains_value(node, wanted)
    node isa AbstractDict && return any(contains_value(v,wanted) for v in values(node))
    node isa AbstractVector && return any(contains_value(v,wanted) for v in node)
    node isa AbstractString && return node==wanted
    false
end
contains_value(comp.report,String(card["model_key"])) || error("the ordinary semantic selector did not select the trial model")
include(joinpath(@__DIR__,"run.jl"))
trajectory_tol=length(ARGS)==7 ? ARGS[7] : tol
main(["--semantic-input",input,"--run-dir",out,"--solve","implicit","--dt",dt,"--steps",steps,
      "--tol",tol,"--trajectory-tol",trajectory_tol])
