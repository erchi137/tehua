using FusionConceptStage01,TOML
const F=FusionConceptStage01
include(joinpath(@__DIR__,"semantic_corrected_fv_registration.jl"))
length(ARGS)==3 || error("usage: CARD INPUT NEW_OUTPUT")
card,input,out=ARGS;ispath(out) && error("output exists")
raw=TOML.parsefile(input);register_corrected_fv!(raw,TOML.parsefile(card);allow_unvalidated=true) || error("card mismatch")
F.lower_semantic_model(raw)
function negative(port,edit!)
    bad=deepcopy(raw)
    process=first(filter(p->get(p,"required_closure_category","")=="r02_fv_face_flux_energy",bad["semantic"]["computed_processes"]))
    ref=String(process["inputs"][port]);startswith(ref,"parameter:") || error("parameter required")
    parameter=only(filter(p->String(p["id"])==ref[11:end],bad["semantic"]["parameters"]))
    edit!(parameter["value"])
    try
        F.lower_semantic_model(bad)
        error("out-of-domain candidate was accepted")
    catch err
        err isa F.SemanticAssemblyError && err.code in ("closure_domain_uncovered","applicability_unknown") || rethrow()
        return err.code
    end
end
a=negative("mesh_velocity",v->(v[1][2]+=0.01))
b=negative("diffusivity",v->(v[2]*=1.5))
open(out,"w") do io
    TOML.print(io,Dict("status"=>"rejected", "nonrigid_mesh_code"=>a,"nonuniform_diffusivity_code"=>b))
end
