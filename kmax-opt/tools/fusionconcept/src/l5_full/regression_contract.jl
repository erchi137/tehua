const L5_COMPONENT_REGRESSIONS=[
    ("stage3",["stage3"]),("stage92",["stage92"]),
    ("l5_alpha",["l5_alpha"]),("l5_alpha2a",["l5_alpha2a"]),("l5_alpha2b",["l5_alpha2b"]),
    ("l5_beta1",["l5_beta1"]),("l5_beta2",["l5_beta2"]),("l5_beta3",["l5_beta3"]),
    ("l5_gamma1",["l5_gamma1"]),("l5_gamma2",["l5_gamma2"]),
    ("l5_full",["l5_full_convergence","l5_full_kinetic_smoke","l5_full_burn_window","l5_full_shared_orbits",
        "l5_full_shared_response","l5_full_energy_coupling","l5_full_shared_hybrid","l5_full"])]
const L5_COLLABORATION_REGRESSIONS=("mainline_collaboration",["l5_mutual_compensation_e2e","l5_bidirectional_e2e_smoke",
    "l5_campaign_receipts","l5_generated_engineering","l5_mainline_design_builder_smoke","l5_closed_spectrum_convergence",
    "l5_phase1_gates"])
const L5_FINAL_REGRESSION_SCHEMA="l5_full_parallel_regressions_v2"

function l5_regression_evidence(p;require_collaboration=false)
    schema=get(p,"schema","")
    current=schema==L5_FINAL_REGRESSION_SCHEMA
    current || (!require_collaboration && schema=="l5_full_parallel_regressions_v1") || return false
    suites=current ? [L5_COMPONENT_REGRESSIONS;[L5_COLLABORATION_REGRESSIONS]] : L5_COMPONENT_REGRESSIONS
    groups=get(p,"groups",nothing);tests=get(p,"tests",nothing);sources=get(p,"source_sha256",nothing)
    groups isa AbstractVector && tests isa AbstractVector && sources isa AbstractDict || return false
    get(p,"all_component_tests_passed",false)===true && get(p,"passed_suites",0)==get(p,"total_suites",-1)==length(suites) &&
        length(groups)==length(suites) && all(g->g isa AbstractDict && get(g,"passed",false)===true,groups) &&
        Set(get(g,"name","") for g in groups)==Set(first.(suites)) || return false
    expected=Set((group,"test/"*name*".jl") for (group,names) in suites for name in names)
    length(tests)==length(expected) || return false
    observed=Set{Tuple{String,String}}()
    valid_sha(s)=s isa AbstractString && occursin(r"^[0-9a-f]{64}$",s)
    for test in tests
        test isa AbstractDict && get(test,"passed",false)===true && get(test,"exit_code",-1)==0 || return false
        group=get(test,"suite","");path=get(test,"test","");key=(group,path)
        key in expected && !(key in observed) && valid_sha(get(sources,path,nothing)) || return false
        selected=group in ("stage3","stage92","mainline_collaboration")
        entry=selected ? "test/runtests.jl" : path
        get(test,"entry","")==entry && valid_sha(get(sources,entry,nothing)) &&
            get(test,"selected_test_suites","")==(selected ? splitext(basename(path))[1] : "") &&
            valid_sha(get(test,"stdout_sha256",nothing)) && valid_sha(get(test,"stderr_sha256",nothing)) || return false
        push!(observed,key)
    end
    observed==expected
end
