# ============================================================================
# check_semantic_model.jl — parse the KMAX semantic TOML and validate its
# G1/G2/G3 declarations, mechanism port network and declared constraints.
# ============================================================================
using FusionConceptStage01
using TOML, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
const path = joinpath(ROOT, "models", "kmax_semantic.toml")
const raw = TOML.parsefile(path)
const model = FusionConceptStage01.IR.parse_semantic_model(raw)

println("model_id = ", model.model_id, "  candidate_id = ", model.candidate_id)
println("stores=", length(model.stores), " parameters=", length(model.parameters),
    " conserved_processes=", length(model.conserved_processes),
    " computed_processes=", length(model.computed_processes),
    " boundaries=", length(model.boundaries), " constraints=", length(model.constraints))
g1 = count(p -> p.layer == "G1", values(model.computed_processes))
g2 = count(p -> p.layer == "G2", values(model.computed_processes))
g3 = count(p -> p.layer == "G3", values(model.computed_processes))
@printf("computed processes by layer: G1=%d G2=%d G3=%d\n", g1, g2, g3)

for id in sort!(collect(keys(model.computed_processes)))
    p = model.computed_processes[id]
    println("  [", p.layer, "] ", id, "  <- ", join(sort!(collect(keys(p.inputs))), ","))
end

for decl in raw["semantic"]["mechanism_subgraphs"]
    view = FusionConceptStage01.declared_mechanism(model, decl)
    println("\nmechanism '", decl["id"], "': ports=", length(view.ports),
        "  dependencies=", length(view.dependencies))
    for port in view.ports
        @printf("  %-8s %-38s %-18s %s\n", string(port.direction), port.role,
            port.quantity, port.source)
    end
end

println("\nconstraints:")
for c in model.constraints
    println("  ", c.id, ": ", c.process_id, " ", c.comparison, " ", c.threshold, " ", c.unit,
        "  required=", c.required)
end
