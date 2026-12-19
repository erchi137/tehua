using PrecompileTools: @compile_workload, @setup_workload

function precompile_semantic_trajectory(input, dt, tolerance)
    compilation = load_semantic_candidate(input)
    candidate = compilation.candidate
    construction = complete_construction!(candidate; tolerance)
    construction.summary["status"] == "constructed" ||
        error("precompile workload could not initialize $(basename(input))")
    trajectory = solve_trajectory(candidate; dt, steps=1, tolerance, adaptive=false,
        y0=construction.initial_state, plan=construction.execution_plan,
        initial_evaluation=construction.initial_evaluation)
    trajectory.status === :converged ||
        error("precompile workload could not solve $(basename(input)): $(trajectory.failure)")
    Accounting.semantic_conserved_report(compilation, construction.initial_evaluation,
        trajectory.trajectory; initial_rate_known=get(construction.summary, "initial_rate_available", true))
    nothing
end

const PRECOMPILE_SEMANTIC_INPUTS = (
    (joinpath(@__DIR__, "..", "models", "baseline", "mirror.toml"), 5e-7, 1e-3),
    (joinpath(@__DIR__, "..", "models", "law_core", "capability_c_dt_wall_exchange.toml"), 0.01, 1e-7),
)

for (input, _, _) in PRECOMPILE_SEMANTIC_INPUTS
    include_dependency(input)
end

@static if Base.JLOptions().use_compiled_modules != 0
    @setup_workload begin
        @compile_workload begin
            with_registry_context(RegistryContext()) do
                for (input, dt, tolerance) in PRECOMPILE_SEMANTIC_INPUTS
                    precompile_semantic_trajectory(input, dt, tolerance)
                end
            end
        end
    end
end
