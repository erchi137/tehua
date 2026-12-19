"""Isolated closure, constraint, and mechanism registries for a model-library version."""
struct RegistryContext
    semantic::Dict{String,Any}
    constraints::Dict{String,Any}
    mechanisms::Dict{String,Any}
    lock::ReentrantLock
end

const _DEFAULT_REGISTRY_CONTEXT = RegistryContext(Dict{String,Any}(),Dict{String,Any}(),Dict{String,Any}(),ReentrantLock())

"""Create a registry with the default built-in models and no mounted cards."""
function RegistryContext()
    builtins(entries)=Dict{String,Any}(k=>v for (k,v) in entries if isempty(v.card_digest))
    lock(_DEFAULT_REGISTRY_CONTEXT.lock) do
        RegistryContext(builtins(_DEFAULT_REGISTRY_CONTEXT.semantic),
            builtins(_DEFAULT_REGISTRY_CONTEXT.constraints),Dict{String,Any}(),ReentrantLock())
    end
end

function Base.copy(context::RegistryContext)
    lock(context.lock) do
        RegistryContext(copy(context.semantic),copy(context.constraints),copy(context.mechanisms),ReentrantLock())
    end
end

current_registry_context() =
    get(task_local_storage(), :fusionconcept_registry_context, _DEFAULT_REGISTRY_CONTEXT)::RegistryContext

"""Compile, solve and assess inside an explicitly supplied registry."""
with_registry_context(f::Function, context::RegistryContext) =
    task_local_storage(f, :fusionconcept_registry_context, context)

semantic_model_registry() = current_registry_context().semantic
physical_constraint_registry() = current_registry_context().constraints
