const _HIFI_VERIFIER_REGISTRY = Dict{String,Function}()
const _HIFI_VERIFIER_LOCK = ReentrantLock()

function register_hifi_backend!(name::AbstractString,fn::Function)
    isempty(name) && throw(ArgumentError("high-fidelity backend needs a name"))
    lock(_HIFI_VERIFIER_LOCK) do
        _HIFI_VERIFIER_REGISTRY[String(name)]=fn
    end
end

has_hifi_backend(name::AbstractString="l5_full")=lock(_HIFI_VERIFIER_LOCK) do
    haskey(_HIFI_VERIFIER_REGISTRY,name)
end

function run_hifi_backend(name::AbstractString,args...;kwargs...)
    verifier=lock(_HIFI_VERIFIER_LOCK) do
        get(_HIFI_VERIFIER_REGISTRY,name,nothing)
    end
    verifier===nothing && throw(ArgumentError("high-fidelity backend $name is not loaded"))
    Base.invokelatest(verifier,args...;kwargs...)
end

function ensure_l5_backend!()
    if !has_hifi_backend("l5_full")
        pkg=Base.identify_package("L5Full")
        pkg===nothing && throw(ArgumentError("L5Full is absent from the Julia load path"))
        Base.require(pkg)
    end
    has_hifi_backend("l5_full") || error("L5Full did not register its verification backend")
    nothing
end

function __init__()
    project=joinpath(@__DIR__,"l5_full")
    project in LOAD_PATH || push!(LOAD_PATH,project)
end
