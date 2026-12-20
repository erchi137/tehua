using FusionConceptStage01, TOML
using FusionConceptStage01: ModelContractRequestCache, card_replaceable
using LinearAlgebra: BLAS
using Printf: @sprintf
using Sockets: gethostname

isdefined(@__MODULE__,:stage7_reevaluate) || include("../run_stage7_model_library.jl")
isdefined(@__MODULE__,:stage75_export_frontiers) || include("../export_stage75_hifi.jl")

const RECOVERY_CARD="pulsed_inductive_recovery_circuit"

campaign_root()=abspath(ENV["WORK_ROOT"])
env_int(key)=parse(Int,ENV[key])
worker_profile(id)=isodd(id) ? "steady" : "heterogeneous"
worker_candidate_timeout(id)=isodd(id) ? 300.0 :
    parse(Float64,get(ENV,"HETEROGENEOUS_CANDIDATE_TIMEOUT","360.0"))
worker_proposal_width(threads)=threads==1 ? 1 : min(12,3threads)
# New campaigns exercise mixed corners. Recovered missions retain the exact
# historical task key and support count from their checkpoint.
campaign_task()=discovery_family_task()

function worker_threads()
    threads=haskey(ENV,"WORKER_THREADS") ? tryparse(Int,ENV["WORKER_THREADS"]) : Threads.nthreads()
    threads!==nothing && 1<=threads<=4 || throw(ArgumentError("WORKER_THREADS must be from 1 to 4"))
    threads
end

function campaign_threads!()
    BLAS.set_num_threads(1)
    threads=Threads.nthreads()
    1<=threads<=4 || throw(ArgumentError("launch each worker with --threads=1..4"))
    threads==worker_threads() || throw(ArgumentError("Julia thread count does not match WORKER_THREADS"))
    nothing
end

function atomic_file(f,path)
    mkpath(dirname(path))
    tmp,io=mktemp(dirname(path))
    try
        f(io)
        close(io)
        Base.Filesystem.rename(tmp,path)
    finally
        isopen(io) && close(io)
        isfile(tmp) && rm(tmp)
    end
end

atomic_toml(path,data)=atomic_file(io->TOML.print(io,data;sorted=true),path)
atomic_line(path,value)=atomic_file(io->println(io,value),path)

function campaign_seeds(profile,library)
    load_model_library!(library)
    seeds=stage105_seed_profile(profile)
    installed=get(ENV,"FUSIONCONCEPT_L5_INSTALLED_SEED","")
    if !isempty(installed)
        config=TOML.parsefile(installed)
        haskey(config,"l5_verification") || throw(ArgumentError("the extra campaign seed needs installed L5 hardware"))
        pushfirst!(seeds,config)
    end
    seeds
end

function campaign_family_counts(rows)
    results=Dict{String,Int}()
    for row in rows
        get(row,"search_budget","")=="progress" || continue
        family=row["progress_family"]
        results[family]=get(results,family,0)+1
    end
    results
end

function candidate_observations(config,row)
    modules=sort!([m["id"] for m in get(config,"mechanism_modules",[])])
    pulsed=haskey(config,"radial_dynamics")
    computed=filter(s->s["status"]=="computed",get(row,"support",[]))
    timed_out="candidate_timeout" in get(row,"hard_reasons",[]) ||
        any(s->s["status"]=="candidate_timeout",get(row,"support_plan",[]))
    closed=pulsed && !isempty(computed) && length(computed)==length(row["support_plan"]) &&
        all(s->s["operating_regime"]=="closed_cycle",computed)
    family=isempty(computed) || isempty(modules) ? "" :
        join((config["geometry"]["metric"],concept_macro_confinement(config),
            pulsed ? "pulsed" : "stationary",join(modules,"+")),"|")
    (;modules,pulsed,computed,timed_out,closed,family)
end
