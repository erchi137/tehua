
using FusionConceptStage01, TOML
using LinearAlgebra: BLAS

# The comparison runs each source tree under its own Julia project and process.
const STAGE107_PROJECT=dirname(Base.active_project())
include(joinpath(STAGE107_PROJECT,"scripts","run_stage6_discovery.jl"))

function stage107_cpu_seconds()
    # libuv uv_rusage_t starts with two uv_timeval_t values, each two C longs.
    storage=Vector{UInt64}(undef,18)
    GC.@preserve storage begin
        result=ccall(:uv_getrusage,Cint,(Ptr{Cvoid},),pointer(storage))
        iszero(result) || error("uv_getrusage failed with code $result")
        times=Ptr{Clong}(pointer(storage))
        unsafe_load(times,1)+unsafe_load(times,3)+1e-6*(unsafe_load(times,2)+unsafe_load(times,4))
    end
end

function stage107_benchmark_case(output,library,width)
    Threads.nthreads()==3 || error("The benchmark requires three Julia threads")
    BLAS.set_num_threads(1)
    load_model_library!(library)
    length(loaded_model_cards())==9 || error("The comparison requires the nine-card release")
    seeds=stage105_seed_profile("heterogeneous")
    budget=length(seeds)+9
    cache=isdefined(FusionConceptStage01,:ShellGeometryCache) ?
        FusionConceptStage01.ShellGeometryCache() : nothing
    function search()
        run_stage6_discovery(joinpath(output,"checkpoint");task=ConceptTask(require_engineering_bounds=true,
            max_step_attempts=200),budget,generations=1,seed=20261204,seeds,proposal_width=width,
            seed_workers=3,candidate_workers=3,search_schedule="stage105",candidate_timeout=360.0)
    end
    cpu_start=stage107_cpu_seconds()
    started=time_ns()
    summary=cache===nothing ? with_shell_geometry_cache(search) : with_shell_geometry_cache(search;cache)
    wall=(time_ns()-started)/1e9
    cpu=stage107_cpu_seconds()-cpu_start
    peak=Sys.maxrss()
    rows=summary["candidate_lineage"]
    families=Dict{String,Int}()
    for row in rows
        family=get(row,"progress_family","")
        isempty(family) || (families[family]=get(families,family,0)+1)
    end
    hits=cache===nothing ? 0 : cache.hits[]
    misses=cache===nothing ? 0 : cache.misses[]
    result=Dict("proposal_width"=>width,"seed"=>20261204,"budget"=>budget,"candidates"=>length(rows),
        "hard_rejects"=>length(summary["hard_reject"]),"wall_seconds"=>wall,"cpu_seconds"=>cpu,
        "mean_cores"=>cpu/wall,"thread_utilization"=>cpu/(3wall),"process_peak_rss_bytes"=>peak,
        "shared_geometry_hits"=>hits,"shared_geometry_misses"=>misses,
        "shared_geometry_hit_rate"=>hits+misses==0 ? "unavailable" : hits/(hits+misses),
        "progress_family_counts"=>families,"model_library_fingerprint"=>model_library_fingerprint())
    write_stage6_toml(joinpath(output,"benchmark.toml"),result)
    length(rows)==budget || error("The benchmark did not fill the signed candidate budget")
    result
end

function stage107_main(args)
    if length(args)==4 && first(args)=="--case"
        stage107_benchmark_case(args[2],args[3],parse(Int,args[4]))
        return 0
    end
    length(args)==3 || error("usage: validate_stage107.jl OUTPUT_ROOT NINE_CARD_LIBRARY BASELINE_PROJECT")
    root,lib,baseline=abspath.(args)
    startswith(basename(root),"stage107-") || error("Use a new stage107-* output directory")
    mkpath(root)
    reports=map(((baseline,3),(STAGE107_PROJECT,9))) do (project,width)
        output=joinpath(root,"width-$width")
        ispath(output) && error("Choose a new benchmark output directory")
        mkpath(output)
        julia=Base.julia_cmd()
        source=@__FILE__
        trial=addenv(`$julia -O1 --threads=3 --startup-file=no --project=$project $source --case $output $lib $width`,
            "OPENBLAS_NUM_THREADS"=>"1")
        run(trial)
        TOML.parsefile(joinpath(output,"benchmark.toml"))
    end
    old,new=reports
    old["model_library_fingerprint"]==new["model_library_fingerprint"] &&
        old["budget"]==new["budget"] || error("The compared runs used different libraries or budgets")
    speedup=old["wall_seconds"]/new["wall_seconds"]
    utilization_points=100*(new["thread_utilization"]-old["thread_utilization"])
    receipt=Dict("width_3"=>old,"width_9"=>new,"speedup"=>speedup,
        "utilization_percentage_point_change"=>utilization_points)
    write_stage6_toml(joinpath(root,"comparison.toml"),receipt)
    TOML.print(stdout,receipt;sorted=true)
    0
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && exit(stage107_main(ARGS))
