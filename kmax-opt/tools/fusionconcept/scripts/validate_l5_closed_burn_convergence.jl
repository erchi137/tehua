include(joinpath(@__DIR__,"run_l5_full.jl"))

function write_closed_burn_grid_result(measure,record,path;error_io=stderr)
    start=time_ns()
    # A terminal trial may fail before the beta-backtrack logger is called.
    # Keep just the latest rejected interface regardless of the retry count.
    record_rejection(data)=(record["last_rejected_kinetic_interface"]=L5Full.Receipts.portable_mhd(data))
    try
        value=measure(record_rejection)
        record["measurement"]=L5Full.Receipts.portable_mhd(value)
        record["status"]="computed"
        record["qualified"]=L5Full.closed_burn_grid_qualified(record["measurement"])
    catch err
        err isa InterruptException && rethrow()
        record["status"]="failed"
        record["error"]=replace(sprint(showerror,err),FULL_ROOT=>"{source}")
        showerror(error_io,err,catch_backtrace());println(error_io)
    end
    record["elapsed_s"]=(time_ns()-start)*1e-9
    L5Full.Edge.signed_write(path,record)
    record["status"]=="computed"
end

function collect_closed_burn_grid(output,tree,sources,inputs)
    schema=L5Full.CLOSED_BURN_CONVERGENCE_SCHEMA
    path(level)=joinpath(output,"closed_burn_grid_$(level).toml")
    records=[L5Full.Edge.read_signed(path(level),schema) for level in 0:2]
    all(r["source_sha256"]==sources && r["source_tree"]==tree && r["inputs_sha256"]==inputs &&
        r["level"]==level && r["julia_version"]==string(VERSION) for (level,r) in zip(0:2,records)) ||
        error("closed burn grid receipts differ in case, input, runtime or source")
    L5Full.closed_burn_grid_jobs_valid([r["job_id"] for r in records]) ||
        throw(ArgumentError("three distinct scheduler job IDs required for closed burn grids"))
    completed=all(r->r["status"]=="computed",records)
    completed && !all(r->get(r,"closed_subject",nothing)==get(first(records),"closed_subject",nothing),records) &&
        throw(ArgumentError("closed burn installation or startup differs across grids"))
    measurements=completed ? [r["measurement"] for r in records] : Dict{String,Any}[]
    comparison=completed ? L5Full.closed_burn_grid_comparison(measurements) : nothing
    passed=completed && all(r->r["qualified"]===true,records) && comparison.qualified
    surface_passed=passed && L5Full.closed_burn_subject_matches(get(first(records),"closed_subject",nothing),measurements) &&
        all(m->m["spectrum_domain"]["face"]=="terminal_plasma_emitting_surface" &&
        L5Full.closed_surface_exchange_replayed(m),measurements)
    payload=Dict("schema"=>"l5_full_three_grid_convergence_v1","kind"=>"edge","method"=>schema,
        "source_tree"=>tree,"source_sha256"=>sources,"inputs_sha256"=>inputs,"measurements"=>measurements,
        "grid_jobs"=>[r["job_id"] for r in records],"grid_status"=>[r["status"] for r in records],
        "all_measurements_completed"=>completed,"all_grids_qualified"=>passed,
        "whole_closed_toroidal_burn_validated"=>surface_passed,"full_physics_verified_net_gain"=>false,
        "l5_full_all_physics_pillars_closed"=>false)
    payload["grid_receipt_sha256"]=L5Full.Receipts.payload_sha256.(records)
    shared=("measurement","source_tree","source_sha256","inputs_sha256")
    payload["grid_provenance"]=[Dict(k=>v for (k,v) in r if !(k in shared)) for r in records]
    if comparison!==nothing
        payload["comparisons"]=L5Full.Receipts.portable_mhd(comparison)
        payload["numeric_spectrum_evidence"]=payload["comparisons"]["spectrum"]
    end
    L5Full.Edge.signed_write(joinpath(output,"edge_convergence.toml"),payload)
    println("closed toroidal burn grid measurements completed=",completed," numerical_grid_qualified=",passed,
        " whole_emitting_surface_qualified=",surface_passed)
    return surface_passed
end

function run_closed_burn_convergence(action,output)
    require_full_lsf()
    BLAS.set_num_threads(1)
    schema=L5Full.CLOSED_BURN_CONVERGENCE_SCHEMA
    root=FULL_ROOT
    staged=TOML.parsefile(joinpath(root,"stage_manifest.toml"))
    sources=L5Full.convergence_code_hashes(root)
    tree=staged["source_tree"]
    occursin(r"^[0-9a-f]{40}$",tree) &&
        all(pair->get(staged["source_sha256"],pair.first,nothing)==pair.second,sources) ||
        error("closed burn source differs from its staged Git tree")
    inputs=benchmark_k_input_hashes()
    mkpath(output)
    path(level)=joinpath(output,"closed_burn_grid_$(level).toml")
    action=="collect" && return collect_closed_burn_grid(output,tree,sources,inputs)
    level=parse(Int,action);r=L5Full.closed_burn_grid(level)
    record=Dict{String,Any}("schema"=>schema,"level"=>level,"source_tree"=>tree,"source_sha256"=>sources,
        "inputs_sha256"=>inputs,"julia_version"=>string(VERSION),"job_id"=>full_job_id(),
        "whole_closed_toroidal_burn_validated"=>false,"full_physics_verified_net_gain"=>false)
    function log_progress(stage,seconds)
        println("closed_burn level=",level," stage=",stage," elapsed_s=",round(seconds;digits=3))
        flush(stdout)
    end
    computed=write_closed_burn_grid_result(record,path(level)) do record_rejection
        declared=benchmark_k_declared_input(joinpath(root,"src","l5_full","benchmark_k_production_designs.jl"))
        seed=only(s for s in declared.seeds if s.family=="toroidal")
        numerical=(;r.hybrid_cells,r.hybrid_steps,r.hybrid_markers)
        design=Base.invokelatest(seed.design,seed.coordinates;hybrid_numerics=numerical)
        record["closed_subject"]=design.closed_refinement_subject
        beta_history=Dict{String,Any}()
        record["beta_history"]=beta_history
        function log_beta(stage,data)
            beta_history[stage]=L5Full.Receipts.portable_mhd(data)
            if hasproperty(data,:reason)
                println("closed_burn level=",level," stage=",stage," reason=",data.reason,
                    " rejected=",get(data,:failed_measurement,get(data,:failed_rates_s_inv,get(data,:trial_pressure,nothing))),
                    " retry_damping=",data.damping)
            else
                println("closed_burn level=",level," stage=",stage," pressure_residual=",data.pressure_residual,
                    " field_residual=",data.field_residual," converged=",data.converged)
            end
            flush(stdout)
        end
        L5Full.closed_burn_grid_measure(design,r;progress=log_progress,beta_progress=log_beta,
            on_flux_rejection=record_rejection)
    end
    println("closed_burn level=",level," status=",record["status"]," qualified=",get(record,"qualified",false))
    computed && record["qualified"]
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || error("usage: validate_l5_closed_burn_convergence.jl 0|1|2|collect OUTPUT")
    FULL_REQUIRE_LSF[]=true
    run_closed_burn_convergence(ARGS...) || exit(1)
end
