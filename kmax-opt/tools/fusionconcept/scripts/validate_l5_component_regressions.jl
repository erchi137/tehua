using SHA,TOML
include(joinpath(@__DIR__,"..","src","l5_full","regression_contract.jl"))

function run_l5_component_regressions(args=ARGS)
    require_lsf="--require-lsf" in args
    args=filter(!=("--require-lsf"),args)
    require_lsf && !haskey(ENV,"LSB_JOBID") && error("parallel regression requires an allocated LSF job")
    root=dirname(@__DIR__)
    job_id=get(ENV,"LSB_JOBID","local-"*string(getpid()))
    allocated=parse(Int,get(ENV,"LSB_DJOB_NUMPROC",string(Threads.nthreads())))
    allocated>0 || throw(ArgumentError("positive regression CPU allocation required"))
    # An uncached allocation cannot share package images. Forward the
    # launcher's explicit uncached mode to each isolated suite, and run
    # more independent processes instead of replicating idle JIT threads.
    uncached=Base.JLOptions().use_compiled_modules==0
    # LSF allocation (not the controller thread count) limits children.
    # Keep the four-worker small allocation contract. On larger uncached
    # runs reserve a second thread for parallel reproducibility checks.
    workers=min(allocated,uncached ? clamp(allocated÷2,4,12) : 4)
    threads=max(1,allocated÷workers)
    options=uncached ? ["--compiled-modules=no","--check-bounds=yes"] : String[]
    push!(options,"-O"*string(Base.JLOptions().opt_level))
    part=length(args)==2 && first(args)=="--final-part" ? parse(Int,last(args)) : 0
    collect_parts=length(args)==2 && first(args)=="--final"
    if part!=0 || collect_parts
        require_lsf && (collect_parts || 1<=part<=3) ||
            throw(ArgumentError("invalid distributed final regression"))
    end
    if args==["--check-environment"]
        println("L5 regression environment: job_id=$job_id workers=$workers threads=$threads")
        return (;job_id,workers,threads)
    end
    output=joinpath(root,"runs","l5-full-validation","component-regressions");mkpath(output)
    stage_path=joinpath(root,"stage_manifest.toml")
    manifest=isfile(stage_path) ? TOML.parsefile(stage_path) : Dict("source_sha256"=>Dict())
    suites=copy(L5_COMPONENT_REGRESSIONS)
    final_mode=args==["--final"] || part!=0 || collect_parts
    if final_mode
        occursin(r"^[0-9a-f]{40}$",get(manifest,"source_tree","")) || error("final regression requires a staged Git source tree")
        pushfirst!(suites,L5_COLLABORATION_REGRESSIONS)
        output=part==0 && !collect_parts ? joinpath(root,"runs","l5-full-validation","regressions") : ENV["EVIDENCE"]
        mkpath(output)
    else
        suites[9]=("gamma1_components",last(suites[9]))
        suites[10]=("gamma2_components",last(suites[10]))
        suites[11]=("full_interfaces",filter(!=("l5_full"),last(suites[11])))
    end
    requested=isempty(args) || final_mode ? Set(first.(suites)) : Set(args)
    issubset(requested,Set(first.(suites))) || error("unknown requested regression group")
    suites=filter(s->first(s) in requested,suites)
    jobs=[(suite,name) for (suite,names) in suites for name in names]
    # Disjoint allocations are fixed before dispatch. The finalizer
    # recomputes membership from the staged suite list, never from files
    # found on disk or from a previous successful subset.
    owner(name)=name=="l5_mutual_compensation_e2e" ? 1 :
        name in ("stage92","l5_closed_spectrum_convergence") ? 2 : 3
    if part!=0
        filter!(j->owner(last(j))==part,jobs)
        workers=min(length(jobs),workers)
        threads=allocated÷workers
    end
    records=Vector{Dict{String,Any}}(undef,length(jobs))
    # Launch expensive independent suites first, retaining canonical
    # receipt order and the full worker/thread allocation contract.
    long=("l5_mutual_compensation_e2e","l5_closed_spectrum_convergence","l5_gamma2","stage92")
    order=sortperm(jobs;by=j->something(findfirst(==(last(j)),long),length(long)+1))
    queue=Channel{Int}(length(jobs));foreach(i->put!(queue,i),order);close(queue)
    print_lock=ReentrantLock()
    portable_log(text)=replace(text,root=>"{source}",dirname(Sys.BINDIR)=>"{julia_runtime}",
        homedir()=>"{remote_home}")
    function publish(path,record)
        text=sprint(io->TOML.print(io,record;sorted=true))
        temporary,io=mktemp(dirname(path))
        try
            write(io,text);close(io)
            Base.Filesystem.rename(temporary,path)
        finally
            isopen(io) && close(io)
            isfile(temporary) && rm(temporary)
        end
    end
    if collect_parts
        roots=split(last(args),';')
        length(roots)==3 && allunique(realpath.(roots)) || error("require all three independent allocations")
        ids=String[]
        for (i,folder) in enumerate(roots)
            strip(read(joinpath(folder,"exit"),String))=="0" || error("nonzero allocation exit")
            receipt=TOML.parsefile(joinpath(folder,"partition.toml"))
            receipt["source_tree"]==manifest["source_tree"] &&
                receipt["source_sha256"]==manifest["source_sha256"] &&
                receipt["julia_version"]==string(VERSION) && receipt["part"]==i &&
                receipt["allocation"]==basename(dirname(folder)) &&
                receipt["manifest_sha256"]==bytes2hex(open(sha256,stage_path)) ||
                error("regression partition binding differs")
            push!(ids,receipt["allocation"])
            indices=findall(j->owner(last(j))==i,jobs)
            length(indices)==length(receipt["tests"]) || error("partition is incomplete")
            for (index,test) in zip(indices,receipt["tests"])
                suite,name=jobs[index]
                test["suite"]==suite && test["test"]=="test/"*name*".jl" &&
                    test["passed"] && test["exit_code"]==test["signal"]==0 &&
                    test==TOML.parsefile(joinpath(folder,name*".toml")) || error("failed or reordered suite")
                for (k,suffix) in (("stdout",".log"),("stderr",".err"))
                    test[k]==name*suffix || error("noncanonical suite log path")
                    path=joinpath(folder,test[k])
                    bytes2hex(open(sha256,path))==test[k*"_sha256"] || error("suite log hash mismatch")
                    cp(path,joinpath(output,test[k]))
                end
                records[index]=test
                publish(joinpath(output,name*".toml"),test)
            end
        end
        allunique(ids) || error("repeated regression allocation")
    else
        @sync for _ in 1:workers
            Threads.@spawn for i in queue
                suite,name=jobs[i];started=time_ns()
                out=joinpath(output,name*".log");err=joinpath(output,name*".err")
                selected=suite in ("stage3","stage92","mainline_collaboration")
                entry=selected ? "test/runtests.jl" : "test/"*name*".jl"
                cmd=Cmd(Cmd([joinpath(Sys.BINDIR,Base.julia_exename()),"--project=.","--startup-file=no",
                    options...,"--threads="*string(threads),entry]);dir=root)
                selected && (cmd=addenv(cmd,"FUSIONCONCEPT_TEST_SUITES"=>name))
                process=open(out,"w") do stdout
                    open(err,"w") do stderr
                        run(pipeline(ignorestatus(cmd);stdout,stderr))
                    end
                end
                for path in (out,err)
                    write(path,portable_log(read(path,String)))
                end
                record=Dict{String,Any}("suite"=>suite,"test"=>"test/"*name*".jl","entry"=>entry,
                    "selected_test_suites"=>(selected ? name : ""),
                    "exit_code"=>process.exitcode,"signal"=>process.termsignal,
                    "passed"=>success(process) && iszero(process.termsignal) && filesize(out)>0 &&
                        !occursin(r"GC error|signal \([0-9]+\):|segmentation fault"i,read(err,String)),
                    "elapsed_s"=>(time_ns()-started)*1e-9,"threads"=>threads,
                    "stdout"=>name*".log","stderr"=>name*".err",
                    "stdout_sha256"=>bytes2hex(sha256(read(out))),"stderr_sha256"=>bytes2hex(sha256(read(err))))
                records[i]=record;publish(joinpath(output,name*".toml"),record)
                Base.lock(print_lock) do
                    println(suite," ",name," passed=",record["passed"]," elapsed_s=",record["elapsed_s"])
                    flush(stdout)
                end
            end
        end
        if part!=0
            publish(joinpath(output,"partition.toml"),Dict("source_tree"=>manifest["source_tree"],
                "source_sha256"=>manifest["source_sha256"],"manifest_sha256"=>bytes2hex(open(sha256,stage_path)),
                "allocation"=>"run-"*job_id,"part"=>part,"julia_version"=>string(VERSION),"tests"=>records))
            all(r->r["passed"],records) || error("regression partition failed")
            return records
        end
    end
    groups=[Dict("name"=>suite,"passed"=>all(r->r["passed"],filter(r->r["suite"]==suite,records)),
        "summed_test_elapsed_s"=>sum(r["elapsed_s"] for r in records if r["suite"]==suite)) for (suite,_) in suites]
    receipt=Dict("schema"=>"l5_parallel_component_regressions_v1","julia_version"=>string(VERSION),
        "source_sha256"=>manifest["source_sha256"],"job_id"=>job_id,"workers"=>workers,
        "all_component_tests_passed"=>all(r->r["passed"],records),"groups"=>groups,"tests"=>records,
        "requested_full_stack_acceptance_completed"=>false,
        "pending_production_acceptance"=>["Benchmark I real-geometry nuclear-data and model closure",
            "Benchmark J coupled reactor and uncertainty propagation","Benchmark K seven-pillar same-geometry solve and discovery",
            "closed-toroidal burn and SOL refinement","seven-oracle replay and full hifi input completeness"],
        "whole_gamma1_validated"=>false,"whole_gamma2_validated"=>false,
        "l5_full_all_physics_pillars_closed"=>false,"full_physics_verified_net_gain"=>false)
    if collect_parts
        receipt["allocations"]=ids
        receipt["workers"]=sum(min(4,count(j->owner(last(j))==i,jobs)) for i in 1:3)
    end
    isempty(options) || (receipt["worker_options"]=options)
    if final_mode
        receipt["schema"]=L5_FINAL_REGRESSION_SCHEMA
        receipt["source_tree"]=manifest["source_tree"]
        receipt["total_suites"]=length(groups)
        receipt["passed_suites"]=count(g->g["passed"],groups)
    end
    publish(joinpath(output,final_mode ? "regressions.toml" : "component_regressions.toml"),receipt)
    receipt["all_component_tests_passed"] || error("one or more component regressions failed; inspect the retained receipts")
    final_mode && !l5_regression_evidence(receipt;require_collaboration=true) && error("final regression evidence is incomplete")
    receipt
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_l5_component_regressions()
end
