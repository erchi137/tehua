using SHA
include("run_l5_beta3.jl")
include(joinpath(BURN_ROOT,"test","l5_beta3.jl"))

const BURN_BASE="311890a81d17bae771c396872952bd384dc6e4b9"
const BURN_POLICY="docs/ROOT_CAUSES_AND_BLACKLIST.md"
const OFFLINE_RULE="| 在无外网的计算节点下载依赖、拉取仓库或调用 Git 完成作业 | 提交前在登录节点备齐运行时、依赖、源码、测试数据和续算输入，记录版本与 SHA-256。提交端检查 Git 基线和改动范围，计算节点从共享存储读取执行包、校验哈希并离线运行 |"
const BURN_MANIFEST="fusionconcept_l5_beta3_offline_inputs_v1"
burn_git(args...)=Cmd(Cmd(["git",args...]);dir=BURN_ROOT)
git_paths(args...)=split(read(burn_git(args...),String),'\0';keepempty=false)

function check_burn_tree()
    expected=Set(vcat(["src/l5_gyrokinetic/"*n*".jl" for n in
        ("L5Gyrokinetic","flux_tube_geometry","neoclassical_3d","gyrokinetic_fluxtube","experiments_gk","bridge_gk")],
        ["src/l5_edge_burn/"*n*".jl" for n in
        ("L5EdgeBurn","multispecies_fp_burn","kinetic_edge_sheath","experiments_edge_burn","bridge_edge_burn")],
        ["scripts/run_l5_beta2.jl","scripts/validate_l5_beta2.jl","test/l5_beta2.jl",
         "scripts/run_l5_beta3.jl","scripts/validate_l5_beta_complete.jl","test/l5_beta3.jl"]))
    adds=union(git_paths("diff","--diff-filter=A","--name-only","--no-renames","-z",BURN_BASE),
        git_paths("ls-files","--others","--exclude-standard","-z"))
    modified=git_paths("diff","--diff-filter=a","--name-only","--no-renames","-z",BURN_BASE)
    normalize_doc(v)=replace(v,"\r\n"=>"\n")
    old=normalize_doc(read(burn_git("show",BURN_BASE*":"*BURN_POLICY),String))
    new=normalize_doc(read(joinpath(BURN_ROOT,BURN_POLICY),String))
    policy_ok=count(OFFLINE_RULE,new)==1 && replace(new,OFFLINE_RULE*"\n"=>"")==old
    policy_ok && filter!(!=(BURN_POLICY),modified)
    tracked=git_paths("ls-files","-z","--","runs/","*.jls")
    branch=strip(read(burn_git("branch","--show-current"),String))
    ancestor=success(burn_git("merge-base","--is-ancestor",BURN_BASE,"HEAD"))
    root_matches=realpath(strip(read(burn_git("rev-parse","--show-toplevel"),String)))==realpath(BURN_ROOT)
    issues=(;modified,extra=sort(collect(setdiff(adds,expected))),missing=sort(collect(setdiff(expected,adds))),tracked)
    (;passed=all(isempty,values(issues)) && branch=="l5-beta-complete" && ancestor && root_matches && policy_ok,
        baseline=BURN_BASE,branch,ancestor,root_matches,policy_ok,authorized_policy=BURN_POLICY,
        allowed_additions=length(expected),issues...)
end

function scan_burn_files(files)
    bare_catch,internal_calls,dynamic_source=String[],String[],String[]
    for path in files
        endswith(path,".jl") && isfile(joinpath(BURN_ROOT,path)) || continue
        source=read(joinpath(BURN_ROOT,path),String)
        occursin(r"(?m)^\h*catch\h*(?:#[^\r\n]*)?\r?$",source) && push!(bare_catch,path)
        startswith(path,"scripts/") && occursin(r"\bF\._\w+",source) && push!(internal_calls,path)
        occursin(r"\bMeta\s*\.\s*parse\b|@[e]val\b|\b[e]val\s*\(",source) && push!(dynamic_source,path)
    end
    nonportable,temporary=String[],String[]
    runs=joinpath(BURN_ROOT,"runs")
    if isdir(runs)
        for (path,dirs,entries) in walkdir(runs)
            for d in dirs
                (startswith(d,"continuation-") || startswith(d,"regressions-") ||
                    path==runs && !(d in basename.((G_OUTPUT,BURN_OUTPUT)))) && push!(temporary,relpath(joinpath(path,d),runs))
            end
            for entry in entries
                endswith(entry,".toml") || endswith(entry,".log") || continue
                EdgeBurn.Receipts.has_machine_path(read(joinpath(path,entry),String)) &&
                    push!(nonportable,relpath(joinpath(path,entry),runs))
            end
        end
    end
    issues=(;bare_catch,internal_calls,dynamic_source,nonportable,temporary)
    (;passed=all(isempty,values(issues)),source_file_count=count(p->endswith(p,".jl"),files),issues...)
end

burn_file_hash(path)=bytes2hex(open(sha256,path))
burn_sources()=unique(git_paths("ls-files","--cached","--others","--exclude-standard","-z"))

function stage_burn_inputs(path)
    haskey(ENV,"LSB_JOBID") && error("stage source and dependencies on the submission host")
    tree=check_burn_tree()
    tree.passed || error("submission worktree hygiene failed")
    files=burn_sources()
    scan_burn_files(files).passed || error("submission source or output hygiene failed")
    inputs=vcat(["runs/l5-beta2-validation/"*n*".toml" for n in
        ("validation","benchmark_g","core_checks","gyrokinetic_transport_oracle_truth","oracle_replay")],
        ["runs/l5-beta-complete-validation/"*n*".toml" for n in
        ("mirror_kinetic_coarse","mirror_kinetic_refined","benchmark_h_training")])
    hashes(paths)=Dict(p=>burn_file_hash(joinpath(BURN_ROOT,p)) for p in paths)
    payload=(;schema=BURN_MANIFEST,julia=string(VERSION),tree,sources=hashes(files),inputs=hashes(inputs))
    EdgeBurn.signed_write(path,payload)
end

function verify_burn_inputs(path)
    p=EdgeBurn.read_signed(path,BURN_MANIFEST)
    p["julia"]==string(VERSION) && p["tree"]["passed"] && p["tree"]["baseline"]==BURN_BASE ||
        error("incompatible staged inputs")
    sources=p["sources"]
    actual=Set{String}()
    for (dir,dirs,entries) in walkdir(BURN_ROOT)
        relpath(dir,BURN_ROOT)=="." && filter!(d->!(d in ("runs",".git")),dirs)
        for entry in entries
            relpath(dir,BURN_ROOT)=="." && entry==".git" && continue
            push!(actual,replace(relpath(joinpath(dir,entry),BURN_ROOT),'\\'=>'/'))
        end
    end
    mismatches=sort!(collect(union(setdiff(actual,keys(sources)),setdiff(keys(sources),actual))))
    for (file,digest) in merge(sources,p["inputs"])
        !isabspath(file) && !occursin('\\',file) && !(".." in split(file,'/')) || error("nonportable manifest key")
        full=joinpath(BURN_ROOT,file)
        isfile(full) && burn_file_hash(full)==digest || push!(mismatches,file)
    end
    tree=EdgeBurn.named_record(p["tree"])
    (;tree...,passed=tree.passed && isempty(mismatches),mismatches,source=collect(keys(sources)))
end

function l5_beta_complete_hygiene(manifest=nothing)
    if manifest===nothing
        haskey(ENV,"LSB_JOBID") && error("compute jobs require a staged offline manifest")
        tree=check_burn_tree()
        scan=scan_burn_files(burn_sources())
        return (;tree...,scan...,passed=tree.passed && scan.passed,mode="working_tree")
    end
    result=verify_burn_inputs(manifest)
    scan=scan_burn_files(result.source)
    tree=Base.structdiff(result,(;source=result.source))
    (;tree...,scan...,passed=tree.passed && scan.passed,mode="offline_sha256")
end

function full_regressions(output)
    suites=("stage92","stage3","l5_alpha","l5_alpha2a","l5_alpha2b","l5_beta1","l5_beta2","l5_beta3")
    results=Vector{NamedTuple}(undef,length(suites))
    # Each process owns one core, with one additional core for the 3D suite.
    slots=parse(Int,get(ENV,"LSB_DJOB_NUMPROC","3"))
    workers=clamp(slots-1,1,length(suites))
    began=time_ns()
    mktempdir(output;prefix="regressions-") do parent
        next=Threads.Atomic{Int}(1)
        @sync for _ in 1:workers
            Threads.@spawn while true
                i=Threads.atomic_add!(next,1)
                i<=length(suites) || break
                name=suites[i]
                scratch=mkpath(joinpath(parent,name))
                selected=startswith(name,"stage")
                entry=selected ? "test/runtests.jl" : "test/"*name*".jl"
                threads=name=="l5_alpha2b" ? 2 : 1
                cmd=Cmd(`$(Base.julia_cmd()) --startup-file=no --threads=$threads --heap-size-hint=1500M --project=. $entry`;dir=BURN_ROOT)
                cmd=addenv(cmd,"TMPDIR"=>scratch,"TEMP"=>scratch,"TMP"=>scratch,
                    "OPENBLAS_NUM_THREADS"=>"1","MKL_NUM_THREADS"=>"1")
                selected && (cmd=addenv(cmd,"FUSIONCONCEPT_TEST_SUITES"=>name))
                started=time_ns()
                raw=joinpath(scratch,"result.txt")
                proc=open(raw,"w") do io
                    run(pipeline(ignorestatus(cmd);stdout=io,stderr=io))
                end
                elapsed_seconds=(time_ns()-started)*1e-9
                body=read(raw,String)
                for (from,to) in ((scratch,"regression-scratch"),(BURN_ROOT,"workspace"),(dirname(Sys.BINDIR),"julia-runtime"))
                    for spell in (from,replace(from,'\\'=>'/'))
                        body=replace(body,spell=>to)
                    end
                end
                log=name*".log"
                lines=split(body,'\n')
                write(joinpath(output,log),join((EdgeBurn.Receipts.has_machine_path(v) ?
                    "[host-specific stack frame]" : v for v in lines),'\n'))
                results[i]=(;name,passed=success(proc),log,elapsed_seconds)
                println("Regression ",name," passed=",success(proc)," elapsed_seconds=",round(elapsed_seconds;digits=2))
                flush(stdout)
            end
        end
    end
    (;passed=all(r->r.passed,results),suites=results,parallel_workers=workers,elapsed_seconds=(time_ns()-began)*1e-9)
end

function validate_l5_beta_complete(manifest=nothing)
    manifest!==nothing && (ENV["JULIA_PKG_OFFLINE"]="true")
    Threads.nthreads()>1 && VERSION==v"1.10.5" || error("validation requires threaded Julia 1.10.5")
    BLAS.set_num_threads(1)
    began=time_ns()
    output=mkpath(BURN_OUTPUT)
    R=EdgeBurn.Receipts
    clean=l5_beta_complete_hygiene(manifest)
    R.write_mhd_receipt(joinpath(output,"hygiene.toml"),clean)
    clean.passed || error("worktree hygiene failed before validation")
    h=run_l5_beta3(output)
    check_start=time_ns()
    ops=beta3_operator_checks()
    gradient=map(r->EdgeBurn.h_gradient_check(EdgeBurn.burn_support(r)),h.records)
    core=(;passed=all(g->g.passed,gradient),ops...,gradient,elapsed_seconds=(time_ns()-check_start)*1e-9)
    R.write_mhd_receipt(joinpath(output,"core_checks.toml"),core)
    println("H / replay / gradients: ",h.benchmark.passed," / ",h.replay.passed," / ",core.passed)
    flush(stdout)
    reg=h.passed && core.passed ? full_regressions(output) :
        (;passed=false,suites=[],elapsed_seconds=0.,reason="numerical qualification pending")
    R.write_mhd_receipt(joinpath(output,"regressions.toml"),reg)
    clean=l5_beta_complete_hygiene(manifest)
    R.write_mhd_receipt(joinpath(output,"hygiene.toml"),clean)
    gates=(;operators_and_gradients=core.passed,benchmark_h=h.benchmark.passed,oracle=h.replay.passed,
        eight_suites=reg.passed,hygiene=clean.passed)
    v=(;passed=all(values(gates)),gates,elapsed_seconds=(time_ns()-began)*1e-9,
        benchmark_and_replay_seconds=h.elapsed_seconds,regressions_seconds=reg.elapsed_seconds,
        julia_version=string(VERSION),cpu_threads=Threads.nthreads(),regression_workers=get(reg,:parallel_workers,0),
        scheduler=haskey(ENV,"LSB_JOBID") ? "LSF" : "local",job=get(ENV,"LSB_JOBID","local"),
        compute_host=get(ENV,"HOSTNAME",get(ENV,"COMPUTERNAME","local")),full_physics_verified_net_gain=false)
    R.write_mhd_receipt(joinpath(output,"validation.toml"),v)
    v
end

if abspath(PROGRAM_FILE)==@__FILE__
    if length(ARGS)==2 && first(ARGS)=="--stage-offline"
        stage_burn_inputs(last(ARGS))
    else
        manifest=isempty(ARGS) ? nothing : length(ARGS)==2 && first(ARGS)=="--offline" ? last(ARGS) :
            throw(ArgumentError("expected no arguments, --stage-offline <file> or --offline <file>"))
        result=validate_l5_beta_complete(manifest)
        println("L5 beta complete passed=",result.passed," elapsed_seconds=",result.elapsed_seconds)
        exit(result.passed ? 0 : 1)
    end
end
