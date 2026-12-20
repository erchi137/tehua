isdefined(@__MODULE__,:compile_oracle_draft) || include("compile_oracle_card.jl")
isdefined(@__MODULE__,:L5Offline) || include(joinpath(@__DIR__,"..","src","l5_full","offline_bundle.jl"))

const STAGE105_REPO=dirname(@__DIR__)
const STAGE105_STAGE10A=joinpath(STAGE105_REPO,"models","staged","stage10a")
const STAGE105_STAGE10B=joinpath(STAGE105_REPO,"models","staged","stage10b")
const STAGE105_FORMAL=joinpath(STAGE105_REPO,"models","library")
const STAGE105_ORACLE_IDS=("oracle_radial_shear_quench","oracle_sol_impurity_radiation")

function stage105_release_sources()
    core=FC.library_index(STAGE105_FORMAL)
    length(core)==3 || throw(ArgumentError("expected the three formal model cards"))
    oracles=[joinpath(STAGE105_STAGE10A,id*".toml") for id in STAGE105_ORACLE_IDS]
    modules=sort!(filter(p->endswith(p,".toml"),readdir(STAGE105_STAGE10B;join=true)))
    length(modules)==4 || throw(ArgumentError("expected four mechanism modules"))
    index=copy(core)
    for file in [oracles;modules]
        raw=TOML.parsefile(file)
        id=raw["id"]
        basename(file)==id*".toml" && !haskey(index,id) ||
            throw(ArgumentError("duplicate or invalid release ID $id"))
        FC.require_portable_card(raw)
        if file in oracles
            oracle=get(STAGE10_ORACLES,raw["category"],nothing)
            oracle!==nothing && oracle_record(oracle)==raw["oracle"] ||
                throw(ArgumentError("oracle code or provenance does not match the current release: $id"))
        else
            raw["kind"]=="mechanism_module" || throw(ArgumentError("expected a mechanism module: $id"))
        end
        index[id]=FC.card_content_digest(read(file))
    end
    (;oracles,modules,index)
end

function stage105_git_head(repo)
    gitdir=abspath(repo,".git")
    if !ispath(gitdir) && isfile(joinpath(repo,"stage_manifest.toml"))
        staged=L5Offline.verify_sources(repo)
        occursin(r"^[0-9a-f]{40}$",staged.source_commit) || throw(ArgumentError("invalid staged source commit"))
        return staged.source_commit
    end
    if isfile(gitdir)
        pointer=match(r"^gitdir:\s*(.+)$",strip(read(gitdir,String)))
        pointer===nothing && throw(ArgumentError("invalid .git pointer"))
        gitdir=abspath(repo,only(pointer.captures))
    end
    commonfile=joinpath(gitdir,"commondir")
    common=isfile(commonfile) ? abspath(gitdir,strip(read(commonfile,String))) : gitdir
    value=strip(read(joinpath(gitdir,"HEAD"),String))
    seen=Set{String}()
    while startswith(value,"ref:")
        ref=strip(chopprefix(value,"ref:"))
        startswith(ref,"refs/") && all(k->k ∉ (".","..",""),split(ref,'/')) && ref ∉ seen ||
            throw(ArgumentError("invalid Git reference $ref"))
        push!(seen,ref)
        paths=(joinpath(gitdir,ref),joinpath(common,ref))
        loose=findfirst(isfile,paths)
        if loose!==nothing
            value=strip(read(paths[loose],String))
            continue
        end
        packed=joinpath(common,"packed-refs")
        value=""
        if isfile(packed)
            value=open(packed) do io
                for line in eachline(io)
                    (startswith(line,"#") || startswith(line,"^")) && continue
                    fields=split(line)
                    length(fields)==2 && fields[2]==ref && return fields[1]
                end
                ""
            end
        end
    end
    occursin(r"^[0-9a-fA-F]{40}$",value) || throw(ArgumentError("unresolved Git HEAD in $gitdir"))
    lowercase(value)
end

function stage105_release_source_identity()
    source_commit=stage105_git_head(STAGE105_REPO)
    paths=String["Project.toml"]
    isfile(joinpath(STAGE105_REPO,"Manifest.toml")) && push!(paths,"Manifest.toml")
    for tree in ("src","scripts")
        append!(paths,[relpath(joinpath(dir,file),STAGE105_REPO)
            for (dir,_,files) in walkdir(joinpath(STAGE105_REPO,tree))
            for file in files if endswith(file,".jl") || endswith(file,".py")])
    end
    contents=Dict(replace(path,'\\'=>'/')=>stage7_digest(joinpath(STAGE105_REPO,path)) for path in paths)
    Dict("source_commit"=>source_commit,"source_code_sha256"=>FC.discovery_contract_digest(contents))
end

function stage105_stage5_ready(stage5)
    defect=get(stage5,"max_relative_conservation_defect",Inf)
    get(stage5,"status","")=="passed" && get(stage5,"trajectory_count",0)==15 &&
        get(stage5,"framework_stage6_readiness",false)===true && defect isa Real && 0<=defect<1e-6
end

function stage105_write_prepare_receipt(output,row)
    tmp,io=mktemp(output)
    try
        TOML.print(io,row;sorted=true)
        close(io)
        Base.Filesystem.rename(tmp,joinpath(output,"prepare_receipt.toml"))
    finally
        isopen(io) && close(io)
        isfile(tmp) && rm(tmp)
    end
end

function stage105_verify_release_cache(output,expected;require_stage5=false)
    FC.library_index(output)==expected || throw(ArgumentError("existing directory is not the Stage 10.5 release"))
    FC.library_bytes(output,expected)
    path=joinpath(output,"prepare_receipt.toml")
    if !isfile(path)
        require_stage5 && throw(ArgumentError("library has no Stage 5.5 receipt"))
        return nothing
    end
    row=TOML.parsefile(path)
    index_hash=stage7_digest(joinpath(output,"library.toml"))
    row["library_toml_sha256"]==index_hash &&
        row["model_library_fingerprint"]==model_library_fingerprint(expected) &&
        get(row,"cards",nothing)==expected && get(row,"card_count",0)==length(expected) ||
        throw(ArgumentError("prepared library digest differs from its receipt"))
    source=stage105_release_source_identity()
    for (key,value) in source
        get(row,key,nothing)==value || return nothing
    end
    staged=setdiff(Set(keys(expected)),keys(FC.library_index(STAGE105_FORMAL)))
    verdicts=get(row,"validated_staged_cards",Dict())
    valid=Set(keys(verdicts))==staged && all(id->get(verdicts[id],"status","")=="validated" &&
        get(verdicts[id],"sha256","")==expected[id],staged)
    valid || throw(ArgumentError("prepared card validation differs from the library index"))
    require_stage5 && !stage105_stage5_ready(get(row,"stage5",Dict())) && return nothing
    row
end

function prepare_stage10_library(output;verify_stage5=false)
    started=time_ns()
    output=abspath(output)
    release=stage105_release_sources()
    cached=ispath(output) ? stage105_verify_release_cache(output,release.index) : nothing
    if cached!==nothing && (!verify_stage5 || stage105_stage5_ready(cached["stage5"]))
        return merge(cached,Dict("cached"=>true,"invocation_seconds"=>(time_ns()-started)/1e9))
    end
    source=stage105_release_source_identity()
    report=if cached!==nothing
        all(get(cached,key,nothing)==value for (key,value) in source) ||
            throw(ArgumentError("source changed while reusing the prepared library"))
        copy(cached)
    else
        verdicts=Dict{String,Any}()
        with_registry_context(RegistryContext()) do
            load_model_library!(STAGE105_FORMAL)
            for file in [release.oracles;release.modules]
                verdict=validate_model_card(file)
                verdict["status"]=="validated" || throw(ArgumentError(verdict["reason"]))
                id=verdict["id"]
                verdicts[id]=Dict{String,Any}(k=>verdict[k] for k in ("status","sha256","target","verification_tier"))
                if haskey(verdict,"isolated_host")
                    verdicts[id]["isolated_host"]=verdict["isolated_host"]
                end
            end
        end
        if !ispath(output)
            mkpath(dirname(output))
            mktempdir(dirname(output);prefix=".stage105-library-") do scratch
                library=joinpath(scratch,"library")
                cp(STAGE105_FORMAL,library)
                for file in [release.oracles;release.modules]
                    cp(file,joinpath(library,basename(file)))
                end
                oracle_write(joinpath(library,"library.toml"),Dict("schema"=>1,"cards"=>release.index))
                load_model_library!(RegistryContext(),library)
                mv(library,output)
            end
        end
        merge(source,Dict("card_count"=>length(release.index),"cards"=>release.index,
            "validated_staged_cards"=>verdicts,"model_library_fingerprint"=>model_library_fingerprint(release.index),
            "library_toml_sha256"=>stage7_digest(joinpath(output,"library.toml")),
            "assembly_seconds"=>(time_ns()-started)/1e9,"stage5"=>Dict("status"=>"not_requested"),
            "status"=>"passed"))
    end
    source==stage105_release_source_identity() || throw(ArgumentError("source changed while preparing the release"))
    report["assembly_reused"]=cached!==nothing
    if verify_stage5
        # Smoke lanes can use the already validated bytes while the independent
        # Stage 5.5 run continues. Only the final receipt is release-ready.
        report["stage5"]=Dict("status"=>"pending")
        report["status"]="passed"
        stage105_write_prepare_receipt(output,report)
        report["stage5"]=mktempdir() do scratch
            julia_threads=clamp(Threads.nthreads(),2,Sys.CPU_THREADS)
            t=time_ns()
            run5=oracle_run_stage5(output,joinpath(scratch,"validation");threads=julia_threads)
            merge(oracle_stage5_receipt(success(run5),joinpath(scratch,"validation","summary.toml")),
                Dict("seconds"=>(time_ns()-t)/1e9,"threads"=>julia_threads))
        end
    end
    source==stage105_release_source_identity() || throw(ArgumentError("source changed while signing the release"))
    FC.library_bytes(output,release.index)
    report["total_seconds"]=(time_ns()-started)/1e9
    report["status"]=verify_stage5 && !stage105_stage5_ready(report["stage5"]) ? "rejected" : "passed"
    stage105_write_prepare_receipt(output,report)
    merge(report,Dict("cached"=>false))
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS) in (1,2) && (length(ARGS)==1 || ARGS[2]=="--verify-stage5") ||
        error("usage: prepare_stage10_library.jl OUTPUT_LIB [--verify-stage5]")
    report=prepare_stage10_library(ARGS[1];verify_stage5=length(ARGS)==2)
    TOML.print(stdout,filter(p->first(p) ∉ ("cards","validated_staged_cards"),report);sorted=true)
    exit(report["status"]=="passed" ? 0 : 1)
end
