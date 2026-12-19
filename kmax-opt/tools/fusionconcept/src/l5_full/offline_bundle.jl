module L5Offline

using SHA
using TOML

include(joinpath(@__DIR__,"..","l5_neutronics","metadata_digest.jl"))

const HISTORIC_MAINLINE_EXCEPTIONS = ["src/law_shell_neutronics.jl","src/law_plasma_shell_dt.jl",
    "src/law_plasma_shell_plant_input.jl"]
const AUTHORIZED_MAINLINE = ["Project.toml","Manifest.toml","src/FusionConceptStage01.jl","src/law_*.jl"]
const PRESERVED_L5 = ["l5","l5_mhd","l5_3d","l5_gpu","l5_hybrid","l5_gyrokinetic","l5_edge_burn"]
const NEW_L5 = ["l5_neutronics","l5_plant_3d","l5_full"]
const PROCESSED_DATA = "src/l5_neutronics/data/processed"

portable(path)=!isempty(path) && !isabspath(path) && !occursin('\\',path) &&
    !occursin(':',path) && all(s->!(s in ("",".","..")),split(path,'/'))
file_hash(path)=bytes2hex(open(sha256,path))

function processed_payloads(root)
    directory=joinpath(root,PROCESSED_DATA)
    library=TOML.parsefile(joinpath(directory,"library.toml"))
    library["schema"]=="l5_processed_library_v1" || error("unsupported processed library")
    payloads=Dict{String,String}()
    for entry in library["files"]
        particle=entry["particle"]
        name=entry["name"]
        particle in ("neutron","photon") && occursin(r"^[A-Z][a-z]?[0-9]*$",name) ||
            error("invalid processed library key")
        stem=particle*"/"*name
        entry["metadata_file"]==stem*".toml" || error("invalid processed metadata path")
        path=joinpath(directory,entry["metadata_file"])
        _lf_normalized_sha256(path)==entry["metadata_sha256"] || error("processed metadata hash mismatch: "*stem)
        metadata=TOML.parsefile(path)
        metadata["name"]==name && metadata["particle"]==particle && metadata["payload_file"]==name*".f64" ||
            error("processed metadata identity mismatch: "*stem)
        digest=metadata["payload_sha256"]
        relative=stem*".f64"
        occursin(r"^[0-9a-f]{64}$",digest) && !haskey(payloads,relative) ||
            error("invalid or duplicate processed payload: "*relative)
        payloads[relative]=digest
    end
    isempty(payloads) && error("empty processed library")
    payloads
end

function git_paths(root,args...)
    filter(!isempty,split(read(Cmd(String["git","-C",root,args...,"-z"]),String),'\0'))
end

"""Record Git provenance and enforce the portable bundle's file boundary."""
function verify_provenance_integrity(root,baseline="HEAD";strict_freeze::Bool=false)
    haskey(ENV,"LSB_JOBID") && error("Git hygiene belongs on the submission host")
    baseline=="HEAD" || occursin(r"^[0-9a-f]{7,40}$",baseline) ||
        throw(ArgumentError("baseline must be a commit hash or HEAD"))
    base=strip(read(Cmd(["git","-C",root,"rev-parse",baseline*"^{commit}"]),String))
    head=strip(read(Cmd(["git","-C",root,"rev-parse","HEAD"]),String))
    branch=strip(read(Cmd(["git","-C",root,"branch","--show-current"]),String))
    changed=git_paths(root,"diff","--name-only",base)
    all(d->!isdir(joinpath(root,d)),PRESERVED_L5) || error("unmigrated top-level L5 source directory")
    untracked=git_paths(root,"ls-files","--others","--exclude-standard")
    allowed_new(path)=any(d->startswith(path,"src/"*d*"/"),NEW_L5) ||
        occursin(r"^test/l5_[^/]+[.]jl$",path) ||
        occursin(r"^scripts/[^/]*l5_[^/]+[.](jl|sh)$",path)
    if strict_freeze
        branch=="l5-full" || error("strict freeze requires the l5-full branch")
        protected(path)=path in ("Project.toml","Manifest.toml") || startswith(path,"docs/") ||
            any(d->startswith(path,"src/"*d*"/"),PRESERVED_L5) ||
            occursin(r"^src/[^/]+[.]jl$",path) && !(path in HISTORIC_MAINLINE_EXCEPTIONS)
        denied=filter(protected,changed)
        isempty(denied) || error("protected files changed: "*join(denied,", "))
        all(allowed_new,untracked) || error("untracked source outside the authorized L5 additions")
    end
    files=sort!(unique(vcat(git_paths(root,"ls-files","--cached"),untracked)))
    payloads=Dict(PROCESSED_DATA*"/"*path=>digest for (path,digest) in processed_payloads(root))
    for path in files
        portable(path) && !(first(split(path,'/')) in (".git","runs")) && !endswith(path,".jls") ||
            error("non-source path in bundle: "*path)
        file=joinpath(root,path)
        isfile(file) && !islink(file) && portable(replace(relpath(realpath(file),root),'\\'=>'/')) ||
            error("source must be a regular file inside the repository: "*path)
        if endswith(path,".f64")
            digest=get(payloads,path,nothing)
            digest!==nothing && file_hash(file)==digest || error("unregistered or mismatched nuclear payload: "*path)
        end
        if strict_freeze && endswith(path,".jl") && (path in HISTORIC_MAINLINE_EXCEPTIONS || allowed_new(path))
            source=read(file,String)
            occursin(r"(?m)\bcatch\s*(?:#.*)?$|Meta[.]parse|@[e]val\b|\b[e]val\s*\(",source) &&
                error("unsupported dynamic source or bare catch: "*path)
            startswith(path,"scripts/") && occursin(r"\bF[.]_",source) && error("private mainline call in script: "*path)
        end
    end
    (;baseline=base,head,branch,changed,untracked,files)
end

check_source_scope(root,baseline;kwargs...)=verify_provenance_integrity(root,baseline;kwargs...)

function stage_index(root,directory)
    tree=strip(read(`git -C $root write-tree`,String))
    mktemp() do path,io
        close(io)
        run(`git -C $root -c core.autocrlf=false -c core.eol=lf archive --format=tar --output=$path $tree`)
        run(`tar -xf $path -C $directory`)
    end
    tree
end

"""Build a local, hash-bound source package without Git metadata or old runs."""
function stage_sources(root,baseline;archive_name="source_bundle.tar.gz",strict_freeze::Bool=false)
    basename(archive_name)==archive_name && endswith(archive_name,".tar.gz") ||
        throw(ArgumentError("archive must be a tar.gz basename"))
    root=realpath(root);tree=verify_provenance_integrity(root,baseline;strict_freeze)
    output=joinpath(root,"runs","l5-full-validation");mkpath(output)
    output=realpath(output)
    islink(joinpath(root,"runs")) && error("runs must not redirect staging outside the repository")
    startswith(output,root*string(Base.Filesystem.path_separator)) || error("staging output is outside the repository")
    directory=mktempdir(output;prefix=".bundle-")
    archive=joinpath(output,archive_name)
    try
        staged=isempty(git_paths(root,"diff","--name-only")) &&
            isempty(git_paths(root,"ls-files","--others","--exclude-standard"))
        source_tree=staged ? stage_index(root,directory) : ""
        hashes=Dict{String,String}()
        for path in tree.files
            source=joinpath(root,path);destination=joinpath(directory,path)
            if !staged
                mkpath(dirname(destination));cp(source,destination)
            end
            hashes[path]=file_hash(destination)
        end
        payloads=processed_payloads(directory)
        data_directory=get(ENV,"L5_NEUTRONICS_DATA_DIR",joinpath(root,PROCESSED_DATA))
        for (relative,digest) in payloads
            path=PROCESSED_DATA*"/"*relative
            if haskey(hashes,path)
                hashes[path]==digest || error("staged nuclear payload hash mismatch: "*relative)
                continue
            end
            source=joinpath(data_directory,relative)
            isfile(source) && !islink(source) || error("missing or non-regular processed payload: "*relative)
            destination=joinpath(directory,path)
            cp(source,destination)
            hashes[path]=digest
        end
        manifest=Dict("schema"=>"l5_full_source_bundle_v1","julia_version"=>string(VERSION),
            "consolidation_commit"=>tree.baseline,"source_commit"=>tree.head,"source_tree"=>source_tree,"branch"=>tree.branch,
            "authorized_mainline_exceptions"=>AUTHORIZED_MAINLINE,"working_changes"=>tree.changed,
            "source_sha256"=>hashes,"includes_old_runs"=>false,"includes_git_metadata"=>false)
        open(joinpath(directory,"stage_manifest.toml"),"w") do io
            TOML.print(io,manifest;sorted=true)
        end
        verify_sources(directory)
        run(Cmd(["tar","-czf",archive,"-C",directory,"."]))
        digest=file_hash(archive)
        write(archive*".sha256",digest*"  "*basename(archive)*"\n")
        (;archive,sha256=digest,source_files=length(hashes),processed_payloads=length(payloads),
            baseline=tree.baseline,source_commit=tree.head,source_tree)
    finally
        # Only remove the exact temporary directory created above, after
        # resolving it and checking its parent within the intended output.
        if isdir(directory)
            target=realpath(directory)
            dirname(target)==output && startswith(basename(target),".bundle-") ||
                error("unexpected temporary staging path")
            rm(target;recursive=true)
        end
    end
end

"""Offline source hash verification; this path executes no Git or network calls."""
function verify_sources(root)
    root=realpath(root)
    manifest=TOML.parsefile(joinpath(root,"stage_manifest.toml"))
    manifest["schema"]=="l5_full_source_bundle_v1" && manifest["julia_version"]==string(VERSION) ||
        error("unsupported source package or Julia version")
    manifest["includes_old_runs"]==manifest["includes_git_metadata"]==false || error("unclean source package")
    manifest["authorized_mainline_exceptions"] in (AUTHORIZED_MAINLINE,HISTORIC_MAINLINE_EXCEPTIONS) ||
        error("unrecognized mainline provenance policy")
    ispath(joinpath(root,".git")) && error("Git metadata in execution package")
    sources=manifest["source_sha256"]
    for (path,digest) in sources
        portable(path) && !(first(split(path,'/')) in (".git","runs")) || error("unsafe source manifest path")
        occursin(r"^[0-9a-f]{64}$",digest) || error("invalid SHA-256 digest")
        file=joinpath(root,path)
        isfile(file) && !islink(file) && portable(replace(relpath(realpath(file),root),'\\'=>'/')) &&
            file_hash(file)==digest || error("source hash mismatch: "*path)
    end
    payloads=processed_payloads(root)
    for (relative,digest) in payloads
        get(sources,PROCESSED_DATA*"/"*relative,nothing)==digest ||
            error("missing or mismatched nuclear payload in source manifest: "*relative)
    end
    actual=String[]
    for (directory,dirs,files) in walkdir(root)
        directory==root && filter!(d->d!="runs",dirs)
        for name in files
            path=replace(relpath(joinpath(directory,name),root),'\\'=>'/')
            path=="stage_manifest.toml" || push!(actual,path)
        end
    end
    Set(actual)==Set(keys(sources)) || error("unmanifested or missing files in execution package")
    (;source_files=length(sources),processed_payloads=length(payloads),
        source_commit=manifest["source_commit"],baseline=manifest["consolidation_commit"])
end

end
