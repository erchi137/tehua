include(joinpath(@__DIR__,"..","src","l5_full","offline_bundle.jl"))
root=dirname(@__DIR__)
if length(ARGS)==2 && ARGS[1]=="stage"
    result=L5Offline.stage_sources(root,ARGS[2])
    println("source_files=",result.source_files," processed_payloads=",result.processed_payloads,
        " source_commit=",result.source_commit,
        " archive_sha256=",result.sha256)
    println(result.archive)
elseif ARGS==["verify"]
    result=L5Offline.verify_sources(root)
    println("Verified ",result.source_files," offline hashes, including ",result.processed_payloads,
        " processed data payloads; source commit ",result.source_commit)
else
    error("usage: stage_l5_full_hpc.jl stage CONSOLIDATION_COMMIT | verify")
end
