include("run_stage7_model_library.jl")

function validate_stage7(base,output)
    mkdir(output)
    staged=mkdir(joinpath(output,"staged"))
    library=joinpath(STAGE6_ROOT,"models","library")
    rows=filter(r->r["id"] in ("toroidal_ring_wall_load","closed_surface_gyro_bohm"),model_library_delta(library,Dict()))
    physical=only(r for r in rows if r["kind"]=="physical_constraint")
    process=only(r for r in rows if r["kind"]=="process_closure")
    controls=[
        ("01_limit",physical,r->r["threshold"]=3e6,"changed_physical_limit"),
        ("02_source",physical,r->delete!(r,"source"),"missing_source"),
        ("03_uncertainty",process,r->delete!(r,"uncertainty"),"invalid_uncertainty"),
        ("04_self_holdout",physical,r->r["holdout"][1]["source"]=r["source"],"self_validation"),
        ("05_isolated_source",process,r->r["reservoir_power"]=1e8,"unphysical_open_reservoir"),
        ("06_dimension",process,r->r["outputs"]["value"]["unit"]="W","output_type_mismatch"),
        ("07_zero_drive_offset",process,r->begin
            expression=r["expression"]
            expression["nodes"]["baseline"]=pop!(expression["nodes"],"root")
            expression["nodes"]["root"]=Dict("op"=>"add","unit"=>"m^2/s","shape"=>"cells","args"=>["baseline","\$scale"])
            for row in r["holdout"]
                row["expected"]=row["expected"].+row["inputs"]["scale"]
            end
        end,"zero_drive")]
    for (name,source,mutate,_) in controls
        raw=deepcopy(source)
        mutate(raw)
        write_stage6_toml(joinpath(staged,name*".toml"),raw)
    end
    for row in rows
        file=row["id"]*".toml"
        cp(joinpath(library,file),joinpath(staged,file))
    end
    loop=joinpath(output,"loop")
    run=run_stage7_model_library(base,staged,loop;attempt_budget=length(controls)+length(rows))
    all(zip(run.round["attempts"],controls)) do (receipt,case)
        receipt["status"]=="rejected" && occursin(last(case),get(receipt,"reason",""))
    end || error("one or more negative controls breached the gate")
    run.round["accepted_count"]==2 || error("both card kinds must be accepted")
    result=run.result
    used=Set(id for row in result["candidates"] for id in row["active_cards"])
    used==Set(r["id"] for r in rows) || error("both cards must reach production evaluation")
    result["reevaluated_count"]>0 && result["reused_count"]>0 || error("expected an affected subset of the baseline")
    result["source_receipts_unchanged"] || error("a source receipt changed")
    if result["source_summary_lines"]>=100_000
        10*result["compact_baseline_summary_lines"]<=result["source_summary_lines"] &&
            result["compact_baseline_summary_lines"]<15_000 || error("summary compaction target missed")
    end
    checkpoint=joinpath(loop,"reevaluated")
    prior=stage7_checkpoint(checkpoint)
    summary=joinpath(checkpoint,"summary.toml")
    outputs=[summary;[discovery_checkpoint_file(checkpoint,id,name) for id in prior.ids
        for name in ("proposal.toml","assessment.toml")]]
    hashes=stage7_digest.(outputs)
    run_stage6_discovery(checkpoint;resume=true,model_library=joinpath(loop,"library"),stop_after=length(prior.ids))
    resumed=hashes==stage7_digest.(outputs)
    resumed || error("resume changed evidence or the compact summary")
    write_stage6_toml(joinpath(output,"acceptance.toml"),Dict(
        "accepted_cards"=>sort!(collect(used)),"negative_controls_rejected"=>length(controls),
        "reevaluated_count"=>result["reevaluated_count"],"reused_count"=>result["reused_count"],
        "resume_hashes_match"=>resumed,"resume_file_count"=>length(outputs),
        "model_library_fingerprint"=>run.round["model_library_fingerprint"]))
    println("Stage 7 acceptance PASS · ",joinpath(loop,"report.md"))
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==2 || error("usage: validate_stage7.jl STAGE6_CHECKPOINT NEW_OUTPUT_DIRECTORY")
    validate_stage7(ARGS...)
end
