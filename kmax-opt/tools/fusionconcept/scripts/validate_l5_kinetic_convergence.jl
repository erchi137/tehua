using LinearAlgebra, FusionConceptStage01, L5Full

function kinetic_convergence_options(args)
    !isempty(args) && first(args) in ("gk","edge") ||
        error("usage: validate_l5_kinetic_convergence.jl gk|edge [--workers=N] [--output=DIR] [--case=N] [--level=N] [--l0-l1|--l2=CASE|--collect]")
    root=dirname(@__DIR__)
    kind=Symbol(first(args))
    input=joinpath(root,"src","l5_full","data","kinetic_convergence_inputs.toml")
    output=joinpath(root,"runs","l5-full-validation","kinetic-convergence")
    workers=min(12,Threads.nthreads())
    selection=nothing
    case_index=level=nothing
    collect_only=false
    for option in args[2:end]
        if startswith(option,"--workers=")
            workers=parse(Int,last(split(option,'=';limit=2)))
        elseif startswith(option,"--output=")
            output=last(split(option,'=';limit=2))
        elseif kind==:gk && startswith(option,"--case=") && case_index===nothing
            case_index=parse(Int,last(split(option,'=';limit=2)))
        elseif kind==:gk && startswith(option,"--level=") && level===nothing
            level=parse(Int,last(split(option,'=';limit=2)))
        elseif option=="--collect" && selection===nothing && !collect_only
            collect_only=true
        elseif kind==:gk && selection===nothing && !collect_only
            if option=="--l0-l1"
                rows=L5Full.read_convergence_inputs(input)["gk"]["rows"]
                selection=[(c,l) for c in 0:length(rows) for l in 0:1]
            elseif startswith(option,"--l2=")
                selection=[(parse(Int,last(split(option,'=';limit=2))),2)]
            else
                error("unknown kinetic convergence option $option")
            end
        else
            error("unknown or conflicting kinetic convergence option $option")
        end
    end
    if case_index!==nothing || level!==nothing
        selection===nothing && !collect_only || error("cannot combine a GK case or level filter with a shard alias or --collect")
        last_case=length(L5Full.read_convergence_inputs(input)["gk"]["rows"])
        cases=case_index===nothing ? (0:last_case) : (case_index:case_index)
        levels=level===nothing ? (0:2) : (level:level)
        selection=[(c,l) for c in cases for l in levels]
    end
    (;kind,input,output,workers,selection,collect_only)
end

function validate_kinetic_convergence(args)
    (;kind,input,output,workers,selection,collect_only)=kinetic_convergence_options(args)
    BLAS.set_num_threads(1)
    result=L5Full.run_kinetic_convergence(kind,input,output;workers,selection,collect_only,require_lsf=haskey(ENV,"LSB_JOBID"))
    if selection===nothing
        println("all_measurements_completed=",result["all_measurements_completed"],
            " all_grids_qualified=",result["all_grids_qualified"])
        result["all_measurements_completed"] && result["all_grids_qualified"] ||
            error("kinetic convergence did not qualify; see the saved grid comparisons")
        kind==:gk && !L5Full.gk_refinement_evidence(result) &&
            error("GK flux refinement is unresolved; see the four heat and particle flux comparisons per case")
    else
        println("selected_measurement_count=",result["selected_measurement_count"],
            " selected_measurements_completed=",result["selected_measurements_completed"])
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    validate_kinetic_convergence(ARGS)
end
