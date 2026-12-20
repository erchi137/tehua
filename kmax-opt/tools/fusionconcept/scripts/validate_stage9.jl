using TOML

const STAGE9_VALIDATION_ROOT=dirname(@__DIR__)

function stage9_complete_pulse(support)
    transport=support["transport"]
    cycle=transport["cycle"]
    support["operating_regime"]=="closed_cycle" && cycle["status"]=="computed" &&
        cycle["cycles"]==2 && isapprox(cycle["period_s"],0.02;rtol=1e-12,atol=0.0) &&
        cycle["maximum_scaled_reset_defect"]<=1e-3 && cycle["maximum_scaled_inventory_reset_defect"]<=1e-3 &&
        length(cycle["phases"])==8 && length(cycle["inventory_by_cycle"])==2 &&
        length(transport["radius_m"])==support["step_count"]+1 &&
        maximum(transport["radius_m"])>minimum(transport["radius_m"]) &&
        all(("cycle_Q_sci","cycle_Q_eng")) do key
            q=transport[key]
            q["status"]=="computed" && finite_concept_value(q["value"])
        end
end

function stage91_strong_pulse(support,spec)
    transport=support["transport"]
    varying(key)=haskey(transport,key) && length(transport[key])==2 &&
        all(finite_concept_value,transport[key]) && transport[key][2]>transport[key][1]
    radius=transport["radius_m"]
    span=maximum(radius)-minimum(radius)
    reference=get(transport,"radius_reference_m",0.0)
    get(transport,"step_method","")=="implicit_trapezoid" && reference>0 && span/reference>=0.05 &&
        isapprox(transport["radius_span_m"],span;rtol=1e-12) &&
        transport["cycle"]["maximum_scaled_reset_defect"]<1e-3 &&
        transport["cycle"]["maximum_scaled_inventory_reset_defect"]<1e-3 &&
        varying("plasma_volume_range_m3") && varying("electron_density_range_m3") &&
        (varying("electron_temperature_range_keV") || varying("ion_temperature_range_keV")) &&
        varying("radial_pressure_work_range_W") &&
        transport["radial_pressure_work_range_W"][1]<0<transport["radial_pressure_work_range_W"][2] &&
        (!get(spec,"frozen_axial_flux",false) || varying("axial_magnetic_field_range_T")) &&
        (!haskey(spec,"coaxial_circuit") || (varying("coaxial_current_range_A") &&
            varying("coaxial_voltage_range_V") && transport["coaxial_voltage_range_V"][2]-transport["coaxial_voltage_range_V"][1]>0.125))
end

function validate_stage9_preflight(directory,output;strong_pulses=false)
    ispath(output) && throw(ArgumentError("choose a new Stage 9 preflight audit output"))
    checkpoint=joinpath(directory,"reevaluated")
    read_report(path...)=TOML.parsefile(joinpath(directory,path...))
    original=stage7_checkpoint(joinpath(directory,"initial"))
    final=stage7_checkpoint(checkpoint)
    timing=read_report("termination.toml")
    admission=read_report("admission","admission.toml")
    reevaluation=read_report("reevaluated","reevaluation.toml")
    exports=read_report("export_audit.toml")
    designs=Dict(id=>TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))["concept"] for id in final.ids)
    fingerprints=Set{String}()
    topology=Dict("frozen_flux"=>String[],"coaxial_circuit"=>String[],"current_free_3d"=>String[],"advanced_fuel"=>String[])
    hybrids=Dict{String,Any}[]
    bypasses=String[]
    conservation=Float64[]
    for row in final.records
        id=row["id"]
        design=designs[id]
        normalized=merge(design,Dict("case"=>filter(p->first(p)!="id",design["case"])))
        push!(fingerprints,discovery_contract_digest(normalized))
        supports=get(row,"support",[])
        computed=filter(s->s["status"]=="computed",supports)
        complete=!isempty(computed) && length(computed)==length(get(row,"support_plan",[]))
        for support in computed
            append!(conservation,values(support["conservation"]))
        end
        g=design["geometry"]
        if row["bucket"]!="hard_reject"
            complete || push!(bypasses,"$id/incomplete_supports")
            for screen in concept_candidate_engineering_screens(design)
                constraints=row["support_constraints"]
                !isempty(constraints) && all(c->finite_concept_value(get(get(c,screen,Dict()),"worst_value",nothing)),constraints) ||
                    push!(bypasses,"$id/$screen")
            end
        end
        if haskey(design,"radial_dynamics") && complete && all(stage9_complete_pulse,computed)
            spec=design["radial_dynamics"]
            if !strong_pulses || all(s->stage91_strong_pulse(s,spec),computed)
                get(spec,"frozen_axial_flux",false) && push!(topology["frozen_flux"],id)
                haskey(spec,"coaxial_circuit") && push!(topology["coaxial_circuit"],id)
            end
        end
        complete && haskey(design,"fuel_mixture") && push!(topology["advanced_fuel"],id)
        complete && g["metric"]=="toroidal" && iszero(get(g,"plasma_current_A",0)) && haskey(design,"current_free_transport") &&
            push!(topology["current_free_3d"],id)
        if row["operation"]=="compose_core_and_open_region"
            parents=row["parents"]
            compatible=length(parents)==2 && concept_open_end_parents(designs[parents[1]],designs[parents[2]])!==nothing
            legal=compatible && g["metric"]=="cylindrical" && get(g,"reversed_topology",false)===true
            push!(hybrids,Dict("id"=>id,"legal"=>legal,"computed"=>complete,"burning"=>complete && stage65_burning(row),
                "bucket"=>row["bucket"],"Q_sci_lower"=>get(get(row,"gains",Dict()),"Q_sci_lower","unknown")))
        end
    end
    frontiers=Set([final.summary["frontier_A"];final.summary["frontier_B"]])
    exports_by_id=exports["frontier_exports"]
    complete_exports=!isempty(frontiers) && Set(r["id"] for r in exports_by_id)==frontiers && all(exports_by_id) do row
        file=read_report("hifi",row["file"])
        row["complete_inputs"]===true && file["candidate_id"]==row["id"] && file["complete_inputs"]===true
    end
    maximum_balance=isempty(conservation) ? Inf : maximum(conservation)
    checks=Dict("strict_task"=>final.mission["require_engineering_bounds"],
        "completed_candidates"=>60<=length(final.ids)<=80 && length(final.ids)==length(fingerprints)==final.mission["budget"],
        "wall_clock_and_no_crashes"=>0<timing["wall_s"]<=1800 && timing["initial_exit"]==timing["resume_exit"]==0 && !timing["timed_out"],
        "cross_principle_support"=>all(!isempty,values(topology)),
        "legal_hybrid_evaluated"=>!isempty(hybrids) && all(h->h["legal"],hybrids) && any(h->h["computed"],hybrids),
        "admission_and_targeted_reevaluation"=>admission["accepted_count"]>0 && reevaluation["reevaluated_count"]>0 &&
            reevaluation["status"]=="complete" && reevaluation["source_receipts_unchanged"],
        "cross_process_resume_and_tamper_rejection"=>exports["resumed_receipts"]==length(original.ids)>0 && exports["tamper_rejected"],
        "conservation"=>maximum_balance<1e-6,"no_engineering_bypass"=>isempty(bypasses),"complete_exports"=>complete_exports,
        "full_physics_verified_net_gain_false"=>all(r->get(r,"full_physics_verified_net_gain",nothing)===false,final.records))
    passed=all(values(checks))
    write_stage6_toml(output,Dict("architecture_passed"=>passed,"strong_pulses_required"=>strong_pulses,
        "architecture_checks"=>checks,"computed_topologies"=>topology,
        "exploration"=>Dict("hybrids"=>hybrids,"archived_burning_hybrids"=>final.summary["explicit_hybrids"]["burning_archived"]),
        "candidate_count"=>length(final.ids),"distinct_candidate_count"=>length(fingerprints),
        "wall_s"=>timing["wall_s"],"maximum_relative_conservation_residual"=>maximum_balance,"engineering_bypasses"=>bypasses))
    println("Stage 9 architecture ",passed ? "PASS" : "INCOMPLETE"," · ",output)
    passed ? 0 : 1
end

function validate_stage9(output;checkpoint=nothing,campaign=nothing,proposal=nothing,library=nothing)
    root=STAGE9_VALIDATION_ROOT
    output=abspath(output)
    mkpath(dirname(output))
    mkdir(output)
    julia=`$(Base.julia_cmd()) --project=$root --startup-file=no`
    python=get(ENV,"FUSIONCONCEPT_PYTHON","python")
    python_path=join((Sys.BINDIR,get(ENV,"PATH","")),Sys.iswindows() ? ';' : ':')
    steps=Pair{String,Cmd}[
        "julia_tests"=>`$julia -e 'using Pkg; Pkg.test()'`,
        "python_seed"=>addenv(`$python -m pytest test/test_stage1.py`,"PATH"=>python_path),
        "fusion_q"=>addenv(`$python scripts/validate_fusion_q.py --run-dir $(joinpath(output,"fusion_q")) --regression --workers 1`,
            "PATH"=>python_path),
        "stage55"=>`$julia -O1 scripts/validate_stage5.jl $(joinpath(output,"stage55")) --model-library models/library`,
    ]
    if checkpoint!==nothing
        push!(steps,"stage7"=>`$julia -O1 scripts/validate_stage7.jl $(abspath(checkpoint)) $(joinpath(output,"stage7"))`)
    end
    if campaign!==nothing
        push!(steps,"stage75"=>`$julia -O1 scripts/validate_stage75.jl $(abspath(campaign)) $(abspath(proposal))
            $(abspath(library)) $(joinpath(output,"stage75"))`)
    end
    reports=Dict{String,Any}()
    for (id,command) in steps
        started=time_ns()
        log=id*".log"
        job=open(joinpath(output,log),"w") do file
            run(pipeline(ignorestatus(Cmd(command;dir=root));stdout=file,stderr=file))
        end
        reports[id]=Dict("exit"=>job.exitcode,"seconds"=>(time_ns()-started)/1e9,"log"=>log)
        println(id," ",success(job) ? "PASS" : "FAIL"," · ",log)
    end
    open(joinpath(output,"validation.toml"),"w") do io
        TOML.print(io,Dict("checks"=>reports);sorted=true)
    end
    all(row["exit"]==0 for row in values(reports)) ? 0 : 1
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    if length(ARGS) in (3,4) && first(ARGS)=="--preflight"
        length(ARGS)==3 || ARGS[4]=="--strong-pulses" || throw(ArgumentError("unknown preflight option $(ARGS[4])"))
        include("run_stage7_model_library.jl")
        using FusionConceptStage01: concept_candidate_engineering_screens, finite_concept_value
        exit(validate_stage9_preflight(ARGS[2],ARGS[3];strong_pulses=length(ARGS)==4))
    end
    length(ARGS) in (1,2,5) ||
        throw(ArgumentError("usage: validate_stage9.jl OUTPUT [STAGE7_CHECKPOINT [CAMPAIGN GRID_PROPOSAL LIBRARY]] or --preflight DIRECTORY OUTPUT [--strong-pulses]"))
    checkpoint=length(ARGS)>=2 ? ARGS[2] : nothing
    options=length(ARGS)==5 ? (campaign=ARGS[3],proposal=ARGS[4],library=ARGS[5]) : (;)
    exit(validate_stage9(ARGS[1];checkpoint,options...))
end
