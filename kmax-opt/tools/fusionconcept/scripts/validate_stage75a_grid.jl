isdefined(@__MODULE__,:stage6_summary) || include("run_stage6_discovery.jl")
using FusionConceptStage01: joint_concept_support_plan

function stage75_joint_corners_verified(row,radial_support)
    factors=Dict{String,Tuple{Float64,Float64}}()
    for error in values(row["process_card_uncertainty"])
        factor=error["factor"]
        bounds=(error["lower"],error["upper"])
        get(factors,factor,bounds)==bounds || return false
        factors[factor]=bounds
    end
    get(factors,"closed_surface_gyro_bohm",nothing)==(-0.35,0.35) || return false
    expected=joint_concept_support_plan(radial_support,factors)
    actual=row["support_plan"]
    length(actual)==length(expected) && all(record->record["status"]=="computed",actual) && all(expected) do wanted
        any(record->record["radial"]==wanted.radial && record["error_sample"]==wanted.error_sample,actual)
    end
end

function stage75_grid_run(config,task)
    cfg=deepcopy(config)
    run=cfg["run"]
    radius=cfg["geometry"]["radius_m"]
    if get(cfg["transport"],"radial_model","")=="critical_gradient" && run["shells"]==4
        refine_concept_shells!(cfg)
    end
    coarse=run["shells"]
    coarse in (4,8) || throw(ArgumentError("the reference input must define four or eight shells"))
    fine=2coarse
    rows=map((coarse,fine)) do n
        run["shells"]==n || refine_concept_shells!(cfg)
        concept=plasma_concept(cfg,task)
        row=assess_plasma_concept(concept,task)
        row["active_model_cards"]=plasma_model_card_usage(concept.compilation,row)
        row["shell_edges_m"]=concept.geometry.edges
        row
    end
    a,b=rows
    bound=[sort!([e["factor"] for e in values(row["process_card_uncertainty"])]) for row in rows]
    !isempty(bound[1]) && bound[1]==bound[2] || throw(ArgumentError("grid refinement lost or changed the active process model"))
    all(isempty(row["hard_reasons"]) for row in rows) ||
        throw(ArgumentError("both grids need computed supports and closed conservation"))
    metrics=Dict{String,Any}()
    function measure!(id,x,y)
        all(v->v isa Real && isfinite(v),(x,y)) || return
        metrics[id]=Dict("shells_$coarse"=>x,"shells_$fine"=>y,"delta"=>y-x,
            "relative_to_$fine"=>abs(y-x)/max(abs(y),eps()))
    end
    for key in ("Q_sci","Q_eng","Q_sci_lower","Q_eng_lower","E_net_adj")
        measure!(key,a["gains"][key],b["gains"][key])
    end
    for id in intersect(keys(a["constraints"]),keys(b["constraints"]))
        measure!(id*"_margin_lower",a["constraints"][id]["margin_lower"],b["constraints"][id]["margin_lower"])
    end
    Dict("status"=>"computed","active_process_cards"=>bound[1],"metrics"=>metrics,
        "shells_$coarse"=>a,"shells_$fine"=>b)
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==3 || throw(ArgumentError("usage: validate_stage75a_grid.jl PROPOSAL LIBRARY NEW_REPORT"))
    input,library,output=ARGS
    ispath(output) && throw(ArgumentError("use a new grid report path"))
    mission=TOML.parsefile(joinpath(dirname(dirname(input)),"mission.toml"))
    load_model_library!(library)
    result=stage75_grid_run(TOML.parsefile(input)["concept"],discovery_concept_task(mission))
    write_stage6_toml(output,result)
    println("Grid comparison · ",output)
end
