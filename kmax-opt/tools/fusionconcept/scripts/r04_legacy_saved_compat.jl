"""Rebuild a historical scalar trajectory through its original graph, then map
all actual state/rate blocks and verify residuals and process traces before
using the conserved evaluator. This does not call the old evaluator or advance.
"""
function re_evaluate_imported_legacy_saved(compilation::FusionConceptStage01.SemanticCompilation,
        config::AbstractString,saved_path::AbstractString,output_dir::AbstractString;
        tolerance::Real,reference_path=nothing,evaluation_source_config=nothing)
    _require_new_result_path(output_dir)
    source_config=evaluation_source_config===nothing ? config : String(evaluation_source_config)
    if evaluation_source_config!==nothing
        source_import=FusionConceptStage01.IR.import_legacy_thermal_input(TOML.parsefile(source_config))
        source_compilation=FusionConceptStage01.lower_semantic_model(source_import.model)
        native_evaluation_graph_equal(source_compilation.candidate,compilation.candidate) ||
            error("evaluation-only imported replay changes the physical candidate graph")
    end
    old=FusionConceptStage01.lower_semantic_model(TOML.parsefile(source_config))
    restored=load_saved_trajectory(old.candidate,source_config,saved_path;tolerance)
    oldindex=state_index(old.candidate);newindex=state_index(compilation.candidate)
    oldblocks=Dict(b.operator_id=>b for b in oldindex.blocks)
    newblocks=Dict(b.operator_id=>b for b in newindex.blocks)
    oldpower=get(old.report,"power_actuator",Dict{String,Any}())
    newpower=get(compilation.report,"legacy_power_translation",Dict{String,Any}())
    pairs=Dict{String,String}(); equations=Dict{String,String}()
    for (sid,entry) in compilation.source_map["stores"]
        newid=String(entry["state_operator"])
        oldid=if sid==get(newpower,"actuator_state",nothing)
            String(oldpower["state_operator"])
        elseif sid==get(newpower,"sensor_state",nothing)
            String(oldpower["sensor_state_operator"])
        else
            String(old.source_map["stores"][sid]["state_operator"])
        end
        haskey(oldblocks,oldid) && haskey(newblocks,newid) || error("legacy state mapping is incomplete for $sid")
        pairs[newid]=oldid
        oldeq=if haskey(old.source_map["stores"],sid)
            String(old.source_map["stores"][sid]["residual_equation"])
        else
            ids=[id for (id,op) in old.candidate.operators if op.kind==:equation && get(op.metadata,"state_equation_for","")==oldid]
            length(ids)==1 || error("legacy control state equation not unique for $sid")
            only(ids)
        end
        equations[String(entry["residual_equation"])]=oldeq
    end
    length(pairs)==length(oldblocks)==length(newblocks) || error("legacy state mapping does not cover both assembled states")
    function mapstate(y,yd)
        ny=zeros(newindex.unknown_count);nd=zeros(newindex.differential_count)
        for (newid,oldid) in pairs
            nb=newblocks[newid];ob=oldblocks[oldid]
            length(nb.value_range)==length(ob.value_range) || error("legacy state width differs")
            ny[nb.value_range].=y[ob.value_range]
            (nb.rate_range===nothing)==(ob.rate_range===nothing) || error("legacy differential roles differ")
            nb.rate_range===nothing || (nd[nb.rate_range].=yd[ob.rate_range])
        end
        ny,nd
    end
    maxeq=0.0;maxflow=0.0
    function compare(old_eval,new_eval)
        for (neweq,oldeq) in equations
            a=old_eval.residual_by_equation[oldeq];b=new_eval.residual_by_equation[neweq]
            d=maximum(abs.(a.-b);init=0.0)/max(maximum(abs,a;init=0.0),maximum(abs,b;init=0.0),1.0)
            d<=1e-8 || error("legacy/new residual differs at $neweq by $d")
            maxeq=max(maxeq,d)
        end
        for (id,entry) in old.source_map["processes"]
            op=String(entry["flow_operator"]);newop=String(compilation.source_map["processes"][id]["model_operator"])
            oldunit=old.candidate.operators[op].outputs["power"].type.physical.unit
            newunit=compilation.candidate.operators[newop].outputs["value"].type.physical.unit
            scale=FusionConceptStage01.Types.unit_conversion_factor(newunit,oldunit)
            a=Float64(old_eval.operator_traces[op]["power"]);b=Float64(new_eval.operator_traces[newop]["root"])*scale
            d=abs(a-b)/max(abs(a),abs(b),1.0);d<=1e-8 || error("legacy/new process $id differs by $d")
            maxflow=max(maxflow,d)
        end
        nothing
    end
    y0,yd0=mapstate(restored.start_evaluation.y,restored.start_evaluation.ydot)
    start=assemble_residual(compilation.candidate,yd0,y0,restored.start_time)
    compare(restored.start_evaluation,start)
    trajectory=LawSolveResult[]
    for step in restored.trajectory
        y,yd=mapstate(step.y,step.ydot);ev=assemble_residual(compilation.candidate,yd,y,step.time)
        compare(step.evaluation,ev)
        push!(trajectory,LawSolveResult(:converged,y,yd,step.time,step.iterations,step.residual_norm,ev.residual,ev,nothing,NamedTuple[]))
    end
    report=FusionConceptStage01.Accounting.semantic_conserved_report(compilation,start,trajectory;initial_rate_known=restored.initial_rate_known)
    if reference_path!==nothing
        isfile(reference_path) || error("reference file not found")
        FusionConceptStage01.Accounting.semantic_apply_compatible_reference!(report,compilation,start,trajectory,TOML.parsefile(reference_path))
    end
    metadata=Dict{String,Any}("source_saved_result"=>abspath(saved_path),"accepted_steps_rebuilt"=>length(trajectory),
        "new_trajectory_steps"=>0,"initial_rate_known"=>restored.initial_rate_known,"initial_rate_source"=>restored.initial_rate_source,
        "max_state_residual_difference"=>maxeq,"max_process_difference"=>maxflow,
        "method"=>"validate original saved graph and trajectory, map every state and process, then invoke conserved evaluator")
    mkpath(output_dir);output=joinpath(output_dir,"conserved_reevaluation.toml")
    open(output,"w") do io;TOML.print(io,toml_safe(Dict("saved_trajectory_reevaluation"=>metadata,"semantic_reference"=>report)));end
    println("imported legacy saved account: ",report["status"],", result=",report["result_status"],", rebuilt steps=",length(trajectory),", new steps=0; ",output)
    report["status"]=="computed" || error("saved imported account incomplete; report preserved")
    (report=report,restored=restored,path=output)
end
