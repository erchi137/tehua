#!/usr/bin/env julia

using TOML

"""Run any number of explicitly named parameter scenarios through the common evaluator.

Input format (`SCENARIOS.toml`):

    task_group = "declared-task-name"
    [parameter_declarations.export_power]
    basis = "explicit sensitivity points; not a probability distribution"

    [[scenarios]]
    name = "case-a"
    parameters = { export_power = 0.18 }

    [[scenarios]]
    name = "case-b"
    parameters = { export_power = 0.22 }

Scenario names and count are data. Parameters must be declared by the model and
values must remain inside any declared domain. Failed solves stay in the report.
"""
function main_explicit(args)
    length(args)>=4 || error("usage: julia --project=. scripts/semantic_parameter_scenarios.jl MODEL.toml OUTPUT_DIR --scenario-file SCENARIOS.toml [--dt SECONDS] [--steps N] [--tol VALUE] [--trajectory-tol VALUE]")
    model_path=abspath(args[1]); output_dir=abspath(args[2])
    args[3]=="--scenario-file" || error("expected --scenario-file after MODEL and OUTPUT_DIR")
    scenario_path=abspath(args[4])
    settings=Dict{String,Any}("dt"=>0.5,"steps"=>2,"tol"=>1e-6,"trajectory-tol"=>1e-6)
    i=5
    while i<=length(args)
        key=replace(args[i],"--"=>"")
        key in keys(settings) || error("unknown scenario solve option $(args[i])")
        i<length(args) || error("missing value for $(args[i])")
        raw=args[i+1]
        if key=="steps"
            value=tryparse(Int,raw);value!==nothing && value>0 || error("--steps must be a positive integer")
            settings[key]=value
        else
            value=tryparse(Float64,raw);value!==nothing && isfinite(value) && value>0 || error("--$key must be finite and positive")
            settings[key]=value
        end
        i+=2
    end

    model=TOML.parsefile(model_path)
    config=TOML.parsefile(scenario_path)
    scenarios=get(config,"scenarios",Any[])
    !isempty(scenarios) || error("scenario file must declare at least one [[scenarios]] entry")
    semantic=get(model,"semantic",Dict{String,Any}())
    model_parameters=Dict{String,Any}()
    for parameter in get(semantic,"parameters",Any[])
        id=String(get(parameter,"id",""))
        !isempty(id) && !haskey(model_parameters,id) || error("model parameter IDs must be nonempty and unique")
        model_parameters[id]=parameter
    end
    declarations=get(config,"parameter_declarations",Dict{String,Any}())
    isempty(declarations) && error("scenario file must declare parameter_declarations with a basis for each varied parameter")
    for (id,declaration) in declarations
        haskey(model_parameters,String(id)) || error("parameter $id is not declared by the model")
        basis=get(declaration,"basis",nothing)
        basis isa AbstractString && !isempty(strip(basis)) || error("parameter $id needs a nonempty declared basis")
    end

    names=String[]
    normalized=Dict{String,Any}[]
    all_values=Dict(String(id)=>Any[] for id in keys(declarations))
    for (index,scenario) in enumerate(scenarios)
        name=String(get(scenario,"name",""))
        !isempty(name) && !(name in (".","..")) && basename(name)==name || error("scenario $index needs a simple nonempty name")
        name in names && error("scenario names must be unique: $name")
        values=get(scenario,"parameters",Dict{String,Any}())
        values isa AbstractDict && !isempty(values) || error("scenario $name must declare at least one parameter value")
        scenario_values=Dict{String,Any}()
        for (raw_id,raw_value) in values
            id=String(raw_id)
            haskey(declarations,id) || error("scenario $name uses undeclared varied parameter $id")
            value=raw_value isa AbstractDict ? get(raw_value,"value",nothing) : raw_value
            function numeric_tree(x)
                if x isa Real
                    return isfinite(x)
                elseif x isa AbstractVector
                    return !isempty(x) && all(numeric_tree,x)
                end
                false
            end
            numeric_tree(value) || error("scenario $name parameter $id must be a finite numeric scalar, vector, or tensor")
            function shape_tree(x)
                x isa AbstractVector || return Int[]
                isempty(x) && return [0]
                child_shapes=map(shape_tree,x)
                all(==(first(child_shapes)),child_shapes) || error("scenario $name parameter $id has a ragged tensor")
                [length(x); first(child_shapes)]
            end
            v=deepcopy(value); parameter=model_parameters[id]
            expected=Int[]
            append!(expected,Int.(get(parameter,"component_extents",Int[])))
            append!(expected,Int.(get(parameter,"spatial_extents",Int[])))
            actual=shape_tree(v)
            isempty(expected) || actual==expected || error("scenario $name parameter $id shape $actual differs from declared shape $expected")
            domain=get(parameter,"domain",nothing)
            if domain isa AbstractDict
                function values_inside(x,lower,upper)
                    x isa Real || return all(y->values_inside(y,lower,upper),x)
                    (!haskey(domain,"lower") || x>=lower) && (!haskey(domain,"upper") || x<=upper)
                end
                values_inside(v,get(domain,"lower",-Inf),get(domain,"upper",Inf)) || error("scenario $name parameter $id leaves its declared domain")
            end
            scenario_values[id]=v
            push!(all_values[id],v)
        end
        push!(names,name);push!(normalized,scenario_values)
    end

    parameter_specs=Dict{String,Any}()
    for (raw_id,declaration) in declarations
        id=String(raw_id); parameter=model_parameters[id]
        unit=String(get(parameter,"unit","unknown"))
        if haskey(declaration,"unit") && String(declaration["unit"])!=unit
            error("declared unit for $id differs from the model unit $unit")
        end
        domain=get(parameter,"domain",Dict{String,Any}())
        parameter_specs[id]=Dict{String,Any}(
            "unit"=>unit,
            "nominal_value"=>get(parameter,"value","not_declared"),
            "declared_domain"=>domain,
            "scenario_values"=>all_values[id],
            "basis"=>String(declaration["basis"]),
            "interpretation"=>"explicit values only; no continuous interpolation or probability distribution assumed")
    end

    ispath(output_dir) && error("refusing to reuse existing output directory: $output_dir")
    mkpath(output_dir)
    summaries=Dict{String,Any}[]
    root=normpath(joinpath(@__DIR__,".."));runner=joinpath(@__DIR__,"run.jl");julia=Base.julia_cmd()
    for (name,values) in zip(names,normalized)
        scenario_dir=joinpath(output_dir,name);mkpath(scenario_dir)
        variant=deepcopy(model)
        parameter_values=Dict{String,Any}()
        for (id,value) in values
            parameter=only(filter(x->String(get(x,"id",""))==id,variant["semantic"]["parameters"]))
            parameter["value"]=value
            declaration=declarations[id]
            parameter_values[id]=Dict("value"=>value,"unit"=>String(parameter["unit"]),
                "basis"=>String(declaration["basis"]),"declared_domain"=>get(parameter,"domain",Dict{String,Any}()))
        end
        variant_path=joinpath(scenario_dir,"candidate.toml")
        open(variant_path,"w") do io;TOML.print(io,variant);end
        result_path=joinpath(scenario_dir,"result.toml")
        cmd=`$julia --project=$root $runner --semantic-input $variant_path --run-dir $scenario_dir --solve implicit --dt $(settings["dt"]) --steps $(settings["steps"]) --tol $(settings["tol"]) --trajectory-tol $(settings["trajectory-tol"])`
        process_error=""
        try
            run(cmd)
        catch err
            process_error=sprint(showerror,err)
        end
        if isfile(result_path)
            try
                result=TOML.parsefile(result_path)
                solver=get(result,"solver",Dict{String,Any}())
                report=get(result,"semantic_reference",nothing)
                report isa AbstractDict || (process_error="production result lacks shared semantic evaluation")
            catch err
                solver=Dict{String,Any}("status"=>"result_parse_failed","completed_steps"=>0)
                report=nothing
                process_error=isempty(process_error) ? sprint(showerror,err) : process_error*"; "*sprint(showerror,err)
            end
        else
            status_path=joinpath(scenario_dir,"solver_status.toml")
            if isfile(status_path)
                solver=get(TOML.parsefile(status_path),"solver",Dict{String,Any}())
            else
                solver=Dict{String,Any}("status"=>"execution_failed","completed_steps"=>0,
                    "failure"=>(isempty(process_error) ? "no production result or solver status was written" : process_error))
            end
            report=nothing
        end
        energy=report isa AbstractDict ? get(report,"system_energy",Dict{String,Any}()) : Dict{String,Any}()
        engineering=report isa AbstractDict ? get(report,"engineering_constraints",Dict{String,Any}()) : Dict{String,Any}()
        stability=report isa AbstractDict ? get(report,"stability",Dict{String,Any}()) : Dict{String,Any}()
        window=get(stability,"window",Dict{String,Any}())
        accepted=get(solver,"completed_steps",0)
        push!(summaries,Dict{String,Any}(
            "scenario"=>name,"scenario_input"=>variant_path,"scenario_result"=>result_path,
            "parameter_values"=>parameter_values,"solver_status"=>get(solver,"status","unknown"),
            "accepted_steps"=>accepted,"requested_steps"=>settings["steps"],"new_time_steps"=>accepted,
            "scenario_process_error"=>process_error,
            "evaluation_status"=>(report isa AbstractDict ? get(get(get(report,"capabilities",Dict()),"full_evaluation",Dict()),"status","unknown") : "not_evaluated"),
            "result_status"=>(report isa AbstractDict ? get(report,"result_status","unknown") : "not_evaluated"),
            "finite_window_external_net_J"=>get(energy,"finite_window_external_net_J","unknown"),
            "inventory_adjusted_useful_net_J"=>get(energy,"inventory_adjusted_useful_net_J","unknown"),
            "initial_inventory_J"=>get(energy,"initial_inventory_J","unknown"),
            "constraint_assessments"=>get(engineering,"constraints",Dict{String,Any}()),
            "window_stability"=>(isempty(window) ? Dict("status"=>"unknown","reason"=>"stability was not declared or no common stability result was available") : window),
            "cycle_status"=>(report isa AbstractDict ? get(get(report,"cycle",Dict()),"status","unknown") : "not_evaluated")))
    end
    manifest=Dict{String,Any}(
        "kind"=>"explicit_scenario_resolve_and_evaluate","task_group"=>get(config,"task_group","unspecified-task"),
        "task_kind"=>get(config,"task_kind","unspecified"),"model_input"=>model_path,
        "scenario_file"=>scenario_path,"parameters"=>parameter_specs,"solve_settings"=>settings,
        "probability_distribution"=>"not_assumed","model_error"=>get(config,"model_error","unknown unless separately supported by evidence"),
        "scenarios"=>summaries)
    open(joinpath(output_dir,"scenario_report.toml"),"w") do io;TOML.print(io,manifest);end
    println("explicit scenario report: ",joinpath(output_dir,"scenario_report.toml"))
end

"""Run lower/nominal/upper full production solves for one ranged input parameter.

The declared range is a scenario bracket, not a probability distribution or a
model-error estimate. Every scenario invokes scripts/run.jl and writes an
independent candidate snapshot and result directory.
"""
function main(args)
    length(args)>=3 || error("usage: julia --project=. scripts/semantic_parameter_scenarios.jl MODEL.toml OUTPUT_DIR PARAMETER_ID [--dt SECONDS] [--steps N] [--tol VALUE] [--trajectory-tol VALUE]")
    model_path=abspath(args[1]); output_dir=abspath(args[2]); parameter_id=args[3]
    settings=Dict{String,Any}("dt"=>0.5,"steps"=>2,"tol"=>1e-6,"trajectory-tol"=>1e-6)
    i=4
    while i<=length(args)
        args[i]=="--paired-parameter" && break
        key=replace(args[i],"--"=>"")
        key in keys(settings) || error("unknown scenario solve option $(args[i])")
        i<length(args) || error("missing value for $(args[i])")
        raw=args[i+1]
        if key=="steps"
            value=tryparse(Int,raw);value!==nothing && value>0 || error("--steps must be a positive integer")
            settings[key]=value
        else
            value=tryparse(Float64,raw);value!==nothing && isfinite(value) && value>0 || error("--$key must be finite and positive")
            settings[key]=value
        end
        i+=2
    end
    # Optional linked parameters let a scenario vary a physically dependent
    # input vector together. Syntax: --paired-parameter ID LOWER NOMINAL UPPER.
    # The basis and declared domains for every linked input remain in the model.
    paired=Dict{String,NTuple{3,Float64}}()
    while i<=length(args)
        key=args[i]
        key=="--paired-parameter" || error("unknown scenario solve option $key")
        i+4<=length(args) || error("--paired-parameter requires ID LOWER NOMINAL UPPER")
        id=args[i+1]
        id!=parameter_id && !haskey(paired,id) || error("paired parameter $id is repeated or duplicates the primary parameter")
        values=ntuple(j->begin
            v=tryparse(Float64,args[i+1+j]);v!==nothing && isfinite(v) || error("paired parameter values must be finite")
            v
        end,3)
        values[1]<values[2]<values[3] || error("paired parameter $id values must be strictly ordered")
        paired[id]=values
        i+=5
    end
    model=TOML.parsefile(model_path)
    semantic=model["semantic"]
    parameters=semantic["parameters"]
    matches=filter(p->String(get(p,"id",""))==parameter_id,parameters)
    length(matches)==1 || error("parameter $parameter_id is not uniquely declared")
    parameter=only(matches); domain=get(parameter,"domain",nothing)
    domain isa AbstractDict && haskey(domain,"lower") && haskey(domain,"upper") ||
        error("parameter $parameter_id has no explicit finite lower/upper range")
    haskey(domain,"lower_inclusive") && domain["lower_inclusive"]!=true && error("lower scenario requires an inclusive declared lower bound")
    haskey(domain,"upper_inclusive") && domain["upper_inclusive"]!=true && error("upper scenario requires an inclusive declared upper bound")
    lower=Float64(domain["lower"]); nominal=Float64(parameter["value"]); upper=Float64(domain["upper"])
    all(isfinite,(lower,nominal,upper)) && lower<nominal<upper || error("scenario range must contain the nominal value")
    unit=String(parameter["unit"])
    basis=get(get(semantic["physical_task"],"parameter_range_basis",Dict()),parameter_id,nothing)
    basis isa AbstractString && !isempty(strip(basis)) || error("range basis must be declared at semantic.physical_task.parameter_range_basis.$parameter_id")
    parameter_specs=Dict{String,Dict{String,Any}}(parameter_id=>Dict{String,Any}(
        "unit"=>unit,"values"=>[lower,nominal,upper],"range_basis"=>basis))
    for (id,values) in paired
        matches=filter(p->String(get(p,"id",""))==id,parameters)
        length(matches)==1 || error("paired parameter $id is not uniquely declared")
        p=only(matches);pd=get(p,"domain",nothing)
        pd isa AbstractDict && haskey(pd,"lower") && haskey(pd,"upper") ||
            error("paired parameter $id has no explicit finite lower/upper range")
        haskey(pd,"lower_inclusive") && pd["lower_inclusive"]!=true && error("paired lower scenario requires an inclusive declared lower bound")
        haskey(pd,"upper_inclusive") && pd["upper_inclusive"]!=true && error("paired upper scenario requires an inclusive declared upper bound")
        pl,pu=Float64(pd["lower"]),Float64(pd["upper"])
        isapprox(values[1],pl;rtol=1e-12,atol=0.0) && isapprox(values[3],pu;rtol=1e-12,atol=0.0) ||
            error("paired parameter $id scenario endpoints must match its declared domain")
        pnom=Float64(get(p,"value",NaN));isfinite(pnom) && isapprox(values[2],pnom;rtol=1e-12,atol=0.0) ||
            error("paired parameter $id nominal scenario must match the declared input value")
        pbasis=get(get(semantic["physical_task"],"parameter_range_basis",Dict()),id,nothing)
        pbasis isa AbstractString && !isempty(strip(pbasis)) || error("range basis must be declared at semantic.physical_task.parameter_range_basis.$id")
        parameter_specs[id]=Dict{String,Any}("unit"=>String(p["unit"]),"values"=>collect(values),"range_basis"=>pbasis)
    end
    ispath(output_dir) && error("refusing to reuse existing output directory: $output_dir")
    mkpath(output_dir)
    summaries=Dict{String,Any}[]
    root=normpath(joinpath(@__DIR__,".."))
    runner=joinpath(@__DIR__,"run.jl")
    julia=Base.julia_cmd()
    for (scenario_index,(label,value)) in enumerate((("lower",lower),("nominal",nominal),("upper",upper)))
        scenario_dir=joinpath(output_dir,label);mkpath(scenario_dir)
        variant=deepcopy(model)
        scenario_values=Dict{String,Any}()
        for (id,spec) in parameter_specs
            p=only(filter(x->String(get(x,"id",""))==id,variant["semantic"]["parameters"]))
            scenario_value=spec["values"][scenario_index]
            p["value"]=scenario_value
            scenario_values[id]=Dict("value"=>scenario_value,"unit"=>spec["unit"],
                "range"=>Dict("lower"=>spec["values"][1],"nominal"=>spec["values"][2],"upper"=>spec["values"][3]),
                "range_basis"=>spec["range_basis"])
        end
        variant_path=joinpath(scenario_dir,"candidate.toml")
        open(variant_path,"w") do io;TOML.print(io,variant);end
        result_path=joinpath(scenario_dir,"result.toml")
        cmd=`$julia --project=$root $runner --semantic-input $variant_path --run-dir $scenario_dir --solve implicit --dt $(settings["dt"]) --steps $(settings["steps"]) --tol $(settings["tol"]) --trajectory-tol $(settings["trajectory-tol"])`
        process_error=""
        try
            run(cmd)
        catch err
            # Keep a failed scenario in the bracket report. A solver failure
            # must not erase the other scenarios or acquire a fabricated score.
            process_error=sprint(showerror,err)
        end
        if isfile(result_path)
            result=TOML.parsefile(result_path)
            solver=get(result,"solver",Dict{String,Any}())
            report=get(result,"semantic_reference",nothing)
            report isa AbstractDict || error("production result lacks shared semantic evaluation")
        else
            status_path=joinpath(scenario_dir,"solver_status.toml")
            isfile(status_path) || error("scenario $label produced neither a result nor solver_status.toml: $process_error")
            failure=TOML.parsefile(status_path)
            solver=get(failure,"solver",failure)
            report=nothing
        end
        energy=report isa AbstractDict ? get(report,"system_energy",Dict{String,Any}()) : Dict{String,Any}()
        engineering=report isa AbstractDict ? get(report,"engineering_constraints",Dict{String,Any}()) : Dict{String,Any}()
        constraints=get(engineering,"constraints",Dict{String,Any}())
        stability=report isa AbstractDict ? get(report,"stability",Dict{String,Any}()) : Dict{String,Any}()
        window=get(stability,"window",Dict{String,Any}())
        accepted_steps=get(solver,"completed_steps",0)
        push!(summaries,Dict{String,Any}(
            "scenario"=>label,"parameter_id"=>parameter_id,"parameter_value"=>value,"parameter_unit"=>unit,
            "parameter_values"=>scenario_values,"scenario_input"=>variant_path,"scenario_result"=>result_path,
            "range"=>Dict("lower"=>lower,"nominal"=>nominal,"upper"=>upper),"range_basis"=>basis,
            "solver_status"=>get(solver,"status","unknown"),"accepted_steps"=>accepted_steps,
            "requested_steps"=>settings["steps"],"new_time_steps"=>accepted_steps,
            "scenario_process_error"=>process_error,
            "evaluation_status"=>(report isa AbstractDict ? (get(get(report,"capabilities",Dict()),"full_evaluation",Dict()) |> x->get(x,"status","unknown")) : "not_evaluated"),
            "result_status"=>(report isa AbstractDict ? get(report,"result_status","unknown") : "not_evaluated"),
            "finite_window_useful_net_J"=>get(energy,"finite_window_useful_net_J","unknown"),
            "finite_window_useful_net_unit"=>"J",
            "inventory_adjusted_useful_net_J"=>get(energy,"inventory_adjusted_useful_net_J","unknown"),
            "constraint_assessments"=>constraints,
            "window_stability"=>window,
            "cycle_status"=>(report isa AbstractDict ? get(get(report,"cycle",Dict()),"status","unknown") : "not_evaluated")))
    end
    manifest=Dict{String,Any}(
        "kind"=>"parameter_range_scenario_resolve_and_evaluate",
        "model_input"=>model_path,"parameter_id"=>parameter_id,"parameter_unit"=>unit,
        "range"=>Dict("lower"=>lower,"nominal"=>nominal,"upper"=>upper),"range_basis"=>basis,
        "parameters"=>parameter_specs,
        "solve_settings"=>settings,
        "probability_distribution"=>"not_assumed","model_error"=>"unknown; not mixed with parameter range",
        "scenario_method"=>"three actual independent implicit-Euler solves through scripts/run.jl, each with the same declared task and starting inventories; failed solves retain solver status and receive no evaluation score",
        "scenarios"=>summaries)
    open(joinpath(output_dir,"scenario_report.toml"),"w") do io;TOML.print(io,manifest);end
    println("parameter scenario report: ",joinpath(output_dir,"scenario_report.toml"))
end

if length(ARGS)>=3 && ARGS[3]=="--scenario-file"
    main_explicit(ARGS)
else
    main(ARGS)
end
