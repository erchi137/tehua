"""Translate the legacy bounded-power edit into ordinary declared G3 states,
computed ASTs and conserved contributions. No evaluator dispatch is added.
The inherited stage, efficiency and response assumptions are not validation.
"""
function _sem_import_legacy_power(model::SemanticModel,legacy::SemanticModel,match,loss_id::String,spec::AbstractDict)
    P=Float64(match.power_W);dt=Float64(get(spec,"dt_s",NaN));steps=Int(get(spec,"steps",0));stage=Int(get(spec,"stage",0))
    isfinite(dt) && dt>0 && steps>0 && stage in (1,2,3) || throw(ArgumentError("invalid legacy power edit protocol"))
    tau=3dt;qmax=0.8P;T0=_sem_store_temperature(legacy.stores[match.store_id],legacy.stores[match.store_id].initial_value)
    store0=legacy.stores[match.store_id]
    for T in (Float64(store0.temperature_min_K),Float64(store0.temperature_max_K))
        0<=0.6+0.05*(T0-T)/T0<=0.8 || throw(ArgumentError("legacy power command leaves its assumed bound"))
    end
    stores=copy(model.stores);params=copy(model.parameters);computed=copy(model.computed_processes);processes=copy(model.conserved_processes)
    prefix="legacy_power_evolution_"
    power=prefix*"actuator";sensor=prefix*"sensor";command=prefix*"command";loss=prefix*"loss";rate=prefix*"actuator_rate";sensor_rate=prefix*"sensor_rate"
    p_tau=prefix*"tau";p_command=prefix*"open_command";p_t0=prefix*"temperature_reference";p_bias=prefix*"bias";p_gain=prefix*"feedback_gain"
    allids=union(Set(keys(stores)),Set(keys(params)),Set(keys(computed)),Set(keys(processes)))
    generated=[power,command,loss,rate,p_tau,p_command,p_t0,p_bias,p_gain]
    stage==3 && append!(generated,[sensor,sensor_rate])
    isempty(intersect(allids,Set(generated))) || throw(ArgumentError("legacy power translation name collision"))
    region=model.stores[match.store_id].region_id
    stores[power]=SemanticStore(power,"control_power",TypeSpec("W",:scalar),qmax,P,region,"legacy bounded power actuator",false,
        nothing,nothing,nothing,nothing,"nonnegative","independent",Dict{String,Float64}(),"unknown",P/tau,"differential",0.0,0.0,qmax,"G3","actuator_state","")
    params[p_tau]=SemanticParameter(p_tau,TypeSpec("s",:scalar),tau)
    params[p_command]=SemanticParameter(p_command,TypeSpec("W",:scalar),0.6P)
    params[p_t0]=SemanticParameter(p_t0,TypeSpec("K",:scalar),T0)
    params[p_bias]=SemanticParameter(p_bias,TypeSpec("1",:scalar),0.6)
    params[p_gain]=SemanticParameter(p_gain,TypeSpec("1",:scalar),0.05)
    supply="legacy_parameter_$(_sem_safe_id(match.process_id))_source_power_W"
    haskey(params,supply) || throw(ArgumentError("legacy power supply parameter not imported"))
    if stage==3
        stores[sensor]=SemanticStore(sensor,"control_temperature",TypeSpec("K",:scalar),T0,T0,region,"legacy power sensor",false,
            nothing,nothing,nothing,nothing,"nonnegative","independent",Dict{String,Float64}(),"unknown",T0/tau,"differential",0.0,0.0,nothing,"G3","sensor_state","")
        inputs=Dict("measurement"=>"temperature:"*match.store_id,"sensor"=>"store:"*sensor,"tau"=>"parameter:"*p_tau)
        nodes=Dict("difference"=>ASTNode(:subtract,["\$measurement","\$sensor"],"K",:scalar,1.0),
            "value"=>ASTNode(:divide,["difference","\$tau"],"K/s",:scalar,1.0))
        processes[sensor_rate]=SemanticConservedProcess(sensor_rate,"",inputs,[SemanticContribution(sensor,1.0,"1")],String[],"",nodes,"value","unspecified",nothing,Dict{String,String}(),Dict{String,Any}[],"unclassified")
    end
    if stage==1
        inputs=Dict("command"=>"parameter:"*p_command)
        nodes=Dict("value"=>ASTNode(:scale,["\$command"],"W",:scalar,1.0))
    else
        measurement=stage==3 ? "store:"*sensor : "temperature:"*match.store_id
        inputs=Dict("reference"=>"parameter:"*p_t0,"measurement"=>measurement,"bias"=>"parameter:"*p_bias,
            "gain"=>"parameter:"*p_gain,"supply"=>"parameter:"*supply)
        nodes=Dict("delta"=>ASTNode(:subtract,["\$reference","\$measurement"],"K",:scalar,1.0),
            "ratio"=>ASTNode(:divide,["delta","\$reference"],"1",:scalar,1.0),
            "gain"=>ASTNode(:multiply,["ratio","\$gain"],"1",:scalar,1.0),
            "fraction"=>ASTNode(:add,["\$bias","gain"],"1",:scalar,1.0),
            "value"=>ASTNode(:multiply,["\$supply","fraction"],"W",:scalar,1.0))
    end
    computed[command]=SemanticComputedProcess(command,"",inputs,"G3",nodes,"value")
    inputs=Dict("command"=>"process:"*command,"power"=>"store:"*power,"tau"=>"parameter:"*p_tau)
    nodes=Dict("difference"=>ASTNode(:subtract,["\$command","\$power"],"W",:scalar,1.0),
        "value"=>ASTNode(:divide,["difference","\$tau"],"W/s",:scalar,1.0))
    processes[rate]=SemanticConservedProcess(rate,"",inputs,[SemanticContribution(power,1.0,"1")],String[],"",nodes,"value","unspecified",nothing,Dict{String,String}(),Dict{String,Any}[],"unclassified")
    inputs=Dict("supply"=>"parameter:"*supply,"delivered"=>"store:"*power)
    nodes=Dict("value"=>ASTNode(:subtract,["\$supply","\$delivered"],"W",:scalar,1.0))
    computed[loss]=SemanticComputedProcess(loss,"",inputs,"G3",nodes,"value")
    old=processes[loss_id];bindings=copy(old.inputs);bindings["source_power_W"]="process:"*loss
    processes[loss_id]=SemanticConservedProcess(old.id,old.required_closure_category,bindings,old.contributions,
        old.conservation_laws,old.boundary_id,old.expression,old.root,old.balance_kind,old.release_energy_J,
        old.spatial_relation,old.reaction_channels,old.account_role,deepcopy(old.model_error))
    task=deepcopy(model.physical_task)
    task["legacy_power_assumptions"]=["inherited ideal bounded actuator and loss relation; no hardware validation", "sensor energy allocation unknown"]
    migrated=SemanticModel(model.model_id,model.candidate_id,model.candidate_name,model.format_version,model.regions,stores,
        model.boundaries,model.processes,model.closures,model.declared_g3,model.constraints,params,processes,
        model.algebraic_relations,computed,model.residual_relations,model.derived_relations,task,model.surface_sources)
    info=Dict{String,Any}("stage"=>stage,"actuator_state"=>power,"sensor_state"=>(stage==3 ? sensor : "not_applicable"),
        "power_input_process"=>match.process_id,"conversion_loss_process"=>loss_id,"assumptions"=>task["legacy_power_assumptions"])
    (model=migrated,metadata=info)
end
