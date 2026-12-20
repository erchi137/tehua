include("run.jl")
include("plasma_benchmark_input.jl")
using Printf
using FusionConceptStage01.Accounting: finite_support_constraints
using FusionConceptStage01: loaded_model_cards

const STAGE5_ROOT = dirname(@__DIR__)
const STAGE5_LIMIT = 1e-6
const STAGE5_BUILTIN_CONSTRAINTS = Set(keys(RegistryContext().constraints))
const STAGE5_UNKNOWN = "unknown"
const STAGE5_NOMINAL = Dict("confinement"=>1.0,"density"=>1.0,"shine_delta"=>0.0,"radial"=>1.0,"neutrals"=>1.0,"open_decay"=>1.0,"shear"=>1.0)
const STAGE5_FRAMEWORK_GATES = ("full_window","conservation","true_steady_if_required","external_agreement",
    "magnetic_balance","uncertainty_support","model_gaps_recorded","constraint_decisions")

function benchmark_trace(sample,id)
    trace=sample["operator_traces"]["semantic_computed_"*id]
    haskey(trace,"root") ? trace["root"] : trace["out"]
end

function benchmark_timesample(steps,time)
    steps[argmin(abs(s["time_s"]-time) for s in steps)]
end

function maximum_step_energy_defect(result,volumes)
    source=result["semantic_compilation"]
    energy_stores=Dict(id=>result["states"][store["state_operator"]]["indices"]
        for (id,store) in source["stores"] if result["states"][store["state_operator"]]["unit"]=="J/m^3")
    operators=[term["operator"] for term in values(source["contributions"]) if haskey(energy_stores,term["store_id"])]
    previous=result["solver"]["trajectory_initial_state"]
    time=result["solver"]["trajectory_initial_time_s"]
    worst=0.0
    for step in result["implicit_trajectory"]
        dt=step["time_s"]-time
        delta=sum(dot(volumes,step["y"][i]-previous[i]) for i in values(energy_stores))
        signed=[dt*dot(volumes,step["operator_traces"][op]["root"]) for op in operators]
        norm=max(abs(delta),sum(abs,signed),eps(Float64))
        worst=max(worst,abs(delta-sum(signed))/norm)
        previous=step["y"]
        time=step["time_s"]
    end
    worst
end

magnetic_screen(cfg,geometry,sample)=shell_magnetic_screen(cfg["geometry"],geometry,sample["operator_traces"])

function benchmark_result(cfg,geometry,result)
    report=result["semantic_reference"]
    energy=report["system_energy"]
    steps=result["implicit_trajectory"]
    result["solver"]["status"]=="converged" && !isempty(steps) ||
        error("the implicit trajectory did not converge over the requested window")
    run=cfg["run"]
    sample=benchmark_timesample(steps,run["comparison_s"])
    v=geometry.volumes_m3
    core=geometry.centers .< get(cfg["geometry"],"closed_radius_m",last(geometry.edges))
    core_v=v[core]
    te=benchmark_trace(sample,"electron_temperature") .* (BENCHMARK_KB/BENCHMARK_EV)
    ti=benchmark_trace(sample,"ion_temperature") .* (BENCHMARK_KB/BENCHMARK_EV)
    kinetic_energy(s)=1.5dot(v,benchmark_trace(s,"total_kinetic_pressure"))
    compilation=result["semantic_compilation"]
    function thermal_store(s,id)
        operator=compilation["stores"][id]["state_operator"]
        s["y"][result["states"][operator]["indices"]]
    end
    thermal_state(s)=thermal_store(s,"electron_energy")+thermal_store(s,"ion_energy")
    thermal_density=thermal_state(sample)
    thermal_energy=dot(v,thermal_density)
    kinetic=kinetic_energy(sample)
    metrics=Dict{String,Any}(
        "electron_mean_eV"=>dot(core_v,te[core])/sum(core_v),"ion_mean_eV"=>dot(core_v,ti[core])/sum(core_v),
        "electron_axis_eV"=>first(te),"electron_peak_eV"=>maximum(te[core]),
        "beta_order"=>benchmark_trace(sample,"beta_external_field"),
        "duration_s"=>last(steps)["time_s"],
        "comparison_s"=>sample["time_s"],
        "shell_kinetic_energy_J"=>kinetic,
        "maximum_shell_kinetic_energy_J"=>maximum(kinetic_energy,steps),
        "shell_thermal_energy_J"=>thermal_energy,
        "shell_fast_particle_energy_J"=>kinetic-thermal_energy,
        "relative_energy_residual"=>abs(energy["balance_defect_J"])/energy["balance_scale_J"],
        "maximum_step_relative_energy_residual"=>maximum_step_energy_defect(result,v),
        "maximum_inventory_relative_defect"=>maximum(b["relative_defect"] for b in values(report["independent_balances"])),
        "minimum_coulomb_log"=>minimum(s->benchmark_trace(s,"minimum_coulomb_log"),steps),
        "Q_eng"=>get(get(energy,"Q_eng",Dict()),"value",STAGE5_UNKNOWN))
    if any(.!core)
        kinetic_density=1.5benchmark_trace(sample,"total_kinetic_pressure")
        fast_density=kinetic_density-thermal_density
        metrics["open_shell_kinetic_energy_J"]=dot(v[.!core],kinetic_density[.!core])
        metrics["open_shell_fast_particle_energy_J"]=dot(v[.!core],fast_density[.!core])
        metrics["closed_midplane_thermal_pressure_Pa"]=2dot(core_v,thermal_density[core])/(3sum(core_v))
        metrics["closed_midplane_fast_pressure_Pa"]=2dot(core_v,fast_density[core])/(3sum(core_v))
        magnetic_pressure=cfg["geometry"]["external_field_T"]^2/(2BENCHMARK_MU0)
        metrics["closed_midplane_kinetic_beta"]=(metrics["closed_midplane_thermal_pressure_Pa"]+
            metrics["closed_midplane_fast_pressure_Pa"])/magnetic_pressure
        if haskey(cfg["plasma"],"closed_mean_density_m3")
            metrics["closed_density_weighted_temperature_sum_eV"]=metrics["closed_midplane_thermal_pressure_Pa"]/
                (cfg["plasma"]["closed_mean_density_m3"]*BENCHMARK_EV)
        end
        face=findfirst(!,core)
        for species in ("electron","ion")
            metrics[species*"_separatrix_heat_flux_W"]=benchmark_trace(sample,species*"_face_flux")[face]
        end
        if haskey(cfg,"beam")
            electron_heating=benchmark_trace(sample,"beam_energy_to_electron")
            metrics["closed_beam_to_electron_W"]=dot(core_v,electron_heating[core])
            metrics["open_beam_to_electron_W"]=dot(v[.!core],electron_heating[.!core])
            open_heat=metrics["open_beam_to_electron_W"]
            closed_heat=metrics["closed_beam_to_electron_W"]
            open_fast=metrics["open_shell_fast_particle_energy_J"]
            closed_fast=metrics["shell_fast_particle_energy_J"]-open_fast
            metrics["open_electron_beam_heat_fraction"]=open_heat/(open_heat+closed_heat)
            metrics["open_fast_energy_fraction"]=open_fast/(closed_fast+open_fast)
            metrics["open_to_closed_electron_drag_per_fast_J"]=(open_heat/open_fast)/(closed_heat/closed_fast)
        end
    end
    if haskey(get(cfg,"rf",Dict()),"startup_s")
        idx=findlast(s->s["time_s"]<=cfg["rf"]["startup_s"],steps)
        if idx!==nothing
            before_rf=steps[idx]
            metrics["rf_start_sample_s"]=before_rf["time_s"]
            metrics["electron_axis_at_rf_start_eV"]=first(benchmark_trace(before_rf,"electron_temperature"))*BENCHMARK_KB/BENCHMARK_EV
            metrics["shell_fast_particle_energy_at_rf_start_J"]=kinetic_energy(before_rf)-dot(v,thermal_state(before_rf))
        end
    end
    boundary_ledger=report["classified_boundary_ledger"]["boundaries"]
    processes=compilation["processes"]
    function port_power(id)
        powers=[dot(v,sample["operator_traces"][p["model_operator"]]["out"])
            for p in values(processes) if p["boundary_id"]==id]
        isempty(powers) && error("missing model contributions for boundary $id")
        sum(powers)
    end
    for (key,mean_key,id) in (("rf_W","rf_window_mean_W","rf_heating"),("nbi_W","nbi_window_mean_W","neutral_beam"))
        if haskey(boundary_ledger,id)
            metrics[key]=port_power(id)
            metrics[mean_key]=boundary_ledger[id]["energy_input_J"]/metrics["duration_s"]
        end
    end
    for (id,remaining_key) in (("beam_untrapped","beam_captured_W"),
                                ("beam_shine_through","beam_nontransmitted_W"))
        if haskey(boundary_ledger,id)
            transfer=port_power(id)
            metrics[id*"_W"]=transfer
            metrics[remaining_key]=metrics["nbi_W"]-transfer
        end
    end
    if haskey(boundary_ledger,"rf_outside_core")
        metrics["rf_outside_core_W"]=port_power("rf_outside_core")
        metrics["rf_core_W"]=metrics["rf_W"]-metrics["rf_outside_core_W"]
    end
    for (key,id) in (("electron_axial_loss_W","electron_axial_loss"),("ion_axial_loss_W","ion_axial_loss"),
                     ("electron_radial_loss_W","electron_radial_loss"),("ion_radial_loss_W","ion_radial_loss"))
        haskey(boundary_ledger,id) && (metrics[key]=port_power(id))
    end
    if haskey(report["computed_models"],"beam_charge_exchange")
        metrics["beam_charge_exchange_loss_W"]=dot(v,benchmark_trace(sample,"beam_charge_exchange"))
        neutrals=sample["operator_traces"]["semantic_parameter_beam_atomic_neutral_density"]["input_values"]["value"]
        metrics["mean_atomic_neutral_density_m3"]=dot(v,neutrals)/sum(v)
        if haskey(metrics,"beam_captured_W")
            metrics["cx_to_beam_capture_ratio"]=metrics["beam_charge_exchange_loss_W"]/metrics["beam_captured_W"]
            captured=boundary_ledger["neutral_beam"]["energy_input_J"]-boundary_ledger["beam_untrapped"]["energy_output_J"]
            metrics["window_cx_to_beam_capture_ratio"]=boundary_ledger["beam_charge_exchange_escape"]["energy_output_J"]/captured
        end
    end
    if all(k->haskey(metrics,k),("electron_radial_loss_W","ion_radial_loss_W","electron_axial_loss_W","ion_axial_loss_W"))
        radial=metrics["electron_radial_loss_W"]+metrics["ion_radial_loss_W"]
        axial=metrics["electron_axial_loss_W"]+metrics["ion_axial_loss_W"]
        metrics["transverse_thermal_loss_fraction"]=radial/(radial+axial)
    end
    haskey(cfg,"beam") && (metrics["beam_to_electron_W"]=dot(v,benchmark_trace(sample,"beam_energy_to_electron")))
    if haskey(cfg,"impurity_lines")
        metrics["line_radiated_power_W"]=benchmark_trace(sample,"line_radiated_power")
        metrics["free_free_radiated_power_W"]=benchmark_trace(sample,"free_free_radiated_power")
    end
    metrics["electron_to_ion_mean_temperature_ratio"]=metrics["electron_mean_eV"]/metrics["ion_mean_eV"]
    if haskey(cfg,"dt_fuel")
        # The steady comparison uses terminal powers and the full burn
        # trajectory is retained with its independent integrated Q.
        rate=sample["operator_traces"]["semantic_model_dt_reaction"]["root"]
        fusion=dot(v,rate)*(17.6e6*BENCHMARK_EV)
        aux=metrics["rf_W"]+metrics["nbi_W"]
        rate_before=benchmark_timesample(steps,run["comparison_s"]-cfg["reference"]["tau_energy_s"])
        ids=[s for (s,entry) in result["states"] if entry["unit"]=="J/m^3"]
        inventory(s)=sum(dot(v,s["y"][result["states"][k]["indices"]]) for k in ids)
        inventory_rate(s)=sum(dot(v,s["ydot"][result["states"][k]["rate_indices"]]) for k in ids)
        drift=abs(inventory(sample)-inventory(rate_before))/(sample["time_s"]-rate_before["time_s"])/fusion
        instant=abs(inventory_rate(sample))/fusion
        alpha_heating=dot(v,benchmark_trace(sample,"alpha_energy_to_electron")+benchmark_trace(sample,"alpha_energy_to_ion"))
        incident_nbi=metrics["nbi_W"]
        beam_heating=dot(v,benchmark_trace(sample,"beam_energy_to_electron")+benchmark_trace(sample,"beam_energy_to_ion"))
        heating=aux-incident_nbi+beam_heating+alpha_heating
        separatrix=port_power("electron_separatrix_exhaust")+port_power("ion_separatrix_exhaust")
        merge!(metrics,Dict("fusion_power_W"=>fusion,"auxiliary_W"=>aux,
            "Q_sci"=>fusion/aux,"Q_sci_full_window"=>get(energy,"Q_sci",STAGE5_UNKNOWN),
            "relative_storage_drift"=>drift,"relative_terminal_storage_rate"=>instant,
            "bulk_radiation_fraction"=>benchmark_trace(sample,"radiated_power")/heating,
            "separatrix_exhaust_W"=>separatrix,
            "tau_energy_s"=>thermal_energy/heating,
            "usable_steady_reference_lengths"=>metrics["duration_s"]/cfg["reference"]["tau_energy_s"]))
    end
    if haskey(cfg,"sol_screen")
        screen=report["physical_constraints"]["partially_detached_target_load"]
        metrics["divertor_flux_W_m2"]=get(screen,"nominal_value",STAGE5_UNKNOWN)
        metrics["divertor_rating_W_m2"]=cfg["sol_screen"]["target_rating_W_m2"]
        for (key,value) in get(screen,"diagnostics",Dict())
            metrics[key]=value
        end
    end
    facility=get(cfg,"facility_electricity",Dict())
    if get(facility,"generates_electricity",nothing)===false && get(facility,"consumes_electricity",nothing)===true
        metrics["design_site_Q_eng"]=-1.0
    end
    g=cfg["geometry"]
    if haskey(boundary_ledger,"electron_axial_loss")
        metrics["mirror_ratio"]=g["mirror_ratio"]
        metrics["throat_to_upstream_density_ratio"]=sample["operator_traces"][
            "semantic_parameter_throat_to_upstream_density_ratio"]["input_values"]["value"]
    end
    if haskey(g,"plasma_current_A")
        a=g["radius_m"]; current_MA=g["plasma_current_A"]/1e6
        metrics["beta_N"]=100*metrics["beta_order"]*a*g["external_field_T"]/current_MA
        metrics["greenwald_fraction"]=benchmark_trace(sample,"line_averaged_density")*π*a^2/(current_MA*1e20)
        metrics["q95"]=g["q95"]
    end
    magnetic=magnetic_screen(cfg,geometry,sample)
    unsupported=filter(steps) do step
        screen=step===sample ? magnetic : magnetic_screen(cfg,geometry,step)
        get(screen,"status",STAGE5_UNKNOWN)!="computed"
    end
    magnetic["unsupported_step_count"]=length(unsupported)
    magnetic["accepted_step_count"]=length(steps)
    isempty(unsupported) || (magnetic["last_unsupported_time_s"]=last(unsupported)["time_s"])
    usage=Dict(id=>Dict("card_id"=>row["closure_id"],"sha256"=>row["card_digest"],
        "verification_tier"=>row["model_error"]["verification_tier"])
        for (id,row) in compilation["computed_processes"] if haskey(row,"card_digest"))
    Dict{String,Any}("status"=>"computed","metrics"=>metrics,
        "active_process_cards"=>usage,
        "source_report_status"=>report["status"],"energy_ledger_status"=>energy["status"],
        "model_applicability"=>report["model_applicability"],"model_gaps"=>report["model_gaps"],
        "physical_constraints"=>report["physical_constraints"],"operating_regime"=>energy["operating_regime"],
        "magnetic_screen"=>magnetic,
        "energy_ledger"=>energy,"material_ledger"=>report["material_ledger"],
        "boundary_ledger"=>report["classified_boundary_ledger"])
end

function run_benchmark(cfg,scenario,directory;prepared=nothing)
    mkpath(directory)
    input=joinpath(directory,"input.toml")
    log=joinpath(directory,"solver.log")
    try
        data,geometry=prepared===nothing ? plasma_benchmark_input(cfg,scenario) : prepared
        open(io->TOML.print(io,data;sorted=true),input,"w")
        run=cfg["run"]
        open(log,"w") do io
            Base.invokelatest(main,["--semantic-input",input,"--run-dir",directory,"--solve","implicit","--adaptive",
                "--end-time",string(run["duration_s"]),"--dt",string(run["step_s"]),
                "--max-iterations",string(get(run,"max_iterations",30)),
                "--tol","1e-9","--trajectory-tol","1e-9"];output_io=io)
        end
        merge(benchmark_result(cfg,geometry,TOML.parsefile(joinpath(directory,"result.toml"))),
            Dict("trajectory_origin"=>"solved"))
    catch err
        err isa InterruptException && rethrow()
        open(log,"a") do io
            showerror(io,err,catch_backtrace())
            println(io)
        end
        Dict{String,Any}("status"=>"failed","reason"=>sprint(showerror,err),"log"=>log)
    end
end

function benchmark_comparisons(cfg,nominal,variants)
    reference=cfg["reference"]
    metrics=get(nominal,"metrics",Dict())
    keys_to_report=sort!(collect(union(keys(reference),keys(metrics))))
    rows=Dict{String,Any}()
    for key in keys_to_report
        value=get(metrics,key,STAGE5_UNKNOWN)
        target=get(reference,key,STAGE5_UNKNOWN)
        realized=[get(get(run,"metrics",Dict()),key,STAGE5_UNKNOWN) for run in variants]
        bounds=all(x->x isa Real && isfinite(x),[value;realized]) ?
            [minimum([value;realized]),maximum([value;realized])] : STAGE5_UNKNOWN
        err=if value isa Real && target isa Real && target!=0
            (value-target)/abs(target)
        elseif value isa Real && target isa AbstractVector && length(target)==2 && 0<=first(target)<=last(target) && last(target)>0
            nearest=clamp(value,first(target),last(target))
            (value-nearest)/(iszero(nearest) ? last(target) : nearest)
        else
            STAGE5_UNKNOWN
        end
        rows[key]=Dict{String,Any}("nominal"=>value,"reference"=>target,"relative_error"=>err,"sensitivity_interval"=>bounds)
    end
    rows
end

function benchmark_constraints(cfg,evaluated)
    records=[get(r,"physical_constraints",Dict()) for r in evaluated]
    envelope=finite_support_constraints(records;scope=cfg["sensitivity"]["scope"])
    gaps=Dict(id=>row["missing"] for (id,row) in envelope if row["status"]=="unknown" &&
        all(r->haskey(get(r,id,Dict()),"missing"),records))
    for (id,roles) in gaps
        envelope[id]["reason"]="unobserved in the reduced model: "*join(roles,", ")
    end
    envelope,gaps
end

function benchmark_constraint_model_gaps(case)
    gaps=get(case,"constraint_model_gaps",Dict())
    gaps isa AbstractDict || throw(ArgumentError("constraint_model_gaps must be a table"))
    for (id,gap) in gaps
        gap isa AbstractDict && all(("missing_physics","required_validation","source")) do key
            value=get(gap,key,nothing)
            value isa AbstractString && !isempty(strip(value))
        end || throw(ArgumentError("incomplete model-gap contract for $id"))
    end
    gaps
end

function benchmark_gate(cfg,nominal,variants,rows,constraints,unobserved)
    reference=cfg["reference"]
    evaluated=[nominal;variants]
    duration=cfg["run"]["duration_s"]
    full_trajectory=all(r->get(r,"status","failed")=="computed" &&
        isapprox(r["metrics"]["duration_s"],duration;rtol=16eps(Float64)),evaluated)
    conservation=full_trajectory && all(evaluated) do r
        r["source_report_status"]=="computed" && r["energy_ledger_status"]=="computed" &&
            r["metrics"]["relative_energy_residual"]<STAGE5_LIMIT &&
            r["metrics"]["maximum_step_relative_energy_residual"]<STAGE5_LIMIT &&
            r["metrics"]["maximum_inventory_relative_defect"]<STAGE5_LIMIT
    end
    reversed=get(cfg["geometry"],"reversed_topology",false)
    steady_reference=haskey(cfg,"dt_fuel")
    function accuracy(key,tol)
        haskey(rows,key) || return false
        metric=rows[key]
        err=metric["relative_error"]
        span=metric["sensitivity_interval"]
        tolerance_met=err isa Real && abs(err)<=tol
        reference_covered=span isa AbstractVector && first(span)<=reference[key]<=last(span)
        # A gas-dynamic open trap qualifies on nominal tolerance or coverage.
        # Steady toroidal and same-shot reversal benchmarks require both.
        steady_reference || reversed ? tolerance_met && reference_covered : tolerance_met || reference_covered
    end
    if steady_reference
        metrics=get(nominal,"metrics",Dict())
        steady=get(metrics,"usable_steady_reference_lengths",0.0)>=5 &&
            max(get(metrics,"relative_storage_drift",Inf),get(metrics,"relative_terminal_storage_rate",Inf))<0.01
        required_metrics=("fusion_power_W","Q_sci","electron_mean_eV","ion_mean_eV",
            "electron_to_ion_mean_temperature_ratio")
        tolerance=0.20
    else
        steady=true
        required_metrics=reversed ?
            ("closed_midplane_thermal_pressure_Pa","closed_midplane_fast_pressure_Pa","closed_midplane_kinetic_beta",
             "closed_density_weighted_temperature_sum_eV") :
            ("electron_axis_eV",)
        tolerance=0.30
    end
    failed_metrics=[k for k in required_metrics if !accuracy(k,tolerance)]
    core=["domain:maxwellian_coulomb:1"]
    if haskey(cfg["geometry"],"plasma_current_A")
        append!(core,["troyon_beta_n","greenwald_density","kruskal_shafranov_q95","partially_detached_target_load"])
    elseif reversed
        append!(core,["frc_tilt","frc_rotation"])
    elseif haskey(cfg["geometry"],"mirror_ratio")
        push!(core,"mirror_interchange")
    end
    unmet=[id for (id,c) in constraints if c["status"]!="met" && !haskey(unobserved,id)]
    append!(unmet,[id for id in core if get(get(constraints,id,Dict()),"status","")!="met"])
    magnetic_failures=[i for (i,r) in enumerate(evaluated) if
        get(get(r,"magnetic_screen",Dict()),"status","")!="computed" ||
        get(get(r,"magnetic_screen",Dict()),"unsupported_step_count",nothing)!=0 ||
        get(get(r,"magnetic_screen",Dict()),"accepted_step_count",0)<=0]
    uncertainty=full_trajectory && !isempty(variants) && all(k->
        get(get(rows,k,Dict()),"sensitivity_interval",nothing) isa AbstractVector,required_metrics)
    case=cfg["case"]
    declared_gaps=benchmark_constraint_model_gaps(case)
    needed_gaps=union([id for (id,c) in constraints if c["status"] in ("not_met","outside_applicability")],keys(unobserved))
    missing_gaps=sort!([id for id in needed_gaps if !haskey(declared_gaps,id)])
    gaps_recorded=!isempty(case["model_gaps"]) && all(!isempty,values(unobserved)) && isempty(missing_gaps)
    undecided=sort!([id for id in union(core,keys(constraints)) if begin
        decision=get(constraints,id,Dict())
        span=get(decision,"support_margin_span",nothing)
        bound=get(decision,"margin_lower",nothing)
        complete=get(decision,"scenario_count",0)==length(evaluated) &&
            span isa AbstractVector && length(span)==2 && all(x->x isa Real && isfinite(x),span)
        observed=complete && get(decision,"status","") in ("met","not_met") &&
            bound isa Real && isfinite(bound)
        # A sampled closure-domain exit is a resolved adverse decision for
        # framework validation. It still fails the physical applicability gate.
        diagnosed_exit=complete && id ∉ core && get(decision,"category","")=="applicability" &&
            get(decision,"status","")=="outside_applicability" && minimum(span)<0 &&
            haskey(declared_gaps,id)
        declared_unobserved=id ∉ core && haskey(unobserved,id) && haskey(declared_gaps,id)
        !(observed || diagnosed_exit || declared_unobserved)
    end])
    gate=Dict("full_window"=>full_trajectory,"conservation"=>conservation,"true_steady_if_required"=>steady,
        "external_agreement"=>isempty(failed_metrics),"physical_constraints"=>full_trajectory && isempty(unmet),
        "magnetic_balance"=>full_trajectory && isempty(magnetic_failures),"uncertainty_support"=>uncertainty,
        "model_gaps_recorded"=>gaps_recorded,"constraint_decisions"=>full_trajectory && isempty(undecided))
    gate["framework_stage6_readiness"]=all(k->gate[k],STAGE5_FRAMEWORK_GATES)
    gate["reduced_model_device_certification"]=all(k->gate[k],(STAGE5_FRAMEWORK_GATES...,"physical_constraints")) &&
        isempty(unobserved)
    agreement_rule=steady_reference || reversed ? "nominal tolerance and finite-support coverage" :
        "nominal tolerance or finite-support coverage"
    reasons=Dict("external_agreement"=>isempty(failed_metrics) ? "required references meet "*agreement_rule :
        "failed "*agreement_rule*": "*join(failed_metrics,", "),
        "physical_constraints"=>isempty(unmet) ? "all observed constraints meet the limit on the finite support" :
        "required or observed constraints not met: "*join(sort!(unique(unmet)),", "),
        "magnetic_balance"=>isempty(magnetic_failures) ? "reduced pressure balance computed at every accepted step" :
        "unsupported or missing reduced pressure balance in scenario indices "*join(magnetic_failures,", "),
        "constraint_decisions"=>isempty(undecided) ? "core and observed constraints have bounded decisions or diagnosed applicability exits on the finite support" :
        "missing, unbounded or undecided required screens: "*join(undecided,", "),
        "model_gaps_recorded"=>isempty(missing_gaps) ? "model gaps listed with required validation for violations and unobserved screens" :
        "missing constraint-model-gap records: "*join(missing_gaps,", "))
    gate,reasons
end

stage5_display(value::Real)=@sprintf("%.6g",value)
stage5_display(value::AbstractVector)="["*join(stage5_display.(value),", ")*"]"
stage5_display(value)=string(value)
stage5_pass(value::Bool)=value ? "PASS" : "FAIL"

function write_benchmark_table(path,cases,conclusions)
    open(path,"w") do io
        println(io,"# Stage 5.5 cross-confinement benchmark")
        for id in ("reduced_model_device_certification","framework_stage6_readiness")
            println(io,"\n- `",id,"` **",stage5_pass(conclusions[id]),"**")
        end
        println(io,"\nFramework readiness permits open-ended evaluation. Candidate claims inherit the recorded model gaps and constraint decisions.")
        for row in cases
            println(io,"\n## ",row["name"])
            println(io,"\nReference ",row["source"])
            println(io,"\nSensitivity support ",row["uncertainty_scope"])
            println(io,"\n| Metric | Nominal | Re-solved support span | External reference | Signed relative error |")
            println(io,"| --- | ---: | ---: | ---: | ---: |")
            for (id,v) in sort!(collect(row["comparisons"]);by=first)
                println(io,"| ",join(stage5_display.([id,v["nominal"],v["sensitivity_interval"],v["reference"],v["relative_error"]])," | ")," |")
            end
            for (id,basis) in sort!(collect(get(row,"reference_basis",Dict()));by=first)
                println(io,"\n- `",id,"` ",basis)
            end
            println(io)
            for (id,status) in sort!(collect(row["gate"]);by=first)
                reason=get(row["gate_reasons"],id,"")
                println(io,"- ",id," **",status ? "PASS" : "FAIL","**",isempty(reason) ? "" : " · "*reason)
            end
            nominal=row["nominal"]
            if nominal["status"]=="computed"
                println(io,"\nApplicability **",get(nominal["model_applicability"],"status",STAGE5_UNKNOWN),"**")
                println(io,"\n| Registered screen | Nominal status | Support status | Worst nominal margin | Support margin span | Conservative margin | Basis for decision |")
                println(io,"| --- | --- | --- | ---: | ---: | ---: | --- |")
                for (id,v) in sort!(collect(row["constraint_envelope"]);by=first)
                    nominal_status=get(get(nominal["physical_constraints"],id,Dict()),"status",STAGE5_UNKNOWN)
                    println(io,"| ",join(stage5_display.([id,nominal_status,v["status"],get(v,"margin",STAGE5_UNKNOWN),v["support_margin_span"],
                        get(v,"margin_lower",STAGE5_UNKNOWN),v["reason"]])," | ")," |")
                end
                for (id,v) in sort!(collect(nominal["physical_constraints"]);by=first)
                    haskey(v,"screen_window") || continue
                    window=v["screen_window"]
                    println(io,"\n- ",id," scope ",window["start_s"],"–",window["end_s"]," s. ",window["basis"])
                end
                println(io,"\nShared normal magnetic balance **",nominal["magnetic_screen"]["status"],"**")
                haskey(nominal["magnetic_screen"],"reason") && println(io,"\n",nominal["magnetic_screen"]["reason"])
                for (i,result) in enumerate([nominal;row["variants"]])
                    screen=get(result,"magnetic_screen",Dict())
                    isempty(screen) && continue
                    println(io,"\n- ",i==1 ? "nominal" : "support_$(i-1)"," ",get(screen,"status",STAGE5_UNKNOWN),
                        ". ",join(["$k = $(stage5_display(screen[k]))" for k in
                        ("separatrix_radius_m","null_radius_m","wall_gap_m","reference_field_margin_T","barnes_beta_margin",
                         "normal_support_margin_Pa","unsupported_step_count","last_unsupported_time_s") if haskey(screen,k)],", "))
                end
            else
                println(io,"\nNominal failure ",nominal["reason"])
            end
            println(io)
            for (id,gap) in sort!(collect(row["constraint_model_gaps"]);by=first)
                status=get(get(row["constraint_envelope"],id,Dict()),"status",STAGE5_UNKNOWN)
                println(io,"- `",id,"` (",status,") · ",gap["missing_physics"]," Required validation ",gap["required_validation"],
                    " [Source](",gap["source"],")")
            end
            foreach(g->println(io,"- ",g),row["model_gaps"])
        end
    end
end

function stage5_matching_input(data,path)
    isfile(path) && Vector{UInt8}(codeunits(sprint(io->TOML.print(io,data;sorted=true))))==read(path)
end

# Archive receipts carry the full registry. Older receipts identify the
# applied process cards, but lack digests for non-built-in constraints.
function reuse_benchmark_trajectory(cfg,data,geometry,source,destination,cards,prior_index;existing=[])
    input,result=joinpath.(Ref(source),("input.toml","result.toml"))
    isfile(result) && stage5_matching_input(data,input) || return nothing
    archive=try
        saved=TOML.parsefile(result)
        (;saved,row=benchmark_result(cfg,geometry,saved))
    catch err
        err isa Union{TOML.ParserError,KeyError,ArgumentError} || rethrow()
        return nothing
    end
    (;saved,row)=archive
    row["status"]=="computed" || return nothing
    mounted=loaded_model_cards()
    if prior_index===nothing
        prior_index=Dict(c["card_id"]=>c["sha256"] for c in values(row["active_process_cards"]))
        # Legacy receipts lack the list of loaded constraint cards. Any
        # non-built-in constraint model must be checked by a fresh solve.
        all(c->!haskey(c,"model") || get(c,"model","") in STAGE5_BUILTIN_CONSTRAINTS,
            values(saved["semantic_reference"]["physical_constraints"])) || return nothing
        existing=filter(c->haskey(prior_index,c["id"]),cards)
        cards=filter(c->!haskey(prior_index,c["id"]),cards)
    end
    all(get(mounted,id,nothing)==digest for (id,digest) in prior_index) || return nothing
    isempty(affected_model_cards(cards,data["semantic"];existing)) || return nothing
    mkpath(destination)
    cp(input,joinpath(destination,"input.toml"))
    cp(result,joinpath(destination,"result.toml"))
    log=joinpath(source,"solver.log")
    isfile(log) && cp(log,joinpath(destination,"solver.log"))
    row["trajectory_origin"]="reused"
    row
end

function stage5_map(f,items)
    # Compile each solver entry at dispatch. Inferring the executable DAE
    # through both nested scheduling levels delays the first trajectory.
    dispatch(item)=Base.invokelatest(f,item)
    Threads.nthreads()>1 ? fetch.(map(item->Threads.@spawn(dispatch(item)),items)) : map(dispatch,items)
end

function validate_benchmark_case(cfg,directory;reuse=nothing,cards=[],existing=[],prior_index=nothing,
        context=copy(FusionConceptStage01.current_registry_context()))
    case=cfg["case"]
    println("Running ",case["name"]," in ",directory)
    function evaluate_case((i,scenario))
        name=i==1 ? "nominal" : "support_$(i-1)"
        destination=joinpath(directory,name)
        result=with_registry_context(Threads.nthreads()>1 ? copy(context) : context) do
            reuse===nothing && return run_benchmark(cfg,scenario,destination)
            data,geometry=plasma_benchmark_input(cfg,scenario)
            prior=joinpath(reuse,case["id"],name)
            reused=reuse_benchmark_trajectory(cfg,data,geometry,prior,destination,cards,prior_index;existing)
            reused===nothing || return reused
            run_benchmark(cfg,scenario,destination;prepared=(data,geometry))
        end
        i>1 && (result["scenario"]=scenario)
        result
    end
    support=cfg["sensitivity"]
    deltas=haskey(support,"scenarios") ? support["scenarios"] : [Dict(support["factor"]=>v) for v in support["values"]]
    scenarios=[merge(STAGE5_NOMINAL,d) for d in deltas]
    all(d->all(p->haskey(STAGE5_NOMINAL,first(p)) && last(p) isa Real && isfinite(last(p)),d),deltas) &&
        length(unique([STAGE5_NOMINAL;scenarios]))==length(scenarios)+1 || error("invalid finite sensitivity support")
    results=stage5_map(evaluate_case,collect(enumerate([STAGE5_NOMINAL;scenarios])))
    nominal,variants=first(results),results[2:end]
    rows=benchmark_comparisons(cfg,nominal,variants)
    constraints,unobserved=benchmark_constraints(cfg,[nominal;variants])
    gate,reasons=benchmark_gate(cfg,nominal,variants,rows,constraints,unobserved)
    println("  nominal ",nominal["status"],", conservation ",gate["conservation"],", agreement ",gate["external_agreement"])
    Dict{String,Any}("name"=>case["name"],"source"=>case["source"],"nominal"=>nominal,"variants"=>variants,
        "reference_basis"=>get(cfg,"reference_basis",Dict{String,String}()),
        "constraint_model_gaps"=>benchmark_constraint_model_gaps(case),
        "constraint_violations"=>sort!([id for (id,r) in constraints if r["status"] in ("not_met","outside_applicability")]),
        "model_gaps"=>[case["model_gaps"];["$id requires "*join(unobserved[id],", ") for id in sort!(collect(keys(unobserved)))]],
        "unobserved_gaps"=>unobserved,"constraint_envelope"=>constraints,
        "uncertainty_scope"=>support["scope"],"comparisons"=>rows,"gate"=>gate,"gate_reasons"=>reasons)
end

function write_stage5_summary(output,cases;registry=Dict{String,String}())
    conclusions=Dict(id=>all(row->row["gate"][id],cases)
        for id in ("reduced_model_device_certification","framework_stage6_readiness"))
    open(io->TOML.print(io,toml_safe(merge(conclusions,Dict("cases"=>cases,"model_library_cards"=>registry)));sorted=true),joinpath(output,"summary.toml"),"w")
    write_benchmark_table(joinpath(output,"summary.md"),cases,conclusions)
    println("Reduced-model device certification ",stage5_pass(conclusions["reduced_model_device_certification"]))
    println("Framework Stage 6 readiness ",stage5_pass(conclusions["framework_stage6_readiness"]),
        " · report ",joinpath(output,"summary.md"))
    conclusions["framework_stage6_readiness"] ? 0 : 1
end

function validate_stage5(args)
    usage="usage: julia --project=. scripts/validate_stage5.jl [new-output-directory] [--model-library DIR] [--reuse ARCHIVE]"
    paths=String[]
    options=Dict{String,String}()
    i=1
    while i<=length(args)
        arg=args[i]
        if startswith(arg,"--")
            arg in ("--model-library","--reuse") && i<length(args) && !haskey(options,arg) || error(usage)
            i+=1
            options[arg]=args[i]
        else
            push!(paths,arg)
        end
        i+=1
    end
    length(paths)<=1 || error(usage)
    context=RegistryContext()
    library=get(options,"--model-library",nothing)
    reuse=get(options,"--reuse",nothing)
    archive=reuse===nothing ? nothing : joinpath(reuse,"summary.toml")
    prior_index=archive!==nothing && isfile(archive) ?
        get(TOML.parsefile(archive),"model_library_cards",nothing) : nothing
    all_cards=with_registry_context(context) do
        library===nothing && return []
        println("Loading model library ",library)
        flush(stdout)
        Base.invokelatest(load_model_library!,library)
        Base.invokelatest(model_library_delta,library,Dict())
    end
    mounted=loaded_model_cards(context)
    same_card(c)=get(something(prior_index,Dict()),c["id"],nothing)==mounted[c["id"]]
    existing=filter(same_card,all_cards)
    cards=filter(!same_card,all_cards)
    parent=joinpath(STAGE5_ROOT,"runs")
    output=isempty(paths) ? mktempdir(mkpath(parent);prefix="stage5-",cleanup=false) : abspath(only(paths))
    isempty(paths) || mkdir(output)
    println("Stage 5.5 trajectories · ",Threads.nthreads()," Julia threads")
    flush(stdout)
    configs=TOML.parsefile.(filter(endswith(".toml"),sort!(readdir(joinpath(STAGE5_ROOT,"models","benchmarks");join=true))))
    length(configs)==3 || error("expected three tracked benchmark declarations")
    cases=stage5_map(configs) do cfg
        validate_benchmark_case(cfg,joinpath(output,cfg["case"]["id"]);reuse,cards,existing,prior_index,context)
    end
    write_stage5_summary(output,cases;registry=loaded_model_cards(context))

end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && exit(validate_stage5(ARGS))
