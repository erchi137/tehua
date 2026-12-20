# Prepare and audit a bounded two-terminal series-load example on the ordinary
# semantic model. Run the written inputs with scripts/run.jl at the model's dt.
using FusionConceptStage01, SHA, TOML
const F = FusionConceptStage01
include("law_semantic_component_assembly.jl")
include("law_semantic_component_signal_edits.jl")

function validate_series_resistor(out)
    repo = dirname(@__DIR__)
    parent = TOML.parsefile(joinpath(repo,"models/baseline/enclosure.toml"))
    spec = TOML.parsefile(joinpath(repo,"models/law_core/series_resistor_component.toml"))
    parent["semantic"]["component_catalog"] = spec["semantic"]["component_catalog"]
    function options(raw,id)
        semantic_component_assembly_choices(F.lower_semantic_model(raw),raw,id,Set(),Set())
    end
    choices, rejected = options(parent,"installed_resistor")
    isempty(rejected) || error(repr(rejected))
    by_contact = Dict(x.component["thermal_contact"]=>x for x in choices)
    @assert length(choices)==2 && Set(keys(by_contact))==Set(["thermal","converter_buffer"])
    @assert by_contact["thermal"].physical_choice != by_contact["converter_buffer"].physical_choice
    @assert all(x->x.port=="install_series_resistor",choices)
    installed = by_contact["thermal"].child
    inverse, failures = options(installed,"removed_resistor")
    isempty(failures) || error(repr(failures))
    @assert length(inverse)==2
    removal = only(filter(x->x.port=="remove_series_resistor",inverse))
    rewire = only(filter(x->x.port=="rewire_series_resistor",inverse))
    @assert rewire.child_structure==by_contact["converter_buffer"].child_structure
    @assert removal.child_structure==F.IR.structural_identity(F.lower_semantic_model(parent).candidate)
    @assert installed["semantic"]["physical_task"]==parent["semantic"]["physical_task"]
    @assert installed["semantic"]["boundaries"]==parent["semantic"]["boundaries"]
    @assert installed["semantic"]["stores"]==parent["semantic"]["stores"]
    for (label, edit!) in [
            ("negative resistance",d->(d["resistance_ohm"]=-1.0)),
            ("wrong winding energy",d->(d["windings"][1]["magnetic_energy_store"]="field_energy")),
            ("wrong current quadrature",d->(d["windings"][1]["interval_current_process"]="field_current")),
            ("wrong thermal contact",d->(d["thermal_contacts"]=["reserve"]))]
        bad = deepcopy(parent)
        edit!(only(bad["semantic"]["component_catalog"]))
        impossible, reasons = options(bad,"rejected_resistor")
        isempty(impossible) && !isempty(reasons) || error("negative should reject $label")
    end
    # Each is a valid typed parent. A hidden AST multiplier changes the
    # winding identity, and the conservative SI-only matcher declines prefixes.
    for (group,id,node) in (("computed_processes","interval_coil_current","increment"),
            ("computed_processes","coil_energy_formula","square"),
            ("conserved_processes","coil_dynamics","root"),
            ("conserved_processes","coil_ohmic_heat","root"))
        bad = deepcopy(parent)
        component_named(bad["semantic"][group],id)["expression"]["nodes"][node]["factor"]=2.0
        impossible,reasons=options(bad,"scaled_expression")
        isempty(impossible) && !isempty(reasons) || error("hidden factor on $id.$node admitted")
    end
    for (group,id,unit,ratio) in (("stores","coil_current","kA",1e-3),
            ("stores","coil_energy","kJ",1e-3),("parameters","coil_inductance","mH",1e3))
        bad = deepcopy(parent)
        row = component_named(bad["semantic"][group],id)
        row["unit"]=unit
        for key in ("initial_value","reference_scale","initial_rate_guess","value")
            haskey(row,key) && (row[key]*=ratio)
        end
        impossible,reasons=options(bad,"scaled_unit")
        isempty(impossible) && !isempty(reasons) || error("unsupported winding port $unit admitted")
    end
    mkpath(out)
    for (name,value) in [("parent",parent),("contact_thermal",installed),
            ("contact_buffer",by_contact["converter_buffer"].child),("removed",removal.child),
            ("receipt",by_contact["thermal"].component)]
        path = joinpath(out,name*".toml")
        ispath(path) && error("refusing to overwrite $path")
        open(io->TOML.print(io,value),path,"w")
    end
    println("Two installations, direct rewiring, stock limit, exact inverse and eleven negative cases passed.")
end

function audit_series_resistor(out)
    receipt = TOML.parsefile(joinpath(out,"receipt.toml"))
    state, midpoint, magnetic = (receipt[k] for k in ("winding_current","interval_current","magnetic_inventory"))
    id, r = receipt["instance_id"],receipt["resistance_ohm"]
    input = TOML.parsefile(joinpath(out,"parent.toml"))["semantic"]
    store_id(id) = component_named(input["stores"],id)
    coef(id) = component_named(input["parameters"],id)["value"]
    l = coef(receipt["self_inductance"])
    original = component_named(input["conserved_processes"],receipt["original_joule_process"])
    old_r = coef(only(filter(x->startswith(x,"parameter:"),collect(values(original["inputs"]))))[11:end])
    totals = Dict{String,Any}()
    close(x,y) = isapprox(x,y;atol=2e-8,rtol=1e-8)
    for (case,contact) in (("parent",nothing),("contact_thermal","thermal"),("contact_buffer","converter_buffer"))
        result = TOML.parsefile(joinpath(out,case*"-solve","result.toml"))
        traj = result["implicit_trajectory"]
        @assert length(traj)==2
        idx = only(result["states"]["semantic_state_"*state]["indices"])
        elapsed, prior_i, joules, volts = 0.0,store_id(state)["initial_value"],0.0,Float64[]
        for row in traj
            traces = row["operator_traces"]
            value(op) = traces[op]["root"]
            now, i = row["time_s"],row["y"][idx]
            dt = now - elapsed
            measured = value("semantic_computed_"*midpoint)
            @assert close(measured,(i+prior_i)/2)
            @assert close(value("semantic_model_"*original["id"]),old_r*measured^2)
            all_coil_power = sum(v["root"] for (name,v) in traces if
                startswith(name,"semantic_contribution_") && endswith(name,"_"*magnetic))
            @assert close(l*(i^2-prior_i^2)/2,dt*all_coil_power)
            if !isnothing(contact)
                voltage = traces["semantic_model_"*id*"_winding_drop"]["voltage"]
                drop_rate = value("semantic_contribution_"*id*"_winding_drop_"*state)
                extracted = value("semantic_contribution_"*id*"_joule_heat_"*magnetic)
                received = value("semantic_contribution_"*id*"_joule_heat_"*contact)
                @assert close(voltage,measured*r) && close(drop_rate,-voltage/l)
                @assert close(extracted,-measured*voltage) && close(received,-extracted)
                @assert received>0
                joules += dt*received
                push!(volts,voltage)
            end
            prior_i,elapsed = i,now
        end
        ref = result["semantic_reference"]; energy = ref["system_energy"]
        @assert energy["status"]=="computed" && close(energy["balance_defect_J"],0)
        totals[case] = Dict("final_current_A"=>prior_i,"heat_to_contact_J"=>joules,
            "final_thermal_J"=>result["states"]["semantic_state_thermal"]["value"],
            "final_converter_buffer_J"=>result["states"]["semantic_state_converter_buffer"]["value"],
            "interval_drop_V"=>volts,"energy_defect_J"=>energy["balance_defect_J"],
            "initial_inventory_J"=>energy["initial_inventory_J"],"external_input_J"=>energy["external_input_J"],
            "finite_window_s"=>elapsed,"status"=>ref["result_status"])
    end
    @assert totals["contact_thermal"]["final_current_A"] < totals["parent"]["final_current_A"]
    @assert totals["contact_buffer"]["final_converter_buffer_J"] > totals["contact_thermal"]["final_converter_buffer_J"]
    @assert totals["contact_thermal"]["final_thermal_J"] > totals["contact_buffer"]["final_thermal_J"]
    for key in ("initial_inventory_J","external_input_J")
        @assert all(close(row[key],totals["parent"][key]) for row in values(totals))
    end
    path = joinpath(out,"physical-audit.toml")
    open(io->TOML.print(io,totals),path,"w")
    TOML.print(stdout,totals)
end

function audit_series_resistor_identity(out)
    raw=TOML.parsefile(joinpath(out,"parent.toml"))
    decl=only(raw["semantic"]["component_catalog"])
    renamed=deepcopy(decl);renamed["id"]="same_physical_resistor"
    changed=deepcopy(decl);changed["id"]="different_resistance";changed["resistance_ohm"]*=2
    append!(raw["semantic"]["component_catalog"],[renamed,changed])
    options,rejected=semantic_component_assembly_choices(F.lower_semantic_model(raw),raw,"identity",Set(),Set())
    isempty(rejected) || error(repr(rejected))
    keys_by_pair=Dict((o.process,o.component["thermal_contact"])=>o.physical_choice for o in options)
    @assert length(keys_by_pair)==6
    for contact in decl["thermal_contacts"]
        @assert keys_by_pair[(decl["id"],contact)]==keys_by_pair[(renamed["id"],contact)]
        @assert keys_by_pair[(decl["id"],contact)]!=keys_by_pair[(changed["id"],contact)]
    end
    @assert length(unique(values(keys_by_pair)))==4
    option=first(options)
    edited=deepcopy(option.child)
    sem=edited["semantic"]; instance=only(sem["component_instances"])
    @assert length(series_resistor_identity(sem,instance).names)==4
    heat=component_named(sem["conserved_processes"],instance["instance_id"]*"_joule_heat")
    heat["expression"]["nodes"]["power"]["factor"]=0.5
    @assert isnothing(series_resistor_identity(sem,instance))
    divergent=component_physical_key(edited,F.IR.structural_identity(F.lower_semantic_model(edited).candidate))
    @assert divergent!=option.physical_choice
    results=Dict("distinct_physical_choices"=>4,"catalog_contact_pairs"=>6,"changed_physics_key"=>divergent,
        "key_by_contact"=>[Dict("catalog"=>p,"contact"=>s,"key"=>k) for ((p,s),k) in sort(collect(keys_by_pair))])
    open(io->TOML.print(io,results),joinpath(out,"identity-audit.toml"),"w")
    println("Two catalogue labels shared keys; both contacts, both resistance levels and the altered Joule equation remained distinct.")
end

if length(ARGS)==1
    validate_series_resistor(only(ARGS))
elseif length(ARGS)==2 && first(ARGS)=="--audit"
    audit_series_resistor(last(ARGS))
elseif length(ARGS)==2 && first(ARGS)=="--identity"
    audit_series_resistor_identity(last(ARGS))
else
    error("usage: validate_series_resistor_component.jl [--audit|--identity] OUTPUT_DIR")
end
