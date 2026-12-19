"""Apply the common cycle core to semantic processes and boundary ledgers."""
function semantic_cycle_assessment(compilation::SemanticCompilation,samples,energy;initial_rate_known::Bool=true,step_method=:backward_euler)
    task=get(compilation.model.physical_task,"cycle_evaluation",nothing)
    if task!==nothing && get(get(energy,"contribution_requirements",Dict()),"status","")!="computed"
        return Dict{String,Any}("status"=>"incomplete","reason"=>"required component contributions are incomplete","net_output_by_cycle_J"=>"unknown")
    end
    traces=Tuple{String,String,Float64}[]
    entries=[(entry,"model_operator") for entry in values(compilation.source_map["processes"])]
    append!(entries,[(entry,"operator") for entry in values(compilation.source_map["computed_processes"])])
    for (entry,key) in entries
        id=String(entry[key]);root=compilation.candidate.operators[id].root
        root===nothing && return Dict{String,Any}("status"=>"incomplete","reason"=>"cycle process has no actual trace root","net_output_by_cycle_J"=>"unknown")
        unit=parse_si_unit(compilation.candidate.operators[id].ast[root].unit)
        push!(traces,(id,String(root),unit.scale))
    end
    function interval(segment)
        ledger=semantic_boundary_ledger(compilation,segment;step_method)
        ledger,semantic_useful_boundary_summary(compilation,ledger)
    end
    function inventory_delta(i,j)
        contract=compilation.model.physical_task["system_energy_contract"]
        initial=semantic_initial_inventory_snapshot(compilation,samples[i])
        final=semantic_initial_inventory_snapshot(compilation,samples[j])
        start_energy,end_energy=initial["energy_J"],final["energy_J"]
        start_coordinates=get(initial,"shifted_energy_coordinates_J",Dict())
        end_coordinates=get(final,"shifted_energy_coordinates_J",Dict())
        groups=_sem_energy_ownership_groups(compilation.model,contract,sort!(collect(keys(start_energy)))).groups
        changes=Dict{String,Float64}()
        for (id,group) in groups
            delta=haskey(start_coordinates,id) ? end_coordinates[id]-start_coordinates[id] : end_energy[id]-start_energy[id]
            changes[group]=get(changes,group,0.0)+delta
        end
        changes
    end
    system_cycle_assessment(task,samples,energy,traces,interval;initial_rate_known,inventory_delta)
end
