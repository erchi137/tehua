# A declared initial transient remains in every integrated ledger. Only
# the suffix after its last boundary has a repeated-state target.
function first_observed_cycle(task)
    n=get(task,"preheat_cycles",0)
    n isa Integer && !(n isa Bool) && 0<=n<=task["cycles"]-2 ||
        throw(ArgumentError("preheat requires two further measured cycles"))
    n>0 && !iszero(first(task["phase_edges_s"])) &&
        throw(ArgumentError("preheat must start at zero"))
    n+1
end

"""Locate all four phase boundaries on the accepted trajectory. No interpolation."""
function cycle_sample_grid(task,times)
    task isa AbstractDict || throw(ArgumentError("cycle_evaluation must be a table"))
    count=get(task,"cycles",nothing);count isa Integer && !(count isa Bool) && count>=2 || throw(ArgumentError("at least two cycles must be declared"))
    edges=Float64.(get(task,"phase_edges_s",Float64[]));names=get(task,"phase_names",String[])
    length(edges)==5 && names==["preparation","operation","recovery","reset"] || throw(ArgumentError("four ordered cycle phases are required"))
    all(isfinite,edges) && all(diff(edges).>0) || throw(ArgumentError("phase edges must strictly increase"))
    length(times)>=2 || throw(ArgumentError("actual cycle samples are missing"))
    period=edges[end]-edges[1]
    all(diff(times).>0) || throw(ArgumentError("cycle sample times must increase"))
    function locate(t)
        found=findall(x->abs(x-t)<=min(1e-9*max(abs(t),1.0),1e-9*period),times)
        length(found)==1 || throw(ArgumentError("phase boundary $t is not an accepted trajectory sample"))
        only(found)
    end
    indexes=[[locate(t+k*period) for t in edges] for k in 0:count-1]
    indexes[end][end]==length(times) && indexes[1][1]==1 || throw(ArgumentError("cycle task must cover the entire saved window"))
    (;count,names,edges,period,indexes)
end

"""Assess an actual multi-cycle trajectory through one shared cycle core.

`boundary_interval` must rebuild the actual energy-boundary ledger and its
useful-output classification for the supplied accepted samples. `traces`
lists actual operator/root pairs whose outputs must repeat. No finite window
is promoted to a cycle without both callbacks and the complete state/rate
evidence for the declared preparation, operation, recovery and reset phases.
"""
function system_cycle_assessment(task,samples,energy,traces,boundary_interval;initial_rate_known::Bool=true,
        inventory_delta=nothing)
    result=Dict{String,Any}("status"=>"unknown","net_output_by_cycle_J"=>"unknown")
    task===nothing && return result
    try
        initial_rate_known || throw(ArgumentError("initial evaluation rate provenance is unknown"))
        task isa AbstractDict || throw(ArgumentError("cycle_evaluation must be a table"))
        get(energy,"status","")=="computed" || throw(ArgumentError("complete declared system energy account is required"))
        get(get(energy,"useful_boundary",Dict()),"status","")=="computed" || throw(ArgumentError("explicit useful and loss boundary uses are required"))
        times=Float64[s.time for s in samples]
        (;count,names,edges,period,indexes)=cycle_sample_grid(task,times)
        signature(index)=(index.unknown_count,index.differential_count,
            [(b.operator_id,b.role,b.value_range,b.rate_range,b.unit,b.rate_conversion,b.reference_scale) for b in index.blocks])
        actual_signature=signature(first(samples).state_index)
        all(s->signature(s.state_index)==actual_signature && s.candidate_id==first(samples).candidate_id &&
            all(isfinite,s.y) && all(isfinite,s.ydot) && isfinite(s.time),samples) || throw(ArgumentError("cycle samples omit or reorder actual state or rate values"))
        index=first(samples).state_index
        value_units=zeros(Float64,index.unknown_count)
        scales=similar(value_units)
        rate_units=zeros(Float64,index.differential_count)
        rate_scales=similar(rate_units)
        for block in index.blocks
            unit=parse_si_unit(block.unit).scale
            value_units[block.value_range].=unit
            scales[block.value_range].=block.reference_scale.*unit
            block.rate_range===nothing && continue
            rate_units[block.rate_range].=unit/block.rate_conversion
            rate_scales[block.rate_range].=scales[block.value_range]./period
        end
        all(x->isfinite(x)&&x>0,[scales;rate_scales;rate_units]) ||
            throw(ArgumentError("cycle state and rate scales must be finite and positive"))
        value_defect(a,b)=maximum(abs.((a.y.-b.y).*value_units./scales);init=0.0)
        function rate_defect(a,b)
            a_si=a.ydot.*rate_units
            b_si=b.ydot.*rate_units
            maximum(abs.(a_si.-b_si)./max.(abs.(a_si),rate_scales,1e-300);init=0.0)
        end
        tolerance=Float64(get(task,"reset_tolerance",1e-3));isfinite(tolerance) && 0<tolerance<=1e-2 || throw(ArgumentError("reset tolerance is invalid"))
        start=first_observed_cycle(task)
        reference=samples[indexes[start][1]];defects=Float64[]
        for idx in [indexes[start][1];[i[end] for i in indexes[start:end]]]
            sample=samples[idx]
            push!(defects,value_defect(reference,sample),rate_defect(reference,sample))
        end
        first_range=indexes[start][1]:indexes[start][end]
        for cycleindex in start+1:count
            current_range=indexes[cycleindex][1]:indexes[cycleindex][end]
            length(current_range)==length(first_range) || throw(ArgumentError("cycles have different accepted time discretizations"))
            for (ia,ib) in zip(first_range,current_range)
                a=samples[ia];b=samples[ib]
                abs((b.time-a.time)-(cycleindex-start)*period)<=min(1e-9*max(abs(b.time),1.0),1e-9*period) || throw(ArgumentError("cycles have different accepted step times"))
                push!(defects,value_defect(a,b),rate_defect(a,b))
                for observed in traces
                    operator,root=observed
                    unit=length(observed)==3 ? observed[3] : 1.0
                    x=a.operator_traces[operator][root];y=b.operator_traces[operator][root]
                    xx=unit.*(x isa Real ? [Float64(x)] : Float64.(vec(x)))
                    yy=unit.*(y isa Real ? [Float64(y)] : Float64.(vec(y)))
                    length(xx)==length(yy) && all(isfinite,xx) && all(isfinite,yy) || throw(ArgumentError("invalid repeated process trace"))
                    push!(defects,maximum(abs.(xx.-yy)./max.(abs.(xx),abs.(yy),1e-12);init=0.0))
                end
            end
        end
        maximum(defects;init=0.0)<=tolerance || return Dict{String,Any}("status"=>"not_met",
            "reason"=>"states, rates or phase process traces did not repeat","maximum_scaled_reset_defect"=>maximum(defects),
            "net_output_by_cycle_J"=>"unknown")
        inventory_delta===nothing && throw(ArgumentError("cycle inventory endpoints lack provenance"))
        net=Float64[];phase_reports=Any[];inventory_reports=Any[]
        worst_inventory_defect=0.0
        for (k,ind) in enumerate(indexes)
            ledger,useful=boundary_interval(samples[ind[1]:ind[end]])
            get(ledger,"status","")=="computed" && get(useful,"status","")=="computed" || throw(ArgumentError("cycle boundary ledger is incomplete"))
            changes=inventory_delta(ind[1],ind[end])
            !isempty(changes) && all(isfinite,values(changes)) ||
                throw(ArgumentError("cycle inventory measurements are incomplete"))
            throughput=sum(get(r,"energy_input_J",0.0)+get(r,"energy_output_J",0.0)
                for r in values(ledger["boundaries"]);init=0.0)
            drift=sum(abs,values(changes))
            depletion=sum(d->max(0.0,-d),values(changes))
            push!(net,Float64(useful["finite_window_useful_net_J"])-depletion)
            scaled=drift/max(throughput,abs(net[end]),floatmin(Float64))
            k>=start && (worst_inventory_defect=max(worst_inventory_defect,scaled))
            push!(inventory_reports,Dict("cycle"=>k,"group_delta_J"=>changes,
                "depletion_J"=>depletion,"boundary_throughput_J"=>throughput,
                "scaled_inventory_reset_defect"=>scaled))
            for phase in 1:4
                phaseledger,_=boundary_interval(samples[ind[phase]:ind[phase+1]])
                get(phaseledger,"status","")=="computed" || throw(ArgumentError("phase boundary ledger is incomplete"))
                activity=sum(get(r,"energy_input_J",0.0)+get(r,"energy_output_J",0.0) for r in values(phaseledger["boundaries"]);init=0.0)
                movement=value_defect(samples[ind[phase+1]],samples[ind[phase]])
                (activity>0 || movement>tolerance) || throw(ArgumentError("phase $(names[phase]) has no observed boundary activity or state change"))
                push!(phase_reports,Dict("cycle"=>k,"phase"=>String(names[phase]),"boundary_activity_J"=>activity,"scaled_state_change"=>movement))
            end
        end
        inventory_closed=worst_inventory_defect<=tolerance
        merge!(result,Dict{String,Any}("status"=>(inventory_closed ? "computed" : "not_met"),"period_s"=>period,"cycles"=>count,
            "maximum_scaled_reset_defect"=>maximum(defects;init=0.0),
            "first_observed_cycle"=>start,"startup_net_J"=>sum(net[1:start-1]),
            "maximum_scaled_inventory_reset_defect"=>worst_inventory_defect,
            "reason"=>(inventory_closed ? "actual inventory and trajectory reset verified" : "inventory drift exceeds the cycle throughput tolerance"),
            "full_net_output_by_cycle_J"=>net,"net_output_by_cycle_J"=>net[start:end],
            "startup_net_output_by_cycle_J"=>net[1:start-1],"phases"=>phase_reports,"inventory_by_cycle"=>inventory_reports,
            "scope"=>"declared modeled boundary; every assembled state, rate and declared process trace checked; no hardware claim"))
    catch err
        (is_physical_input_error(err) || err isa KeyError) || rethrow()
        result["status"]="incomplete";result["reason"]=sprint(showerror,err)
    end
    result
end
"""Distinguish a finite-window task from one that actually requests a cycle."""
function system_cycle_requirement(task::AbstractDict)
    flag=get(task,"cycle_required",nothing)
    haskey(task,"cycle_required") && !(flag isa Bool) && return :invalid
    specs=get(task,"objectives",Any[])
    objective_requires_cycle=specs isa AbstractVector && any(spec->spec isa AbstractDict &&
        get(spec,"required",false)===true && get(spec,"metric","")=="cycle_net",specs)
    requested=haskey(task,"cycle_evaluation") || objective_requires_cycle
    flag===false && requested && return :conflict
    (flag===true || requested) ? :required : :not_requested
end

