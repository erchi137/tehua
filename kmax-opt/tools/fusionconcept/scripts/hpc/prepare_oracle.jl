isdefined(@__MODULE__,:stage10_freeze) || include("../validate_stage10a.jl")

function sol_witness_in_window(anchor,x)
    all(k->finite_concept_value(x[k]) && x[k]>0,("power","parallel_area")) || return false
    anchor===nothing || (all(k->0.25<=x[k]/anchor[k]<=4.0,("power","parallel_area")) &&
        all(k->x[k]==anchor[k],("T","L")))
end

function campaign_oracle_attempt(raw,library,checkpoint,dir,mode)
    ids=unique(String[s["candidate"] for s in raw["sampling_cases"]])
    request=oracle_write(joinpath(dir,"request_target.toml"),merge(raw,Dict("affected_candidates"=>ids,"frequency"=>length(ids))))
    dataset=oracle_write(joinpath(dir,"truth_dataset.toml"),generate_oracle_dataset(raw))
    compiled=joinpath(dir,"compiled")
    compile_oracle_main([request,dataset,library,compiled,checkpoint])
    path=joinpath(compiled,"compile_report.toml")
    result=TOML.parsefile(path)
    result["witness_selection_mode"]=mode
    result["selected_witness_ids"]=ids
    if haskey(raw,"considered_sol_witnesses")
        result["eligible_witness_count"]=raw["eligible_witness_count"]
        result["considered_sol_witnesses"]=raw["considered_sol_witnesses"]
        result["holdout_bvp_steps"]=oracle_steps(SOLFluidNeutralOracle,true)
    end
    oracle_write(path,result)
    (;compiled,result)
end

function prepare_campaign_oracle(checkpoint,library,target,output;candidate_limit=3)
    1<=candidate_limit<=3 || throw(ArgumentError("prospective sampling is bounded to three source candidates"))
    mkdir(output)
    receipt=joinpath(output,"compile_report.toml")
    try
        raw=with_registry_context(RegistryContext()) do
            mount=load_model_library!(library)
            checkpoint_data=stage7_checkpoint(checkpoint)
            checkpoint_data.fingerprint==mount.fingerprint ||
                throw(ArgumentError("the active library does not match the source checkpoint"))
            requests=model_contract_requests(checkpoint;cache=FC.ModelContractRequestCache())
            matching=filter(r->r.target==target && r.details["replenishment_tier"]=="oracle_backed",requests)
            isempty(matching) && throw(ArgumentError("no active oracle-backed demand for $target"))
            request=only(matching)
            eligible=Set(request.candidates)
            witnesses=filter(checkpoint_data.records) do row
                row["id"] in eligible && row["bucket"]!="hard_reject" &&
                    any(s->s["status"]=="computed",get(row,"support",[]))
            end
            frontier=Set([checkpoint_data.summary["frontier_A"];checkpoint_data.summary["frontier_B"]])
            sol=target==SOLFluidNeutralOracle.TARGET
            function priority(r)
                q=stage10c_metric(r,"Q_sci_lower")
                burning=sol && get(r,"burn_eligible",false) && finite_concept_value(q)
                (r["id"] in frontier ? 0 : burning ? 1 : 2,burning ? -q : 0.0,-r["index"])
            end
            sort!(witnesses;by=priority)
            ids=[r["id"] for r in (sol ? witnesses : first(witnesses,min(length(witnesses),candidate_limit)))]
            isempty(ids) && throw(ArgumentError("oracle request has no computed witnesses"))
            selected=ModelContractRequest(request.kind,request.target,ids,request.details)
            task=discovery_concept_task(checkpoint_data.mission)
            observations=Dict{String,Any}[]
            function accept(anchor,x,id)
                sol || return true
                inside=sol_witness_in_window(anchor,x)
                push!(observations,Dict("id"=>id,"nominal_power_W"=>x["power"],
                    "parallel_area_m2"=>x["parallel_area"],"in_window"=>inside))
                inside
            end
            frozen=with_shell_geometry_cache() do
                stage10_freeze(selected,checkpoint,task;previous=checkpoint_data,candidate_limit,accept_witness=accept)
            end
            if sol
                frozen["considered_sol_witnesses"]=observations
                frozen["eligible_witness_count"]=length(witnesses)
            end
            frozen
        end
        sol=target==SOLFluidNeutralOracle.TARGET
        (;compiled,result)=campaign_oracle_attempt(raw,library,checkpoint,output,sol ? "clustered" : "priority")
        ids=result["selected_witness_ids"]
        if sol && length(ids)>1 && get(result,"failure_stage","")=="surrogate_envelope"
            first_attempt=Dict(k=>result[k] for k in ("selected_witness_ids","measured_envelope","reason"))
            samples=filter(s->s["candidate"]==first(ids),raw["sampling_cases"])
            retry=merge(raw,Dict("sampling_cases"=>samples))
            (;compiled,result)=campaign_oracle_attempt(retry,library,checkpoint,
                mkdir(joinpath(output,"single-anchor-retry")),"single_anchor_fallback")
            result["clustered_attempt"]=first_attempt
        end
        oracle_write(receipt,result)
        if result["status"]=="validated"
            stage=mkdir(joinpath(output,"staged"))
            file=result["card_id"]*".toml"
            cp(joinpath(compiled,file),joinpath(stage,file))
        end
        result
    catch err
        err isa Union{ArgumentError,DomainError,DimensionMismatch,KeyError} || rethrow()
        result=Dict("status"=>"rejected","target"=>target,"reason"=>sprint(showerror,err))
        oracle_write(receipt,result)
        result
    end
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==4 || error("usage: prepare_oracle.jl CHECKPOINT ACTIVE_LIBRARY TARGET NEW_OUTPUT")
    report=prepare_campaign_oracle(abspath(ARGS[1]),abspath(ARGS[2]),ARGS[3],abspath(ARGS[4]))
    TOML.print(stdout,Dict("status"=>report["status"],"target"=>report["target"]);sorted=true)
    exit(report["status"]=="validated" ? 0 : 1)
end
