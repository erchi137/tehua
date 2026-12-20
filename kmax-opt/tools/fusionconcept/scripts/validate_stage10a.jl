isdefined(@__MODULE__,:stage7_reevaluate) || include("run_stage7_model_library.jl")
isdefined(@__MODULE__,:compile_oracle_draft) || include("compile_oracle_card.jl")

const STAGE10_ROOT=dirname(@__DIR__)
const STAGE10_FORMAL=joinpath(STAGE10_ROOT,"models","library")
const STAGE10_SHEAR_CONTEXT=("magnetic_shear","collisionality",ShearTransportOracle.TOROIDAL_CONTEXT...)

# Read the actual initial graph bindings for a frozen candidate, including
# optional host ports. Nothing in this operation changes the proposal/receipt.
function stage10_snapshot(p,compilation;state=nothing,context_ports=nothing)
    sig=FC.closure_request_signature(p,compilation)
    sig===nothing && return nothing
    candidate=compilation.candidate
    index=state===nothing ? nothing : FC.state_index(candidate)
    evaluation=state===nothing ? evaluate(candidate) : evaluate(candidate,zeros(index.differential_count),state,0.0)
    function observe(ref)
        kind,id=split(ref,':';limit=2)
        if kind=="parameter"
            par=compilation.model.parameters[id]
            return FC.card_toml_value(par.value)
        elseif kind=="store"
            storage=compilation.model.stores[id]
            initial=storage.initial_value
            state===nothing && return FC.card_toml_value(initial)
            operator=compilation.source_map["stores"][id]["state_operator"]
            block=only(filter(item->item.operator_id==operator,index.blocks))
            values=state[block.value_range]
            return FC.card_toml_value(initial isa Real ? only(values) : reshape(values,size(initial)))
        elseif kind=="process"
            op=candidate.operators[compilation.source_map["computed_processes"][id]["operator"]]
            return FC.card_toml_value(evaluation.operator_traces[op.id][op.root])
        end
        throw(ArgumentError("unsupported source kind $kind in frozen oracle snapshot"))
    end
    context=get(p,"available_context_ports",Dict())
    bindings=merge(p["inputs"],context_ports===nothing ? context : Dict(k=>context[k] for k in context_ports))
    (;sig,inputs=Dict{String,Any}(k=>observe(v) for (k,v) in bindings))
end

# Probe the declared shell stores, then reevaluate the graph so the gradient,
# gyroradius, collisionality and magnetic ports follow the same state.
# These are bounded design points for sampling, never solver receipts.
function stage10_profile_probes!(samples,id,p,compilation,states,context_ports,check_deadline)
    source=compilation.source_map["stores"]
    energies=("electron_energy","ion_energy")
    species=("deuterium","tritium")
    all(k->haskey(source,k),(energies...,species...)) || return
    blocks=FC.state_index(compilation.candidate).blocks
    locations=Dict(b.operator_id=>b.value_range for b in blocks)
    cells(k)=locations[source[k]["state_operator"]]
    n=length(cells(first(energies)))
    n>=2 && all(k->length(cells(k))==n,(energies...,species...)) || return
    radius=range(1.,-1.;length=n)
    # Select a sparse set of smooth density/temperature slopes and edge
    # contrast directions before observing any oracle responses.
    edge=ones(n); edge[end]=-1
    for (origin,state) in states
        for (density,tilt,heat,shape) in (
                (1.,.05,1.,-.1radius),(1.,-.05,1.,.1radius),
                (.9,0.,.8,.1radius),(1.2,0.,1.,.2radius),
                (1.,0.,1.,.4edge),(1.,0.,1.,-.15radius),
                (1.2,0.,2.,.5radius),(1.,0.,2.,.5edge))
            check_deadline()
            y=Float64.(state)
            scale=density.*(1 .+ tilt.*radius)
            for k in species
                y[cells(k)].*=scale
            end
            for k in energies
                y[cells(k)].*=scale.*heat.*(1 .+ shape)
            end
            all(b->all(b.lower_bound.<=y[b.value_range].<=b.upper_bound),blocks) || continue
            point=try
                stage10_snapshot(p,compilation;state=y,context_ports)
            catch err
                (err isa DomainError || (err isa SemanticAssemblyError && err.code=="closure_domain_exit")) || rethrow()
                @warn "profile probe outside the executable host domain" candidate=id anchor=origin density tilt heat shape exception=err
                continue
            end
            any(s->s["inputs"]==point.inputs,samples) && continue
            push!(samples,Dict("candidate"=>id,"state_origin"=>"profile_probe","anchor"=>origin,
                "inputs"=>point.inputs,"state"=>y))
        end
    end
end

function stage10_freeze(request,checkpoint,task;dynamic_sol=request.target==SOLFluidNeutralOracle.TARGET &&
        haskey(loaded_model_cards(),"oracle_sol_impurity_radiation"),previous=nothing,
        candidate_limit=length(request.candidates),accept_witness=(anchor,x,id)->true,l5_sampling=false,
        witness_for=nothing,check_deadline=()->nothing)
    row=model_request_record(request)
    samples=Dict{String,Any}[]
    shear=request.target==ShearTransportOracle.TARGET
    if previous===nothing && witness_for===nothing && (shear || dynamic_sol || l5_sampling)
        previous=stage7_checkpoint(checkpoint)
    end
    dynamic_sol && (row["sampling_profile"]="sol_dynamic_v2")
    class=nothing
    selected=String[]
    function signature_key(sig)
        normalized=Dict(k=>portable_oracle_port(v) for (k,v) in stage10_ports(sig))
        (;inputs=normalized,output=portable_oracle_port(sig["output"]))
    end
    candidates=l5_sampling ? Iterators.take(request.candidates,4candidate_limit) : request.candidates
    for id in candidates
        length(selected)>=candidate_limit && break
        check_deadline()
        witness=witness_for===nothing ? nothing : witness_for(id)
        receipt=nothing
        has_computed=if shear || dynamic_sol || l5_sampling
            receipt=witness===nothing ? previous.records[findfirst(==(id),previous.ids)] : witness.receipt
            any(s->s["status"]=="computed",get(receipt,"support",[]))
        else
            false
        end
        (dynamic_sol || l5_sampling) && !has_computed && continue
        proposal=witness===nothing ? nothing : witness.proposal
        host=nothing
        if proposal!==nothing
            check_deadline()
            host=try
                plasma_concept(proposal["concept"],task)
            catch err
                err isa FC.ConceptDeadlineExceeded && rethrow()
                err isa STAGE6_CANDIDATE_ERRORS || rethrow()
                nothing
            end
            host===nothing && continue
        end
        sem=host===nothing ? checkpoint_semantic_input(checkpoint,id,task) : host.data["semantic"]
        sem===nothing && continue
        slots=filter(p->FC.card_category(p)==request.target,FC.card_process_slots(sem))
        isempty(slots) && continue
        p=only(slots)
        compilation=host===nothing ? FC.compile_card_context(sem,id) : host.compilation
        compilation===nothing && continue
        sig=FC.closure_request_signature(p,compilation)
        sig===nothing && continue
        if shear && !l5_sampling
            all(k->haskey(get(sig,"available_context_ports",Dict()),k),STAGE10_SHEAR_CONTEXT) || continue
        elseif request.target==SOLFluidNeutralOracle.TARGET && !l5_sampling
            sig["inputs"]["ne"]["shape"]=="cells" || continue
        end
        key=signature_key(sig)
        class===nothing || key==class || continue
        context_ports=shear ? (l5_sampling ? filter(k->haskey(get(sig,"available_context_ports",Dict()),k),
            (STAGE10_SHEAR_CONTEXT...,"R_over_LT","R_over_Ln")) : STAGE10_SHEAR_CONTEXT) : nothing
        sample=stage10_snapshot(p,compilation;context_ports)
        accept_witness(isempty(samples) ? nothing : first(samples)["inputs"],sample.inputs,id) || continue
        any(s->s["inputs"]==sample.inputs,samples) && continue
        class=key
        previous_count=length(samples)
        push!(selected,id)
        push!(samples,Dict("candidate"=>id,"state_origin"=>"initial","inputs"=>sample.inputs))
        if has_computed
            check_deadline()
            if host===nothing
                proposal=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))
                host=plasma_concept(proposal["concept"],task)
            end
            compiled_supports=Dict{Float64,Any}()
            nominal=nothing
            radial_support=l5_sampling ? (1.0,) : task.radial_support
            for radial in radial_support
                replay_start=nothing
                accepted_window=false
                if l5_sampling
                    for (prior,support) in zip(get(receipt,"support_plan",[]),get(receipt,"support",[]))
                        if support["status"]=="computed" && prior["radial"]==radial &&
                                all(iszero,values(prior["error_sample"]))
                            replay_start=get(support,"solver_start",nothing)
                            replay_start===nothing && continue
                            defect=get(support,"relative_conservation_defect",nothing)
                            accepted_window=witness!==nothing && witness.same_library &&
                                finite_concept_value(defect) && 0<=defect<1e-6
                            break
                        end
                    end
                end
                result=try
                    FC.solve_concept_support(host.config,task,radial;prepared=host,compiled_supports,
                        nominal_state=nominal,replay_start,check_deadline,
                        revalidate_equilibrium_only=accepted_window)
                catch err
                    err isa FC.ConceptDeadlineExceeded && rethrow()
                    err isa STAGE6_CANDIDATE_ERRORS || rethrow()
                    nothing
                end
                result!==nothing && result.status in ("computed","equilibrium_revalidated") || continue
                radial==1.0 && (nominal=result.equilibrium_state)
                source=radial==1.0 ? host.compilation : last(compiled_supports[radial])
                point=stage10_snapshot(p,source;state=result.equilibrium_state,context_ports)
                any(s->s["inputs"]==point.inputs,samples) && continue
                point_row=Dict("candidate"=>id,"state_origin"=>"formal_equilibrium",
                    "radial_support"=>radial,"inputs"=>point.inputs)
                l5_sampling && (point_row["replayed_start"]=result.replayed_start)
                push!(samples,point_row)
            end
            if l5_sampling && shear && nominal!==nothing
                stage10_profile_probes!(samples,id,p,host.compilation,
                    (("initial",FC.initial_state(host.compilation.candidate)),("formal_equilibrium",nominal)),
                    context_ports,check_deadline)
            end
        end
        if dynamic_sol && !any(s->s["state_origin"]=="formal_equilibrium",view(samples,previous_count+1:length(samples)))
            resize!(samples,previous_count)
            pop!(selected)
            isempty(selected) && (class=nothing)
        end
    end
    if request.target==SOLFluidNeutralOracle.TARGET && !l5_sampling && !dynamic_sol && !isempty(samples)
        # Distinguish boundary density sensitivity from changes elsewhere
        # in the owning shell field. The oracle only uses the outer cell.
        for sample in copy(samples),factor in (0.88,1.13)
            x=deepcopy(sample["inputs"])
            x["ne"][end]*=factor
            x["ne"][1]*=1.5
            haskey(x,"sol_upstream_electron_density") && (x["sol_upstream_electron_density"]=last(x["ne"]))
            push!(samples,Dict("candidate"=>sample["candidate"],"state_origin"=>"density_probe","inputs"=>x))
        end
    end
    dynamic_sol && !any(s->s["state_origin"]=="formal_equilibrium",samples) &&
        throw(ArgumentError("dynamic SOL sampling requires a converged equilibrium from the source checkpoint"))
    row["sampling_cases"]=samples
    row
end

# A previously computed candidate that cannot even assemble with the
# draft would be blocked by Stage 7. Detect it before starting the more
# expensive benchmark campaign. Use a disposable library and registry.
function stage10_preview_card(request,data,checkpoint,task)
    card,metrics=compile_oracle_draft(request,data,STAGE10_FORMAL)
    req=stage10_request(request)
    previous=stage7_checkpoint(checkpoint)
    with_registry_context(copy(FC.current_registry_context())) do
        mktempdir() do sandbox
            library=joinpath(sandbox,"library")
            inbox=mkdir(joinpath(sandbox,"inbox"))
            cp(STAGE10_FORMAL,library)
            oracle_write(joinpath(inbox,card["id"]*".toml"),card)
            admission=replenish_model_library!([req],inbox,library)
            if admission["accepted_count"]!=1
                return merge(metrics,Dict("status"=>"rejected","reason"=>first(admission["attempts"])["reason"]))
            end
            load_model_library!(library)
            for id in unique(sample["candidate"] for sample in request["sampling_cases"])
                before=previous.records[findfirst(==(id),previous.ids)]
                any(s->s["status"]=="computed",get(before,"support",[])) || continue
                proposal=TOML.parsefile(discovery_checkpoint_file(checkpoint,id,"proposal.toml"))
                try
                    plasma_concept(proposal["concept"],task)
                catch err
                    err isa STAGE6_CANDIDATE_ERRORS || rethrow()
                    after=merge(Dict("id"=>id),stage65_failure(err,"assembly"))
                    comparison=stage7_comparison(before,after,[card["id"]])
                    return merge(metrics,Dict("status"=>"prospective_regression","candidate"=>id,
                        "reason"=>after["reason"],"comparison"=>comparison))
                end
            end
            merge(metrics,Dict("status"=>"assembly_passed"))
        end
    end
end

function stage10_dual_card_stage5(requests,inbox,output)
    with_registry_context(copy(FC.current_registry_context())) do
        mktempdir() do sandbox
            library=joinpath(sandbox,"library")
            cp(STAGE10_FORMAL,library)
            admission=replenish_model_library!(requests,inbox,library)
            admission["accepted_count"]==2 || return Dict("status"=>"isolated_admission_rejected")
            process=oracle_run_stage5(library,output)
            oracle_stage5_receipt(success(process),joinpath(output,"summary.toml"))
        end
    end
end

function stage10_preflight(output;existing=false)
    checkpoint=joinpath(output,"base")
    if !existing
        mkpath(output)
        # Two new independent factors plus the existing gyro-Bohm factor
        # require three radial trajectories and sixteen joint corners.
        # Reserve the normal window and the solver's existing warm-up per support.
        defaults=ConceptTask()
        supports=length(defaults.radial_support)+2*2^3
        steps=ceil(Int,defaults.duration_s/defaults.step_s)
        task=ConceptTask(require_engineering_bounds=true,max_step_attempts=supports*(steps+6))
        run_stage6_discovery(checkpoint;model_library=STAGE10_FORMAL,seeds=stage92_seed_profile("steady"),
            task,budget=28,generations=4,segment_limit=24,search_schedule="legacy",seed_workers=min(3,Threads.nthreads()),
            candidate_workers=min(3,Threads.nthreads()))
    end
    previous=stage7_checkpoint(checkpoint)
    length(previous.records)==24 || throw(ArgumentError("preflight needs exactly 24 completed baseline receipts"))
    task=discovery_concept_task(previous.mission)
    load_model_library!(STAGE10_FORMAL)
    requests=model_contract_requests(checkpoint)
    oracle_write(joinpath(output,"requests.toml"),Dict("requests"=>model_request_record.(requests)))
    staged=mkdir(joinpath(output,"staged_inbox"))
    staged_requests=ModelContractRequest[]
    statuses=Dict{String,Any}()
    for target in sort!(collect(keys(STAGE10_ORACLES)))
        directory=mkdir(joinpath(output,target))
        m=STAGE10_ORACLES[target]
        requested=filter(r->r.target==target && r.kind=="process_closure" && card_replaceable(r),requests)
        if isempty(requested)
            statuses[target]=Dict("status"=>"no_genuine_request","benchmark"=>m.self_benchmark())
            continue
        end
        request=stage10_freeze(only(requested),checkpoint,task)
        requestfile=oracle_write(joinpath(directory,"request_target.toml"),request)
        dataset=try
            generate_oracle_dataset(request)
        catch err
            err isa Union{ArgumentError,DomainError,DimensionMismatch,KeyError} || rethrow()
            statuses[target]=Dict("status"=>"sampling_rejected","reason"=>sprint(showerror,err),
                "benchmark"=>m.self_benchmark())
            continue
        end
        datafile=oracle_write(joinpath(directory,"truth_dataset.toml"),dataset)
        if dataset["status"]=="sampling_incomplete"
            statuses[target]=Dict("status"=>dataset["status"],"benchmark"=>dataset["benchmark"],
                "sampling_failure_count"=>length(dataset["sampling_failures"]),
                "computed_calibration_count"=>dataset["computed_calibration_count"],
                "computed_holdout_count"=>dataset["computed_holdout_count"])
            continue
        end
        compiled=joinpath(directory,"compiled")
        if dataset["status"]=="computed"
            trial=try
                stage10_preview_card(request,dataset,checkpoint,task)
            catch err
                err isa Union{ArgumentError,DomainError,DimensionMismatch,KeyError} || rethrow()
                Dict("status"=>"rejected","reason"=>sprint(showerror,err))
            end
            oracle_write(joinpath(directory,"preview.toml"),trial)
            if trial["status"]!="assembly_passed"
                statuses[target]=merge(trial,Dict("benchmark"=>dataset["benchmark"]))
                continue
            end
        end
        result=compile_oracle_main([requestfile,datafile,STAGE10_FORMAL,compiled])
        statuses[target]=TOML.parsefile(joinpath(compiled,"compile_report.toml"))
        statuses[target]["benchmark"]=dataset["benchmark"]
        if result==0
            drafts=filter(p->basename(p)!="compile_report.toml",readdir(compiled;join=true))
            cp(only(drafts),joinpath(staged,basename(only(drafts))))
            push!(staged_requests,stage10_request(request))
        end
    end
    stage10_finish_preflight(output,checkpoint,previous,staged,staged_requests,statuses)
end

function stage10_finish_preflight(output,checkpoint,previous,staged,staged_requests,statuses)
    report=Dict{String,Any}("oracles"=>statuses,"baseline_candidate_count"=>length(previous.records),
        "full_physics_verified_net_gain"=>false)
    receipt=joinpath(output,"acceptance.toml")
    report["status"]="incomplete"
    report["dual_card_stage5"]=Dict("status"=>"awaiting_two_validated_cards")
    report["accepted_count"]=0
    oracle_write(receipt,report)
    if length(staged_requests)==2
        report["dual_card_stage5"]=stage10_dual_card_stage5(staged_requests,staged,joinpath(output,"stage5-dual-card"))
        oracle_write(receipt,report)
    end
    if report["dual_card_stage5"]["status"]=="passed"
        round=run_stage7_model_library(checkpoint,staged,joinpath(output,"admission");
            base_library=STAGE10_FORMAL,reevaluation_workers=min(3,Threads.nthreads()))
        report["accepted_count"]=round.round["accepted_count"]
        if round.result!==nothing
            foreach(k->haskey(round.result,k) && (report[k]=round.result[k]),
                ("reevaluated_count","reused_count","computed_reevaluated_count","max_computed_conservation_defect",
                 "preexisting_hard_reject_unchanged_count","new_regression_to_unavailable_count","publication_accepted"))
            oracle_write(receipt,report)
            round.result["status"]=="complete" && stage10_resume_preflight!(report,output,previous)
        end
    end
    oracle_write(receipt,report)
    report["status"]=="passed" ? 0 : 1
end

function stage10_resume_preflight!(report,output,previous)
    report["dual_card_stage5"]["status"]=="passed" && report["publication_accepted"]===true &&
        report["accepted_count"]==2 && report["new_regression_to_unavailable_count"]==0 ||
        throw(ArgumentError("card reuse requires the passed dual-card and publication receipts"))
    library=joinpath(output,"admission","library")
    overlay=joinpath(output,"admission","reevaluated")
    added=Set(c["id"] for c in model_library_delta(library,previous.models))
    resumed=run_stage6_discovery(overlay;resume=true,model_library=library,segment_limit=4,
        candidate_workers=min(3,Threads.nthreads()),reuse_process_cards=added)
    report["resumed_candidate_count"]=length(resumed["candidate_lineage"])
    rows=stage7_checkpoint(overlay).records
    added_rows=collect(Iterators.drop(rows,length(previous.records)))
    computed_rows=filter(row->any(s->s["status"]=="computed",get(row,"support",[])),added_rows)
    active=Set(card for row in computed_rows for card in get(row,"active_model_cards",[]))
    sampled=Set{String}()
    for row in computed_rows,scenario in get(row,"support_plan",[])
        scenario["status"]=="computed" && union!(sampled,keys(scenario["error_sample"]))
    end
    support=[s["relative_conservation_defect"] for row in rows for s in get(row,"support",[]) if s["status"]=="computed"]
    report["cards_active_after_resume"]=sort!(collect(intersect(added,active)))
    report["cards_sampled_after_resume"]=sort!(collect(intersect(added,sampled)))
    report["max_resumed_conservation_defect"]=isempty(support) ? "unavailable" : maximum(support)
    if length(rows)==28 && length(added)==2 && added⊆active && added⊆sampled &&
            !isempty(support) && all(r->r isa Real && !(r isa Bool) && isfinite(r) && 0<=r<1e-6,support)
        report["status"]="passed"
    end
    nothing
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS) in (1,2) && (length(ARGS)==1 || ARGS[2]=="--existing-base") ||
        error("usage: validate_stage10a.jl NEW_OUTPUT [--existing-base]")
    root=abspath(ARGS[1])
    startswith(basename(root),"stage10a-") ||
        error("Stage 10A preflight output must use the stage10a- prefix")
    exit(stage10_preflight(root;existing=length(ARGS)==2))
end
