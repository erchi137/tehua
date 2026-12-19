const L5_FULL_OBJECTIVES = ("Q_eng_lower", "net_electric_W", "TBR_lower", "worst_FEA_margin",
    "worst_magnet_margin", "target_heat_flux_W_m2", "ash_and_tungsten_contamination", "maximum_model_uncertainty")
const L5_FULL_OBJECTIVE_SIGNS = (1., 1., 1., 1., 1., -1., -1., -1.)
const L5_FULL_BALANCE_DOMAINS = ("plasma_core","fast_alpha","sol_edge","neutronics_blanket_shield","plant_thermal_electric")
const L5_FULL_FLOOR_STAGES = ("hybrid_mhd","gyrokinetic","burn_sol")

function full_floor_evidence(result)
    hybrid=get(result,:hybrid,nothing)
    transport=get(result,:transport,nothing)
    burn=get(result,:burn,nothing)
    records=(hybrid===nothing ? nothing : hybrid.audit,transport,burn===nothing ? nothing : burn.balance)
    Dict(stage=>record.numerical_floor_injection_J for (stage,record) in zip(L5_FULL_FLOOR_STAGES,records)
        if hasproperty(record,:numerical_floor_injection_J))
end

function full_candidate_conservation_passed(row)
    get(row,"all_pillars_closed",false)===true && get(row,"five_domain_balances_passed",false)===true &&
        reactor_ledger_conserves(get(row,"reactor_energy_ledger",nothing)) || return false
    balances=row["known_domain_relative_defects"]
    floors=row["numerical_floor_injection_by_stage_J"]
    total=get(row,"numerical_floor_injection_J",nothing)
    Set(keys(balances))==Set(L5_FULL_BALANCE_DOMAINS) &&
        all(x->x isa Real && !(x isa Bool) && 0<=x<1e-6,values(balances)) &&
        Set(keys(floors))==Set(L5_FULL_FLOOR_STAGES) &&
        all(x->x isa Real && !(x isa Bool) && iszero(x),values(floors)) &&
        total isa Real && !(total isa Bool) && iszero(total)
end

function benchmark_k_hifi_ready(row)
    bundle=get(row,"mainline_hifi",nothing)
    bundle isa AbstractDict && get(bundle,"complete_inputs",false)===true &&
        get(bundle,"missing_inputs",nothing)==[] && get(bundle,"full_physics_verified_net_gain",nothing)===
        FusionConceptStage01.compute_expected_manifest_net_gain(bundle) || return false
    targets=get(bundle,"target_review",[])
    index=get(bundle,"target_review_receipt_index",nothing)
    index isa AbstractDict && length(targets)==length(L5_FULL_REVIEW_PILLARS) &&
        Set(targets)==Set(keys(index))==Set(keys(L5_FULL_REVIEW_PILLARS)) &&
        all(k->length(index[k])==length(L5_FULL_REVIEW_PILLARS[k]) && all(r->r isa AbstractDict &&
            portable_l5_oracle_name(get(r,"file","")) && occursin(r"^[0-9a-f]{64}$",get(r,"file_sha256","")),index[k]),targets)
end

function benchmark_k_topologies_pass(rows)
    Set(get(r,"physical_topology",nothing) for r in rows)==Set(("toroidal","cylindrical")) || return false
    all(rows) do row
        row["physical_topology"]=="toroidal" && return true
        dec=get(row,"DEC_end_aperture",nothing)
        geometry=get(row,"geometry_sha256","")
        dec isa AbstractDict && !isempty(geometry) && get(dec,"geometry_sha256",nothing)==geometry &&
            get(dec,"collector_stage_count",0)>=2
    end
end

"""Require a live, conserved mainline solve on the measured L5 burn window."""
function benchmark_k_live_roundtrip(row)
    benchmark_k_hifi_ready(row) || return false
    bundle=row["mainline_hifi"]
    review=get(bundle,"hifi_review",Dict())
    window=get(bundle,"mainline_finite_window",Dict())
    get(bundle,"assessment_mode",nothing)==get(review,"assessment_mode",nothing)=="mainline_live_solve" &&
        get(review,"mainline_l5_roundtrip_passed",false)===true &&
        get(window,"trajectory_status",nothing)=="converged" || return false
    defect=get(window,"independent_conservation_defect",nothing)
    duration=get(window,"completed_time_s",nothing)
    defect isa Real && !(defect isa Bool) && 0<=defect<1e-6 &&
        duration isa Real && !(duration isa Bool) && isfinite(duration) && duration>0 || return false
    config=get(bundle,"candidate_configuration",Dict())
    FusionConceptStage01.discovery_contract_digest(config)==get(bundle,"concept_fingerprint",nothing) || return false
    ledger=get(get(window,"account_evidence",Dict()),"energy",Dict())
    burn=FusionConceptStage01.measured_dt_window(config)
    burn!==nothing && isapprox(duration,burn.duration_s;rtol=1e-12,atol=0) || return false
    measured=mainline_burn_source_consistency(config,ledger,burn.duration_s)
    saved=get(window,"coupled_burn_source_comparison",nothing)
    measured["passed"] && saved isa AbstractDict && saved==get(bundle,"coupled_burn_source_comparison",nothing) &&
        all(get(saved,key,nothing)==value for (key,value) in measured)
end

# A measurement can enter a frontier before that frontier is signed.
# Bind the solved trajectory, request and comparison independently of
# the review flags. Never recover a candidate from an old published gain.
function benchmark_k_measurement(bundle)
    F=FusionConceptStage01
    F.hifi_review_matches_task(bundle) || return nothing
    snapshot=get(bundle,"mainline_finite_window",nothing)
    config=get(bundle,"candidate_configuration",nothing)
    snapshot isa AbstractDict && config isa AbstractDict || return nothing
    review=bundle["hifi_review"]
    lower=get(review,"candidate_Q_eng_lower",nothing)
    F.card_number(lower) && get(review,"l5_operating_regime",nothing) in ("steady","closed_cycle") || return nothing
    key=review["mainline_task_sha256"]
    comparison=get(snapshot,"coupled_burn_source_comparison",nothing)
    comparison isa AbstractDict && comparison==get(bundle,"coupled_burn_source_comparison",nothing) || return nothing
    differences=get(comparison,"window_differences",nothing)
    differences isa AbstractDict && get(differences,"mainline_task_sha256",nothing)==key &&
        get(snapshot,"task_sha256",nothing)==get(review,"requested_mainline_task_sha256",nothing)==key ||
        return nothing
    task=try
        F.concept_task_from_key(bundle["task"],config)
    catch err
        err isa Union{ArgumentError,DomainError,InexactError} || rethrow()
        nothing
    end
    task===nothing && return nothing
    for k in ("history_start_s","start_s","end_s","completed_time_s")
        v=get(snapshot,k,nothing)
        F.card_number(v) && (k in ("history_start_s","start_s") ? iszero(v) :
            isapprox(v,task.duration_s;rtol=1e-12,atol=0)) || return nothing
    end
    benchmark_k_live_roundtrip(Dict("mainline_hifi"=>bundle)) || return nothing
    meter=get(bundle,"candidate_meter",nothing)
    meter isa AbstractDict && get(meter,"Q_eng_lower",nothing)==lower || return nothing
    valid=try
        reactor_power_replay(meter,get(differences,"l5_window",nothing),task.duration_s,review["l5_operating_regime"],config) &&
            reactor_meter_sources_match(bundle,meter)
    catch err
        err isa Union{ArgumentError,DomainError,InexactError,OverflowError,KeyError,BoundsError,TypeError,MethodError} || rethrow()
        false
    end
    valid || return nothing
    (;lower,duration_s=task.duration_s)
end

function benchmark_k_meter_matches(row)
    bundle=get(row,"mainline_hifi",nothing)
    bundle isa AbstractDict || return false
    m=benchmark_k_measurement(bundle)
    m===nothing && return false
    geometry=bundle["candidate_electric_sources"]["fine"]["geometry"]
    get(row,"geometry_sha256",nothing)==geometry==get(row,"installed_geometry_sha256",geometry) || return false
    traces=get(row,"refinement_observations",nothing)
    traces isa Union{NamedTuple,AbstractDict} || return false
    try
        for (k,level) in ((:electric_trace,"fine"),(:coarse_electric_trace,"coarse"))
            trace=traces isa NamedTuple ? get(traces,k,nothing) : get(traces,String(k),nothing)
            trace isa Union{NamedTuple,AbstractDict} || return false
            Receipts.portable_mhd(reactor_meter_source(trace))==bundle["candidate_electric_sources"][level] ||
                return false
        end
    catch err
        err isa Union{ArgumentError,KeyError,BoundsError,TypeError,MethodError,ErrorException} || rethrow()
        return false
    end
    original=reactor_review_power(get(row,"power_uncertainty",nothing))
    original!==nothing && original==bundle["candidate_meter"] &&
        get(get(row,"measurements",Dict()),"Q_eng_lower",nothing)==m.lower
end

const K_DIVERSITY_METRICS = ("TBR_lower","worst_magnet_margin","target_heat_flux_W_m2",
    "ash_and_tungsten_contamination","worst_FEA_margin")
const K_WALL_STRUCTURAL_LIMITATION = "The continuous, rigidly bonded tungsten/steel interface has linear-elastic bimetallic thermal-mismatch peaks. Segmented non-load-bearing tungsten tiles and an ASME 3S_m shakedown assessment remain for engineering refinement."

function benchmark_k_engineering_margins(row;screening=false)
    observations=get(row,"measurements",Dict())
    limits=get(row,"engineering_limits",Dict())
    steel=filter(w->w["name"]=="steel",get(limits,"temperature_windows",[]))
    tbr=get(observations,"TBR_lower",screening ? get(row,"screening_TBR_sampling_lower",NaN) : NaN)
    (tbr-1.05,
        isempty(steel) ? NaN : minimum(w["minimum_K"]-623.15 for w in steel),
        isempty(steel) ? NaN : minimum(823.15-w["maximum_K"] for w in steel),
        get(observations,"worst_FEA_margin",NaN),get(observations,"worst_magnet_margin",NaN),
        15-get(observations,"target_heat_flux_W_m2",NaN)/1e6)
end

function benchmark_k_engineering_pass(row)
    margins=benchmark_k_engineering_margins(row)
    limits=get(row,"engineering_limits",Dict())
    get(row,"physical_topology",nothing) in ("cylindrical","toroidal") &&
        all(isfinite,margins) && margins[1]>=0 && all(>(0),margins[2:5]) && margins[6]>=0 &&
        0<=get(limits,"wall_net_force_relative_defect",NaN)<1e-12 &&
        0<=get(limits,"wall_free_equilibrium_relative_defect",NaN)<1e-12 &&
        get(row,"minimum_neutron_histories",0)>=200_000 &&
        get(get(row,"warm_plant_discretization",Dict()),"solid_elements",0)>0 &&
        full_candidate_conservation_passed(row) && benchmark_k_live_roundtrip(row)
end

function benchmark_k_diverse(rows)
    benchmark_k_topologies_pass(rows) || return false
    all(("cylindrical","toroidal")) do family
        members=filter(r->r["physical_topology"]==family,rows)
        all(K_DIVERSITY_METRICS) do metric
            unit=metric=="target_heat_flux_W_m2" ? 1e6 : 1.
            length(unique(round(r["measurements"][metric]/unit;digits=6) for r in members))>1
        end
    end
end

function benchmark_k_review_indices(rows,audits)
    objective_front=audits[full_pareto_indices(rows[audits])]
    feasible=filter(i->benchmark_k_engineering_pass(rows[i]),audits)
    engineering_front=feasible[full_pareto_indices(rows[feasible])]
    sort!(union(objective_front,engineering_front)),engineering_front
end

function benchmark_k_joint_production_pass(rows,front,engineering)
    !isempty(engineering) && length(front)>=4 && allunique(front) && allunique(engineering) &&
        all(i->i in eachindex(rows),front) && issubset(engineering,front) &&
        benchmark_k_diverse(rows[front]) && all(i->benchmark_k_engineering_pass(rows[i]),engineering) &&
        all(i->full_candidate_conservation_passed(rows[i]) && rows[i]["fidelity"]>1 &&
            count(r->r["fidelity"]==1 && r["id"]==rows[i]["id"] && r["family"]==rows[i]["family"] &&
                r["coordinates"]==rows[i]["coordinates"] && r["generation"]==rows[i]["generation"],rows)==1,front) &&
        all(i->rows[i]["physical_topology"]!="toroidal" || (
            get(rows[i],"closed_subject",nothing)==get(get(rows[i],"closed_radial_refinement",Dict()),"subject",nothing) &&
            closed_candidate_evidence_pass(
            get(rows[i],"closed_radial_refinement",nothing),get(rows[i],"geometry_sha256",nothing),
            get(rows[i],"coordinates",nothing),get(rows[i],"fine_radial_exchange_sha256",nothing))),front) &&
        all(i->benchmark_k_live_roundtrip(rows[i]) && isfinite(get(rows[i],"Q_eng",NaN)) &&
            benchmark_k_meter_matches(rows[i]),front) &&
        all(family->Set(r["generation"] for r in rows if r["family"]==family &&
            r["fidelity"]==1) ⊇ Set(0:2),("cylindrical","toroidal"))
end

"""Select a replayable positive result from a single qualified engineering-front row."""
function benchmark_k_gain_witness(rows,engineering,qualified)
    qualified || return nothing
    F=FusionConceptStage01
    first_witness=nothing
    for index in engineering
        row=rows[index]
        benchmark_k_engineering_pass(row) || continue
        bundle=row["mainline_hifi"]
        review=get(bundle,"hifi_review",nothing)
        benchmark_k_meter_matches(row) || continue
        measurement=benchmark_k_measurement(bundle)
        F.perturbation_window_passed(get(bundle,"capabilities",nothing);duration_s=measurement.duration_s) || continue
        F.candidate_net_gain_evidence(get(bundle,"model_scope_net_gain",false),get(bundle,"capabilities",nothing),review;
            candidate_only=true) || continue
        lower=measurement.lower
        nominal=get(row,"Q_eng",nothing)
        F.card_number(nominal) && nominal>=lower && lower==get(row["measurements"],"Q_eng_lower",nothing) || continue
        candidate=get(bundle,"candidate_id",nothing)
        candidate isa AbstractString && candidate==get(get(bundle["candidate_configuration"],"case",Dict()),"id",nothing) || continue
        witness=Dict("record_index"=>index,"record_id"=>row["id"],"candidate_id"=>candidate,
            "concept_fingerprint"=>bundle["concept_fingerprint"],"bundle_sha256"=>F.discovery_contract_digest(bundle),
            "Q_eng_lower"=>lower)
        # A review under an already closed manifest takes priority. A scoped
        # witness can be promoted only by the independent final manifest gates.
        F.compute_expected_manifest_net_gain(bundle) && return witness
        first_witness===nothing && (first_witness=witness)
    end
    first_witness
end

function benchmark_k_witness_verified(rows,witness)
    witness!==nothing && FusionConceptStage01.compute_expected_manifest_net_gain(rows[witness["record_index"]]["mainline_hifi"])
end

function benchmark_k_gain_matches(receipt,witness)
    get(receipt,"net_gain_witness",nothing)==witness &&
        get(receipt,"full_physics_verified_net_gain",nothing)===benchmark_k_witness_verified(receipt["records"],witness)
end

function full_pareto_indices(rows)
    eligible = findall(r -> get(r, "all_eight_objectives_computed", false), rows)
    oriented(i) = rows[i]["objectives"] .* collect(L5_FULL_OBJECTIVE_SIGNS)
    dominates(a,b) = all(a .>= b) && any(a .> b)
    [i for i in eligible if !any(j -> dominates(oriented(j), oriented(i)), eligible)]
end

function full_promotion_indices(rows, per_family)
    selected=full_pareto_indices(rows)
    for family in unique([r["family"] for r in rows])
        slots=per_family-count(i->rows[i]["family"]==family,selected)
        slots>0 || continue
        alternatives=findall(eachindex(rows)) do i
            r=rows[i]
            r["family"]==family && i ∉ selected &&
                r["status"] in ("computed","incomplete_physical_evidence") && !isempty(r["measurements"])
        end
        # Prefer stronger evidence coverage without scoring dissimilar objective subsets.
        sort!(alternatives;by=i->(!rows[i]["all_eight_objectives_computed"],-length(rows[i]["measurements"]),i))
        append!(selected,Iterators.take(alternatives,slots))
    end
    sort!(selected)
end

function record_l5_engineering_gain!(row,gain)
    if gain isa AbstractDict
        row["Q_eng_account"]=Receipts.portable_mhd(gain)
        gain=get(gain,"status",nothing)=="computed" ? get(gain,"value",nothing) : nothing
    end
    if gain isa Real && !(gain isa Bool) && isfinite(gain)
        row["Q_eng"]=gain
    end
    row
end

function benchmark_k_checkpoint_margins(row)
    phases=get(row,"phase_evidence",Dict())
    burn=get(phases,"burn_SOL",NamedTuple())
    heat=get(burn,:target_heat_flux_W_m2,NaN)
    get(burn,:quasi_stationary,false)===true && isfinite(heat) && heat>=0 &&
        0<=get(burn,:independent_balance,NaN)<1e-6 && iszero(get(burn,:numerical_floor_injection_J,NaN)) || return nothing
    thermal=get(phases,"warm_thermal_balance",NamedTuple())
    windows=Receipts.portable_mhd(get(thermal,:temperature_windows,[]))
    neutron=get(phases,"neutron_photon_transport",NamedTuple())
    sampling_lower=0<=get(neutron,:maximum_conservation_defect,NaN)<1e-6 ?
        get(neutron,:TBR_sampling_lower,NaN) : NaN
    benchmark_k_engineering_margins(Dict("measurements"=>Dict("target_heat_flux_W_m2"=>heat),
        "screening_TBR_sampling_lower"=>sampling_lower,
        "engineering_limits"=>Dict("temperature_windows"=>windows));screening=true)
end

function benchmark_k_local_parent_indices(rows,family)
    selected=Int[]
    most_measured=0
    for (i,row) in enumerate(rows)
        row["family"]==family || continue
        checkpoint=benchmark_k_checkpoint_margins(row)
        checkpoint===nothing && continue
        measured=benchmark_k_engineering_margins(row;screening=true)
        margins=map((actual,saved)->isnan(actual) ? saved : actual,measured,checkpoint)
        # The narrow proposal can use a signed burn checkpoint when no observed constraint fails.
        margins[6]>=0 && (isnan(margins[1]) || margins[1]>=0) &&
            all(j->isnan(margins[j]) || margins[j]>0,(2,3,5)) || continue
        evidence=count(isfinite,margins)
        evidence<most_measured && continue
        if evidence>most_measured
            empty!(selected)
            most_measured=evidence
        end
        push!(selected,i)
    end
    selected
end

function benchmark_k_promotion_indices(rows,per_family;checkpoint_parents=false)
    selected=Int[]
    for family in unique(r["family"] for r in rows)
        candidates=findall(r->r["family"]==family && !isempty(get(r,"measurements",Dict())),rows)
        margins=Dict(i=>benchmark_k_engineering_margins(rows[i];screening=true) for i in candidates)
        if checkpoint_parents && isempty(candidates)
            for (i,row) in enumerate(rows)
                row["family"]==family || continue
                measured=benchmark_k_checkpoint_margins(row)
                measured===nothing && continue
                push!(candidates,i)
                margins[i]=measured
            end
        end
        # More measured constraints take precedence. For matching evidence,
        # compare each violation separately without aggregating their magnitudes.
        function dominates(i,j)
            a,b=map(k->margins[i][k],(1,2,3,5,6)),map(k->margins[j][k],(1,2,3,5,6))
            known_a,known_b=isfinite.(a),isfinite.(b)
            count(known_a)!=count(known_b) && return count(known_a)>count(known_b)
            known_a==known_b || return false
            x,y=min.(0.,filter(isfinite,a)),min.(0.,filter(isfinite,b))
            all(x .>= y) && any(x .> y)
        end
        slots=per_family
        while slots>0 && !isempty(candidates)
            front=[i for i in candidates if !any(j->dominates(j,i),candidates)]
            chosen=first(front,min(slots,length(front)))
            append!(selected,chosen)
            slots-=length(chosen)
            filter!(i->i ∉ front,candidates)
        end
    end
    sort!(selected)
end

function l5_full_discovery_observations(result; maximum_model_uncertainty=nothing, worst_magnet_margin=nothing)
    burn=result.burn
    bound=get(result,:power_bound,nothing)
    maximum_model_uncertainty===nothing && bound!==nothing && (maximum_model_uncertainty=bound.maximum_model_uncertainty)
    verification=get(result,:mainline_hifi,nothing)
    if worst_magnet_margin===nothing && verification!==nothing
        loads=[r["margin"]/max(abs(r["threshold"]),abs(r["worst_value"]),floatmin())
            for r in values(verification.bundle["winding_loads"]) if haskey(r,"margin") && haskey(r,"worst_value") && haskey(r,"threshold")]
        isempty(loads) || (worst_magnet_margin=minimum(loads))
    end
    if worst_magnet_margin===nothing && get(result,:plant,nothing)!==nothing && !isempty(result.plant.windings)
        # The same measured support and winding limits are available before
        # the higher-fidelity HiFi artifact is produced.
        worst_magnet_margin=minimum(result.plant.windings) do winding
            stress=winding.support_peak_von_mises_Pa
            allowable_stress=stress*(1+winding.support_yield_margin)
            strain=winding.winding_elastic_strain_peak
            allowable_strain=strain+winding.strain_margin
            min((allowable_stress-stress)/max(allowable_stress,stress,floatmin()),
                winding.strain_margin/max(allowable_strain,strain,floatmin()))
        end
    end
    contamination = hasproperty(burn,:mean_metrics) ? get(burn.mean_metrics,:pollution,nothing) : nothing
    target = hasproperty(burn,:target_heat_flux_W_m2) ? burn.target_heat_flux_W_m2 : nothing
    # The benchmark is an input to global qualification. Restrict its
    # local measurement to the same independently replayed candidate.
    global_closed=get(result,:l5_full_all_physics_pillars_closed,false)
    lower=global_closed ? result.Q_eng_lower : get(result,:candidate_Q_eng_lower,nothing)
    measured=global_closed || (FusionConceptStage01.card_number(lower) && result.mainline_hifi!==nothing &&
        get(get(result.mainline_hifi.bundle,"hifi_review",Dict()),"candidate_Q_eng_lower",nothing)==lower &&
        benchmark_k_measurement(result.mainline_hifi.bundle)!==nothing)
    objective_values = (lower,result.net_electric_W,result.TBR_sampling_lower,result.worst_fea_margin,
        worst_magnet_margin,target,contamination,maximum_model_uncertainty)
    observed = Dict{String,Float64}()
    for (key,value) in zip(L5_FULL_OBJECTIVES,objective_values)
        value isa Real && isfinite(value) && (observed[key]=Float64(value))
    end
    if !measured
        # Finite-window bounds are diagnostics, never Pareto coordinates.
        pop!(observed,"Q_eng_lower",nothing)
        pop!(observed,"TBR_lower",nothing)
        pop!(observed,"net_electric_W",nothing)
    end
    balances = Dict(k=>v for (k,v) in result.five_domain_relative_defects if v !== nothing)
    (; observations=observed, balances, limitations=result.limitations,
        all_pillars_closed=measured)
end

"""Evaluate bounded physical declarations in parallel and retain incomplete evidence.

Each seed provides `family`, `coordinates`, `lower` and `upper`. It provides a
function `design(coordinates)` returning the typed physical input to the
shared reactor evaluator. The worker sees numerical fidelity independently
from physical coordinates. Measured lower-fidelity evidence can promote a
candidate into an independent solve. Only complete results enter the Pareto archive.
"""
function async_discovery(seeds; fidelities, generations=2, proposals_per_family=4,
    workers=Threads.nthreads(), final_workers=workers, seed=128791, observations, on_result=row->nothing,
    on_progress=(id,tier,family,stage,seconds)->nothing,on_checkpoint=row->nothing)
    !isempty(seeds) && length(unique(s.family for s in seeds)) >= 2 || throw(ArgumentError("two physical seed families required"))
    length(seeds)==length(unique(s.family for s in seeds)) || throw(ArgumentError("one seed per family is required"))
    length(fidelities)>=2 && 1<=final_workers<=workers<=Threads.nthreads() && generations>=1 && proposals_per_family>=1 ||
        throw(ArgumentError("two fidelity levels and bounded CPU search parameters required"))
    family_names=String[s.family for s in seeds]
    joint_design=all(s->hasproperty(s,:coordinate_names),seeds)
    for s in seeds
        !isempty(s.coordinates) && length(s.coordinates)==length(s.lower)==length(s.upper) &&
            all(isfinite,s.coordinates) && all(isfinite,s.lower) && all(isfinite,s.upper) &&
            all(s.lower .< s.upper) && all(s.lower .<= s.coordinates .<= s.upper) ||
            throw(ArgumentError("invalid physical design bounds"))
    end
    records=Dict{String,Any}[]
    identity=0
    promotion_per_family=max(2,proposals_per_family)
    promote=joint_design ? benchmark_k_promotion_indices : full_promotion_indices
    function run_work(tasks,fidelity,tier)
        results=Vector{Dict{String,Any}}(undef,length(tasks))
        queue=Channel{Int}(length(tasks)); foreach(i->put!(queue,i),eachindex(tasks)); close(queue)
        publish_lock=ReentrantLock()
        limit=tier==length(fidelities) ? final_workers : workers
        @sync for _ in 1:min(limit,length(tasks))
            Threads.@spawn for i in queue
                t=tasks[i]
                row=Dict{String,Any}("id"=>t.id,"parent"=>t.parent,"family"=>family_names[t.family],
                    "coordinates"=>t.coordinates,"fidelity"=>tier,"all_eight_objectives_computed"=>false,
                    "status"=>"unverified","full_physics_verified_net_gain"=>false)
                if tier>1
                    row["promotion_basis"]=t.promotion_basis
                end
                if joint_design
                    row["generation"]=t.generation
                    row["design_coordinates"]=Dict(string(k)=>x for (k,x) in zip(seeds[t.family].coordinate_names,t.coordinates))
                end
                completed_stages=String[]
                try
                    design=seeds[t.family].design(t.coordinates)
                    if design isa NamedTuple
                        function case_evidence(stage,evidence)
                            phases=get!(()->Dict{String,Any}(),row,"phase_evidence")
                            phases[stage]=evidence
                            checkpoint=merge(row,Dict("status"=>"running","phase_evidence"=>copy(phases),
                                "completed_stages"=>copy(completed_stages)))
                            lock(publish_lock) do
                                on_checkpoint(checkpoint)
                            end
                        end
                        if joint_design && hasproperty(design,:assembly) && hasproperty(design.assembly,:geometry_sha256)
                            row["installed_geometry_sha256"]=design.assembly.geometry_sha256
                            row["partition_open_targets_requested"]=get(get(fidelity,:plant,NamedTuple()),:partition_open_targets,false)
                        end
                        if joint_design && hasproperty(design,:closed_refinement_subject)
                            row["closed_subject"]=design.closed_refinement_subject
                            previous=get(design,:on_flux_rejection,nothing)
                            function capture_interface(data)
                                row["last_rejected_kinetic_interface"]=Receipts.portable_mhd(data)
                                previous===nothing || previous(data)
                            end
                            design=merge(design,(;on_flux_rejection=capture_interface))
                        end
                        design=merge(design,(;case_evidence))
                    end
                    progress=(stage,seconds)->begin
                        push!(completed_stages,stage)
                        lock(publish_lock) do
                            on_progress(t.id,tier,family_names[t.family],stage,seconds)
                        end
                    end
                    reference=get(t,:refinement_reference,nothing)
                    result=reference===nothing ? evaluate_l5_full_reactor(design;fidelity,progress) :
                        evaluate_l5_full_reactor(design;fidelity,progress,refinement_reference=reference)
                    metrics=observations(result,design)
                    numerical=get(result,:refinement_observations,nothing)
                    numerical===nothing || (row["refinement_observations"]=numerical)
                    bound=get(result,:power_bound,nothing)
                    bound===nothing || (row["power_uncertainty"]=bound)
                    pipes=get(result,:warm_coolant_loops,nothing)
                    pipes===nothing || (row["warm_coolant_supply_return"]=pipes)
                    window=get(result,:window_evidence,nothing)
                    window===nothing || (row["operating_window"]=window)
                    trace=get(result,:kinetic_trace,nothing)
                    trace===nothing || (row["same_candidate_kinetic_trace"]=trace)
                    closed_refinement=get(result,:closed_refinement,nothing)
                    if closed_refinement!==nothing
                        row["closed_radial_refinement"]=closed_refinement
                        row["fine_radial_exchange_sha256"]=result.fine_exchange_sha256
                    end
                    mesh=get(result,:spatial_discretization,nothing)
                    mesh===nothing || (row["warm_plant_discretization"]=Receipts.portable_mhd(mesh))
                    raw_transports=get(result,:raw_transports,[])
                    isempty(raw_transports) || (row["minimum_neutron_histories"]=minimum(r.histories for r in raw_transports))
                    heat_transfer=get(result,:heat_transfer,nothing)
                    heat_transfer===nothing || (row["neutron_heat_transfer"]=heat_transfer)
                    plant=get(result,:plant,nothing)
                    if plant!==nothing
                        wall=plant.wall
                        row["engineering_limits"]=Dict("temperature_windows"=>Receipts.portable_mhd(plant.temperature_windows),
                            "wall_peak_von_mises_Pa"=>wall.peak_von_mises_Pa,
                            "wall_yield_margin"=>wall.worst_yield_margin,
                            "wall_elastic_yield_qualified"=>wall.worst_yield_margin>0,
                            "wall_net_force_relative_defect"=>wall.net_force_relative_defect,
                            "wall_free_equilibrium_relative_defect"=>hasproperty(wall,:free_equilibrium_relative_defect) ?
                                wall.free_equilibrium_relative_defect :
                                max(wall.solution.relative_equilibrium_residual,wall.stress_equilibrium_relative_defect),
                            "minimum_support_yield_margin"=>minimum(w.support_yield_margin for w in plant.windings),
                            "minimum_winding_strain_margin"=>minimum(w.strain_margin for w in plant.windings))
                        record_l5_engineering_gain!(row,result.Q_eng)
                    end
                    screening_tbr=get(result,:TBR_sampling_lower,nothing)
                    screening_tbr isa Real && isfinite(screening_tbr) && (row["screening_TBR_sampling_lower"]=screening_tbr)
                    target=get(result,:axial_target,nothing)
                    target===nothing || (row["axial_target_geometry"]=target)
                    limiter=get(result,:closed_target,nothing)
                    limiter===nothing || (row["toroidal_limiter_geometry"]=limiter)
                    connections=get(result,:closed_sol,nothing)
                    connections===nothing || (row["toroidal_limiter_connections"]=connections)
                    winding=get(result,:winding_refinement,nothing)
                    winding===nothing || (row["winding_grid_uncertainty"]=winding)
                    topology=get(result,:physical_topology,nothing)
                    if topology!==nothing
                        row["physical_topology"]=topology
                        row["geometry_sha256"]=result.assembly.geometry_sha256
                    end
                    dec=get(result,:dec,nothing)
                    if dec!==nothing
                        row["DEC_end_aperture"]=Dict("geometry_sha256"=>dec.geometry_sha256,
                            "collector_stage_count"=>dec.collector_stage_count,"source"=>dec.source,
                            "prompt_loss_cohort"=>dec.prompt_loss_cohort,"prompt_aperture_crossings"=>dec.aperture_prompt_crossings,
                            "route_uncertain"=>dec.aperture_route_uncertain,"prompt_aperture_power_estimate_W"=>dec.prompt_aperture_power_estimate_W,
                            "prompt_aperture_fraction_upper_wilson95"=>dec.prompt_aperture_fraction_upper_wilson95,
                            "pitch_scattering_route_unresolved"=>dec.pitch_scattering_route_unresolved,
                            "gross_electric_interval_W"=>collect(dec.gross_electric_interval_W))
                    end
                    hifi=get(result,:mainline_hifi,nothing)
                    if hifi!==nothing
                        row["mainline_hifi"]=hifi.bundle
                        row["full_physics_verified_net_gain"]=get(result,:full_physics_verified_net_gain,false) &&
                            FusionConceptStage01.compute_expected_manifest_net_gain(hifi.bundle)
                    end
                    row["measurements"]=metrics.observations
                    for key in ("Q_eng_lower","worst_magnet_margin")
                        haskey(metrics.observations,key) && (row[key]=metrics.observations[key])
                    end
                    row["known_domain_relative_defects"]=Dict(k=>v for (k,v) in result.five_domain_relative_defects if v!==nothing)
                    row["limitations"]=joint_design ? unique([metrics.limitations;K_WALL_STRUCTURAL_LIMITATION]) : metrics.limitations
                    row["all_pillars_closed"]=metrics.all_pillars_closed && (result.l5_full_all_physics_pillars_closed ||
                        (get(result,:candidate_Q_eng_lower,nothing)!==nothing && hifi!==nothing &&
                            get(metrics.observations,"Q_eng_lower",nothing)==result.candidate_Q_eng_lower &&
                            benchmark_k_measurement(hifi.bundle)!==nothing))
                    row["manifest_physics_pillars_closed"]=result.l5_full_all_physics_pillars_closed
                    row["five_domain_balances_passed"]=result.five_domain_balances_passed
                    ledger=get(get(result,:reactor_energy,(;)),:ledger,nothing)
                    ledger===nothing || (row["reactor_energy_ledger"]=ledger)
                    floors=full_floor_evidence(result)
                    row["numerical_floor_injection_by_stage_J"]=floors
                    if length(floors)==length(L5_FULL_FLOOR_STAGES) &&
                            all(x->x isa Real && !(x isa Bool) && isfinite(x) && x>=0,values(floors))
                        row["numerical_floor_injection_J"]=sum(Float64,values(floors))
                    end
                    missing=[k for k in L5_FULL_OBJECTIVES if !haskey(metrics.observations,k)]
                    row["missing_objectives"]=missing
                    if full_candidate_conservation_passed(row) && isempty(missing) &&
                            all(k->isfinite(metrics.observations[k]),L5_FULL_OBJECTIVES)
                        row["objectives"]=[metrics.observations[k] for k in L5_FULL_OBJECTIVES]
                        row["status"]="computed"; row["all_eight_objectives_computed"]=true
                    else
                        row["status"]="incomplete_physical_evidence"
                    end
                catch err
                    err isa InterruptException && rethrow()
                    row["status"]="candidate_evaluation_failed"
                    row["failure_kind"]=string(nameof(typeof(err)))
                    row["reason"]=err isa DomainError ? string(err.msg) : err isa ArgumentError ? err.msg : sprint(showerror,err)
                    if err isa DomainError && err.val isa NamedTuple
                        measurements=Dict(string(k)=>v for (k,v) in pairs(err.val)
                            if v isa Real && !(v isa Bool) && isfinite(v))
                        if err.msg==SOL_RETURN_CAPACITY_REASON && hasproperty(err.val,:first_bin)
                            measurements=Dict{String,Any}(measurements)
                            measurements["first_bin"]=Receipts.portable_mhd(err.val.first_bin)
                        end
                        isempty(measurements) || (row["domain_error_measurements"]=measurements)
                    end
                end
                row["completed_stages"]=completed_stages
                results[i]=row
                lock(publish_lock) do
                    on_result(row)
                end
            end
        end
        append!(records,results)
        results
    end
    rng=MersenneTwister(seed)
    initial=[(;id=i,parent=0,family=i,coordinates=Float64.(s.coordinates),generation=0) for (i,s) in enumerate(seeds)]
    identity=length(initial)
    run_work(initial,first(fidelities),1)
    for generation in 1:generations
        tasks=NamedTuple[]
        parent_indices=joint_design ? benchmark_k_promotion_indices(records,promotion_per_family;checkpoint_parents=true) :
            full_promotion_indices(records,promotion_per_family)
        parents_pool=records[parent_indices]
        for (i,s) in enumerate(seeds)
            global_slots=joint_design && generation==1 ? proposals_per_family-1 : 0
            strata=global_slots>0 ? [randperm(rng,global_slots) for _ in s.coordinates] : []
            parents=filter(r->r["family"]==family_names[i],parents_pool)
            local_parents=joint_design ? records[benchmark_k_local_parent_indices(records,family_names[i])] : parents
            for proposal in 1:proposals_per_family
                if proposal>1 && global_slots>0
                    fraction=[(permutation[proposal-1]-rand(rng))/global_slots for permutation in strata]
                    coordinates=s.lower+fraction.*(s.upper-s.lower)
                    parent_id=0
                else
                    pool=proposal==1 && !isempty(local_parents) ? local_parents : parents
                    parent=isempty(pool) ? initial[i] : begin
                        row=rand(rng,pool); (;id=row["id"],coordinates=row["coordinates"])
                    end
                    # Refine one measured neighbourhood per family while retaining
                    # stratified exploration and larger later-generation mutations.
                    step=joint_design && proposal==1 ? 0.025 : 0.2
                    displacement=(step/sqrt(generation)).*(s.upper-s.lower).*randn(rng,length(s.coordinates))
                    coordinates=clamp.(parent.coordinates+displacement,s.lower,s.upper)
                    parent_id=parent.id
                end
                identity+=1
                push!(tasks,(;id=identity,parent=parent_id,family=i,coordinates,generation))
            end
        end
        run_work(tasks,first(fidelities),1)
    end
    previous=copy(records)
    for tier in 2:length(fidelities)
        candidates=NamedTuple[]
        for row in previous[promote(previous,promotion_per_family)]
            family=only(findall(==(row["family"]),family_names))
            promotion_basis=row["all_eight_objectives_computed"] ? "complete_objectives" : "partial_observations"
            push!(candidates,(;id=row["id"],parent=row["parent"],family,coordinates=row["coordinates"],promotion_basis,
                generation=get(row,"generation",0),
                refinement_reference=get(row,"refinement_observations",nothing)))
        end
        isempty(candidates) && break
        previous=run_work(candidates,fidelities[tier],tier)
    end
    audited=findall(row->row["fidelity"]==length(fidelities),records)
    indices,engineering_front=joint_design ? benchmark_k_review_indices(records,audited) :
        (audited[full_pareto_indices(records[audited])],Int[])
    qualified=joint_design && benchmark_k_joint_production_pass(records,indices,engineering_front)
    witness=benchmark_k_gain_witness(records,engineering_front,qualified)
    (; records, front_indices=indices, engineering_front_indices=engineering_front, objective_names=collect(L5_FULL_OBJECTIVES),
        families_represented=sort!(unique([records[i]["family"] for i in indices])),
        net_gain_witness=witness,production_search_qualified=qualified,full_physics_verified_net_gain=benchmark_k_witness_verified(records,witness))
end
