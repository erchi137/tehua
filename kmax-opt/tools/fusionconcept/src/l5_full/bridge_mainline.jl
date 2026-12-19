# The legacy orbit report is immutable evidence of its original implementation.
const L5_ARCHIVED_ORBIT_RECEIPT_SHA256="6db665b9524a005ddeb66efee215d1b1bf2ce08d68715a0f4342012fb6bf7a6b"
const L5_FULL_MANIFEST_SCHEMA = "l5_full_portable_oracles_v1"
const L5_FULL_ORACLES = ("orbits", "mhd3d", "hybrid_alpha", "gyrokinetic", "burn_sol", "neutronics", "plant_fea")
const L5_FULL_ORACLE_SCHEMAS = Dict("orbits"=>"fusionconcept_l5_alpha_orbit_truth_v1",
    "mhd3d"=>"fusionconcept_l5_alpha2b_mhd3d_oracle_v1", "hybrid_alpha"=>"fusionconcept_l5_beta1_hybrid_oracle_v1",
    "gyrokinetic"=>"fusionconcept_l5_beta2_transport_oracle_v1", "burn_sol"=>"fusionconcept_l5_beta3_edge_burn_oracle_v1",
    "neutronics"=>Neutronics.BENCHMARK_I_SCHEMA, "plant_fea"=>"l5_benchmark_j_plant_v1")
const L5_FULL_REVIEW_PILLARS = Dict(
    "free-boundary equilibrium and MHD" => ["orbits", "mhd3d", "hybrid_alpha"],
    "gyrokinetic transport" => ["gyrokinetic"],
    "plasma-neutral exhaust" => ["burn_sol"],
    "coupled neutron-gamma transport and activation" => ["neutronics"],
    "winding and support finite element analysis" => ["plant_fea"])

function portable_l5_oracle_name(name)
    !isempty(name) && basename(name)==name && endswith(name,".toml") && !occursin(r"[:\\/]",name)
end

verify_l5_oracle_data(name,path::AbstractString)=verify_l5_oracle_data(name,TOML.parsefile(path))

function verify_l5_oracle_data(name,parsed::AbstractDict;archived_orbit=false)
    schema=L5_FULL_ORACLE_SCHEMAS[name]
    if name=="orbits"
        parsed["schema"]==schema && !isempty(parsed["samples"]) &&
            (archived_orbit || parsed["boris_source_sha256"]==GK.Coils.boris_source_sha256()) ||
            throw(ArgumentError("legacy charged-orbit receipt differs"))
        return parsed
    end
    envelope=get(parsed,"payload",nothing)
    envelope isa AbstractDict && haskey(parsed,"sha256") || throw(ArgumentError("signed oracle required for "*name))
    envelope["schema"]==schema || throw(ArgumentError("oracle schema differs for "*name))
    digest=if name in ("neutronics","plant_fea")
        bytes2hex(sha256(Neutronics.experiment_payload_bytes(envelope)))
    else
        Receipts.payload_sha256(envelope)
    end
    digest==parsed["sha256"] || throw(ArgumentError("oracle payload hash differs for "*name))
    envelope
end

function verified_l5_file_bytes(path,expected_file_hash)
    bytes=read(path);file_hash=bytes2hex(sha256(bytes))
    if expected_file_hash!==nothing && file_hash!=expected_file_hash
        # Portable metadata may be checked out with CRLF by older clients.
        file_hash=bytes2hex(sha256(Neutronics._normalize_crlf!(bytes)))
        file_hash==expected_file_hash || throw(ArgumentError("portable receipt file hash mismatch"))
    end
    bytes,file_hash
end

function l5_signed_header(bytes, fields)
    metadata=IOBuffer()
    payload=false
    seen=Set{String}()
    for line in eachline(IOBuffer(bytes))
        text=strip(line)
        if text=="[payload]"
            payload=true
            println(metadata,text)
            continue
        end
        startswith(text,"[") && break
        key=strip(first(split(text,'=';limit=2)))
        key in fields || (!payload && key=="sha256") || continue
        key in seen && throw(ArgumentError("duplicate portable receipt metadata key"))
        push!(seen,key)
        println(metadata,text)
    end
    header=TOML.parse(String(take!(metadata)))
    occursin(r"^[0-9a-f]{64}$",get(header,"sha256","")) || throw(ArgumentError("signed oracle digest required"))
    header
end

function verify_l5_oracle_file(role,path;expected_file_hash=nothing,fast_file_sha::Bool=false)
    bytes,file_hash=verified_l5_file_bytes(path,expected_file_hash)
    if fast_file_sha && expected_file_hash!==nothing && role!="orbits"
        qualifier=role=="neutronics" ? "whole_gamma1_validated" : role=="plant_fea" ? "whole_gamma2_validated" : nothing
        fields=qualifier===nothing ? ("schema",) : ("schema",qualifier)
        header=l5_signed_header(bytes,fields)
        payload=header["payload"]
        payload["schema"]==L5_FULL_ORACLE_SCHEMAS[role] || throw(ArgumentError("oracle schema differs for "*role))
        return (;schema=payload["schema"],file_hash,payload_hash=header["sha256"],
            gamma_qualified=qualifier===nothing || get(payload,qualifier,false)===true)
    end
    parsed=TOML.parse(String(bytes))
    orbit_payload_hash=role=="orbits" ? bytes2hex(sha256(Neutronics.experiment_payload_bytes(parsed))) : nothing
    archived_orbit=orbit_payload_hash==L5_ARCHIVED_ORBIT_RECEIPT_SHA256 &&
        (file_hash==L5_ARCHIVED_ORBIT_RECEIPT_SHA256 ||
         bytes2hex(sha256(Neutronics._normalize_crlf!(read(path))))==L5_ARCHIVED_ORBIT_RECEIPT_SHA256)
    payload=verify_l5_oracle_data(role,parsed;archived_orbit)
    payload_hash=role=="orbits" ? orbit_payload_hash : parsed["sha256"]
    gamma_qualified=role=="neutronics" ? get(payload,"whole_gamma1_validated",false) :
        role=="plant_fea" ? get(payload,"whole_gamma2_validated",false) : true
    stale_orbit=archived_orbit && payload["boris_source_sha256"]!=GK.Coils.boris_source_sha256()
    (;schema=payload["schema"],file_hash,payload_hash,gamma_qualified,stale_orbit)
end

function l5_target_review_index(oracles)
    Dict(target=>[oracles[role] for role in roles] for (target,roles) in L5_FULL_REVIEW_PILLARS)
end

function l5_final_sources_match(benchmark_k,regressions)
    sources=get(benchmark_k,"staged_source_sha256",nothing)
    sources isa AbstractDict && !isempty(sources) && sources==get(regressions,"source_sha256",nothing) &&
        get(benchmark_k,"source_tree",nothing)==get(regressions,"source_tree",nothing)
end

function l5_full_attachment_gates(root,attachments,oracles;fast_file_sha::Bool=false)
    gates=Dict("benchmark_k"=>false,"gk_refinement"=>false,"edge_refinement"=>false,"regressions"=>false)
    benchmark_k=nothing
    regressions=nothing
    gk_measurements_completed=false
    edge_measurements_completed=false
    for role in keys(gates)
        haskey(attachments,role) || continue
        path=joinpath(root,attachments[role]["file"])
        if role=="benchmark_k"
            expected=fast_file_sha ? attachments[role]["file_sha256"] : nothing
            if fast_file_sha
                bytes,_=verified_l5_file_bytes(path,expected)
                header=l5_signed_header(bytes,("schema","production_search_qualified","engineering_front_indices"))["payload"]
                header["schema"]=="l5_benchmark_k_discovery_v1" || throw(ArgumentError("Benchmark K schema differs"))
                if header["production_search_qualified"]===false
                    benchmark_k=header
                    continue
                end
            end
            p=Neutronics.read_experiment_receipt(path,"l5_benchmark_k_discovery_v1";
                expected_file_sha256=expected,skip_reprint_if_file_sha_matches=fast_file_sha)
            benchmark_k=p
            rows=p["records"]
            final=findall(r->r["fidelity"]==p["requested_final_fidelity"],rows)
            joint=haskey(p,"engineering_front_indices")
            front,engineering=joint ? benchmark_k_review_indices(rows,final) :
                (final[full_pareto_indices(rows[final])],Int[])
            engineering_pass=!joint || (engineering==p["engineering_front_indices"] &&
                benchmark_k_joint_production_pass(rows,front,engineering))
            families=Set(rows[i]["family"] for i in front)
            review_index=l5_target_review_index(oracles)
            gates[role]=p["production_search_qualified"] && p["l5_full_all_physics_pillars_closed"] &&
                p["full_physics_verified_net_gain"]===FusionConceptStage01.compute_expected_manifest_net_gain(p) &&
                engineering_pass && front==p["front_indices"] && length(front)>=4 && length(families)>=2 &&
                benchmark_k_topologies_pass(rows[front]) &&
                get(p,"requires_same_case_hifi",false) && all(i->full_candidate_conservation_passed(rows[i]) &&
                    benchmark_k_hifi_ready(rows[i]) && rows[i]["mainline_hifi"]["target_review_receipt_index"]==review_index,front)
        elseif role=="regressions"
            p=TOML.parsefile(path)
            regressions=p
            expected=Set(["stage3","stage92","l5_alpha","l5_alpha2a","l5_alpha2b","l5_beta1","l5_beta2","l5_beta3",
                "l5_gamma1","l5_gamma2","l5_full"])
            groups=p["groups"]
            gates[role]=p["schema"]=="l5_full_parallel_regressions_v1" && p["total_suites"]==p["passed_suites"]==11 &&
                length(groups)==11 && Set(g["name"] for g in groups)==expected && all(g->g["passed"],groups)
        else
            p=Edge.read_signed(path,"l5_full_three_grid_convergence_v1")
            kind=role=="gk_refinement" ? "gk" : "edge"
            gates[role]=p["kind"]==kind && p["all_measurements_completed"] && p["all_grids_qualified"] &&
                (kind=="gk" || (p["whole_closed_toroidal_burn_validated"] && closed_burn_production_evidence(p)))
            if kind=="edge"
                edge_measurements_completed=p["kind"]==kind && p["all_measurements_completed"]
            else
                gk_measurements_completed=p["kind"]==kind && p["all_measurements_completed"]
            end
        end
    end
    if gates["benchmark_k"] && gates["regressions"]
        gates["regressions"]=l5_final_sources_match(benchmark_k,regressions)
    end
    joint=benchmark_k!==nothing && haskey(benchmark_k,"engineering_front_indices")
    (;gates,gk_measurements_completed,edge_measurements_completed,joint)
end

function validate_l5_full_gk_pending(pending)
    id=pending["job_id"]
    cpu=pending["cpu_seconds"]
    id isa Integer && !(id isa Bool) && id>0 && pending["lsf_status"]=="RUN" ||
        throw(ArgumentError("the deferred β2 job must have a confirmed running LSF identity"))
    cpu isa Real && !(cpu isa Bool) && isfinite(cpu) && cpu>=0 ||
        throw(ArgumentError("the LSF observation must record finite elapsed CPU seconds"))
    records=pending["records"]
    expected=Set((case,level) for case in 0:3 for level in 0:1)
    length(records)==length(expected) && pending["required_measurements"]==12 &&
        Set((r["payload"]["case_index"],r["payload"]["level"]) for r in records)==expected ||
        throw(ArgumentError("deferral requires verified L0/L1 receipts for all four β2 configurations"))
    first_record=first(records)["payload"]
    all(records) do envelope
        r=envelope["payload"]
        m=r["measurement"]
        r["schema"]=="l5_full_kinetic_convergence_result_v1" && r["kind"]=="gk" && r["status"]=="computed" &&
            r["input_sha256"]==first_record["input_sha256"] && r["source_sha256"]==first_record["source_sha256"] &&
            Receipts.payload_sha256(r)==envelope["sha256"] &&
            (m["case_index"],m["level"])==(r["case_index"],r["level"]) &&
            m["qualified"] && 0<=m["independent_balance"]<1e-6 && iszero(m["numerical_floor_injection_J"])
    end || throw(ArgumentError("invalid saved β2 convergence measurement"))
    true
end

function write_l5_full_gk_pending(output, input_dir; job_id, lsf_status, cpu_seconds)
    records=[TOML.parsefile(joinpath(input_dir,"gk_case0$(case)_level$(level).toml"))
        for case in 0:3 for level in 0:1]
    payload=Dict("schema"=>"l5_full_gk_pending_v1", "job_id"=>job_id,"lsf_status"=>lsf_status,
        "cpu_seconds"=>cpu_seconds,"required_measurements"=>12,"records"=>records)
    validate_l5_full_gk_pending(payload)
    Neutronics.write_experiment_receipt(output,payload)
end

function l5_full_gk_pending(root, attachments)
    haskey(attachments,"gk_refinement_pending") || return false
    path=joinpath(root,attachments["gk_refinement_pending"]["file"])
    validate_l5_full_gk_pending(Neutronics.read_experiment_receipt(path,"l5_full_gk_pending_v1"))
end

function l5_full_manifest_status(root, attachments, gamma_qualified,oracles;fast_file_sha::Bool=false)
    (;gates,gk_measurements_completed,edge_measurements_completed,joint)=l5_full_attachment_gates(root,attachments,oracles;fast_file_sha)
    deferred=!gk_measurements_completed && l5_full_gk_pending(root,attachments)
    kinetic_ready=joint ? gates["gk_refinement"] && gates["edge_refinement"] :
        (gates["gk_refinement"] || deferred) && edge_measurements_completed
    closed=gamma_qualified && kinetic_ready &&
        gates["benchmark_k"] && gates["regressions"]
    (;gates,edge_measurements_completed,deferred,closed)
end

"""Index seven signed receipts already moved into one portable directory."""
function write_l5_full_oracle_manifest(output, files; attachments=Dict{String,String}())
    Set(keys(files))==Set(L5_FULL_ORACLES) || throw(ArgumentError("exactly seven physics receipts required"))
    root=dirname(abspath(output)); entries=Dict{String,Any}()
    all_passed=true
    for (pillar,file) in files
        portable_l5_oracle_name(file) || throw(ArgumentError("oracle must be a portable TOML basename"))
        path=joinpath(root,file)
        verified=verify_l5_oracle_file(pillar,path)
        entries[pillar]=Dict("file"=>file,"file_sha256"=>verified.file_hash,"schema"=>verified.schema,
            "payload_sha256"=>verified.payload_hash)
        all_passed=all_passed && verified.gamma_qualified
    end
    allunique(values(files)) || throw(ArgumentError("each pillar needs its own receipt"))
    ancillary=Dict{String,Any}()
    for (role,file) in attachments
        portable_l5_oracle_name(file) || throw(ArgumentError("attachment must be a portable TOML basename"))
        path=joinpath(root,file);TOML.parsefile(path)
        ancillary[role]=Dict("file"=>file,"file_sha256"=>bytes2hex(open(sha256,path)))
    end
    status=l5_full_manifest_status(root,ancillary,all_passed,entries)
    status.closed && get(verify_l5_oracle_file("orbits",joinpath(root,files["orbits"])),:stale_orbit,false) &&
        throw(ArgumentError("current orbit evidence is required to close a new L5 manifest"))
    payload=Dict("schema"=>L5_FULL_MANIFEST_SCHEMA,"oracles"=>entries,"attachments"=>ancillary,
        "target_review_receipt_index"=>L5_FULL_REVIEW_PILLARS,"gamma_production_qualified"=>all_passed,
        "production_attachment_gates"=>status.gates,"gk_L2_deferred"=>status.deferred,
        "edge_refinement_measurements_completed"=>status.edge_measurements_completed,
        "l5_full_all_physics_pillars_closed"=>status.closed,
        "full_physics_verified_net_gain"=>false)
    Neutronics.write_experiment_receipt(output,payload)
    validate_l5_full_oracle_manifest(output)
end

function validate_l5_full_oracle_manifest(path;fast_file_sha::Bool=true)
    p=Neutronics.read_experiment_receipt(path,L5_FULL_MANIFEST_SCHEMA);root=dirname(abspath(path))
    Set(keys(p["oracles"]))==Set(L5_FULL_ORACLES) && p["target_review_receipt_index"]==L5_FULL_REVIEW_PILLARS ||
        throw(ArgumentError("portable receipt inventory or review index differs"))
    all_passed=true;stale_orbit=false
    for (role,record) in p["oracles"]
        name=record["file"]
        portable_l5_oracle_name(name) || throw(ArgumentError("nonportable oracle path"))
        source=joinpath(root,name)
        verified=verify_l5_oracle_file(role,source;expected_file_hash=record["file_sha256"],fast_file_sha)
        verified.schema==record["schema"] && verified.payload_hash==record["payload_sha256"] ||
            throw(ArgumentError("oracle identity differs"))
        all_passed=all_passed && verified.gamma_qualified
        stale_orbit |= get(verified,:stale_orbit,false)
    end
    for entry in values(p["attachments"])
        name=entry["file"]
        portable_l5_oracle_name(name) || throw(ArgumentError("nonportable attachment path"))
        verified_l5_file_bytes(joinpath(root,name),entry["file_sha256"])
    end
    status=l5_full_manifest_status(root,p["attachments"],all_passed,p["oracles"];fast_file_sha)
    p["production_attachment_gates"]==status.gates && p["gamma_production_qualified"]==all_passed &&
        get(p,"edge_refinement_measurements_completed",status.edge_measurements_completed)==status.edge_measurements_completed &&
        get(p,"gk_L2_deferred",false)==status.deferred && p["l5_full_all_physics_pillars_closed"]==status.closed ||
        error("manifest production qualification differs")
    status.closed && stale_orbit && throw(ArgumentError("closed manifest uses stale orbit evidence"))
    verified=status.closed && FusionConceptStage01.compute_expected_manifest_net_gain(p)
    p["full_physics_verified_net_gain"]===verified || error("invalid external verification flag")
    p
end

"""Build the live shell input on the same radial partition as the neutron map."""
function benchmark_k_mainline_shell_config(design,id)
    C=GK.Coils
    geometry=deepcopy(design.mapping.geometry)
    metric=geometry["metric"]
    if metric=="cylindrical"
        config=C.default_bridge_reference()
        get!(geometry,"neutron_transport",Dict{String,Any}())
        region=C.CylinderRegion(geometry["radius_m"],geometry["length_m"]/2)
        C.bridge_configure_transport!(config,geometry,region,design.mapping.magnet.coils)
    elseif metric=="toroidal"
        root=dirname(dirname(@__DIR__))
        config=TOML.parsefile(joinpath(root,"models","baseline","inductive_engineering_seed.toml"))
        delete!(config,"sol_two_zone")
        config["transport"]["radial_model"]="local_gyro_bohm"
    else
        throw(ArgumentError("unsupported Benchmark K shell geometry: $metric"))
    end
    config["case"]["id"]=id
    config["case"]["name"]="Benchmark K live mainline shell assessment"
    config["geometry"]=geometry
    merge!(config["plasma"],get(design,:mainline_plasma,Dict()))
    config["rf"]["footprint_m"]=0.55geometry["radius_m"]
    edges=design.mapping.shell_geometry.edges
    config["run"]["shells"]=length(edges)-1
    config["run"]["shell_edges_m"]=copy(edges)
    if metric=="toroidal" && iszero(get(geometry,"plasma_current_A",0)) && length(edges)==2
        push!(config["case"]["model_gaps"],"One vacuum shell resolves the traced transform but leaves radial stability gradients unquantified.")
    end
    config
end

"""Bind the measured fuel and auxiliary inputs to the reduced shell window."""
function benchmark_k_bind_mainline_window!(config,window,shell_geometry)
    source=reactor_burn_plant_source(window)
    projected=project_open_burn_shell_start!(config,window.initial_moments,sum(shell_geometry.volumes_m3))
    config["rf"]["power_W"]=source.auxiliary_deposited_W
    for key in ("particles_per_species_s","open_particles_per_species_s")
        config["dt_fuel"][key]=source.injected_tritium_atoms_s
    end
    projected
end

"""Extract the original mainline conservation and boundary evidence."""
function mainline_finite_account_evidence(report)
    ledger=report["system_energy"]
    keys_to_keep=("status","reason","operating_regime","inventories_balance","balance_defect_J","balance_scale_J",
        "initial_inventory_J","final_inventory_J","external_input_J","external_output_J","declared_release_J",
        "release_terms","conservation_admission")
    energy=Dict{String,Any}(key=>ledger[key] for key in keys_to_keep if haskey(ledger,key))
    retain(row,fields)=Dict{String,Any}(key=>row[key] for key in fields if haskey(row,key))
    boundary=report["classified_boundary_ledger"]
    inventory=Dict{String,Any}()
    for (id,row) in report["independent_balances"]
        evidence=retain(row,("status","quantity","unit","relative_defect","scale","note"))
        if haskey(row,"accepted_step_balances")
            checks=row["accepted_step_balances"]
            evidence["accepted_step_count"]=length(checks)
            if !isempty(checks)
                worst=argmax(check->check["relative_defect"],checks)
                evidence["worst_accepted_step"]=retain(worst,
                    ("status","start_time_s","end_time_s","relative_defect"))
            end
        end
        inventory[id]=evidence
    end
    Dict{String,Any}("report_status"=>report["status"],"energy"=>energy,
        "boundary_status"=>get(boundary,"status","unavailable"),
        "boundaries"=>Dict(id=>retain(row,("status","reason","energy_input_J","energy_output_J","domain"))
            for (id,row) in get(boundary,"boundaries",Dict())),
        "inventory"=>inventory,"algebraic"=>report["algebraic_relations"],
        "residuals"=>report["residual_relations"])
end

function replay_mainline_finite_checkpoint(model,task,plan,path)
    F=FusionConceptStage01
    candidate=model.compilation.candidate
    checkpoint=Neutronics.read_experiment_receipt(path,"l5_benchmark_k_mainline_window_checkpoint_v1")
    checkpoint["config_sha256"]==F.discovery_contract_digest(model.config) &&
        checkpoint["candidate_id"]==candidate.id && checkpoint["step_method"]=="implicit_trapezoid" ||
        throw(ArgumentError("mainline checkpoint belongs to a different configuration or step method"))
    rows=checkpoint["steps"]
    times=Float64[row["time_s"] for row in rows]
    length(times)>=2 && iszero(first(times)) && all(>(0),diff(times)) &&
        isapprox(last(times),task.duration_s;rtol=1e-12,atol=0) ||
        throw(ArgumentError("mainline checkpoint does not cover the declared finite window"))
    samples=[F.assemble_residual(candidate,Float64.(row["rate"]),Float64.(row["state"]),time;plan)
        for (row,time) in zip(rows,times)]
    start=first(samples)
    reference=F.initial_state(candidate)
    blocks=filter(b->b.rate_range!==nothing,plan.state_index.blocks)
    all(block->start.y[block.value_range]==reference[block.value_range],blocks) ||
        throw(ArgumentError("mainline checkpoint changes the declared differential initial state"))
    for (previous,next) in zip(@view(samples[1:end-1]),@view(samples[2:end]))
        half_width=(next.time-previous.time)/2
        for block in blocks
            old=previous.y[block.value_range];new=next.y[block.value_range]
            earlier=previous.ydot[block.rate_range];later=next.ydot[block.rate_range]
            factor=half_width/block.rate_conversion
            increment=factor.*(earlier.+later)
            # Roundoff near cancellation depends on both endpoint updates.
            gross_update=abs(factor).*(abs.(earlier).+abs.(later))
            scale=max.(abs.(old),abs.(new),gross_update,floatmin(Float64))
            all(abs.(new.-old.-increment).<=64eps(Float64).*scale) ||
                throw(ArgumentError("mainline checkpoint does not satisfy the saved trapezoid update"))
        end
    end
    scales=F.Solvers.residual_row_scales(candidate,start;plan)
    residuals=[maximum(abs.(sample.residual)./scales) for sample in samples]
    maximum(residuals)<=1e-8 || throw(ArgumentError("mainline checkpoint does not reassemble the solved DAE"))
    trajectory=[F.LawSolveResult(:converged,sample.y,sample.ydot,sample.time,0,defect,sample.residual,
        sample,nothing,NamedTuple[],:implicit_trapezoid) for (sample,defect) in zip(@view(samples[2:end]),@view(residuals[2:end]))]
    snapshot=Dict{String,Any}("trajectory_status"=>"replayed","completed_time_s"=>last(times),
        "step_method"=>"implicit_trapezoid","accepted_steps"=>length(trajectory),
        "maximum_reassembled_residual"=>maximum(residuals),"replay_checkpoint_sha256"=>bytes2hex(open(sha256,path)))
    (;start,trajectory,snapshot)
end

function solve_mainline_finite_window(model,task,plan;tolerance=1e-10)
    F=FusionConceptStage01
    candidate=model.compilation.candidate
    initial=F.Solvers.consistent_initialize(candidate,plan;tolerance,max_iterations=task.max_iterations)
    snapshot=Dict{String,Any}("initialization_status"=>string(initial.status),
        "initialization_iterations"=>initial.iterations,"initialization_residual"=>initial.residual_norm)
    if initial.status!=:converged
        snapshot["reason"]=something(initial.failure,"consistent initialization failed")
        return (;start=nothing,trajectory=nothing,snapshot)
    end
    steps=Ref(0)
    function progress(event)
        event.event in (:physical_step_search_started,:time_error_estimator_step_started) || return
        steps[]<task.max_pulse_step_attempts || throw(F.ConceptStepBudgetExceeded())
        steps[]+=1
    end
    solved=F.solve_trajectory(candidate;plan,y0=initial.y,initial_evaluation=initial.evaluation,
        dt=task.step_s,end_time=task.duration_s,tolerance,step_error_tolerance=1e-6,
        max_iterations=task.max_iterations,adaptive=true,step_method=:implicit_trapezoid,on_search_progress=progress)
    merge!(snapshot,Dict("trajectory_status"=>string(solved.status),"completed_time_s"=>solved.final_time,
        "step_method"=>"implicit_trapezoid","step_attempts"=>steps[],
        "accepted_steps"=>count(step->step.status==:converged,solved.trajectory)))
    if solved.status!=:converged || !isapprox(solved.final_time,task.duration_s;rtol=1e-12,atol=0)
        snapshot["reason"]=something(solved.failure,"trajectory did not reach the declared window")
        return (;start=initial.evaluation,trajectory=nothing,snapshot)
    end
    (;start=initial.evaluation,trajectory=solved.trajectory,snapshot)
end

"""Use the mainline finite trajectory solver at the declared initial state and window."""
function mainline_burn_source_consistency(config,energy,duration_s)
    F=FusionConceptStage01
    measured=F.measured_dt_window(config)
    measured===nothing && return Dict{String,Any}("status"=>"reference_absent","passed"=>false)
    release=get(get(energy,"release_terms",Dict()),"dt_reaction",nothing)
    release isa Real && isfinite(release) && release>0 &&
        isapprox(duration_s,measured.duration_s;rtol=1e-12,atol=0) ||
        return Dict{String,Any}("status"=>"window_or_release_unresolved","passed"=>false)
    power=release/duration_s
    neutron_rate=power/F.DT_RELEASE_ENERGY_J
    relative_power=abs(power/measured.fusion_power_W-1)
    relative_rate=abs(neutron_rate/measured.neutron_source_rate_s-1)
    rtol=get(config["dt_fuel"],"l5_comparison_rtol",0.1)
    rtol isa Real && isfinite(rtol) && 0<rtol<1 || throw(ArgumentError("invalid L5 D–T comparison tolerance"))
    Dict{String,Any}("status"=>"computed","passed"=>max(relative_power,relative_rate)<=rtol,
        "mainline_fusion_power_W"=>power,"mainline_neutron_source_rate_s"=>neutron_rate,
        "l5_fusion_power_W"=>measured.fusion_power_W,"l5_neutron_source_rate_s"=>measured.neutron_source_rate_s,
        "relative_fusion_power_difference"=>relative_power,"relative_neutron_rate_difference"=>relative_rate,"rtol"=>rtol)
end

function mainline_finite_window_assessment(model,task;checkpoint_path=nothing,replay_path=nothing)
    F=FusionConceptStage01
    config=model.config
    compilation=model.compilation
    candidate=compilation.candidate
    plan=F.build_execution_plan(candidate)
    result=replay_path===nothing ? solve_mainline_finite_window(model,task,plan) :
        replay_mainline_finite_checkpoint(model,task,plan,replay_path)
    (;start,trajectory,snapshot)=result
    trajectory===nothing && return (;assessment=nothing,snapshot)
    report=F.evaluate(compilation,start,trajectory)
    conservation=F.concept_conservation(report)
    balance=maximum(conservation)
    if !(balance<1e-6) && replay_path===nothing
        # Small physical fluxes can require a tighter nonlinear solve even
        # when the full-window residual looks acceptable. Apply the same
        # independent inventory and per-step audit to the retry.
        retry=solve_mainline_finite_window(model,task,plan;tolerance=1e-13)
        snapshot["conservation_retry"]=retry.snapshot
        if retry.trajectory!==nothing
            audited=F.evaluate(compilation,retry.start,retry.trajectory)
            finer=F.concept_conservation(audited)
            if maximum(finer)<balance
                start,trajectory,report,conservation=retry.start,retry.trajectory,audited,finer
                balance=maximum(finer)
                snapshot=merge(retry.snapshot,Dict("conservation_retry_from"=>result.snapshot))
            end
        end
    end
    if checkpoint_path!==nothing
        samples=[start;getproperty.(trajectory,:evaluation)]
        checkpoint=Dict("schema"=>"l5_benchmark_k_mainline_window_checkpoint_v1",
            "config_sha256"=>F.discovery_contract_digest(config),"candidate_id"=>candidate.id,
            "step_method"=>string(first(trajectory).step_method),
            "steps"=>[Dict("time_s"=>sample.time,"state"=>sample.y,"rate"=>sample.ydot) for sample in samples])
        Neutronics.write_experiment_receipt(checkpoint_path,checkpoint)
        snapshot["trajectory_checkpoint_file"]=basename(checkpoint_path)
        snapshot["trajectory_checkpoint_sha256"]=bytes2hex(open(sha256,checkpoint_path))
    end
    snapshot["account_evidence"]=mainline_finite_account_evidence(report)
    snapshot["independent_conservation_defect"]=isfinite(balance) ? balance : "unavailable"
    snapshot["operating_regime"]=get(report["system_energy"],"operating_regime","unverified")
    if !(balance<1e-6)
        energy=report["system_energy"]
        detail=get(energy,"reason","window $(conservation.window), inventory $(conservation.inventory), step $(conservation.step_inventory)")
        snapshot["reason"]="finite mainline window did not pass independent conservation ($detail)"
        return (;assessment=nothing,snapshot)
    end
    terminal=last(trajectory).evaluation
    traces=terminal.operator_traces
    trace(id)=traces["semantic_computed_"*id][candidate.operators["semantic_computed_"*id].root]
    vacuum=model.coil===nothing ? F.shell_vacuum_field(config["geometry"],model.geometry) : model.coil.vacuum
    magnetic=F.shell_magnetic_screen(config["geometry"],model.geometry,traces;vacuum)
    magnetic["status"]=="computed" || return (;assessment=nothing,
        snapshot=merge(snapshot,Dict("reason"=>"terminal magnetic assessment is incomplete")))
    profiles=Dict("shell_edges_m"=>model.geometry.edges,"pressure_Pa"=>trace("total_kinetic_pressure"),
        "electron_density_m3"=>trace("electron_density"))
    units=F.Types.SI_BOLTZMANN_J_K/(1e3*F.Types.SI_ELEMENTARY_CHARGE_C)
    temperatures=Dict("electron_keV"=>trace("electron_temperature").*units,"ion_keV"=>trace("ion_temperature").*units)
    readings=get(traces,"semantic_computed_two_zone_sol_state",Dict())
    sol=Dict{String,Any}(k[5:end]=>v for (k,v) in readings if startswith(k,"out."))
    for (key,trace_id) in (("radiated_fraction","bounded_sol_radiation_fraction"),
        ("peak_heat_flux_W_m2","sol_target_total_heat_flux"),("exhaust_power_W","axial_collector_power"))
        haskey(traces,"semantic_computed_"*trace_id) && (sol[key]=trace(trace_id))
    end
    comparison=mainline_burn_source_consistency(config,report["system_energy"],task.duration_s)
    snapshot["coupled_burn_source_comparison"]=comparison
    row=Dict("status"=>"computed","relative_conservation_defect"=>balance,"magnetic"=>[magnetic],
        "equilibrium_inputs"=>profiles,"temperatures"=>temperatures,"sol"=>sol)
    assessment=Dict{String,Any}("id"=>config["case"]["id"],"task"=>collect(string.(F.concept_task_key(task,config))),
        "support"=>[row],"constraints"=>report["physical_constraints"],"model_gaps"=>config["case"]["model_gaps"],
        "capabilities"=>report["capabilities"],"assessment_mode"=>replay_path===nothing ? "mainline_live_solve" : "mainline_replay",
        "mechanism_modules"=>get(compilation.model.physical_task,"mechanism_modules",[]))
    (;assessment,snapshot)
end

"""Export genuine solved mainline support and attach each verification receipt."""
function export_l5_full_bundle(config, assessment, manifest_path, output)
    manifest=validate_l5_full_oracle_manifest(manifest_path)
    output_dir=dirname(abspath(output))
    mkpath(output_dir)
    # Export to a private file and publish only complete, portable mainline input.
    temporary,io=mktemp(output_dir);close(io)
    try
        bundle=FusionConceptStage01.export_hifi_verification_bundle(config,assessment,temporary)
        bind_l5_full_review!(bundle,manifest,manifest_path)
        FusionConceptStage01.write_model_toml(temporary,bundle)
        Base.Filesystem.rename(temporary,output)
        bundle
    finally
        isfile(temporary) && rm(temporary)
    end
end

function bind_l5_full_review!(bundle,manifest,manifest_path)
    isempty(bundle["missing_inputs"]) || throw(ArgumentError("missing mainline verification inputs: "*join(bundle["missing_inputs"],", ")))
    Set(bundle["target_review"])==Set(keys(L5_FULL_REVIEW_PILLARS)) || error("mainline review targets differ")
    bundle["target_review_receipt_index"]=l5_target_review_index(manifest["oracles"])
    bundle["l5_full_oracle_manifest_sha256"]=bytes2hex(open(sha256,manifest_path))
    bundle["l5_full_all_physics_pillars_closed"]=manifest["l5_full_all_physics_pillars_closed"]
    bundle["gk_L2_deferred"]=get(manifest,"gk_L2_deferred",false)
    review=get!(bundle,"hifi_review",Dict{String,Any}())
    review["l5_full_all_physics_pillars_closed"]=manifest["l5_full_all_physics_pillars_closed"]
    bundle["full_physics_verified_net_gain"]=FusionConceptStage01.compute_expected_manifest_net_gain(bundle)
    FusionConceptStage01.require_portable_card(bundle)
    bundle
end

function l5_full_frontier_review(receipt,manifest,manifest_path)
    rows=receipt["records"]
    engineering=get(receipt,"engineering_front_indices",Int[])
    reviews=Dict{String,Any}()
    for i in union(engineering,receipt["front_indices"])
        row=rows[i]
        get!(reviews,row["family"]) do
            bind_l5_full_review!(deepcopy(row["mainline_hifi"]),manifest,manifest_path)
        end
    end
    primary_family=isempty(engineering) ? minimum(keys(reviews)) : rows[first(engineering)]["family"]
    representative=deepcopy(reviews[primary_family])
    representative["topology_front_reviews"]=reviews
    representative
end

function export_l5_full_frontier_review(manifest_path,output)
    manifest=validate_l5_full_oracle_manifest(manifest_path)
    manifest["production_attachment_gates"]["benchmark_k"] || throw(ArgumentError("Benchmark K does not have a qualified HiFi front"))
    root=dirname(abspath(manifest_path))
    kfile=joinpath(root,manifest["attachments"]["benchmark_k"]["file"])
    receipt=Neutronics.read_experiment_receipt(kfile,"l5_benchmark_k_discovery_v1")
    representative=l5_full_frontier_review(receipt,manifest,manifest_path)
    mktemp(dirname(abspath(output))) do path,io
        close(io)
        FusionConceptStage01.write_model_toml(path,representative)
        Base.Filesystem.rename(path,output)
    end
    representative
end
