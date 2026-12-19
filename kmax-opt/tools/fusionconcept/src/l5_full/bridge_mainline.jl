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
    tree=get(benchmark_k,"source_tree","")
    sources isa AbstractDict && !isempty(sources) && sources==get(regressions,"source_sha256",nothing) &&
        occursin(r"^[0-9a-f]{40}$",tree) && tree==get(regressions,"source_tree",nothing)
end

function l5_full_attachment_gates(root,attachments,oracles;fast_file_sha::Bool=false)
    gates=Dict("benchmark_k"=>false,"gk_refinement"=>false,"edge_refinement"=>false,"regressions"=>false)
    benchmark_k=nothing
    gain_witness=nothing
    regressions=nothing
    refinement=Dict{String,Any}()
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
            engineering_pass=joint && (engineering==p["engineering_front_indices"] &&
                benchmark_k_joint_production_pass(rows,front,engineering))
            families=Set(rows[i]["family"] for i in front)
            review_index=l5_target_review_index(oracles)
            witness=benchmark_k_gain_witness(rows,engineering,p["production_search_qualified"] && engineering_pass)
            gates[role]=p["production_search_qualified"] && p["l5_full_all_physics_pillars_closed"] &&
                benchmark_k_gain_matches(p,witness) &&
                engineering_pass && front==p["front_indices"] && length(front)>=4 && length(families)>=2 &&
                benchmark_k_topologies_pass(rows[front]) &&
                get(p,"requires_same_case_hifi",false) && all(i->full_candidate_conservation_passed(rows[i]) &&
                    benchmark_k_live_roundtrip(rows[i]) && rows[i]["mainline_hifi"]["target_review_receipt_index"]==review_index,front)
            gates[role] && (gain_witness=witness)
        elseif role=="regressions"
            p=TOML.parsefile(path)
            regressions=p
            gates[role]=l5_regression_evidence(p)
        else
            p=Edge.read_signed(path,"l5_full_three_grid_convergence_v1")
            refinement[role]=p
            kind=role=="gk_refinement" ? "gk" : "edge"
            gates[role]=p["kind"]==kind && p["all_measurements_completed"] && p["all_grids_qualified"] &&
                (kind=="gk" ? gk_refinement_evidence(p) :
                    (p["whole_closed_toroidal_burn_validated"] && closed_burn_production_evidence(p)))
            if kind=="edge"
                edge_measurements_completed=p["kind"]==kind && p["all_measurements_completed"]
            else
                gk_measurements_completed=p["kind"]==kind && p["all_measurements_completed"]
            end
        end
    end
    if gates["benchmark_k"] && gates["regressions"]
        gates["regressions"]=l5_final_sources_match(benchmark_k,regressions) &&
            l5_regression_evidence(regressions;require_collaboration=true)
        staged=benchmark_k["staged_source_sha256"]
        code=filter(pair->endswith(pair.first,".jl") &&
            (startswith(pair.first,"src/") || startswith(pair.first,"scripts/")),staged)
        for (role,p) in refinement
            gates[role] &= !isempty(code) && code==get(p,"source_sha256",nothing) &&
                get(p,"source_tree",nothing)==benchmark_k["source_tree"]
        end
        if gates["edge_refinement"]
            inputs=get(benchmark_k,"inputs_sha256",Dict())
            gates["edge_refinement"]=all(k->haskey(inputs,k),("L5_BENCHMARK_K_SEEDS","L5_BENCHMARK_K_WINDINGS")) &&
                inputs==get(refinement["edge_refinement"],"inputs_sha256",nothing)
        end
        if gates["gk_refinement"]
            input=get(staged,"src/l5_full/data/kinetic_convergence_inputs.toml",nothing)
            gates["gk_refinement"]=input!==nothing && input==get(refinement["gk_refinement"],"input_sha256",nothing)
        end
    end
    (;gates,gk_measurements_completed,edge_measurements_completed,gain_witness)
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
    (;gates,gk_measurements_completed,edge_measurements_completed,gain_witness)=l5_full_attachment_gates(root,attachments,oracles;fast_file_sha)
    deferred=!gk_measurements_completed && l5_full_gk_pending(root,attachments)
    closed=gamma_qualified && all(values(gates))
    (;gates,edge_measurements_completed,deferred,closed,gain_witness)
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
        "full_physics_verified_net_gain"=>status.closed && status.gain_witness!==nothing)
    status.gain_witness===nothing || (payload["net_gain_witness"]=status.gain_witness)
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
    verified=status.closed && status.gain_witness!==nothing
    get(p,"net_gain_witness",nothing)==status.gain_witness && p["full_physics_verified_net_gain"]===verified ||
        error("invalid external verification flag or candidate witness")
    p
end

# Freeze the request before the solve. A shorter measured suffix can
# still be reviewed but cannot become the installation's requested task.
function benchmark_k_request(design,declaration)
    mission=get(declaration,:comparison_task,nothing)
    mission===nothing || return declaration
    mission=get(declaration,:task,nothing)
    if mission===nothing
        duration_s=design.burn.window.duration
        step_s=something(get(declaration,:mainline_step_s,nothing),duration_s/10)
        mission=FusionConceptStage01.ConceptTask(;duration_s,step_s=min(step_s,duration_s))
    end
    merge(declaration,(;comparison_task=mission))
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
    haskey(get(config,"dt_fuel",Dict()),"external_SOL_neutral_source") &&
        throw(ArgumentError("a resolved atomic valve cannot be merged into the uniform cold feed"))
    haskey(get(config,"beam",Dict()),"kinetic_capture") &&
        throw(ArgumentError("a resolved beam cannot be converted into a uniform RF heater"))
    get(config["dt_fuel"],"cold_inlet_deuterium_fraction",0.5)==0.5 ||
        throw(ArgumentError("a metered isotope split cannot be replaced by a uniform pair source"))
    source=reactor_burn_external_inputs(window)
    isapprox(source.injected_deuterium_atoms_s,source.injected_tritium_atoms_s;rtol=1e-10,atol=0) ||
        throw(ArgumentError("the equal-pair shell feed cannot represent the measured D and T influx"))
    projected=project_open_burn_shell_start!(config,window.initial_moments,sum(shell_geometry.volumes_m3))
    config["rf"]["power_W"]=source.auxiliary_deposited_W
    for key in ("particles_per_species_s","open_particles_per_species_s")
        config["dt_fuel"][key]=source.injected_tritium_atoms_s
    end
    projected
end

"""Extract the original mainline conservation and boundary evidence."""
function mainline_finite_account_evidence(report,task=nothing)
    ledger=report["system_energy"]
    keys_to_keep=("status","reason","operating_regime","inventories_balance","balance_defect_J","balance_scale_J",
        "initial_inventory_J","final_inventory_J","external_input_J","external_output_J","declared_release_J",
        "release_terms","conservation_admission","Q_eng")
    energy=Dict{String,Any}(key=>ledger[key] for key in keys_to_keep if haskey(ledger,key))
    retain(row,fields)=Dict{String,Any}(key=>row[key] for key in fields if haskey(row,key))
    boundary=report["classified_boundary_ledger"]
    if task!==nothing
        meter=FusionConceptStage01.Accounting.finite_electric_observation(report,task)
        meter===nothing || (energy["finite_electric"]=meter)
    end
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

function mainline_moving_flux(config)
    circuit=get(get(config,"radial_dynamics",Dict()),"coaxial_circuit",Dict())
    get(circuit,"work_scheme","endpoint")=="discrete_gradient"
end

function replay_mainline_finite_checkpoint(model,task,plan,path;start_s=0.,observation_start_s=start_s)
    F=FusionConceptStage01
    candidate=model.compilation.candidate
    method=mainline_moving_flux(model.config) ? :backward_euler : :implicit_trapezoid
    checkpoint=Neutronics.read_experiment_receipt(path,"l5_benchmark_k_mainline_window_checkpoint_v1")
    checkpoint["config_sha256"]==F.discovery_contract_digest(model.config) &&
        checkpoint["candidate_id"]==candidate.id && checkpoint["step_method"]==string(method) ||
        throw(ArgumentError("mainline checkpoint belongs to a different configuration or step method"))
    rows=checkpoint["steps"]
    times=Float64[row["time_s"] for row in rows]
    length(times)>=2 && first(times)==start_s && all(>(0),diff(times)) &&
        get(checkpoint,"observation_start_s",0.)==observation_start_s &&
        isapprox(last(times),observation_start_s+task.duration_s;rtol=1e-12,atol=0) ||
        throw(ArgumentError("mainline checkpoint does not cover the declared finite window"))
    samples=[F.assemble_residual(candidate,Float64.(row["rate"]),Float64.(row["state"]),time;plan)
        for (row,time) in zip(rows,times)]
    compensated=any(row->haskey(row,"state_roundoff"),rows)
    if compensated
        method==:implicit_trapezoid && all(row->haskey(row,"state_roundoff"),rows) &&
            iszero(first(rows)["state_roundoff"]) || throw(ArgumentError("invalid initial or partial low state"))
        for (i,ev) in pairs(samples)
            low=Float64.(rows[i]["state_roundoff"])
            length(low)==length(ev.y) && all(isfinite,low) && all(abs.(low).<=eps.(ev.y)) ||
                throw(ArgumentError("invalid compensated checkpoint"))
            all(b->b.rate_range!==nothing || iszero(view(low,b.value_range)),ev.state_index.blocks) ||
                throw(ArgumentError("algebraic checkpoint offset"))
            samples[i]=typeof(ev)(ev.candidate_id,ev.candidate_name,ev.state_index,ev.y,ev.ydot,ev.time,
                ev.residual,ev.residual_by_equation,ev.equation_traces,ev.operator_traces,low)
        end
    end
    start=first(samples)
    reference=F.initial_state(candidate)
    blocks=filter(b->b.rate_range!==nothing,plan.state_index.blocks)
    all(block->start.y[block.value_range]==reference[block.value_range],blocks) ||
        throw(ArgumentError("mainline checkpoint changes the declared differential initial state"))
    for (previous,next) in zip(@view(samples[1:end-1]),@view(samples[2:end]))
        half_width=(next.time-previous.time)/2
        if method==:backward_euler
            isapprox(2half_width,task.step_s;rtol=1e-12) || throw(ArgumentError("changed discrete magnetic clock"))
            F.Solvers.validate_numerical_step_contract(candidate,task.step_s)
        end
        for block in blocks
            old=previous.y[block.value_range];new=next.y[block.value_range]
            earlier=previous.ydot[block.rate_range];later=next.ydot[block.rate_range]
            factor=half_width/block.rate_conversion
            method==:backward_euler && (earlier=later)
            increment=factor.*(earlier.+later)
            # Roundoff near cancellation depends on both endpoint updates.
            gross_update=abs(factor).*(abs.(earlier).+abs.(later))
            scale=max.(abs.(old),abs.(new),gross_update,floatmin(Float64))
            all(abs.(new.-old.-increment).<=64eps(Float64).*scale) ||
                throw(ArgumentError("mainline checkpoint does not satisfy the saved integration rule"))
            if compensated
                diff=next.state_roundoff[block.value_range].-previous.state_roundoff[block.value_range]
                all(abs.((new.-old).+diff.-increment).<=64eps(Float64).*max.(gross_update,abs.(diff),floatmin(Float64))) ||
                    throw(ArgumentError("low state disagrees with the integrated rates"))
            end
        end
    end
    scales=F.Solvers.residual_row_scales(candidate,start;plan)
    residuals=[maximum(abs.(sample.residual)./scales) for sample in samples]
    maximum(residuals)<=1e-8 || throw(ArgumentError("mainline checkpoint does not reassemble the solved DAE"))
    trajectory=[F.LawSolveResult(:converged,sample.y,sample.ydot,sample.time,0,defect,sample.residual,
        sample,nothing,NamedTuple[],method) for (sample,defect) in zip(@view(samples[2:end]),@view(residuals[2:end]))]
    snapshot=Dict{String,Any}("trajectory_status"=>"replayed","completed_time_s"=>last(times),
        "step_method"=>string(method),"accepted_steps"=>length(trajectory),
        "maximum_reassembled_residual"=>maximum(residuals),"replay_checkpoint_sha256"=>bytes2hex(open(sha256,path)))
    (;start,trajectory,snapshot)
end

function solve_mainline_finite_window(model,task,plan;tolerance=1e-10,check_deadline=()->nothing,
        start_s=0.,observation_start_s=start_s,sample_times_s=Float64[],compensate_inventories=false)
    F=FusionConceptStage01
    candidate=model.compilation.candidate
    check_deadline()
    initial=F.Solvers.consistent_initialize(candidate,plan;time=start_s,tolerance,max_iterations=task.max_iterations)
    snapshot=Dict{String,Any}("initialization_status"=>string(initial.status),
        "initialization_iterations"=>initial.iterations,"initialization_residual"=>initial.residual_norm)
    if initial.status!=:converged
        snapshot["reason"]=something(initial.failure,"consistent initialization failed")
        return (;start=nothing,trajectory=nothing,snapshot)
    end
    steps=Ref(0)
    rejected=Dict{String,Any}[]
    snapshot["rejected_steps"]=rejected
    function progress(event)
        if event.event==:rejected_time_step
            push!(rejected,Dict("time_s"=>event.time,"dt_s"=>event.dt,
                "status"=>string(event.status),"reason"=>event.failure))
        end
        event.event in (:physical_step_search_started,:time_error_estimator_step_started) || return
        check_deadline()
        steps[]<task.max_pulse_step_attempts || throw(F.ConceptStepBudgetExceeded())
        steps[]+=1
    end
    end_time=observation_start_s+task.duration_s
    stops=start_s<observation_start_s ? [observation_start_s] : Float64[]
    cycle=F.shell_fixed_cycle(model.config)
    if cycle!==nothing
        boundaries=F.shell_cycle_stops(cycle,end_time;allow_prefix=true)
        append!(stops,filter(t->t>start_s,boundaries))
    end
    append!(stops,F.shell_drive_stops(model.config,start_s,end_time))
    all(t->observation_start_s<t<end_time,sample_times_s) && issorted(sample_times_s) ||
        throw(ArgumentError("sampling instants must lie inside the measured interval"))
    append!(stops,sample_times_s)
    options=if mainline_moving_flux(model.config)
        on_grid(t)=isapprox((t-start_s)/task.step_s,round((t-start_s)/task.step_s);rtol=1e-12)
        all(on_grid,[stops;end_time]) || throw(ArgumentError("moving flux requires grid-aligned drive and phase edges"))
        (;steps=round(Int,(end_time-start_s)/task.step_s),adaptive=false,step_method=:backward_euler)
    else
        (;time_stops=sort!(unique!(stops)),end_time,step_error_tolerance=1e-6,adaptive=true,step_method=:implicit_trapezoid)
    end
    solved=F.solve_trajectory(candidate;plan,y0=initial.y,initial_evaluation=initial.evaluation,
        start_time=start_s,dt=task.step_s,tolerance,max_iterations=task.max_iterations,on_search_progress=progress,
        compensate_inventories,options...)
    merge!(snapshot,Dict("trajectory_status"=>string(solved.status),"completed_time_s"=>solved.final_time,
        "step_method"=>string(options.step_method),"step_attempts"=>steps[],
        "accepted_steps"=>count(step->step.status==:converged,solved.trajectory)))
    if solved.status!=:converged || !isapprox(solved.final_time,end_time;rtol=1e-12,atol=0)
        snapshot["reason"]=something(solved.failure,"trajectory did not reach the declared window")
        if !isempty(solved.trajectory) && last(solved.trajectory).status!=:converged
            failure=last(solved.trajectory)
            scales=F.Solvers.residual_row_scales(candidate,initial.evaluation;plan)
            if length(scales)==length(failure.residual) && all(isfinite,failure.residual)
                offset=0
                rows=Dict{String,Any}()
                for id in plan.equation_ids
                    v=initial.evaluation.residual_by_equation[id]
                    n=v isa Number ? 1 : length(v)
                    ix=offset+1:offset+n
                    rows[id]=Dict("residual"=>failure.residual[ix],"startup_scales"=>scales[ix])
                    offset+=n
                end
                snapshot["failed_trial"]=Dict("at_s"=>failure.time,"iterations"=>failure.iterations,
                    "rows"=>rows,"search_trace"=>[sprint(show,r) for r in failure.trace],
                    "scope"=>"rejected trial, row scales shown at startup for comparison only")
            end
        end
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
    rtol isa Real && isfinite(rtol) && 0<rtol<=0.1 || throw(ArgumentError("invalid L5 D–T comparison tolerance"))
    Dict{String,Any}("status"=>"computed","passed"=>max(relative_power,relative_rate)<=rtol,
        "window_duration_s"=>duration_s,"mainline_minus_l5_release_J"=>release-measured.fusion_power_W*duration_s,
        "mainline_minus_l5_neutron_s"=>neutron_rate-measured.neutron_source_rate_s,
        "mainline_fusion_power_W"=>power,"mainline_neutron_source_rate_s"=>neutron_rate,
        "l5_fusion_power_W"=>measured.fusion_power_W,"l5_neutron_source_rate_s"=>measured.neutron_source_rate_s,
        "relative_fusion_power_difference"=>relative_power,"relative_neutron_rate_difference"=>relative_rate,"rtol"=>rtol)
end

function mainline_finite_window_assessment(model,task;checkpoint_path=nothing,replay_path=nothing,check_deadline=()->nothing,
        observation_start_s=0.,projected_start=false,measure_stability=false,sample_times_s=Float64[])
    isfinite(observation_start_s) && observation_start_s>=0 ||
        throw(ArgumentError("invalid mainline observation origin"))
    start_s=projected_start ? observation_start_s : 0.
    function observed(result)
        result.start.time==observation_start_s && return result.start,result.trajectory
        i=findfirst(step->step.evaluation.time==observation_start_s,result.trajectory)
        i===nothing && throw(ArgumentError("no solved state at the requested observation phase"))
        result.trajectory[i].evaluation,result.trajectory[i+1:end]
    end
    F=FusionConceptStage01
    config=model.config
    compilation=model.compilation
    candidate=compilation.candidate
    plan=F.build_execution_plan(candidate)
    result=replay_path===nothing ? solve_mainline_finite_window(model,task,plan;check_deadline,start_s,observation_start_s,sample_times_s) :
        replay_mainline_finite_checkpoint(model,task,plan,replay_path;start_s,observation_start_s)
    snapshot=result.snapshot
    result.trajectory===nothing && return (;assessment=nothing,snapshot)
    start,trajectory=observed(result)
    selected=result
    stability_duration_s=measure_stability ? task.duration_s : nothing
    report=F.evaluate(compilation,start,trajectory;stability_duration_s)
    conservation=F.concept_conservation(report)
    balance=maximum(conservation)
    if !(balance<1e-6) && replay_path===nothing
        # Small physical fluxes can require a tighter nonlinear solve even
        # when the full-window residual looks acceptable. Apply the same
        # independent inventory and per-step audit to the retry.
        retry=solve_mainline_finite_window(model,task,plan;tolerance=1e-13,check_deadline,start_s,
            observation_start_s,sample_times_s,compensate_inventories=true)
        snapshot["conservation_retry"]=retry.snapshot
        if retry.trajectory!==nothing
            retry_start,retry_steps=observed(retry)
            audited=F.evaluate(compilation,retry_start,retry_steps;stability_duration_s)
            finer=F.concept_conservation(audited)
            if maximum(finer)<balance
                selected=retry
                start,trajectory,report,conservation=retry_start,retry_steps,audited,finer
                balance=maximum(finer)
                snapshot=merge(retry.snapshot,Dict("conservation_retry_from"=>result.snapshot))
            end
        end
    end
    if !isempty(sample_times_s)
        accepted=Set(step.evaluation.time for step in trajectory)
        all(t->t in accepted,sample_times_s) || throw(ArgumentError("missing accepted sampling instant"))
    end
    if checkpoint_path!==nothing
        samples=[selected.start;getproperty.(selected.trajectory,:evaluation)]
        checkpoint=Dict("schema"=>"l5_benchmark_k_mainline_window_checkpoint_v1",
            "config_sha256"=>F.discovery_contract_digest(config),"candidate_id"=>candidate.id,
            "step_method"=>string(first(trajectory).step_method),"observation_start_s"=>observation_start_s,
            "steps"=>[Dict("time_s"=>sample.time,"state"=>sample.y,"rate"=>sample.ydot) for sample in samples])
        if any(s->s.state_roundoff!==nothing,samples)
            for (row,sample) in zip(checkpoint["steps"],samples)
                row["state_roundoff"]=something(sample.state_roundoff,zero(sample.y))
            end
        end
        Neutronics.write_experiment_receipt(checkpoint_path,checkpoint)
        snapshot["trajectory_checkpoint_file"]=basename(checkpoint_path)
        snapshot["trajectory_checkpoint_sha256"]=bytes2hex(open(sha256,checkpoint_path))
    end
    snapshot["account_evidence"]=mainline_finite_account_evidence(report,model.compilation.model.physical_task)
    if mainline_moving_flux(config)
        motion=reactor_absorber_history(model,plan,start,trajectory,snapshot["account_evidence"])
        snapshot["moving_absorber"]=Receipts.portable_mhd(motion)
        if motion.maximum_relative_defect>=1e-10
            snapshot["reason"]="moving electrical, flux or mechanical balance failed"
            return (;assessment=nothing,snapshot)
        end
    end
    snapshot["task_sha256"]=F.concept_task_digest(task,config)
    snapshot["history_start_s"]=start_s
    snapshot["projected_initial_state"]=projected_start
    snapshot["start_s"]=start.time
    snapshot["end_s"]=last(trajectory).evaluation.time
    snapshot["state_change"]=[Dict("operator"=>block.operator_id,"unit"=>block.unit,
        "delta"=>last(trajectory).evaluation.y[block.value_range].-start.y[block.value_range])
        for block in plan.state_index.blocks]
    snapshot["independent_conservation_defect"]=isfinite(balance) ? balance : "unavailable"
    snapshot["operating_regime"]=get(report["system_energy"],"operating_regime","unverified")
    if !(balance<1e-6)
        energy=report["system_energy"]
        detail=get(energy,"reason","window $(conservation.window), inventory $(conservation.inventory), step $(conservation.step_inventory)")
        snapshot["reason"]="finite mainline window did not pass independent conservation ($detail)"
        return (;assessment=nothing,snapshot)
    end
    if get(get(get(config,"dt_fuel",Dict()),"external_SOL_neutral_source",Dict()),"model","")=="finite_neutral_inventory"
        snapshot["neutral_history"]=mainline_neutral_history(model,plan,start,trajectory)
    end
    snapshot["dt_profile"]=mainline_dt_profile(model,start,trajectory,report["system_energy"])
    snapshot["alpha_profile"]=mainline_alpha_profile(model,plan,start,trajectory,snapshot)
    snapshot["service_meters"]=mainline_service_meters(model,start,trajectory,snapshot["account_evidence"])
    terminal=last(trajectory).evaluation
    for (key,sample) in (("dt_start",start),("dt_end",terminal))
        moments=mainline_dt_moments(model,plan,sample)
        moments===nothing || (snapshot[key]=moments)
    end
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
    bundle["gk_L2_deferred"]=get(manifest,"gk_L2_deferred",false)
    review=get!(bundle,"hifi_review",Dict{String,Any}())
    # A component manifest supplies global prerequisites. The candidate still
    # needs a consistent live solve before its own review can claim closure.
    bundle["manifest_physics_pillars_closed"]=manifest["l5_full_all_physics_pillars_closed"]
    measurement=benchmark_k_measurement(bundle)
    live=measurement!==nothing
    local_lower=live ? measurement.lower : nothing
    closed=live && manifest["l5_full_all_physics_pillars_closed"]
    if haskey(review,"candidate_Q_eng_lower") && !live
        review["candidate_Q_eng_lower"]="unknown"
    end
    review["l5_Q_eng_lower"]=closed ? local_lower : "unknown"
    bundle["l5_full_all_physics_pillars_closed"]=review["l5_full_all_physics_pillars_closed"]=closed
    bundle["full_physics_verified_net_gain"]=FusionConceptStage01.compute_expected_manifest_net_gain(bundle)
    FusionConceptStage01.require_portable_card(bundle)
    bundle
end

function l5_full_frontier_review(receipt,manifest,manifest_path)
    rows=receipt["records"]
    engineering=get(receipt,"engineering_front_indices",Int[])
    reviews=Dict{String,Any}()
    witness=get(receipt,"net_gain_witness",nothing)
    order=witness===nothing ? engineering : union([witness["record_index"]],engineering)
    for i in union(order,receipt["front_indices"])
        row=rows[i]
        get!(reviews,row["family"]) do
            benchmark_k_meter_matches(row) || throw(ArgumentError("frontier row and original paired meter disagree"))
            bind_l5_full_review!(deepcopy(row["mainline_hifi"]),manifest,manifest_path)
        end
    end
    primary_family=isempty(order) ? minimum(keys(reviews)) : rows[first(order)]["family"]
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

"""Compare measured incident RF energies. Keep steady plant rates separate from transient meters."""
# Compare the independently solved conserved fields, in extensive units.
# In particular, the neutron rate inferred from D-T energy release is not
# a second dynamic observable. The shell helium store includes fast births.
function mainline_dt_moments(model,plan,sample)
    haskey(model.config,"dt_fuel") || return nothing
    ids=("deuterium","tritium","helium","electron_energy","ion_energy")
    blocks=plan.state_blocks_by_id
    all(k->haskey(blocks,"semantic_state_"*k),ids) || return nothing
    V=model.geometry.volumes_m3
    trace="semantic_computed_electron_density"
    haskey(sample.operator_traces,trace) || return nothing
    electrons=sample.operator_traces[trace][model.compilation.candidate.operators[trace].root]
    fields=Dict(id=>V.*sample.y[blocks["semantic_state_"*id].value_range] for id in ids)
    fields["electron"]=V.*electrons
    fields
end

function burn_dt_moments(rows)
    all(r->r["species"]==string.(collect(Edge.species_ids)),rows) ||
        throw(ArgumentError("cannot equate different kinetic populations"))
    amounts(f)=[r["volume_m3"]*f(r) for r in rows]
    Dict("deuterium"=>amounts(r->r["density_m3"][1]),
        "tritium"=>amounts(r->r["density_m3"][2]),
        "helium"=>amounts(r->r["density_m3"][3]+r["fast_alpha_density_m3"]),
        "electron"=>amounts(r->r["density_m3"][4]),
        "electron_energy"=>amounts(r->r["kinetic_energy_J_m3"][4]),
        "ion_energy"=>amounts(r->sum(r["kinetic_energy_J_m3"][1:3])))
end

"""Independent reaction counts from the same quadrature as the accepted semantic trajectory."""
function mainline_dt_profile(model,start,trajectory,ledger)
    F=FusionConceptStage01
    gap(reason)=Dict{String,Any}("status"=>"unavailable","reason"=>reason)
    release=get(get(ledger,"release_terms",Dict()),"dt_reaction",nothing)
    release isa Real && isfinite(release) && release>=0 || return gap("missing D-T release")
    process=get(model.compilation.source_map["processes"],"dt_reaction",nothing)
    process===nothing && return gap("missing D-T process")
    op=process["model_operator"]
    root=model.compilation.candidate.operators[op].root
    samples=[start;getproperty.(trajectory,:evaluation)]
    volumes=model.geometry.volumes_m3
    counts=zeros(length(volumes))
    for (i,step) in enumerate(trajectory)
        for (sample,dt) in F.Accounting._sem_step_quadrature(samples,i+1,step.step_method)
            rate=get(get(sample.operator_traces,op,Dict()),root,nothing)
            rate isa AbstractVector && length(rate)==length(volumes) && all(x->isfinite(x)&&x>=0,rate) ||
                return gap("missing or invalid local D-T rates")
            counts .+= dt .* volumes .* rate
        end
    end
    isapprox(sum(counts)*F.DT_RELEASE_ENERGY_J,release;rtol=1e-10,atol=0) ||
        return gap("local D-T counts do not recover the measured release")
    Dict{String,Any}("status"=>"computed","counts"=>counts,"volumes_m3"=>collect(volumes))
end

"""Integrate the fast stores and their own slowing and loss operators.

These are separate from both the D-T release and the neutron source.
Use only fixed shell volumes here. A missing loss mechanism is not a
measurement of zero loss.
"""
function mainline_alpha_profile(model,plan,start,trajectory,snapshot)
    F=FusionConceptStage01
    gap(s)=Dict{String,Any}("status"=>"unavailable","reason"=>s)
    reaction=snapshot["dt_profile"]
    get(reaction,"status","")=="computed" || return gap("no local D-T births")
    haskey(model.config,"radial_dynamics") && return gap("moving alpha control volumes")
    blocks=plan.state_blocks_by_id
    V=model.geometry.volumes_m3
    states=String[]
    losses=String[]
    for (group,port) in (("alpha_energy",nothing),("ripple_trapped_alpha","ripple_alpha_loss"),
                          ("open_loss_cone_alpha","axial_alpha_loss"))
        haskey(blocks,"semantic_state_"*group) || continue
        push!(states,group)
        port===nothing || push!(losses,port)
    end
    "alpha_energy" in states || return gap("missing alpha energy inventory")
    ops=model.compilation.candidate.operators
    samples=[start;getproperty.(trajectory,:evaluation)]
    function integrate(id)
        op="semantic_computed_"*id
        haskey(ops,op) || return nothing
        root=ops[op].root
        J=zeros(length(V))
        for (i,step) in enumerate(trajectory)
            for (sample,dt) in F.Accounting._sem_step_quadrature(samples,i+1,step.step_method)
                local_W=get(get(sample.operator_traces,op,Dict()),root,nothing)
                local_W isa AbstractVector && length(local_W)==length(V) &&
                    all(x->isfinite(x) && x>=0,local_W) || return nothing
                J .+= dt .* V .* local_W
            end
        end
        J
    end
    channels=Dict("birth"=>reaction["counts"].*F.DT_ALPHA_ENERGY_J)
    for species in ("electron","ion")
        rows=[integrate(k*"_to_"*species) for k in states]
        any(isnothing,rows) && return gap("missing alpha slowing into "*species)
        channels[species]=reduce(+,rows)
    end
    ports=snapshot["account_evidence"]["boundaries"]
    for port in losses
        row=integrate(port*"_power_density")
        meter=get(get(ports,port,Dict()),"energy_output_J",nothing)
        row!==nothing && F.card_number(meter) && isapprox(sum(row),meter;rtol=1e-10,atol=0) ||
            return gap("lost alpha quadrature differs from "*port)
        channels["escape"]=haskey(channels,"escape") ? channels["escape"].+row : row
    end
    function stored(sample)
        sum(V .* sample.y[blocks["semantic_state_"*k].value_range] for k in states)
    end
    channels["storage_change"]=stored(last(samples)).-stored(start)
    all(v->all(isfinite,v),values(channels)) || return gap("invalid alpha measurements")
    Dict{String,Any}("status"=>"computed","channels_J"=>channels,"loss_ports"=>losses,
        "stores"=>states,"scope"=>"fixed shell volumes, fast alpha kinetic energy")
end

function compare_alpha_profile(snapshot,w)
    gap(s)=Dict{String,Any}("status"=>"unavailable","reason"=>s)
    main=get(snapshot,"alpha_profile",Dict())
    get(main,"status","")=="computed" || return gap(get(main,"reason","missing fast alpha history"))
    seed=get(w,:initial_shell_moments,nothing)
    steps=get(w,:step_observations,nothing)
    seed!==nothing && !isempty(seed) && steps!==nothing && !isempty(steps) ||
        return gap("missing spatial burn history")
    n=length(seed)
    all(s->length(get(s,:shell_observations,()))==n &&
        all(x->x[2].shell==x[1],enumerate(s.shell_observations)),steps) ||
        return gap("inconsistent kinetic shell order")
    cols=main["channels_J"]
    all(v->length(v)==n,values(cols)) || return gap("different alpha grids")
    L5=Dict{String,Vector{Float64}}()
    for (tag,field) in (("electron",:alpha_electron_J),("ion",:alpha_ion_J),
            ("escape",:alpha_escape_J),("birth",:alpha_energy_J))
        amounts=[sum(getproperty(s.shell_observations[i],field) for s in steps) for i in 1:n]
        measured=tag=="birth" ? w.alpha_birth_power_W*w.duration_s : sum(getproperty(s,field) for s in steps)
        all(x->isfinite(x) && x>=0,amounts) && isapprox(sum(amounts),measured;rtol=1e-10,atol=0) ||
            return gap("inconsistent kinetic alpha channel "*tag)
        L5[tag]=amounts
    end
    stored(r)=r["fast_alpha_energy_J_m3"]*r["volume_m3"]
    L5["storage_change"]=[stored(row.inventory)-stored(seed[i]) for (i,row) in enumerate(last(steps).shell_observations)]
    all(isfinite,L5["storage_change"]) || return gap("invalid L5 fast inventory")
    diff=Dict(k=>v.-L5[k] for (k,v) in cols)
    Dict{String,Any}("status"=>"computed","unit"=>"J","mainline"=>cols,"l5"=>L5,
        "mainline_minus_l5"=>diff,"maximum_absolute"=>Dict(k=>maximum(abs,v) for (k,v) in diff),
        "l5_only"=>sort!(collect(setdiff(keys(L5),keys(cols)))),
        "scope"=>"finite-window fast alpha energies on corresponding shells; no model-error enclosure")
end

function mainline_neutral_history(model,plan,start,trajectory)
    F=FusionConceptStage01
    samples=[start;getproperty.(trajectory,:evaluation)]
    volumes=model.geometry.volumes_m3
    blocks=plan.state_blocks_by_id
    inventory(sample,key)=dot(volumes,view(sample.y,blocks["semantic_state_"*key].value_range))
    function amounts(id)
        op=model.compilation.source_map["processes"][id]["model_operator"]
        root=model.compilation.candidate.operators[op].root
        [sum(dt*dot(volumes,sample.operator_traces[op][root])
            for (sample,dt) in F.Accounting._sem_step_quadrature(samples,i+1,step.step_method))
            for (i,step) in enumerate(trajectory)]
    end
    valve=amounts("external_SOL_neutral_in_port")
    admitted=sum(valve)
    function outer(sample,id)
        key="semantic_computed_"*id
        v=sample.operator_traces[key][model.compilation.candidate.operators[key].root]
        v isa Real ? v : last(v)
    end
    function electronic_state(sample)
        Dict("Te_eV"=>outer(sample,"electron_temperature")*F.Types.SI_BOLTZMANN_J_K/F.Types.SI_ELEMENTARY_CHARGE_C,
            "ne_m3"=>outer(sample,"electron_density"),"ion_s_inv"=>outer(sample,"neutral_ion_frequency"))
    end
    states=electronic_state.(samples)
    steps=[Dict{String,Any}("start_s"=>samples[i].time,"end_s"=>samples[i+1].time,
        "initial_electrons"=>states[i],"final_electrons"=>states[i+1],
        "step_method"=>String(trajectory[i].step_method),"admitted_pairs"=>valve[i]) for i in eachindex(valve)]
    result=Dict{String,Any}("admitted_pairs"=>admitted,"status"=>"computed","steps"=>steps)
    work=[amounts("neutral_cx_"*cold*"_"*donor*"_work") for cold in ("D","T"), donor in ("D","T")]
    sinks=("ionization","pump","wall","escape")
    fast_heat=Dict(path=>amounts("neutral_fast_excess_"*path*(path=="ionization" ? "" : "_port")) for path in sinks)
    prior=inventory(start,"neutral_fast_excess")
    max_error=0.
    for (i,row) in pairs(steps)
        current=inventory(samples[i+1],"neutral_fast_excess")
        given=sum(x[i] for x in work)
        emitted=sum(x[i] for x in values(fast_heat))
        max_error=max(max_error,abs(prior+given-current-emitted)/max(prior+given,current+emitted,floatmin(Float64)))
        row["fast_energy_J"]=Dict("before"=>prior,"after"=>current,"from_ions"=>given,
            (k=>fast_heat[k][i] for k in sinks)...)
        prior=current
    end
    result["maximum_energy_defect"]=max_error
    for (label,other,target) in (("D","T","deuterium"),("T","D","tritium"))
        initial=sum(inventory(start,p*label) for p in ("mobile_","fast_neutral_","wall_"))
        fast=inventory(last(samples),"fast_neutral_"*label)
        mobile=inventory(last(samples),"mobile_"*label)+fast
        wall=inventory(last(samples),"wall_"*label)
        loss=[amounts("neutral_"*k*"_"*label).+amounts("neutral_fast_"*k*"_"*label)
            for k in ("ionization","pump","escape")]
        gain=amounts("neutral_cx_"*label*"_"*other)
        donor=amounts("neutral_cx_"*other*"_"*label)
        self=amounts("neutral_cx_"*label*"_"*label)
        function donor_state(s)
            n=last(view(s.y,blocks["semantic_state_"*target].value_range))
            (;density_m3=n,temperature_K=outer(s,"ion_temperature"),cx_s_inv=outer(s,"neutral_cx_frequency_"*label))
        end
        for (i,row) in pairs(steps)
            cold=inventory(samples[i+1],"mobile_"*label)
            hot=inventory(samples[i+1],"fast_neutral_"*label)
            row[label]=Dict{String,Any}("mobile_atoms"=>cold+hot,"wall_atoms"=>inventory(samples[i+1],"wall_"*label),
                "cold_atoms"=>cold,"fast_atoms"=>hot,"cx_self"=>self[i],"cx_gain"=>gain[i],"cx_donor"=>donor[i],
                "cx_net_ions"=>gain[i]-donor[i],"ionized"=>loss[1][i],"pump"=>loss[2][i],"escape"=>loss[3][i],
                "donor_before"=>Receipts.portable_mhd(donor_state(samples[i])),
                "donor_after"=>Receipts.portable_mhd(donor_state(samples[i+1])))
        end
        ion,pump,escape=sum.(loss)
        swap=sum(gain.-donor)
        residual=initial+admitted-mobile-wall-ion-swap-pump-escape
        result[label]=Dict("initial_atoms"=>initial,"final_mobile_atoms"=>mobile,"final_wall_atoms"=>wall,
            "ionized_atoms"=>ion,"cx_net_ions"=>swap,"effective_ions"=>ion+swap,"pump_atoms"=>pump,"escape_atoms"=>escape,
            "relative_defect"=>abs(residual)/max(initial+admitted,floatmin(Float64)))
    end
    result
end

# Compare only whole accepted steps on a common clock. In particular a
# shut valve can leave mobile atoms which continue to ionize. Neither a
# uniform split nor a time shift of the other solver's sinks is justified.
function neutral_common_intervals(gas,rows)
    steps=gas["steps"]
    i=j=1
    equal(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
    intervals=Dict{String,Any}[]
    while i<=length(steps) && j<=length(rows)
        first_i,first_j=i,j
        t=steps[i]["start_s"]
        equal(t,rows[j].time_start_s) || throw(ArgumentError("different neutral time origins"))
        while !equal(steps[i]["end_s"],rows[j].time_end_s)
            if steps[i]["end_s"]<rows[j].time_end_s
                i<length(steps) && equal(steps[i]["end_s"],steps[i+1]["start_s"]) ||
                    throw(ArgumentError("incomplete mainline neutral clock"))
                i+=1
            else
                j<length(rows) && equal(rows[j].time_end_s,rows[j+1].time_start_s) ||
                    throw(ArgumentError("incomplete kinetic neutral clock"))
                j+=1
            end
        end
        segment=view(steps,first_i:i)
        states=[last(rows[k].shell_observations).neutral for k in first_j:j]
        entry=Dict{String,Any}("start_s"=>t,"end_s"=>steps[i]["end_s"],
            "mainline_steps"=>length(segment),"l5_steps"=>length(states),
            "mainline_admitted_pairs"=>sum(s["admitted_pairs"] for s in segment),
            "l5_admitted_pairs"=>sum(s[1].admitted for s in states))
        for (k,label) in enumerate(("D","T"))
            entry[label]=Dict(key=>sum(s[label][key] for s in segment)-
                sum(getproperty(s[k],Symbol(key)) for s in states) for key in ("ionized","pump","escape"))
            entry[label]["cx_net_ions"]=sum(s[label]["cx_net_ions"] for s in segment)-
                sum(neutral_swap(s[k]) for s in states)
            entry[label]["effective_ions"]=entry[label]["ionized"]+entry[label]["cx_net_ions"]
            entry[label]["mobile_atoms"]=steps[i][label]["mobile_atoms"]-sum(last(states)[k].after[1:2])
            entry[label]["wall_atoms"]=steps[i][label]["wall_atoms"]-last(states)[k].after[3]
        end
        push!(intervals,entry)
        i+=1;j+=1
    end
    i==length(steps)+1 && j==length(rows)+1 && !isempty(intervals) ||
        throw(ArgumentError("unmatched neutral steps"))
    intervals
end

# Telescoping difference in ionized atoms on whole accepted steps. The
# volume term is a change of coordinates at conserved particle count.
# The remaining mobile exposure includes time quadrature and transport.
function neutral_exposure_terms(main,windows,history,projection)
    steps=main["steps"]
    ratio=last(projection["initial_shell_sources"])["volume_m3"]/last(projection["actual_shell_volumes_m3"])
    isfinite(ratio) && ratio>0 || throw(ArgumentError("invalid neutral projection volume"))
    function frequency(n,T)
        isfinite(n) && n>0 && 1<=T<=2e4 || throw(DomainError((n,T),"neutral electron state"))
        u=13.6/T
        n*2.91e-14*u^0.39*exp(-u)/(.232+u)
    end
    function check(x,y)
        isapprox(x,y;rtol=1e-10,atol=0) || throw(ArgumentError("inconsistent neutral electron exposure"))
    end
    length(windows)==length(history)>0 || throw(ArgumentError("unaligned neutral exposure"))
    out=Dict{String,Any}("analytic_to_mesh_volume"=>ratio)
    for (k,label) in enumerate(("D","T"))
        # The current finite-neutral contract starts both stores empty.
        iszero(main[label]["initial_atoms"]) || throw(ArgumentError("unknown initial mobile fraction"))
        mobile=0.
        i=1
        terms=map(eachindex(windows)) do j
            window=windows[j]
            window["l5_steps"]==1 || throw(ArgumentError("unresolved kinetic interval"))
            state=history[j][k]
            rate=frequency(state["ne_m3"],state["Te_eV"])
            check(rate,state["ion_s_inv"])
            exposure=volume=density=temperature=0.
            for p in i:i+window["mainline_steps"]-1
                s=steps[p]
                dt=s["end_s"]-s["start_s"]
                mode=s["step_method"]
                dt>0 && mode in ("backward_euler","implicit_trapezoid") ||
                    throw(ArgumentError("unknown neutral quadrature"))
                p==1 || steps[p-1]["final_electrons"]==s["initial_electrons"] ||
                    throw(ArgumentError("discontinuous neutral electrons"))
                right=s[label]["mobile_atoms"]
                left_weight=mode=="backward_euler" ? 0. : dt/2
                count=0.
                for (q,m) in ((s["initial_electrons"],left_weight*mobile),
                        (s["final_electrons"],(dt-left_weight)*right))
                    u=frequency(q["ne_m3"],q["Te_eV"])
                    check(u,q["ion_s_inv"])
                    y=frequency(state["ne_m3"],q["Te_eV"])
                    count+=m*u
                    volume+=m*(u-u*ratio)
                    density+=m*(u*ratio-y)
                    temperature+=m*(y-rate)
                    exposure+=m
                end
                check(count,s[label]["ionized"])
                mobile=right
            end
            i+=window["mainline_steps"]
            Dict("volume"=>volume,"electron_n"=>density,"electron_T"=>temperature,
                "mobile"=>rate*exposure-state["ionized"])
        end
        i==length(steps)+1 || throw(ArgumentError("incomplete neutral exposure"))
        out[label]=Dict("intervals"=>terms,
            "l1_terms"=>sum(sum(abs,values(x)) for x in terms),
            "l1_observed"=>Dict(key=>sum(abs(w[label][key]) for w in windows)
                for key in ("ionized","pump","escape","mobile_atoms","wall_atoms")))
    end
    out
end

function compare_neutral_history(snapshot,w,config)
    gas=get(snapshot,"neutral_history",nothing)
    actual=neutral_transfer(w)
    (gas===nothing || actual===nothing) && return Dict("passed"=>false,"reason"=>"missing neutral window")
    same=isapprox(gas["admitted_pairs"],actual.admitted;rtol=1e-10,atol=0)
    residual=max(gas["maximum_energy_defect"],maximum(gas[k]["relative_defect"] for k in ("D","T")))
    diff=[gas[k]["ionized_atoms"]-actual.ionized[i] for (i,k) in pairs(actual.species)]
    intervals=neutral_common_intervals(gas,w.step_observations)
    aligned=all(r->r["l5_steps"]==1 && isapprox(r["mainline_admitted_pairs"],r["l5_admitted_pairs"];
        rtol=1e-10,atol=0.),intervals)
    projection=get(w,:initial_projection,nothing)
    evidence=Dict{String,Any}()
    if aligned && projection!==nothing && haskey(projection,"actual_shell_volumes_m3")
        history=[Receipts.portable_mhd(last(r.shell_observations).neutral) for r in w.step_observations]
        evidence["exposure_difference_atoms"]=neutral_exposure_terms(gas,intervals,history,projection)
        drive=get(get(w.fuel_input,"drives",Dict()),"atomic_gas",nothing)
        if drive!==nothing
            evidence["transfer_support"]=try
                Receipts.portable_mhd(neutral_support_audit(gas,intervals,history,drive,projection))
            catch err
                err isa Union{ArgumentError,DomainError,KeyError} || rethrow()
                Dict("status"=>"unavailable","reason"=>sprint(showerror,err))
            end
        end
    end
    Dict{String,Any}(evidence...,"passed"=>same && aligned && residual<1e-6,"mainline"=>gas,"l5"=>Receipts.portable_mhd(actual),
        "common_intervals_mainline_minus_l5_atoms"=>intervals,
        "mainline_minus_l5_ionized_atoms"=>diff,"same_admission"=>same,
        "mainline_minus_l5_effective_ions"=>[gas[k]["effective_ions"]-actual.effective_ions[i]
            for (i,k) in pairs(actual.species)],
        "scope"=>"same measured admission and independent storage balance; evolving shell and kinetic electron states, model error uncalibrated")
end

function compare_dt_profile(snapshot,w;rtol=0.1)
    gap(reason)=Dict{String,Any}("status"=>"unavailable","reason"=>reason)
    main=get(snapshot,"dt_profile",Dict())
    get(main,"status",nothing)=="computed" || return gap(get(main,"reason","missing mainline profile"))
    seed=get(w,:initial_shell_moments,nothing)
    rates=get(w,:shell_neutron_rates_s,nothing)
    (rates===nothing || seed===nothing) && return gap("no spatial kinetic source history")
    a=main["counts"]./w.duration_s
    main_V=main["volumes_m3"]
    kinetic_V=[s["volume_m3"] for s in seed]
    length(a)==length(rates)==length(main_V)==length(kinetic_V)>0 &&
        all(v->all(x->isfinite(x) && x>=0,v),(a,rates)) &&
        all(v->all(x->isfinite(x) && x>0,v),(main_V,kinetic_V)) ||
        return gap("inconsistent spatial source grid")
    isapprox(sum(rates),w.source_rate_s;rtol=1e-12,atol=0) ||
        return gap("shell neutron history does not recover the measured source")
    0<rtol<=0.1 || throw(ArgumentError("invalid spatial D-T comparison tolerance"))
    delta=a.-rates
    # Apply the existing L5 denominator to each extensive shell rate.
    # A zero reference admits exactly zero. Keep density differences separate.
    local_error=[iszero(y) ? (iszero(x) ? 0. : "undefined") : abs(x/y-1) for (x,y) in zip(a,rates)]
    # Compare extensive rates in matched nested shells. The transport mesh
    # is faceted, so its physical volumes need not equal the analytic ones.
    Dict{String,Any}("status"=>"computed","unit"=>"1/s","mainline_volumes_m3"=>main_V,
        "l5_volumes_m3"=>kinetic_V,"relative_by_shell"=>local_error,"rtol"=>rtol,
        "passed"=>all(x->x isa Real && x<=rtol,local_error),
        "density_difference_m3_s"=>a./main_V.-rates./kinetic_V,"mainline"=>a,"l5"=>rates,"mainline_minus_l5"=>delta,
        "max_abs"=>maximum(abs,delta),"l1_abs"=>sum(abs,delta),
        "l1_relative"=>w.source_rate_s>0 ? sum(abs,delta)/w.source_rate_s : "undefined")
end

function compare_dt_moments(snapshot,w,config)
    gap(reason)=Dict{String,Any}("passed"=>false,"status"=>reason)
    a=get(snapshot,"dt_start",nothing)
    b=get(snapshot,"dt_end",nothing)
    (a===nothing || b===nothing) && return gap("missing mainline thermal inventory")
    seed=get(w,:initial_shell_moments,nothing)
    rows=get(w,:step_observations,[])
    isempty(rows) && return gap("missing kinetic trajectory")
    spatial=seed!==nothing
    if spatial
        lastrow=get(last(rows),:shell_observations,nothing)
        lastrow===nothing && return gap("missing final shell inventories")
        all(x->x[1]==x[2].shell,enumerate(lastrow)) || return gap("inconsistent shell order")
        c=burn_dt_moments(seed)
        d=burn_dt_moments(getproperty.(lastrow,:inventory))
    else
        c=burn_dt_moments([w.initial_moments])
        d=burn_dt_moments([w.terminal_inventory_moments])
    end
    tolerance=get(get(config,"dt_fuel",Dict()),"l5_comparison_rtol",0.1)
    tolerance isa Real && 0<tolerance<=0.1 || throw(ArgumentError("invalid kinetic comparison tolerance"))
    errors=Dict{String,Float64}()
    differences=Dict{String,Any}()
    reduce_field(x)=spatial ? x : [sum(x)]
    for id in keys(c)
        x,y=reduce_field(a[id]),reduce_field(b[id])
        u,v=c[id],d[id]
        length(x)==length(y)==length(u)==length(v)>0 || return gap("unmatched shell dimensions")
        all(z->all(t->isfinite(t) && t>=0,z),(x,y,u,v)) || return gap("unphysical thermal inventory")
        # Normalise by the measured inventory envelope, not the net
        # increment, which may vanish at steady state. Sum absolute shell
        # errors before reducing so opposite drifts cannot cancel.
        scale=max(sum(u),sum(v),floatmin(Float64))
        delta=(y.-x).-(v.-u)
        error=max(sum(abs,x.-u),sum(abs,y.-v),sum(abs,delta))/scale
        isfinite(error) || return gap("unresolved kinetic inventory scale")
        errors[id]=error
        differences[id]=Dict("mainline_start"=>x,"mainline_end"=>y,"l5_start"=>u,"l5_end"=>v,
            "mainline_minus_l5_change"=>delta,"unit"=>endswith(id,"_energy") ? "J" : "particles")
    end
    Dict{String,Any}("status"=>"computed","scope"=>spatial ? "shells" : "volume_integral",
        "relative_inventory_error"=>errors,"fields"=>differences,"rtol"=>tolerance,
        "passed"=>maximum(values(errors))<=tolerance)
end

"""Split the actual mainline auxiliary port on the accepted quadrature.

Keep the reduced pumping law distinct from the independently solved
pressure losses. The measured integral must recover the original port
before any of its terms can be compared with L5.
"""
function mainline_service_meters(model,start,trajectory,account)
    F=FusionConceptStage01
    gap(s)=Dict{String,Any}("status"=>"unavailable","reason"=>s)
    electric=get(account["energy"],"finite_electric",Dict())
    get(electric,"metering","")=="plant_conversions" || return gap("missing conversion meters")
    meters=electric["meters"]
    aux=meters["auxiliary"]
    other=setdiff(keys(aux),["plant_auxiliary"])
    haskey(aux,"plant_auxiliary") && (isempty(other) || (mainline_moving_flux(model.config) &&
        all(k->k in ("pinch_circuit_supply","radial_actuator_supply") ||
            (k=="sheet_winding_supply" && haskey(model.config["radial_dynamics"],"winding_sheet")),other))) ||
        return gap("plant utility port not separately measured")
    plant=get(model.config,"plant",nothing)
    plant===nothing && return gap("missing mainline service declaration")
    magnet=F.shell_magnet_engineering(model.config["geometry"],model.geometry)
    magnet===nothing && return gap("magnetic draw is not resolved into installed windings and refrigeration")
    dt=last(trajectory).evaluation.time-start.time
    dt>0 || return gap("empty service interval")
    samples=[start;getproperty.(trajectory,:evaluation)]
    pumping=coil=0.
    nuclear=nothing
    for (i,step) in enumerate(trajectory)
        for (sample,weight) in F.Accounting._sem_step_quadrature(samples,i+1,step.step_method)
            nodes=get(sample.operator_traces,"semantic_computed_auxiliary_dissipation",nothing)
            nodes===nothing && return gap("missing service trace")
            p=get(nodes,"pumps",nothing)
            F.card_number(p) && p>=0 || return gap("invalid pumping draw")
            pumping+=weight*p
            present=haskey(nodes,"cryogenic_demand")
            nuclear===nothing && (nuclear=present)
            nuclear==present || return gap("winding cooling changed scope")
            if present
                cold=nodes["cryogenic_demand"]
                F.card_number(cold) && cold>=0 || return gap("invalid winding cooling draw")
                coil+=weight*cold
            end
        end
    end
    loads=Dict("coolant_pumping"=>pumping,"winding_ohmic"=>magnet.ohmic*dt,
        "cryogenic_refrigeration"=>magnet.cold_static_W*magnet.refrigeration_ratio*dt+coil)
    lead=F.fixed_lead_service_W(magnet)
    lead>0 && (loads["current_leads"]=lead*dt)
    if haskey(plant,"utilities_W")
        for key in ("tritium_processing","vacuum","utilities")
            loads[key=="utilities" ? "plant_utilities" : key]=plant[key*"_W"]*dt
        end
    else
        loads["fixed_services"]=F.shell_fixed_services_W(plant)*dt
    end
    subtotal=sum(values(loads))
    isapprox(subtotal,aux["plant_auxiliary"];rtol=1e-10,atol=0) ||
        return gap("service quadrature does not reproduce the metered utility port")
    for k in other
        loads[k]=aux[k]
    end
    # Resolve conditioned fuel independently from the remaining drive inputs.
    def=model.compilation.model.physical_task["system_energy_contract"]["engineering_gain"]
    wall=F.Accounting._plant_efficiency(def,"wall_plug_efficiency").nominal
    fuel=Set(get(def,"conditioned_fuel_enthalpy_inputs",String[]))
    draw=Dict(id=>v/wall for (id,v) in meters["drive"])
    isempty(fuel) || (loads["fuel_feed_heating"]=sum(draw[id] for id in fuel))
    loads["auxiliary_wall_plug"]=sum((v for (id,v) in draw if !(id in fuel));init=0.)
    all(x->isfinite(x) && x>=0,values(loads)) &&
        isapprox(sum(values(loads)),electric["recirculating_input_J"];rtol=1e-10,atol=0) ||
        return gap("component meters do not reproduce the recirculating draw")
    cooling=Dict("static_and_leads_J"=>magnet.cold_static_W*magnet.refrigeration_ratio*dt,
        "nuclear_J"=>nuclear===true ? coil : "not separately modeled")
    Dict{String,Any}("status"=>"computed","loads_J"=>loads,"driver_draw_J"=>draw,
        "direct_electric_output_J"=>meters["electric_output"],
        "cold_electric"=>cooling,"duration_s"=>dt,"utility_integral_J"=>subtotal,
        "scope"=>"mainline throughput pump model and rated service inputs, integrated on the accepted trajectory")
end

function paired_service_meters(main,loads,duration_s)
    get(main,"status","")=="computed" || return main
    isapprox(main["duration_s"],duration_s;rtol=1e-12,atol=0) ||
        throw(ArgumentError("service and burn windows disagree"))
    a=copy(main["loads_J"])
    b=Dict(k=>v*duration_s for (k,v) in loads)
    names=("tritium_processing","vacuum","plant_utilities")
    if haskey(a,"fixed_services") || haskey(b,"fixed_services")
        for row in (a,b)
            haskey(row,"fixed_services") && continue
            all(k->haskey(row,k),names) || throw(ArgumentError("incomplete declared service components"))
            row["fixed_services"]=sum(pop!(row,k) for k in names)
        end
    end
    shared=intersect(keys(a),keys(b))
    main_only=setdiff(keys(a),keys(b))
    l5_only=setdiff(keys(b),keys(a))
    Dict("status"=>isempty(main_only) && isempty(l5_only) ? "paired" : "partial",
        "mainline_minus_l5_J"=>Dict(k=>a[k]-b[k] for k in shared),
        "mainline_only_J"=>Dict(k=>a[k] for k in main_only),
        "l5_only_J"=>Dict(k=>b[k] for k in l5_only),
        "mainline"=>main,"l5_J"=>b,
        "scope"=>"same-window service totals, differences do not certify model agreement")
end

function mainline_window_differences(snapshot,w,config,plant)
    same(a,b)=isapprox(a,b;rtol=1e-12,atol=0)
    same(snapshot["start_s"],w.time_start_s) && same(snapshot["end_s"],w.time_end_s) &&
        isapprox(snapshot["end_s"]-snapshot["start_s"],w.duration_s;rtol=1e-12,
            atol=4eps(max(abs(snapshot["start_s"]),abs(snapshot["end_s"])))) ||
        throw(ArgumentError("mainline and kinetic windows differ in phase or duration"))
    boundaries=snapshot["account_evidence"]["boundaries"]
    result=Dict{String,Any}("mainline_task_sha256"=>snapshot["task_sha256"],
        "l5_window"=>reactor_window_residuals(w),"plant_scope"=>"steady power diagnostic only")
    result["dynamic_inventory"]=compare_dt_moments(snapshot,w,config)
    result["reaction_profile"]=compare_dt_profile(snapshot,w;rtol=get(config["dt_fuel"],"l5_comparison_rtol",0.1))
    result["alpha_profile"]=compare_alpha_profile(snapshot,w)
    if get(get(get(config,"dt_fuel",Dict()),"external_SOL_neutral_source",Dict()),"model","")=="finite_neutral_inventory"
        result["neutral_inventory"]=compare_neutral_history(snapshot,w,config)
    end
    energy=snapshot["account_evidence"]["energy"]
    result["mainline_Q_eng"]=get(energy,"Q_eng",Dict("status"=>"unavailable"))
    result["mainline_finite_electric"]=get(energy,"finite_electric",Dict("status"=>"unavailable"))
    rows=get(w,:step_observations,[])
    for key in ("rf","end_rf")
        haskey(config,key) || continue
        shell=get(get(boundaries,key*"_heating",Dict()),"energy_input_J",nothing)
        ports=[p for r in rows for p in r.rf_inputs if p.key==key]
        if shell isa Real && !isempty(rows) && length(ports)==length(rows)
            incident=sum(p.incident_J for p in ports)
            result[key]=Dict("mainline_minus_l5_incident_J"=>shell-incident,
                "mainline_incident_J"=>shell,"l5_incident_J"=>incident,
                "l5_bypass_J"=>sum(p.bypass_J for p in ports))
        else
            result[key]="missing incident meter"
        end
    end
    power=plant===nothing ? nothing : get(plant,:power,nothing)
    if power===nothing
        result["services_gap"]="missing plant power solution"
        return result
    end
    loads=power.loads
    components=("tritium_processing","vacuum","plant_utilities")
    aggregate=haskey(loads,"fixed_services")
    aggregate && any(k->haskey(loads,k),components) &&
        throw(ArgumentError("aggregate and itemized services overlap"))
    required=("auxiliary_wall_plug","coolant_pumping","cryogenic_refrigeration",
        (aggregate ? ("fixed_services",) : components)...)
    all(k->haskey(loads,k),required) && all(x->isfinite(x)&&x>=0,values(loads)) &&
        same(sum(values(loads)),power.recirculating_electric_W) ||
        throw(ArgumentError("incomplete or inconsistent plant service powers"))
    result["l5_loads_W"]=copy(loads)
    result["service_comparison"]=paired_service_meters(get(snapshot,"service_meters",
        Dict("status"=>"unavailable","reason"=>"missing mainline submeter record")),loads,w.duration_s)
    if haskey(get(config,"l5_verification",Dict()),"thermal_initialization")
        result["plant_scope"]="integrated transient power diagnostic"
    end
    result["l5_gross_W"]=power.gross_electric_W
    result["l5_Q_eng_status"]=power.Q_eng["status"]
    result["l5_Q_eng_diagnostic"]=something(power.diagnostic_Q_eng,"unknown")
    result["l5_diagnostic_net_W"]=power.gross_electric_W-sum(values(loads))
    fixed=get(config,"plant",Dict())
    diff=Dict{String,Any}()
    for (k,v) in loads
        name=k=="plant_utilities" ? "utilities_W" : k*"_W"
        diff[k]=k=="fixed_services" ? FusionConceptStage01.shell_fixed_services_W(fixed)-v :
            k in components && haskey(fixed,name) ?
            fixed[name]-v : "no separate mainline service meter"
    end
    result["declared_mainline_minus_l5_W"]=diff
    aux=get(get(boundaries,"plant_auxiliary",Dict()),"energy_input_J",nothing)
    result["mainline_auxiliary_mean_W"]=aux isa Real ? aux/w.duration_s : "unknown"
    result
end
