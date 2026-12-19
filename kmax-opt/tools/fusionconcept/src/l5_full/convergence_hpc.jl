const CONVERGENCE_INPUT_SCHEMA="l5_full_kinetic_convergence_inputs_v1"
const CONVERGENCE_RESULT_SCHEMA="l5_full_kinetic_convergence_result_v1"

"""Three measured grids with an optional observed power-law extrapolation.

An extrapolation is available only for a monotone sequence admitting positive
order. Three values cannot certify an asymptotic regime or a probability of
coverage. The reported envelope therefore retains all measured grid gaps and
terminal-window differences; it is explicitly an empirical error estimate.
"""
function refinement_evidence(values,spacing;window_errors=zeros(3))
    length(values)==length(spacing)==length(window_errors)==3 ||
        throw(ArgumentError("exactly three grid measurements are required"))
    y=Float64.(values);h=Float64.(spacing);windows=Float64.(window_errors)
    all(isfinite,y) && all(x->isfinite(x)&&x>0,h) && h[1]>h[2]>h[3] &&
        all(x->isfinite(x)&&x>=0,windows) || throw(ArgumentError("invalid convergence measurements"))
    first_gap=y[1]-y[2];last_gap=y[2]-y[3]
    order=limit=nothing
    status="nonmonotone_or_unresolved"
    if first_gap==last_gap==0
        status="equal_at_recorded_precision"
    elseif first_gap*last_gap>0
        ratio=first_gap/last_gap
        predicted(p)=(exp(p*log(h[1]/h[3]))-exp(p*log(h[2]/h[3])))/expm1(p*log(h[2]/h[3]))
        lo,hi=1e-6,16.
        if predicted(lo)<ratio<predicted(hi)
            for _ in 1:80
                mid=(lo+hi)/2
                predicted(mid)<ratio ? (lo=mid) : (hi=mid)
            end
            order=(lo+hi)/2
            limit=y[3]-last_gap/expm1(order*log(h[2]/h[3]))
            status="positive_observed_order"
        else
            status="monotone_without_resolved_positive_order"
        end
    end
    band=max(maximum(abs.(y.-y[3])),maximum(windows),limit===nothing ? 0. : abs(limit-y[3]))
    (;values=y,spacing=h,window_errors=windows,observed_order=order,extrapolated_value=limit,
        fine_value=y[3],absolute_empirical_band=band,
        relative_empirical_band=band/max(maximum(abs,y),floatmin(Float64)),
        status,asymptotic_convergence_certified=false,statistical_coverage_certified=false)
end

function gk_refinement(level::Integer)
    0<=level<=2 || throw(ArgumentError("GK refinement level must be 0, 1 or 2"))
    scale=1+level/2
    (;level,relative_spacing=inv(scale),field_line_points=16+8level+1,
        orbit_subdivisions=12,parallel_velocity_cells=12+6level,magnetic_moment_cells=4+2level,
        perpendicular_cutoff=2+level,maximum_transit_step=0.004/scale,
        parallel_boundary="reflecting local flux-tube response")
end

function edge_refinement(level::Integer)
    0<=level<=2 || throw(ArgumentError("edge refinement level must be 0, 1 or 2"))
    scale=1+level/2
    (;level,relative_spacing=inv(scale),burn_energy_cells=48+24level,
        collision_angle_nodes=24+12level,sol_cells=16+8level,
        fast_alpha_energy_cells=32+16level,maximum_step_s=0.02/scale)
end

"""Extract only reproducible inputs from the signed, preserved beta oracles.

No prior runs directory is staged. The upstream payload hashes and equations
hash remain attached to the extracted controls, coils and kinetic support.
The input file is a source fixture, not a new convergence result.
"""
function prepare_convergence_inputs(gk_path,edge_path,output)
    haskey(ENV,"LSB_JOBID") && throw(ArgumentError("prepare inputs on the submission host"))
    old_gk=TOML.parsefile(gk_path);old_edge=TOML.parsefile(edge_path)
    for record in (old_gk,old_edge)
        Receipts.payload_sha256(record["payload"])==record["sha256"] || error("upstream oracle digest mismatch")
        record["payload"]["julia_version"]==string(VERSION) || error("upstream Julia version mismatch")
        record["payload"]["full_physics_verified_net_gain"]===false || error("upstream honesty flag changed")
    end
    g=old_gk["payload"];e=old_edge["payload"]
    g["schema"]==GK.GK_ORACLE_SCHEMA && e["schema"]==Edge.H_ORACLE_SCHEMA || error("upstream oracle schema mismatch")
    Edge.h_equations_compatible(e["equations_sha256"]) && e["upstream_gk_sha256"]==old_gk["sha256"] ||
        error("upstream field/kinetic support does not match the frozen equations and transport oracle")
    payload=Dict("schema"=>CONVERGENCE_INPUT_SCHEMA,"julia_version"=>string(VERSION),
        "upstream_gk_sha256"=>old_gk["sha256"],"upstream_edge_sha256"=>old_edge["sha256"],
        "gk"=>Dict(k=>g[k] for k in ("seed","duration","amplitude","rows")),
        "edge"=>Dict(k=>e[k] for k in ("duration","equations_sha256","initial_controls","rows","refined_mirror_support")),
        "full_physics_verified_net_gain"=>false)
    mkpath(dirname(output));Edge.signed_write(output,payload)
end

function read_convergence_inputs(path)
    payload=Edge.read_signed(path,CONVERGENCE_INPUT_SCHEMA)
    payload["julia_version"]==string(VERSION) && payload["full_physics_verified_net_gain"]===false &&
        Edge.h_equations_compatible(payload["edge"]["equations_sha256"]) ||
        error("convergence input provenance is incompatible with the frozen runtime")
    payload
end

"""Re-evolve the same Benchmark G fields on independently refined phase grids.

The original local reflecting parallel boundary and electrostatic model are
retained. This study does not establish a closed global toroidal plasma.
The longer physical averaging window is separate from grid refinement.
"""
function gk_convergence_measure(input,case_index,level;duration_factor=2.,extend_until_stationary=true,max_windows=8,rhs_parallel=true,on_progress=nothing)
    isfinite(duration_factor)&&duration_factor>0 || throw(ArgumentError("invalid physical duration multiplier"))
    0<=case_index<=length(input["rows"]) || throw(BoundsError(input["rows"],case_index))
    resolution=gk_refinement(level)
    case=GK.benchmark_g_start(seed=input["seed"])
    parameters=case_index==0 ? case.parameters : Float64.(input["rows"][case_index]["parameters"])
    field=GK.Coils.prepare_field(GK.Coils.windings(case.layout,parameters))
    dense=GK.trace_flux_tube(field,case.seed_position,case.radial_direction;case.half_length_m,
        points=(resolution.field_line_points-1)*resolution.orbit_subdivisions+1)
    tube=GK.sample_tube(dense,resolution.orbit_subdivisions)
    reference=GK.benchmark_g_scales(case);B=tube.strength_T[(length(tube.arc_m)+1)÷2]
    scales=GK.GKScales(B,reference.gyroradius_m*reference.field_T/B,
        reference.energy_J,reference.speed_m_s,reference.density_m3)
    species=GK.benchmark_g_species(scales)
    phase=GK.gk_phase_grid(tube,scales,species;parallel_cells=resolution.parallel_velocity_cells,
        magnetic_moment_cells=resolution.magnetic_moment_cells)
    kinetics=GK.GKKinetics(phase,species)
    modes=GK.PerpendicularModes(resolution.perpendicular_cutoff,0.55,0.65)
    transit=case.region.major_radius/scales.gyroradius_m
    started=time_ns()
    result=GK.evolve_gyrokinetic(kinetics,scales,modes;duration=input["duration"]*duration_factor*transit,
        maximum_step=resolution.maximum_transit_step*transit,amplitude=input["amplitude"]/transit,
        maximum_delta_f=0.3,extend_until_stationary,max_windows,rhs_parallel,on_progress)
    heat=result.heat_W_m2
    observations=(;ion_heat_W_m2=heat[1,2],electron_heat_W_m2=heat[2,2],
        ion_particles_m2_s=result.particle_m2_s[1,2],electron_particles_m2_s=result.particle_m2_s[2,2])
    window_errors=(;ion_heat_W_m2=abs(heat[1,2]-heat[1,1]),electron_heat_W_m2=abs(heat[2,2]-heat[2,1]),
        ion_particles_m2_s=abs(result.particle_m2_s[1,2]-result.particle_m2_s[1,1]),
        electron_particles_m2_s=abs(result.particle_m2_s[2,2]-result.particle_m2_s[2,1]))
    qualified=result.quasi_stationary && result.balance.relative_defect<1e-6 &&
        result.numerical_floor_injection_J==0
    (;case_index,level,resolution,observations,window_errors,qualified,
        elapsed_s=(time_ns()-started)*1e-9,duration_factor,extend_until_stationary,
        duration_requested_transit=input["duration"]*duration_factor,
        normalized_duration=result.normalized_duration,field_T=B,phase_shape=phase.shape,
        averaging_windows=result.averaging_window_duration,measurement_windows=result.measurement_windows,
        result.quasi_stationary,result.bound_status,
        result.flux_window_change,result.energy_window_change,result.entropy_weighted_delta_f,
        result.accepted,result.rejected,independent_balance=result.balance.relative_defect,
        numerical_floor_injection_J=result.numerical_floor_injection_J,
        whole_closed_toroidal_burn_validated=false,full_physics_verified_net_gain=false)
end

"""Refine burn energy, SOL, alpha slowing and time at fixed measured support.

This is the existing open-field Benchmark H support. Its field, orbit losses
and radial transport are held fixed and identified by their upstream hashes.
Refining these kinetic grids does not validate other geometries or remove
the original uniform-footprint and finite-duration assumptions.
"""
function edge_convergence_measure(input,case_index,level;duration_factor=2.)
    isfinite(duration_factor)&&duration_factor>0 || throw(ArgumentError("invalid physical duration multiplier"))
    0<=case_index<=length(input["rows"]) || throw(BoundsError(input["rows"],case_index))
    resolution=edge_refinement(level)
    record=Edge.named_record(input["refined_mirror_support"])
    base=Edge.burn_support(record)
    support=merge(base,(;g=Edge.burn_grid(resolution.burn_energy_cells;angles=resolution.collision_angle_nodes),
        sol_cells=resolution.sol_cells,dt=resolution.maximum_step_s,
        fast_energy=exp.(range(log(4.),log(4100.);length=resolution.fast_alpha_energy_cells))))
    controls=Float64.(case_index==0 ? input["initial_controls"] : input["rows"][case_index]["controls"])
    started=time_ns();result=Edge.h_assessment(support,controls;duration=input["duration"]*duration_factor)
    observations=Edge.h_observations(result)
    qualified=result.stability<0.015 && result.min_population>=0 && result.balance.independent_balance<1e-6 &&
        result.balance.numerical_floor_injection_J==0
    (;case_index,level,resolution,observations,qualified,elapsed_s=(time_ns()-started)*1e-9,
        duration_factor,result.duration,result.steps,result.stability,result.min_population,
        independent_balance=result.balance.independent_balance,
        numerical_floor_injection_J=result.balance.numerical_floor_injection_J,
        edge_iteration=result.edge.iteration,edge_residual=result.edge.residual,
        upstream_transport_refined=false,whole_closed_toroidal_burn_validated=false,
        full_physics_verified_net_gain=false)
end

function convergence_code_hashes(root)
    directories=[joinpath(root,"src"),joinpath(root,"scripts")]
    files=String[]
    for directory in directories,(path,_,names) in walkdir(directory),name in names
        endswith(name,".jl") && push!(files,joinpath(path,name))
    end
    Dict(replace(relpath(p,root),'\\'=>'/')=>bytes2hex(sha256(read(p))) for p in sort!(files))
end

"""Run independent candidate/grid pairs on an allocated CPU node.

Every completed measurement is atomically saved and may be resumed only
with identical source and input hashes. A failed grid is retained explicitly
and does not prevent unrelated grids from completing. No time-based failure
threshold is introduced, and failed measurements never become zero fluxes.
"""
function run_kinetic_convergence(kind,input_path,output;workers=min(12,Threads.nthreads()),
        require_lsf::Bool=false,selection=nothing,collect_only::Bool=false)
    require_lsf && !haskey(ENV,"LSB_JOBID") && error("kinetic convergence requires an allocated LSF job")
    kind in (:gk,:edge) && 1<=workers<=Threads.nthreads() || throw(ArgumentError("invalid CPU study or worker count"))
    root=dirname(dirname(@__DIR__));input=read_convergence_inputs(input_path)
    study=input[string(kind)];source_hashes=convergence_code_hashes(root)
    input_hash=bytes2hex(sha256(read(input_path)));mkpath(output)
    all_tasks=[(case_index,level) for case_index in 0:length(study["rows"]) for level in 0:2]
    tasks=selection===nothing ? all_tasks : sort!(collect(selection))
    !isempty(tasks) && all(in(all_tasks),tasks) && allunique(tasks) ||
        throw(ArgumentError("invalid or duplicate candidate/grid selection"))
    (!collect_only || selection===nothing) || throw(ArgumentError("collection requires all grids"))
    receipt_path(case_index,level)=joinpath(output,string(kind)*"_case"*
        lpad(string(case_index),2,'0')*"_level"*string(level)*".toml")
    function matching_receipt(path,case_index,level)
        isfile(path) || return nothing
        record=Edge.read_signed(path,CONVERGENCE_RESULT_SCHEMA)
        record["kind"]==string(kind) && record["case_index"]==case_index && record["level"]==level &&
            record["input_sha256"]==input_hash && record["source_sha256"]==source_hashes &&
            record["julia_version"]==string(VERSION) || return nothing
        record
    end
    if collect_only
        results=[matching_receipt(receipt_path(case_index,level),case_index,level) for (case_index,level) in tasks]
        all(!isnothing,results) || error("missing or incompatible kinetic grid receipts")
        return write_kinetic_convergence(kind,output,study,input_hash,source_hashes,results)
    end
    results=Vector{Any}(undef,length(tasks));queue=Channel{Int}(length(tasks))
    foreach(i->put!(queue,i),eachindex(tasks));close(queue)
    lock=ReentrantLock()
    @sync for _ in 1:workers
        Threads.@spawn for i in queue
            case_index,level=tasks[i]
            path=receipt_path(case_index,level)
            previous=matching_receipt(path,case_index,level)
            if previous!==nothing && previous["status"]=="computed"
                results[i]=previous
                continue
            end
            record=Dict{String,Any}("schema"=>CONVERGENCE_RESULT_SCHEMA,"kind"=>string(kind),
                "input_sha256"=>input_hash,"source_sha256"=>source_hashes,
                "julia_version"=>string(VERSION),"case_index"=>case_index,"level"=>level,
                "l5_full_all_physics_pillars_closed"=>false,"full_physics_verified_net_gain"=>false)
            function progress(data)
                Base.lock(lock) do
                    println("gk case=",case_index," level=",level," accepted=",data.accepted,
                        " rejected=",data.rejected," normalized_time=",data.normalized_time,
                        " normalized_horizon=",data.normalized_horizon," delta_f=",data.delta_f)
                    flush(stdout)
                end
            end
            try
                on_progress=require_lsf ? progress : nothing
                measurement=kind==:gk ? gk_convergence_measure(study,case_index,level;rhs_parallel=workers==1,on_progress) :
                    edge_convergence_measure(study,case_index,level)
                record["measurement"]=Receipts.portable_mhd(measurement);record["status"]="computed"
            catch err
                err isa InterruptException && rethrow()
                record["status"]="failed";record["error"]=replace(sprint(showerror,err),root=>"{source}")
            end
            Edge.signed_write(path,record);results[i]=record
            Base.lock(lock) do
                println(kind," case=",case_index," level=",level," status=",record["status"])
                flush(stdout)
            end
        end
    end
    if tasks!=all_tasks
        all(r->r["status"]=="computed",results) || error("some shard grids failed; see the grid receipts")
        return Dict("selected_measurements_completed"=>true,"selected_measurement_count"=>length(results))
    end
    write_kinetic_convergence(kind,output,study,input_hash,source_hashes,results)
end

function write_kinetic_convergence(kind,output,study,input_hash,source_hashes,results)
    comparisons=Dict{String,Any}[]
    metrics=kind==:gk ? ["ion_heat_W_m2","electron_heat_W_m2","ion_particles_m2_s","electron_particles_m2_s"] :
        ["fusion_MW","q_target_MW_m2","target_eV","sputtered_s","ash_fraction","impurity_fraction"]
    for case_index in 0:length(study["rows"])
        rows=filter(r->r["case_index"]==case_index,results)
        all(r->r["status"]=="computed",rows) || continue
        measurements=[r["measurement"] for r in rows]
        nonfinite=[metric for metric in metrics if !all(m->isfinite(m["observations"][metric]),measurements)]
        if !isempty(nonfinite)
            push!(comparisons,Dict("case_index"=>case_index,"nonfinite_observations"=>nonfinite,
                "all_grids_qualified"=>false,"terminal_time_uncertainty_quantified"=>false))
            continue
        end
        evidence=Dict{String,Any}()
        for metric in metrics
            values=[m["observations"][metric] for m in measurements]
            windows=kind==:gk ? [m["window_errors"][metric] for m in measurements] : zeros(3)
            evidence[metric]=Receipts.portable_mhd(refinement_evidence(values,
                [m["resolution"]["relative_spacing"] for m in measurements];window_errors=windows))
        end
        push!(comparisons,Dict("case_index"=>case_index,"evidence"=>evidence,
            "all_grids_qualified"=>all(m->m["qualified"],measurements),
            "terminal_time_uncertainty_quantified"=>kind==:gk))
    end
    complete=all(r->r["status"]=="computed",results)
    payload=Dict("schema"=>"l5_full_three_grid_convergence_v1","kind"=>string(kind),
        "input_sha256"=>input_hash,"source_sha256"=>source_hashes,"comparisons"=>comparisons,
        "all_measurements_completed"=>complete,
        "all_grids_qualified"=>complete && all(c->c["all_grids_qualified"],comparisons),
        "whole_closed_toroidal_burn_validated"=>false,"l5_full_all_physics_pillars_closed"=>false,
        "full_physics_verified_net_gain"=>false)
    Edge.signed_write(joinpath(output,string(kind)*"_convergence.toml"),payload)
    complete || error("some kinetic grids failed; individual receipts retain the causes")
    payload
end
