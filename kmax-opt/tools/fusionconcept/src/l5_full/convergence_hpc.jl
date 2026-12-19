const CONVERGENCE_INPUT_SCHEMA="l5_full_kinetic_convergence_inputs_v1"
const CONVERGENCE_RESULT_SCHEMA="l5_full_kinetic_convergence_result_v1"
const GK_REFINEMENT_DURATION_FACTOR=8.0
const GK_REFINEMENT_RTOL=0.10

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
    elseif !iszero(first_gap) && !iszero(last_gap) && signbit(first_gap)==signbit(last_gap)
        ratio=first_gap/last_gap
        predicted(p)=expm1(p*log(h[1]/h[2]))/(-expm1(-p*log(h[2]/h[3])))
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
    # Each window allowance belongs to its own grid. Its sign relative
    # to the fine-grid value is unknown, so retain both interval ends.
    band=max(maximum(abs.(y.-y[3]).+windows),limit===nothing ? 0. : abs(limit-y[3]))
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
        perpendicular_cutoff=2+level,maximum_transit_step=0.002,
        parallel_boundary="reflecting local flux-tube response")
end

function gk_study_clock(study,case_index)
    case=GK.benchmark_g_start(seed=study["seed"])
    parameters=iszero(case_index) ? case.parameters : study["rows"][case_index]["parameters"]
    field=GK.Coils.prepare_field(GK.Coils.windings(case.layout,Float64.(parameters)))
    B=norm(GK.magnetic_field_only(field,case.seed_position))
    ref=GK.benchmark_g_scales(case)
    transit_s=case.region.major_radius/ref.speed_m_s
    horizon=GK_REFINEMENT_DURATION_FACTOR*study["duration"]*transit_s
    particles=ref.density_m3*ref.speed_m_s
    (;field_T=B,normalization_s=ref.gyroradius_m*ref.field_T/B/ref.speed_m_s,
        reflecting_faces_m=[-case.half_length_m,case.half_length_m],
        perturbation_amplitude=study["amplitude"]*(ref.gyroradius_m*ref.field_T/B)/case.region.major_radius,
        maximum_step_s=gk_refinement(2).maximum_transit_step*transit_s,particle_flux_unit_m2_s=particles,
        heat_flux_unit_W_m2=particles*ref.energy_J,window_bounds_s=[horizon/2,3horizon/4,horizon])
end

function gk_exposure_replayed(m,clock,study)
    m["measurement_windows"]==1 && m["duration_requested_transit"]==GK_REFINEMENT_DURATION_FACTOR*study["duration"] ||
        return false
    samples=m["averaging_windows"]
    samples isa AbstractVector && length(samples)==2 && all(x->x isa Real && isfinite(x) && x>0,samples) || return false
    measured=samples .* clock.normalization_s
    all(isapprox.(measured,diff(clock.window_bounds_s);rtol=1e-10,atol=0.)) || return false
    # The relaxation step may overrun the horizon. Only its overlap is sampled.
    stop=m["normalized_duration"]*clock.normalization_s
    target=last(clock.window_bounds_s)
    accepted=m["accepted"]; rejected=m["rejected"]
    accepted isa Integer && accepted>0 && rejected isa Integer && rejected>=0 || return false
    # Even a maximally relaxed accepted step cannot advance farther than this.
    stop<=accepted*1.15clock.maximum_step_s+128eps(target) &&
        isfinite(stop) && target-128eps(target)<=stop<=target+1.15clock.maximum_step_s+128eps(target)
end

function gk_common_sampling(protocols;study=nothing,clock=nothing)
    protocols isa AbstractVector && length(protocols)==3 || return false
    all(p->p isa AbstractDict,protocols) || return false
    positive_controls=("perturbation_amplitude","maximum_step_s","heat_flux_unit_W_m2","particle_flux_unit_m2_s")
    common=("geometry_seed","perturbation_seed","window_bounds_s","reflecting_faces_m",positive_controls...)
    for p in protocols
        get(p,"fixed_window",false)===true || return false
        all(k->haskey(p,k) && p[k]==get(first(protocols),k,nothing),common) || return false
        p["geometry_seed"] isa Integer && p["perturbation_seed"] isa Integer || return false
        all(k->p[k] isa Real && isfinite(p[k]) && p[k]>0,positive_controls) || return false
        faces=p["reflecting_faces_m"]
        faces isa AbstractVector && length(faces)==2 && all(x->x isa Real && isfinite(x),faces) && faces[1]<faces[2] || return false
        length_m=get(p,"represented_length_m",nothing)
        length_m isa Real && isapprox(length_m,faces[2]-faces[1];rtol=1e-12,atol=0.) || return false
        bounds=p["window_bounds_s"]; exposure=get(p,"sampled_s",nothing)
        bounds isa AbstractVector && length(bounds)==3 && exposure isa AbstractVector && length(exposure)==2 || return false
        all(x->x isa Real && isfinite(x) && x>0,bounds) && all(x->x isa Real && isfinite(x),exposure) || return false
        bounds[1]<bounds[2]<bounds[3] && all(isapprox.(exposure,diff(bounds);rtol=1e-10,atol=0.)) || return false
        if study!==nothing
            p["geometry_seed"]==study["seed"] && p["perturbation_seed"]==GK.GK_PERTURBATION_SEED || return false
            transit_s=p["maximum_step_s"]/gk_refinement(2).maximum_transit_step
            horizon_s=GK_REFINEMENT_DURATION_FACTOR*study["duration"]*transit_s
            all(isapprox.(bounds,[horizon_s/2,3horizon_s/4,horizon_s];rtol=1e-12,atol=0.)) || return false
        end
        if clock!==nothing
            all(k->isapprox(p[k],getproperty(clock,Symbol(k));rtol=1e-12,atol=0.),
                (positive_controls...,"reflecting_faces_m","window_bounds_s")) || return false
        end
    end
    true
end

function gk_stationary_windows_replayed(m)
    w=m["terminal_windows"]; heat=w["heat_W_m2"]; particles=w["particles_m2_s"]
    energy=w["mean_free_energy_J"];initial,final=w["endpoint_free_energy_J"]
    length(heat)==length(particles)==length(energy)==2 && length(w["endpoint_free_energy_J"])==2 &&
        all(v->length(v)==2 && all(isfinite,v),(heat...,particles...)) &&
        all(x->isfinite(x)&&x>=0,(energy...,initial,final)) && initial>0 && final>=1e-12initial || return false
    drive=m["gradient_drive_J"]; loss=m["collision_loss_J"]
    scale=max(initial,final,abs(drive)+abs(loss),floatmin(Float64))
    residual=abs((final-initial)-(drive-loss))/scale
    isfinite(scale) && isfinite(residual) && residual<1e-6 &&
        isapprox(residual,m["independent_balance"];rtol=1e-10,atol=128eps()) || return false
    change(x,y)=norm(x-y)/max(norm(x),norm(y),floatmin(Float64))
    for (x,k) in ((heat,"flux_window_change"),(particles,"particle_window_change"),(energy,"energy_window_change"))
        delta=change(x...)
        delta<GK_REFINEMENT_RTOL && isapprox(delta,m[k];rtol=1e-10,atol=128eps()) || return false
    end
    for (values,unit) in ((heat,"heat_W_m2"),(particles,"particles_m2_s")),(index,name) in enumerate(("ion","electron"))
        key=name*"_"*unit
        values[2][index]==m["observations"][key] && abs(values[2][index]-values[1][index])==m["window_errors"][key] || return false
    end
    m["response_regime"]=="stationary"
end

function gk_grid_comparisons_replayed(payload)
    comparisons=get(payload,"comparisons",[])
    length(comparisons)==4 && Set(get(c,"case_index",nothing) for c in comparisons)==Set(0:3) || return false
    metrics=("ion_heat_W_m2","electron_heat_W_m2","ion_particles_m2_s","electron_particles_m2_s")
    spacing=[gk_refinement(i).relative_spacing for i in 0:2]
    all(comparisons) do case
        get(case,"all_grids_qualified",false)===true && get(case,"terminal_time_uncertainty_quantified",false)===true ||
            return false
        data=get(case,"evidence",Dict())
        Set(keys(data))==Set(metrics) || return false
        all(values(data)) do evidence
            get(evidence,"spacing",nothing)==spacing || return false
            y=get(evidence,"values",[])
            errors=get(evidence,"window_errors",[])
            length(y)==length(errors)==3 && all(isfinite,y) && all(x->isfinite(x) && x>=0,errors) || return false
            Receipts.portable_mhd(refinement_evidence(y,spacing;window_errors=errors))==evidence
        end
    end
end

function gk_refinement_evidence(payload)
    gk_measurements_replayed(payload) || return false
    root=dirname(dirname(@__DIR__))
    manifest=joinpath(root,"stage_manifest.toml")
    sources=convergence_code_hashes(root)
    if isfile(manifest)
        staged=TOML.parsefile(manifest)
        hashes=get(staged,"source_sha256",Dict())
        return get(staged,"source_tree",nothing)==payload["source_tree"] &&
            get(hashes,"src/l5_full/data/kinetic_convergence_inputs.toml",nothing)==payload["input_sha256"] &&
            payload["source_sha256"]==sources && all(get(hashes,k,nothing)==v for (k,v) in sources)
    end
    # Bare checkouts can replay LF archives on CRLF hosts. Joint production
    # qualification also compares the exact tree against K and regressions.
    recorded=payload["source_sha256"]
    keys(recorded)==keys(sources) && all(keys(sources)) do k
        recorded[k]==sources[k] ||
            recorded[k]==bytes2hex(sha256(replace(read(joinpath(root,k),String),"\r\n"=>"\n")))
    end
end

function gk_measurements_replayed(payload)
    try
        payload["schema"]=="l5_full_three_grid_convergence_v1" && payload["kind"]=="gk" &&
            payload["all_measurements_completed"]===true && payload["all_grids_qualified"]===true || return false
        gk_grid_comparisons_replayed(payload) || return false
        path=joinpath(@__DIR__,"data","kinetic_convergence_inputs.toml")
        study=read_convergence_inputs(path)["gk"]
        common=Dict(k=>payload[k] for k in ("input_sha256","source_sha256","source_tree"))
        canonical=replace(read(path,String),"\r\n"=>"\n")
        accepted_inputs=bytes2hex.((sha256(canonical),sha256(replace(canonical,"\n"=>"\r\n"))))
        common["input_sha256"] in accepted_inputs && common["source_sha256"] isa AbstractDict && !isempty(common["source_sha256"]) &&
            get(payload,"relative_flux_refinement_tolerance",nothing)==GK_REFINEMENT_RTOL &&
            occursin(r"^[0-9a-f]{40}$",common["source_tree"]) || return false
        rows=payload["grid_records"];digests=payload["grid_receipt_sha256"]
        length(rows)==length(digests)==12 || return false
        all(payload["comparisons"]) do case
            i=case["case_index"];evidence=case["evidence"]
            clock=gk_study_clock(study,i)
            gk_common_sampling(case["sampling_protocols"];study,clock) &&
                all(e->e["status"] in ("positive_observed_order","equal_at_recorded_precision") &&
                    0<=e["relative_empirical_band"]<=GK_REFINEMENT_RTOL,values(evidence)) || return false
            all(0:2) do level
                slot=3i+level+1
                any(k->haskey(rows[slot],k),keys(common)) && return false
                row=merge(rows[slot],common);m=row["measurement"];res=gk_refinement(level)
                Receipts.payload_sha256(row)==digests[slot] && row["schema"]==CONVERGENCE_RESULT_SCHEMA &&
                    row["kind"]=="gk" && row["status"]=="computed" && row["julia_version"]==string(VERSION) &&
                    !isempty(row["job_id"]) && row["case_index"]==m["case_index"]==i && row["level"]==m["level"]==level &&
                    m["resolution"]==Receipts.portable_mhd(res) &&
                    m["phase_shape"]==[res.field_line_points-1,res.parallel_velocity_cells,res.magnetic_moment_cells,2] &&
                    m["sampling_protocol"]==case["sampling_protocols"][level+1] &&
                    gk_exposure_replayed(m,clock,study) &&
                    isapprox(m["field_T"],clock.field_T;rtol=1e-12,atol=0.) && gk_stationary_windows_replayed(m) &&
                    m["qualified"] && m["quasi_stationary"] && m["bound_status"]=="window_evaluated" &&
                    m["accepted"]>0 && m["rejected"]>=0 && m["duration_factor"]==GK_REFINEMENT_DURATION_FACTOR &&
                    !m["extend_until_stationary"] && 0<=m["independent_balance"]<1e-6 &&
                    iszero(m["numerical_floor_injection_J"]) && 0<=m["entropy_weighted_delta_f"]<=.3 &&
                    0<=m["flux_window_change"]<.1 && 0<=m["energy_window_change"]<.1 &&
                    all(m["observations"][key]==entry["values"][level+1] &&
                        m["window_errors"][key]==entry["window_errors"][level+1] for (key,entry) in evidence)
            end
        end
    catch err
        err isa Union{KeyError,ArgumentError,BoundsError,MethodError,TypeError,DimensionMismatch} || rethrow()
        false
    end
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

function gk_convergence_setup(input,case_index,resolution;velocity_rule=:uniform)
    case=GK.benchmark_g_start(seed=input["seed"])
    parameters=case_index==0 ? case.parameters : Float64.(input["rows"][case_index]["parameters"])
    field=GK.Coils.prepare_field(GK.Coils.windings(case.layout,parameters))
    dense=GK.trace_flux_tube(field,case.seed_position,case.radial_direction;case.half_length_m,
        points=(resolution.field_line_points-1)*resolution.orbit_subdivisions+1)
    # The reflecting stencil couples to a mirrored cell across each outer
    # face. Sampling both faces as whole cells would add one ds to the tube.
    stride=resolution.orbit_subdivisions
    iseven(stride) || error("GK field-line midpoints require an even tracing subdivision")
    tube=GK.sample_tube(dense,(1+stride÷2):stride:(length(dense.arc_m)-1))
    faces=[first(dense.arc_m),last(dense.arc_m)]
    seed_parallel_phase=2π.*(tube.arc_m.-faces[1])./(faces[2]-faces[1])
    reference=GK.benchmark_g_scales(case);B=dense.strength_T[(length(dense.arc_m)+1)÷2]
    scales=GK.GKScales(B,reference.gyroradius_m*reference.field_T/B,
        reference.energy_J,reference.speed_m_s,reference.density_m3)
    species=GK.benchmark_g_species(scales)
    phase=GK.gk_phase_grid(tube,scales,species;parallel_cells=resolution.parallel_velocity_cells,
        magnetic_moment_cells=resolution.magnetic_moment_cells,velocity_rule)
    kinetics=GK.GKKinetics(phase,species)
    modes=GK.PerpendicularModes(resolution.perpendicular_cutoff,0.55,0.65)
    transit=case.region.major_radius/scales.gyroradius_m
    (;case,faces,seed_parallel_phase,B,scales,phase,kinetics,modes,transit)
end

"""Split signed terminal fluxes on a common Fourier rectangle.

Compare the retained subtotal to a smaller cut only on a matched clock and
wavenumber lattice. The outer subtotal is direct flux, not nonlinear transfer.
"""
function gk_cutoff_fluxes(spectrum,cutoff::Integer)
    spectrum.status=="computed" || throw(ArgumentError("missing GK mode windows"))
    radius(r)=max(abs(r.m),abs(r.n))
    0<=cutoff<=maximum(radius,spectrum.rows) || throw(ArgumentError("unsupported GK cutoff"))
    function subtotal(retained)
        function component(key)
            [[sum((getproperty(r,key)[j][p] for r in spectrum.rows if (radius(r)<=cutoff)==retained);
                init=0.) for p in eachindex(first(spectrum.rows).heat_W_m2[j])] for j in 1:2]
        end
        (;particles_m2_s=component(:particles_m2_s),heat_W_m2=component(:heat_W_m2))
    end
    (;cutoff,retained=subtotal(true),outer=subtotal(false))
end

"""Re-evolve the same Benchmark G fields on independently refined phase grids.

The original local reflecting parallel boundary and electrostatic model are
retained. This study does not establish a closed global toroidal plasma.
The three production grids use the finest original step cap and one fixed
horizon. In the original 100-transit cases the independent pilot runs
stopped at 200, 400 or 800 transits. All three levels now sample 400–600 and
600–800 transits, preserving the longest of those horizons.
"""
function gk_convergence_measure(input,case_index,level;guard_shells::Int=0,duration_factor=GK_REFINEMENT_DURATION_FACTOR,extend_until_stationary=false,max_windows=8,rhs_parallel=true,on_progress=nothing,progress_stride::Int=4096)
    isfinite(duration_factor)&&duration_factor>0 || throw(ArgumentError("invalid physical duration multiplier"))
    0<=case_index<=length(input["rows"]) || throw(BoundsError(input["rows"],case_index))
    resolution=gk_refinement(level)
    (;case,faces,seed_parallel_phase,B,scales,phase,kinetics,modes,transit)=gk_convergence_setup(input,case_index,resolution)
    guard_shells>=0 || throw(ArgumentError("negative spectral extension"))
    if guard_shells>0
        # Bind the evolved bandwidth, not just the requested inner grid.
        # Off-grid measurements cannot impersonate the registered levels.
        resolution=merge(resolution,(;guard_shells,perpendicular_cutoff=resolution.perpendicular_cutoff+guard_shells))
    end
    started=time_ns()
    duration_transit=input["duration"]*duration_factor
    amplitude=input["amplitude"]/transit
    perturbation_seed=GK.GK_PERTURBATION_SEED
    result=GK.evolve_gyrokinetic(kinetics,scales,modes;guard_shells,duration=duration_transit*transit,
        maximum_step=resolution.maximum_transit_step*transit,amplitude,seed=perturbation_seed,seed_parallel_phase,
        maximum_delta_f=0.3,extend_until_stationary,max_windows,rhs_parallel,on_progress,progress_stride,mode_fluxes=true)
    heat=result.heat_W_m2
    observations=(;ion_heat_W_m2=heat[1,2],electron_heat_W_m2=heat[2,2],
        ion_particles_m2_s=result.particle_m2_s[1,2],electron_particles_m2_s=result.particle_m2_s[2,2])
    window_errors=(;ion_heat_W_m2=abs(heat[1,2]-heat[1,1]),electron_heat_W_m2=abs(heat[2,2]-heat[2,1]),
        ion_particles_m2_s=abs(result.particle_m2_s[1,2]-result.particle_m2_s[1,1]),
        electron_particles_m2_s=abs(result.particle_m2_s[2,2]-result.particle_m2_s[2,1]))
    particles=result.particle_m2_s
    early=view(particles,:,1);late=view(particles,:,2)
    particle_window_change=norm(late-early)/max(norm(late),norm(early),floatmin(Float64))
    stationary=result.quasi_stationary && particle_window_change<GK_REFINEMENT_RTOL
    regime=stationary ? "stationary" : last(result.free_energy_J)<1e-12first(result.free_energy_J) ? "decayed_perturbation" : "unresolved"
    terminal_windows=(;heat_W_m2=collect.(eachcol(heat)),particles_m2_s=collect.(eachcol(particles)),
        mean_free_energy_J=result.window_free_energy_J,endpoint_free_energy_J=result.free_energy_J)
    qualified=iszero(guard_shells) && stationary && result.balance.relative_defect<1e-6 &&
        result.numerical_floor_injection_J==0
    transit_s=case.region.major_radius/scales.speed_m_s
    target_s=duration_transit*transit_s
    sampling_protocol=(;fixed_window=!extend_until_stationary,geometry_seed=input["seed"],perturbation_seed,
        perturbation_amplitude=amplitude,maximum_step_s=resolution.maximum_transit_step*transit_s,
        heat_flux_unit_W_m2=scales.density_m3*scales.energy_J*scales.speed_m_s,
        particle_flux_unit_m2_s=scales.density_m3*scales.speed_m_s,
        reflecting_faces_m=faces,represented_length_m=phase.shape[1]*phase.ds*scales.gyroradius_m,
        window_bounds_s=[target_s/2,3target_s/4,target_s],
        sampled_s=result.averaging_window_duration.*(scales.gyroradius_m/scales.speed_m_s))
    (;case_index,level,resolution,observations,window_errors,qualified,sampling_protocol,
        terminal_windows,result.mode_windows,result.gradient_drive_J,result.collision_loss_J,particle_window_change,response_regime=regime,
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
    manifest=joinpath(root,"stage_manifest.toml")
    tree=if isfile(manifest)
        staged=TOML.parsefile(manifest)
        all(get(staged["source_sha256"],k,nothing)==v for (k,v) in source_hashes) ||
            error("kinetic source does not match the staged source tree")
        staged["source_tree"]
    else
        require_lsf && error("allocated convergence job requires its staged source manifest")
        ""
    end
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
            record["julia_version"]==string(VERSION) && get(record,"source_tree",nothing)==tree || return nothing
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
                "input_sha256"=>input_hash,"source_sha256"=>source_hashes,"source_tree"=>tree,"job_id"=>get(ENV,"LSB_JOBID",""),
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
    expected=[(i,l) for i in 0:length(study["rows"]) for l in 0:2]
    results=sort(results;by=r->(r["case_index"],r["level"]))
    [(r["case_index"],r["level"]) for r in results]==expected ||
        throw(ArgumentError("missing, duplicate or unexpected kinetic grid receipt"))
    tree=get(first(results),"source_tree","")
    all(r->r["input_sha256"]==input_hash && r["source_sha256"]==source_hashes &&
        get(r,"source_tree","")==tree && r["kind"]==string(kind),results) ||
        throw(ArgumentError("kinetic grid receipts have mixed input or source provenance"))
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
        comparison=Dict{String,Any}("case_index"=>case_index,"evidence"=>evidence,
            "all_grids_qualified"=>all(m->m["qualified"],measurements),
            "terminal_time_uncertainty_quantified"=>kind==:gk)
        if kind==:gk
            protocols=[get(m,"sampling_protocol",Dict()) for m in measurements]
            comparison["sampling_protocols"]=protocols
            comparison["all_grids_qualified"] &= gk_common_sampling(protocols;study,clock=gk_study_clock(study,case_index))
        end
        push!(comparisons,comparison)
    end
    complete=all(r->r["status"]=="computed",results)
    payload=Dict("schema"=>"l5_full_three_grid_convergence_v1","kind"=>string(kind),
        "input_sha256"=>input_hash,"source_sha256"=>source_hashes,"source_tree"=>tree,"comparisons"=>comparisons,
        "all_measurements_completed"=>complete,
        "all_grids_qualified"=>complete && all(c->c["all_grids_qualified"],comparisons),
        "whole_closed_toroidal_burn_validated"=>false,"l5_full_all_physics_pillars_closed"=>false,
        "full_physics_verified_net_gain"=>false)
    if kind==:gk
        payload["relative_flux_refinement_tolerance"]=GK_REFINEMENT_RTOL
        shared=("input_sha256","source_sha256","source_tree")
        payload["grid_records"]=[Dict(k=>v for (k,v) in r if !(k in shared)) for r in results]
        payload["grid_receipt_sha256"]=Receipts.payload_sha256.(results)
    end
    Edge.signed_write(joinpath(output,string(kind)*"_convergence.toml"),payload)
    complete || error("some kinetic grids failed; individual receipts retain the causes")
    payload
end
