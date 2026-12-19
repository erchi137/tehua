const CLOSED_BURN_CONVERGENCE_SCHEMA="l5_full_closed_toroidal_burn_grid_v8"
const CLOSED_BURN_BETA_RTOL=0.01
const CLOSED_BURN_GRID_RTOL=0.10
include("closed_spectrum_convergence.jl")

# Scale 96:144:192 together. Clamping each grid to an installed minimum
# independently can collapse all three time discretizations into one.
function closed_hybrid_step_factor(subject)
    minimum_steps=get(subject,"hybrid_minimum_steps",1)
    multiple=get(subject,"hybrid_phase_multiple",1)
    all(x->x isa Int && x>0,(minimum_steps,multiple)) || throw(ArgumentError("invalid Hybrid refinement clock"))
    stride=div(multiple,gcd(multiple,48))
    factor=Base.checked_mul(stride,cld(cld(minimum_steps,96),stride))
    factor<=typemax(Int)÷192 || throw(ArgumentError("Hybrid refinement clock exceeds representable steps"))
    factor
end

function closed_burn_grid(level::Integer;hybrid_step_factor::Int=1)
    r=edge_refinement(level)
    scale=1+level/2
    hybrid_step_factor>0 || throw(ArgumentError("invalid Hybrid step multiplier"))
    hybrid_steps=Base.checked_mul(96+48level,hybrid_step_factor)
    (;r...,hybrid_cells=(20+2level,20+2level,24+12level),hybrid_steps,
        hybrid_markers=96+48level,parallel_velocity_cells=12+6level,magnetic_moment_cells=3+level,
        perpendicular_cutoff=2+level,closed_half_steps=64+32level,pitch_cells=12+6level,
        bootstrap_pitch_cells=8+4level,bootstrap_energy_cells=8+4level,surface_angular_cells=(4+2level,4+2level),
        orbit_particles_per_energy=64+32level,time_step_s=1/(48_000scale))
end

# On an annulus, integrate the cylindrical Jacobian exactly between mesh
# crossings. Split the z quadrature at the physical triangle edges so a
# thin core cannot disappear between the Gauss points of a large cell.
function annular_thermal_weights(core,grid,nodes,gauss)
    N=Neutronics
    weights=zeros(grid.cells)
    work=N.RayWorkspace()
    levels=sort!(unique!([z for t in core.triangles for z in (t.lo[3],t.hi[3])]))
    tolerance=128eps(Float64)*max(abs(first(levels)),abs(last(levels)),grid.dz)
    for j in axes(weights,2)
        lo,hi=grid.zf[j],grid.zf[j+1]
        (lo>=last(levels) || hi<=first(levels)) && continue
        cuts=[lo]
        for z in levels
            last(cuts)+tolerance<z<hi-tolerance && push!(cuts,z)
        end
        push!(cuts,hi)
        for k in axes(weights,3),sub in 0:3,(p,wp) in zip(nodes,gauss)
            phi=(k-1+(sub+(1+p)/2)/4)*grid.dφ
            sn,cs=sincos(phi)
            for m in 2:length(cuts),(q,wq) in zip(nodes,gauss)
                dz=cuts[m]-cuts[m-1]
                z=cuts[m-1]+dz*(1+q)/2
                hits=N.ray_intersections!(work,core,(0.,0.,z),(cs,sn,0.))
                iseven(length(hits)) || throw(DomainError((z,phi),"unpaired emitting surface crossings on annular grid"))
                for h in 1:2:length(hits)
                    a,b=hits[h],hits[h+1]
                    for i in max(1,searchsortedlast(grid.rf,a)):min(grid.cells[1],searchsortedfirst(grid.rf,b)-1)
                        left=max(a,grid.rf[i]);right=min(b,grid.rf[i+1])
                        weights[i,j,k]+=(right-left)*(right+left)/2*(dz*wq/2)*(grid.dφ*wp/8)
                    end
                end
            end
        end
    end
    for I in CartesianIndices(weights)
        volume=grid.volume[I[1]]
        weights[I]<=volume*(1+256eps(Float64)) || throw(DomainError(I,"pressure overlap exceeds cell volume"))
        weights[I]=min(weights[I],volume)
    end
    weights
end

# Match Hybrid pressure on the emitting solid used by the burn and orbit
# source. The computational atmosphere is outside this control volume.
function closed_burn_thermal_weights(assembly,grid)
    N=Neutronics
    core=assembly.geometry.solids[assembly.plasma_boundary]
    nodes=(-0.8611363115940526,-0.3399810435848563,0.3399810435848563,0.8611363115940526)
    gauss=(0.3478548451374538,0.6521451548625461,0.6521451548625461,0.3478548451374538)
    first(grid.rf)>0 && return annular_thermal_weights(core,grid,nodes,gauss)
    weights=zeros(grid.cells)
    work=N.RayWorkspace()
    dvol=grid.dr*grid.dz*grid.dφ/8
    azimuth=(-inv(sqrt(3.)),inv(sqrt(3.)))
    for index in CartesianIndices(weights)
        i,j,k=Tuple(index)
        center_phi=(k-0.5)*grid.dφ
        for dp in azimuth
            sin_phi,cos_phi=sincos(center_phi+dp*grid.dφ/2)
            for (dn,wn) in zip(nodes,gauss), (dm,wm) in zip(nodes,gauss)
                r=grid.r[i]+dn*grid.dr/2
                z=grid.z[j]+dm*grid.dz/2
                if N.contains_point(core,(r*cos_phi,r*sin_phi,z),work)
                    weights[index]+=dvol*wn*wm*r
                end
            end
        end
        weights[index]=min(weights[index],grid.volume[i])
    end
    weights
end

"""Recompute one closed-toroidal burn grid from the candidate's physical startup.

Each finite-beta iteration evolves the same candidate Hybrid, reconstructs the
closed periodic trace, measures transport and fast-alpha losses, retraces both
limiter legs, and integrates the radial-loss-coupled burn and SOL inventories.
The reduced core and SOL model and the finite physical observation remain explicit.
"""
function closed_burn_grid_measure(design,resolution;progress=(stage,seconds)->nothing,
        beta_progress=(stage,data)->nothing,on_flux_rejection=nothing,retain_solution=false)
    assembly=design.assembly
    target=get(assembly,:closed_target,nothing)
    design.mapping.geometry["metric"]=="toroidal" && target!==nothing && hasproperty(design,:hybrid) ||
        throw(ArgumentError("closed toroidal burn requires a physical toroidal Hybrid and limiter assembly"))
    physics=fuel_applicability(get(design,:fuel,nothing))
    physics.applicable || throw(ArgumentError(physics.reason))
    controls=design.burn.controls
    length(controls)==6 && all(x->isfinite(x)&&0<=x<=1,controls) ||
        throw(ArgumentError("six bounded burn controls required"))
    isapprox(design.burn.support.target_area_m2*(1+16controls[4]),target.area_m2;rtol=1e-12) ||
        throw(ArgumentError("burn target area differs from the installed limiter area"))
    r=resolution
    hybrid=design.hybrid
    extent=hybrid_mesh_extent(design)
    core_radius_m=design.mapping.geometry["radius_m"]
    guarded=guarded_hybrid_cells(r.hybrid_cells,extent.minimum_cells)
    expected_grid=(guarded[1]+2,guarded[2]+2,guarded[3])
    hybrid.grid.cells==expected_grid && hybrid.steps==r.hybrid_steps &&
        length(hybrid.particles.weight)==r.hybrid_markers ||
        throw(ArgumentError("Hybrid grid and sampling differ from the declared refinement"))
    card=design.burn.closed_sol
    design=merge(design,(;burn=merge(design.burn,(;closed_sol=merge(card,
        (;maximum_step_m=card.maximum_step_m*r.relative_spacing))))))
    upstream=design.kinetics.terminal_hybrid
    R,Z=design.axis_seed_RZ_m
    anchor=[R,0.,Z]
    B=norm(shared_magnetic_field(shared_reactor_field(assembly),Tuple(anchor)))
    isfinite(B) && B>0 || throw(ArgumentError("common kinetic clock requires a finite vacuum field at the declared axis seed"))
    horizon=hasproperty(upstream,:physical_duration_s) ? upstream.physical_duration_s : upstream.normalized_duration*Edge.masses[1]/(Edge.e_C*B)
    step=hasproperty(upstream,:physical_maximum_step_s) ? (;physical_maximum_step_s=upstream.physical_maximum_step_s*r.relative_spacing) :
        (;normalized_maximum_step=upstream.normalized_maximum_step*r.relative_spacing)
    modes=design.kinetics.perpendicular_modes
    kinetics=(;terminal_hybrid=merge(upstream,(;r.closed_half_steps,r.surface_angular_cells,physical_duration_s=horizon,
            step...)),
        extend_until_stationary=false,
        flux_energy_edges_J=Edge.burn_energy_nodes_keV(r.burn_energy_cells).*Edge.keV_J,
        parallel_cells=r.parallel_velocity_cells,magnetic_moment_cells=r.magnetic_moment_cells,
        r.pitch_cells,r.bootstrap_pitch_cells,r.bootstrap_energy_cells,
        perpendicular_modes=GK.PerpendicularModes(r.perpendicular_cutoff,modes.kx,modes.ky))
    orbit=(;maximum_steps_s=design.orbit.maximum_steps_s .* r.relative_spacing,
        particles_per_energy=r.orbit_particles_per_energy)
    base_dt=get(design.burn.support,:dt_s,Inf)
    burn=(;r.burn_energy_cells,r.sol_cells,r.collision_angle_nodes,dt_s=min(r.time_step_s,r.relative_spacing*base_dt),
        fast_energy_keV=exp.(range(log(4.),log(4100.);length=r.fast_alpha_energy_cells)))
    function measured(work,stage)
        t=time_ns();value=work()
        progress(stage,(time_ns()-t)*1e-9)
        value
    end
    expected_volume=sum(reactor_source_volumes(assembly))
    thermal_weights=measured("closed_core_pressure_quadrature") do
        closed_burn_thermal_weights(assembly,hybrid.grid)
    end
    actual_volume=sum(thermal_weights)
    actual_volume>0 || error("the toroidal core is outside the Hybrid pressure mesh")
    beta_iterations=Dict{String,Any}()
    beta_backtracks=Dict{String,Any}()
    function case_evidence(stage,data)
        ledger=startswith(stage,"finite_beta_iteration_") ? beta_iterations :
            startswith(stage,"finite_beta_backtrack_") ? beta_backtracks : nothing
        ledger===nothing && return
        ledger[stage]=Receipts.portable_mhd(data)
        beta_progress(stage,data)
    end
    reject=on_flux_rejection===nothing ? nothing : data->on_flux_rejection(merge(data,
        (;pressure_reference_volume_m3=expected_volume,pressure_quadrature_volume_m3=actual_volume)))
    design=merge(design,(;case_evidence,on_flux_rejection=reject))
    coupled,feedback=reactor_coupled_burn(design,(;kinetics,orbit,burn),physics.fuel;
        trace_end_apertures=false,progress,measured,finite_beta_feedback=true,thermal_weights,
        max_beta_iters=12,beta_damping=0.5,beta_rtol=CLOSED_BURN_BETA_RTOL,max_beta_backtracks=3)
    (;window,transport,hybrid,closed_sol)=coupled
    closure=quasi_stationary_burn_evidence(window)
    initial=window.initial_moments;final=window.terminal_inventory_moments
    function inventory_error(a,b)
        abs(a-b)/max(abs(a),abs(b),floatmin(Float64))
    end
    inventory_drift=maximum(vcat(
        inventory_error.(initial["density_m3"],final["density_m3"]),
        inventory_error.(initial["kinetic_energy_J_m3"],final["kinetic_energy_J_m3"]),
        [inventory_error(initial[k],final[k]) for k in ("fast_alpha_density_m3","fast_alpha_energy_J_m3")]))
    hybrid_audit=shared_hybrid_balance(hybrid)
    gross_ports=window.signed_boundary_powers_W
    drift=window.window_port_drift_W
    legs=[leg for row in closed_sol.fine_connections for leg in (row.forward,row.backward)]
    bays=[leg.target_bay for leg in legs]
    observations=(;fusion_W=window.fusion_power_W,neutron_W=window.neutron_power_W,
        target_W=window.target_heat_W,alpha_loss_W=-gross_ports["fast_alpha_wall"],
        sol_connection_m=closed_sol.connection_length_m)
    errors=(;fusion_W=drift["nuclear_release_and_transmutation"],neutron_W=drift["escaping_neutrons"],
        target_W=drift["target_heat"],alpha_loss_W=drift["fast_alpha_wall"],
        sol_connection_m=closed_sol.trace_grid_allowance_m)
    winding_identity=FusionConceptStage01.winding_geometry_identity(FusionConceptStage01.canonical_winding.(assembly.mainline_coils))
    applied_horizon=transport.fixed_spectrum_horizon_s-transport.settling_duration_s
    doublings=round(Int,log2(applied_horizon/horizon))
    0<=doublings<=get(upstream,:common_window_doublings,0) &&
        isapprox(applied_horizon,ldexp(horizon,doublings);rtol=1e-12) ||
        throw(ArgumentError("unregistered common gyrokinetic clock"))
    hybrid.steps==r.hybrid_steps && hybrid.fluid_solver==get(design.hybrid,:fluid_solver,:ssp_rk3) ||
        throw(ArgumentError("actual Hybrid integration differs from the refinement card"))
    measurement=(;window.alpha_electron_drag,resolution,hybrid_fluid_solver=String(hybrid.fluid_solver),
        hybrid_steps=hybrid.steps,geometry_sha256=assembly.geometry_sha256,controls,hybrid_cells=collect(expected_grid),hybrid_extent=(;extent...,core_radius_m),
        feedback,beta_iterations,beta_backtracks,observations,errors,inventory_drift,initial_inventory=initial,terminal_inventory=final,
        pressure_reference_volume_m3=expected_volume,pressure_quadrature_volume_m3=actual_volume,
        pressure_volume_relative_error=abs(expected_volume-actual_volume)/expected_volume,
        radial_boundary_transfer=window.radial_boundary_transfer,
        spectrum_domain=(;face=hasproperty(transport,:surface_quadrature) ? "terminal_plasma_emitting_surface" : "terminal_magnetic_axis_phi_zero",
            anchor_m=anchor,clock_field_T=B,horizon_s=applied_horizon,window_doublings=doublings,settling_duration_s=transport.settling_duration_s,
            winding_identity,hybrid_duration_s=hybrid.duration_s,perturbation_seed=GK.GK_PERTURBATION_SEED,
            perturbation_amplitude=design.kinetics.amplitude,
            trace_turns=last(coupled.terminal_input.evidence["periodic_trace_attempts"])["turns"],
            axis_quadrature_error_m=coupled.terminal_input.evidence["axis_mesh_discrepancy_m"],
            hybrid_cell_diagonal_m=hypot(hybrid.model.mhd.grid.dr,hybrid.model.mhd.grid.dz)),
        qualified_transport=transport.qualified,transport_parallel_boundary=transport.kinetic_parallel_boundary,
        neoclassical_trace_points=transport.neoclassical_trace_points,
        gyrokinetic_trace_points=transport.gyrokinetic_trace_points,transport_loss_cone=transport.loss_cone,
        transport_independent_balance=transport.independent_balance,
        hybrid_independent_balance=hybrid_audit.maximum_error,hybrid_numerical_floor_J=hybrid_audit.numerical_floor_injection_J,
        transport_numerical_floor_J=transport.numerical_floor_injection_J,
        positive_sources=window.source_rate_s>0 && observations.fusion_W>0 && observations.neutron_W>0,
        resolved_launches=closed_sol.resolved_launches,limiter_bays=bays,
        minimum_connection_m=closed_sol.minimum_connection_m,
        all_limiter_legs=all(l->l.status==:limiter_target,legs),
        window=Dict("start_s"=>window.time_start_s,"end_s"=>window.time_end_s,
            "step_s"=>window.integration_step_s,"steps"=>window.steps,
            "relative_power_drift"=>closure===nothing ? Inf : closure["relative_power_drift"],
            "relative_storage_drift"=>closure===nothing ? Inf : closure["relative_storage_drift"],
            "balance"=>window.balance.independent_balance,"floor_J"=>window.balance.numerical_floor_injection_J))
    retain_solution ? (;measurement,coupled,feedback) : measurement
end

"""Recompute three radial grids on this design and pass the fine burn to the plant."""
function closed_candidate_refinement(design;progress,check_deadline)
    measurements=Dict{String,Any}[]
    fine=nothing
    subject=design.closed_refinement_subject
    factor=closed_hybrid_step_factor(subject)
    for level in 0:2
        r=closed_burn_grid(level;hybrid_step_factor=factor)
        name="closed_candidate_grid_$(level)"
        check_deadline(name)
        trial=design.closed_refinement_design(r)
        trial.closed_refinement_subject==design.closed_refinement_subject &&
            get(trial.hybrid,:fluid_solver,:ssp_rk3)==get(design.hybrid,:fluid_solver,:ssp_rk3) &&
            reactor_alpha_drag(trial,(;))==reactor_alpha_drag(design,(;)) &&
            trial.assembly.geometry_sha256==design.assembly.geometry_sha256 && trial.burn.controls==design.burn.controls &&
            trial.burn.window==design.burn.window && trial.burn.terminal_impurities==design.burn.terminal_impurities ||
            throw(ArgumentError("radial refinement changed the candidate geometry, fluid solver, controls, time or initial impurities"))
        stage_progress=(stage,seconds)->begin
            check_deadline(name*"_"*stage);progress(name*"_"*stage,seconds)
        end
        value=closed_burn_grid_measure(trial,r;progress=stage_progress,retain_solution=(level==2),
            on_flux_rejection=get(design,:on_flux_rejection,nothing))
        level==2 && (fine=value)
        push!(measurements,Receipts.portable_mhd(level==2 ? value.measurement : value))
        get(design,:case_evidence,(stage,data)->nothing)(name,(;level,grid_qualified=closed_burn_grid_qualified(last(measurements))))
    end
    comparison=closed_burn_grid_comparison(measurements;subject)
    evidence=Dict("schema"=>"l5_same_candidate_closed_grids_v1","geometry_sha256"=>design.assembly.geometry_sha256,
        "coordinates"=>collect(design.closed_refinement_coordinates),"controls"=>collect(design.burn.controls),
        "subject"=>design.closed_refinement_subject,"subject_sha256"=>Receipts.payload_sha256(design.closed_refinement_subject),
        "measurements"=>measurements,"grid_sha256"=>Receipts.payload_sha256.(measurements),
        "comparison"=>Receipts.portable_mhd(comparison),
        "fine_exchange_sha256"=>Receipts.payload_sha256(last(measurements)["radial_boundary_transfer"]),
        "experimental_spectrum_validated"=>false)
    (;fine.coupled,fine.feedback,evidence)
end

function closed_candidate_evidence_pass(evidence,geometry,coordinates,exchange_sha256;mainline_fingerprint=nothing)
    evidence isa AbstractDict || return false
    try
        m=evidence["measurements"]
        subject=evidence["subject"]
        evidence["schema"]=="l5_same_candidate_closed_grids_v1" && evidence["geometry_sha256"]==geometry &&
            get(subject,"mainline_fingerprint",nothing)==mainline_fingerprint &&
            subject["geometry_sha256"]==geometry && subject["controls"]==evidence["controls"] &&
            Receipts.payload_sha256(subject)==evidence["subject_sha256"] &&
            subject["coordinate_vector"]==evidence["coordinates"]==coordinates && !isempty(coordinates) &&
            all(x->x isa Real && isfinite(x),coordinates) && length(m)==3 && closed_burn_subject_matches(subject,m) &&
            Receipts.payload_sha256.(m)==evidence["grid_sha256"] &&
            evidence["fine_exchange_sha256"]==exchange_sha256==Receipts.payload_sha256(last(m)["radial_boundary_transfer"]) &&
            all(x->x["spectrum_domain"]["face"]=="terminal_plasma_emitting_surface" && closed_surface_exchange_replayed(x),m) || return false
        comparison=closed_burn_grid_comparison(m;subject)
        comparison.qualified && Receipts.portable_mhd(comparison)==evidence["comparison"]
    catch err
        err isa Union{ArgumentError,KeyError,BoundsError,MethodError,DomainError,DimensionMismatch,TypeError} || rethrow()
        false
    end
end

function closed_grid_power_allowance(bound,evidence,support)
    (bound===nothing || evidence===nothing) && return bound
    spectrum=evidence["comparison"]["spectrum"]
    get(spectrum,"numerically_resolved",false) || return nothing
    streams=spectrum["comparisons"]
    δN=support.area*sum(x["number_flux"]["absolute_empirical_band"] for x in streams)
    δQ=support.area*sum(x["energy_flux"]["absolute_empirical_band"] for x in streams)
    δH=δN*last(support.g.energy)*Edge.keV_J
    relative=maximum(x[k]["relative_empirical_band"] for x in streams for k in ("number_flux","energy_flux"))
    (;conductive_W=bound.conductive_W+δQ,particle_s=bound.particle_s+δN,
        particle_enthalpy_W=bound.particle_enthalpy_W+δH,relative_allowance=bound.relative_allowance+relative)
end

function closed_burn_grid_qualified(m)
    w=m["window"];f=m["feedback"]
    face=get(m,"radial_boundary_transfer",nothing)
    face isa AbstractDict && get(face,"model","")=="closed_dt_e_energy_bins" &&
        all(k->get(face,k,nothing) isa Real && 0<=face[k]<1e-6,("max_particle_relative_error","max_power_relative_error")) &&
        f["converged"] && f["iterations"]>=2 && length(m["beta_iterations"])==f["iterations"] &&
        length(m["beta_backtracks"])==f["backtracks"] &&
        0<=m["pressure_volume_relative_error"]<=.01 &&
        all(x->0<=x<=CLOSED_BURN_BETA_RTOL,(f["pressure_residual"],f["field_residual"],f["beta_residual"])) &&
        m["qualified_transport"] && m["transport_parallel_boundary"]=="periodic" &&
        iszero(m["transport_loss_cone"]) && m["gyrokinetic_trace_points"]>=3 &&
        m["neoclassical_trace_points"]>=5 &&
        m["all_limiter_legs"] && m["resolved_launches"]>=8 &&
        length(m["limiter_bays"])==2m["resolved_launches"] && m["minimum_connection_m"]>0 &&
        m["positive_sources"] && w["step_s"]>0 && w["end_s"]-w["start_s"]>=16w["step_s"] &&
        all(x->0<=x<1e-6,(m["hybrid_independent_balance"],m["transport_independent_balance"],w["balance"])) &&
        all(iszero,(m["hybrid_numerical_floor_J"],m["transport_numerical_floor_J"],w["floor_J"])) &&
        all(x->0<=x<=CLOSED_BURN_GRID_RTOL,(m["inventory_drift"],w["relative_power_drift"],w["relative_storage_drift"]))
end

function closed_burn_grid_comparison(measurements;subject=Dict())
    length(measurements)==3 || throw(ArgumentError("all three measured toroidal grids are required"))
    a,b,c=measurements
    drag=get(a,"alpha_electron_drag","stix_low_speed_v1")
    drag in ("stix_low_speed_v1","maxwellian_speed_v1") &&
        all(m->get(m,"alpha_electron_drag","stix_low_speed_v1")==drag,measurements) ||
        throw(ArgumentError("toroidal grids use different alpha drag models"))
    factor=closed_hybrid_step_factor(subject)
    solver=get(subject,"hybrid_fluid_solver","ssp_rk3")
    explicit=any(k->haskey(subject,k),("hybrid_minimum_steps","hybrid_phase_multiple","hybrid_fluid_solver"))
    expected=[closed_burn_grid(level;hybrid_step_factor=factor) for level in 0:2]
    solver in ("ssp_rk3","backward_euler") && all(m["resolution"]==Receipts.portable_mhd(r) &&
        get(m,"hybrid_fluid_solver",explicit ? nothing : "ssp_rk3")==solver &&
        get(m,"hybrid_steps",explicit ? nothing : r.hybrid_steps)===r.hybrid_steps for (m,r) in zip(measurements,expected)) ||
        throw(ArgumentError("toroidal grid provenance does not match the refinement card"))
    all(m->m["geometry_sha256"]==a["geometry_sha256"] && m["controls"]==a["controls"],measurements) ||
        throw(ArgumentError("all toroidal grids must use identical physical geometry and controls"))
    spacing=[r.relative_spacing for r in expected]
    evidence=Dict{String,Any}()
    for key in ("fusion_W","neutron_W","target_W","alpha_loss_W","sol_connection_m")
        ys=Float64[m["observations"][key] for m in measurements]
        errors=Float64[m["errors"][key] for m in measurements]
        evidence[key]=refinement_evidence(ys,spacing;window_errors=errors)
    end
    windows=[m["window"] for m in measurements]
    same_window=all(w->all(k->isapprox(w[k],first(windows)[k];atol=64eps(first(windows)["end_s"]),rtol=0),
        ("start_s","end_s")),windows)
    same_limiter_legs=a["limiter_bays"]==b["limiter_bays"]==c["limiter_bays"]
    function matches_grid(m,r)
        e=m["hybrid_extent"]
        e==a["hybrid_extent"] || return false
        lengths=(e["rmax"]-e["rmin"],e["zmax"]-e["zmin"])
        required=map(w->2ceil(Int,w/e["core_radius_m"]),lengths)
        collect(required)==e["minimum_cells"] || return false
        nr,nz,nφ=guarded_hybrid_cells(r.hybrid_cells,required)
        collect(m["hybrid_cells"])==[nr+2,nz+2,nφ]
    end
    refined=all(matches_grid(m,r) for (m,r) in zip(measurements,expected)) &&
        windows[1]["step_s"]>windows[2]["step_s"]>windows[3]["step_s"] &&
        a["gyrokinetic_trace_points"]<b["gyrokinetic_trace_points"]<c["gyrokinetic_trace_points"]
    resolved=all(e->e.relative_empirical_band<=CLOSED_BURN_GRID_RTOL &&
        e.status in ("positive_observed_order","equal_at_recorded_precision"),values(evidence))
    spectrum=closed_spectrum_evidence(measurements)
    qual=same_window && same_limiter_legs && refined && resolved && spectrum.numerically_resolved &&
        all(closed_burn_grid_qualified,measurements)
    (;qualified=qual,same_window,same_limiter_legs,refined,resolved,evidence,spectrum)
end

function closed_burn_grid_jobs_valid(jobs)
    length(jobs)==3 && allunique(jobs) &&
        all(id->id isa AbstractString && occursin(r"^[1-9][0-9]*$",id),jobs)
end

function closed_burn_grid_replayed(payload)
    get(payload,"method","")==CLOSED_BURN_CONVERGENCE_SCHEMA || return false
    try
        measurements=payload["measurements"]
        metadata=payload["grid_provenance"]
        digests=payload["grid_receipt_sha256"]
        length(measurements)==length(metadata)==length(digests)==3 || return false
        jobs=payload["grid_jobs"]
        closed_burn_grid_jobs_valid(jobs) && payload["grid_status"]==fill("computed",3) || return false
        shared=Dict(k=>payload[k] for k in ("inputs_sha256","source_sha256","source_tree"))
        subject=get(first(metadata),"closed_subject",nothing)
        for (i,meta) in enumerate(metadata)
            get(meta,"closed_subject",nothing)==subject || return false
            meta["schema"]==CLOSED_BURN_CONVERGENCE_SCHEMA && meta["level"]==i-1 &&
                meta["status"]=="computed" && meta["qualified"]===true && meta["job_id"]==jobs[i] &&
                meta["julia_version"]==first(metadata)["julia_version"] || return false
            child=merge(meta,shared,Dict("measurement"=>measurements[i]))
            Receipts.payload_sha256(child)==digests[i] || return false
        end
        check=closed_burn_grid_comparison(measurements)
        check.qualified && Receipts.portable_mhd(check.spectrum)==payload["numeric_spectrum_evidence"]
    catch err
        err isa Union{ArgumentError,KeyError,BoundsError,MethodError,DomainError,DimensionMismatch} || rethrow()
        false
    end
end

function closed_burn_subject_matches(subject,measurements)
    subject isa AbstractDict || return false
    try
        all(measurements) do m
            doublings=get(m["spectrum_domain"],"window_doublings",0)
            doublings isa Integer && 0<=doublings<=get(subject,"common_window_doublings",0) &&
            get(m,"alpha_electron_drag","stix_low_speed_v1")==get(subject,"alpha_electron_drag","stix_low_speed_v1") &&
                m["geometry_sha256"]==subject["geometry_sha256"] && m["controls"]==subject["controls"] &&
                m["spectrum_domain"]["hybrid_duration_s"]==subject["hybrid_duration_s"] &&
                isapprox(m["spectrum_domain"]["horizon_s"],ldexp(subject["kinetic_duration_s"],doublings);rtol=1e-12,atol=0.) &&
                (!haskey(subject,"kinetic_settling_duration_s") ||
                    isapprox(m["spectrum_domain"]["settling_duration_s"],subject["kinetic_settling_duration_s"];rtol=1e-12,atol=0.)) &&
                isapprox(m["window"]["start_s"],subject["measurement_start_s"];rtol=1e-10,atol=128eps(subject["burn_duration_s"])) &&
                isapprox(m["window"]["end_s"],subject["burn_duration_s"];rtol=1e-10,atol=0.)
        end
    catch err
        err isa Union{ArgumentError,KeyError,MethodError,TypeError,DomainError} || rethrow()
        false
    end
end

function closed_burn_production_evidence(payload)
    closed_burn_grid_replayed(payload) && get(payload,"whole_closed_toroidal_burn_validated",false)===true &&
        closed_burn_subject_matches(get(first(payload["grid_provenance"]),"closed_subject",nothing),payload["measurements"]) &&
        all(m->m["spectrum_domain"]["face"]=="terminal_plasma_emitting_surface" && closed_surface_exchange_replayed(m),
            get(payload,"measurements",[]))
end
