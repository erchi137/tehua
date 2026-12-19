const CLOSED_BURN_CONVERGENCE_SCHEMA="l5_full_closed_toroidal_burn_grid_v3"
const CLOSED_BURN_BETA_RTOL=0.01
const CLOSED_BURN_GRID_RTOL=0.10

function closed_burn_grid(level::Integer)
    r=edge_refinement(level)
    scale=1+level/2
    (;r...,hybrid_cells=(12+6level,12+6level,24+12level),hybrid_steps=96+48level,
        hybrid_markers=96+48level,parallel_velocity_cells=4+2level,magnetic_moment_cells=3+level,
        perpendicular_cutoff=1+level,closed_half_steps=64+32level,pitch_cells=12+6level,
        bootstrap_pitch_cells=8+4level,bootstrap_energy_cells=8+4level,
        orbit_particles_per_energy=64+32level,time_step_s=1/(48_000scale))
end

# Match Hybrid pressure on the emitting solid used by the burn and orbit
# source. The computational atmosphere is outside this control volume.
function closed_burn_thermal_weights(assembly,grid)
    N=Neutronics
    core=assembly.geometry.solids[assembly.plasma_boundary]
    weights=zeros(grid.cells)
    nodes=(-0.8611363115940526,-0.3399810435848563,0.3399810435848563,0.8611363115940526)
    gauss=(0.3478548451374538,0.6521451548625461,0.6521451548625461,0.3478548451374538)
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
        beta_progress=(stage,data)->nothing)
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
    expected_grid=(r.hybrid_cells[1]+2,r.hybrid_cells[2]+2,r.hybrid_cells[3])
    hybrid.grid.cells==expected_grid && hybrid.steps==r.hybrid_steps &&
        length(hybrid.particles.weight)==r.hybrid_markers ||
        throw(ArgumentError("Hybrid grid and sampling differ from the declared refinement"))
    card=design.burn.closed_sol
    design=merge(design,(;burn=merge(design.burn,(;closed_sol=merge(card,
        (;maximum_step_m=card.maximum_step_m*r.relative_spacing))))))
    upstream=design.kinetics.terminal_hybrid
    modes=design.kinetics.perpendicular_modes
    kinetics=(;terminal_hybrid=merge(upstream,(;r.closed_half_steps,
            normalized_maximum_step=upstream.normalized_maximum_step*r.relative_spacing)),
        parallel_cells=r.parallel_velocity_cells,magnetic_moment_cells=r.magnetic_moment_cells,
        r.pitch_cells,r.bootstrap_pitch_cells,r.bootstrap_energy_cells,
        perpendicular_modes=GK.PerpendicularModes(r.perpendicular_cutoff,modes.kx,modes.ky))
    orbit=(;maximum_steps_s=design.orbit.maximum_steps_s .* r.relative_spacing,
        particles_per_energy=r.orbit_particles_per_energy)
    burn=(;r.burn_energy_cells,r.sol_cells,r.collision_angle_nodes,dt_s=r.time_step_s,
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
    design=merge(design,(;case_evidence))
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
    (;resolution,geometry_sha256=assembly.geometry_sha256,controls,hybrid_cells=collect(expected_grid),
        feedback,beta_iterations,beta_backtracks,observations,errors,inventory_drift,initial_inventory=initial,terminal_inventory=final,
        pressure_reference_volume_m3=expected_volume,pressure_quadrature_volume_m3=actual_volume,
        pressure_volume_relative_error=abs(expected_volume-actual_volume)/expected_volume,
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
end

function closed_burn_grid_qualified(m)
    w=m["window"];f=m["feedback"]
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

function closed_burn_grid_comparison(measurements)
    length(measurements)==3 || throw(ArgumentError("all three measured toroidal grids are required"))
    a,b,c=measurements
    expected=[closed_burn_grid(level) for level in 0:2]
    all(m["resolution"]==Receipts.portable_mhd(r) for (m,r) in zip(measurements,expected)) ||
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
    same_window=all(w->isapprox(w["start_s"],first(windows)["start_s"];atol=maximum(x->x["step_s"],windows),rtol=0) &&
        w["end_s"]==first(windows)["end_s"],windows)
    same_limiter_legs=a["limiter_bays"]==b["limiter_bays"]==c["limiter_bays"]
    refined=a["hybrid_cells"]!=b["hybrid_cells"]!=c["hybrid_cells"] &&
        windows[1]["step_s"]>windows[2]["step_s"]>windows[3]["step_s"] &&
        a["gyrokinetic_trace_points"]<b["gyrokinetic_trace_points"]<c["gyrokinetic_trace_points"]
    resolved=all(e->e.relative_empirical_band<=CLOSED_BURN_GRID_RTOL &&
        e.status in ("positive_observed_order","equal_at_recorded_precision"),values(evidence))
    qual=same_window && same_limiter_legs && refined && resolved && all(closed_burn_grid_qualified,measurements)
    (;qualified=qual,same_window,same_limiter_legs,refined,resolved,evidence)
end

function closed_burn_production_evidence(payload)
    get(payload,"method","")==CLOSED_BURN_CONVERGENCE_SCHEMA || return false
    check=closed_burn_grid_comparison(payload["measurements"])
    check.qualified
end
