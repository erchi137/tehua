"""Advance the existing two-fluid equations with the declared physical coils.

The caller supplies the initial plasma state and boundary model. No benchmark
initial condition or periodic image lattice is inserted. The frozen solver's
cylindrical grid remains its actual domain; a shaped-wall cut-cell model is
not implied. The returned audit includes measured wall and winding impulses.
"""
function shared_mhd_trajectory(assembly;grid,initial,physics,wall,drive,duration_s,steps,nonideal_solver::Symbol=:auto)
    M=GK.MHD3D;C=GK.Coils
    steps isa Integer && steps>0 && isfinite(duration_s)&&duration_s>0 ||
        throw(ArgumentError("positive MHD duration and step count required"))
    !grid.periodic_z || throw(ArgumentError("finite physical coils require a nonperiodic axial domain"))
    wires=[C.Winding(c.vertices_m,c.current_A,c.radius_m) for c in assembly.mainline_coils]
    field=C.prepare_field(wires)
    background=M.project_background(field,grid)
    state=M.M.copy_state!(M.MHDState(grid),initial)
    preserved=M.M.copy_state!(M.MHDState(grid),initial)
    model=M.TrajectoryModel3D(grid,physics,wall,drive,duration_s/steps)
    workspace=M.MHD3DWorkspace(grid,background;measure_wall=true)
    ledger=M.TwoFluidLedger()
    initial_modes=M.nonaxisymmetric_energy(state,grid)
    for step in 1:steps
        ledger+=M.step!(state,workspace,grid,physics,wall,drive,(step-1)*model.dt,model.dt;nonideal_solver)
    end
    run=(;model,initial=preserved,final=state,background,ledger,wires,field,steps,
        initial_modes,final_modes=M.nonaxisymmetric_energy(state,grid))
    audit=M.audit_3d_trajectory(run)
    audit.passed || throw(DomainError(audit.max_relative_error,"shared-field MHD inventory audit failed"))
    (;run...,audit,duration_s=Float64(duration_s),
        boundary_scope="declared cylindrical computational boundary; no shaped-wall cut cells",
        equilibrium_convergence_established=false)
end

"""Bound the signed turbulent contribution around the reported late-window flux."""
function closed_turbulence_window_bound(evolution,species,neoconductive,neoparticle)
    duration=evolution.averaging_window_duration
    length(duration)==2 && all(x->isfinite(x)&&x>0,duration) || return nothing
    heat=evolution.heat_W_m2
    particles=evolution.particle_m2_s
    all(isfinite,heat) && all(isfinite,particles) || return nothing
    enthalpy=[1.5s.temperature_J for s in species]
    conductive=heat-enthalpy.*particles
    function band(windows,background)
        first=windows[:,1];last=windows[:,2]
        absolute_upper=max.(abs.(first),abs.(last)).+abs.(last-first)
        nominal=background+last
        allowance=abs.(last)+absolute_upper
        (;windows=(first,last),absolute_upper,allowance,nominal,
            total_interval=(nominal-allowance,nominal+allowance))
    end
    conductive_bound=band(conductive,neoconductive)
    particle_bound=band(particles,neoparticle)
    relative(b)=maximum(b.allowance ./ max.(abs.(b.nominal),floatmin(Float64)))
    relative_allowance=max(relative(conductive_bound),relative(particle_bound))
    (;conductive_W_m2=conductive_bound,particle_m2_s=particle_bound,raw_heat_windows_W_m2=(heat[:,1],heat[:,2]),
        sampled_normalized_duration=duration,relative_allowance,
        scope="two finite windows; upper magnitude is maximum observed magnitude plus the observed window change")
end

"""Neoclassical and nonlinear gyrokinetic response on the same physical field.

Species temperatures, densities, logarithmic gradients and collision rates
are physical inputs, not values copied from another candidate's Oracle.
Parallel boundary conditions are explicit. A closed response requires the
upstream trace/metric seam checks; an open response uses its reservoir
boundary. The existing nonperiodic GK kernel has reflecting end conditions.
"""
function shared_kinetic_transport(assembly;field=shared_reactor_field(assembly),
    seed_position,radial_direction,half_length_m,trace_points,kinetic_stride,
    reference_radius_m,physical_species,reference_mass_kg,reference_temperature_J,
    reference_density_m3,parallel_boundary,parallel_cells,magnetic_moment_cells,
    pitch_cells,bootstrap_pitch_cells,bootstrap_energy_cells,perpendicular_modes,
    duration_s,maximum_step_s,amplitude,maximum_delta_f=0.3,extend_until_stationary=true,
    electromagnetic=0.,debye_length=0.,measured_tube=nothing,neoclassical_stride=1,require_periodic_seam=false,
    allow_local_closed_trace=false)
    parallel_boundary in (:open,:closed) || throw(ArgumentError("parallel boundary must be physical open or closed"))
    trace_points>=5 && isodd(trace_points) && kinetic_stride isa Integer && kinetic_stride>=1 &&
        (trace_points-1)%kinetic_stride==0 && (trace_points-1)÷kinetic_stride+1>=3 ||
        throw(ArgumentError("the kinetic mesh must be an exact subsampling of the physical trace"))
    neoclassical_stride isa Integer && neoclassical_stride>=1 &&
        (trace_points-1)%neoclassical_stride==0 && (trace_points-1)÷neoclassical_stride+1>=5 ||
        throw(ArgumentError("the neoclassical mesh must retain both physical trace endpoints"))
    all(x->isfinite(x)&&x>0,(reference_mass_kg,reference_temperature_J,reference_density_m3,
        reference_radius_m,half_length_m,duration_s,maximum_step_s)) ||
        throw(ArgumentError("positive physical kinetic scales and times required"))
    tube=measured_tube===nothing ? GK.trace_flux_tube(field.native,seed_position,radial_direction;half_length_m,points=trace_points) : measured_tube
    length(tube.arc_m)==trace_points && isapprox(last(tube.arc_m),half_length_m;rtol=1e-12) &&
        isapprox(tube.position_m[:,(trace_points+1)÷2],collect(seed_position);rtol=1e-12) ||
        throw(ArgumentError("kinetic grid differs from the measured trace"))
    local_closed_trace=false
    if require_periodic_seam && !(parallel_boundary==:closed && kinetic_trace_seam(tube).passed)
        allow_local_closed_trace && parallel_boundary==:closed ||
            throw(ArgumentError("the declared toroidal kinetic trace does not close at its periodic seam"))
        boundary=assembly.geometry.solids[assembly.first_wall_boundary]
        inside(t)=all(p->Neutronics.contains_point(boundary,p),eachcol(t.position_m))
        if !inside(tube) && measured_tube===nothing
            for factor in (.5,.25,.125)
                tube=GK.trace_flux_tube(field.native,seed_position,radial_direction;
                    half_length_m=factor*half_length_m,points=trace_points)
                inside(tube) && break
            end
        end
        inside(tube) ||
            throw(ArgumentError("the local toroidal kinetic trace leaves the declared first wall"))
        local_closed_trace=true
    end
    B=tube.strength_T[(trace_points+1)÷2]
    speed=sqrt(reference_temperature_J/reference_mass_kg)
    rho=reference_mass_kg*speed/(FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C*B)
    scales=GK.GKScales(B,rho,reference_temperature_J,speed,reference_density_m3)
    species=[GK.GKSpecies(p.mass_kg/reference_mass_kg,p.charge_number,p.density_m3/reference_density_m3,
        p.temperature_J/reference_temperature_J,p.density_gradient_m_inv*rho,
        p.temperature_gradient_m_inv*rho,p.thermal_scattering_s_inv*rho/speed) for p in physical_species]
    neoclassical_tube=GK.sample_tube(tube,neoclassical_stride)
    mono=GK.monoenergetic_transport(neoclassical_tube;pitch_cells,reference_radius_m)
    neo=GK.ambipolar_transport(physical_species,mono.coefficient)
    bootstrap=parallel_boundary==:closed && !local_closed_trace ?
        GK.bootstrap_response(neoclassical_tube,physical_species,neo.electric_field_V_m;
            pitch_cells=bootstrap_pitch_cells,energy_cells=bootstrap_energy_cells) :
        Edge.open_bootstrap(neoclassical_tube,physical_species,neo.electric_field_V_m;
            pitch_cells=bootstrap_pitch_cells,energy_cells=bootstrap_energy_cells)
    kinetic_tube=GK.sample_tube(tube,kinetic_stride)
    phase=GK.gk_phase_grid(kinetic_tube,scales,species;parallel_cells,magnetic_moment_cells,
        periodic=parallel_boundary==:closed && !local_closed_trace)
    kinetics=GK.GKKinetics(phase,species;electromagnetic,debye_length)
    time_unit=rho/speed
    evolution=GK.evolve_gyrokinetic(kinetics,scales,perpendicular_modes;
        duration=duration_s/time_unit,maximum_step=maximum_step_s/time_unit,
        amplitude,maximum_delta_f,extend_until_stationary)
    heat=vec(evolution.heat_W_m2[:,2]);particles=vec(evolution.particle_m2_s[:,2])
    conductive=[heat[i]-1.5p.temperature_J*particles[i] for (i,p) in enumerate(physical_species)]
    neoconductive=[-p.density_m3*p.temperature_J*p.temperature_gradient_m_inv*neo.heat_diffusivity_m2_s[i]
        for (i,p) in enumerate(physical_species)]
    damping=last(evolution.free_energy_J)<1e-12first(evolution.free_energy_J)
    turbulence_bound=parallel_boundary==:closed ?
        closed_turbulence_window_bound(evolution,physical_species,neoconductive,neo.particle_flux_m2_s) : nothing
    negligible_turbulence=turbulence_bound!==nothing && turbulence_bound.relative_allowance<=1e-6 &&
        evolution.entropy_weighted_delta_f<=maximum_delta_f
    qualified=!local_closed_trace && (evolution.quasi_stationary||damping||negligible_turbulence) && evolution.balance.relative_defect<1e-6 &&
        evolution.numerical_floor_injection_J==0 && neo.ambipolar_residual<1e-8 && bootstrap.linear_residual<1e-8
    qualification_basis=evolution.quasi_stationary ? "relative_stationary" : damping ? "damped" :
        negligible_turbulence ? "two_window_absolute_negligible" : "unqualified"
    loss_cone=parallel_boundary==:closed ? 0. :
        1-sqrt(1-minimum(tube.strength_T)/min(tube.strength_T[1],tube.strength_T[end]))
    (;tube,scales,physical_species,species,mono,neoclassical=neo,bootstrap,evolution,qualified,
        turbulence_bound,qualification_basis,
        neoclassical_trace_points=length(neoclassical_tube.arc_m),gyrokinetic_trace_points=length(kinetic_tube.arc_m),
        field_scope=field.scope,parallel_boundary,
        kinetic_parallel_boundary=parallel_boundary==:closed && !local_closed_trace ? "periodic" : "reflecting local response",
        local_closed_trace,
        total_conductive_heat_W_m2=conductive+neoconductive,
        total_particle_flux_m2_s=particles+neo.particle_flux_m2_s,
        turbulent_heat_W_m2=heat,turbulent_particle_flux_m2_s=particles,
        loss_cone,Er_V_m=neo.electric_field_V_m,Jbs_A_m2=bootstrap.current_A_m2,
        independent_balance=evolution.balance.relative_defect,
        elapsed_physical_time_s=evolution.normalized_duration*time_unit,
        numerical_floor_injection_J=evolution.numerical_floor_injection_J,
        global_kinetic_equilibrium_established=false)
end

const KINETIC_BURN_INWARD_REASON="burn cooling/outflow cannot represent inward kinetic flux"

"""Conservative finite-volume rates from measured kinetic flux densities.

The supplied volume, radial area and target area are geometric integrals.
Negative net conductive loss or inward particle flux is rejected because the
preserved burn solver's cooling/outflow operators cannot represent it.
"""
function kinetic_burn_support(transport,orbit;volume_m3,radial_area_m2,target_area_m2,
    connection_length_m,burn_energy_cells,fast_energy_keV,sol_cells,dt_s,collision_angle_nodes=nothing,
    fuel=GK.MHD3D.M.DT_FUEL)
    all(x->isfinite(x)&&x>0,(volume_m3,radial_area_m2,target_area_m2,connection_length_m,dt_s)) &&
        burn_energy_cells>=8 && sol_cells>=3 || throw(ArgumentError("positive physical burn geometry and grid required"))
    ions=findall(p->p.charge_number>0,transport.physical_species)
    electrons=findall(p->p.charge_number<0,transport.physical_species)
    !isempty(ions) && length(electrons)==1 || throw(ArgumentError("ions and one electron kinetic species required"))
    ion_n=sum(transport.physical_species[i].density_m3 for i in ions)
    ion_energy=sum(1.5transport.physical_species[i].density_m3*transport.physical_species[i].temperature_J for i in ions)
    electron_energy=sum(1.5transport.physical_species[i].density_m3*transport.physical_species[i].temperature_J for i in electrons)
    ion_cooling=radial_area_m2*sum(transport.total_conductive_heat_W_m2[ions])/(volume_m3*ion_energy)
    electron_cooling=radial_area_m2*sum(transport.total_conductive_heat_W_m2[electrons])/(volume_m3*electron_energy)
    particle_rate=radial_area_m2*sum(transport.total_particle_flux_m2_s[ions])/(volume_m3*ion_n)
    all(x->isfinite(x)&&x>=0,(ion_cooling,electron_cooling,particle_rate)) ||
        throw(DomainError((ion_cooling,electron_cooling,particle_rate),KINETIC_BURN_INWARD_REASON))
    particle_rate>0 || transport.loss_cone>0 || throw(ArgumentError("burn outflow needs an actual radial or passing loss"))
    isempty(orbit.rows) && throw(ArgumentError("measured energy-dependent alpha losses required"))
    grid=collision_angle_nodes===nothing ? Edge.burn_grid(burn_energy_cells;fuel) :
        Edge.burn_grid(burn_energy_cells;angles=collision_angle_nodes,fuel)
    (;g=grid,sol_cells=SOLDiscretization(sol_cells,connection_length_m),dt=Float64(dt_s),
        fast_energy=Float64.(fast_energy_keV),orbit,volume=Float64(volume_m3),area=Float64(radial_area_m2),
        area0=Float64(target_area_m2),half_length=connection_length_m/2,ion_cooling,electron_cooling,particle_rate,
        transport=(;Jbs_A_m2=transport.Jbs_A_m2,loss_cone=transport.loss_cone),
        physical_fluxes=(;ion_conductive_W=radial_area_m2*sum(transport.total_conductive_heat_W_m2[ions]),
            electron_conductive_W=radial_area_m2*sum(transport.total_conductive_heat_W_m2[electrons]),
            outward_particles_s=radial_area_m2*sum(transport.total_particle_flux_m2_s[ions])),
        fine=false,upstream_sha="computed_shared_geometry_response")
end
