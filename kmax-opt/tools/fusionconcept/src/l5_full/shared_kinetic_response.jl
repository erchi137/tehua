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

function closed_face_fluxes(heat,particles,physical_species,neo)
    carried_energy=1.5.*getproperty.(physical_species,:temperature_J)
    neoconductive=neo.energy_flux_W_m2.-carried_energy.*neo.particle_flux_m2_s
    total_energy=heat.+neo.energy_flux_W_m2
    total_particles=particles.+neo.particle_flux_m2_s
    (;neoconductive,total_energy,conductive=total_energy.-carried_energy.*total_particles)
end

# Reconstruct the signed density from the three common cell moments.
# A realizable one-sign measure needs no counterstream. Otherwise use
# the degree-two moment projection and integrate its sign intervals.
function joint_shell_directions!(outward,inward,edges,species)
    for I in CartesianIndices(outward.particle_m2_s)
        b,p,_=Tuple(I)
        a=map(x->x[I],values(outward))
        d=map(x->x[I],values(inward))
        (iszero(a[1]) || iszero(d[1])) && continue
        net=a.-d
        lo=edges[b]
        tail=b==length(edges)
        width=tail ? species[p].temperature_J : edges[b+1]-lo
        n,q,v=sign(net[1]).*net
        upper=lo+width
        realizable=n>0 && q>=lo*n && v*n>=q*q &&
            (tail || (q<=upper*n && v<=(lo+upper)*q-lo*upper*n))
        if realizable
            for (j,key) in enumerate(keys(outward))
                outward[key][I]=max(net[j],0.)
                inward[key][I]=max(-net[j],0.)
            end
            continue
        end
        # Local coordinate x=(E-lo)/width, with weight 1 on [0,1]
        # or exp(-x) on the semi-infinite overflow interval.
        m0=net[1]
        m1=(net[2]-lo*m0)/width
        m2=(net[3]-lo*(net[2]+width*m1))/width^2
        gram=tail ? [1. 1. 2.;1. 2. 6.;2. 6. 24.] :
            [1/(i+j-1) for i in 1:3,j in 1:3]
        c0,c1,c2=gram\[m0,m1,m2]
        stop=tail ? Inf : 1.
        cuts=[0.,stop]
        disc=c1*c1-4c0*c2
        if disc>0
            r=-.5*(c1+copysign(sqrt(disc),c1))
            for root in (r/c2,c0/r)
                0<root<stop && push!(cuts,root)
            end
        end
        sort!(cuts)
        for side in (outward,inward),key in keys(side)
            side[key][I]=0.
        end
        for (x,y) in zip(cuts,cuts[2:end])
            integral(k)=tail ? GK.gamma_bin_mass(k+1,x,y;weight=Float64(factorial(k))) :
                (y-x)*sum(y^(k-j)*x^j for j in 0:k)/(k+1)
            moment(k)=c0*integral(k)+c1*integral(k+1)+c2*integral(k+2)
            count,first_moment,second=moment.(0:2)
            work=lo*count+width*first_moment
            square=lo*work+width*(lo*first_moment+width*second)
            side=count<0 ? inward : outward
            side.particle_m2_s[I]+=abs(count)
            side.energy_W_m2[I]+=abs(work)
            side.second_energy_moment_J2_m2_s[I]+=abs(square)
        end
        for (j,key) in enumerate(keys(outward))
            pos=outward[key][I];neg=inward[key][I]
            abs(pos-neg-net[j])<=1e-12*max(pos+neg,a[j]+d[j],floatmin(Float64)) ||
                throw(DomainError(I,"joint shell reconstruction lost a moment"))
        end
    end
end

function closed_face_spectrum(evolution,species,mono,neo,late_neo=neo)
    gk=evolution.energy_spectrum
    n=GK.ambipolar_shell_fluxes(species,mono.coefficient,neo,gk.edges_J)
    late=late_neo===neo ? n : GK.ambipolar_shell_fluxes(species,mono.coefficient,late_neo,gk.edges_J)
    combine(a,b,c)=a.+cat(b,c;dims=3)
    Γ=combine(gk.particle_m2_s,n.particle_m2_s,late.particle_m2_s)
    Q=combine(gk.energy_W_m2,n.energy_W_m2,late.energy_W_m2)
    function joint(a,b,c)
        map(combine,a,b,c)
    end
    outward=joint(gk.outward,n.outward,late.outward);inward=joint(gk.inward,n.inward,late.inward)
    joint_shell_directions!(outward,inward,gk.edges_J,species)
    reference_particle=evolution.particle_m2_s.+hcat(neo.particle_flux_m2_s,late_neo.particle_flux_m2_s)
    reference_energy=evolution.heat_W_m2.+hcat(neo.energy_flux_W_m2,late_neo.energy_flux_W_m2)
    # Verify the independently binned source against the ordinary reduction
    # in both physical windows, including the semi-infinite overflow bin.
    for (bins,expected) in ((Γ,reference_particle),(Q,reference_energy))
        measured=dropdims(sum(bins;dims=1);dims=1)
        magnitude=bins===Γ ? outward.particle_m2_s.+inward.particle_m2_s : outward.energy_W_m2.+inward.energy_W_m2
        scale=dropdims(sum(magnitude;dims=1);dims=1)
        all(abs.(measured.-expected).<=1e-10.*max.(scale,abs.(expected),floatmin(Float64))) ||
            throw(ArgumentError("energy-bin reduction differs from the measured kinetic moments"))
    end
    (;gk.edges_J,particle_m2_s=Γ,energy_W_m2=Q,outward,inward,gk.overflow_bin,gk.axes,gk.starts_s,gk.stops_s,gk.exposure_s,
        reference_particle,reference_energy)
end

"""Transfer signed interval moments to their two bounding burn energy nodes."""
function closed_spectrum_node_rates(spectrum,edges_J,order)
    spectrum.edges_J==edges_J || throw(ArgumentError("flux bin edges differ from the burn energy nodes"))
    Γ=spectrum.particle_m2_s[:,order,2];Q=spectrum.energy_W_m2[:,order,2]
    closed_bin_node_rates(edges_J,Γ,Q)
end

function closed_bin_node_rates(edges_J,Γ,Q)
    all(isfinite,Γ) && all(isfinite,Q) || throw(DomainError(NaN,"nonfinite energy-resolved boundary flux"))
    incoming=findfirst((Γ.<0).|(Q.<0))
    incoming===nothing || throw(DomainError((;bin=incoming[1],species=incoming[2],
        count=Γ[incoming],work=Q[incoming]),"measured inward energy shell has no discrete edge donor"))
    # A particle exactly at the final energy node is still representable.
    all(Q[end,:].==last(edges_J).*Γ[end,:]) ||
        throw(DomainError((;particles=Γ[end,:],energy=Q[end,:]),"kinetic flux extends beyond the discrete burn inventory"))
    rates=zeros(size(Γ))
    rates[end,:].=Γ[end,:]
    for j in axes(Γ,2), b in 1:length(edges_J)-1
        count,work=Γ[b,j],Q[b,j]
        lo,hi=edges_J[b],edges_J[b+1]
        lower=lo*count;upper=hi*count
        tol=16eps(Float64)*max(abs(work),upper)
        lower-tol<=work<=upper+tol || throw(DomainError((;bin=b,species=j,count,work),
            "signed shell moments need an inward donor or unresolved counterflow"))
        hot=clamp((work-lower)/(hi-lo),0.,count)
        rates[b,j]+=count-hot
        rates[b+1,j]+=hot
    end
    rates
end

function closed_spectrum_receipt(spectrum)
    Γ=spectrum.particle_m2_s[:,:,2];Q=spectrum.energy_W_m2[:,:,2]
    times=hasproperty(spectrum,:starts_s) ? (;spectrum.starts_s,spectrum.stops_s,spectrum.exposure_s,
        reference_particle_by_window=collect.(eachcol(spectrum.reference_particle)),
        reference_energy_by_window=collect.(eachcol(spectrum.reference_energy))) : (;)
    function slice(side,w)
        (;particles=collect.(eachcol(side.particle_m2_s[:,:,w])),energy=collect.(eachcol(side.energy_W_m2[:,:,w])),
            second_energy_moment=collect.(eachcol(side.second_energy_moment_J2_m2_s[:,:,w])))
    end
    directions=hasproperty(spectrum,:outward) ? (;directional_spectrum=(;
        early=(;outward=slice(spectrum.outward,1),inward=slice(spectrum.inward,1)),
        late=(;outward=slice(spectrum.outward,2),inward=slice(spectrum.inward,2)))) : (;)
    (;spectrum_edges_J=spectrum.edges_J,times...,directions...,
        early_particle_flux_by_species=collect.(eachcol(spectrum.particle_m2_s[:,:,1])),
        early_energy_flux_by_species=collect.(eachcol(spectrum.energy_W_m2[:,:,1])),
        late_particle_flux_by_species=collect.(eachcol(Γ)),
        late_energy_flux_by_species=collect.(eachcol(Q)),overflow_particle_flux_m2_s=Γ[end,:],
        overflow_energy_flux_W_m2=Q[end,:],
        inward_bins_by_species=[findall((Γ[:,i].<0).|(Q[:,i].<0)) for i in axes(Γ,2)])
end

function open_window_current_responses(species,coefficient,baseline,turbulent_particles)
    charges=getproperty.(species,:charge_number)
    slope=dot(charges,baseline.particle_field_response_m2_s_per_V_m)
    isfinite(slope) && slope>0 || throw(DomainError(slope,"nonpositive open SOL differential conductivity"))
    map(eachcol(turbulent_particles)) do particle_flux
        imposed_flux=baseline.particle_flux_m2_s.+particle_flux
        radial_electric_field=baseline.electric_field_V_m-dot(charges,imposed_flux)/slope
        response=GK.ambipolar_transport(species,coefficient;electric_field_V_m=radial_electric_field)
        total_flux=response.particle_flux_m2_s.+particle_flux
        current=closed_surface_current(total_flux,charges,1.)
        measurement=(;electric_field_V_m=radial_electric_field,charge_flux_m2_s=charges.*total_flux,
            current_A_m2=current.current_A,relative_residual=current.relative_residual,qualified=current.qualified)
        (;response,measurement)
    end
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
    allow_local_closed_trace=false,flux_energy_edges_J=nothing,open_parallel_circuit=false,section_parallel_spectrum=false,
    surface_normal_closure=false,settling_duration_s=0.,rhs_parallel=!surface_normal_closure,on_progress=nothing,progress_stride=4096,imex=false,imex_phase_limit=nothing,window_state=nothing)
    parallel_boundary in (:open,:closed) || throw(ArgumentError("parallel boundary must be physical open or closed"))
    !open_parallel_circuit || parallel_boundary==:open ||
        throw(ArgumentError("the open parallel circuit requires two open reservoirs"))
    !surface_normal_closure || (parallel_boundary==:closed && section_parallel_spectrum && flux_energy_edges_J!==nothing) ||
        throw(ArgumentError("surface-normal closure requires a closed section and resolved energy spectra"))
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
    anchor=argmin(abs.(tube.arc_m))
    length(tube.arc_m)==trace_points && isapprox((last(tube.arc_m)-first(tube.arc_m))/2,half_length_m;rtol=1e-12) &&
        isapprox(tube.position_m[:,anchor],collect(seed_position);rtol=1e-12) ||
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
    B=tube.strength_T[anchor]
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
        GK.bootstrap_response(neoclassical_tube,physical_species,surface_normal_closure ? 0. : neo.electric_field_V_m;
            pitch_cells=bootstrap_pitch_cells,energy_cells=bootstrap_energy_cells,section_spectrum=section_parallel_spectrum) :
        Edge.open_bootstrap(neoclassical_tube,physical_species,neo.electric_field_V_m;
            pitch_cells=bootstrap_pitch_cells,energy_cells=bootstrap_energy_cells,open_circuit=open_parallel_circuit)
    kinetic_tube=GK.sample_tube(tube,kinetic_stride)
    phase=GK.gk_phase_grid(kinetic_tube,scales,species;parallel_cells,magnetic_moment_cells,
        periodic=parallel_boundary==:closed && !local_closed_trace)
    kinetics=GK.GKKinetics(phase,species;electromagnetic,debye_length)
    time_unit=rho/speed
    evolution=GK.evolve_gyrokinetic(kinetics,scales,perpendicular_modes;
        duration=duration_s/time_unit,maximum_step=maximum_step_s/time_unit,
        max_windows=imex ? 9 : 8,max_horizon=(imex ? 256 : 16)*(duration_s/time_unit),
        amplitude,maximum_delta_f,extend_until_stationary,flux_energy_edges_J,rhs_parallel,on_progress,progress_stride,imex,imex_phase_limit,window_state,settling_duration=settling_duration_s/time_unit)
    early_neo=neo
    open_current_windows=nothing
    if open_parallel_circuit && flux_energy_edges_J!==nothing
        # The floating upstream SOL must receive the combined kinetic and
        # neoclassical charge flux. Evaluate the signed spectra at the two
        # corresponding electrostatic roots before testing real donor capacity.
        roots=open_window_current_responses(physical_species,mono.coefficient,neo,evolution.particle_m2_s)
        early_neo,neo=getproperty.(roots,:response)
        open_current_windows=getproperty.(roots,:measurement)
        bootstrap=Edge.open_bootstrap(neoclassical_tube,physical_species,neo.electric_field_V_m;
            pitch_cells=bootstrap_pitch_cells,energy_cells=bootstrap_energy_cells,open_circuit=true)
    end
    heat=vec(evolution.heat_W_m2[:,2]);particles=vec(evolution.particle_m2_s[:,2])
    measured_flux=parallel_boundary==:closed || flux_energy_edges_J!==nothing ? closed_face_fluxes(heat,particles,physical_species,neo) : nothing
    radial_energy_spectrum=flux_energy_edges_J!==nothing ?
        closed_face_spectrum(evolution,physical_species,mono,early_neo,neo) : nothing
    conductive=if measured_flux===nothing
        [heat[i]-1.5p.temperature_J*particles[i]-
            p.density_m3*p.temperature_J*p.temperature_gradient_m_inv*neo.heat_diffusivity_m2_s[i]
            for (i,p) in enumerate(physical_species)]
    else
        measured_flux.conductive
    end
    damping=last(evolution.free_energy_J)<1e-12first(evolution.free_energy_J)
    turbulence_bound=measured_flux!==nothing ?
        closed_turbulence_window_bound(evolution,physical_species,measured_flux.neoconductive,neo.particle_flux_m2_s) : nothing
    negligible_turbulence=parallel_boundary==:closed && turbulence_bound!==nothing && turbulence_bound.relative_allowance<=1e-6 &&
        evolution.entropy_weighted_delta_f<=maximum_delta_f
    qualified=!local_closed_trace && (evolution.quasi_stationary||damping||negligible_turbulence) && evolution.balance.relative_defect<1e-6 &&
        evolution.numerical_floor_injection_J==0 &&
        (open_current_windows!==nothing ? all(w->w.qualified,open_current_windows) :
            (surface_normal_closure || neo.ambipolar_residual<1e-8)) && bootstrap.linear_residual<1e-8
    qualification_basis=evolution.quasi_stationary ? "relative_stationary" : damping ? "damped" :
        negligible_turbulence ? "two_window_absolute_negligible" : "unqualified"
    loss_cone=parallel_boundary==:closed ? 0. :
        1-sqrt(1-minimum(tube.strength_T)/min(tube.strength_T[1],tube.strength_T[end]))
    (;tube,scales,physical_species,species,mono,neoclassical=neo,bootstrap,evolution,qualified,
        turbulence_bound,qualification_basis,radial_energy_spectrum,open_current_windows,
        neoclassical_trace_points=length(neoclassical_tube.arc_m),gyrokinetic_trace_points=length(kinetic_tube.arc_m),
        field_scope=field.scope,parallel_boundary,
        kinetic_parallel_boundary=parallel_boundary==:closed && !local_closed_trace ? "periodic" : "reflecting local response",
        local_closed_trace,
        total_conductive_heat_W_m2=conductive,
        closed_total_energy_flux_W_m2=parallel_boundary==:closed ? measured_flux.total_energy : nothing,
        total_particle_flux_m2_s=particles+neo.particle_flux_m2_s,
        turbulent_heat_W_m2=heat,turbulent_particle_flux_m2_s=particles,
        loss_cone,Er_V_m=neo.electric_field_V_m,Jbs_A_m2=bootstrap.current_A_m2,
        independent_balance=evolution.balance.relative_defect,
        elapsed_physical_time_s=evolution.normalized_duration*time_unit,
        # Fixed-window GK clips flux quadrature, but a relaxed final step
        # may advance the distribution beyond the requested sampling horizon.
         fixed_spectrum_horizon_s=flux_energy_edges_J===nothing ? nothing : evolution.spectrum_horizon*time_unit,settling_duration_s,
        final_flux_window_duration_s=last(evolution.averaging_window_duration)*time_unit,
        numerical_floor_injection_J=evolution.numerical_floor_injection_J,
        global_kinetic_equilibrium_established=false)
end

const KINETIC_BURN_INWARD_REASON="burn cooling/outflow cannot represent inward kinetic flux"
const SOL_RETURN_CAPACITY_REASON="required inward energy spectrum exceeds the upstream SOL Maxwellian supply"
const SOL_RETURN_GRID_REASON="upstream SOL thermal inventory is outside the finite burn energy grid"

"""Conservative finite-volume rates from measured kinetic flux densities.

The supplied volume, radial area and target area are geometric integrals.
The closed D/T/e face supplies particle and total kinetic-energy flux for
each species. The open model uses conductive cooling and passing losses.
"""
function kinetic_burn_support(transport,orbit;volume_m3,radial_area_m2,target_area_m2,
    connection_length_m,burn_energy_cells,fast_energy_keV,sol_cells,dt_s,collision_angle_nodes=nothing,
    fuel=GK.MHD3D.M.DT_FUEL,auxiliary_heater=nothing,shell_cold_fuel=nothing,sol_controls=nothing,on_flux_rejection=nothing,
    finite_return_screening=false,allow_return_adjustment=false,sol_boundary=nothing,neutron_breaks_eV=nothing,
    radial_boundary_law=:prescribed_flux,alpha_electron_drag=Edge.Hybrid.STIX_LOW_SPEED)
    all(x->isfinite(x)&&x>0,(volume_m3,radial_area_m2,target_area_m2,connection_length_m,dt_s)) &&
        burn_energy_cells>=8 && sol_cells>=3 || throw(ArgumentError("positive physical burn geometry and grid required"))
    recycling=sol_boundary===nothing ? .88 : sol_boundary["target_recycling_fraction"]
    aperture=sol_boundary===nothing ? .002 : sol_boundary["impurity_pump_area_m2"]
    sol=SOLDiscretization(sol_cells,connection_length_m,nothing,recycling)
    ions=findall(p->p.charge_number>0,transport.physical_species)
    electrons=findall(p->p.charge_number<0,transport.physical_species)
    !isempty(ions) && length(electrons)==1 || throw(ArgumentError("ions and one electron kinetic species required"))
    ion_n=sum(transport.physical_species[i].density_m3 for i in ions)
    ion_energy=sum(1.5transport.physical_species[i].density_m3*transport.physical_species[i].temperature_J for i in ions)
    electron_energy=sum(1.5transport.physical_species[i].density_m3*transport.physical_species[i].temperature_J for i in electrons)
    ion_cooling=radial_area_m2*sum(transport.total_conductive_heat_W_m2[ions])/(volume_m3*ion_energy)
    electron_cooling=radial_area_m2*sum(transport.total_conductive_heat_W_m2[electrons])/(volume_m3*electron_energy)
    particle_rate=radial_area_m2*sum(transport.total_particle_flux_m2_s[ions])/(volume_m3*ion_n)
    rates=(ion_cooling,electron_cooling,particle_rate)
    closed=get(transport,:parallel_boundary,:open)==:closed
    spectrum=get(transport,:radial_energy_spectrum,nothing)
    open_spectrum=!closed && spectrum!==nothing && hasproperty(spectrum,:outward)
    radial_boundary_law===:prescribed_flux || (radial_boundary_law===:axial_funded_effusion &&
        open_spectrum && get(transport,:open_current_windows,nothing)!==nothing &&
        length(transport.open_current_windows)==2 && transport.loss_cone>0 &&
        !finite_return_screening && !allow_return_adjustment && shell_cold_fuel===nothing) ||
        throw(ArgumentError("axial-funded effusion requires a kinetic open face, measured current and passing fuel"))
    function face_sample()
        species=map(eachindex(transport.physical_species)) do i
            p=transport.physical_species[i]
            particles=transport.total_particle_flux_m2_s[i]
            conductive=transport.total_conductive_heat_W_m2[i]
            total=closed ? transport.closed_total_energy_flux_W_m2[i] : open_spectrum ?
                spectrum.reference_energy[i,2] : conductive+1.5p.temperature_J*particles
            (;p.mass_kg,p.charge_number,p.density_m3,p.temperature_J,particle_flux_m2_s=particles,
                conductive_heat_flux_W_m2=conductive,total_energy_flux_W_m2=total)
        end
        sampled=get(transport,:radial_energy_spectrum,nothing)
        measured_times=sampled!==nothing && hasproperty(sampled,:stops_s)
        stop=measured_times ? last(sampled.stops_s) : transport.elapsed_physical_time_s
        start=measured_times ? last(sampled.starts_s) : stop-transport.final_flux_window_duration_s
        center=cld(size(transport.tube.position_m,2),2)
        area_evidence=hasproperty(transport,:surface_quadrature) ? (;transport.surface_quadrature,
            radial_area_basis="measured emitting-surface panels") : (;radial_area_basis="one flux tube extrapolated over the radial area")
        current_windows=get(transport,:open_current_windows,nothing)
        current_evidence=current_windows===nothing ? (;) : (;open_current_windows=current_windows)
        (;species,volume_m3,radial_area_m2,target_area_m2,area_evidence...,current_evidence...,
            connection_length_m,requested_burn_step_s=dt_s,flux_positive_direction="outward",
            total_energy_flux_basis=closed || open_spectrum ? "gyrokinetic late-window energy + ambipolar neoclassical energy" :
                "conductive + (3/2) temperature_J * particle_flux_m2_s",
            flux_tube_midpoint_m=transport.tube.position_m[:,center],
            gk_window_start_s=start,gk_window_end_s=stop)
    end
    function reject(reason;value=rates,code=KINETIC_BURN_INWARD_REASON)
        if on_flux_rejection!==nothing
            sampled=get(transport,:radial_energy_spectrum,nothing)
            bins=sampled===nothing ? (;) : closed_spectrum_receipt(sampled)
            on_flux_rejection((;face_sample()...,bins...,failed_rates_s_inv=rates,rejection_reason=reason,
                discrete_burn_inventory_available=false))
        end
        throw(DomainError(value,code))
    end
    neutron_groups=Edge.neutron_group_kernel(burn_energy_cells,neutron_breaks_eV)
    grid=collision_angle_nodes===nothing ? Edge.burn_grid(burn_energy_cells;fuel,neutron_groups) :
        Edge.burn_grid(burn_energy_cells;angles=collision_angle_nodes,fuel,neutron_groups)
    radial_moments=if closed || open_spectrum
        face=face_sample()
        if spectrum!==nothing
            face=merge(face,closed_spectrum_receipt(spectrum))
        end
        !closed || iszero(transport.loss_cone) || throw(ArgumentError("closed radial transfer requires zero passing loss"))
        0<=face.gk_window_start_s<face.gk_window_end_s || throw(ArgumentError("invalid kinetic face sampling window"))
        ids=map(face.species) do row
            findfirst(k->row.charge_number==Edge.charge_numbers[k] &&
                isapprox(row.mass_kg,Edge.masses[k];rtol=1e-5),eachindex(Edge.masses))
        end
        length(ids)==3 && Set(ids)==Set((1,2,4)) ||
            throw(ArgumentError("radial transfer requires resolved D, T and electron fluxes"))
        rows=face.species[sortperm(ids)]
        all(r->isfinite(r.particle_flux_m2_s) && isfinite(r.total_energy_flux_W_m2),rows) ||
            reject("nonfinite species moments cannot enter the SOL")
        if spectrum===nothing || !hasproperty(spectrum,:outward)
            all(r->r.particle_flux_m2_s>=0 && r.total_energy_flux_W_m2>=0,rows) ||
                reject("net inward species moments require a directional energy spectrum and a resolved edge donor")
        elseif closed
            rows[1].particle_flux_m2_s+rows[2].particle_flux_m2_s>0 && rows[3].total_energy_flux_W_m2>0 &&
                rows[1].total_energy_flux_W_m2+rows[2].total_energy_flux_W_m2>0 ||
                reject("the stationary downstream SOL requires positive net ion number, ion energy and electron energy supply")
        end
        Γ=getproperty.(rows,:particle_flux_m2_s)
        current_closed=isapprox(Γ[1]+Γ[2],Γ[3];rtol=1e-12,atol=0)
        if hasproperty(transport,:surface_quadrature)
            current_closed &= all(w->w.qualified,transport.surface_quadrature.current_windows)
        end
        if hasproperty(face,:open_current_windows)
            current_closed &= all(w->w.qualified,face.open_current_windows)
        end
        if !current_closed
            reason="the quasineutral SOL cannot accept a nonambipolar radial particle flux"
            reject(reason;value=Γ,code=reason)
        end
        scale=radial_area_m2/(volume_m3*Edge.density_unit)
        exchange=nothing
        open_donor=nothing
        nodal_rates=if spectrum===nothing
            nothing
        else
            try
                edges=grid.energy.*Edge.keV_J
                order=sortperm(ids)
                if hasproperty(spectrum,:outward)
                    edges==spectrum.edges_J || throw(ArgumentError("directional flux bins differ from the burn grid"))
                    outgoing,incoming=map((spectrum.outward,spectrum.inward)) do side
                        directional_radial_nodes(edges,side.particle_m2_s[:,order,2],side.energy_W_m2[:,order,2],
                            side.second_energy_moment_J2_m2_s[:,order,2]).rates
                    end
                    stock=zeros(size(incoming))
                    # A raw closed measurement must qualify on the original grid
                    # before the burn starts, even with surface quadrature.
                    if (open_spectrum || finite_return_screening || (allow_return_adjustment &&
                            hasproperty(transport,:surface_quadrature))) && any(>(0),incoming)
                        open_donor=(;side=spectrum.inward,emission=spectrum.outward,order,rows,allow_return_adjustment,radial_boundary_law)
                    elseif any(>(0),incoming)
                        sol_controls!==nothing || throw(DomainError(order,"inward radial spectrum requires matching SOL controls"))
                        supply=closed_sol_return_supply(edges,spectrum.inward,order,rows,grid,sol_controls,shell_cold_fuel,
                            volume_m3,radial_area_m2,target_area_m2,sol)
                        face=merge(face,(;edge_return_supply=supply.evidence))
                        require_radial_donor(supply.evidence)
                        stock=supply.donor
                    end
                    out=spectrum.outward
                    variance=map(order) do i
                        count=sum(view(out.particle_m2_s,:,i,2))
                        iszero(count) && return 0.
                        mean=sum(view(out.energy_W_m2,:,i,2))/count
                        max(0.,sum(view(out.second_energy_moment_J2_m2_s,:,i,2))/count-mean^2)/Edge.keV_J^2
                    end
                    exchange=(;outward=scale.*outgoing,inward=scale.*incoming,initial=stock,remaining=copy(stock),
                        adjacent_projection=closed && hasproperty(transport,:surface_quadrature),
                        outward_variance_keV2=variance)
                    exchange.outward.-exchange.inward
                else
                    scale.*closed_spectrum_node_rates(spectrum,edges,order)
                end
            catch err
                err isa DomainError || rethrow()
                if on_flux_rejection===nothing
                    throw(DomainError((;failed_bin=err.val,face.overflow_particle_flux_m2_s,
                        face.overflow_energy_flux_W_m2,face.inward_bins_by_species),err.msg))
                end
                on_flux_rejection((;face...,discrete_burn_inventory_available=false,rejection_reason=err.msg,
                    failed_measurement=err.val))
                rethrow()
            end
        end
        (;face,columns=(1,2,4),particles_per_s=scale.*Γ,open_parallel=open_spectrum,open_donor,
            energy_keV_per_s=scale/Edge.keV_J.*getproperty.(rows,:total_energy_flux_W_m2),
            on_flux_rejection,nodal_rates,directional_exchange=exchange,
            spectrum_assumption=nodal_rates===nothing ? "isotropic donor shells; interpolate proportional removal with a coldest- or hottest-first removal at fixed count" :
                "signed gyrokinetic and neoclassical bin moments transferred to adjacent discrete energy nodes",
            uncertainty="two moments constrain the total transfer; shell spectrum and response over the frozen-flux burn interval are unvalidated",
            spectrum_validated=false)
    else
        all(x->isfinite(x)&&x>=0,rates) || reject("open cooling and outflow require nonnegative rates")
        nothing
    end
    particle_rate>0 || transport.loss_cone>0 || throw(ArgumentError("burn outflow needs an actual radial or passing loss"))
    isempty(orbit.rows) && throw(ArgumentError("measured energy-dependent alpha losses required"))
    parallel=(;Jbs_A_m2=transport.Jbs_A_m2,loss_cone=transport.loss_cone)
    circuit=get(get(transport,:bootstrap,(;)),:open_circuit,nothing)
    if circuit!==nothing
        columns=map(transport.physical_species) do p
            findfirst(k->p.charge_number==Edge.charge_numbers[k] && isapprox(p.mass_kg,Edge.masses[k];rtol=1e-5),eachindex(Edge.masses))
        end
        !closed && length(columns)==3 && Set(columns)==Set((1,2,4)) ||
            throw(ArgumentError("the open circuit must resolve D, T and electron work"))
        parallel=merge(parallel,(;open_circuit=merge(circuit,(;columns))))
    end
    Edge.alpha_drag_model((;g=grid,alpha_electron_drag))
    (;alpha_electron_drag,neutron_groups,g=grid,sol_cells=sol,pump_area_m2=aperture,installed_sol_boundary=sol_boundary!==nothing,
        cold_collector=cold_exhaust_collector(sol_boundary),dt=Float64(dt_s),
        fast_energy=Float64.(fast_energy_keV),orbit,volume=Float64(volume_m3),area=Float64(radial_area_m2),
        # Open SOL length already runs from the midplane to one end.
        area0=Float64(target_area_m2),half_length=closed ? connection_length_m/2 : connection_length_m,ion_cooling,electron_cooling,particle_rate,
        transport=parallel,
        physical_fluxes=(;ion_conductive_W=radial_area_m2*sum(transport.total_conductive_heat_W_m2[ions]),
            electron_conductive_W=radial_area_m2*sum(transport.total_conductive_heat_W_m2[electrons]),
            outward_particles_s=radial_area_m2*sum(transport.total_particle_flux_m2_s[ions])),
        fine=false,upstream_sha="computed_shared_geometry_response",auxiliary_heater,radial_moments,shell_cold_fuel)
end

# Conductive work is the difference of two measured quantities. A finite
# upstream donor can change both. Keep the requested spectrum for audit,
# but route only the heat of the actual applied particle and energy flux.
function applied_radial_exchange(s,face)
    requested=s.radial_moments
    if !hasproperty(face.face,:return_limitation)
        return merge(s,(;radial_moments=face))
    end
    species=requested.open_donor.rows
    temperatures=getproperty.(species,:temperature_J)
    scale=s.volume*Edge.density_unit
    number=scale.*face.particles_per_s
    power=(scale*Edge.keV_J).*face.energy_keV_per_s
    carried=1.5.*temperatures.*number
    heat=power.-carried
    all(isfinite,heat) || throw(DomainError(heat,"invalid applied conductive heat"))
    applied=(;ion_conductive_W=heat[1]+heat[2],electron_conductive_W=heat[3],
        outward_particles_s=number[1]+number[2])
    trace=merge(face.face,(;requested_fluxes=s.physical_fluxes,applied_fluxes=applied,
        applied_energy_W=power,applied_carried_W=carried,applied_particles_s=number))
    merge(s,(;physical_fluxes=applied,radial_moments=merge(face,(;face=trace))))
end

function screen_finite_radial_return(s,window,controls)
    face=s.radial_moments
    (face===nothing || face.open_donor===nothing) && return s
    setup=face.open_donor
    duration=window.duration
    dt=duration/ceil(Int,duration/s.dt)
    scale=s.area/(s.volume*Edge.density_unit)
    trace=face.face
    rows=setup.rows
    if face.open_parallel
        pop=get(window,:initial_population,nothing)
        pop=pop===nothing ? Edge.initial_burn(s,Float64) : pop
        ions=view(pop,:,1:2)
        ni=sum(ions)
        ti=(2/3)*Edge.energy_moment(s.g,ions)/ni
        electrons=view(pop,:,4)
        electron_mean=dot(s.g.energy,electrons)/sum(electrons)
        passing=s.transport.loss_cone>0 ? Edge.mirror_escape_rate(ni,ti,(2/3)*electron_mean,s,dt;radial_rate=0.) : 0.
        removal=passing/(1+dt*passing)
        nD,nT=(sum(view(ions,:,k))*removal for k in 1:2)
        eD,eT=(dot(s.g.energy,view(ions,:,k))*removal for k in 1:2)
        particles=[nD,nT,nD+nT]./scale
        energy=[eD,eT,(nD+nT)*electron_mean].*(Edge.keV_J/scale)
        rows=[merge(row,(;particle_flux_m2_s=row.particle_flux_m2_s+particles[j],
            total_energy_flux_W_m2=row.total_energy_flux_W_m2+energy[j])) for (j,row) in pairs(rows)]
        trace=merge(trace,(;initial_passing_particles_m2_s=particles,initial_passing_energy_W_m2=energy,
            donor_initial_step_s=dt,loss_cone=s.transport.loss_cone))
    end
    try
        rows[1].particle_flux_m2_s+rows[2].particle_flux_m2_s>0 && rows[3].total_energy_flux_W_m2>0 &&
            rows[1].total_energy_flux_W_m2+rows[2].total_energy_flux_W_m2>0 ||
            throw(DomainError(rows,"combined passing and radial streams cannot sustain the upstream SOL"))
        original=face.directional_exchange
        limited=supply_limited_open_return(s,setup,rows,controls,dt,duration)
        supply=limited.supply
        outgoing=original.outward.*transpose(1 .-limited.reflection)
        reflected_particles=vec(sum(original.outward.-outgoing;dims=1))./scale
        reflected_energy=(original.outward.-outgoing)'*s.g.energy.*(Edge.keV_J/scale)
        unserved_particles=copy(reflected_particles)
        unserved_energy=copy(reflected_energy)
        # Signed gross current unavailable before specular reflection.
        # The applied stream still has to satisfy particle, energy and
        # ambipolarity checks independently of this reported deficit.
        current_limit=if any(>(0),limited.reflection)
            I=Edge.e_C*s.area*(reflected_particles[1]+reflected_particles[2]-reflected_particles[3])
            (;reflected_current_A=I,reflected_power_W=s.area*sum(reflected_energy))
        end
        exchange=merge(original,(;outward=outgoing,inward=scale.*limited.incoming,
            initial=supply.donor,remaining=copy(supply.donor)))
        nodal_rates=exchange.outward.-exchange.inward
        unserved_particles.+=limited.missing.particles
        unserved_energy.+=limited.missing.energy
        particles=face.particles_per_s.+scale.*(unserved_particles.-reflected_particles)
        power=face.energy_keV_per_s.+(scale/Edge.keV_J).*(unserved_energy.-reflected_energy)
        gross=original.outward.+original.inward
        relative(observed,expected,normalization)=maximum(abs.(observed.-expected)./max.(normalization,floatmin(Float64)))
        number_defect=relative(vec(sum(nodal_rates;dims=1)),particles,vec(sum(gross;dims=1)))
        power_defect=relative(nodal_rates'*s.g.energy,power,gross'*s.g.energy)
        max(number_defect,power_defect)<1e-12 ||
            throw(DomainError((;number_defect,power_defect),"finite SOL return does not conserve the applied radial moments"))
        trace=merge(trace,(;edge_return_supply=supply.evidence,finite_return_moment_defects=(;number_defect,power_defect)))
        if limited.limitation!==nothing || current_limit!==nothing
            allowance_W=s.area*sum(unserved_energy.+reflected_energy)
            limitation=merge(something(limited.limitation,(;model="finite ambipolar Maxwellian return",duration_s=duration)),
                (;finite_screening_only=true,allowance_W,unsupplied_particles_m2_s=unserved_particles,
                    unsupplied_energy_W_m2=unserved_energy,reflected_particles_m2_s=reflected_particles,
                    reflected_energy_W_m2=reflected_energy,unserved_return_current=current_limit))
            trace=merge(trace,(;return_limitation=limitation))
        end
        face=merge(face,(;face=trace,open_donor=nothing,directional_exchange=exchange,nodal_rates,
            particles_per_s=particles,energy_keV_per_s=power))
        applied_radial_exchange(s,face)
    catch err
        err isa DomainError || rethrow()
        face.on_flux_rejection===nothing || face.on_flux_rejection((;trace...,rejection_reason=err.msg,
            failed_measurement=err.val,discrete_burn_inventory_available=true))
        rethrow()
    end
end
