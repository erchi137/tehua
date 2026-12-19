struct DomainCheckedField{F,G}
    field::F
    grid::G
end

function check_field_domain(field::DomainCheckedField,position)
    grid=field.grid;radius=hypot(position[1],position[2])
    grid.rf[1]<=radius<=grid.rf[end] && grid.zf[1]<=position[3]<=grid.zf[end] ||
        throw(DomainError(position,"finite-beta field requested outside the MHD grid"))
end

function GK.field_sample(field::DomainCheckedField,position)
    check_field_domain(field,position)
    GK.field_sample(field.field,position)
end

function GK.magnetic_field_only(field::DomainCheckedField,position)
    check_field_domain(field,position)
    GK.magnetic_field_only(field.field,position)
end

shared_magnetic_field(field,position)=hasproperty(field,:native) ?
    GK.magnetic_field_only(field.native,position) : Tuple(first(field.sample(position)))

"""Coil field, optionally plus the audited finite-beta perturbation of those coils.

An MHD snapshot is accepted only on its actual grid. The upstream interpolator
is never extended outside that domain by its built-in endpoint clamping.
An audited snapshot is not a converged equilibrium or a whole-plasma closure.
"""
function shared_reactor_field(assembly;mhd_run=nothing,hybrid_run=nothing)
    C=GK.Coils;F=FusionConceptStage01
    coils=assembly.mainline_coils
    wires=[C.Winding(c.vertices_m,c.current_A,c.radius_m) for c in coils]
    if mhd_run===nothing && hybrid_run===nothing
        native=C.prepare_field(wires)
        return (;native,sample=x->GK.field_sample(native,x),scope="actual vacuum coil field",mhd_audit=nothing)
    end
    mhd_run===nothing || hybrid_run===nothing || throw(ArgumentError("select one coupled field trajectory"))
    if hybrid_run!==nothing
        H=GK.L5Hybrid;run=hybrid_run
        hybrid_coils=[F.CurveCoil(w.vertices;current_A=w.current,radius_m=w.wire_radius) for w in run.wires]
        F.winding_geometry_identity(F.canonical_winding.(coils))==
            F.winding_geometry_identity(F.canonical_winding.(hybrid_coils)) ||
            throw(ArgumentError("Hybrid state belongs to different physical windings"))
        audit=shared_hybrid_balance(run)
        audit.passed || throw(ArgumentError("Hybrid field failed its coupled inventory audit"))
        return hybrid_terminal_field(wires,run.model.mhd.grid,run.state,audit)
    end
    mhd_coils=[F.CurveCoil(w.vertices;current_A=w.current,radius_m=w.wire_radius) for w in mhd_run.wires]
    F.winding_geometry_identity(F.canonical_winding.(coils))==
        F.winding_geometry_identity(F.canonical_winding.(mhd_coils)) ||
        throw(ArgumentError("MHD state belongs to different physical windings"))
    audit=GK.MHD3D.audit_3d_trajectory(mhd_run)
    audit.passed || throw(ArgumentError("MHD snapshot failed its independent inventory audit"))
    native=DomainCheckedField(GK.frozen_flux_field(mhd_run),mhd_run.model.grid)
    sample=x->GK.field_sample(native,x)
    (;native,sample,scope="audited frozen finite-beta field, not a steady-state certificate",mhd_audit=audit)
end

function hybrid_terminal_field(wires,grid,state,audit)
    native=DomainCheckedField(GK.FrozenFluxField(GK.Coils.prepare_field(wires),
        GK.MHD3D.FrozenPerturbation3D(grid,state.field)),grid)
    (;native,sample=x->GK.field_sample(native,x),
        scope="audited frozen two-way Hybrid field, not a steady-state certificate",mhd_audit=audit)
end

function conservative_terminal_field(terminal)
    g=terminal.model.mhd.grid
    vacuum=terminal.field.native.field.vacuum
    native=ConservativeMagneticField(vacuum,g,terminal.state.field)
    (;native,sample=x->GK.field_sample(native,x),
        scope="conservative reconstruction of the audited frozen two-way Hybrid face fluxes",
        mhd_audit=terminal.audit)
end

function axial_aperture_crossing(wall,ports,crossing,direction,tolerance)
    N=Neutronics
    box=first(wall.nodes)
    upper=direction[3]>0 && abs(crossing[3]-box.hi[3])<=tolerance
    lower=direction[3]<0 && abs(crossing[3]-box.lo[3])<=tolerance
    (upper || lower) && any(p->N.contains_point(p,crossing),ports)
end

function dec_entrance_hit(wall,ports,position,velocity,dt,tolerance)
    N=Neutronics
    start=N.sub3(position,N.mul3(velocity,dt/2))
    distance=N.norm3(velocity)*dt/2
    hits=N.ray_intersections(wall,start,velocity;max_distance=distance+tolerance)
    isempty(hits) && return :unresolved
    crossing=N.add3(start,N.mul3(N.unit3(velocity),first(hits)))
    axial_aperture_crossing(wall,ports,crossing,velocity,tolerance) ? :end_aperture : :other_wall
end

function reactor_limiter_envelopes(assembly)
    target=get(assembly,:closed_target,nothing)
    target===nothing && return NamedTuple[]
    [(;bay,solid=Neutronics.box_solid(bay.lo,bay.hi)) for bay in target.envelopes]
end

# Same centered RK4 quadrature as GK.arc_step on a three-coordinate tuple.
@inline function wall_connection_step(rate,point,ds)
    N=Neutronics
    k1=rate(point)
    k2=rate(N.add3(point,N.mul3(k1,ds/2)))
    k3=rate(N.add3(point,N.mul3(k2,ds/2)))
    k4=rate(N.add3(point,N.mul3(k3,ds)))
    slope=N.add3(N.add3(N.add3(k1,N.mul3(k2,2)),N.mul3(k3,2)),k4)
    N.add3(point,N.mul3(slope,ds/6))
end

"""Trace field lines from the candidate source to its actual wall or limiter.

The physical stop is the first wall intersection of the numerical line
segments. Finite in-wall arcs only establish survival over the tested length.
An axial aperture crossing is distinct from a strike on a material face.
"""
function shared_wall_connections(assembly,launches;field=shared_reactor_field(assembly),
    arc_limit_m,maximum_step_m,trace_end_apertures=false,trace_closed_targets=false,threaded=true)
    N=Neutronics
    isfinite(arc_limit_m) && isfinite(maximum_step_m) && arc_limit_m>0 && maximum_step_m>0 ||
        throw(ArgumentError("positive finite connection trace lengths required"))
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    ports=trace_end_apertures ? assembly.geometry.solids[assembly.port_indices] : N.TriangleSolid[]
    targets=trace_closed_targets ? reactor_limiter_envelopes(assembly) : NamedTuple[]
    steps=ceil(Int,arc_limit_m/maximum_step_m);h=arc_limit_m/steps
    function rate(point)
        B=shared_magnetic_field(field,point);strength=norm(B)
        strength>0 && isfinite(strength) || throw(DomainError(point,"connection trace encountered a magnetic null"))
        (B[1]/strength,B[2]/strength,B[3]/strength)
    end
    function follow(seed,sense)
        point=N.point3(seed)
        N.contains_point(wall,point) || throw(ArgumentError("connection trace launch lies outside the wall"))
        any(t->N.contains_point(t.solid,point),targets) && throw(ArgumentError("connection trace launch lies inside a target bay"))
        for i in 1:steps
            next=wall_connection_step(rate,point,sense*h)
            segment=N.sub3(next,point);length_m=norm(segment)
            distance=N.solid_signed_distance(wall,point)
            first_hit=if distance < -length_m
                Inf
            else
                hits=N.ray_intersections(wall,point,segment;max_distance=length_m)
                isempty(hits) ? Inf : first(hits)
            end
            target_hit=nothing
            for target in targets
                crossings=N.ray_intersections(target.solid,point,segment;max_distance=min(length_m,first_hit))
                if !isempty(crossings) && first(crossings)<first_hit
                    first_hit=first(crossings)
                    target_hit=target.bay
                end
            end
            if target_hit!==nothing
                hit=N.add3(point,N.mul3(segment,first_hit/length_m))
                a=target_hit.axis
                face_hit=min(abs(hit[a]-target_hit.lo[a]),abs(hit[a]-target_hit.hi[a]))<=1e-8
                status=face_hit ? :limiter_target : :limiter_edge
                return (;status,arc_m=(i-1+first_hit/length_m)*h,position_m=collect(hit),target_bay=target_hit.name)
            end
            if isfinite(first_hit)
                hit=N.add3(point,N.mul3(segment,first_hit/length_m))
                status=axial_aperture_crossing(wall,ports,hit,segment,1e-8) ? :end_aperture : :material_wall
                return (;status,arc_m=(i-1+first_hit/length_m)*h,position_m=collect(hit))
            end
            N.contains_point(wall,next) || return (;status=:unresolved,arc_m=i*h,position_m=collect(next))
            point=next
        end
        (;status=:within_finite_arc,arc_m=arc_limit_m,position_m=collect(point))
    end
    Plant.independent_plant_map(launches;threaded) do seed
        (;launch_m=collect(seed),forward=follow(seed,1),backward=follow(seed,-1))
    end
end

function collisional_orbit(magnetic,species,start,distance,dt,steps,tolerance,bath,rng)
    C=GK.Coils
    H=GK.L5Hybrid
    state=start
    heat_e=heat_i=drift=gyro=0.0
    birth=species.mass_kg*C.boris_dot(start.velocity,start.velocity)/2
    for step in 1:steps
        r=C.boris_orbit(magnetic,species,state,distance;dt,steps=1,
            wall_tolerance_m=tolerance,sphere_tracing=true)
        state=r.state
        drift=max(drift,r.max_energy_drift)
        gyro=max(gyro,r.max_gyro_step)
        if !r.lost && !r.unresolved
            b=bath(state.position,(step-0.5)*dt)
            # An explicitly declared vacuum gap still advances the orbit.
            if b!==nothing
                fuel=H.fuel_applicability(b.fuel)
                fuel.applicable || throw(ArgumentError(fuel.reason))
                v=sqrt(C.boris_dot(state.velocity,state.velocity))
                E=species.mass_kg*v^2/2
                q=H.diffuse_alpha_energy(species,E,b.ne,b.Te_K,b.Ti_K,b.logΛ,fuel.fuel,dt,rng)
                heat_e+=q.electron_J
                heat_i+=q.ion_J
                νs=last(H.collision_rates(species,b.ne,b.Te_K,b.Ti_K,v,b.logΛ,fuel.fuel,H.MAXWELLIAN_SPEED))
                ref=C.boris_direction(2rand(rng)-1,2π*rand(rng))
                velocity=H.scatter_pitch(C.boris_scaled(sqrt(q.energy_J/E),state.velocity),dt*νs,ref)
                state=C.ParticleState(state.position,velocity)
            end
        end
        if r.lost || r.unresolved || step==steps
            remaining=species.mass_kg*C.boris_dot(state.velocity,state.velocity)/2
            deficit=abs(birth-heat_e-heat_i-remaining)/birth
            deficit<1e-6 || throw(DomainError(deficit,"alpha birth to wall energy imbalance"))
            ledger=(;birth_J=birth,electron_J=heat_e,ion_J=heat_i,wall_J=r.lost ? remaining : 0.,
                inventory_J=r.lost || r.unresolved ? 0. : remaining,
                unresolved_J=r.unresolved ? remaining : 0.,relative_defect=deficit)
            return (;r.lost,r.unresolved,state,completed_steps=step-1+r.completed_steps,
                max_energy_drift=drift,max_gyro_step=gyro,ledger)
        end
    end
end

# Per birth, not per survivor. Signed bath work includes fluctuations.
# Never count fast-ion inventory at cutoff as deposited energy.
function orbit_deposition(outcomes)
    length(outcomes)>0 || throw(ArgumentError("empty alpha cohort"))
    function energy(k)
        sum(getproperty(r.ledger,k) for r in outcomes)/length(outcomes)
    end
    birth=energy(:birth_J)
    electron=energy(:electron_J)
    ion=energy(:ion_J)
    wall=energy(:wall_J)
    stored=energy(:inventory_J)
    unknown=energy(:unresolved_J)
    defect=abs(birth-electron-ion-wall-stored-unknown)/birth
    0<birth && all(isfinite,(birth,electron,ion,wall,stored,unknown)) &&
        min(wall,stored,unknown)>=0 && defect<1e-6 ||
        throw(DomainError(defect,"invalid alpha cohort balance"))
    (;birth_J=birth,electron_J=electron,ion_J=ion,wall_J=wall,inventory_J=stored,
        unresolved_J=unknown,relative_defect=defect)
end

"""Full alpha orbits on the same source volume and wall mesh as neutron transport.

Energy groups and their observation times are explicit physical inputs. The
spatial launch density is the marginal of the supplied joint neutron source;
this assumes alpha and neutron births share the same DT reaction locations.
A supplied collision bath enables finite-window slowing and energy diffusion.
Energy-dependent birth correlations and space-charge DEC are unresolved.
"""
function shared_geometry_orbit_support(assembly,source;field=shared_reactor_field(assembly),
    energies_keV,durations_s,maximum_steps_s,particles_per_energy,seed=20261202,
    wall_tolerance_m=1e-8,threaded=true,trace_end_apertures=false,collision_bath=nothing)
    N=Neutronics;C=GK.Coils
    N.transport_geometry_digest(source.geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("alpha birth source belongs to a different transport geometry"))
    length(energies_keV)==length(durations_s)==length(maximum_steps_s)>0 &&
        all(x->isfinite(x)&&x>0,vcat(energies_keV,durations_s,maximum_steps_s)) &&
        all(>(0),diff(energies_keV)) && particles_per_energy>0 ||
        throw(ArgumentError("ordered positive alpha energies, times and particle count required"))
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    ports=trace_end_apertures ? assembly.geometry.solids[assembly.port_indices] : Neutronics.TriangleSolid[]
    trace_end_apertures && isempty(ports) && throw(ArgumentError("DEC requires physical port solids"))
    limiters=reactor_limiter_envelopes(assembly)
    function signed_distance(x)
        distance=N.solid_signed_distance(wall,x)
        for limiter in limiters
            lo,hi=limiter.bay.lo,limiter.bay.hi
            dx=max(lo[1]-x[1],x[1]-hi[1],0.)
            dy=max(lo[2]-x[2],x[2]-hi[2],0.)
            dz=max(lo[3]-x[3],x[3]-hi[3],0.)
            bound=sqrt(dx^2+dy^2+dz^2)
            if iszero(bound) || distance< -bound
                distance=max(distance,-N.solid_signed_distance(limiter.solid,x))
            end
        end
        distance
    end
    magnetic=x->shared_magnetic_field(field,x)
    rows=NamedTuple[]
    for (group,energy) in enumerate(energies_keV)
        species=C.ParticleSpecies(C.ALPHA_3P5MEV.mass_kg,C.ALPHA_3P5MEV.charge_C,1000energy)
        # Reusing the launch positions and directions between energy groups
        # permits paired energy-dependence comparisons without new geometry.
        rng=MersenneTwister(seed)
        particles=[begin
            draw=source(rng)
            C.ParticleState(draw.position,C.boris_scaled(C.particle_speed(species),draw.direction))
        end for _ in 1:particles_per_energy]
        steps=ceil(Int,durations_s[group]/maximum_steps_s[group]);dt=durations_s[group]/steps
        outcomes=Vector{NamedTuple}(undef,particles_per_energy)
        function evaluate(i)
            r=collision_bath===nothing ?
                C.boris_orbit(magnetic,species,particles[i],signed_distance;dt,steps,wall_tolerance_m,sphere_tracing=true) :
                collisional_orbit(magnetic,species,particles[i],signed_distance,dt,steps,wall_tolerance_m,
                    collision_bath,MersenneTwister(N.transport_seed(seed,i)))
            energy_J=species.mass_kg*sum(abs2,r.state.velocity)/2
            B=shared_magnetic_field(field,r.state.position);strength=norm(B)
            strength>0 || throw(DomainError(strength,"parallel loss energy is undefined at a magnetic null"))
            parallel=species.mass_kg*(C.boris_dot(r.state.velocity,B)/strength)^2/2
            entrance=trace_end_apertures && r.lost ?
                dec_entrance_hit(wall,ports,r.state.position,r.state.velocity,dt,wall_tolerance_m) : :untracked
            outcome=(;r.lost,r.unresolved,r.max_energy_drift,r.max_gyro_step,
                launch_position_m=particles[i].position,launch_velocity_m_s=particles[i].velocity,
                time_s=dt*r.completed_steps,position_m=r.state.position,velocity_m_s=r.state.velocity,
                total_energy_J=energy_J,parallel_energy_J=parallel,entrance)
            collision_bath===nothing ? outcome : merge(outcome,(;r.ledger))
        end
        if threaded
            Threads.@threads for i in eachindex(outcomes)
                outcomes[i]=evaluate(i)
            end
        else
            for i in eachindex(outcomes);outcomes[i]=evaluate(i);end
        end
        lost=count(r->r.lost,outcomes);unresolved=count(r->r.unresolved,outcomes)
        loss_rows=filter(r->r.lost,outcomes)
        row=(;energy_keV=Float64(energy),n=particles_per_energy,lost,unresolved,
            retention=(particles_per_energy-lost-unresolved)/particles_per_energy,
            loss=lost/particles_per_energy,
            mean_loss_time_s=isempty(loss_rows) ? 0. : sum(r.time_s for r in loss_rows)/lost,
            duration_s=Float64(durations_s[group]),dt_s=dt,steps,
            wilson95=(first(C.boris_wilson(lost,particles_per_energy)),
                last(C.boris_wilson(lost+unresolved,particles_per_energy))),
            max_energy_drift=maximum(r->r.max_energy_drift,outcomes),
            max_gyro_step=maximum(r->r.max_gyro_step,outcomes),outcomes)
        push!(rows,collision_bath===nothing ? row : merge(row,(;per_birth=orbit_deposition(outcomes))))
    end
    (;energies=Float64.(energies_keV),loss=[r.loss for r in rows],rows,seed,
        geometry_sha256=assembly.geometry_sha256,field_scope=field.scope,
        end_apertures_traced=trace_end_apertures,absorbing_limiter_bays=length(limiters),
        collisions_and_slowing_included=collision_bath!==nothing,loss_spectrum_after_slowing_resolved=false,
        finite_observation_window=true,whole_closed_toroidal_burn_validated=false,
        l5_full_all_physics_pillars_closed=false,full_physics_verified_net_gain=false)
end
