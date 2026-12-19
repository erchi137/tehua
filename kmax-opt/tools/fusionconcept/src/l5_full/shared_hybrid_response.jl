struct ReactorParticleWall
    surface::Neutronics.TriangleSolid
    limiters::Vector{Neutronics.TriangleSolid}
end

ReactorParticleWall(surface)=ReactorParticleWall(surface,Neutronics.TriangleSolid[])

function GK.L5Hybrid.hit_time(wall::ReactorParticleWall,grid,x,v,dt)
    H=GK.L5Hybrid
    speed=sqrt(sum(abs2,v))
    speed==0 && return Inf
    crossings=Neutronics.ray_intersections(wall.surface,x,v;max_distance=speed*dt)
    physical=isempty(crossings) ? Inf : first(crossings)/speed
    for limiter in wall.limiters
        hits=Neutronics.ray_intersections(limiter,x,v;max_distance=speed*min(dt,physical))
        isempty(hits) || (physical=first(hits)/speed)
    end
    computational=H.first_hit(grid,x,v,dt)
    isfinite(computational) && physical>computational+64eps(max(dt,floatmin(Float64))) &&
        throw(DomainError(x,"alpha crossed the computational boundary before reaching the physical wall"))
    physical
end

GK.L5Hybrid.loss_fraction(::ReactorParticleWall,grid,x,dt,hit)=Float64(isfinite(hit))

"""An initial alpha cohort sampled from the declared reaction-location measure.

The count and alpha birth energy are explicit. A cohort does not represent
continuous birth injection, and must not be relabelled as a steady burn rate.
"""
function reactor_alpha_particles(assembly,source;count,energy_eV,markers,seed)
    N=Neutronics;H=GK.L5Hybrid;C=GK.Coils
    N.transport_geometry_digest(source.geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("alpha source and reactor mesh differ"))
    isfinite(count)&&count>0 && isfinite(energy_eV)&&energy_eV>0 && markers isa Integer && markers>0 ||
        throw(ArgumentError("positive physical alpha count, energy and marker count required"))
    species=C.ParticleSpecies(C.ALPHA_3P5MEV.mass_kg,C.ALPHA_3P5MEV.charge_C,energy_eV)
    rng=MersenneTwister(seed)
    launches=[begin
        draw=source(rng)
        C.ParticleState(draw.position,C.boris_scaled(C.particle_speed(species),draw.direction))
    end for _ in 1:markers]
    H.Particles(species,launches,fill(Float64(count/markers),markers))
end

"""Stratified births using the measured time-bin counts and alpha energies.

Each bin uses equal-weight temporal quadrature. Births enter at the beginning
of the containing Hybrid step, retaining a one-step time-location error that
requires refinement. Source positions use the same explicit volume measure.
The mean birth energy is known; its Doppler spectrum is not reconstructed.
"""
function reactor_alpha_injection(assembly,source,window;steps,markers_per_bin,seed)
    N=Neutronics;H=GK.L5Hybrid;C=GK.Coils
    N.transport_geometry_digest(source.geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("alpha birth source and reactor mesh differ"))
    steps isa Integer && steps>0 && markers_per_bin isa Integer && markers_per_bin>0 ||
        throw(ArgumentError("positive step and per-bin marker counts required"))
    rng=MersenneTwister(seed);launches=C.ParticleState[];injections=NamedTuple[]
    dt=window.duration_s/steps
    for (bin,row) in enumerate(window.source_bins)
        row.time_end_s>row.time_start_s && row.alpha_count>0 && row.mean_alpha_energy_eV>0 ||
            throw(ArgumentError("invalid measured alpha birth bin"))
        speed=sqrt(2row.mean_alpha_energy_eV*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C/C.ALPHA_3P5MEV.mass_kg)
        for j in 1:markers_per_bin
            time=row.time_start_s+(j-.5)*(row.time_end_s-row.time_start_s)/markers_per_bin-window.time_start_s
            0<=time<window.duration_s || throw(ArgumentError("alpha birth lies outside the actual burn window"))
            step=min(steps,1+floor(Int,time/dt))
            draw=source(rng)
            push!(launches,C.ParticleState(draw.position,C.boris_scaled(speed,draw.direction)))
            push!(injections,(;step,marker=length(launches),number=row.alpha_count/markers_per_bin,
                sampled_time_s=time,source_bin=bin))
        end
    end
    isempty(launches) && throw(ArgumentError("empty burn source"))
    particles=H.Particles(C.ALPHA_3P5MEV,launches,ones(length(launches)))
    fill!(particles.weight,0.);fill!(particles.active,0)
    count=sum(row.number for row in injections)
    energy=sum(row.number*particles.species.mass_kg*sum(abs2,H.velocity(particles,row.marker))/2 for row in injections)
    isapprox(count,window.source_rate_s*window.duration_s;rtol=1e-12,atol=0) &&
        isapprox(energy,window.alpha_birth_power_W*window.duration_s;rtol=1e-12,atol=0) ||
        error("sampled alpha births do not preserve actual burn counts and birth energy")
    (;particles,injections,birth_count=count,birth_energy_J=energy,maximum_birth_time_error_s=dt,
        duration_s=window.duration_s,birth_spectrum_resolved=false,
        temporal_quadrature="stratified uniform births within each measured burn step")
end

function injected_hybrid_balance(initial,final,ledger,birth_total,birth_scale)
    H=GK.L5Hybrid;F=FusionConceptStage01;SI=F.Types
    original=H.independent_hybrid_balance(initial,final,ledger)
    all(iszero,birth_total) && return original
    rows=ntuple(4) do i
        row=original.receipts[i]
        terms=merge(row.transfers,Dict("alpha_birth_injection"=>birth_total[i]))
        unit=SI.TypedPhysicalType(SI.parse_si_unit(row.unit),SI.FieldShape())
        typed(v)=F.TypedPhysicalValue(Float64(v),unit)
        scale=max(initial.scale[i],final.scale[i],birth_scale[i],sum(abs,values(terms)),eps())
        check=F.independent_balance(typed(row.initial),typed(row.final),Dict(k=>typed(v) for (k,v) in terms);
            required=collect(keys(terms)),scale,tolerance=1e-6)
        merge(row,(;relative_defect=check.relative_defect,transfers=terms))
    end
    error=maximum(r.relative_defect for r in rows)
    merge(original,(;passed=error<1e-6&&original.numerical_floor_injection_J==0,
        maximum_error=error,receipts=rows))
end

function shared_hybrid_balance(run)
    H=GK.L5Hybrid;grid=run.model.mhd.grid
    injected_hybrid_balance(H.hybrid_inventory(run.initial,run.particles,grid),
        H.hybrid_inventory(run.state,run.final_particles,grid),run.ledger,
        run.birth_injection_totals,run.birth_injection_scales)
end

"""Advance the preserved two-way Hybrid operator on the actual coil/wall mesh.

The physical particle wall may be shaped within the cylindrical MHD domain;
the fluid operator itself retains its cylindrical boundary. Coulomb drag and
pitch scattering exchange actual momentum and energy with the same evolving
fluid, and the fast current enters its CT induction step. Absorbed marker
states retain their post-collision energy, field-parallel energy and position.
No frozen vacuum trajectory substitutes for this Hybrid calculation.
"""
function shared_hybrid_trajectory(assembly;grid,initial,physics,wall,drive,duration_s,steps,
    particles,injections=NamedTuple[],collisions=GK.L5Hybrid.Collisions(),seed=20261202,threaded=true)
    H=GK.L5Hybrid;M=H.MHD3D;C=GK.Coils;N=Neutronics
    steps isa Integer && steps>0 && isfinite(duration_s)&&duration_s>0 && !grid.periodic_z ||
        throw(ArgumentError("positive duration/steps and a nonperiodic physical coil domain required"))
    N.transport_geometry_digest(assembly.geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("reactor geometry digest changed"))
    length(particles)>0 && all(i->isfinite(particles.weight[i]) &&
        (particles.active[i]==1&&particles.weight[i]>0 || particles.active[i]==0&&particles.weight[i]==0),
        eachindex(particles.weight)) || throw(ArgumentError("invalid initial marker inventory"))
    all(r->1<=r.step<=steps && 1<=r.marker<=length(particles) && isfinite(r.number)&&r.number>0,injections) &&
        allunique([r.marker for r in injections]) &&
        Set(r.marker for r in injections)==Set(findall(==(0),particles.active)) ||
        throw(ArgumentError("each initially inactive marker needs exactly one valid physical birth"))
    surface=assembly.geometry.solids[assembly.first_wall_boundary]
    all(i->N.contains_point(surface,H.position(particles,i)) && !H.outside(grid,H.position(particles,i)),
        eachindex(particles.weight)) || throw(ArgumentError("initial alphas must be inside the physical wall and MHD domain"))
    wires=[C.Winding(c.vertices_m,c.current_A,c.radius_m) for c in assembly.mainline_coils]
    field=C.prepare_field(wires);background=M.project_background(field,grid)
    limiters=Neutronics.TriangleSolid[t.solid for t in reactor_limiter_envelopes(assembly)]
    model=H.HybridModel(M.TrajectoryModel3D(grid,physics,wall,drive,duration_s/steps);
        particle_wall=ReactorParticleWall(surface,limiters),collisions,seed)
    state=M.M.copy_state!(M.MHDState(grid),initial)
    preserved=M.M.copy_state!(M.MHDState(grid),initial)
    preserved_particles=copy(particles);p=copy(particles)
    workspace=H.HybridWorkspace(grid,background,p;measure_wall=true)
    ledger=H.HybridLedger();losses=NamedTuple[]
    scheduled=Dict{Int,Vector{Int}}()
    for (j,row) in enumerate(injections)
        push!(get!(scheduled,row.step,Int[]),j)
    end
    launch_weight=copy(p.weight);birth_total=birth_scale=(0.,0.,0.,0.)
    for step in 1:steps
        for j in get(scheduled,step,Int[])
            row=injections[j];i=row.marker
            H.store_particle!(p,i,H.position(p,i),H.velocity(p,i),row.number)
            launch_weight[i]=row.number
            addition=H.inventory_at(H.position(p,i),H.velocity(p,i),row.number*p.species.mass_kg)
            birth_total=map(+,birth_total,addition)
            birth_scale=map(+,birth_scale,map(abs,addition))
        end
        active=copy(p.active)
        ledger+=H.hybrid_step!(state,p,workspace,model,step;threaded)
        for i in eachindex(active)
            active[i]==1 && p.active[i]==0 || continue
            position=H.position(p,i);velocity=H.velocity(p,i)
            # This is the actual field array used by the particle substep.
            B=H.gather_cells(workspace.magnetic,grid,H.stencil(grid,position));strength=sqrt(sum(abs2,B))
            strength>0 || throw(DomainError(position,"parallel loss energy is undefined at a magnetic null"))
            energy=particles.species.mass_kg*sum(abs2,velocity)/2
            parallel=particles.species.mass_kg*(sum(velocity[d]*B[d] for d in 1:3)/strength)^2/2
            weight=launch_weight[i]
            push!(losses,(;marker=i,number=weight,position_m=position,velocity_m_s=velocity,
                kinetic_energy_J=energy,parallel_energy_J=parallel,
                time_interval_s=((step-1)*model.mhd.dt,step*model.mhd.dt)))
        end
    end
    initial_inventory=H.hybrid_inventory(preserved,preserved_particles,grid)
    final_inventory=H.hybrid_inventory(state,p,grid)
    audit=injected_hybrid_balance(initial_inventory,final_inventory,ledger,birth_total,birth_scale)
    audit.passed || throw(DomainError(audit.maximum_error,"shared Hybrid mass/momentum/energy audit failed"))
    lost_mass=sum(row.number for row in losses;init=0.)*particles.species.mass_kg
    lost_energy=sum(row.number*row.kinetic_energy_J for row in losses;init=0.)
    isapprox(lost_mass,ledger.wall[1];rtol=1e-12,atol=0) &&
        isapprox(lost_energy,ledger.wall[4];rtol=1e-12,atol=0) ||
        error("retained wall states do not close the Hybrid absorbed mass/energy ledger")
    (;model,initial=preserved,particles=preserved_particles,state,final_particles=p,ledger,
        wires,field,background,audit,steps,duration_s=Float64(duration_s),losses,
        birth_injection_totals=birth_total,birth_injection_scales=birth_scale,injections,
        geometry_sha256=assembly.geometry_sha256,absorbed_energy_J=lost_energy,
        collisions_and_slowing_included=collisions.slowing&&collisions.scattering,
        marker_wall_parallel_energy_resolved=true,continuous_birth_injection_included=!isempty(injections),
        equilibrium_convergence_established=false,
        boundary_scope="physical particle wall within a cylindrical fluid computational boundary",
        omitted_physics=["fluid boundary is not a shaped-wall cut-cell discretization",
            "test-particle collision operator omits energy diffusion and thermal ash assimilation",
            isempty(injections) ? "finite initial cohort has no continuous birth injection" :
                "birth time is quantized to the declared Hybrid step and requires refinement",
            "collector geometry and space-charge sheath are not part of the particle wall"],
        l5_full_all_physics_pillars_closed=false,full_physics_verified_net_gain=false)
end
