"""Finite-window benchmark, with separate training and independent hard-wall seeds."""
struct BenchmarkCase{C}
    kind::Symbol
    configuration::C
    species::Orbits.ParticleSpecies
    marker_count::Int
    training_markers::Int
    training_seed::Int
    holdout_seed::Int
end

function benchmark_e_case()
    radius,half_length = 0.65,2.80
    region = Orbits.CylinderRegion(radius,half_length)
    limits = Orbits.GeometryLimits(region;clearance=1.01,min_gap=0.07,min_bend_radius=0.25,
        max_total_length=105.0,max_energy=1.2e10,max_force=2e8,max_peak_field_T=22.0,
        max_stress_Pa=4e8,support_section_m2=1.35)
    transport = MHD.MHDPhysics(η_min=8e-8,η_max=3e-6,viscosity=0.015,
        conductivity_e=0.015,conductivity_i=0.006)
    wall = MHD.ThermalWall(temperature=3e5,electron_transfer=0.10,ion_transfer=0.06)
    duration = 3.0half_length/Orbits.particle_speed(α)
    configuration = (;cells=(6,6,12),radius,half_length,periodic_z=false,rmin=0.0,
        core_radius=0.60radius,core_half_length=0.64half_length,density=6.0e-6,
        temperature=6.0e7,region,limits,transport,wall,duration,steps=512)
    BenchmarkCase(:E,configuration,α,1024,128,16231,703591)
end

function benchmark_f_case()
    base = MHD3D.benchmark_d_case(;cells=(10,8,12))
    density = 6e-6
    alfven_time = base.alfven_time*sqrt(density/base.density)
    duration = 8alfven_time
    configuration = (;base...,density,alfven_time,duration,steps=512,fast_fraction=0.025)
    BenchmarkCase(:F,configuration,Orbits.DEUTERON_15KEV,1536,96,61912,637029)
end

function benchmark_launches(case::BenchmarkCase,count,seed)
    iseven(count) && count > 0 || throw(ArgumentError("use opposite-velocity marker pairs"))
    c = case.configuration
    rng = MersenneTwister(seed)
    r = case.kind == :E ? c.core_radius : c.pinch_radius
    z = case.kind == :E ? c.core_half_length : c.half_length
    launches = Vector{Orbits.ParticleState}(undef,count)
    for k in 1:2:count
        x = Orbits.boris_sample_position(rng,Orbits.CylinderRegion(r,z))
        v = boris_scaled(Orbits.particle_speed(case.species),Orbits.boris_direction(2rand(rng)-1,2π*rand(rng)))
        launches[k] = Orbits.ParticleState(x,v)
        launches[k+1] = Orbits.ParticleState(x,boris_scaled(-1.0,v))
    end
    launches
end

function benchmark_particles(case,count,seed)
    samples = benchmark_launches(case,count,seed)
    c = case.configuration
    V = case.kind == :E ? 2π*c.core_radius^2*c.core_half_length : 2π*c.pinch_radius^2*c.half_length
    if case.kind == :E
        return Particles(case.species,samples,fill(0.001*c.density/MHD.m_i*V/count,count))
    end
    setting = c.fast_fraction*c.density/MHD.m_i*V
    Particles(case.species,samples,fill(setting/count,count))
end

function study_grid(c,refinement)
    refinement in (1,2) || throw(ArgumentError("unknown discretization level"))
    cells = refinement == 1 ? c.cells : map(n -> cld(3n,2),c.cells)
    MHD.CylindricalGrid(cells...;c.rmin,rmax=c.radius,zmin=-c.half_length,zmax=c.half_length,c.periodic_z)
end

function low_mode_energy(s,g)
    nr,nz,nφ = g.cells
    modes = (0.0,0.0)
    @inbounds for j in 1:nz,i in 1:nr
        v1,v2,b1,b2 = ntuple(_ -> (0.0im,0.0im,0.0im),Val(4))
        density = 0.0
        for k in 1:nφ
            phase = cis(-(k-0.5)*g.dφ)
            q = MHD.primitive_at(s,g,i,j,k)
            v1 = boris_add_scaled(v1,phase,q.v)
            v2 = boris_add_scaled(v2,phase^2,q.v)
            b1 = boris_add_scaled(b1,phase,q.b)
            b2 = boris_add_scaled(b2,phase^2,q.b)
            density += q.ρ
        end
        energy(v,b) = (density/nφ)*sum(abs2,v)+sum(abs2,b)/MHD.μ₀
        modes = (modes[1]+g.volume[i]/nφ*energy(v1,b1),modes[2]+g.volume[i]/nφ*energy(v2,b2))
    end
    modes
end

function log_mode_rate(trace)
    linear = filter(row -> 2.0 <= row.alfven_time <= 5.0,trace)
    x = [row.alfven_time for row in linear]
    y = [log(sum(row.energy)) for row in linear]
    xc = x.-sum(x)/length(x)
    yc = y.-sum(y)/length(y)
    slope = dot(xc,yc)/sum(abs2,xc)
    (;slope,r_squared=1-sum(abs2,yc.-slope.*xc)/sum(abs2,yc))
end

function match_fast_pressure!(s,p,g)
    fast = zeros(g.cells)
    @inbounds for i in eachindex(p.weight)
        v = velocity(p,i)
        energy = 0.5*p.weight[i]*p.species.mass_kg*boris_dot(v,v)
        scatter_cells!((fast,),g,stencil(g,position(p,i)),(energy,))
    end
    pressure_error = 0.0
    for index in CartesianIndices(g.cells)
        q = MHD.primitive_at(s,g,Tuple(index)...)
        before = MHD.pressure(q)
        half = fast[index]/2
        s.energy[index] -= fast[index]
        s.ion_energy[index] -= half
        after = MHD.pressure(MHD.primitive_at(s,g,Tuple(index)...))+MHD.γ_minus_one*fast[index]
        pressure_error = max(pressure_error,abs(after-before)/before)
    end
    MHD.check_state(s,g,:matched_total_pressure)
    pressure_error
end

struct StudyWallBasis
    duration::Float64
    half_length::Float64
end

function (basis::StudyWallBasis)(coefficients,z,φ,t)
    phase = π*z/basis.half_length
    pulse = sinpi(t/basis.duration)^2
    (pulse*(coefficients[1]*sin(φ+phase)+coefficients[2]*cos(2φ-phase)),
        pulse*(coefficients[3]*cos(φ+phase)+coefficients[4]*sin(2φ-phase)))
end

function study_metric(s,p,g,background,core,initial_weight,core_heat)
    te,ti,wt,field,thermal = 0.0,0.0,0.0,0.0,0.0
    @inbounds for index in CartesianIndices(g.cells)
        volume = core[index]
        iszero(volume) && continue
        ijk = Tuple(index)
        q = MHD.primitive_at(s,g,ijk...)
        B = map(+,MHD3D.cell_field_3d(s.field,g,ijk...),MHD3D.cell_field_3d(background,g,ijk...))
        te += volume*MHD.electron_temperature(q)
        ti += volume*MHD.ion_temperature(q)
        field += volume*MHD.norm2(B)
        thermal += volume*(q.ee+q.ei)
        wt += volume
    end
    fast = particle_inventory(p).total
    retention = initial_weight > 0 ? sum(p.weight)/initial_weight : 0.0
    mode_energy = MHD3D.nonaxisymmetric_energy(s,g).total
    volume = sum(g.volume)*g.cells[2]*g.cells[3]
    fast_beta = MHD.γ_minus_one*fast[4]/(volume*field/(2MHD.μ₀*wt))
    (;thermal_J=thermal,thermal_retention=thermal/core_heat,temperature_e_K=te/wt,temperature_i_K=ti/wt,
        field_T=sqrt(field/wt),retention,mode_energy,fast_beta)
end

function prepare_study_field(layout,parameters,g)
    wires = isempty(parameters) ? Orbits.Winding[] : Orbits.windings(layout,parameters)
    prepared = isempty(wires) ? nothing :
        g.periodic_z ? MHD3D.PeriodicCoilField3D(wires,g;image_pairs=5) : Orbits.prepare_field(wires)
    background = prepared === nothing ? MHD.FaceFluxes(g) : MHD3D.project_background(prepared,g)
    (;g,wires,prepared,background)
end

function core_axial_field(background,g,core)
    sum(core[i]*MHD3D.cell_field_3d(background,g,Tuple(i)...)[2]
        for i in CartesianIndices(g.cells))/sum(core)
end

function run_hybrid_support(case::BenchmarkCase,layout,parameters,wall_parameters;
        refinement=1,markers=case.marker_count,seed=case.holdout_seed,kinetic=true,
        η_scale=1.0,soft=false,threaded=false,training_steps=nothing,pure_coil=false,
        winding_field=nothing)
    c = case.configuration
    if winding_field === nothing
        winding_field = prepare_study_field(layout,parameters,study_grid(c,refinement))
    end
    (;g,wires,prepared,background) = winding_field
    initial = case.kind == :E ? MHD3D.initialize_finite_beta(c,g) : MHD3D.initialize_pinch(c,g)
    particles = kinetic ? benchmark_particles(case,markers,seed) :
        Particles(case.species,Orbits.ParticleState[],Float64[])
    pressure_error = case.kind == :F && kinetic ? match_fast_pressure!(initial,particles,g) : 0.0
    core = MHD3D.core_weights(c,g)
    weight = sum(particles.weight)
    initial_thermal = MHD3D.confinement_metrics(initial,background,g,core).core_heat_J
    first = study_metric(initial,particles,g,background,core,weight,initial_thermal)
    physics = MHD3D.benchmark_physics(c,η_scale,1.0)
    drive = case.kind == :E || pure_coil ? MHD.ZeroDrive() :
        MHD.BoundaryDrive(StudyWallBasis(c.duration,c.half_length),reshape(wall_parameters,4,1,1))
    support_steps = refinement*c.steps
    steps = isnothing(training_steps) ? support_steps : training_steps
    m = MHD3D.TrajectoryModel3D(g,physics,c.wall,drive,c.duration/support_steps)
    particle_wall = if !soft
        HardWall()
    elseif case.kind == :E
        # Bound the total training attenuation over the observation window
        # so markers that escape early still contribute a useful derivative.
        SoftWall(0.20c.radius,10/c.duration)
    else
        SoftWall(0.28c.radius,Orbits.particle_speed(case.species)/c.radius)
    end
    model = HybridModel(m;particle_wall,seed)
    measure_wall = case.kind == :F && (any(!iszero,wall_parameters) || (pure_coil && !soft && !isempty(wires)))
    w = HybridWorkspace(g,background,particles;measure_wall)
    s = MHD.copy_state!(MHD.MHDState(g),initial)
    p = copy(particles)
    ledger = HybridLedger()
    heat_e,heat_i,peak_wall = 0.0,0.0,0.0
    trace = NamedTuple{(:alfven_time,:energy),Tuple{Float64,NTuple{2,Float64}}}[]
    case.kind == :F && push!(trace,(;alfven_time=0.0,energy=low_mode_energy(s,g)))
    for step in 1:steps
        ledger += hybrid_step!(s,p,w,model,step;threaded)
        heat_e += dot(core,w.heat_e)
        heat_i += dot(core,w.heat_i)
        peak_wall = max(peak_wall,MHD3D.wall_field_maximum(s,background,g))
        if case.kind == :F && step % (support_steps÷8) == 0
            push!(trace,(;alfven_time=8.0*step/support_steps,energy=low_mode_energy(s,g)))
        end
    end
    final = study_metric(s,p,g,background,core,weight,initial_thermal)
    growth = first.mode_energy > 0 ? final.mode_energy/first.mode_energy : 0.0
    field_delta_norm = sqrt(sum(sum(abs2,a-b) for (a,b) in zip(MHD.face_arrays(s.field),MHD.face_arrays(initial.field))))
    gyro = abs(case.species.charge_C)/case.species.mass_kg*max(first.field_T,final.field_T,peak_wall)*m.dt
    metrics = (;final...,growth,core_heating_e_J=heat_e,core_heating_i_J=heat_i,
        core_heating_J=heat_e+heat_i,initial_total_pressure_error=pressure_error,peak_wall_T=peak_wall,
        initial_field_T=first.field_T,gyro_rotation_rad=gyro,field_delta_norm_Wb=field_delta_norm,
        wall_loss_fraction=kinetic ? 1-final.retention : 0.0,electric_drive_J=ledger.fluid.exchange.drive_input,
        wall_heat_J=ledger.fluid.gross_radial_wall_heat_J)
    (;metrics,trace,first,initial,particles,state=s,final_particles=p,wires,prepared,model,ledger,background,core,
        steps,refinement,markers=length(p),seed,kinetic,η_scale)
end

function f1_positive_control(case)
    layouts = [(1,case.marker_count,true),(1,2case.marker_count,true),(2,2case.marker_count,true),
        (1,0,false),(2,0,false)]
    runs = Vector{NamedTuple}(undef,length(layouts))
    Threads.@threads for i in eachindex(layouts)
        refinement,markers,kinetic = layouts[i]
        runs[i] = run_hybrid_support(case,nothing,Float64[],zeros(4);refinement,markers,kinetic)
    end
    on,markers,grid,off,off_fine = runs
    rates = [log_mode_rate(r.trace) for r in runs]
    δ = rates[1].slope/rates[4].slope-1
    marker_δ = rates[2].slope/rates[4].slope-1
    grid_δ = rates[3].slope/rates[5].slope-1
    difference_floor = 0.05
    sampling_shift = abs(marker_δ-δ)
    grid_shift = abs(grid_δ-marker_δ)
    c = case.configuration
    v = Orbits.particle_speed(case.species)
    # In the initial azimuthal field at the channel radius.
    radius_ratio = case.species.mass_kg*v/(abs(case.species.charge_C)*c.peak_field*c.pinch_radius)
    gates = (;matched_pressure=maximum(r.metrics.initial_total_pressure_error for r in runs)<1e-12,
        mode_growth=all(row -> row.slope > 0 && row.r_squared > 0.80,rates),
        flr_ordering=0.10<=radius_ratio<=0.25,
        signed_difference=abs(grid_δ)>=difference_floor && sign(δ)==sign(marker_δ)==sign(grid_δ),
        uncertainty=abs(grid_δ)>2max(sampling_shift,grid_shift))
    (;passed=all(values(gates)),gates,radius_ratio,relative_differences=(;δ,marker_δ,grid_δ),
        sampling_shift,grid_shift,support=[(;r.metrics,r.refinement,r.markers,r.kinetic,r.trace,rate)
            for (r,rate) in zip(runs,rates)],
        baseline=on,marker_baseline=markers,fine_baseline=grid)
end

function native_hardware(wires,c)
    result = Orbits.mainline_audit(wires,c.region;evaluate_concept=false)
    margin = result["worst_normalized_engineering_margin"]
    field = result["field"]
    passed = margin isa Real && isfinite(margin) && margin >= 0 &&
        isempty(result["engineering_violations"]) && field["status"] == "met" &&
        field["native_roundtrip_exact"] === true
    (;passed,margin,result)
end

function coil_screen(case,layout,parameters,certificate)
    c = case.configuration
    constraints = Orbits.manufacture(layout,parameters,c.limits;gradients=false,certificate)
    constraints.feasible || return (;passed=false,constraints,hardware=nothing,clearance=nothing)
    wires = Orbits.windings(layout,parameters)
    clearance = case.kind == :F ? MHD3D.d_coil_clearances(c,wires,constraints.metrics.sagittas) : nothing
    if clearance !== nothing && !clearance.passed
        return (;passed=false,constraints,hardware=nothing,clearance)
    end
    hardware = native_hardware(wires,c)
    (;passed=hardware.passed,constraints,hardware,clearance)
end

function coaxial_seed(layout,c,rng)
    # All rings in a start share radius, spacing and current. Only the
    # higher Fourier modes have independent small perturbations.
    wire_radius = 0.26+0.02rand(rng)
    radius = c.radius+1.01+wire_radius+0.12
    spacing = 2c.half_length/(layout.coil_count-1)*(1+0.08rand(rng))
    coordinates = zeros(3,layout.coefficient_count,layout.coil_count)
    center = (layout.coil_count+1)/2
    for i in 1:layout.coil_count
        Orbits.circular_seed!(coordinates,i,(0.0,0.0,(i-center)*spacing),
            (1.0,0.0,0.0),(0.0,1.0,0.0),radius,rng;normal_perturbation=0.010,
            planar_perturbation=0.008)
    end
    Orbits.pack(layout,coordinates,fill(1e6,layout.coil_count),fill(wire_radius,layout.coil_count))
end

function initialise_windings(case,seed)
    c = case.configuration
    if case.kind == :F
        grid = study_grid(training_case(case).configuration,1)
        core = MHD3D.core_weights(c,grid)
        failure = (;reason="no_admissible_random_periodic_assembly")
        for attempt in 0:31
            start = try
                MHD3D.benchmark_d_start(c,seed+97attempt)
            catch err
                err isa ArgumentError || rethrow()
                continue
            end
            winding = prepare_study_field(start.layout,start.parameters,grid)
            axial = core_axial_field(winding.background,grid,core)
            # The seeded m=1 disturbance has positive axial wave number.
            # Reverse the weak coil currents together to start on the positive-pitch branch.
            if axial < 0
                for j in 1:start.layout.coil_count
                    start.parameters[Orbits.geom_indices(start.layout,j)[end-1]] *= -1
                end
            end
            screen = coil_screen(case,start.layout,start.parameters,start.certificate)
            if screen.passed && minimum(screen.constraints.margins) >= 0.02
                return (;passed=true,start...,seed)
            end
            violations = screen.hardware === nothing ? String[] : screen.hardware.result["engineering_violations"]
            failure = (;margin_names=screen.constraints.names,margins=screen.constraints.margins,
                periodic_clearance=screen.clearance,violations)
        end
        return (;passed=false,seed,failure...)
    end
    rng = MersenneTwister(seed)
    layout = Orbits.FourierLayout(3,16,6)
    certificate = Orbits.GeometryCertificate(layout)
    currents = [Orbits.geom_indices(layout,j)[end-1] for j in 1:layout.coil_count]
    geometry_rejections,hardware_rejections = 0,0
    strongest_feasible_T = 0.0
    strongest_field_T = 0.0
    rejection_counts = Dict{String,Int}()
    g = study_grid(c,1)
    core = MHD3D.core_weights(c,g)
    target = 4.15
    for _ in 1:48
        parameters = coaxial_seed(layout,c,rng)
        prepared = Orbits.prepare_field(Orbits.windings(layout,parameters))
        field = MHD3D.project_background(prepared,g)
        mean_square = sum(core[index]*MHD.norm2(MHD3D.cell_field_3d(field,g,Tuple(index)...))
            for index in CartesianIndices(g.cells))/sum(core)
        parameters[currents] .*= target/sqrt(mean_square)
        check = coil_screen(case,layout,parameters,certificate)
        check.passed && return (;passed=true,layout,certificate,parameters,seed,
            geometry_rejections,hardware_rejections,strongest_feasible_T=target)
        if check.hardware === nothing
            geometry_rejections += 1
            for (name,margin) in zip(check.constraints.names,check.constraints.margins)
                margin < 0 && (rejection_counts[name] = get(rejection_counts,name,0)+1)
            end
        else
            hardware_rejections += 1
            for name in check.hardware.result["engineering_violations"]
                rejection_counts[name] = get(rejection_counts,name,0)+1
            end
        end
        # Retain a field ceiling under the same geometry/hardware gates by
        # monotonically scaling currents at this failed winding geometry.
        reduced = copy(parameters)
        for fraction in (0.75,0.5,0.25)
            trial_field = fraction*target
            trial_field <= strongest_feasible_T && break
            reduced[currents] .= fraction.*parameters[currents]
            reserve = coil_screen(case,layout,reduced,certificate)
            if reserve.passed
                strongest_feasible_T = trial_field
                break
            end
        end
        strongest_field_T = max(strongest_field_T,target)
    end
    (;passed=false,seed,geometry_rejections,hardware_rejections,strongest_feasible_T,strongest_field_T,
        rejection_counts)
end

const E_TRAINING_WEIGHTS = ((0.55,0.20,0.25),(0.45,0.30,0.25),(0.40,0.20,0.40),
    (0.50,0.25,0.25),(0.38,0.32,0.30),(0.42,0.18,0.40))
const F2_ENERGY_WEIGHTS = (0.001,0.003,0.006,0.010,0.015,0.025)
const F2_ENERGY_SCALE_J = 5e6

function training_objective(run,primary,weights,mode_reference)
    m = run.metrics
    if primary == :mode
        scales = (0.1,max(0.10abs(m.core_heating_J),1e-2),0.04m.thermal_J)
        return (;primary,weights,scales,baseline=m,mode_reference)
    end
    scales = (0.05,max(0.15abs(m.core_heating_J),1e-2),0.20m.thermal_J)
    (;primary,weights,scales,baseline=m,field_min=max(4.25,1.055m.initial_field_T),mode_reference)
end

@inline function smooth_deficit(value,target,width,strength)
    d = (target-value)/width
    h = hypot(d,0.10)
    excess = (d+h)/2
    strength*excess^2,-strength*excess*(1+d/h)/width
end

function training_value(objective,m)
    b = objective.baseline
    if objective.primary == :mode
        wall,retention = smooth_deficit(m.retention,0.98b.retention,0.05,0.25)
        heat,thermal = smooth_deficit(m.thermal_J,0.98b.thermal_J,objective.scales[3],0.25)
        reference = objective.mode_reference
        thermal_slope = -0.20/b.thermal_J
        loss = log1p(m.mode_energy/reference)+wall+heat+thermal_slope*(m.thermal_J-b.thermal_J)
        return (;loss,retention,core_heat=0.0,thermal=thermal+thermal_slope,field=0.0,
            mode=inv(reference+m.mode_energy))
    end
    weights = map(/,objective.weights,objective.scales)
    delta = (m.retention-b.retention,m.core_heating_J-b.core_heating_J,m.thermal_J-b.thermal_J)
    width,strength = 0.08,3.0
    deficit = max(0.0,objective.field_min-m.field_T)/width
    penalty = strength*deficit^2
    field = -2strength*deficit/width
    (;loss=penalty-dot(weights,delta),retention=-weights[1],core_heat=-weights[2],
        thermal=-weights[3],field,mode=0.0)
end

function core_field_vjp!(state_bar,direct,s,background,g,core,seed)
    iszero(seed) && return nothing
    tape = MHD.KernelTape(g.cells[3])
    primal = MHD.mark_faces!(tape,s.field,state_bar.field)
    external = MHD.mark_faces!(tape,background,direct)
    @inbounds for index in CartesianIndices(g.cells)
        iszero(core[index]) && continue
        ijk = Tuple(index)
        B = map(+,MHD3D.cell_field_3d(primal,g,ijk...),MHD3D.cell_field_3d(external,g,ijk...))
        MHD.seed_kernel!(MHD.norm2(B),seed*core[index])
        MHD.pullback_kernel!(tape)
    end
    nothing
end

function study_gradient(run,layout,objective;axial_seed=0.0)
    g = run.model.mhd.grid
    direct = MHD.FaceFluxes(g)
    if !iszero(axial_seed)
        factor = axial_seed/(2sum(run.core))
        for index in CartesianIndices(g.cells)
            i,j,k = Tuple(index)
            bar = factor*run.core[index]/g.area_z[i]
            direct.z[i,j,k] += bar
            direct.z[i,j+1,k] += bar
        end
    end
    weight = sum(run.particles.weight)
    function objective!(sbar,pbar,terminal,l,g)
        s = terminal.fluid
        measured = study_metric(s,terminal.particles,g,run.background,run.core,weight,run.first.thermal_J)
        slopes = training_value(objective,(;measured...,core_heating_J=l.electron_heat_J+l.ion_heat_J))
        fill!(pbar[7],slopes.retention/weight)
        MHD3D.core_measurement_vjp!(sbar,direct,s,run.background,g,run.core,slopes.thermal,0.0)
        MHD3D.mode_energy_vjp!(sbar,s,g,slopes.mode)
        core_field_vjp!(sbar,direct,s,run.background,g,run.core,slopes.field/(2sum(run.core)*measured.field_T))
        ledger_seed = HybridLedger(MHD3D.TwoFluidLedger(),(0.0,0.0,0.0,0.0),
            (0.0,0.0,0.0),0.0,slopes.core_heat,slopes.core_heat,0.0)
        slopes.loss,ledger_seed
    end
    result = hybrid_adjoint(run.initial,run.particles,run.model,run.background,run.steps,
        objective!;core=run.core,threaded=false,slots=2ndigits(run.steps;base=2))
    for (dst,increment) in zip(MHD.face_arrays(direct),MHD.face_arrays(result.background_gradient))
        dst .+= increment
    end
    MHD3D.background_vjp(layout,run.prepared,g,direct)
end

function training_case(case)
    c = case.configuration
    e = case.kind == :E
    configuration = e ? (;c...,cells=(4,4,12),steps=256) : (;c...,cells=(5,4,12),steps=512)
    BenchmarkCase(case.kind,configuration,case.species,case.marker_count,
        e ? case.training_markers : 32,case.training_seed,case.holdout_seed)
end

function run_training(case,layout,currents,wall;winding_field=nothing)
    # F2 trains over four Alfvén times at the full-window integration step.
    # Independent hard-wall qualification still covers all eight Alfvén times.
    training = training_case(case)
    steps = case.kind == :E ? training.configuration.steps : 256
    run_hybrid_support(training,layout,currents,wall;markers=training.training_markers,
        seed=training.training_seed,soft=true,training_steps=steps,
        pure_coil=case.kind == :F,winding_field)
end

function background_wall_peak(field)
    g = field.g
    nr,nz,nφ = g.cells
    peak² = maximum(MHD.norm2(MHD3D.radial_wall_field(field.background,g,nr+1,j,k))
        for j in 1:nz, k in 1:nφ)
    sqrt(peak²)
end

function project_winding_direction!(direction,margins,normals)
    for _ in 1:3
        for i in eachindex(margins)
            margins[i] <= 0.10 || continue
            normal = @view normals[i,:]
            cushion = 0.04norm(normal)*norm(direction)
            deficit = cushion-0.35margins[i]-dot(normal,direction)
            deficit > 0 && (direction .+= (deficit/max(sum(abs2,normal),eps())).*normal)
        end
    end
    direction
end

function optimize_windings(case,start,primary;iterations=case.kind == :E ? 7 : 2,
        weights=E_TRAINING_WEIGHTS[1],energy_weight=F2_ENERGY_WEIGHTS[1],mode_reference=nothing)
    layout = start.layout
    original = start.parameters
    c = case.configuration
    coaxial = case.kind == :E
    scale = fill(coaxial ? 0.025 : 0.13c.radius,length(original))
    current_indices = Int[]
    for j in 1:layout.coil_count
        ix = Orbits.geom_indices(layout,j)
        if coaxial
            scale[ix[3]] = 0.30
            scale[ix[4]] = scale[ix[8]] = 0.08
        else
            scale[ix[1:3]] .= 0.8c.radius
            scale[ix[4:9]] .= 1.6c.radius
        end
        scale[ix[end-1]] = coaxial ? 0.45abs(original[ix[end-1]]) : 6.0e5
        scale[ix[end]] = 0.0 # The native paths_m interface uses one pack radius.
        push!(current_indices,ix[end-1])
    end
    wall = zeros(4)
    offsets = zeros(length(scale))
    unpack(z) = original+scale.*z
    run = run_training(case,layout,original,wall)
    initial_growth = run.metrics.growth
    training_grid = run.model.mhd.grid
    if !coaxial && isnothing(mode_reference)
        mode_reference = f2_training_reference(case)
    end
    objective = training_objective(run,primary,weights,mode_reference)
    regularization = coaxial ? 0.0 : energy_weight
    geometry_loss(g) = regularization*g.metrics.energy/F2_ENERGY_SCALE_J
    # A quarter-period of axial Alfvén propagation over the full observation
    # window supplies a tension scale for the seeded helical disturbance.
    axial_scale = c.half_length*sqrt(MHD.μ₀*c.density)/(2c.duration)
    axial_target = axial_scale*(1.10-18*regularization)
    function axial_guide(r)
        coaxial && return (0.0,0.0)
        error = core_axial_field(r.background,r.model.mhd.grid,r.core)/axial_target-1
        2error^2,4error/axial_target
    end
    geometry = Orbits.manufacture(layout,original,c.limits;gradients=true,certificate=start.certificate)
    energy_row = findfirst(==("energy"),geometry.names)
    trace = [training_value(objective,run.metrics).loss+geometry_loss(geometry)+first(axial_guide(run))]
    steps,changes = Vector{Float64}[],Vector{Float64}[]
    failed_lines = (geometry=0,engineering=0,background_wall=0,dynamics=0,armijo=0,descent=0)
    final_search = failed_lines
    trust = 0.65
    previous = nothing
    for _ in 1:iterations
        grad = study_gradient(run,layout,objective;axial_seed=last(axial_guide(run)))
        normals = geometry.jacobian.*transpose(scale)
        energy_gradient_scale = regularization*c.limits.max_energy/F2_ENERGY_SCALE_J
        gradient = grad.*scale-energy_gradient_scale.*view(normals,energy_row,:)
        if previous !== nothing
            s,y = offsets-previous.offsets,gradient-previous.gradient
            if dot(s,y) > 1e-10norm(s)*norm(y)
                push!(steps,s)
                push!(changes,y)
                length(steps) > 4 && (popfirst!(steps); popfirst!(changes))
            end
        end
        function line_search(direction)
            if coaxial
                common = sum(direction[j] for j in current_indices)/length(current_indices)
                common < 0 && (direction[current_indices] .-= 0.90common)
            end
            direction .*= trust/max(norm(direction,Inf),eps())
            project_winding_direction!(direction,geometry.margins,normals)
            counts = failed_lines
            for k in 0:(coaxial ? 6 : 11)
                step = 2.0^(-k)
                z = offsets+step.*direction
                !coaxial && clamp!(z,-1.5,1.5)
                descent = dot(gradient,z-offsets)
                if descent >= 0
                    counts = (;counts...,descent=counts.descent+1)
                    continue
                end
                x = unpack(z)
                screen = coil_screen(case,layout,x,start.certificate)
                if !screen.passed
                    counts = screen.hardware === nothing ? (;counts...,geometry=counts.geometry+1) :
                        (;counts...,engineering=counts.engineering+1)
                    continue
                end
                field = nothing
                if !coaxial
                    field = prepare_study_field(layout,x,training_grid)
                    if background_wall_peak(field) > 1.15c.peak_field
                        counts = (;counts...,background_wall=counts.background_wall+1)
                        continue
                    end
                end
                trial = try
                    run_training(case,layout,x,wall;winding_field=field)
                catch err
                    err isa DomainError || rethrow()
                    counts = (;counts...,dynamics=counts.dynamics+1)
                    continue
                end
                loss = training_value(objective,trial.metrics).loss+geometry_loss(screen.constraints)+first(axial_guide(trial))
                loss <= trace[end]+1e-4descent && return (;accepted=(;z,trial,loss,step),counts)
                counts = (;counts...,armijo=counts.armijo+1)
            end
            (;accepted=nothing,counts)
        end
        direction = isempty(steps) ? -gradient : MHD.lbfgs_direction(gradient,steps,changes)
        search = line_search(direction)
        if search.accepted === nothing && !isempty(steps)
            empty!(steps)
            empty!(changes)
            search = line_search(-gradient)
        end
        accepted,final_search = search.accepted,search.counts
        accepted === nothing && break
        previous = (;offsets,gradient)
        offsets,run = accepted.z,accepted.trial
        push!(trace,accepted.loss)
        trust = clamp(1.6accepted.step*trust,0.30,0.85)
        geometry = Orbits.manufacture(layout,unpack(offsets),c.limits;gradients=true,certificate=start.certificate)
    end
    parameters = unpack(offsets)
    (;parameters,wall,trace,accepted_steps=length(trace)-1,optimized=length(trace)>1,
        primary,layout,seed=start.seed,final_search,energy_weight=regularization,geometry_energy_J=geometry.metrics.energy,
        initial_growth,training_mode_energy=run.metrics.mode_energy,training_retention=run.metrics.retention,
        training_thermal_retention=run.metrics.thermal_retention)
end

relative_shift(a,b) = abs(a-b)/max(abs(a),abs(b),eps())

function study_batches(f,count,width;collect_between=false)
    for first in 1:width:count
        Threads.@threads for j in first:min(first+width-1,count)
            f(j)
        end
        collect_between && GC.gc(false)
    end
end

function qualify_e(case,start,trial)
    c = case.configuration
    requests = ((1,case.marker_count,true,trial.parameters),(1,2case.marker_count,true,trial.parameters),
        (2,2case.marker_count,true,trial.parameters),(1,0,false,trial.parameters),
        (2,0,false,trial.parameters),(1,case.marker_count,true,start.parameters),
        (2,2case.marker_count,true,start.parameters))
    runs = Vector{NamedTuple}(undef,length(requests))
    study_batches(length(requests),7) do j
        refinement,markers,kinetic,parameters = requests[j]
        runs[j] = run_hybrid_support(case,trial.layout,parameters,zeros(4);refinement,markers,kinetic)
    end
    coarse,marker,fine,off,off_fine,initial,initial_fine = runs
    a,b,d,e,f,x,y = [r.metrics for r in runs]
    particle_error = maximum((relative_shift(a.core_heating_J,b.core_heating_J),abs(a.retention-b.retention)))
    grid_error = maximum((relative_shift(b.core_heating_J,d.core_heating_J),abs(b.retention-d.retention)))
    heat_gain = d.core_heating_J-y.core_heating_J
    coarse_thermal_gain = a.thermal_J-x.thermal_J
    thermal_gain = d.thermal_J-y.thermal_J
    retention_gain = d.retention-y.retention
    paired_field_norm(u,v) = sqrt(sum(sum(abs2,a-b) for (a,b) in
        zip(MHD.face_arrays(u.state.field),MHD.face_arrays(v.state.field))))
    fields = [paired_field_norm(coarse,off),paired_field_norm(fine,off_fine)]
    hardware = native_hardware(fine.wires,c)
    positive_heat_pair = (thermal_e=d.temperature_e_K-f.temperature_e_K,
        thermal_i=d.temperature_i_K-f.temperature_i_K,thermal_J=d.thermal_J-f.thermal_J)
    thermal_marker_noise = abs(a.thermal_J-b.thermal_J)
    heat_noise = max(abs((a.core_heating_J-x.core_heating_J)-heat_gain),abs(a.core_heating_J-b.core_heating_J))
    gates = (;optimized=trial.optimized,field=min(a.field_T,b.field_T)>=max(4.0,x.initial_field_T,x.field_T) &&
            d.field_T>=max(4.0,y.initial_field_T,y.field_T),
        hard_wall_retention=min(a.retention,b.retention,d.retention)>=0.40,
        retention_gain=min(a.retention-x.retention,retention_gain)>max(0.05,2abs(a.retention-b.retention)),
        core_heating=heat_gain>max(0.05y.core_heating_J,2heat_noise) &&
            min(d.core_heating_e_J,d.core_heating_i_J)>0,
        thermal=min(coarse_thermal_gain,thermal_gain)>max(1e-4y.thermal_J,2thermal_marker_noise),
        coupled_control=all(>(0),values(positive_heat_pair)) && all(>(0),fields) &&
            a.temperature_e_K>e.temperature_e_K && a.temperature_i_K>e.temperature_i_K,
        repeatability=max(particle_error,grid_error)<=0.15,gyro=a.gyro_rotation_rad<=0.50,engineering=hardware.passed)
    scores = (d.core_heating_J,d.retention,d.thermal_J,hardware.margin,max(particle_error,grid_error))
    evidence = (;gates,heat_gain,coarse_thermal_gain,thermal_gain,thermal_marker_noise,retention_gain,heat_noise,
        positive_heat_pair,fields,particle_error,grid_error,scores,training=trial.trace,trial.accepted_steps,trial.final_search,
        controls=trial.parameters,
        layout=(;trial.layout.order,trial.layout.segments,trial.layout.coil_count),
        support=[r.metrics for r in runs],seed=trial.seed,holdout_seed=coarse.seed)
    (;passed=all(values(gates)),evidence,trial,hardware,coarse,marker,fine)
end

const F2_SUPPRESSION_MINIMUM = 1.25
const F2_TRAINING_SUPPRESSION_MINIMUM = 1.05

function f2_training_reference(case)
    run_training(case,nothing,Float64[],zeros(4)).metrics.mode_energy
end

function f2_screening_growth(case,layout,parameters,wall)
    run_hybrid_support(case,layout,parameters,wall;markers=case.marker_count,seed=case.training_seed,
        soft=true,pure_coil=true).metrics.growth
end

function f2_eta_reference(case)
    run_hybrid_support(case,nothing,Float64[],zeros(4);
        refinement=2,markers=2case.marker_count,η_scale=0.5).metrics
end

function qualify_f(case,trial,f1,eta_reference)
    c = case.configuration
    requests = ((1,case.marker_count,1.0),(1,2case.marker_count,1.0),(2,2case.marker_count,1.0),
        (2,2case.marker_count,0.5))
    runs = Vector{NamedTuple}(undef,length(requests))
    study_batches(length(runs),4) do j
        refinement,markers,η_scale = requests[j]
        runs[j] = run_hybrid_support(case,trial.layout,trial.parameters,trial.wall;
            refinement,markers,η_scale,pure_coil=true)
    end
    coarse,marker,fine,eta = runs
    base = (f1.baseline.metrics,f1.marker_baseline.metrics,f1.fine_baseline.metrics,eta_reference)
    effects = [ref.growth/run.metrics.growth for (ref,run) in zip(base,runs)]
    a,b,d,e = [r.metrics for r in runs]
    particle_error = maximum((relative_shift(effects[1],effects[2]),abs(a.retention-b.retention),
        relative_shift(a.thermal_retention,b.thermal_retention)))
    grid_error = maximum((relative_shift(effects[2],effects[3]),abs(b.retention-d.retention),
        relative_shift(b.thermal_retention,d.thermal_retention)))
    η_error = maximum((relative_shift(effects[3],effects[4]),abs(d.retention-e.retention),
        relative_shift(d.thermal_retention,e.thermal_retention)))
    function wall_margin(r)
        m = r.metrics
        thermal = r.first.thermal_J
        min(1-m.peak_wall_T/(2.4c.peak_field),1-m.electric_drive_J/(0.06thermal),1-m.wall_heat_J/(0.03thermal))
    end
    drive_margin = minimum(wall_margin,runs)
    screen = coil_screen(case,trial.layout,trial.parameters,Orbits.GeometryCertificate(trial.layout))
    hardware = screen.hardware
    gates = (;optimized=trial.optimized,suppression=minimum(effects)>=F2_SUPPRESSION_MINIMUM,
        thermal=minimum(r.metrics.thermal_retention for r in runs)>=0.70 &&
            all(r.metrics.thermal_J>=0.98ref.thermal_J for (r,ref) in zip(runs,base)),
        retention=minimum(r.metrics.retention for r in runs)>=0.85 &&
            all(r.metrics.retention>=ref.retention-0.025 for (r,ref) in zip(runs,base)),
        drive=drive_margin>=0,repeatability=max(particle_error,grid_error,η_error)<=0.20,
        gyro=a.gyro_rotation_rad<=0.50,engineering=screen.passed)
    scores = (d.thermal_retention,effects[3],d.retention,drive_margin,max(particle_error,grid_error))
    evidence = (;gates,effects,drive_margin,particle_error,grid_error,eta_error=η_error,scores,
        training=trial.trace,trial.accepted_steps,trial.final_search,trial.initial_growth,trial.training_suppression,
        trial.screening_suppression,trial.energy_weight,
        trial.geometry_energy_J,periodic_clearance=screen.clearance,
        controls=trial.parameters,wall_controls=trial.wall,support=[r.metrics for r in runs],
        eta_reference,
        seed=trial.seed,holdout_seed=coarse.seed)
    (;passed=all(values(gates)),evidence,trial,hardware,coarse,marker,fine)
end

function run_study(case;f1=nothing)
    kind = case.kind
    seeds = kind == :E ? (3511,3512,3513,3514,3515,3516) : (5371,5372,5373,5374,5375,5376)
    priorities = kind == :E ? (:retain,:heat,:thermal,:retain,:heat,:thermal) : ntuple(_ -> :mode,6)
    candidates = Vector{NamedTuple}(undef,length(seeds))
    pending = Vector{Union{Nothing,NamedTuple}}(nothing,length(seeds))
    training_reference = kind == :F ? f2_training_reference(case) : nothing
    eta_task = kind == :F ? Threads.@spawn(f2_eta_reference(case)) : nothing
    screening_task = kind == :F ? Threads.@spawn(f2_screening_growth(case,nothing,Float64[],zeros(4))) : nothing
    # Cap the number of simultaneous reverse tapes and their refined
    # holdouts. The root and result order do not depend on thread count.
    study_batches(length(seeds),2;collect_between=true) do j
        start = initialise_windings(case,seeds[j])
        if !start.passed
            candidates[j] = (;passed=false,seed=start.seed,start)
            return nothing
        end
        try
            trial = optimize_windings(case,start,priorities[j];weights=E_TRAINING_WEIGHTS[j],
                energy_weight=F2_ENERGY_WEIGHTS[j],mode_reference=training_reference)
            if kind == :E
                result = qualify_e(case,start,trial)
                candidates[j] = result.passed ? result : (;result.passed,result.evidence)
            else
                suppression = training_reference/trial.training_mode_energy
                screening = suppression
                if trial.optimized && suppression < F2_TRAINING_SUPPRESSION_MINIMUM
                    screening = fetch(screening_task)/f2_screening_growth(case,trial.layout,trial.parameters,trial.wall)
                end
                if trial.optimized && screening >= F2_TRAINING_SUPPRESSION_MINIMUM
                    pending[j] = (;trial...,training_suppression=suppression,screening_suppression=screening)
                else
                    status = trial.optimized ? "training_suppression_below_threshold" : "no_accepted_step"
                    candidates[j] = (;passed=false,seed=start.seed,status,trial.accepted_steps,trial.final_search,
                        trial.initial_growth,training_suppression=suppression,screening_suppression=screening,
                        training=trial.trace)
                end
            end
        catch err
            err isa DomainError || rethrow()
            candidates[j] = (;passed=false,seed=start.seed,failure=Orbits.bridge_reason(err))
        end
    end
    sent = findall(!isnothing,pending)
    eta_reference = eta_task === nothing ? nothing : fetch(eta_task)
    screening_task === nothing || fetch(screening_task)
    if !isempty(sent)
        study_batches(length(sent),2;collect_between=true) do i
            j = sent[i]
            trial = pending[j]
            try
                result = qualify_f(case,trial,f1,eta_reference)
                candidates[j] = result.passed ? result : (;result.passed,result.evidence)
            catch err
                err isa DomainError || rethrow()
                candidates[j] = (;passed=false,seed=trial.seed,failure=Orbits.bridge_reason(err))
            end
        end
    end
    eligible = findall(r -> r.passed,candidates)
    distinct = unique(i -> candidates[i].evidence.scores,eligible)
    front = distinct[MHD.pareto_indices([candidates[i].evidence.scores for i in distinct],(1,1,1,1,-1))]
    rows = [hasproperty(r,:evidence) ? (;r.passed,r.evidence) : r for r in candidates]
    (;passed=length(front)>=3,front,rows,qualified=candidates[front])
end
