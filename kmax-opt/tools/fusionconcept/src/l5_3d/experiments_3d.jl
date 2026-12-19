function benchmark_grid(case,refinement=1)
    CylindricalGrid((refinement .* case.cells)...;rmin=case.rmin,rmax=case.radius,
        zmin=-case.half_length,zmax=case.half_length,periodic_z=case.periodic_z)
end

function benchmark_d_case(;cells=(10,8,12))
    radius,density,peak_field = 0.5,8e-5,0.8
    pinch_radius = 0.45radius
    half_length = π*pinch_radius/1.15
    alfven_time = pinch_radius*sqrt(μ₀*density)/peak_field
    transport = MHDPhysics(η_min=8e-8,η_max=3e-6,viscosity=0.003,
        conductivity_e=0.012,conductivity_i=0.004,exchange=true,bremsstrahlung=true)
    wall = ThermalWall(temperature=3e5,electron_transfer=0.05,ion_transfer=0.02)
    region = L5Alpha.CylinderRegion(radius,half_length)
    reference = L5Alpha.default_bridge_reference()
    layers = reference["geometry"]["radial_build"]
    radial_build = sum(layers[k] for k in L5Alpha.L5_BUILD_LAYERS)
    limits = L5Alpha.GeometryLimits(region;clearance=0.06,min_gap=0.04,min_bend_radius=0.14,
        max_total_length=65.0,max_energy=3e8,max_force=3e7)
    (; kind=:D,cells,rmin=0.0,radius,density,peak_field,pinch_radius,half_length,
       periodic_z=true,duration=12alfven_time,steps=120,alfven_time,transport,wall,region,limits,radial_build,
       core_radius=pinch_radius,core_half_length=0.7half_length,seed_amplitude=0.0499)
end

function benchmark_physics(case,η_scale,hall)
    p = case.transport
    coefficients = MHDPhysics(;p.η_min,p.η_max,p.coulomb_log,η_multiplier=η_scale,
        p.viscosity,p.conductivity_e,p.conductivity_i,p.exchange,p.bremsstrahlung,
        p.fusion_diagnostic,p.speed_epsilon)
    TwoFluidPhysics(coefficients;hall)
end

function initialize_pinch(case,g;perturbed=true)
    s = MHDState(g)
    B,R,ρ = 2case.peak_field,case.radius,case.density
    a = case.pinch_radius
    # Bennett-like current channel with its pressure-gradient balance and an
    # outer magnetized buffer between the current core and the conducting wall.
    @inbounds for k in axes(s.field.φ,3), j in axes(s.field.φ,2), i in axes(s.field.φ,1)
        u0,u1 = g.rf[i]/a,g.rf[i+1]/a
        s.field.φ[i,j,k] = g.dz*B*a/2*log((1+u1^2)/(1+u0^2))
    end
    amplitude = perturbed ? case.seed_amplitude*a/case.alfven_time : 0.0
    M.initialize_fluid!(s,g,(r,z,φ) -> begin
        u = r/R
        p = B^2/(2μ₀)*(0.04+inv((1+(r/a)^2)^2))
        temperature = m_i*p/(2k_B*ρ)
        phase = π*z/case.half_length
        first = φ+phase
        second = 2φ-phase
        envelope = amplitude*(1-u^2)^2
        v = (envelope*(cos(first)+0.35u*cos(second)),
            0.2u*envelope*sin(first),-envelope*(sin(first)+0.35u*sin(second)))
        (ρ,v,temperature,temperature)
    end)
end

function core_weights(case,g)
    result = zeros(g.cells)
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        shell = max(0.0,min(case.core_radius,g.rf[i+1])^2-g.rf[i]^2)/2
        slab = max(0.0,min(case.core_half_length,g.zf[j+1])-max(-case.core_half_length,g.zf[j]))
        result[index] = shell*slab*g.dφ
    end
    result
end

function confinement_metrics(s,background,g,core)
    thermal,magnetic,mass,b1_energy,b0_energy = 0.0,0.0,0.0,0.0,0.0
    peak_wall_field = 0.0
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        q = M.primitive_at(s,g,i,j,k)
        b0 = M.cell_field(background,g,i,j,k)
        b = biot_add(q.b,b0)
        B² = M.norm2(b)
        thermal += core[index]*(q.ee+q.ei)
        magnetic += core[index]*B²/(2μ₀)
        mass += core[index]*q.ρ
        b1_energy += g.volume[i]*M.norm2(q.b)
        b0_energy += g.volume[i]*M.norm2(b0)
        if i == g.cells[1] || (!g.periodic_z && (j == 1 || j == g.cells[2]))
            peak_wall_field = max(peak_wall_field,sqrt(B²))
        end
    end
    (; core_heat_J=thermal,core_magnetic_J=magnetic,core_beta=γ_minus_one*thermal/magnetic,core_mass_kg=mass,
        perturbation_rms_T=sqrt(b1_energy/(sum(g.volume)*g.cells[2]*g.cells[3])),
        perturbation_to_background=b0_energy > 0 ? sqrt(b1_energy/b0_energy) : nothing,
        wall_field_T=peak_wall_field)
end

function nonaxisymmetric_energy(s,g)
    nr,nz,nφ = g.cells
    kinetic,magnetic = 0.0,0.0
    @inbounds for j in 1:nz, i in 1:nr
        volume = g.volume[i]
        mean_v,mean_B = (0.0,0.0,0.0),(0.0,0.0,0.0)
        for k in 1:nφ
            q = M.primitive_at(s,g,i,j,k)
            mean_v = biot_add(mean_v,q.v)
            mean_B = biot_add(mean_B,q.b)
        end
        mean_v = biot_scale(inv(nφ),mean_v)
        mean_B = biot_scale(inv(nφ),mean_B)
        for k in 1:nφ
            q = M.primitive_at(s,g,i,j,k)
            dv = L5Alpha.biot_sub(q.v,mean_v)
            db = L5Alpha.biot_sub(q.b,mean_B)
            kinetic += volume*q.ρ*M.norm2(dv)/2
            magnetic += volume*M.norm2(db)/(2μ₀)
        end
    end
    total=kinetic+magnetic
    (;total,kinetic,magnetic)
end

function d_trajectory(case;refinement=1,η_scale=1.0,hall=1.0,perturbed=true,wires=nothing)
    g = benchmark_grid(case,refinement)
    control = ZeroDrive()
    initial = initialize_pinch(case,g;perturbed)
    field = wires === nothing ? nothing : PeriodicCoilField3D(wires,g)
    background = field === nothing ? FaceFluxes(g) : project_background(field,g)
    core = core_weights(case,g)
    p = benchmark_physics(case,η_scale,hall)
    steps = case.steps*refinement
    dt = case.duration/steps
    m = TrajectoryModel3D(g,p,case.wall,control,dt)
    w = MHD3DWorkspace(g,background;measure_wall=field !== nothing)
    s = M.copy_state!(MHDState(g),initial)
    first = confinement_metrics(initial,background,g,core)
    # Initial plasma flux is axisymmetric. Only the evolved plasma state
    # enters the mode energy, while wall loads see the full B₀ + B₁ field.
    trace = [(time_s=0.0,mode=nonaxisymmetric_energy(initial,g),core_heat_J=first.core_heat_J)]
    ledger = TwoFluidLedger()
    peak_wall_field = first.wall_field_T
    for j in 1:steps
        t = (j-1)*dt
        ledger += try
            step!(s,w,g,p,case.wall,control,t,dt)
        catch err
            err isa DomainError || rethrow()
            throw(DomainError((;step=j,time_s=t,cell_failure=err.val,last_observation=trace[end]),err.msg))
        end
        peak_wall_field = max(peak_wall_field,wall_field_maximum(s,background,g))
        if j % max(1,steps÷12) == 0 || j == steps
            observation = confinement_metrics(s,background,g,core)
            push!(trace,(time_s=j*dt,mode=nonaxisymmetric_energy(s,g),core_heat_J=observation.core_heat_J))
        end
    end
    last = confinement_metrics(s,background,g,core)
    (; model=m,initial,final=s,background,ledger,core,trace,initial_metrics=first,final_metrics=last,wires,field,refinement,
       peak_wall_field_T=max(peak_wall_field,ledger.peak_radial_wall_T),steps,
       core_retention=last.core_heat_J/first.core_heat_J,mode_growth=trace[end].mode.total/trace[1].mode.total)
end

function wall_field_maximum(s,background,g)
    nr,nz,nφ = g.cells
    peak = 0.0
    @inbounds for k in 1:nφ, j in 1:nz
        b = biot_add(radial_wall_field(s.field,g,nr+1,j,k),radial_wall_field(background,g,nr+1,j,k))
        peak = max(peak,M.norm2(b))
    end
    sqrt(peak)
end

@inline function radial_wall_field(f,g,i,j,k)
    kp = next_periodic(k,g.cells[3])
    br = M.radial_field(f,g,i,j,k)
    bz = (M.outer_wall_tangential(f,g,j,k,Val(3))+M.outer_wall_tangential(f,g,j+1,k,Val(3)))/2
    bφ = (M.outer_wall_tangential(f,g,j,k,Val(2))+M.outer_wall_tangential(f,g,j,kp,Val(2)))/(2g.rf[i])
    br,bz,bφ
end

function d1_result(run)
    retention_limit = run.refinement == 1 ? 0.85 : 0.55
    (; cells=run.model.grid.cells,steps=run.steps,growth=run.mode_growth,
       core_retention=run.core_retention,core_retention_limit=retention_limit,
       peak_wall_field_T=run.peak_wall_field_T,trace=run.trace,
       passed=run.mode_growth >= 5 && run.core_retention <= retention_limit)
end

function mode_energy_vjp!(bar,s,g,weight)
    iszero(weight) && return nothing
    nr,nz,nφ = g.cells
    tape = M.KernelTape(nφ)
    active = M.mark_state!(tape,s,bar)
    @inbounds for j in 1:nz, i in 1:nr
        volume = g.volume[i]
        mean_v,mean_b,mean_m = (0.0,0.0,0.0),(0.0,0.0,0.0),(0.0,0.0,0.0)
        mean_ρ = 0.0
        for k in 1:nφ
            q = M.primitive_at(s,g,i,j,k)
            mean_v = biot_add(mean_v,q.v)
            mean_b = biot_add(mean_b,q.b)
            mean_m = biot_add(mean_m,biot_scale(q.ρ,q.v))
            mean_ρ += q.ρ
        end
        mean_v = biot_scale(inv(nφ),mean_v)
        mean_b = biot_scale(inv(nφ),mean_b)
        velocity_mean_bar = biot_scale(inv(nφ),L5Alpha.biot_sub(mean_m,biot_scale(mean_ρ,mean_v)))
        for k in 1:nφ
            q = M.primitive_at(active,g,i,j,k)
            dv = L5Alpha.biot_sub(q.v,mean_v)
            db = L5Alpha.biot_sub(q.b,mean_b)
            kinetic = q.ρ*M.norm2(dv)/2-biot_dot(q.v,velocity_mean_bar)
            magnetic = M.norm2(db)/(2μ₀)
            M.seed_kernel!(kinetic+magnetic,volume*weight)
            M.pullback_kernel!(tape)
        end
    end
    nothing
end

function d_comparison(baseline,controlled)
    growth = controlled.mode_growth
    improvement = controlled.core_retention-baseline.core_retention
    recovered = improvement/max(1-baseline.core_retention,eps())
    suppression = baseline.mode_growth/max(growth,eps())
    (;uncontrolled_growth=baseline.mode_growth,controlled_growth=growth,suppression,
        uncontrolled_core_retention=baseline.core_retention,core_retention=controlled.core_retention,
        core_improvement=improvement,recovered_core_deficit=recovered,
        core_mass_retention=controlled.final_metrics.core_mass_kg/controlled.initial_metrics.core_mass_kg,
        passed=suppression >= 1.5 && recovered >= 0.10)
end

relative_difference(a,b) = abs(a-b)/max(abs(a),abs(b),eps())

function holdout_trajectory(work::F) where {F}
    try
        (;completed=true,trajectory=work())
    catch err
        err isa DomainError || rethrow()
        (;completed=false,reason=err.msg,physical_context=err.val)
    end
end

function benchmark_c_case(;cells=(6,6,12))
    radius,half_length,density,temperature = 1.75,1.9,1.65e-7,1.8e6
    sound_speed = sqrt(M.γ*1.8k_B*temperature/m_i)
    transport = MHDPhysics(η_min=7e-8,η_max=3e-6,viscosity=0.005,
        conductivity_e=0.015,conductivity_i=0.004,exchange=true,bremsstrahlung=true)
    wall = ThermalWall(temperature=3e5,electron_transfer=0.12,ion_transfer=0.06)
    region = L5Alpha.CylinderRegion(radius,half_length)
    limits = L5Alpha.GeometryLimits(region;clearance=0.06,min_gap=0.04,min_bend_radius=0.14,
        max_total_length=38.0,max_energy=3e8,max_force=3e7)
    (; kind=:C,cells,rmin=0.0,radius,half_length,density,temperature,periodic_z=false,
       duration=1.15radius/sound_speed,steps=64,transport,wall,region,limits,
       core_radius=0.48radius,core_half_length=0.55half_length,seed_beta=0.075)
end

function initialize_finite_beta(case,g)
    s = MHDState(g)
    M.initialize_fluid!(s,g,(r,z,φ) -> begin
        envelope = exp(-(r/(0.52case.radius))^2-(z/(0.68case.half_length))^2)
        ρ = case.density*(0.28+0.72envelope)
        T = case.temperature*(0.38+0.62envelope)
        (ρ,(0.0,0.0,0.0),T,0.8T)
    end)
end

function benchmark_c_start(case,seed)
    rng = MersenneTwister(seed)
    layout = L5Alpha.FourierLayout(3,16,2)
    certificate = L5Alpha.GeometryCertificate(layout)
    g = benchmark_grid(case)
    initial = initialize_finite_beta(case,g)
    core = core_weights(case,g)
    indices = [last(L5Alpha.geom_indices(layout,j))-1 for j in 1:layout.coil_count]
    for _ in 1:24
        x = planar_seed(layout,rng,case)
        wires = L5Alpha.windings(layout,x)
        native_radial_clearance(case,wires) === nothing && continue
        b = project_background(L5Alpha.prepare_field(wires),g)
        beta = confinement_metrics(initial,b,g,core).core_beta
        x[indices] .*= sqrt(beta/case.seed_beta)
        audit = L5Alpha.manufacture(layout,x,case.limits;gradients=false,certificate)
        audit.feasible && return (;layout,certificate,parameters=x,seed)
    end
    throw(ArgumentError("no feasible planar start within the declared seed budget"))
end

c_sustain_steps(steps) = filter(j -> j % max(1,steps÷8) == 0 && j >= 3steps/4,1:steps)

function c_trajectory(case,layout,x;refinement=1,η_scale=1.0)
    g = benchmark_grid(case,refinement)
    initial = initialize_finite_beta(case,g)
    wires = L5Alpha.windings(layout,x)
    field = L5Alpha.prepare_field(wires)
    background = project_background(field,g)
    core = core_weights(case,g)
    p = benchmark_physics(case,η_scale,1.0)
    steps = case.steps*refinement
    m = TrajectoryModel3D(g,p,case.wall,ZeroDrive(),case.duration/steps)
    w = MHD3DWorkspace(g,background)
    s = M.copy_state!(MHDState(g),initial)
    initial_metrics = confinement_metrics(initial,background,g,core)
    l = TwoFluidLedger()
    support = Float64[]
    sustain_steps = c_sustain_steps(steps)
    for j in 1:steps
        l += step!(s,w,g,p,case.wall,m.drive,(j-1)*m.dt,m.dt)
        if j in sustain_steps
            push!(support,confinement_metrics(s,background,g,core).core_heat_J)
        end
    end
    metrics = confinement_metrics(s,background,g,core)
    (;initial,final=s,ledger=l,model=m,background,core,steps,wires,field,initial_metrics,
        metrics=(;metrics...,sustained_heat_J=sum(support)/length(support)))
end

function core_measurement_vjp!(state_bar,background_bar,s,background,g,core,heat_seed,magnetic_seed)
    tape = M.KernelTape(g.cells[3])
    active = M.mark_state!(tape,s,state_bar)
    active_background = M.mark_faces!(tape,background,background_bar)
    @inbounds for index in CartesianIndices(g.cells)
        V = core[index]
        iszero(V) && continue
        i,j,k = Tuple(index)
        q = M.primitive_at(active,g,i,j,k)
        B = biot_add(q.b,M.cell_field(active_background,g,i,j,k))
        M.seed_kernel!(q.ee+q.ei,V*heat_seed)
        M.seed_kernel!(M.norm2(B)/(2μ₀),V*magnetic_seed)
        M.pullback_kernel!(tape)
    end
    nothing
end

function c_loss(m,l,reference,tradeoff)
    -0.35m.core_heat_J/reference.core_heat_J-0.65m.sustained_heat_J/reference.sustained_heat_J-
        tradeoff*m.core_beta/reference.core_beta+
        0.1*l.exchange.wall_heat/reference.core_heat_J
end

function c_objective(run,reference,tradeoff,background_bar)
    function seed!(bar,final,ledger,g)
        m = confinement_metrics(final,run.background,g,run.core)
        sustain_seed = -0.65/(reference.sustained_heat_J*length(c_sustain_steps(run.steps)))
        thermal = -0.35/reference.core_heat_J+sustain_seed-tradeoff*γ_minus_one/(reference.core_beta*m.core_magnetic_J)
        magnetic = tradeoff*m.core_beta/(reference.core_beta*m.core_magnetic_J)
        core_measurement_vjp!(bar,background_bar,final,run.background,g,run.core,thermal,magnetic)
        seeds = MHDLedger(0.0,0.0,0.0,0.0,0.0,0.1/reference.core_heat_J,0.0,0.0,0.0,0.0,0.0,0.0)
        c_loss((;m...,run.metrics.sustained_heat_J),ledger,reference,tradeoff),
            TwoFluidLedger(seeds,(0.0,0.0,0.0),0.0,0.0,0.0,0.0)
    end
end

function c_coil_gradient(run,layout,reference,tradeoff)
    g = run.model.grid
    direct = FaceFluxes(g)
    objective! = c_objective(run,reference,tradeoff,direct)
    steps = c_sustain_steps(run.steps)
    weight = -0.65/(reference.sustained_heat_J*length(steps))
    function snapshot!(bar,s,_,grid)
        core_measurement_vjp!(bar,direct,s,run.background,grid,run.core,weight,0.0)
    end
    snapshots = M.SnapshotSeeds(collect(steps[1:end-1]),snapshot!)
    r = trajectory_adjoint(run.initial,run.model,run.background,run.steps,objective!;snapshot_seeds=snapshots)
    @inbounds for (a,b) in zip(face_arrays(direct),face_arrays(r.background_gradient)), j in eachindex(a)
        a[j] += b[j]
    end
    background_vjp(layout,run.field,g,direct)
end

function c_parameter_scale(case,start)
    scale = fill(0.33case.radius,length(start.parameters))
    for j in 1:start.layout.coil_count
        indices = L5Alpha.geom_indices(start.layout,j)
        scale[indices[end-1]] = 0.33abs(start.parameters[indices[end-1]])
        scale[indices[end]] = 0.0
    end
    scale
end

function shared_projected_search(x,project,evaluate,iterations;adjust_direction=(x,d)->d)
    measurement = evaluate(x,false).measurement
    values = [evaluate(x,false,measurement).value]
    steps,changes = Vector{Float64}[],Vector{Float64}[]
    previous = nothing
    for _ in 1:iterations
        current = evaluate(x,true,measurement)
        g = current.gradient
        if previous !== nothing
            s,y = x-previous.x,g-previous.gradient
            if dot(s,y) > 1e-10norm(s)*norm(y)
                push!(steps,s)
                push!(changes,y)
            end
        end
        steepest = -g*(0.8/max(norm(g,Inf),eps(Float64)))
        direction = isempty(steps) ? steepest : M.lbfgs_direction(g,steps,changes)
        direction *= min(1.0,0.8/max(norm(direction,Inf),eps(Float64)))
        direction = adjust_direction(x,direction)
        line = M.projected_line_search(x,direction,project,evaluate,current.value,g)
        if line === nothing && !isempty(steps)
            empty!(steps)
            empty!(changes)
            line = M.projected_line_search(x,adjust_direction(x,steepest),project,evaluate,current.value,g)
        end
        line === nothing && break
        previous = (;x,gradient=g)
        x,measurement = line
        push!(values,evaluate(x,false,measurement).value)
    end
    (;coefficients=x,measurement,trace=values)
end

function optimize_c(case,start;iterations=4,tradeoff=0.05)
    layout,x = start.layout,start.parameters
    initial = c_trajectory(case,layout,x)
    reference = initial.metrics
    scale = c_parameter_scale(case,start)
    function evaluate(y,need_gradient,measurement=nothing)
        parameters = x+scale.*y
        audit = L5Alpha.manufacture(layout,parameters,case.limits;gradients=false,certificate=start.certificate)
        audit.feasible || return nothing
        native_radial_clearance(case,L5Alpha.windings(layout,parameters)) === nothing && return nothing
        measured = if measurement !== nothing
            measurement
        elseif all(iszero,y)
            initial
        else
            try
                c_trajectory(case,layout,parameters)
            catch err
                err isa DomainError || rethrow()
                return nothing
            end
        end
        value = c_loss(measured.metrics,measured.ledger,reference,tradeoff)
        need_gradient || return (;value,measurement=measured)
        gradient = scale.*c_coil_gradient(measured,layout,reference,tradeoff)
        (; value,gradient,measurement=measured)
    end
    project = y -> clamp.(y,-1.0,1.0)
    adjust_direction = (y,d) -> tangent_coil_direction(case,start,scale,y,d,project)
    result = shared_projected_search(zeros(length(x)),project,evaluate,iterations;adjust_direction)
    parameters = x+scale.*result.coefficients
    (;start,parameters,initial,final=result.measurement,trace=result.trace,tradeoff,iterations)
end

function c_comparison(baseline,controlled)
    a,b = baseline.metrics,controlled.metrics
    thermal = b.sustained_heat_J/a.sustained_heat_J
    beta = b.core_beta/a.core_beta
    b1 = b.perturbation_to_background
    (;sustained_gain=thermal,beta_gain=beta,terminal_heat_gain=b.core_heat_J/a.core_heat_J,
        induced_to_vacuum_ratio=b1,initial=baseline.initial_metrics,baseline=a,controlled=b,
        passed=thermal >= 1.02 && beta >= 1.05 && b1 >= 1e-3)
end

function c_qualify(case,trial)
    layout,x,y = trial.start.layout,trial.start.parameters,trial.parameters
    coarse = c_comparison(trial.initial,trial.final)
    geometry = L5Alpha.manufacture(layout,y,case.limits;gradients=false,certificate=trial.start.certificate)
    engineering = engineering_3d(case,trial.final.wires)
    planar_m = L5Alpha.nonplanarity(trial.initial.wires)
    optimized_m = L5Alpha.nonplanarity(trial.final.wires)
    shape = (;planar_m,optimized_m,passed=planar_m < 1e-12 && optimized_m >= 1e-3)
    variants = ((2,1.0,x),(2,1.0,y),(1,0.5,x),(1,0.5,y))
    forward = Vector{NamedTuple}(undef,length(variants))
    Threads.@threads for i in eachindex(variants)
        refinement,η_scale,parameters = variants[i]
        forward[i] = holdout_trajectory(() -> c_trajectory(case,layout,parameters;refinement,η_scale))
    end
    geometry_record = (;geometry.names,geometry.margins,geometry.feasible)
    if !all(row -> row.completed,forward)
        failures = [merge((;variant=i),row) for (i,row) in enumerate(forward) if !row.completed]
        return (;trial,coarse,engineering,shape,geometry=geometry_record,failures,
            fine=nothing,half=nothing,boris=nothing,error=nothing,sensitivity=nothing,front=nothing,passed=false)
    end
    baseline,refined,half_baseline,half_controlled = map(r -> r.trajectory,forward)
    fine = c_comparison(baseline,refined)
    half = c_comparison(half_baseline,half_controlled)
    error = max(relative_difference(coarse.controlled.core_heat_J,fine.controlled.core_heat_J),
        relative_difference(coarse.controlled.core_beta,fine.controlled.core_beta))
    sensitivity = max(relative_difference(coarse.controlled.core_heat_J,half.controlled.core_heat_J),
        relative_difference(coarse.controlled.core_beta,half.controlled.core_beta))
    boris = boris_finite_beta(case,refined)
    margin = engineering.audit["worst_normalized_engineering_margin"]
    front = margin isa Real ? [coarse.controlled.core_heat_J,coarse.controlled.core_beta,
        boris.finite_beta["fine"]["retention_fraction"],margin,error] : nothing
    passed = geometry.feasible && shape.passed && engineering.passed && front !== nothing &&
        all(r -> r.passed,(coarse,fine,half)) && boris.passed && error < 0.30 && sensitivity < 0.15
    (;trial,coarse,fine,half,refined,fine_baseline=baseline,boris,engineering,shape,
        geometry=geometry_record,failures=NamedTuple[],error,sensitivity,front,passed)
end

function c_summary(r)
    t = r.trial
    (;seed=t.start.seed,t.tradeoff,t.iterations,t.start.parameters,optimized_parameters=t.parameters,
        loss_trace=t.trace,r.coarse,r.fine,eta_half=r.half,r.shape,r.geometry,r.engineering,
        r.boris,refinement_difference=r.error,eta_half_difference=r.sensitivity,r.failures,r.front,r.passed)
end

function run_benchmark_c(case)
    options = ((89,0.01,5),(131,0.022,5),(233,0.047,5))
    rows = Vector{NamedTuple}(undef,length(options))
    Threads.@threads for j in eachindex(options)
        seed,tradeoff,iterations = options[j]
        start = benchmark_c_start(case,seed)
        rows[j] = c_qualify(case,optimize_c(case,start;tradeoff,iterations))
    end
    qualified = findall(r -> r.passed,rows)
    front = qualified[M.pareto_indices([rows[j].front for j in qualified],[1,1,1,1,-1])]
    representative = isempty(front) ? nothing : rows[front[argmax([rows[j].fine.sustained_gain for j in front])]]
    (;passed=!isempty(front),rows,front,representative)
end
