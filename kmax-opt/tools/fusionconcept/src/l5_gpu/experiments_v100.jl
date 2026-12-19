const V100_FORWARD_GRIDS = ((16,16,12),(32,32,24),(64,64,32),(128,128,64))
const FORWARD_FIELD_NAMES = ("mass","radial_momentum","axial_momentum","angular_momentum",
    "energy","ion_energy","radial_flux","axial_flux","azimuthal_flux")
const FORWARD_RELATIVE_LIMIT = 1e-12
const FORWARD_REFERENCE_CUTOFF = 1e-2

function forward_field_error(name, reference, observed)
    axes(reference) == axes(observed) || throw(DimensionMismatch("forward field shapes differ"))
    all(isfinite,reference) && all(isfinite,observed) || error("Nonfinite forward field: $name")
    peak = max(maximum(abs,reference),maximum(abs,observed))
    cutoff = FORWARD_REFERENCE_CUTOFF*peak
    absolute,pointwise,significant = 0.0,0.0,0.0
    worst = first(CartesianIndices(reference))
    significant_count = 0
    for idx in CartesianIndices(reference)
        ref,obs = reference[idx],observed[idx]
        delta = abs(ref-obs)
        absolute = max(absolute,delta)
        raw = iszero(delta) ? 0.0 : iszero(ref) ? Inf : delta/abs(ref)
        if raw > pointwise
            pointwise = raw
            worst = idx
        end
        if abs(ref) >= cutoff
            significant = max(significant,raw)
            significant_count += 1
        end
    end
    (; field=name,field_peak=peak,linf=absolute/max(peak,eps(Float64)),absolute_max=absolute,
       raw_pointwise_max=pointwise,significant_pointwise_max=significant,
       significant_count,raw_worst_index=collect(Tuple(worst)),
       raw_worst_cpu=reference[worst],raw_worst_gpu=observed[worst])
end

function forward_error_metrics(reference,observed)
    fields = map(forward_field_error,FORWARD_FIELD_NAMES,MHD.state_arrays(reference),MHD.state_arrays(observed))
    linf = maximum(f -> f.linf, fields)
    significant = maximum(f -> f.significant_pointwise_max, fields)
    worst = fields[argmax(map(f -> f.raw_pointwise_max, fields))]
    (; fields,linf,significant_pointwise_max=significant,raw_pointwise_max=worst.raw_pointwise_max,
       raw_worst_field=worst.field,raw_worst_index=worst.raw_worst_index,
       raw_worst_cpu=worst.raw_worst_cpu,raw_worst_gpu=worst.raw_worst_gpu,
       passed=linf < FORWARD_RELATIVE_LIMIT && significant < FORWARD_RELATIVE_LIMIT)
end

function gpu_trajectory(initial, grid, background, p, wall, drive, steps, dt; measure_wall=false)
    w = GPUForwardWorkspace(grid,background;measure_wall)
    s = upload_state(initial)
    control = upload_drive(drive)
    ledger = CPU3D.TwoFluidLedger()
    for step in 0:steps-1
        ledger += step_gpu!(s,w,p,wall,control,step*dt,dt)
    end
    download_state(s),ledger
end

mutable struct V100MemorySample{D}
    device::D
    peak::Threads.Atomic{Int}
    active::Threads.Atomic{Bool}
end

function observe_memory!(sampler)
    info = get(CUDA.NVML.compute_processes(sampler.device),getpid(),nothing)
    if info !== nothing && info.used_gpu_memory !== missing
        Threads.atomic_max!(sampler.peak, info.used_gpu_memory)
    end
    return nothing
end

function memory_sampler()
    dev = CUDA.NVML.Device(CUDA.uuid(CUDA.device()))
    sampler = V100MemorySample(dev,Threads.Atomic{Int}(0),Threads.Atomic{Bool}(true))
    observe_memory!(sampler)
    task = Threads.@spawn begin
        while sampler.active[]
            observe_memory!(sampler)
            sleep(0.005)
        end
    end
    sampler,task
end

function run_gpu_benchmark(f,samples)
    CUDA.synchronize()
    sampler,task = memory_sampler()
    local state, ms, dt
    try
        w = GPUForwardWorkspace(f.grid,f.background)
        s = upload_state(f.initial)
        drive = upload_drive(f.drive)
        ideal,nonideal = step_rates_gpu(w,s,f.physics,f.wall)
        # Keep the nominal substep schedule comparable across resolutions.
        # Both backends receive the same measured-CFL timestep.
        dt = min(f.dt,0.8*0.35/ideal,0.8*0.30/nonideal)
        step_gpu!(s,w,f.physics,f.wall,drive,0.0,dt)
        CUDA.synchronize()
        observe_memory!(sampler)
        ms = Vector{Float64}(undef,samples)
        for j in eachindex(ms)
            start = time_ns()
            step_gpu!(s,w,f.physics,f.wall,drive,j*dt,dt)
            CUDA.synchronize()
            ms[j] = (time_ns()-start)*1e-6
            observe_memory!(sampler)
        end
        state = download_state(s)
    finally
        sampler.active[] = false
        fetch(task)
    end
    sampler.peak[] > 0 || error("NVML did not resolve this GPU process")
    (;state,ms,dt,peak_bytes=sampler.peak[])
end

function advance_cpu_replicas!(states,work,f,start_step,steps)
    Threads.@threads :static for a in eachindex(states)
        for j in start_step:start_step+steps-1
            CPU3D.step!(states[a],work[a],f.grid,f.physics,f.wall,f.drive,j*f.dt,f.dt)
        end
    end
    return nothing
end

function run_cpu_benchmark(f,samples)
    threads = Threads.nthreads()
    threads > 1 || error("CPU throughput calibration requires multiple LSF CPU slots")
    states = [MHD.copy_state!(MHD.MHDState(f.grid),f.initial) for _ in 1:threads]
    work = [CPU3D.MHD3DWorkspace(f.grid,f.background) for _ in 1:threads]
    println("benchmark_cpu_warmup_threads=$threads")
    flush(stdout)
    advance_cpu_replicas!(states,work,f,0,1)
    ms = Vector{Float64}(undef,samples)
    for j in eachindex(ms)
        start = time_ns()
        CPU3D.step!(states[1],work[1],f.grid,f.physics,f.wall,f.drive,j*f.dt,f.dt)
        ms[j] = (time_ns()-start)*1e-6
    end
    state = states[1]
    MHD.copy_state!(state,f.initial)
    CPU3D.step!(state,work[1],f.grid,f.physics,f.wall,f.drive,0.0,f.dt)
    println("benchmark_cpu_parallel_start=true")
    flush(stdout)
    start = time_ns()
    cpu_start = ccall(:clock,Clong,())
    advance_cpu_replicas!(states,work,f,1,samples)
    parallel_cpu_seconds = (ccall(:clock,Clong,())-cpu_start)*1e-6
    parallel_total_ms = (time_ns()-start)*1e-6
    (;state,ms,parallel_ms=parallel_total_ms/(samples*threads),parallel_total_ms,
      parallel_cpu_seconds,threads)
end

function cpu_affinity_count()
    for line in eachline("/proc/self/status")
        startswith(line,"Cpus_allowed_list:") || continue
        ranges = split(strip(last(split(line,':';limit=2))),',')
        return sum(ranges) do range
            bounds = parse.(Int,split(range,'-'))
            last(bounds)-first(bounds)+1
        end
    end
    error("could not read the benchmark CPU affinity")
end

"""Measure equally configured CPU and V100 trajectories after an untimed warmup."""
function benchmark_forward_v100(f;samples=3)
    f.grid.cells in V100_FORWARD_GRIDS || throw(ArgumentError("unsupported calibration grid"))
    isodd(samples) && samples >= 3 || throw(ArgumentError("use an odd sample count of at least three"))
    println("benchmark_gpu_start=true cells=$(f.grid.cells)")
    flush(stdout)
    gpu = run_gpu_benchmark(f,samples)
    gpu_ms = sort!(copy(gpu.ms))[cld(samples,2)]
    println("benchmark_gpu_median_ms=$gpu_ms nvml_peak_bytes=$(gpu.peak_bytes)")
    flush(stdout)
    allowed_cores = cpu_affinity_count()
    allowed_cores >= Threads.nthreads() || error("CPU affinity is smaller than the replica count")
    cpu = run_cpu_benchmark(merge(f,(;dt=gpu.dt)),samples)
    cpu_ms = sort!(copy(cpu.ms))[cld(samples,2)]
    metrics = forward_error_metrics(cpu.state,gpu.state)
    metrics.passed || error("calibration final states disagree: L∞=$(metrics.linf), significant pointwise=$(metrics.significant_pointwise_max)")
    (;cells=f.grid.cells,steps=samples,dt_s=gpu.dt,cpu_threads=cpu.threads,
      cpu_affinity_logical_cores=allowed_cores,cpu_parallel_process_seconds=cpu.parallel_cpu_seconds,
      gpu_median_ms=gpu_ms,cpu_single_thread_median_ms=cpu_ms,
      cpu_parallel_ms_per_step=cpu.parallel_ms,cpu_parallel_total_ms=cpu.parallel_total_ms,
      timing_contract="warmed_same_path_cpu_replicas_cfl_v2",
      speedup_vs_one_cpu_core=cpu_ms/gpu_ms,
      speedup_vs_parallel_cpu_throughput=cpu.parallel_ms/gpu_ms,
      peak_gpu_process_bytes=gpu.peak_bytes,relative_final_state_error=metrics.linf,
      significant_pointwise_max=metrics.significant_pointwise_max,
      raw_pointwise_max=metrics.raw_pointwise_max,raw_worst_field=metrics.raw_worst_field,
      raw_worst_index=metrics.raw_worst_index,raw_worst_cpu=metrics.raw_worst_cpu,
      raw_worst_gpu=metrics.raw_worst_gpu)
end

const DISCOVERY_CELLS = (20,16,24)

@inline function segment_potential_sum(segments,point)
    alpha = CPU3D.L5Alpha
    value = (0.0,0.0,0.0)
    @inbounds for s in segments
        q = alpha.biot_sub(point,s.origin)
        transverse = alpha.biot_cross(s.axis,q)
        p0 = MHD.dot3(s.axis,q)
        p1 = p0-s.length
        radius = hypot(sqrt(MHD.norm2(transverse)),s.radius)
        length_integral = alpha.segment_line(p0,p1,radius,hypot(p0,radius)+hypot(p1,radius),s.length)
        value = CPU3D.biot_add(value,CPU3D.biot_scale(s.factor*length_integral,s.axis))
    end
    return value
end

@inline coil_potential_v100(segments,point,::Nothing) = segment_potential_sum(segments,point)

@inline function coil_potential_v100(segments,point,periodic)
    value = (0.0,0.0,0.0)
    for image in (-periodic.image_pairs-1):periodic.image_pairs
        position,weight = CPU3D.periodic_coil_image(periodic,point,image)
        iszero(weight) && continue
        value = CPU3D.biot_add(value,CPU3D.biot_scale(weight,segment_potential_sum(segments,position)))
    end
    return value
end

function coil_potential_edge_kernel!(out,segments,periodic,g,dir)
    index = gpu_linear_index()
    if index <= length(out)
        i,j,k = gpu_index3(out,index)
        integral = 0.0
        @inbounds for n in 1:3
            point,tangent = CPU3D.edge_path(g,i,j,k,CPU3D.EDGE_GAUSS[n],dir)
            potential = coil_potential_v100(segments,point,periodic)
            integral -= CPU3D.EDGE_WEIGHTS[n]*MHD.dot3(potential,tangent)
        end
        @inbounds out[index] = integral
    end
    return nothing
end

function project_coil_v100(g,prepared,periodic=nothing)
    grid = GPUGrid(g)
    segments = CuArray(prepared.segments)
    edges = GPUEdgeVoltages(grid)
    field = GPUFaceFluxes(grid)
    for (d,array) in enumerate(MHD.edge_arrays(edges))
        launch_points!(coil_potential_edge_kernel!,length(array),array,segments,periodic,grid,Val(d))
    end
    periodic === nothing || periodic_edges_gpu!(edges,grid)
    faraday_gpu!(field,edges,grid)
    return MHD.FaceFluxes(map(Array,MHD.face_arrays(field))...)
end

function project_coil_v100(g,prepared::CPU3D.PeriodicCoilField3D)
    periodic = (;prepared.zmin,prepared.period,prepared.image_pairs)
    return project_coil_v100(g,prepared.winding,periodic)
end

function benchmark_d_trajectory_v100(case;refinement=1,η_scale=1.0,hall=1.0,wires=nothing,
        drive=CPU3D.ZeroDrive(),perturbed=true,trace_intermediate=true,record_for_adjoint=false)
    g = CPU3D.benchmark_grid(case,refinement)
    initial = CPU3D.initialize_pinch(case,g;perturbed)
    field = wires === nothing ? nothing : CPU3D.PeriodicCoilField3D(wires,g)
    background = field === nothing ? MHD.FaceFluxes(g) : project_coil_v100(g,field)
    core = CPU3D.core_weights(case,g)
    p = CPU3D.benchmark_physics(case,η_scale,hall)
    steps = case.steps*refinement
    bound_drive = CPU3D.bind_wall_drive(drive,g)
    model = CPU3D.TrajectoryModel3D(g,p,case.wall,bound_drive,case.duration/steps)
    device_drive = upload_drive(bound_drive)
    w = GPUForwardWorkspace(g,background;measure_wall=wires !== nothing || device_drive isa GPUWallFeedback)
    s = upload_state(initial)
    first = CPU3D.confinement_metrics(initial,background,g,core)
    trace = [(time_s=0.0,mode=CPU3D.nonaxisymmetric_energy(initial,g),core_heat_J=first.core_heat_J)]
    ledger = CPU3D.TwoFluidLedger()
    peak_wall_field = first.wall_field_T
    final,metrics = initial,first
    observation_interval = max(1, steps÷12)
    max_ideal_substeps,max_nonideal_substeps = 0,0
    subdivisions = record_for_adjoint ? Vector{NTuple{2,Int}}(undef,steps) : nothing
    checkpoints = record_for_adjoint ? GPUForwardCheckpoints(w.grid,steps) : nothing
    for j in 1:steps
        time = (j-1)*model.dt
        checkpoints === nothing || record_forward_checkpoint!(checkpoints,s,j-1)
        try
            part,nh,nd = prepare_gpu_step!(w,s,p,case.wall,device_drive,time,model.dt)
            copy_gpu_state!(s,w.working)
            ledger += part
            max_ideal_substeps = max(max_ideal_substeps,nh)
            max_nonideal_substeps = max(max_nonideal_substeps,nd)
            subdivisions === nothing || (subdivisions[j] = (nh,nd))
        catch err
            err isa DomainError || rethrow()
            throw(DomainError((;step=j,time_s=time,cell_failure=err.val,last_observation=trace[end]),err.msg))
        end
        if j == steps || (trace_intermediate && j % observation_interval == 0)
            final = download_state(s)
            metrics = CPU3D.confinement_metrics(final,background,g,core)
            peak_wall_field = max(peak_wall_field,metrics.wall_field_T)
            push!(trace,(time_s=j*model.dt,mode=CPU3D.nonaxisymmetric_energy(final,g),
                core_heat_J=metrics.core_heat_J))
        end
    end
    accepted_forward = subdivisions === nothing ? nothing : (;final=s,ledger,subdivisions,checkpoints)
    return (;model,initial,final,background,ledger,core,trace,initial_metrics=first,final_metrics=metrics,
        wires,field,refinement,case.density,peak_wall_field_T=max(peak_wall_field,ledger.peak_radial_wall_T),steps,
        max_ideal_substeps,max_nonideal_substeps,accepted_forward,
        core_retention=metrics.core_heat_J/first.core_heat_J,mode_growth=trace[end].mode.total/trace[1].mode.total)
end

function benchmark_d_case_v100()
    base = CPU3D.benchmark_d_case(;cells=DISCOVERY_CELLS)
    density = 2base.density
    alfven_time = base.pinch_radius*sqrt(MHD.μ₀*density)/base.peak_field
    # Both grids exhibit nonlinear growth and core heat loss by eight Alfvén
    # times. Keep the original macro-step spacing and end the experiment there.
    return merge(base,(;density,alfven_time,duration=8alfven_time,steps=80))
end

function benchmark_d1_v100(;case=benchmark_d_case_v100())
    all(case.cells .>= DISCOVERY_CELLS) || throw(ArgumentError("D1 requires the specified three-dimensional mesh"))
    coarse,fine = d1_runs_v100(case)
    return (;passed=coarse.result.passed && fine.result.passed,coarse=coarse.result,refined=fine.result,
        minimum_mode_growth=10.0,initial_density_kg_m3=case.density,
        physical_window_s=case.duration,full_physics_verified_net_gain=false)
end

function d1_runs_v100(case)
    return map((1,2)) do refinement
        start = time_ns()
        run = benchmark_d_trajectory_v100(case;refinement)
        result = CPU3D.d1_result(run)
        balance = CPU3D.audit_3d_trajectory(run)
        report = (;result...,balance,elapsed_seconds=(time_ns()-start)*1e-9,
            run.max_ideal_substeps,run.max_nonideal_substeps,
            initial_total_energy_J=MHD.inventory(run.initial,run.model.grid).total[4],
            passed=result.passed && result.growth >= 10 && balance.passed)
        println("D1 cells=$(report.cells) growth=$(report.growth) heat_retention=$(report.core_retention) balance=$(balance.max_relative_error) max_nd=$(run.max_nonideal_substeps)")
        flush(stdout)
        (;run,result=report)
    end
end

function mode_ring_kernel!(rings,s,g)
    index = gpu_linear_index()
    nr,nz,nφ = g.cells
    if index <= nr*nz
        i,j = mod1(index,nr),(index-1)÷nr+1
        zero_vector = (0.0,0.0,0.0)
        sum_v,sum_b,sum_m = zero_vector,zero_vector,zero_vector
        density = 0.0
        @inbounds for k in 1:nφ
            q = MHD.primitive_at(s,g,i,j,k)
            sum_v = CPU3D.biot_add(sum_v,q.v)
            sum_b = CPU3D.biot_add(sum_b,q.b)
            sum_m = CPU3D.biot_add(sum_m,CPU3D.biot_scale(q.ρ,q.v))
            density += q.ρ
        end
        @inbounds for component in 1:3
            v = sum_v[component]/nφ
            rings[component][index] = v
            rings[component+3][index] = sum_b[component]/nφ
            rings[component+6][index] = (sum_m[component]-density*v)/nφ
        end
    end
    return nothing
end

@inline function mode_deviations(q,rings,i,j)
    @inbounds begin
        dv = ntuple(a -> q.v[a]-rings[a][i,j,1],Val(3))
        db = ntuple(a -> q.b[a]-rings[a+3][i,j,1],Val(3))
    end
    return dv,db
end

function mode_heat_kernel!(modes,heat,s,rings,core,g)
    index = gpu_linear_index()
    if index <= length(heat)
        i,j,k = gpu_index3(heat,index)
        @inbounds begin
            q = MHD.primitive_at(s,g,i,j,k)
            dv,db = mode_deviations(q,rings,i,j)
            modes[index] = g.volume[i]*(q.ρ*MHD.norm2(dv)/2+MHD.norm2(db)/(2MHD.μ₀))
            heat[index] = core[index]*(q.ee+q.ei)
        end
    end
    return nothing
end

@inline function d_terminal_pullback(marked,weights,g,i,j,k,mode)
    @inbounds begin
        q = MHD.primitive_at(marked,g,i,j,k,mode)
        dv,db = mode_deviations(q,weights.rings,i,j)
        correction = ntuple(a -> weights.rings[a+6][i,j,1],Val(3))
        energy = q.ρ*MHD.norm2(dv)/2 - MHD.dot3(q.v,correction) + MHD.norm2(db)/(2MHD.μ₀)
        return g.volume[i]*weights.mode*component_derivative(energy)+
            weights.core[i,j,k]*weights.heat*component_derivative(q.ee+q.ei)
    end
end

function d_terminal_objective(core,reference,heat_weight)
    nr,nz,_ = size(core)
    rings = ntuple(_ -> CUDA.zeros(Float64,nr,nz,1),Val(9))
    modes,heat = CUDA.zeros(Float64,size(core)),CUDA.zeros(Float64,size(core))
    core_weights = CuArray(core)
    function objective!(bar,s,_,g)
        launch_points!(mode_ring_kernel!,nr*nz,rings,s,g)
        launch_points!(mode_heat_kernel!,length(core_weights),modes,heat,s,rings,core_weights,g)
        m,e = sum(modes),sum(heat)
        coefficients = (;rings,core=core_weights,mode=inv(reference.mode+m),heat=-heat_weight/reference.heat)
        for (channel,output) in enumerate(MHD.state_arrays(bar))
            launch_points!(state_local_transpose_kernel!,length(output),output,nothing,s,coefficients,g,
                Val(channel),Val(false),d_terminal_pullback)
        end
        return log1p(m/reference.mode)-heat_weight*e/reference.heat,CPU3D.TwoFluidLedger()
    end
    return objective!
end

function discovery_background_vjp(layout,field,g,flux_bar)
    Threads.nthreads() == 1 && return CPU3D.background_vjp(layout,field,g,flux_bar)
    voltage_bar = MHD.EdgeVoltages(g)
    CPU3D.faraday_transpose!(voltage_bar,flux_bar,g)
    field isa CPU3D.PeriodicCoilField3D && CPU3D.fold_periodic_cotangent!(voltage_bar,g)
    alpha = CPU3D.L5Alpha
    edges = MHD.edge_arrays(voltage_bar)
    buffers = [CPU3D.coil_gradient_buffer(field) for _ in eachindex(edges)]
    Threads.@threads for direction in eachindex(edges)
        CPU3D.potential_edges_vjp!(buffers[direction],edges[direction],field,g,Val(direction))
    end
    bars = first(buffers)
    for next in @view buffers[2:end]
        for (dest,src) in zip(bars.vertices,next.vertices)
            dest .+= src
        end
        bars.currents .+= next.currents
        bars.radii .+= next.radii
    end
    return alpha.winding_pullback(layout,bars.vertices,bars.currents,bars.radii)
end

function d_optimization_gradient(run,reference,heat_weight,layout)
    model = run.model
    work = GPUForwardWorkspace(model.grid,run.background;measure_wall=true)
    objective = d_terminal_objective(run.core,reference,heat_weight)
    slots = 2*ndigits(run.steps;base=2)
    replay = trajectory_adjoint_gpu(upload_state(run.initial),model,work,run.steps,objective;
        slots,accepted_forward=run.accepted_forward)
    face_bar = MHD.FaceFluxes(map(Array,MHD.face_arrays(replay.background_gradient))...)
    coil = discovery_background_vjp(layout,run.field,model.grid,face_bar)
    return coil,Array(replay.wall_gradient)
end

function optimize_d_v100(case,start,baseline,wall_heat_limit;heat_weight,energy_weight,iterations=2)
    alpha = CPU3D.L5Alpha
    layout,x = start.layout,start.parameters
    controls = prod(CPU3D.WALL_GAIN_SHAPE_3D)
    gain_scale = 1.8e3
    voltage_limit = 65.0
    gain_drive(a) = CPU3D.WallFeedback3D(reshape(gain_scale.*a,CPU3D.WALL_GAIN_SHAPE_3D),voltage_limit)
    reference = (;mode=baseline.trace[end].mode.total,heat=baseline.initial_metrics.core_heat_J)
    gradient_seconds = Float64[]
    coil_scale = fill(0.13case.radius,length(x))
    for coil in 1:layout.coil_count
        ids = alpha.geom_indices(layout,coil)
        coil_scale[ids[1:3]] .= 0.8case.radius
        coil_scale[ids[4:9]] .= 1.6case.radius
        coil_scale[ids[end-1]] = 2.2e6
        coil_scale[ids[end]] = 0.0
    end
    function evaluate(y,need_gradient,measurement=nothing)
        coefficients = x+coil_scale.*y[1:length(x)]
        gains = y[length(x)+1:end]
        geometry = alpha.manufacture(layout,coefficients,case.limits;
            gradients=need_gradient,certificate=start.certificate)
        geometry.feasible || return nothing
        measured = measurement
        if measured === nothing
            wires = alpha.windings(layout,coefficients)
            CPU3D.d_coil_clearances(case,wires,geometry.metrics.sagittas).passed || return nothing
            field = gain_drive(gains)
            evidence = CPU3D.holdout_trajectory(() -> benchmark_d_trajectory_v100(case;wires,drive=field,
                trace_intermediate=false,record_for_adjoint=true))
            evidence.completed || return nothing
            measured = evidence.trajectory
            println("D2 seed=$(start.seed) forward mode_J=$(measured.trace[end].mode.total) mode_growth=$(measured.mode_growth) core_retention=$(measured.core_retention) peak_wall_T=$(measured.peak_wall_field_T) wall_heat_J=$(measured.ledger.gross_radial_wall_heat_J)")
            flush(stdout)
        end
        all(>=(0),values(CPU3D.d_wall_margins(measured,wall_heat_limit))) || return nothing
        value = CPU3D.d_coil_loss(measured,reference,case,heat_weight,energy_weight,geometry)
        need_gradient || return (;value,measurement=measured)
        started = time_ns()
        coil,wall = d_optimization_gradient(measured,reference,heat_weight,layout)
        push!(gradient_seconds,(time_ns()-started)*1e-9)
        println("D2 seed=$(start.seed) gradient_seconds=$(last(gradient_seconds)) objective=$value")
        flush(stdout)
        energy_row = findfirst(==("energy"),geometry.names)
        gradient = vcat(coil_scale.*(coil-energy_weight*geometry.jacobian[energy_row,:]),gain_scale.*wall)
        return (;value,gradient,measurement=measured)
    end
    initial = zeros(length(x)+controls)
    initial_started = time_ns()
    original = evaluate(initial,false)
    original === nothing && throw(DomainError(start.seed,"D initial coil and wall constraints failed"))
    first_run = original.measurement
    println("D2 seed=$(start.seed) initial_forward_seconds=$((time_ns()-initial_started)*1e-9) max_nh=$(first_run.max_ideal_substeps) max_nd=$(first_run.max_nonideal_substeps)")
    flush(stdout)
    function evaluate_with_initial(y,need_gradient,measurement=nothing)
        cached = measurement === nothing && all(iszero,y) ? original.measurement : measurement
        return evaluate(y,need_gradient,cached)
    end
    project(y) = clamp.(y,-1.0,1.0)
    function respect_geometry(y,d)
        n = length(x)
        coil = CPU3D.tangent_coil_direction(case,start,coil_scale,y[1:n],d[1:n],project)
        return vcat(coil,d[n+1:end])
    end
    answer = CPU3D.shared_projected_search(initial,project,evaluate_with_initial,iterations;adjust_direction=respect_geometry)
    parameters = x+coil_scale.*answer.coefficients[1:length(x)]
    drive = gain_drive(answer.coefficients[length(x)+1:end])
    return (;start,parameters,drive,initial=original.measurement,run=answer.measurement,
        trace=answer.trace,gradient_seconds,heat_weight,energy_weight,iterations)
end

function benchmark_c_trajectory_v100(case,layout,parameters;refinement=1,η_scale=1.0,record_for_adjoint=false,winding_witness=nothing)
    g = CPU3D.benchmark_grid(case,refinement)
    initial = CPU3D.initialize_finite_beta(case,g)
    wires = winding_witness === nothing ? CPU3D.L5Alpha.windings(layout,parameters) :
        native_windings_v100(layout,parameters,winding_witness.paths,winding_witness.digest)
    field = CPU3D.L5Alpha.prepare_field(wires)
    background = project_coil_v100(g,field)
    core = CPU3D.core_weights(case,g)
    p = CPU3D.benchmark_physics(case,η_scale,1.0)
    steps = case.steps*refinement
    drive = CPU3D.ZeroDrive()
    model = CPU3D.TrajectoryModel3D(g,p,case.wall,drive,case.duration/steps)
    work = GPUForwardWorkspace(g,background)
    state = upload_state(initial)
    initial_metrics = CPU3D.confinement_metrics(initial,background,g,core)
    ledger = CPU3D.TwoFluidLedger()
    sustained = Float64[]
    end_windows = CPU3D.c_sustain_steps(steps)
    device_core = CuArray(core)
    heat = CUDA.zeros(Float64,size(device_core))
    magnetic = similar(heat)
    final,metrics = initial,initial_metrics
    subdivisions = record_for_adjoint ? Vector{NTuple{2,Int}}(undef,steps) : nothing
    checkpoints = record_for_adjoint ? GPUForwardCheckpoints(work.grid,steps) : nothing
    for j in 1:steps
        time = (j-1)*model.dt
        if subdivisions === nothing
            ledger += step_gpu!(state,work,p,case.wall,drive,time,model.dt)
        else
            record_forward_checkpoint!(checkpoints,state,j-1)
            part,nh,nd = prepare_gpu_step!(work,state,p,case.wall,drive,time,model.dt)
            copy_gpu_state!(state,work.working)
            ledger += part
            subdivisions[j] = (nh,nd)
        end
        if j == steps
            final = download_state(state)
            metrics = CPU3D.confinement_metrics(final,background,g,core)
            push!(sustained,metrics.core_heat_J)
        elseif j in end_windows
            launch_points!(c_core_kernel!,length(device_core),heat,magnetic,state,work.background_flux,
                device_core,work.grid)
            push!(sustained,sum(heat))
        end
    end
    length(sustained) == length(end_windows) && last(end_windows) == steps ||
        error("C trajectory did not sample its final thermal state")
    accepted_forward = subdivisions === nothing ? nothing : (;final=state,ledger,subdivisions,checkpoints)
    return (;initial,final,ledger,model,background,core,steps,wires,field,initial_metrics,accepted_forward,
        metrics=(;metrics...,sustained_heat_J=sum(sustained)/length(sustained)))
end

function c_core_kernel!(heat,magnetic,s,background,core,g)
    index = gpu_linear_index()
    if index <= length(core)
        i,j,k = gpu_index3(core,index)
        @inbounds begin
            q = MHD.primitive_at(s,g,i,j,k)
            b = CPU3D.biot_add(q.b,MHD.cell_field(background,g,i,j,k))
            heat[index] = core[index]*(q.ee+q.ei)
            magnetic[index] = core[index]*MHD.norm2(b)/(2MHD.μ₀)
        end
    end
    return nothing
end

@inline function c_core_pullback(marked,weights,g,i,j,k,mode)
    @inbounds begin
        q = MHD.primitive_at(marked,g,i,j,k,mode)
        value = weights.heat*component_derivative(q.ee+q.ei)
        if !iszero(weights.magnetic)
            b = CPU3D.biot_add(q.b,MHD.cell_field(weights.background,g,i,j,k))
            value += weights.magnetic*component_derivative(MHD.norm2(b)/(2MHD.μ₀))
        end
        return weights.core[i,j,k]*value
    end
end

function c_direct_background_kernel!(out,s,background,core,g,channel::Val{D},seed) where {D}
    index = gpu_linear_index()
    if index <= length(out)
        position = gpu_index3(out,index)
        marked = mark_faces_at(background,position,D)
        points,valid = incident_cells(g,position...,channel)
        value = 0.0
        @inbounds for a in 1:2
            if valid[a] && (a == 1 || !valid[1] || points[a] != points[1])
                i,j,k = points[a]
                q = MHD.primitive_at(s,g,i,j,k)
                b = CPU3D.biot_add(q.b,MHD.cell_field(marked,g,i,j,k))
                value += core[i,j,k]*component_derivative(MHD.norm2(b)/(2MHD.μ₀))
            end
        end
        @inbounds out[index] = seed*value
    end
    return nothing
end

function add_c_core_seed!(bar,s,g,core,background,heat,magnetic)
    weights = (;core,background=(;background.r,background.z,background.φ),heat,magnetic)
    for (channel,output) in enumerate(MHD.state_arrays(bar))
        launch_points!(state_local_transpose_kernel!,length(output),output,nothing,s,weights,g,
            Val(channel),Val(false),c_core_pullback)
    end
    return nothing
end

const C_CORE_FIELD_TARGET_T = 3.05
const C_REFERENCE_SEED = 401

function c_field_penalty(magnetic_J,minimum_magnetic_J)
    deficit = 1-magnetic_J/minimum_magnetic_J
    width = hypot(deficit,0.02)
    positive = (deficit+width)/2
    return 8positive^2,-8positive*(1+deficit/width)/minimum_magnetic_J
end

c_wall_weight(tradeoff) = 0.10+tradeoff
c_minimum_magnetic_J(run) = sum(run.core)*C_CORE_FIELD_TARGET_T^2/(2MHD.μ₀)

"""One-sided C² loss for the terminal beta ratio against the planar baseline endpoint."""
function c_beta_penalty(heat_J,magnetic_J,reference)
    ratio = (heat_J/reference.core_heat_J)*(reference.core_magnetic_J/magnetic_J)
    target,width,weight = 1.01,0.01,0.35
    deficit = target-ratio
    deficit <= 0 && return (0.0,0.0,0.0)
    if deficit >= width
        value = deficit-width/2
        slope = 1.0
    else
        t = deficit/width
        value = width*t^3*(1-t/2)
        slope = t^2*(3-2t)
    end
    beta_seed = -weight*slope
    heat_seed = beta_seed*(reference.core_magnetic_J/magnetic_J)/reference.core_heat_J
    magnetic_seed = -beta_seed*ratio/magnetic_J
    return weight*value,heat_seed,magnetic_seed
end

function c_loss(metrics,ledger,reference,tradeoff,minimum_magnetic_J,energy_fraction)
    penalty,_ = c_field_penalty(metrics.core_magnetic_J,minimum_magnetic_J)
    beta_penalty,_,_ = c_beta_penalty(metrics.core_heat_J,metrics.core_magnetic_J,reference)
    return -0.35metrics.core_heat_J/reference.core_heat_J-
        0.65metrics.sustained_heat_J/reference.sustained_heat_J+
        c_wall_weight(tradeoff)*ledger.exchange.wall_heat/reference.core_heat_J+
        tradeoff*energy_fraction+penalty+beta_penalty
end

function c_coil_gradient_v100(run,layout,reference,tradeoff,energy_fraction)
    model = run.model
    w = GPUForwardWorkspace(model.grid,run.background)
    core = CuArray(run.core)
    heat = CUDA.zeros(Float64,size(core))
    magnetic = CUDA.zeros(Float64,size(core))
    direct = GPUFaceFluxes(w.grid)
    steps = CPU3D.c_sustain_steps(run.steps)
    minimum_magnetic_J = c_minimum_magnetic_J(run)
    sustained_seed = -0.65/(reference.sustained_heat_J*length(steps))
    function objective!(bar,s,ledger,g)
        launch_points!(c_core_kernel!,length(core),heat,magnetic,s,w.background_flux,core,g)
        e,m = sum(heat),sum(magnetic)
        thermal_seed = -0.35/reference.core_heat_J+sustained_seed
        _,field_seed = c_field_penalty(m,minimum_magnetic_J)
        _,beta_heat_seed,beta_magnetic_seed = c_beta_penalty(e,m,reference)
        thermal_seed += beta_heat_seed
        magnetic_seed = field_seed+beta_magnetic_seed
        add_c_core_seed!(bar,s,g,core,w.background_flux,thermal_seed,magnetic_seed)
        for (d,array) in enumerate(MHD.face_arrays(direct))
            launch_points!(c_direct_background_kernel!,length(array),array,s,w.background_flux,core,g,
                Val(d),magnetic_seed)
        end
        l = MHD.MHDLedger(0.0,0.0,0.0,0.0,0.0,c_wall_weight(tradeoff)/reference.core_heat_J,
            0.0,0.0,0.0,0.0,0.0,0.0)
        metrics = (;core_heat_J=e,core_magnetic_J=m,run.metrics.sustained_heat_J)
        return c_loss(metrics,ledger,reference,tradeoff,minimum_magnetic_J,energy_fraction),
            CPU3D.TwoFluidLedger(l,(0.0,0.0,0.0),0.0,0.0,0.0,0.0)
    end
    function snapshot!(bar,s,_,g)
        add_c_core_seed!(bar,s,g,core,w.background_flux,sustained_seed,0.0)
        return nothing
    end
    snapshots = MHD.SnapshotSeeds(collect(steps[1:end-1]),snapshot!)
    slots = 2*ndigits(run.steps;base=2)
    replay = trajectory_adjoint_gpu(upload_state(run.initial),model,w,run.steps,objective!;
        slots,snapshot_seeds=snapshots,accepted_forward=run.accepted_forward)
    for (a,b) in zip(MHD.face_arrays(direct),MHD.face_arrays(replay.background_gradient))
        a .+= b
    end
    field_bar = MHD.FaceFluxes(map(Array,MHD.face_arrays(direct))...)
    return discovery_background_vjp(layout,run.field,model.grid,field_bar)
end

"""Differentiate the core RMS of the cached vacuum field with respect to the physical coil parameters."""
function c_vacuum_field_gradient(run,layout)
    grid = run.model.grid
    flux_bar = MHD.FaceFluxes(grid)
    field_squared_integral = 0.0
    for index in CartesianIndices(run.core)
        volume = run.core[index]
        iszero(volume) && continue
        i,j,k = Tuple(index)
        kp = MHD.next_periodic(k,grid.cells[3])
        br,bz,bφ = MHD.cell_field(run.background,grid,i,j,k)
        field_squared_integral += volume*MHD.norm2((br,bz,bφ))
        for face in i:i+1
            area = grid.area_r[face]
            iszero(area) || (flux_bar.r[face,j,k] += volume*br/(2area))
        end
        axial = volume*bz/(2grid.area_z[i])
        flux_bar.z[i,j,k] += axial
        flux_bar.z[i,j+1,k] += axial
        azimuthal = volume*bφ/(2grid.area_φ)
        flux_bar.φ[i,j,k] += azimuthal
        flux_bar.φ[i,j,kp] += azimuthal
    end
    field_squared_integral > 0 || throw(DomainError(field_squared_integral,"vacuum field RMS has no unique gradient at zero"))
    gradient = discovery_background_vjp(layout,run.field,grid,flux_bar)
    return gradient ./ sqrt(sum(run.core)*field_squared_integral)
end

function benchmark_c_case_v100()
    base = CPU3D.benchmark_c_case(;cells=DISCOVERY_CELLS)
    alpha = CPU3D.L5Alpha
    rmin,radius,half_length = 0.0,0.67,1.55
    region = alpha.CylinderRegion(radius,half_length)
    old = base.limits
    limits = alpha.GeometryLimits(region;old.clearance,old.min_gap,old.min_bend_radius,
        old.max_total_length,old.max_energy,old.max_force)
    layers = alpha.default_bridge_reference()["geometry"]["radial_build"]
    radial_build = sum(layers[k] for k in alpha.L5_BUILD_LAYERS)
    temperature,density = 8.0e5,3.25e-4
    sound_speed = sqrt(MHD.γ*1.8MHD.k_B*temperature/MHD.m_i)
    return merge(base,(;rmin,radius,half_length,region,limits,radial_build,temperature,density,
        core_radius=0.48radius,core_half_length=0.55half_length,steps=32,duration=0.60radius/sound_speed))
end

function c_planar_windings(case,layout,rng)
    alpha = CPU3D.L5Alpha
    coefficient = zeros(3,layout.coefficient_count,layout.coil_count)
    currents = zeros(layout.coil_count)
    # Three planar rings fit the enlarged bore and the original conductor budget.
    wire_radius = 0.155+0.008rand(rng)
    radius = case.radius+case.radial_build+wire_radius+0.13
    spacing = case.half_length+0.08+0.16rand(rng)
    for a in 1:layout.coil_count
        φ = 2π*rand(rng)
        radial = (cos(φ),sin(φ),0.0)
        normal = alpha.biot_add(alpha.biot_scale(0.04rand(rng),radial),(0.0,0.0,1.0))
        z = (a-2)*spacing+0.025*(2rand(rng)-1)
        position = alpha.biot_add(alpha.biot_scale(0.012rand(rng),radial),(0.0,0.0,z))
        currents[a] = (a == 2 ? 1.90+0.40rand(rng) : 0.96+0.08rand(rng))*1e6
        normal = alpha.biot_scale(inv(sqrt(MHD.norm2(normal))),normal)
        tangent = alpha.biot_cross(normal,(0.0,1.0,0.0))
        tangent = alpha.biot_scale(inv(sqrt(MHD.norm2(tangent))),tangent)
        bitangent = alpha.biot_cross(normal,tangent)
        coefficient[:,1,a] .= position
        coefficient[:,2,a] .= alpha.biot_scale(radius,tangent)
        coefficient[:,3,a] .= alpha.biot_scale(radius*(0.99+0.02rand(rng)),bitangent)
    end
    return alpha.pack(layout,coefficient,currents,fill(wire_radius,layout.coil_count))
end

core_field_rms(metrics,core) = sqrt(2MHD.μ₀*metrics.core_magnetic_J/sum(core))

function c_high_field_start_v100(case,seed;attempts=20)
    alpha = CPU3D.L5Alpha
    rng = CPU3D.MersenneTwister(seed)
    layout = alpha.FourierLayout(3,12,3)
    certificate = alpha.GeometryCertificate(layout)
    current_ids = [last(alpha.geom_indices(layout,k))-1 for k in 1:layout.coil_count]
    g = CPU3D.benchmark_grid(case)
    state = CPU3D.initialize_finite_beta(case,g)
    core = CPU3D.core_weights(case,g)
    best_field,feasible_count = 0.0,0
    best = nothing
    for sample in 1:attempts
        parameters = c_planar_windings(case,layout,rng)
        geometry = alpha.manufacture(layout,parameters,case.limits;gradients=false,certificate)
        geometry.feasible || continue
        wires = alpha.windings(layout,parameters)
        CPU3D.native_radial_clearance(case,wires) === nothing && continue
        scale = 0.98min(sqrt(case.limits.max_energy/geometry.metrics.energy),
            sqrt(case.limits.max_force/max(geometry.metrics.force,eps(Float64))))
        parameters[current_ids] .*= scale
        geometry = alpha.manufacture(layout,parameters,case.limits;gradients=false,certificate)
        geometry.feasible || continue
        feasible_count += 1
        wires = alpha.windings(layout,parameters)
        background = project_coil_v100(g,alpha.prepare_field(wires))
        metrics = CPU3D.confinement_metrics(state,background,g,core)
        field = core_field_rms(metrics,core)
        best_field = max(best_field,field)
        field >= 3.2 || continue
        best !== nothing && field <= best.core_field_T && continue
        engineering = CPU3D.engineering_3d(case,wires)
        engineering.passed && engineering.qualified || continue
        best = (;layout,parameters,certificate,seed,sample,core_field_T=field)
    end
    return best === nothing ? (;passed=false,seed,best_field,feasible_count,attempts) :
        (;passed=true,best...,best_field,feasible_count,attempts)
end

# Linearize the same cylindrical panel envelope that the independent native
# radial-build audit checks. The line search still calls that audit at every
# trial, including when a change in segment length changes the panel count.
function c_radial_constraints(case,layout,parameters,scale)
    alpha = CPU3D.L5Alpha
    layers = alpha.default_bridge_reference()["geometry"]["radial_build"]
    panel_size = minimum(layers[key] for key in alpha.L5_BUILD_LAYERS)
    required = case.radius+case.radial_build
    return map(enumerate(alpha.windings(layout,parameters))) do (coil,wire)
        ids = alpha.geom_indices(layout,coil)
        margins,rows = Float64[],Vector{Float64}[]
        for a in axes(wire.vertices,2)
            b = mod1(a+1,layout.segments)
            start = @view wire.vertices[:,a]
            segment = wire.vertices[:,b]-start
            length_m = sqrt(sum(abs2,segment))
            panels = max(1,ceil(Int,length_m/min(wire.wire_radius,panel_size)))
            allowance = length_m/(2panels)+wire.wire_radius
            allowance_gradient = segment/(2panels*length_m)
            for j in 1:panels
                t = (j-0.5)/panels
                p = start+t*segment
                overhang = max(0.0,abs(p[3])-case.half_length)
                radius = hypot(hypot(p[1],p[2]),overhang)
                normal = [p[1],p[2],sign(p[3])*overhang]/radius
                left = (1-t)*normal+allowance_gradient
                right = t*normal-allowance_gradient
                coefficients = left*layout.basis[:,a]'+right*layout.basis[:,b]'
                push!(rows,vcat(vec(coefficients),0.0,-1.0).*view(scale,ids))
                push!(margins,radius-allowance-required)
            end
        end
        return (;ids,margins,rows)
    end
end

c_radius_indices(layout) = [last(CPU3D.L5Alpha.geom_indices(layout,j)) for j in 1:layout.coil_count]

function c_shared_radius_gradient!(g,ids)
    common = sum(g[i] for i in ids)/length(ids)
    g[ids] .= common
    return g
end

function c_design_projection(y,radii)
    result = clamp.(y,-1.0,1.0)
    # In the Euclidean search coordinates the common radius has unit direction
    # (1,...,1)/sqrt(N). Clip this single coordinate to the same trust box.
    bound = inv(sqrt(length(radii)))
    result[radii] .= clamp(sum(y[i] for i in radii)/length(radii),-bound,bound)
    return result
end

function c_manufacturing_tangent(case,start,scale,x,direction,project)
    alpha = CPU3D.L5Alpha
    physical = start.parameters+scale.*x
    geom = alpha.manufacture(start.layout,physical,case.limits;gradients=true,certificate=start.certificate)
    normals = geom.jacobian .* transpose(scale)
    radii = c_radius_indices(start.layout)
    for normal in eachrow(normals)
        c_shared_radius_gradient!(normal,radii)
    end
    trial = project(x+direction)-x
    for _ in 1:3
        for (margin,normal) in zip(geom.margins,eachrow(normals))
            margin <= 0.04 || continue
            deficit = 0.04CPU3D.norm(normal)*CPU3D.norm(trial)-0.3margin-CPU3D.dot(normal,trial)
            if deficit > 0
                trial .+= (deficit/max(sum(abs2,normal),eps(Float64))).*normal
            end
            trial = project(x+trial)-x
        end
    end
    return trial
end

function c_radial_tangent(x,direction,constraints,project)
    trial = project(x+direction)-x
    radii = [last(coil.ids) for coil in constraints]
    for sweep in 1:4
        for coil in constraints
            local_trial = @view trial[coil.ids]
            for (margin,normal) in zip(coil.margins,coil.rows)
                deficit = -0.8margin-CPU3D.dot(normal,local_trial)
                if deficit > 0
                    # Only this coil's clearance row contains a radius term.
                    # Project it onto the shared radius before taking the step.
                    rest = @view normal[1:end-1]
                    radius_derivative = normal[end]/length(radii)
                    weight = deficit/max(sum(abs2,rest)+normal[end]*radius_derivative,eps(Float64))
                    @views local_trial[1:end-1] .+= weight.*rest
                    trial[radii] .+= weight*radius_derivative
                end
            end
        end
        trial = project(x+trial)-x
    end
    return trial
end

"""Screen paired Fourier perturbations with measured forward heat and beta before requesting an adjoint."""
c_thermal_gate(sustained_gain,terminal_heat_gain,beta_gain,perturbation) =
    sustained_gain >= 1.005 && (terminal_heat_gain >= 1.0 || beta_gain >= 1.01) && perturbation >= 0.01

function c_comparison_v100(baseline,controlled)
    comparison = CPU3D.c_comparison(baseline,controlled)
    return merge(comparison,(;passed=c_thermal_gate(comparison.sustained_gain,comparison.terminal_heat_gain,
        comparison.beta_gain,comparison.induced_to_vacuum_ratio)))
end

function c_forward_start(start,case,scale,initial,project,evaluate)
    alpha = CPU3D.L5Alpha
    layout = start.layout
    origin = zeros(length(scale))
    reference = initial.metrics
    grid = initial.model.grid
    constraints = c_radial_constraints(case,layout,start.parameters,scale)
    baseline = evaluate(origin,false,initial).value
    diagnostics = NamedTuple[]

    function forward_probe(direction)
        for fraction in (1.0,0.5,0.25,0.125,0.0625)
            coefficients = project(fraction .* direction)
            parameters = start.parameters+scale.*coefficients
            geometry = alpha.manufacture(layout,parameters,case.limits;gradients=false,certificate=start.certificate)
            geometry.feasible || continue
            wires = alpha.windings(layout,parameters)
            clearance = CPU3D.native_radial_clearance(case,wires)
            clearance === nothing && continue
            engineering = CPU3D.engineering_3d(case,wires)
            engineering.passed && engineering.qualified || continue
            background = project_coil_v100(grid,alpha.prepare_field(wires))
            vacuum = CPU3D.confinement_metrics(initial.initial,background,grid,initial.core)
            vacuum_T = core_field_rms(vacuum,initial.core)
            vacuum_T >= 3.0 || continue
            screened = (;fraction,coefficients,vacuum_T,clearance_m=clearance,
                engineering_margin=engineering.audit["worst_normalized_engineering_margin"],
                nonplanarity_m=alpha.nonplanarity(wires))
            measured = CPU3D.holdout_trajectory(() -> benchmark_c_trajectory_v100(case,layout,parameters))
            measured.completed || return (;status="forward_failed",screened...,reason=measured.reason)
            run = measured.trajectory
            balance = CPU3D.audit_3d_trajectory(run)
            return (;status="measured",screened...,run.metrics,run.ledger,
                core_field_T=core_field_rms(run.metrics,run.core),balance_passed=balance.passed,
                balance_error=balance.max_relative_error)
        end
        return (;status="no_static_candidate")
    end

    rng = CPU3D.MersenneTwister(start.seed+197)
    order = CPU3D.randperm(rng,layout.coil_count)
    # A zero owner moves all windings. Each selected direction tests both signs.
    for (probe,owner) in enumerate(vcat(0,order[1:min(4,length(order))],0))
        raw = zeros(length(scale))
        for coil in 1:layout.coil_count
            owner in (0,coil) || continue
            ids = alpha.geom_indices(layout,coil)
            modes = reshape(view(raw,ids[1:end-2]),3,layout.coefficient_count)
            for column in axes(modes,2)
                harmonic = max(1,column÷2)
                modes[:,column] .= randn(rng,3)./harmonic^2
            end
            raw[ids[end-1]] = randn(rng)
        end
        raw .*= 0.8/maximum(abs,raw)
        for sign in (-1,1)
            tangent = c_manufacturing_tangent(case,start,scale,origin,sign.*raw,project)
            direction = c_radial_tangent(origin,tangent,constraints,project)
            row = forward_probe(direction)
            if row.status == "measured"
                observation = (;row.metrics,row.ledger,initial.core)
                score = evaluate(row.coefficients,false,observation).value
                entry = (;probe,owner,sign,row.status,row.fraction,row.coefficients,objective=score,
                    sustained_heat_J=row.metrics.sustained_heat_J,sustained_gain=row.metrics.sustained_heat_J/reference.sustained_heat_J,
                    terminal_heat_J=row.metrics.core_heat_J,terminal_heat_gain=row.metrics.core_heat_J/reference.core_heat_J,
                    core_beta=row.metrics.core_beta,beta_gain=row.metrics.core_beta/reference.core_beta,
                    row.core_field_T,row.vacuum_T,row.nonplanarity_m,row.clearance_m,row.engineering_margin,
                    induced_to_vacuum_ratio=row.metrics.perturbation_to_background,row.balance_passed,row.balance_error)
                println("C seed=$(start.seed) forward probe=$probe owner=$owner sign=$sign sustained=$(entry.sustained_gain) beta=$(entry.beta_gain) field_T=$(entry.core_field_T) nonplanarity_m=$(entry.nonplanarity_m) objective=$score")
                flush(stdout)
            else
                entry = (;probe,owner,sign,row...)
            end
            push!(diagnostics,entry)
        end
    end
    # Rebuild only the selected non-baseline trajectory with the checkpoints
    # needed by the adjoint.
    coarse_candidate(r) = c_thermal_gate(r.sustained_gain,r.terminal_heat_gain,r.beta_gain,r.induced_to_vacuum_ratio) &&
        r.nonplanarity_m >= 1e-3
    eligible = filter(r -> r.status == "measured" && r.balance_passed && r.core_field_T >= 3.0 &&
        (coarse_candidate(r) || r.objective < baseline),diagnostics)
    # Give an already coarse-qualified start priority over a search objective
    # improvement that misses the physical gates.
    for winner in sort!(eligible;by=r->coarse_candidate(r) ? (0,-r.sustained_gain) : (1,r.objective))
        restored = evaluate(winner.coefficients,false)
        if restored !== nothing && (coarse_candidate(winner) || restored.value < baseline)
            return (;winner.coefficients,restored.measurement,diagnostics)
        end
    end
    return (;coefficients=origin,measurement=initial,diagnostics)
end

function c_projected_search(start,case,scale,initial,project,evaluate,iterations)
    origin = zeros(length(scale))
    trace = [evaluate(origin,false,initial).value]
    exploration = c_forward_start(start,case,scale,initial,project,evaluate)
    x,measurement = exploration.coefficients,exploration.measurement
    if x != origin
        push!(trace,evaluate(x,false,measurement).value)
    end
    physical_trace = NamedTuple[]
    qualified = nothing
    starting_comparison = c_comparison_v100(initial,measurement)
    if starting_comparison.passed && x != origin && last(trace) < first(trace) &&
       core_field_rms(measurement.metrics,measurement.core) >= 3 &&
       CPU3D.L5Alpha.nonplanarity(measurement.wires) >= 1e-3 && CPU3D.audit_3d_trajectory(measurement).passed
        qualified = (;iteration=0,coefficients=copy(x),gain=starting_comparison.sustained_gain)
    end
    steps,changes = Vector{Float64}[],Vector{Float64}[]
    previous = nothing
    for iteration in 1:iterations
        current = evaluate(x,true,measurement)
        g = current.gradient
        if previous !== nothing
            s,y = x-previous.x,g-previous.gradient
            if CPU3D.dot(s,y) > 1e-10sqrt(sum(abs2,s)*sum(abs2,y))
                push!(steps,s)
                push!(changes,y)
            end
        end
        parameters = start.parameters+scale.*x
        constraints = c_radial_constraints(case,start.layout,parameters,scale)
        field_normal = c_shared_radius_gradient!(scale.*c_vacuum_field_gradient(measurement,start.layout),c_radius_indices(start.layout))
        remove_field(d) = d-(CPU3D.dot(d,field_normal)/max(sum(abs2,field_normal),eps(Float64))).*field_normal
        steepest = -g
        quasi_newton = isempty(steps) ? steepest : MHD.lbfgs_direction(g,steps,changes)
        best = nothing
        directions = (quasi_newton,remove_field(steepest))
        for (index,d) in enumerate(directions)
            limit = maximum(abs,d)
            limit > eps(Float64) || continue
            # The shape direction explores the trust box at nearly fixed vacuum
            # field. A real trajectory and its original physics decide both probes.
            factor = index == 2 || isempty(steps) ? 0.8/limit : min(1.0,0.8/limit)
            adjusted = c_manufacturing_tangent(case,start,scale,x,factor*d,project)
            adjusted = c_radial_tangent(x,adjusted,constraints,project)
            line = MHD.projected_line_search(x,adjusted,project,evaluate,current.value,g)
            line === nothing && continue
            candidate,run = line
            value = evaluate(candidate,false,run).value
            if best === nothing || value < best.value
                best = (;candidate,run,value,index)
            end
        end
        if best === nothing && !isempty(steps)
            empty!(steps)
            empty!(changes)
            d = steepest*(0.8/max(maximum(abs,steepest),eps(Float64)))
            d = c_radial_tangent(x,c_manufacturing_tangent(case,start,scale,x,d,project),constraints,project)
            line = MHD.projected_line_search(x,d,project,evaluate,current.value,g)
            if line !== nothing
                candidate,run = line
                best = (;candidate,run,value=evaluate(candidate,false,run).value,index=3)
            end
        end
        best === nothing && break
        previous = (;x,gradient=g)
        x,measurement = best.candidate,best.run
        push!(trace,best.value)
        m,r = measurement.metrics,initial.metrics
        diagnostic = (;iteration,direction=best.index,objective=best.value,
            sustained_gain=m.sustained_heat_J/r.sustained_heat_J,terminal_heat_gain=m.core_heat_J/r.core_heat_J,
            beta_gain=m.core_beta/r.core_beta,core_field_T=core_field_rms(m,measurement.core),
            nonplanarity_m=CPU3D.L5Alpha.nonplanarity(measurement.wires))
        push!(physical_trace,diagnostic)
        comparison = c_comparison_v100(initial,measurement)
        if comparison.passed && diagnostic.core_field_T >= 3 &&
           diagnostic.nonplanarity_m >= 1e-3 && (qualified === nothing || diagnostic.sustained_gain > qualified.gain) &&
           CPU3D.audit_3d_trajectory(measurement).passed
            qualified = (;iteration,coefficients=copy(x),gain=diagnostic.sustained_gain)
        end
        println("C seed=$(start.seed) accepted ",diagnostic)
        flush(stdout)
    end
    selected_iteration = length(physical_trace)
    if qualified !== nothing && qualified.iteration != selected_iteration
        selected_iteration = qualified.iteration
        x = qualified.coefficients
        measurement = evaluate(x,false).measurement
    end
    selected_trace_index = length(trace)-length(physical_trace)+selected_iteration
    selected_objective = evaluate(x,false,measurement).value
    isapprox(selected_objective,trace[selected_trace_index];rtol=1e-12,atol=1e-14) ||
        error("Selected C trajectory disagrees with its recorded objective")
    return (;coefficients=x,measurement,trace,physical_trace,selected_iteration,selected_trace_index,
        selected_objective,probe_trace=exploration.diagnostics)
end

function winding_matches_v100(wires,payload,digest)
    alpha = CPU3D.L5Alpha
    payload === nothing && return alpha.winding_sha256(wires) == digest
    alpha.winding_sha256(payload) == digest || return false
    alpha.winding_sha256(wires) == digest && return true
    paths,amps,radii = (payload[k] for k in ("paths_m","currents_A","wire_radii_m"))
    length(wires) == length(paths) == length(amps) == length(radii) || return false
    # Fourier reconstruction by different BLAS implementations can differ by a few ULPs.
    return all(eachindex(wires)) do i
        w = wires[i]
        w.current == amps[i] && w.wire_radius == radii[i] && size(w.vertices,2) == length(paths[i]) &&
            all(zip(eachcol(w.vertices),paths[i])) do (actual,stored)
                length(stored) == 3 && all(isapprox(x,y;rtol=8eps(Float64),atol=8eps(Float64)) for (x,y) in zip(actual,stored))
            end
    end
end

function native_windings_v100(layout,parameters,payload,digest)
    alpha = CPU3D.L5Alpha
    wires = alpha.windings(layout,parameters)
    winding_matches_v100(wires,payload,digest) || throw(ArgumentError("Fourier parameters differ from the signed conductor paths"))
    payload === nothing && return wires
    native = [alpha.Winding(reduce(hcat,Float64.(point) for point in path),amp,radius)
        for (path,amp,radius) in zip(payload["paths_m"],payload["currents_A"],payload["wire_radii_m"])]
    alpha.winding_sha256(native) == digest || error("Conductor path reconstruction differs from its signed payload")
    return native
end

function optimize_c_v100(case,start;iterations=2,tradeoff=0.05,initial=nothing)
    alpha = CPU3D.L5Alpha
    layout = start.layout
    initial === nothing && (initial = benchmark_c_trajectory_v100(case,layout,start.parameters;record_for_adjoint=true))
    reference = initial.metrics
    x = start.parameters
    println("C seed=$(start.seed) baseline_core_heat_J=$(reference.core_heat_J) sustained_heat_J=$(reference.sustained_heat_J)")
    flush(stdout)
    scale = CPU3D.c_parameter_scale(case,start)
    radii = c_radius_indices(layout)
    allequal(x[radii]) || throw(ArgumentError("C search requires a common native conductor radius"))
    scale[radii] .= 0.33x[first(radii)]*sqrt(length(radii))
    for coil in 1:layout.coil_count
        ids = alpha.geom_indices(layout,coil)
        coefficients = alpha.geom_coefficients(layout,x,coil)
        winding_radius = sqrt(max(sum(abs2,@view(coefficients[:,2])),sum(abs2,@view(coefficients[:,3]))))
        scale[ids[1:end-2]] .= 0.18winding_radius
    end
    adjoint_samples = NamedTuple[]
    function evaluate(y,need_gradient,measurement=nothing)
        parameters = x+scale.*y
        geometry = alpha.manufacture(layout,parameters,case.limits;gradients=need_gradient,certificate=start.certificate)
        geometry.feasible || return nothing
        measured = measurement
        if measured === nothing
            if all(iszero,y)
                measured = initial
            else
                wires = alpha.windings(layout,parameters)
                CPU3D.native_radial_clearance(case,wires) === nothing && return nothing
                engineering = CPU3D.engineering_3d(case,wires)
                engineering.passed && engineering.qualified || return nothing
                result = CPU3D.holdout_trajectory(() -> benchmark_c_trajectory_v100(case,layout,parameters;
                    record_for_adjoint=true))
                result.completed || return nothing
                measured = result.trajectory
                core_field_rms(measured.metrics,measured.core) >= 3.0 || return nothing
            end
        end
        energy_fraction = geometry.metrics.energy/case.limits.max_energy
        value = c_loss(measured.metrics,measured.ledger,reference,tradeoff,c_minimum_magnetic_J(measured),energy_fraction)
        need_gradient || return (;value,measurement=measured)
        CUDA.synchronize()
        started = time_ns()
        coil = c_coil_gradient_v100(measured,layout,reference,tradeoff,energy_fraction)
        CUDA.synchronize()
        seconds = (time_ns()-started)*1e-9
        counts = measured.accepted_forward.subdivisions
        sample = (;seconds,macro_steps=length(counts),max_nh=maximum(first,counts),max_nd=maximum(last,counts),
            microsteps=sum(nh+2nd for (nh,nd) in counts))
        push!(adjoint_samples,sample)
        energy_row = findfirst(==("energy"),geometry.names)
        gradient = c_shared_radius_gradient!(scale.*(coil-tradeoff*geometry.jacobian[energy_row,:]),radii)
        println("C seed=$(start.seed) gradient_seconds=$seconds max_nh=$(sample.max_nh) max_nd=$(sample.max_nd) microsteps=$(sample.microsteps) objective=$value")
        flush(stdout)
        return (;value,measurement=measured,gradient)
    end
    project(y) = c_design_projection(y,radii)
    result = c_projected_search(start,case,scale,initial,project,evaluate,iterations)
    return (;seed=start.seed,start,parameters=x+scale.*result.coefficients,initial,final=result.measurement,
        trace=result.trace,result.physical_trace,result.probe_trace,result.selected_iteration,result.selected_trace_index,
        result.selected_objective,tradeoff,iterations,adjoint_samples)
end

function c_boris_v100(case,run;seed=401307,particles=96)
    alpha = CPU3D.L5Alpha
    species = alpha.ALPHA_3P5MEV
    function annular_launch(rng)
        r = sqrt(case.rmin^2+rand(rng)*(case.core_radius^2-case.rmin^2))
        s,c = sincos(2π*rand(rng))
        return (r*c,r*s,(2rand(rng)-1)*case.core_half_length)
    end
    solid = iszero(case.rmin)
    launch = solid ? alpha.CylinderRegion(case.core_radius,case.core_half_length) : annular_launch
    wall = solid ? case.region : x -> max(alpha.signed_distance(case.region,x),case.rmin-hypot(x[1],x[2]))
    launches = alpha.sample_particles(seed,species,launch,particles)
    vacuum = alpha.boris_field(run.wires)
    perturbation = CPU3D.FrozenPerturbation3D(run.model.grid,run.final.field)
    total(point) = CPU3D.biot_add(vacuum(point),perturbation(point))
    window = 3case.radius/alpha.particle_speed(species)
    steps = 768
    a = alpha.validate_boris(vacuum,species,launches,wall;dt=window/steps,steps)
    b = alpha.validate_boris(total,species,launches,wall;dt=window/steps,steps)
    convergence = all(x -> x.coarse.unresolved == x.fine.unresolved == 0 &&
        max(x.coarse.max_energy_drift,x.fine.max_energy_drift) < 1e-10 && x.coarse.max_gyro_step < 0.2 && x.absolute_difference <= 0.05,(a,b))
    return (;passed=convergence && b.fine.retention >= 0.50,convergence,seed,particles,
        window_s=window,vacuum=alpha.boris_receipt(a),finite_beta=alpha.boris_receipt(b),
        retention_difference=b.fine.retention-a.fine.retention,
        field_time_model="final-time frozen magnetic snapshot")
end

function qualify_c_v100(case,trial)
    alpha = CPU3D.L5Alpha
    layout = trial.start.layout
    x,y = trial.start.parameters,trial.parameters
    coarse = c_comparison_v100(trial.initial,trial.final)
    coarse_balance = CPU3D.audit_3d_trajectory(trial.final)
    shape = (;planar_m=alpha.nonplanarity(trial.initial.wires),optimized_m=alpha.nonplanarity(trial.final.wires))
    coarse_field = core_field_rms(trial.final.metrics,trial.final.core)
    basic = (;seed=trial.seed,tradeoff=trial.tradeoff,iterations=length(trial.physical_trace),
        coarse,coarse_balance,shape,core_field_T=coarse_field,optimization_trace=trial.trace,trial.adjoint_samples,
        physical_trace=trial.physical_trace,probe_trace=trial.probe_trace,selected_iteration=trial.selected_iteration,
        selected_trace_index=trial.selected_trace_index,selected_objective=trial.selected_objective,
        initial_parameters=x,parameters=y)
    if length(trial.physical_trace) < 2 || !coarse.passed || !coarse_balance.passed ||
       coarse_field < 3 || x == y || trial.selected_objective >= first(trial.trace) ||
       shape.planar_m >= 1e-12 || shape.optimized_m < 1e-3
        return (;basic...,passed=false)
    end
    geometry = alpha.manufacture(layout,y,case.limits;gradients=false,certificate=trial.start.certificate)
    engineering = CPU3D.engineering_3d(case,trial.final.wires)
    if !(geometry.feasible && engineering.passed && engineering.qualified)
        return (;basic...,engineering,geometry_margins=geometry.margins,passed=false)
    end
    evaluations = map(((2,1.0,x,trial.initial),(2,1.0,y,trial.final),(1,0.5,x,trial.initial),
                       (1,0.5,y,trial.final))) do (refinement,η_scale,parameters,training)
        paths = alpha.winding_payload(training.wires)
        witness = (;paths,digest=alpha.winding_sha256(paths))
        CPU3D.holdout_trajectory(() -> benchmark_c_trajectory_v100(case,layout,parameters;
            refinement,η_scale,winding_witness=witness))
    end
    if !all(x -> x.completed,evaluations)
        return (;basic...,engineering,geometry_margins=geometry.margins,
            variant_failures=[r for r in evaluations if !r.completed],passed=false)
    end
    fine_base,fine_run,half_base,half_run = map(r -> r.trajectory,evaluations)
    fine = c_comparison_v100(fine_base,fine_run)
    half = c_comparison_v100(half_base,half_run)
    fine_balance,half_balance = CPU3D.audit_3d_trajectory(fine_run),CPU3D.audit_3d_trajectory(half_run)
    core_field = core_field_rms(fine_run.metrics,fine_run.core)
    refinement_difference = max(CPU3D.relative_difference(coarse.controlled.core_heat_J,fine.controlled.core_heat_J),
        CPU3D.relative_difference(coarse.controlled.core_beta,fine.controlled.core_beta))
    half_difference = max(CPU3D.relative_difference(coarse.controlled.core_heat_J,half.controlled.core_heat_J),
        CPU3D.relative_difference(coarse.controlled.core_beta,half.controlled.core_beta))
    boris = c_boris_v100(case,fine_run)
    coarse_boris = c_boris_v100(case,trial.final)
    baseline_balances = (;refined=CPU3D.audit_3d_trajectory(fine_base),eta_half=CPU3D.audit_3d_trajectory(half_base))
    merit = [fine.controlled.sustained_heat_J,fine.controlled.core_beta,
        boris.finite_beta["fine"]["retention_fraction"],
        engineering.audit["worst_normalized_engineering_margin"],refinement_difference]
    passed = fine.passed && half.passed && fine_balance.passed && half_balance.passed &&
        all(b -> b.passed,baseline_balances) && core_field >= 3 && refinement_difference < 0.25 &&
        half_difference < 0.15 && boris.passed && coarse_boris.convergence
    return (;basic...,fine,half,fine_balance,half_balance,engineering,refinement_difference,half_difference,
        refined_core_field_T=core_field,boris,coarse_boris,baseline_balances,merit,geometry_margins=geometry.margins,passed,
        layout=(;layout.order,layout.segments,layout.coil_count),
        wire_paths=alpha.winding_payload(trial.final.wires))
end

function run_c_trial_v100(case,seed,tradeoff)
    start = c_high_field_start_v100(case,seed)
    println("C seed=$seed screened=$(start.feasible_count) core_field_T=$(start.best_field)")
    flush(stdout)
    start.passed || return start
    outcome = CPU3D.holdout_trajectory() do
        initial = benchmark_c_trajectory_v100(case,start.layout,start.parameters;record_for_adjoint=true)
        thermal_retention = initial.metrics.sustained_heat_J/initial.initial_metrics.core_heat_J
        alpha = c_boris_v100(case,initial)
        alpha_retention = alpha.finite_beta["fine"]["retention_fraction"]
        baseline = (;seed=start.seed,sample=start.sample,thermal_retention,initial_core_beta=initial.initial_metrics.core_beta,
            initial_core_field_T=start.core_field_T,alpha,balance=CPU3D.audit_3d_trajectory(initial))
        println("C seed=$seed baseline_retention=$thermal_retention beta=$(baseline.initial_core_beta) alpha=$alpha_retention")
        flush(stdout)
        # Retention is measured against this same cold start on each independent
        # mesh. Its absolute value is not a target for selecting the reference.
        numerical_start = isfinite(thermal_retention) && thermal_retention > 0 &&
            0.08 <= baseline.initial_core_beta <= 0.25 && baseline.balance.passed && alpha.convergence
        numerical_start || return (;seed,baseline,passed=false)
        # Keep the measured optimization and timing when a starting orbit screen
        # fails. Its original retention requirement still gates qualification.
        qualified = qualify_c_v100(case,optimize_c_v100(case,start;tradeoff,initial))
        return (;qualified...,requested_seed=seed,baseline_screen=baseline,passed=qualified.passed && alpha_retention >= 0.50)
    end
    return outcome.completed ? outcome.trajectory : (;outcome...,seed,passed=false)
end

const C_V100_OPTIONS = ((C_REFERENCE_SEED,0.01),(233,0.08))

function benchmark_c_v100(;case=benchmark_c_case_v100())
    all(case.cells .>= DISCOVERY_CELLS) || throw(ArgumentError("C requires the specified three-dimensional mesh"))
    rows,front = NamedTuple[],Int[]
    for (seed,tradeoff) in C_V100_OPTIONS
        row = run_c_trial_v100(case,seed,tradeoff)
        push!(rows,(;row...,tradeoff))
        println("C seed=$seed passed=$(row.passed)")
        flush(stdout)
        qualified = unique(i -> rows[i].engineering.audit["winding_sha256"],findall(row -> row.passed,rows))
        front = qualified[MHD.pareto_indices([rows[i].merit for i in qualified],[1,1,1,1,-1])]
    end
    representative = isempty(front) ? nothing : front[argmax([rows[i].fine.sustained_gain for i in front])]
    return (;passed=length(front) >= 2,rows,front,representative,steps=case.steps,physical_window_s=case.duration,
        training_cells=case.cells,refined_cells=2 .* case.cells,radius_m=case.radius,half_length_m=case.half_length,
        initial_density_kg_m3=case.density,initial_temperature_K=case.temperature,
        radial_build_m=case.radial_build,full_physics_verified_net_gain=false)
end

function qualify_d_v100(case,trial,baseline,fine_baseline,wall_heat_limit)
    coarse = CPU3D.d_comparison(baseline,trial.run)
    layout = trial.start.layout
    geometry = CPU3D.L5Alpha.manufacture(layout,trial.parameters,case.limits;gradients=false,
        certificate=trial.start.certificate)
    engineering = CPU3D.engineering_3d(case,trial.run.wires)
    coarse_balance = CPU3D.audit_3d_trajectory(trial.run)
    clearance = CPU3D.d_coil_clearances(case,trial.run.wires,geometry.metrics.sagittas)
    optimized = length(trial.trace) == trial.iterations+1 && last(trial.trace) < first(trial.trace) &&
        trial.parameters != trial.start.parameters
    basic = (;seed=trial.start.seed,coarse,coarse_balance,engineering,geometry_margins=geometry.margins,
        clearance,optimized,optimization_trace=trial.trace,gradient_seconds=trial.gradient_seconds)
    if !(optimized && geometry.feasible && clearance.passed && engineering.passed && engineering.qualified &&
            coarse_balance.passed && coarse.passed)
        return (;basic...,passed=false)
    end
    close(a,b) = CPU3D.relative_difference(a,b)
    retained = CPU3D.holdout_trajectory(() -> benchmark_d_trajectory_v100(case;refinement=2,
        wires=trial.run.wires,drive=trial.drive))
    if !retained.completed
        return (;basic...,passed=false,fine_failure=retained)
    end
    fine_run = retained.trajectory
    fine = CPU3D.d_comparison(fine_baseline,fine_run)
    fine_physics = d_physics_measurements(fine_run)
    fine_balance = fine_physics.balance
    coarse_margins = CPU3D.d_wall_margins(trial.run,wall_heat_limit)
    fine_margins = CPU3D.d_wall_margins(fine_run,wall_heat_limit)
    good = fine.suppression >= 3 && fine.recovered_core_deficit >= 0.40 && fine_balance.passed &&
        all(>=(0),values(coarse_margins)) && all(>=(0),values(fine_margins))
    discrepancy = max(close(coarse.core_retention,fine.core_retention),close(coarse.suppression,fine.suppression))
    heat_gain = fine_run.final_metrics.core_heat_J-fine_baseline.final_metrics.core_heat_J
    merit = [fine.core_retention,fine.suppression,heat_gain/max(geometry.metrics.energy,eps(Float64)),
        min(engineering.audit["worst_normalized_engineering_margin"],values(fine_margins)...),discrepancy]
    return (;basic...,passed=good && all(isfinite,merit),fine,fine_balance,merit,fine_physics,coarse_margins,fine_margins,
        training_cells=trial.run.model.grid.cells,refined_cells=fine_run.model.grid.cells,
        refined_suppression_at_least_five=fine.suppression >= 5,
        refined_deficit_recovery_at_least_half=fine.recovered_core_deficit >= 0.50,
        initial_parameters=trial.start.parameters,trial.heat_weight,trial.energy_weight,
        training_max_nonideal_substeps=trial.run.max_nonideal_substeps,
        refined_max_nonideal_substeps=fine_run.max_nonideal_substeps,
        parameters=trial.parameters,gains=vec(trial.drive.gains),gain_shape=size(trial.drive.gains),
        layout=(;layout.order,layout.segments,layout.coil_count),
        electric_limit_V_m=trial.drive.electric_limit_V_m,wire_paths=CPU3D.L5Alpha.winding_payload(trial.run.wires))
end

d_physics_measurements(run) = (;run.mode_growth,run.core_retention,balance=CPU3D.audit_3d_trajectory(run),
    cells=run.model.grid.cells,physical_window_s=run.steps*run.model.dt,run.steps,
    density=run.density,eta_multiplier=run.model.physics.transport.η_multiplier,hall=run.model.physics.hall,
    ohmic_J=run.ledger.exchange.ohmic,hall_work_J=run.ledger.hall_work_J)

function d_control_effect(controlled,baseline)
    return (;suppression=baseline.mode_growth/max(controlled.mode_growth,eps(Float64)),
        recovered_core_deficit=(controlled.core_retention-baseline.core_retention)/max(1-baseline.core_retention,eps(Float64)))
end

function d_physics_controls_v100(case,wires,drive,normal,normal_baseline)
    function measure(;η=1.0,hall=1.0,controlled=true)
        run = benchmark_d_trajectory_v100(case;refinement=2,η_scale=η,hall,
            wires=controlled ? wires : nothing,drive=controlled ? drive : CPU3D.ZeroDrive())
        return d_physics_measurements(run)
    end
    half,half_baseline = measure(;η=0.5),measure(;η=0.5,controlled=false)
    hall_off,hall_off_baseline = measure(;hall=0.0),measure(;hall=0.0,controlled=false)
    half_effect = d_control_effect(half,half_baseline)
    hall_off_effect = d_control_effect(hall_off,hall_off_baseline)
    contrast(on,off) = (;mode_growth=on.mode_growth-off.mode_growth,
        core_retention=on.core_retention-off.core_retention,ohmic_J=on.ohmic_J-off.ohmic_J,
        hall_work_J=on.hall_work_J-off.hall_work_J)
    eta_difference = contrast(normal,half)
    hall_difference = contrast(normal,hall_off)
    skin_depth_over_radius = MHD.m_i/(MHD.e_charge*sqrt(MHD.μ₀*case.density)*case.pinch_radius)
    measured(r) = r.balance.passed && isfinite(r.ohmic_J) && r.ohmic_J > 0
    passed = all(measured,(normal,normal_baseline,half,half_baseline,hall_off,hall_off_baseline)) &&
        all(e -> e.suppression > 1 && e.recovered_core_deficit > 0,(half_effect,hall_off_effect)) &&
        half_baseline.core_retention < 1 && hall_off_baseline.core_retention < 1
    return (;passed,normal,normal_baseline,half,half_baseline,hall_off,hall_off_baseline,
        half_effect,hall_off_effect,eta_difference,hall_difference,skin_depth_over_radius,
        interpretation="Phase 1 independently verified second-order 3D Whistler and Biermann convergence. Benchmark D uses its physical density in an ideal-MHD-dominated regime. The l5_mhd and l5_3d residual electron-energy equation reached its axis positivity limit in prior extreme Hall cases with ion skin depth over radius at least 0.1.")
end

function d_seed_start_v100(case,requested_seed;attempts=8)
    attempted_seeds = Int[]
    for seed in requested_seed:requested_seed+attempts-1
        push!(attempted_seeds,seed)
        try
            start = CPU3D.benchmark_d_start(case,seed)
            return (;start,attempted_seeds)
        catch err
            err isa ArgumentError && err.msg == "no admissible random planar D winding assembly for seed $seed" || rethrow()
            println("D2 requested_seed=$requested_seed geometry_seed=$seed exhausted")
            flush(stdout)
        end
    end
    return (;start=nothing,attempted_seeds)
end

function run_d_trial_v100(case,requested_seed,heat_weight,energy_weight,baseline,fine_baseline,wall_heat_limit)
    started = time_ns()
    (;start,attempted_seeds) = d_seed_start_v100(case,requested_seed)
    if start === nothing
        return (;seed=requested_seed,requested_seed,actual_seed=nothing,attempted_seeds,heat_weight,energy_weight,passed=false,
            reason="no admissible initial geometry",elapsed_seconds=(time_ns()-started)*1e-9)
    end
    println("D2 requested_seed=$requested_seed actual_seed=$(start.seed) begin")
    flush(stdout)
    outcome = CPU3D.holdout_trajectory() do
        trial = optimize_d_v100(case,start,baseline,wall_heat_limit;heat_weight,energy_weight,iterations=2)
        qualify_d_v100(case,trial,baseline,fine_baseline,wall_heat_limit)
    end
    report = outcome.completed ? outcome.trajectory : (;outcome...,seed=start.seed,passed=false)
    return (;report...,requested_seed,actual_seed=start.seed,attempted_seeds,heat_weight,energy_weight,elapsed_seconds=(time_ns()-started)*1e-9)
end

function benchmark_d_v100(;case=benchmark_d_case_v100())
    all(case.cells .>= DISCOVERY_CELLS) || throw(ArgumentError("D requires the specified three-dimensional mesh"))
    started = time_ns()
    coarse,fine = d1_runs_v100(case)
    baseline,fine_baseline = coarse.run,fine.run
    wall_heat_limit = 0.12coarse.result.initial_total_energy_J
    d1 = (;coarse=coarse.result,refined=fine.result)
    if !(d1.coarse.passed && d1.refined.passed)
        return (;passed=false,d1,rows=NamedTuple[],front=Int[],elapsed_seconds=(time_ns()-started)*1e-9,
            full_physics_verified_net_gain=false)
    end
    options = ((715,1.0,0.08),(39173,2.2,0.12))
    rows,front = NamedTuple[],Int[]
    for (seed,heat_weight,energy_weight) in options
        println("D2 seed=$seed begin")
        flush(stdout)
        result = run_d_trial_v100(case,seed,heat_weight,energy_weight,baseline,fine_baseline,wall_heat_limit)
        push!(rows,result)
        qualified = unique(i -> Tuple(rows[i].merit),findall(row -> row.passed,rows))
        front = qualified[MHD.pareto_indices([rows[i].merit for i in qualified],[1,1,1,1,-1])]
        println("D2 seed=$seed passed=$(result.passed) non_dominated=$(length(front))")
        flush(stdout)
        length(front) >= 2 && break
    end
    representative = isempty(front) ? nothing : front[argmax([rows[i].fine.core_retention for i in front])]
    contrasts = if representative === nothing
        nothing
    else
        selected = rows[representative]
        layout = CPU3D.L5Alpha.FourierLayout(selected.layout.order,selected.layout.segments,selected.layout.coil_count)
        wires = CPU3D.L5Alpha.windings(layout,selected.parameters)
        drive = CPU3D.WallFeedback3D(reshape(selected.gains,selected.gain_shape),selected.electric_limit_V_m)
        outcome = CPU3D.holdout_trajectory(() -> d_physics_controls_v100(case,wires,drive,selected.fine_physics,d_physics_measurements(fine_baseline)))
        outcome.completed ? outcome.trajectory : (;outcome...,passed=false)
    end
    return (;passed=length(front) >= 2 && contrasts !== nothing && contrasts.passed,
        minimum_refined_suppression=3.0,minimum_refined_deficit_recovery=0.40,minimum_pareto_points=2,
        d1,rows,front,representative,contrasts,wall_heat_limit,elapsed_seconds=(time_ns()-started)*1e-9,
        initial_density_kg_m3=case.density,
        physical_window_s=case.duration,full_physics_verified_net_gain=false)
end
