const M = L5MHD

struct SpatialAdjoint3D
    base::M.SpatialAdjoint
    projection::EdgeVoltages{Float64}
    current::EdgeVoltages{Float64}
    resistance::EdgeVoltages{Float64}
    face_work::FaceFluxes{Float64}
    background::NTuple{3,Array{Float64,3}}
end

function SpatialAdjoint3D(g)
    SpatialAdjoint3D(M.SpatialAdjoint(g),EdgeVoltages(g),EdgeVoltages(g),EdgeVoltages(g),
        FaceFluxes(g),ntuple(_ -> zeros(g.cells),Val(3)))
end

function prepare_spatial_pullback!(a,seed,g,l)
    clear_edges!(a.emf)
    M.clear_arrays!(face_arrays(a.speed))
    M.clear_arrays!(face_arrays(a.poynting))
    M.clear_arrays!(face_arrays(a.heat))
    foreach(f -> M.clear_arrays!(face_arrays(f)),a.flux)
    faraday_transpose!(a.emf,seed.field,g)
    seeds = M.fluid_arrays(seed)
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        for f in 1:6
            M.add_difference_transpose!(a.flux[f],g,i,j,k,-seeds[f][index]/g.volume[i])
        end
        M.add_difference_transpose!(a.poynting,g,i,j,k,-seed.energy[index]/g.volume[i])
    end
    M.add_boundary_transpose!(a.flux[1],g,l.mass)
    M.add_boundary_transpose!(a.flux[3],g,l.axial_momentum)
    M.add_boundary_transpose!(a.flux[4],g,l.angular_momentum)
    M.add_boundary_transpose!(a.flux[5],g,l.fluid_energy)
    M.add_boundary_transpose!(a.heat,g,-l.wall_heat)
    nothing
end

function fold_periodic_cotangent!(e,g)
    g.periodic_z || return nothing
    @inbounds for arr in (e.r,e.φ), k in axes(arr,3), i in axes(arr,1)
        arr[i,1,k] += arr[i,end,k]
        arr[i,end,k] = 0.0
    end
    nothing
end

function poynting_pullback!(a,q,w,g,weight)
    M.add_boundary_transpose!(a.poynting,g,weight)
    e = M.mark_faces!(a.tape,w.emf,a.emf)
    for direction in (Val(1),Val(2),Val(3))
        poynting_direction_vjp!(a,q.field,e,g,direction)
    end
    fold_periodic_cotangent!(a.emf,g)
end

function poynting_direction_vjp!(a,field,e,g,direction::Val{D}) where {D}
    out = face_arrays(a.poynting)[D]
    @inbounds for index in CartesianIndices(out)
        weight = out[index]
        iszero(weight) && continue
        M.seed_kernel!(poynting_face_3d(field,e,g,Tuple(index)...,direction),weight)
        M.pullback_kernel!(a.tape)
    end
    nothing
end

function transpose_primitives_3d!(a,s,bar,g,mode=Val(false))
    a.tape.channels = 0
    active = M.mark_state!(a.tape,s,bar)
    @inbounds for index in CartesianIndices(g.cells)
        weights = ntuple(j -> a.primitive_bar[j][index],Val(9))
        all(iszero,weights) && continue
        q = M.primitive_values(primitive_3d(active,g,Tuple(index)...,mode))
        for j in 1:9
            M.seed_kernel!(q[j],weights[j])
        end
        M.pullback_kernel!(a.tape)
    end
    nothing
end

function projection_transpose_direction!(projected,current,resistance,Ebar,J,η,V,g,direction,power_weight,resistive)
    @inbounds for index in CartesianIndices(Ebar)
        i,j,k = Tuple(index)
        active_edge(g,i,j,direction) || continue
        w = Ebar[index]*edge_length(g,i,direction)/V[index]
        projected[index] = w
        if resistive
            current[index] = η[index]*(w+2power_weight*J[index])
            resistance[index] = J[index]*(w+power_weight*J[index])
        end
    end
    nothing
end

function projection_transpose!(a,w,g,power_weight,resistive)
    clear_edges!(a.projection)
    clear_edges!(a.current)
    clear_edges!(a.resistance)
    arrays = map(edge_arrays,(a.projection,a.current,a.resistance,a.base.emf,w.current,w.resistance,w.dual_volume))
    for d in (Val(1),Val(2),Val(3))
        projection_transpose_direction!(projection_inputs(arrays,d)...,g,d,power_weight,resistive)
    end
    average_axis!(a.projection.z,g)
    average_axis!(a.resistance.z,g)
    nothing
end

@inline projection_inputs(arrays,::Val{D}) where {D} = map(x -> x[D],arrays)

function current_transpose!(field_bar,a,w,g)
    e,V = a.current,w.dual_volume
    normalize_current!(e.r,V.r,g,Val(1))
    normalize_current!(e.z,V.z,g,Val(2))
    normalize_current!(e.φ,V.φ,g,Val(3))
    average_axis!(e.z,g)
    close_periodic_edges!(e,g)
    f = a.face_work
    faraday!(f,e,g)
    magnetic_covector!(f,f,g)
    @inbounds for (out,x) in zip(face_arrays(field_bar),face_arrays(f)), i in eachindex(out)
        out[i] -= x[i]
    end
    nothing
end

function marked_electrodynamics(a,w)
    tape = a.base.tape
    currents = M.mark_faces!(tape,w.current,a.current)
    background = ntuple(d -> M.mark_input!(tape,w.background[d],a.background[d]),Val(3))
    currents,background
end

function ideal_coupling_vjp!(a,q,w,g,seed,ledger_seed)
    currents,b = marked_electrodynamics(a,w)
    tape = a.base.tape
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        r,V = g.r[i],g.volume[i]
        B = (b[1][index],b[2][index],b[3][index])
        J = cell_current(currents,g,i,j,k)
        v = M.primitive_at(q,g,i,j,k).v
        f = cross_cyl(J,B)
        E = cross_cyl(B,v)
        Ebar = cell_current(a.projection,g,i,j,k)
        sine,cosine = sincos((k-0.5)*g.dφ)
        x,y,z = ledger_seed.coil_force_Ns
        M.seed_kernel!(f[1],seed.radial_momentum[index]+V*(cosine*x+sine*y))
        M.seed_kernel!(f[2],seed.axial_momentum[index]+V*z)
        M.seed_kernel!(f[3],r*(seed.angular_momentum[index]+V*ledger_seed.coil_torque_Nms)+V*(-sine*x+cosine*y))
        M.seed_kernel!(biot_dot(f,v),V*ledger_seed.coil_work_J)
        for d in 1:3
            M.seed_kernel!(E[d],V*Ebar[d])
        end
        M.pullback_kernel!(tape)
    end
    nothing
end

function ideal_radial_vjp!(a,q,g,seed)
    f,L = a.flux[2],a.flux[4]
    δ = g.dφ/2
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        weight = seed.radial_momentum[index]
        iszero(weight) && continue
        if near_axis(g,i)
            kp = next_periodic(k,g.cells[3])
            scaled = weight/g.volume[i]
            radial = scaled*(1-arc_average(g))
            azimuthal = scaled*(1-cos(δ))
            angle = scaled*sin(δ)/g.r[i]
            f.r[i+1,j,k] += radial
            f.r[i,j,k] -= radial
            f.φ[i,j,kp] += azimuthal
            f.φ[i,j,k] -= azimuthal
            L.φ[i,j,kp] += angle
            L.φ[i,j,k] += angle
        else
            M.seed_kernel!(M.hyperbolic_radial_source(q,g,i,j,k),weight)
            M.pullback_kernel!(a.tape)
        end
    end
    nothing
end

function ideal_edge_vjp_3d!(a,q,speed,g,direction::Val{D}) where {D}
    out = edge_arrays(a.emf)[D]
    @inbounds for index in CartesianIndices(out)
        weight = out[index]
        iszero(weight) && continue
        M.seed_kernel!(ideal_edge_3d(q,speed,g,Tuple(index)...,direction),weight)
        M.pullback_kernel!(a.tape)
    end
    if D == 2 && has_axis_3d(g)
        @inbounds for j in 1:g.cells[2]
            weight = sum(@view out[1,j,:])
            iszero(weight) && continue
            M.seed_kernel!(axis_voltage(q,g,j),weight)
            M.pullback_kernel!(a.tape)
        end
    end
    nothing
end

function ideal_face_vjp_3d!(a,q,g,p,direction::Val{D}) where {D}
    D == 3 && g.cells[3] == 1 && return nothing
    speed = face_arrays(a.speed)[D]
    out = map(f -> face_arrays(f)[D],a.flux)
    @inbounds for index in CartesianIndices(speed)
        weights = ntuple(j -> out[j][index],Val(6))
        iszero(speed[index]) && all(iszero,weights) && continue
        i,j,k = Tuple(index)
        area = M.face_area(g,i,direction)
        flux,signal = ideal_face_3d(q,g,p,i,j,k,direction)
        for f in 1:6
            M.seed_kernel!(flux[f],area*weights[f])
        end
        M.seed_kernel!(signal,speed[index])
        M.pullback_kernel!(a.tape)
    end
    nothing
end

function ideal_rhs_vjp!(bar,a,seed,s,w,g,p,ledger_seed;reuse_rhs=false)
    reuse_rhs || ideal_rhs!(w,s,g,p)
    b = a.base
    l = ledger_seed.exchange
    prepare_spatial_pullback!(b,seed,g,l)
    b.tape.channels = 0
    q = M.mark_primitive_cache!(b,w.base,s,bar)
    speed = M.mark_faces!(b.tape,w.base.speed,b.speed)
    ideal_radial_vjp!(b,q,g,seed)
    poynting_pullback!(b,q,w.base,g,l.poynting)
    projection_transpose!(a,w,g,0.0,false)
    ideal_coupling_vjp!(a,q,w,g,seed,ledger_seed)
    current_transpose!(bar.field,a,w,g)
    for direction in (Val(1),Val(2),Val(3))
        ideal_edge_vjp_3d!(b,q,speed,g,direction)
    end
    for direction in (Val(1),Val(2),Val(3))
        ideal_face_vjp_3d!(b,q,g,p.transport,direction)
    end
    transpose_primitives_3d!(b,s,bar,g,Val(true))
end

function nonideal_terms_vjp!(a,q,w,g,p,ledger_seed)
    currents,b = marked_electrodynamics(a,w)
    tape = a.base.tape
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        V = g.volume[i]
        B = (b[1][index],b[2][index],b[3][index])
        J = cell_current(currents,g,i,j,k)
        cell = M.primitive_at(q,g,i,j,k)
        grad = electron_pressure_gradient(q,g,i,j,k)
        hall,pressure = electric_nonideal(cell,J,B,grad,p)
        Ebar = cell_current(a.projection,g,i,j,k)
        ηbar = cell_current(a.resistance,g,i,j,k)
        η = M.spitzer_resistivity(p.transport,M.electron_temperature(cell,p.transport.fuel))
        for d in 1:3
            M.seed_kernel!(hall[d]+pressure[d],V*Ebar[d])
        end
        M.seed_kernel!(η,V*sum(ηbar))
        M.seed_kernel!(biot_dot(J,hall),-V*ledger_seed.hall_work_J)
        M.seed_kernel!(biot_dot(J,pressure),-V*ledger_seed.biermann_magnetic_work_J)
        M.pullback_kernel!(tape)
    end
    nothing
end

function wall_voltage_vjp!(tape,drive::M.BoundaryDrive,control_bar,e,g,t)
    active = M.BoundaryDrive(drive.basis,M.mark_input!(tape,drive.coefficients,control_bar))
    nr,nz,nφ = g.cells
    @inbounds for k in 1:nφ
        for j in 1:nz
            weight = g.dz*e.z[nr+1,j,k]
            iszero(weight) && continue
            M.seed_kernel!(active(g.z[j],(k-1)*g.dφ,t)[1],weight)
            M.pullback_kernel!(tape)
        end
        for j in 1:nz+1
            active_edge(g,nr,j,Val(1)) || continue
            weight = g.length_φ[end]*e.φ[nr+1,j,k]
            iszero(weight) && continue
            M.seed_kernel!(active(g.zf[j],(k-0.5)*g.dφ,t)[2],weight)
            M.pullback_kernel!(tape)
        end
    end
    nothing
end

wall_voltage_vjp!(tape,drive::ZeroDrive,control_bar,e,g,t) = nothing

wall_feedback_state_vjp!(field_bar,control_bar,drive,e,g,f) = nothing

function wall_feedback_state_vjp!(field_bar,control_bar,drive::BoundWallFeedback3D,e,g,f)
    feedback_voltage_vjp!(field_bar,control_bar,drive,e,g,f)
end

wall_voltage_vjp!(tape,drive::BoundWallFeedback3D,control_bar,e,g,t) = nothing

wall_draw_transpose!(a,w,g,drive,l,primal) = primal.exchange.poynting > 0 ? l.drive_input : 0.0

function wall_draw_transpose!(a,w,g,drive::BoundWallFeedback3D,l,primal)
    nr,nz,nφ = g.cells
    @inbounds for k in 1:nφ, j in 1:nz
        if w.base.poynting.r[nr+1,j,k] < 0
            a.poynting.r[nr+1,j,k] -= l.drive_input
        end
    end
    0.0
end

function nonideal_rhs_vjp!(bar,a,control_bar,seed,s,w,g,p,wall,drive,t,ledger_seed;rhs_ledger=nothing)
    primal = rhs_ledger === nothing ? nonideal_rhs!(w,s,g,p,wall,drive,t) : rhs_ledger
    b = a.base
    l = ledger_seed.exchange
    prepare_spatial_pullback!(b,seed,g,l)
    tape = b.tape
    tape.channels = 0
    q = M.mark_primitive_cache!(b,w.base,s,bar)
    heat = M.mark_faces!(tape,w.base.wall_heat,b.heat)
    flux = ntuple(f -> M.mark_faces!(tape,w.base.flux[f],b.flux[f]),Val(6))
    M.diffusion_source_vjp!(b,q,g,p.transport,seed,flux,heat,l)
    input_seed = wall_draw_transpose!(b,w,g,drive,l,primal)
    poynting_pullback!(b,q,w.base,g,l.poynting+input_seed)
    wall_voltage_vjp!(tape,drive,control_bar,b.emf,g,t)
    wall_feedback_state_vjp!(bar.field,control_bar,drive,b.emf,g,s.field)
    projection_transpose!(a,w,g,l.ohmic+l.ohmic_quadrature,true)
    nonideal_terms_vjp!(a,q,w,g,p,ledger_seed)
    current_transpose!(bar.field,a,w,g)
    M.diffusion_face_vjp!(b,q,g,p.transport,wall,Val(1))
    M.diffusion_face_vjp!(b,q,g,p.transport,wall,Val(2))
    M.diffusion_face_vjp!(b,q,g,p.transport,wall,Val(3))
    transpose_primitives_3d!(b,s,bar,g)
end

struct TrajectoryModel3D{D}
    grid::CylindricalGrid
    physics::TwoFluidPhysics
    wall::ThermalWall
    drive::D
    dt::Float64
end

function integrate_trajectory(initial,m::TrajectoryModel3D,background,steps)
    g = m.grid
    s = M.copy_state!(MHDState(g),initial)
    w = MHD3DWorkspace(g,background)
    l = TwoFluidLedger()
    for j in 0:steps-1
        l += step!(s,w,g,m.physics,m.wall,m.drive,j*m.dt,m.dt)
    end
    s,l
end

mutable struct ReplayCounts
    peak_slots::Int
    advances::Int
end

ReplayCounts() = ReplayCounts(0,0)

function replay_interval!(checkpoints,scratch,depth,start,count,advance!::A,reverse!::R,stats) where {A,R}
    stats.peak_slots = max(stats.peak_slots,depth)
    origin = checkpoints[depth]
    if count == 1
        reverse!(origin,start)
        return nothing
    end
    slots = length(checkpoints)-depth+1
    if slots == 1
        for offset in count-1:-1:1
            M.copy_state!(scratch,origin)
            advance!(scratch,start,offset)
            stats.advances += offset
            reverse!(scratch,start+offset)
        end
        reverse!(origin,start)
        return nothing
    end
    split = M.revolve_split(count,slots)
    checkpoint = checkpoints[depth+1]
    M.copy_state!(checkpoint,origin)
    advance!(checkpoint,start,split)
    stats.advances += split
    replay_interval!(checkpoints,scratch,depth+1,start+split,count-split,advance!,reverse!,stats)
    replay_interval!(checkpoints,scratch,depth,start,split,advance!,reverse!,stats)
    nothing
end

struct StepAdjoint3D
    spatial::SpatialAdjoint3D
    workspace::MHD3DWorkspace
    checkpoints::NTuple{3,MHDState{Float64}}
    scratch::MHDState{Float64}
    first_bar::MHDState{Float64}
    second_bar::MHDState{Float64}
    origin_bar::MHDState{Float64}
    rhs_seed::MHDState{Float64}
    input_bar::MHDState{Float64}
    output_bar::MHDState{Float64}
end

function StepAdjoint3D(g,background)
    StepAdjoint3D(SpatialAdjoint3D(g),MHD3DWorkspace(g,background),
        ntuple(_ -> MHDState(g),Val(3)),ntuple(_ -> MHDState(g),Val(7))...)
end

function scale_state!(out,scale,input)
    @inbounds for (a,b) in zip(M.state_arrays(out),M.state_arrays(input)), i in eachindex(a)
        a[i] = scale*b[i]
    end
    out
end

function ideal_substep_vjp!(out,a,seed,s,g,p,h,ledger_seed)
    w = a.workspace
    b = w.base
    ideal_stages!(s,w,g,p,h)
    tape = a.spatial.base.tape
    M.thermal_component_vjp!(a.second_bar,seed,b.second,tape,g,Val(true))
    scale_state!(a.first_bar,0.5,a.second_bar)
    scale_state!(a.rhs_seed,h/2,a.second_bar)
    rate_ledger_seed = (h/2)*ledger_seed
    ideal_rhs_vjp!(a.first_bar,a.spatial,a.rhs_seed,b.first,w,g,p,rate_ledger_seed;reuse_rhs=true)
    scale_state!(a.origin_bar,0.5,a.second_bar)
    M.axpy_state!(a.origin_bar,1.0,a.first_bar)
    scale_state!(a.rhs_seed,h,a.first_bar)
    ideal_rhs_vjp!(a.origin_bar,a.spatial,a.rhs_seed,b.hyper_origin,w,g,p,rate_ledger_seed)
    M.thermal_component_vjp!(out,a.origin_bar,s,tape,g,Val(false))
end

function nonideal_substep_vjp!(out,a,control,seed,s,m,t,h,ledger_seed)
    g,p,wall,drive = m.grid,m.physics,m.wall,m.drive
    w = a.workspace
    b = w.base
    _,_,last_rate = nonideal_stages!(s,w,g,p,wall,drive,t,h)
    scale_state!(a.second_bar,2/3,seed)
    scale_state!(a.rhs_seed,2h/3,seed)
    nonideal_rhs_vjp!(a.second_bar,a.spatial,control,a.rhs_seed,b.second,w,g,p,wall,drive,t+h/2,(2h/3)*ledger_seed;
        rhs_ledger=last_rate)
    scale_state!(a.first_bar,0.25,a.second_bar)
    scale_state!(a.rhs_seed,h/4,a.second_bar)
    nonideal_rhs_vjp!(a.first_bar,a.spatial,control,a.rhs_seed,b.first,w,g,p,wall,drive,t+h,(h/6)*ledger_seed)
    scale_state!(out,1/3,seed)
    M.axpy_state!(out,0.75,a.second_bar)
    M.axpy_state!(out,1.0,a.first_bar)
    scale_state!(a.rhs_seed,h,a.first_bar)
    nonideal_rhs_vjp!(out,a.spatial,control,a.rhs_seed,s,w,g,p,wall,drive,t,(h/6)*ledger_seed)
end

function reverse_split_step!(out,a,control,seed,s,m,t,ledger_seed,counts)
    g,p,wall,drive,h = m.grid,m.physics,m.wall,m.drive,m.dt
    w = a.workspace
    nh,nd = counts
    δ = (h/2)/nd
    function substep_time(index)
        index < nd ? t+index*δ : t+h/2+(index-nd-nh)*δ
    end
    function advance!(state,start,count)
        for j in start:start+count-1
            if nd <= j < nd+nh
                ideal_substep!(state,w,g,p,h/nh,drive)
            else
                nonideal_substep!(state,w,g,p,wall,drive,substep_time(j),δ)
            end
        end
        nothing
    end
    function reverse!(state,j)
        if nd <= j < nd+nh
            ideal_substep_vjp!(a.input_bar,a,a.output_bar,state,g,p,h/nh,ledger_seed)
        else
            nonideal_substep_vjp!(a.input_bar,a,control,a.output_bar,state,m,substep_time(j),δ,ledger_seed)
        end
        M.copy_state!(a.output_bar,a.input_bar)
        nothing
    end
    M.copy_state!(a.checkpoints[1],s)
    M.copy_state!(a.output_bar,seed)
    replay_interval!(a.checkpoints,a.scratch,1,0,2nd+nh,advance!,reverse!,ReplayCounts())
    M.copy_state!(out,a.output_bar)
end

function background_face_cotangents(g,bar)
    f = FaceFluxes(g)
    cylindrical_axis = has_axis_3d(g)
    φ_factor = cylindrical_axis ? inv(cos(g.dφ/2)) : 1.0
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        for ir in (i,i+1)
            if g.area_r[ir] > 0
                weight = cylindrical_axis ? g.rf[ir]/(g.r[i]*arc_average(g)) : 1.0
                f.r[ir,j,k] += weight*bar[1][index]/(2g.area_r[ir])
            end
        end
        for jz in (j,j+1)
            f.z[i,jz,k] += bar[2][index]/(2g.area_z[i])
        end
        for kφ in (k,next_periodic(k,g.cells[3]))
            f.φ[i,j,kφ] += φ_factor*bar[3][index]/(2g.area_φ)
        end
    end
    f
end

control_cotangents(drive::M.BoundaryDrive) = zeros(size(drive.coefficients))
control_cotangents(::ZeroDrive) = zeros(0,0,0)
control_cotangents(drive::BoundWallFeedback3D) = zeros(size(drive.design.gains))

"""Backpropagate a terminal state and integrated ledger objective through the fixed trajectory.

The objective callback fills the terminal cotangent and returns `(value, ledger_seed)`.
The local derivative follows the CFL subdivision selected by the primal trajectory.
"""
function trajectory_adjoint(initial,m::TrajectoryModel3D,background,steps,objective!::F;
        slots=ndigits(steps;base=2),full_tape=false,snapshot_seeds=nothing) where {F}
    steps > 0 && slots > 0 || throw(ArgumentError("trajectory and checkpoint counts must be positive"))
    full_tape || slots <= 2ndigits(steps;base=2) || throw(ArgumentError("checkpoint slots exceed logarithmic budget"))
    g = m.grid
    a = StepAdjoint3D(g,background)
    checkpoints = [MHDState(g) for _ in 1:(full_tape ? steps : min(slots,steps))]
    scratch,final,bar,input_bar = ntuple(_ -> MHDState(g),Val(4))
    M.copy_state!(checkpoints[1],initial)
    M.copy_state!(final,initial)
    ledger = TwoFluidLedger()
    subdivisions = Vector{NTuple{2,Int}}(undef,steps)
    for j in 0:steps-1
        full_tape && M.copy_state!(checkpoints[j+1],final)
        part,nh,nd = prepare_step!(final,a.workspace,g,m.physics,m.wall,m.drive,j*m.dt,m.dt)
        M.copy_state!(final,a.workspace.base.accepted_state)
        subdivisions[j+1] = (nh,nd)
        ledger += part
    end
    value,ledger_seed = objective!(bar,final,ledger,g)
    control_bar = control_cotangents(m.drive)
    counts = ReplayCounts()
    function advance!(s,start,count)
        for j in start:start+count-1
            nh,nd = subdivisions[j+1]
            attempt_step!(s,a.workspace,g,m.physics,m.wall,m.drive,j*m.dt,m.dt,nh,nd)
            M.copy_state!(s,a.workspace.base.accepted_state)
        end
        nothing
    end
    function reverse!(s,j)
        reverse_split_step!(input_bar,a,control_bar,bar,s,m,j*m.dt,ledger_seed,subdivisions[j+1])
        if snapshot_seeds !== nothing && j in snapshot_seeds.steps
            snapshot_seeds.add_seed!(input_bar,s,j,g)
        end
        M.copy_state!(bar,input_bar)
        nothing
    end
    if full_tape
        counts.peak_slots = steps
        for j in steps:-1:1
            reverse!(checkpoints[j],j-1)
        end
    else
        replay_interval!(checkpoints,scratch,1,0,steps,advance!,reverse!,counts)
    end
    (; value,final,ledger,initial_gradient=bar,wall_gradient=vec(control_bar),
        background_gradient=background_face_cotangents(g,a.spatial.background),
        peak_slots=counts.peak_slots,recomputed_steps=counts.advances)
end

function coil_trajectory_adjoint(initial,m,layout,x,steps,objective!;kwargs...)
    coil = L5Alpha.prepare_field(L5Alpha.windings(layout,x))
    background = project_background(coil,m.grid)
    run = trajectory_adjoint(initial,m,background,steps,objective!;kwargs...)
    (; run...,coil_gradient=background_vjp(layout,coil,m.grid,run.background_gradient))
end

function trajectory_memory_payload(nr,nz,nφ,slots;steps=512)
    cell = sizeof(Float64)*nr*nz*nφ
    faces = sizeof(Float64)*((nr+1)*nz*nφ+nr*(nz+1)*nφ+nr*nz*nφ)
    edges = sizeof(Float64)*(nr*(nz+1)*nφ+(nr+1)*nz*nφ+(nr+1)*(nz+1)*nφ)
    state = 6cell+faces
    primal = 20state+12cell+10faces+5edges
    kernel_tape = (sizeof(M.KernelNode)+sizeof(Float64))*max(4096,256nφ)+64sizeof(Int)
    spatial_reverse = 12cell+10faces+4edges+kernel_tape
    local_replay = 14state
    checkpoints = slots*state
    # The supplied face field, the result cotangent and the potential projector
    # may coexist with the trajectory at return. Include them in the upper bound.
    retained_inputs_and_result = 2faces+edges
    subdivisions = sizeof(NTuple{2,Int})*steps
    payload = primal+spatial_reverse+local_replay+checkpoints+retained_inputs_and_result+subdivisions
    (; state_bytes=state,primal_step_workspace_bytes=primal,spatial_reverse_bytes=spatial_reverse,
        local_replay_bytes=local_replay,checkpoint_bytes=checkpoints,subdivision_schedule_bytes=subdivisions,payload_bytes=payload)
end

function replay_advances(steps,slots)
    steps <= 1 && return 0
    slots == 1 && return (steps*(steps-1))÷2
    split = M.revolve_split(steps,slots)
    split+replay_advances(split,slots)+replay_advances(steps-split,slots-1)
end

function v100_scaling_projection(;steps=512)
    slots = ndigits(steps;base=2)
    probe = CylindricalGrid(4,4,12;rmin=0.35)
    measured = Base.summarysize(StepAdjoint3D(probe,FaceFluxes(probe)))
    probe_prediction = trajectory_memory_payload(probe.cells...,slots;steps)
    rows = map(((64,64,32),(128,128,64))) do dims
        memory = trajectory_memory_payload(dims...,slots;steps)
        allowance = 64*1024^2
        peak = memory.payload_bytes+allowance
        (; cells=collect(dims),memory...,allocation_overhead_allowance_bytes=allowance,
           projected_peak_bytes=peak,projected_peak_GB=peak/1e9,passed=peak < 8e9,
           cpu_launch_command="julia --threads=auto --project=. scripts/run_l5_alpha2b.jl D1 "*join(dims," "))
    end
    (; steps,slots,measured_cpu_step_adjoint_bytes=measured,
       probe_predicted_trajectory_payload_bytes=probe_prediction.payload_bytes,
       recomputed_steps=replay_advances(steps,slots),
       forward_replay_multiplier=1+replay_advances(steps,slots)/steps,
       basis="Float64 array and checkpoint sizes with an allocation-overhead allowance",
       gpu_execution_measured=false,v100_capacity_GB=32.0,rows=collect(rows),passed=all(row -> row.passed,rows))
end
