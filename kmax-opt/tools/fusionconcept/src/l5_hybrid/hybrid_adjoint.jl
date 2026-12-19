# Reuse the local scalar tape used by the read-only MHD pullbacks. PIC's
# additional primitives register their analytic derivatives here.
const K = MHD.KernelScalar
const unary = MHD.record_unary
const binary = MHD.record_binary

Base.convert(::Type{K},x::Real) = K(x)
Base.convert(::Type{K},x::K) = x
Base.iszero(x::K) = iszero(x.value)
Base.:<(a::K,b::Real) = a.value < b
Base.:<(a::Real,b::K) = a < b.value
Base.:<(a::K,b::K) = a.value < b.value
Base.:<=(a::K,b::Real) = a.value <= b
Base.:<=(a::Real,b::K) = a <= b.value
Base.:<=(a::K,b::K) = a.value <= b.value
Base.isless(a::K,b::Real) = isless(a.value,b)
Base.isless(a::Real,b::K) = isless(a,b.value)
Base.isless(a::K,b::K) = isless(a.value,b.value)
Base.abs(x::K) = unary(x,abs(x.value),sign(x.value))
Base.inv(x::K) = 1.0/x
Base.:^(x::K,n::Integer) = iszero(n) ? K(1.0) : unary(x,x.value^n,n*x.value^(n-1))
Base.exp(x::K) = unary(x,exp(x.value),exp(x.value))
Base.expm1(x::K) = unary(x,expm1(x.value),exp(x.value))
Base.floor(::Type{Int},x::K) = floor(Int,x.value)
Base.mod(x::K,y::Float64) = unary(x,mod(x.value,y),1.0)
Base.max(a::Real,b::K) = a > b.value ? K(a) : b
Base.max(a::K,b::Real) = max(b,a)
Base.clamp(x::K,lo::Float64,hi::Float64) = x.value < lo ? K(lo) : x.value > hi ? K(hi) : x
Base.hypot(x::K,y::K) = tracked_hypot(x,y)

@inline function tracked_hypot(x,y)
    r = hypot(x.value,y.value)
    iszero(r) && return K(0.0)
    binary(x,y,r,x.value/r,y.value/r)
end

@inline function Base.atan(y::K,x::K)
    r² = x.value^2+y.value^2
    binary(y,x,atan(y.value,x.value),x.value/r²,-y.value/r²)
end

@inline collision_erf(x::K) = unary(x,collision_erf(x.value),2exp(-x.value^2)/sqrt(π))

function tracked_arrays(tape,primals,bars)
    map(primals,bars) do a,b
        # Materialize each independent node once. Mutations below replace the
        # current value at each location while preserving earlier dependencies.
        collect(MHD.mark_input!(tape,a,b))
    end
end

particle_cotangents(p) = ntuple(_ -> zeros(length(p),1,1),Val(7))

function tracked_step_storage(tape,s,p,w,m,fluid_bar,particle_bar,background_bar,control_bar)
    g = m.grid
    data = tracked_arrays(tape,MHD.state_arrays(s),MHD.state_arrays(fluid_bar))
    field = MHD.FaceFluxes(data[7:9]...)
    state = MHD.MHDState(data[1:6]...,field)
    marker_primals = map(a -> reshape(a,length(a),1,1),particle_arrays(p)[1:7])
    markers = tracked_arrays(tape,marker_primals,particle_bar)
    background = tracked_arrays(tape,w.mhd.background,background_bar)
    drive = active_drive(tape,m.drive,control_bar)
    mhd = (;base=(;primitives=MHD.primitive_storage(g,K),emf=MHD.EdgeVoltages(g,K),
            slope=(;field=MHD.FaceFluxes(g,K))),
        background,magnetic_bar=MHD.FaceFluxes(g,K),dual_volume=w.mhd.dual_volume,
        current=MHD.EdgeVoltages(g,K),projected=MHD.EdgeVoltages(g,K),resistance=MHD.EdgeVoltages(g,K))
    vector() = ntuple(_ -> zeros(K,g.cells),Val(3))
    buf = (;mhd,magnetic=vector(),coil=vector(),electric=vector(),bulk=ntuple(_ -> zeros(K,g.cells),Val(6)),
        current=vector(),charge=zeros(K,g.cells),heat_e=zeros(K,g.cells),heat_i=zeros(K,g.cells),
        sinφ=w.sinφ,cosφ=w.cosφ)
    (;state,markers,drive,buf)
end

active_drive(tape,m::MHD.BoundaryDrive,bar) =
    MHD.BoundaryDrive(m.basis,MHD.mark_input!(tape,m.coefficients,bar))
active_drive(tape,m::MHD.ZeroDrive,bar) = m

function particle_vjp!(fluid_bar,particle_bar,background_bar,control_bar,fluid_seed,particle_seed,ledger_seed,
        s,p,w::HybridWorkspace,model,t,step,tape,core)
    m = model.mhd
    g,h = m.grid,m.dt
    if isempty(p.weight)
        MHD.copy_state!(fluid_bar,fluid_seed)
        return nothing
    end
    MHD.clear_arrays!(MHD.state_arrays(fluid_bar))
    foreach(a -> fill!(a,0.0),particle_bar)
    tape.channels = 0
    active = tracked_step_storage(tape,s,p,w,m,fluid_bar,particle_bar,background_bar,control_bar)
    state,markers,buf = active.state,active.markers,active.buf
    prepare_fields!(buf,state,g,m.physics,active.drive,t+h/2)
    @inbounds for i in eachindex(p.weight)
        if iszero(p.active[i])
            for d in 1:7
                MHD.seed_kernel!(markers[d][i],particle_seed[d][i])
            end
            continue
        end
        x,v = ntuple(d -> markers[d][i],Val(3)),ntuple(d -> markers[d+3][i],Val(3))
        last,out,weight,exchange = Base.@noinline marker_exchange(buf,model,g,x,v,markers[7][i],p.species,h,step,i)
        for d in 1:3
            MHD.seed_kernel!(last[d],particle_seed[d][i])
            MHD.seed_kernel!(out[d],particle_seed[d+3][i])
            MHD.seed_kernel!(exchange.external[d],ledger_seed.external_impulse[d])
        end
        MHD.seed_kernel!(weight,particle_seed[7][i])
        MHD.seed_kernel!(angular_z(exchange.x,exchange.external),ledger_seed.external_torque)
        MHD.seed_kernel!(-exchange.em_energy,ledger_seed.electromagnetic_work_J)
        for d in 1:4
            MHD.seed_kernel!(exchange.wall[d],ledger_seed.wall[d])
        end
        iszero(exchange.charge) || deposit_marker!(state,buf,g,exchange)
    end
    fast_current_induction!(state,buf,g,m.physics,h)
    MHD.seed_kernel!(weighted_heat(buf.heat_e,g,core),ledger_seed.electron_heat_J)
    MHD.seed_kernel!(weighted_heat(buf.heat_i,g,core),ledger_seed.ion_heat_J)
    for (output,seed) in zip(MHD.state_arrays(state),MHD.state_arrays(fluid_seed)), i in eachindex(seed)
        MHD.seed_kernel!(output[i],seed[i])
    end
    MHD.pullback_kernel!(tape)
    nothing
end

weighted_heat(heat,g,::Nothing) = integrated_density(heat,g)
function weighted_heat(heat,g,core)
    total = zero(eltype(heat))
    for i in eachindex(heat,core)
        iszero(core[i]) || (total += core[i]*heat[i])
    end
    total
end

objective_ledger(ledger,w,g,::Nothing) = ledger
function objective_ledger(ledger,w,g,core)
    HybridLedger(ledger.fluid,ledger.wall,ledger.external_impulse,ledger.external_torque,
        weighted_heat(w.heat_e,g,core),weighted_heat(w.heat_i,g,core),ledger.electromagnetic_work_J)
end

struct HybridSnapshot
    fluid::MHD.MHDState{Float64}
    particles::Particles
end

function copy_snapshot!(destination,source)
    MHD.copy_state!(destination.fluid,source.fluid)
    copy_particles!(destination.particles,source.particles)
    destination
end

function snapshot(g,s,p)
    HybridSnapshot(MHD.copy_state!(MHD.MHDState(g),s),copy(p))
end

function replay_hybrid!(checkpoints,scratch,depth,start,count,advance!,reverse!,stats)
    stats.peak_slots = max(stats.peak_slots,depth)
    origin = checkpoints[depth]
    if count == 1
        reverse!(origin,start)
        return nothing
    end
    slots = length(checkpoints)-depth+1
    if slots == 1
        for offset in count-1:-1:1
            copy_snapshot!(scratch,origin)
            advance!(scratch,start,offset)
            stats.advances += offset
            reverse!(scratch,start+offset)
        end
        reverse!(origin,start)
        return nothing
    end
    split = MHD.revolve_split(count,slots)
    mid = checkpoints[depth+1]
    copy_snapshot!(mid,origin)
    advance!(mid,start,split)
    stats.advances += split
    replay_hybrid!(checkpoints,scratch,depth+1,start+split,count-split,advance!,reverse!,stats)
    replay_hybrid!(checkpoints,scratch,depth,start,split,advance!,reverse!,stats)
    nothing
end

function pic_step_tape(g,p)
    tape = MHD.KernelTape(g.cells[3])
    # A marker has a 4³ support plus the folded near-axis ring. Keep only
    # the tape for one PIC substep, independent of trajectory length.
    entries = 8192+(4400+450g.cells[3])*length(p)+600prod(g.cells)
    resize!(tape.nodes,entries)
    resize!(tape.weights,entries)
    tape
end

"""Discrete adjoint of the hybrid split trajectory on the smooth-wall branch.

The objective fills the terminal fluid and marker cotangents and returns its
value and a seed for the additive trajectory ledger. The stored states are
joint fluid/particle checkpoints. A local tape is reused for each PIC step.
"""
function hybrid_adjoint(initial,p,model,background,steps,objective!;
        slots=ndigits(steps;base=2),full_tape=false,threaded=true,core=nothing)
    steps > 0 && slots > 0 || throw(ArgumentError("positive step and checkpoint counts needed"))
    full_tape || slots <= 2ndigits(steps;base=2) || throw(ArgumentError("checkpoint budget is not logarithmic"))
    model.particle_wall isa SoftWall || throw(ArgumentError("adjoint requires a smooth particle wall"))
    m = model.mhd
    g,h = m.grid,m.dt
    half = MHD3D.TrajectoryModel3D(g,m.physics,m.wall,m.drive,h/2)
    w = HybridWorkspace(g,background,p)
    a = MHD3D.StepAdjoint3D(g,background)
    tape = pic_step_tape(g,p)
    checkpoints = [snapshot(g,initial,p) for _ in 1:(full_tape ? steps : min(slots,steps))]
    final,scratch,mid = ntuple(_ -> snapshot(g,initial,p),Val(3))
    pre_pic = MHD.MHDState(g)
    bar,before_pic,before_last = ntuple(_ -> MHD.MHDState(g),Val(3))
    pbar,pinput = particle_cotangents(p),particle_cotangents(p)
    control = MHD3D.control_cotangents(m.drive)
    ledger = HybridLedger()
    for j in 1:steps
        full_tape && copy_snapshot!(checkpoints[j],final)
        part = hybrid_step!(final.fluid,final.particles,w,model,j;threaded)
        ledger += objective_ledger(part,w,g,core)
    end
    value,ledger_seed = objective!(bar,pbar,final,ledger,g)
    stats = MHD3D.ReplayCounts()
    function advance!(state,start,count)
        for j in start:start+count-1
            hybrid_step!(state.fluid,state.particles,w,model,j;threaded)
        end
        nothing
    end
    function reverse!(state,j)
        t = (j-1)*h
        first = MHD3D.prepare_step!(state.fluid,w.mhd,g,m.physics,m.wall,m.drive,t,h/2)
        MHD.copy_state!(pre_pic,w.mhd.base.accepted_state)
        MHD.copy_state!(mid.fluid,pre_pic)
        copy_particles!(mid.particles,state.particles)
        particle_substep!(mid.fluid,mid.particles,w,model,t,h,j;threaded)
        last = MHD3D.prepare_step!(mid.fluid,w.mhd,g,m.physics,m.wall,m.drive,t+h/2,h/2)
        MHD3D.reverse_split_step!(before_last,a,control,bar,mid.fluid,half,t+h/2,ledger_seed.fluid,last[2:3])
        particle_vjp!(before_pic,pinput,a.spatial.background,control,before_last,pbar,ledger_seed,
            pre_pic,state.particles,w,model,t,j,tape,core)
        MHD3D.reverse_split_step!(bar,a,control,before_pic,state.fluid,half,t,ledger_seed.fluid,first[2:3])
        foreach(copyto!,pbar,pinput)
        nothing
    end
    if full_tape
        stats.peak_slots = length(checkpoints)
        for j in steps:-1:1
            reverse!(checkpoints[j],j)
        end
    else
        replay_hybrid!(checkpoints,scratch,1,1,steps,advance!,reverse!,stats)
    end
    (;value,final,ledger,initial_fluid_gradient=bar,initial_particle_gradient=pbar,
        background_gradient=MHD3D.background_face_cotangents(g,a.spatial.background),wall_gradient=vec(control),
        peak_slots=stats.peak_slots,recomputed_steps=stats.advances)
end

function coil_hybrid_adjoint(initial,p,model,layout,parameters,steps,objective!;kwargs...)
    prepared = Orbits.prepare_field(Orbits.windings(layout,parameters))
    g = model.mhd.grid
    background = MHD3D.project_background(prepared,g)
    run = hybrid_adjoint(initial,p,model,background,steps,objective!;kwargs...)
    (;run...,coil_gradient=MHD3D.background_vjp(layout,prepared,g,run.background_gradient))
end
