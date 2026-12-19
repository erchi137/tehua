struct HybridModel{D,W}
    mhd::MHD3D.TrajectoryModel3D{D}
    particle_wall::W
    collisions::Collisions
    seed::UInt64
end

function HybridModel(mhd;particle_wall=HardWall(),collisions=Collisions(),seed=0)
    isfinite(mhd.dt) && mhd.dt > 0 || throw(ArgumentError("time step must be positive"))
    HybridModel(mhd,particle_wall,collisions,UInt64(seed))
end

struct MarkerExchange{T}
    x::NTuple{3,T}
    em::NTuple{3,T}
    drag::NTuple{3,T}
    external::NTuple{3,T}
    current::NTuple{3,T}
    em_energy::T
    drag_energy::T
    ion_fraction::T
    charge::T
    wall::NTuple{4,T}
end

const NO_MARKER_EXCHANGE = MarkerExchange(ntuple(_ -> (0.0,0.0,0.0),Val(5))...,
    0.0,0.0,0.0,0.0,(0.0,0.0,0.0,0.0))

struct HybridWorkspace
    mhd::MHD3D.MHD3DWorkspace
    working::MHD.MHDState{Float64}
    particles::Particles
    exchanges::Vector{MarkerExchange{Float64}}
    magnetic::NTuple{3,Array{Float64,3}}
    coil::NTuple{3,Array{Float64,3}}
    electric::NTuple{3,Array{Float64,3}}
    bulk::NTuple{6,Array{Float64,3}}
    current::NTuple{3,Array{Float64,3}}
    charge::Array{Float64,3}
    heat_e::Array{Float64,3}
    heat_i::Array{Float64,3}
    sinφ::Vector{Float64}
    cosφ::Vector{Float64}
end

function HybridWorkspace(g,background,p::Particles;measure_wall=false)
    vector() = ntuple(_ -> zeros(g.cells),Val(3))
    angles = [(k-0.5)*g.dφ for k in 1:g.cells[3]]
    HybridWorkspace(MHD3D.MHD3DWorkspace(g,background;measure_wall),MHD.MHDState(g),copy(p),
        fill(NO_MARKER_EXCHANGE,length(p)),vector(),vector(),vector(),
        ntuple(_ -> zeros(g.cells),Val(6)),vector(),zeros(g.cells),zeros(g.cells),
        zeros(g.cells),sin.(angles),cos.(angles))
end

struct HybridLedger
    fluid::MHD3D.TwoFluidLedger
    wall::NTuple{4,Float64}
    external_impulse::Vec3
    external_torque::Float64
    electron_heat_J::Float64
    ion_heat_J::Float64
    electromagnetic_work_J::Float64
end

HybridLedger() = HybridLedger(MHD3D.TwoFluidLedger(),(0.0,0.0,0.0,0.0),
    (0.0,0.0,0.0),0.0,0.0,0.0,0.0)

function Base.:+(a::HybridLedger,b::HybridLedger)
    HybridLedger(a.fluid+b.fluid,map(+,a.wall,b.wall),map(+,a.external_impulse,b.external_impulse),
        a.external_torque+b.external_torque,a.electron_heat_J+b.electron_heat_J,
        a.ion_heat_J+b.ion_heat_J,a.electromagnetic_work_J+b.electromagnetic_work_J)
end

@inline to_cartesian(v,s,c) = (c*v[1]-s*v[3],s*v[1]+c*v[3],v[2])
@inline to_cylindrical(v,s,c) = (c*v[1]+s*v[2],v[3],-s*v[1]+c*v[2])

@inline function set_cell!(arrays::NTuple{N},index,values::NTuple{N}) where {N}
    @inbounds for d in 1:N
        arrays[d][index] = values[d]
    end
    nothing
end

function prepare_fields!(w,s,g,physics,wall_voltage,t)
    m = w.mhd
    cached = MHD3D.cache_3d!(m.base.primitives,s,g)
    # Reuse the staggered nonideal Ohm law and the voltage boundary through
    # the same dual-grid interpolation used by the fluid operator.
    MHD3D.nonideal_electric!(m,cached,g,physics,wall_voltage,t)
    emf = m.base.emf
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        sn,cs = w.sinφ[k],w.cosφ[k]
        q = MHD.primitive_at(cached,g,i,j,k)
        b0 = MHD3D.background_at(m,i,j,k)
        b = map(+,q.b,b0)
        set_cell!(w.coil,index,to_cartesian(b0,sn,cs))
        set_cell!(w.magnetic,index,to_cartesian(b,sn,cs))
        jp = MHD3D.upper_axial_edge(g,j)
        wr = MHD3D.radial_left_weight(g,i)
        er = MHD3D.reconstruct_current(emf.r,g,i,j,k,Val(1))/g.dr
        ez = MHD3D.reconstruct_current(emf.z,g,i,j,k,Val(2))/g.dz
        eφ = (1-wr)*(emf.φ[i+1,j,k]+emf.φ[i+1,jp,k])/(2g.length_φ[i+1])
        if g.length_φ[i] > 0
            eφ += wr*(emf.φ[i,j,k]+emf.φ[i,jp,k])/(2g.length_φ[i])
        end
        nonideal = to_cartesian((er,ez,eφ),sn,cs)
        cart_v = to_cartesian(q.v,sn,cs)
        electric = boris_add_scaled(nonideal,-1.0,boris_cross(cart_v,to_cartesian(b,sn,cs)))
        set_cell!(w.electric,index,electric)
        fuel=physics.transport.fuel
        set_cell!(w.bulk,index,(cart_v...,q.ρ/fuel.effective_mass_kg,MHD.electron_temperature(q,fuel),MHD.ion_temperature(q,fuel)))
    end
    nothing
end

@inline function terminal_marker!(p,index,x,v,m)
    store_particle!(p,index,x,v,0.0)
    MarkerExchange(NO_MARKER_EXCHANGE.x,NO_MARKER_EXCHANGE.em,NO_MARKER_EXCHANGE.drag,
        NO_MARKER_EXCHANGE.external,NO_MARKER_EXCHANGE.current,0.0,0.0,0.0,0.0,inventory_at(x,v,m))
end

@inline hit_time(::HardWall,g,x,v,h) = first_hit(g,x,v,h)
@inline hit_time(::SoftWall,g,x,v,h) = Inf
@inline loss_fraction(::HardWall,g,x,h,hit) = Float64(isfinite(hit))
@inline loss_fraction(w::SoftWall,g,x,h,hit) = wall_loss_fraction(w,g,x,h)

@inline function marker_step!(p,w,model,g,index,h,step)
    iszero(p.active[index]) && return NO_MARKER_EXCHANGE
    x,v,n = position(p,index),velocity(p,index),p.weight[index]
    wall = model.particle_wall
    mass = n*p.species.mass_kg
    hit_before = hit_time(wall,g,x,v,h/2)
    if isfinite(hit_before)
        return terminal_marker!(p,index,boris_add_scaled(x,hit_before,v),v,mass)
    end
    last,out,weight,exchange = marker_exchange(w,model,g,x,v,n,p.species,h,step,index)
    store_particle!(p,index,last,out,weight)
    exchange
end

@inline function marker_exchange(w,model,g,x,v,n,species,h,step,index)
    wall = model.particle_wall
    mass = n*species.mass_kg
    midpoint = wrap_z(g,boris_add_scaled(x,h/2,v))
    s = stencil(g,midpoint)
    B = gather_cells(w.magnetic,g,s)
    E = gather_cells(w.electric,g,s)
    B0 = gather_cells(w.coil,g,s)
    background = gather_cells(w.bulk,g,s)
    u = (background[1],background[2],background[3])
    charge = n*species.charge_C
    after_em,_ = Orbits.boris_kick(_ -> B,_ -> E,midpoint,v,h*species.charge_C/(2species.mass_kg))
    mean_v = boris_scaled(0.5,boris_add_scaled(v,1.0,after_em))
    external = boris_scaled(h*charge,boris_cross(mean_v,B0))
    em = boris_add_scaled(boris_scaled(mass,boris_add_scaled(v,-1.0,after_em)),1.0,external)
    after_drag,ion_fraction = if !iszero(charge) && (model.collisions.slowing || model.collisions.scattering)
        collide(after_em,u,background[4],background[5],background[6],species,
            model.mhd.physics.transport.coulomb_log,model.collisions,h,
            scattering_reference(model.seed,step,index))
    else
        after_em,zero(n)
    end
    drag = boris_scaled(mass,boris_add_scaled(after_em,-1.0,after_drag))
    em_energy = 0.5*boris_dot(boris_add_scaled(after_em,1.0,v),
        boris_scaled(mass,boris_add_scaled(v,-1.0,after_em)))
    drag_energy = 0.5*boris_dot(boris_add_scaled(after_em,1.0,after_drag),drag)
    hit_after = hit_time(wall,g,midpoint,after_drag,h/2)
    last = wrap_z(g,boris_add_scaled(midpoint,min(h/2,hit_after),after_drag))
    loss = loss_fraction(wall,g,last,h,hit_after)
    exchange = MarkerExchange{typeof(n)}(midpoint,em,drag,external,boris_scaled(charge,mean_v),em_energy,drag_energy,
        ion_fraction,charge,inventory_at(last,after_drag,mass*loss))
    last,after_drag,n*(1-loss),exchange
end

@inline function fluid_momentum!(s,w,g,i,j,k,x,dp,scale)
    sn,cs = w.sinφ[k],w.cosφ[k]
    s.radial_momentum[i,j,k] += scale*(cs*dp[1]+sn*dp[2])
    s.axial_momentum[i,j,k] += scale*dp[3]
    # Deposit the marker's axial angular impulse as a conserved density.
    # Replacing its lever arm with a cell center would violate the torque ledger.
    s.angular_momentum[i,j,k] += scale*angular_z(x,dp)
    nothing
end

@inline function momentum_density(s,g,i,j,k)
    (s.radial_momentum[i,j,k],s.axial_momentum[i,j,k],s.angular_momentum[i,j,k]/g.r[i])
end

@inline function deposit_marker!(s,w,g,r::MarkerExchange)
    weights = stencil(g,r.x)
    foreach_weight(weights,g.cells[3]) do i,j,k,weight
        factor = weight/g.volume[i]
        fluid_momentum!(s,w,g,i,j,k,r.x,r.em,factor)
        before = momentum_density(s,g,i,j,k)
        fluid_momentum!(s,w,g,i,j,k,r.x,r.drag,factor)
        after = momentum_density(s,g,i,j,k)
        bulk_change = 0.5*boris_dot(map(+,after,before),map(-,after,before))/s.mass[i,j,k]
        heat = factor*r.drag_energy-bulk_change
        ion = r.ion_fraction*heat
        s.energy[i,j,k] += factor*(r.drag_energy+r.em_energy)
        s.ion_energy[i,j,k] += ion
        w.heat_i[i,j,k] += ion
        w.heat_e[i,j,k] += heat-ion
        for d in 1:3
            w.current[d][i,j,k] += factor*r.current[d]
        end
        w.charge[i,j,k] += factor*r.charge
    end
    nothing
end

# Subtract the fast charge current from the total Ampère current in the
# bulk Ohm law and advance its contribution with the existing CT operator.
# The conducting boundary admits no electric work from this correction.
# At fixed cell total energy the magnetic increment exchanges energy with
# the electron residual through the same discrete magnetic-energy metric.
function fast_current_induction!(s,w,g,physics,h)
    m = w.mhd
    MHD3D.clear_edges!(m.projected)
    MHD3D.clear_edges!(m.base.emf)
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        B = ntuple(d -> w.magnetic[d][index],Val(3))
        J = ntuple(d -> w.current[d][index],Val(3))
        n = w.bulk[4][index]
        η = MHD.spitzer_resistivity(physics.transport,w.bulk[5][index])
        E = boris_add_scaled(boris_scaled(-η,J),-physics.hall/(MHD.e_charge*n),boris_cross(J,B))
        MHD3D.project_cell_electric!(m.projected,g,i,j,k,to_cylindrical(E,w.sinφ[k],w.cosφ[k]))
    end
    MHD3D.add_projected_electric!(m,g,false)
    MHD3D.close_periodic_edges!(m.base.emf,g)
    MHD.faraday!(m.base.slope.field,m.base.emf,g)
    @inbounds for (a,b) in zip(MHD.face_arrays(s.field),MHD.face_arrays(m.base.slope.field)), i in eachindex(a)
        a[i] += h*b[i]
    end
    nothing
end

function integrated_density(a,g)
    total = 0.0
    @inbounds for index in CartesianIndices(g.cells)
        total += g.volume[index[1]]*a[index]
    end
    total
end

function particle_substep!(s,p,w,model,t,h,step; threaded=true)
    m = model.mhd
    g = m.grid
    for a in (w.current...,w.charge,w.heat_e,w.heat_i)
        fill!(a,0.0)
    end
    isempty(p.weight) && return HybridLedger()
    prepare_fields!(w,s,g,m.physics,m.drive,t+h/2)
    # Per-marker exchanges have disjoint ownership even when Julia migrates
    # a task between workers. Reduce in marker order, independent of workers.
    if threaded && Threads.nthreads() > 1
        Threads.@threads for i in eachindex(w.exchanges)
            @inbounds w.exchanges[i] = marker_step!(p,w,model,g,i,h,step)
        end
    else
        @inbounds for i in eachindex(w.exchanges)
            w.exchanges[i] = marker_step!(p,w,model,g,i,h,step)
        end
    end
    wall = (0.0,0.0,0.0,0.0)
    impulse = (0.0,0.0,0.0)
    torque,work = 0.0,0.0
    for r in w.exchanges
        r === NO_MARKER_EXCHANGE && continue
        iszero(r.charge) || deposit_marker!(s,w,g,r)
        wall = map(+,wall,r.wall)
        impulse = map(+,impulse,r.external)
        torque += angular_z(r.x,r.external)
        work -= r.em_energy
    end
    fast_current_induction!(s,w,g,m.physics,h)
    MHD.check_state(s,g,:hybrid_exchange)
    electron = integrated_density(w.heat_e,g)
    ion = integrated_density(w.heat_i,g)
    HybridLedger(MHD3D.TwoFluidLedger(),wall,impulse,torque,electron,ion,work)
end

"""Advance one coupled step. Only accepted fluid and particle states are copied back."""
function hybrid_step!(s,p,w,model,step;threaded=true,fluid_solver::Symbol=:ssp_rk3)
    m = model.mhd
    length(p) == length(w.particles) && p.species === w.particles.species ||
        throw(ArgumentError("workspace marker layout does not match the state"))
    g,h = m.grid,m.dt
    t = (step-1)*h
    fluid = MHD.copy_state!(w.working,s)
    particles = copy_particles!(w.particles,p)
    fluid_solver in (:ssp_rk3,:backward_euler) || throw(ArgumentError("unsupported Hybrid fluid solver"))
    first = MHD3D.step!(fluid,w.mhd,g,m.physics,m.wall,m.drive,t,h/2;nonideal_solver=fluid_solver)
    exchange = particle_substep!(fluid,particles,w,model,t,h,step;threaded)
    last = MHD3D.step!(fluid,w.mhd,g,m.physics,m.wall,m.drive,t+h/2,h/2;nonideal_solver=fluid_solver)
    MHD.copy_state!(s,fluid)
    copy_particles!(p,particles)
    HybridLedger(first+last,exchange.wall,exchange.external_impulse,exchange.external_torque,
        exchange.electron_heat_J,exchange.ion_heat_J,exchange.electromagnetic_work_J)
end

function hybrid_trajectory(initial,launches,model,background,steps;threaded=true)
    steps >= 0 || throw(ArgumentError("step count must be nonnegative"))
    g = model.mhd.grid
    s = MHD.copy_state!(MHD.MHDState(g),initial)
    p = copy(launches)
    w = HybridWorkspace(g,background,p)
    ledger = HybridLedger()
    for step in 1:steps
        ledger += hybrid_step!(s,p,w,model,step;threaded)
    end
    (;state=s,particles=p,ledger)
end

function hybrid_inventory(s,p,g)
    fluid = MHD.inventory(s,g)
    fast = particle_inventory(p)
    (total=map(+,fluid.total,fast.total),scale=map(+,fluid.scale,fast.scale))
end

function external_transfers(ledger)
    l = ledger.fluid.exchange
    (l.mass-ledger.wall[1],
     l.axial_momentum+ledger.fluid.coil_force_Ns[3]+ledger.external_impulse[3]-ledger.wall[2],
     l.angular_momentum+ledger.fluid.coil_torque_Nms+ledger.external_torque-ledger.wall[3],
     l.fluid_energy+l.poynting-l.wall_heat-l.radiation-ledger.wall[4])
end

function hybrid_defects(initial,final,ledger)
    external = external_transfers(ledger)
    scales = map((a,b,d) -> max(a,b,abs(d)),initial.scale,final.scale,external)
    map((a,b,d,s) -> iszero(s) ? abs(b-a-d) : abs(b-a-d)/s,initial.total,final.total,external,scales)
end
