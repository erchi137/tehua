# Each pointwise stencil records only its own scalar pullback. The tape is
# cleared between sites. Spatial coupling is handled by explicit transposes
# of the finite-volume and CT incidence operators.
struct KernelNode
    first::Int32
    second::Int32
    first_weight::Float64
    second_weight::Float64
    channel::Int32
    index::Int32
end

mutable struct KernelTape
    nodes::Vector{KernelNode}
    weights::Vector{Float64}
    destinations::Vector{Array{Float64,3}}
    channels::Int
    length::Int
end

function KernelTape(nφ)
    capacity = max(4096,256nφ)
    KernelTape(Vector{KernelNode}(undef,capacity), zeros(capacity),
        Vector{Array{Float64,3}}(undef,64),0,0)
end

const CONSTANT_TAPE = KernelTape(KernelNode[],Float64[],Array{Float64,3}[],0,0)

struct KernelScalar <: Real
    value::Float64
    tape::KernelTape
    node::Int32
end

KernelScalar(v::Real) = KernelScalar(Float64(v),CONSTANT_TAPE,Int32(0))
Base.zero(::Type{KernelScalar}) = KernelScalar(0.0)
Base.zero(::KernelScalar) = zero(KernelScalar)

@inline function record!(tape::KernelTape,node,value)
    index = tape.length+1
    index <= length(tape.nodes) || error("pointwise MHD pullback exceeded its tape capacity")
    tape.length = index
    @inbounds tape.nodes[index] = node
    @inbounds tape.weights[index] = 0.0
    KernelScalar(value,tape,Int32(index))
end

@inline function record_unary(x,value,weight)
    x.node == 0 && return KernelScalar(value)
    record!(x.tape,KernelNode(x.node,0,weight,0.0,0,0),value)
end

@inline function record_binary(x,y,value,dx,dy)
    x.node == 0 && y.node == 0 && return KernelScalar(value)
    tape = x.node == 0 ? y.tape : x.tape
    record!(tape,KernelNode(x.node,y.node,dx,dy,0,0),value)
end

@inline Base.:+(x::KernelScalar,y::KernelScalar) =
    record_binary(x,y,x.value+y.value,1.0,1.0)
@inline Base.:+(x::KernelScalar,y::Real) = record_unary(x,x.value+y,1.0)
@inline Base.:+(x::Real,y::KernelScalar) = y+x
@inline Base.:-(x::KernelScalar,y::KernelScalar) =
    record_binary(x,y,x.value-y.value,1.0,-1.0)
@inline Base.:-(x::KernelScalar,y::Real) = record_unary(x,x.value-y,1.0)
@inline Base.:-(x::Real,y::KernelScalar) = record_unary(y,x-y.value,-1.0)
@inline Base.:-(x::KernelScalar) = record_unary(x,-x.value,-1.0)
@inline Base.:*(x::KernelScalar,y::KernelScalar) =
    record_binary(x,y,x.value*y.value,y.value,x.value)
@inline Base.:*(x::KernelScalar,y::Real) = record_unary(x,x.value*y,Float64(y))
@inline Base.:*(x::Real,y::KernelScalar) = y*x
@inline function Base.:/(x::KernelScalar,y::KernelScalar)
    result = x.value/y.value
    record_binary(x,y,result,inv(y.value),-result/y.value)
end
@inline Base.:/(x::KernelScalar,y::Real) = record_unary(x,x.value/y,inv(Float64(y)))
@inline Base.:/(x::Real,y::KernelScalar) = record_unary(y,x/y.value,-x/y.value^2)
@inline Base.:^(x::KernelScalar,power::Real) =
    record_unary(x,x.value^power,power*x.value^(power-1))
@inline Base.literal_pow(::typeof(^),x::KernelScalar,::Val{2}) =
    record_unary(x,x.value^2,2x.value)
@inline Base.sqrt(x::KernelScalar) = record_unary(x,sqrt(x.value),0.5/sqrt(x.value))
@inline function Base.hypot(x::KernelScalar,y::Real)
    value = hypot(x.value,y)
    record_unary(x,value,x.value/value)
end
@inline Base.max(x::KernelScalar,y::KernelScalar) = x.value >= y.value ? x : y

# The primal is always obtained from the mainline API. Its Float64 boundary
# takes kelvins, so the local pullback supplies its logarithmic derivative
# within the same published fit domain.
function dt_power_density(n,Ti::KernelScalar,fuel::FuelSpec=DT_FUEL)
    rate = FusionConceptStage01.dt_bosch_hale_reactivity_m3_s(Ti.value)
    x = Ti.value/(1000kelvins_per_eV)
    numerator = x*(0.0151361 + x*(0.00460643 - 0.00010675x))
    denominator = 1 + x*(0.0751886 + x*(0.0135 + 1.366e-5x))
    dn = 0.0151361 + x*(2*0.00460643 - 3*0.00010675x)
    dd = 0.0751886 + x*(2*0.0135 + 3*1.366e-5x)
    correction = numerator/denominator
    dc = (dn-correction*dd)/denominator
    theta = x/(1-correction)
    xi = (34.3827^2/(4theta))^(1/3)
    rate_derivative = rate*((5/6+xi)*(1/x+dc/(1-correction))-1.5/x)/(1000kelvins_per_eV)
    d=fuel.deuterium_fraction
    (n*d)*(n*(1-d))*record_unary(Ti,rate,rate_derivative)*FusionConceptStage01.DT_RELEASE_ENERGY_J
end

struct KernelArray <: AbstractArray{KernelScalar,3}
    data::Array{Float64,3}
    tape::KernelTape
    channel::Int32
end

Base.size(a::KernelArray) = size(a.data)
Base.IndexStyle(::Type{KernelArray}) = IndexLinear()
@inline function Base.getindex(a::KernelArray,index::Int)
    @boundscheck checkbounds(a.data,index)
    @inbounds value = a.data[index]
    record!(a.tape,KernelNode(0,0,0.0,0.0,a.channel,Int32(index)),value)
end

@inline function Base.getindex(a::KernelArray,i::Int,j::Int,k::Int)
    @boundscheck checkbounds(a.data,i,j,k)
    index = i + (j-1)*size(a,1) + (k-1)*size(a,1)*size(a,2)
    @inbounds a[index]
end

@inline function mark_input!(tape,primal,bar)
    tape.channels += 1
    tape.destinations[tape.channels] = bar
    KernelArray(primal,tape,Int32(tape.channels))
end

function mark_faces!(tape,primal,bar)
    (r=mark_input!(tape,primal.r,bar.r),z=mark_input!(tape,primal.z,bar.z),
        φ=mark_input!(tape,primal.φ,bar.φ))
end

function mark_state!(tape,primal,bar)
    inputs, outputs = fluid_arrays(primal), fluid_arrays(bar)
    a = ntuple(i -> mark_input!(tape,inputs[i],outputs[i]),Val(6))
    (mass=a[1],radial_momentum=a[2],axial_momentum=a[3],angular_momentum=a[4],
        energy=a[5],ion_energy=a[6],field=mark_faces!(tape,primal.field,bar.field))
end

@inline function seed_kernel!(x::KernelScalar,weight)
    if x.node != 0
        @inbounds x.tape.weights[x.node] += weight
    end
    nothing
end

@inline seed_kernel!(x::Real,weight) = nothing

function pullback_kernel!(tape)
    @inbounds for i in tape.length:-1:1
        seed = tape.weights[i]
        iszero(seed) && continue
        node = tape.nodes[i]
        if node.channel != 0
            tape.destinations[node.channel][node.index] += seed
        else
            node.first != 0 && (tape.weights[node.first] += seed*node.first_weight)
            node.second != 0 && (tape.weights[node.second] += seed*node.second_weight)
        end
    end
    tape.length = 0
    nothing
end

"""A fixed, differentiable boundary basis evaluated on supplied coefficients."""
struct BoundaryDrive{F,A}
    basis::F
    coefficients::A
end

@inline (drive::BoundaryDrive)(z,φ,t) = drive.basis(drive.coefficients,z,φ,t)

struct SpatialAdjoint
    tape::KernelTape
    flux::NTuple{6,FaceFluxes{Float64}}
    speed::FaceFluxes{Float64}
    emf::EdgeVoltages{Float64}
    poynting::FaceFluxes{Float64}
    heat::FaceFluxes{Float64}
    primitive_bar::NTuple{9,Array{Float64,3}}
end

function SpatialAdjoint(g)
    SpatialAdjoint(KernelTape(g.cells[3]), ntuple(_ -> FaceFluxes(g),6),
        FaceFluxes(g),EdgeVoltages(g),FaceFluxes(g),FaceFluxes(g),
        primitive_storage(g,Float64))
end

function mark_primitive_cache!(a,w,s,bar)
    clear_arrays!(a.primitive_bar)
    q = ntuple(i -> mark_input!(a.tape,w.primitives[i],a.primitive_bar[i]),Val(9))
    PrimitiveView(mark_faces!(a.tape,s.field,bar.field),q[1],q)
end

function transpose_primitives!(a,s,bar,g,mode=Val(false))
    a.tape.channels = 0
    active = mark_state!(a.tape,s,bar)
    @inbounds for idx in CartesianIndices(g.cells)
        weights = ntuple(j -> a.primitive_bar[j][idx],Val(9))
        all(iszero,weights) && continue
        q = primitive_values(primitive_at(active,g,Tuple(idx)...,mode))
        for j in 1:9
            seed_kernel!(q[j],weights[j])
        end
        pullback_kernel!(a.tape)
    end
    nothing
end

function clear_arrays!(arrays)
    for a in arrays
        fill!(a,0.0)
    end
    nothing
end

@inline function add_difference_transpose!(f,g,i,j,k,weight)
    kp = next_periodic(k,g.cells[3])
    @inbounds begin
        f.r[i+1,j,k] += weight
        f.r[i,j,k] -= weight
        f.z[i,j+1,k] += weight
        f.z[i,j,k] -= weight
        if k != kp
            f.φ[i,j,kp] += weight
            f.φ[i,j,k] -= weight
        end
    end
    nothing
end

function add_boundary_transpose!(f,g,weight)
    iszero(weight) && return nothing
    nr,nz,nφ = g.cells
    @inbounds for k in 1:nφ
        for j in 1:nz
            f.r[1,j,k] += weight
            f.r[nr+1,j,k] -= weight
        end
        if !g.periodic_z
            for i in 1:nr
                f.z[i,1,k] += weight
                f.z[i,nz+1,k] -= weight
            end
        end
    end
    nothing
end

function faraday_transpose!(e,f,g)
    nr,nz,nφ = g.cells
    @inbounds for k in 1:nφ
        kp = next_periodic(k,nφ)
        for j in 1:nz, i in 1:nr+1
            x = f.r[i,j,k]
            e.φ[i,j+1,k] += x
            e.φ[i,j,k] -= x
            if k != kp
                e.z[i,j,k] += x
                e.z[i,j,kp] -= x
            end
        end
        for j in 1:nz+1, i in 1:nr
            x = f.z[i,j,k]
            e.φ[i,j,k] += x
            e.φ[i+1,j,k] -= x
            if k != kp
                e.r[i,j,kp] += x
                e.r[i,j,k] -= x
            end
        end
        for j in 1:nz, i in 1:nr
            x = f.φ[i,j,k]
            e.z[i+1,j,k] += x
            e.z[i,j,k] -= x
            e.r[i,j,k] += x
            e.r[i,j+1,k] -= x
        end
    end
    nothing
end

function hyperbolic_source_vjp!(a,q,g,seed)
    @inbounds for idx in CartesianIndices(g.cells)
        radial = seed.radial_momentum[idx]
        iszero(radial) && continue
        seed_kernel!(hyperbolic_radial_source(q,g,Tuple(idx)...),radial)
        pullback_kernel!(a.tape)
    end
    nothing
end

function ideal_edge_vjp!(a,q,speed,g,out,direction)
    tape = a.tape
    @inbounds for idx in CartesianIndices(out)
        weight = out[idx]
        iszero(weight) && continue
        i,j,k = Tuple(idx)
        seed_kernel!(ideal_edge(q,speed,g,i,j,k,direction),weight)
        pullback_kernel!(tape)
    end
    nothing
end

function ideal_face_vjp!(a,q,g,p,direction::Val{D}) where {D}
    tape = a.tape
    speed = face_arrays(a.speed)[D]
    bars = map(f -> face_arrays(f)[D],a.flux)
    @inbounds for idx in CartesianIndices(speed)
        weights = ntuple(j -> bars[j][idx],Val(6))
        s_bar = speed[idx]
        iszero(s_bar) && all(iszero,weights) && continue
        i,j,k = Tuple(idx)
        area = face_area(g,i,direction)
        flux,signal = ideal_face(q,g,p,i,j,k,direction)
        for f in 1:6
            seed_kernel!(flux[f],area*weights[f])
        end
        seed_kernel!(signal,s_bar)
        pullback_kernel!(tape)
    end
    nothing
end

function hyperbolic_rhs_vjp!(bar,seed,s,w,a,g,p,ledger_seed)
    clear_arrays!(edge_arrays(a.emf))
    clear_arrays!(face_arrays(a.speed))
    clear_arrays!(face_arrays(a.poynting))
    foreach(f -> clear_arrays!(face_arrays(f)),a.flux)
    faraday_transpose!(a.emf,seed.field,g)
    seeds = fluid_arrays(seed)
    @inbounds for idx in CartesianIndices(g.cells)
        i,j,k = Tuple(idx)
        for f in 1:6
            add_difference_transpose!(a.flux[f],g,i,j,k,-seeds[f][idx]/g.volume[i])
        end
        add_difference_transpose!(a.poynting,g,i,j,k,-seed.energy[idx]/g.volume[i])
    end
    add_boundary_transpose!(a.flux[1],g,ledger_seed.mass)
    add_boundary_transpose!(a.flux[3],g,ledger_seed.axial_momentum)
    add_boundary_transpose!(a.flux[4],g,ledger_seed.angular_momentum)
    add_boundary_transpose!(a.flux[5],g,ledger_seed.fluid_energy)
    add_boundary_transpose!(a.poynting,g,ledger_seed.poynting)
    cached = cache_primitives!(w.primitives,s,g,Val(true))
    ideal_faces!(w,cached,g,p)
    ideal_edges!(w,cached,g)
    a.tape.channels = 0
    q = mark_primitive_cache!(a,w,s,bar)
    speed = mark_faces!(a.tape,w.speed,a.speed)
    e = mark_faces!(a.tape,w.emf,a.emf)
    hyperbolic_source_vjp!(a,q,g,seed)
    poynting_vjp!(a,q.field,e,g,a.poynting.r,Val(1))
    poynting_vjp!(a,q.field,e,g,a.poynting.z,Val(2))
    poynting_vjp!(a,q.field,e,g,a.poynting.φ,Val(3))
    ideal_edge_vjp!(a,q,speed,g,a.emf.r,Val(1))
    ideal_edge_vjp!(a,q,speed,g,a.emf.z,Val(2))
    ideal_edge_vjp!(a,q,speed,g,a.emf.φ,Val(3))
    ideal_face_vjp!(a,q,g,p,Val(1))
    ideal_face_vjp!(a,q,g,p,Val(2))
    g.cells[3] > 1 && ideal_face_vjp!(a,q,g,p,Val(3))
    transpose_primitives!(a,s,bar,g,Val(true))
    nothing
end

function diffusion_source_vjp!(a,q,g,p,seed,flux,heat,ledger_seed)
    tape = a.tape
    @inbounds for idx in CartesianIndices(g.cells)
        i,j,k = Tuple(idx)
        weight_radial,weight_ion = seed.radial_momentum[idx],seed.ion_energy[idx]
        weight_brem = -seed.energy[idx] + g.volume[i]*ledger_seed.radiation
        weight_fusion = g.volume[i]*ledger_seed.fusion_diagnostic
        iszero(weight_radial) && iszero(weight_ion) && iszero(weight_brem) &&
            iszero(weight_fusion) && continue
        inv_volume = inv(g.volume[i])
        base = ntuple(f -> -outward_difference(flux[f],g,i,j,k)*inv_volume,Val(6))
        heat_divergence = outward_difference(heat,g,i,j,k)*inv_volume
        sources,brem,release = diffusion_sources(q,g,p,i,j,k,base,heat_divergence)
        seed_kernel!(sources[1],weight_radial)
        seed_kernel!(sources[2],weight_ion)
        seed_kernel!(brem,weight_brem)
        seed_kernel!(release,weight_fusion)
        pullback_kernel!(tape)
    end
    nothing
end

function poynting_vjp!(a,f,e,g,out,direction)
    @inbounds for idx in CartesianIndices(out)
        weight = out[idx]
        iszero(weight) && continue
        i,j,k = Tuple(idx)
        seed_kernel!(poynting_face(f,e,g,i,j,k,direction),weight)
        pullback_kernel!(a.tape)
    end
    nothing
end

function resistive_edge_vjp!(a,q,g,p,drive,time,out,direction,power_weight)
    @inbounds for idx in CartesianIndices(out)
        weight = out[idx]
        iszero(weight) && iszero(power_weight) && continue
        i,j,k = Tuple(idx)
        voltage,power = resistive_edge(q,g,p,drive,time,i,j,k,direction)
        seed_kernel!(voltage,weight)
        seed_kernel!(power,power_weight)
        pullback_kernel!(a.tape)
    end
    nothing
end

function diffusion_face_vjp!(a,q,g,p,wall,direction::Val{D}) where {D}
    heat = face_arrays(a.heat)[D]
    bars = map(f -> face_arrays(f)[D],a.flux)
    @inbounds for idx in CartesianIndices(heat)
        weights = ntuple(j -> bars[j][idx],Val(6))
        heat_weight = heat[idx]
        iszero(heat_weight) && all(iszero,weights) && continue
        i,j,k = Tuple(idx)
        area = face_area(g,i,direction)
        iszero(area) && continue
        flux,thermal = transport_face(q,g,p,wall,i,j,k,direction)
        for f in 1:6
            seed_kernel!(flux[f],area*weights[f])
        end
        seed_kernel!(thermal,area*heat_weight)
        pullback_kernel!(a.tape)
    end
    nothing
end

function diffusion_rhs_vjp!(bar,control_bar,seed,s,w,a,g,p,wall,drive,time,ledger_seed)
    clear_arrays!(edge_arrays(a.emf))
    clear_arrays!(face_arrays(a.poynting))
    clear_arrays!(face_arrays(a.heat))
    foreach(f -> clear_arrays!(face_arrays(f)),a.flux)
    faraday_transpose!(a.emf,seed.field,g)
    seeds = fluid_arrays(seed)
    @inbounds for idx in CartesianIndices(g.cells)
        i,j,k = Tuple(idx)
        inv_volume = inv(g.volume[i])
        for f in 1:6
            add_difference_transpose!(a.flux[f],g,i,j,k,-seeds[f][idx]*inv_volume)
        end
        add_difference_transpose!(a.poynting,g,i,j,k,-seed.energy[idx]*inv_volume)
    end
    add_boundary_transpose!(a.flux[3],g,ledger_seed.axial_momentum)
    add_boundary_transpose!(a.flux[4],g,ledger_seed.angular_momentum)
    add_boundary_transpose!(a.heat,g,-ledger_seed.wall_heat)
    diffusion_rhs!(w.slope,w,s,g,p,wall,drive,time)
    add_boundary_transpose!(a.poynting,g,ledger_seed.poynting)
    tape = a.tape
    tape.channels = 0
    q = mark_primitive_cache!(a,w,s,bar)
    active_drive = BoundaryDrive(drive.basis,mark_input!(tape,drive.coefficients,control_bar))
    e = mark_faces!(tape,w.emf,a.emf)
    heat = mark_faces!(tape,w.wall_heat,a.heat)
    flux = ntuple(f -> mark_faces!(tape,w.flux[f],a.flux[f]),Val(6))
    diffusion_source_vjp!(a,q,g,p,seed,flux,heat,ledger_seed)
    poynting_vjp!(a,q.field,e,g,a.poynting.r,Val(1))
    poynting_vjp!(a,q.field,e,g,a.poynting.z,Val(2))
    poynting_vjp!(a,q.field,e,g,a.poynting.φ,Val(3))
    power = ledger_seed.ohmic_quadrature
    resistive_edge_vjp!(a,q,g,p,active_drive,time,a.emf.r,Val(1),power)
    resistive_edge_vjp!(a,q,g,p,active_drive,time,a.emf.z,Val(2),power)
    resistive_edge_vjp!(a,q,g,p,active_drive,time,a.emf.φ,Val(3),power)
    diffusion_face_vjp!(a,q,g,p,wall,Val(1))
    diffusion_face_vjp!(a,q,g,p,wall,Val(2))
    diffusion_face_vjp!(a,q,g,p,wall,Val(3))
    transpose_primitives!(a,s,bar,g)
    nothing
end

function magnet_energy_vjp!(bar,s,tape,g,weight)
    iszero(weight) && return nothing
    tape.channels = 0
    field = mark_faces!(tape,s.field,bar.field)
    @inbounds for idx in CartesianIndices(g.cells)
        i,j,k = Tuple(idx)
        seed_kernel!(magnetic_energy_density(field,g,i,j,k),weight*g.volume[i])
        pullback_kernel!(tape)
    end
    nothing
end

function driven_wall_power_vjp!(bar,control_bar,s,tape,g,drive,time,weight)
    iszero(weight) && return nothing
    driven_wall_power(s.field,g,drive,time) > 0 || return nothing
    tape.channels = 0
    field = mark_faces!(tape,s.field,bar.field)
    active = BoundaryDrive(drive.basis,mark_input!(tape,drive.coefficients,control_bar))
    @inbounds for k in 1:g.cells[3], j in 1:g.cells[2]
        seed_kernel!(driven_wall_power_face(field,g,active,time,j,k),weight)
        pullback_kernel!(tape)
    end
    nothing
end

function axpy_state!(out,weight,input)
    iszero(weight) && return nothing
    dst,src = state_arrays(out),state_arrays(input)
    for f in eachindex(dst)
        a,b = dst[f],src[f]
        @inbounds for j in eachindex(a)
            a[j] += weight*b[j]
        end
    end
    nothing
end

struct StepAdjoint
    spatial::SpatialAdjoint
    primal::MHDWorkspace{Float64}
    split_first::MHDState{Float64}
    split_second::MHDState{Float64}
    bar_first::MHDState{Float64}
    bar_second::MHDState{Float64}
    stage_states::Vector{MHDState{Float64}}
    stage_bars::Vector{MHDState{Float64}}
    origin_rate_bar::MHDState{Float64}
    ledger_bars::Vector{MHDLedger{Float64}}
end

function StepAdjoint(g,stages)
    2 <= stages || throw(ArgumentError("RKL2 needs at least two stages"))
    states() = [MHDState(g) for _ in 1:stages]
    StepAdjoint(SpatialAdjoint(g),MHDWorkspace(g),ntuple(_ -> MHDState(g),4)...,
        states(),[MHDState(g) for _ in 0:stages],MHDState(g),fill(MHDLedger(),stages+1))
end

function thermal_component_vjp!(bar,seed,s,tape,g,mode)
    copy_state!(bar,seed)
    fill!(bar.ion_energy,0.0)
    tape.channels = 0
    active = mark_state!(tape,s,bar)
    @inbounds for idx in CartesianIndices(g.cells)
        weight = seed.ion_energy[idx]
        iszero(weight) && continue
        seed_kernel!(thermal_component(active,g,Tuple(idx)...,mode),weight)
        pullback_kernel!(tape)
    end
    nothing
end

function hyperbolic_stages_vjp!(bar,seed,s,w,a,g,p,dt,ledger_seed)
    # Transpose the two changes of coordinates around SSP-RK2.
    endpoint_bar, origin_bar = w.diffusion_first,w.diffusion_origin
    thermal_component_vjp!(endpoint_bar,seed,w.hyper_endpoint,a.tape,g,Val(true))
    intermediate = w.second
    clear_arrays!(state_arrays(origin_bar))
    clear_arrays!(state_arrays(intermediate))
    axpy_state!(origin_bar,0.5,endpoint_bar)
    axpy_state!(intermediate,0.5,endpoint_bar)
    scaled_seed = w.diffusion_second
    clear_arrays!(state_arrays(scaled_seed))
    axpy_state!(scaled_seed,dt/2,endpoint_bar)
    half_ledger = (dt/2)*ledger_seed
    hyperbolic_rhs_vjp!(intermediate,scaled_seed,w.first,w,a,g,p,half_ledger)
    axpy_state!(origin_bar,1.0,intermediate)
    clear_arrays!(state_arrays(scaled_seed))
    axpy_state!(scaled_seed,dt,intermediate)
    hyperbolic_rhs_vjp!(origin_bar,scaled_seed,w.hyper_origin,w,a,g,p,half_ledger)
    thermal_component_vjp!(bar,origin_bar,s,a.tape,g,Val(false))
    nothing
end

function hyperbolic_step_vjp!(bar,seed,s,w,a,g,p,dt,ledger_seed)
    # The selected subdivision is locally constant and is reconstructed
    # deterministically from the same checkpoint as the primal.
    _,count = prepare_hyperbolic!(w,s,g,p,dt)
    width = dt/count
    current_seed = seed
    for j in count:-1:1
        initial = j == 1 ? s : w.hyper_checkpoints[j-1]
        j < count && hyperbolic_stages!(w,initial,g,p,width)
        out = j == 1 ? bar : w.hyper_cotangents[isodd(j) ? 1 : 2]
        hyperbolic_stages_vjp!(out,current_seed,initial,w,a,g,p,width,ledger_seed)
        current_seed = out
    end
    nothing
end

@inline function rkl_adjoint_coefficients(stage,ω,dt)
    b,b1,b2 = legendre_weight(stage),legendre_weight(stage-1),legendre_weight(stage-2)
    μ = ((2stage-1)/stage)*(b/b1)
    ν = (-(stage-1)/stage)*(b/b2)
    h = dt*ω*μ
    μ,ν,h,-(1-b1)*h
end

function diffusion_step_vjp!(bar,control_bar,seed,s,w,a,g,p,wall,drive,time,dt,ledger_seed)
    stages = length(a.stage_states)
    stage_states, stage_bars, ledger_bars = a.stage_states,a.stage_bars,a.ledger_bars
    ω = 4/(stages^2+stages-2)
    first_weight = dt*(ω*legendre_weight(1))
    diffusion_rhs!(w.diffusion_slope,w,s,g,p,wall,drive,time)
    update_state!(stage_states[1],s,first_weight,w.diffusion_slope)
    for stage in 2:stages
        previous = stage_states[stage-1]
        older = stage == 2 ? s : stage_states[stage-2]
        diffusion_rhs!(w.slope,w,previous,g,p,wall,drive,time)
        μ,ν,h,h0 = rkl_adjoint_coefficients(stage,ω,dt)
        rkl_stage!(stage_states[stage],previous,older,s,w.slope,w.diffusion_slope,μ,ν,h,h0)
    end

    for state in stage_bars
        clear_arrays!(state_arrays(state))
    end
    clear_arrays!(state_arrays(a.origin_rate_bar))
    fill!(ledger_bars,MHDLedger())
    axpy_state!(stage_bars[end],1.0,seed)
    # The accepted ohmic ledger uses boundary work minus magnetic inventory
    # change. Its endpoints and Poynting contribution carry separate seeds.
    l = ledger_seed
    ledger_bars[end] = MHDLedger(l.mass,l.axial_momentum,l.angular_momentum,l.fluid_energy,
        l.poynting+l.ohmic,l.wall_heat,l.radiation,0.0,l.ohmic_quadrature,
        l.fusion_diagnostic,0.0,l.numerical_floor_injection_J)
    tape = a.spatial.tape
    magnet_energy_vjp!(stage_bars[end],stage_states[end],tape,g,-l.ohmic)
    magnet_energy_vjp!(stage_bars[1],s,tape,g,l.ohmic)
    power_seed = (dt/2)*l.drive_input
    driven_wall_power_vjp!(stage_bars[end],control_bar,stage_states[end],tape,g,drive,time,power_seed)
    driven_wall_power_vjp!(stage_bars[1],control_bar,s,tape,g,drive,time,power_seed)
    origin_ledger_bar = MHDLedger()
    scaled_seed = w.diffusion_second
    for stage in stages:-1:2
        μ,ν,h,h0 = rkl_adjoint_coefficients(stage,ω,dt)
        y_bar = stage_bars[stage+1]
        axpy_state!(stage_bars[stage],μ,y_bar)
        axpy_state!(stage_bars[stage-1],ν,y_bar)
        axpy_state!(stage_bars[1],1-μ-ν,y_bar)
        axpy_state!(a.origin_rate_bar,h0,y_bar)
        ledger_bar = ledger_bars[stage+1]
        ledger_bars[stage] += μ*ledger_bar
        ledger_bars[stage-1] += ν*ledger_bar
        origin_ledger_bar += h0*ledger_bar
        clear_arrays!(state_arrays(scaled_seed))
        axpy_state!(scaled_seed,h,y_bar)
        diffusion_rhs_vjp!(stage_bars[stage],control_bar,scaled_seed,stage_states[stage-1],
            w,a.spatial,g,p,wall,drive,time,h*ledger_bar)
    end
    axpy_state!(stage_bars[1],1.0,stage_bars[2])
    axpy_state!(a.origin_rate_bar,first_weight,stage_bars[2])
    origin_ledger_bar += first_weight*ledger_bars[2]
    copy_state!(bar,stage_bars[1])
    diffusion_rhs_vjp!(bar,control_bar,a.origin_rate_bar,s,w,a.spatial,g,p,wall,drive,
        time,origin_ledger_bar)
    nothing
end

"""Transpose one accepted Strang-split time step, including ledger increments."""
function step_vjp!(bar,control_bar,seed,s,a,g,p,wall,drive,time,dt,ledger_seed)
    w = a.primal
    stages = length(a.stage_states)
    diffusion_step!(a.split_first,s,w,g,p,wall,drive,time+dt/4,dt/2,stages)
    hyperbolic_step!(a.split_second,a.split_first,w,g,p,dt)
    diffusion_step_vjp!(a.bar_second,control_bar,seed,a.split_second,w,a,g,p,wall,drive,
        time+3dt/4,dt/2,ledger_seed)
    hyperbolic_step_vjp!(a.bar_first,a.bar_second,a.split_first,w,a.spatial,g,p,dt,ledger_seed)
    diffusion_step_vjp!(bar,control_bar,a.bar_first,s,w,a,g,p,wall,drive,
        time+dt/4,dt/2,ledger_seed)
    nothing
end

struct TrajectoryModel{D}
    grid::CylindricalGrid
    physics::MHDPhysics
    wall::ThermalWall
    drive::D
    dt::Float64
    stages::Int
end

function integrate_trajectory(initial,model::TrajectoryModel,steps)
    g = model.grid
    w,state = MHDWorkspace(g),MHDState(g)
    copy_state!(state,initial)
    ledger = MHDLedger()
    for j in 0:steps-1
        ledger += step!(state,w,g,model.physics,model.wall,model.drive,j*model.dt,model.dt;
            stages=model.stages)
    end
    state,ledger
end

struct SnapshotSeeds{F}
    steps::Vector{Int}
    add_seed!::F
end

mutable struct TrajectoryAdjoint{M,F,R}
    model::M
    objective_seed!::F
    snapshot_seeds::R
    step::StepAdjoint
    working_state::MHDState{Float64}
    terminal_state::MHDState{Float64}
    sample_state::MHDState{Float64}
    checkpoints::Vector{MHDState{Float64}}
    state_bar::MHDState{Float64}
    previous_bar::MHDState{Float64}
    control_bar::Array{Float64,3}
    ledger::MHDLedger{Float64}
    ledger_seed::MHDLedger{Float64}
    seeded::Bool
    peak_slots::Int
    advances::Int
end

function TrajectoryAdjoint(model,objective_seed!,slots,snapshot_seeds)
    g = model.grid
    TrajectoryAdjoint(model,objective_seed!,snapshot_seeds,StepAdjoint(g,model.stages),
        MHDState(g),MHDState(g),MHDState(g),
        [MHDState(g) for _ in 1:slots],MHDState(g),MHDState(g),
        zeros(size(model.drive.coefficients)),MHDLedger(),MHDLedger(),false,0,0)
end

function advance_adjoint!(run,state,start,count)
    m = run.model
    for j in start:start+count-1
        ledger = step!(state,run.step.primal,m.grid,m.physics,m.wall,m.drive,j*m.dt,m.dt;
            stages=m.stages)
        if !run.seeded
            run.ledger += ledger
        end
    end
    run.advances += count
    nothing
end

function seed_terminal!(run)
    run.ledger_seed = run.objective_seed!(run.state_bar,run.terminal_state,run.ledger,run.model.grid)
    run.seeded = true
    nothing
end

function reverse_trajectory_step!(run,start,index)
    m = run.model
    if !run.seeded
        copy_state!(run.terminal_state,start)
        advance_adjoint!(run,run.terminal_state,index,1)
        seed_terminal!(run)
    end
    samples = run.snapshot_seeds
    if samples !== nothing && (index+1) in samples.steps
        copy_state!(run.sample_state,start)
        step!(run.sample_state,run.step.primal,m.grid,m.physics,m.wall,m.drive,index*m.dt,m.dt;
            stages=m.stages)
        samples.add_seed!(run.state_bar,run.sample_state,index+1,m.grid)
    end
    step_vjp!(run.previous_bar,run.control_bar,run.state_bar,start,run.step,m.grid,
        m.physics,m.wall,m.drive,index*m.dt,m.dt,run.ledger_seed)
    run.state_bar,run.previous_bar = run.previous_bar,run.state_bar
    nothing
end

# Algorithm 799, Proposition 1 and the Revolve split in terms of binomial
# capacities. 'slots' includes the current interval's start checkpoint.
function revolve_split(steps,slots)
    slots = min(slots,steps-1)
    slots == steps-1 && return 1
    s = Int128(slots)
    β0,β1 = Int128(1),s+1
    β = ((s+1)*(s+2))÷2
    t = 2
    while β < steps
        t += 1
        β0,β1,β = β1,β,(β*(s+t))÷t
    end
    β_sm1 = (β1*s)÷(s+t-1)
    β_sm2 = (β_sm1*(s-1))÷(s+t-2)
    if steps <= β1+β_sm2
        return Int(β0)
    elseif steps < β1+β_sm1+β_sm2
        return Int(steps-β_sm1-β_sm2)
    end
    Int(β1)
end

function reverse_interval!(run,depth,start,steps)
    run.peak_slots = max(run.peak_slots,depth)
    origin = run.checkpoints[depth]
    if steps == 1
        reverse_trajectory_step!(run,origin,start)
        return nothing
    end
    slots = length(run.checkpoints)-depth+1
    if slots == 1
        for offset in steps-1:-1:1
            copy_state!(run.working_state,origin)
            advance_adjoint!(run,run.working_state,start,offset)
            reverse_trajectory_step!(run,run.working_state,start+offset)
        end
        reverse_trajectory_step!(run,origin,start)
        return nothing
    end
    split = revolve_split(steps,slots)
    checkpoint = run.checkpoints[depth+1]
    copy_state!(checkpoint,origin)
    advance_adjoint!(run,checkpoint,start,split)
    reverse_interval!(run,depth+1,start+split,steps-split)
    reverse_interval!(run,depth,start,split)
    nothing
end

function full_tape_reverse!(run,initial,steps)
    copy_state!(run.checkpoints[1],initial)
    for j in 2:steps
        copy_state!(run.checkpoints[j],run.checkpoints[j-1])
        advance_adjoint!(run,run.checkpoints[j],j-2,1)
    end
    run.peak_slots = steps
    for j in steps:-1:1
        reverse_trajectory_step!(run,run.checkpoints[j],j-1)
    end
    nothing
end

"""Return the initial-state and control gradients with explicit snapshot usage.

The terminal callback fills its state cotangent and returns the cotangent of
the integrated ledger. Each replay uses the original fixed time sequence.
"""
function trajectory_adjoint(initial,model,steps,objective_seed!;slots=ndigits(steps;base=2),
                            full_tape=false,snapshot_seeds=nothing)
    steps > 0 && slots > 0 || throw(ArgumentError("adjoint needs positive steps and checkpoint slots"))
    max_slots = min(steps,2ndigits(steps;base=2))
    full_tape || slots <= max_slots ||
        throw(ArgumentError("Revolve slots exceed the logarithmic memory limit"))
    run = TrajectoryAdjoint(model,objective_seed!,full_tape ? steps : slots,snapshot_seeds)
    if full_tape
        full_tape_reverse!(run,initial,steps)
    else
        copy_state!(run.checkpoints[1],initial)
        reverse_interval!(run,1,0,steps)
    end
    (; control_gradient=vec(run.control_bar),initial_gradient=run.state_bar,
       final_state=run.terminal_state,ledger=run.ledger,peak_slots=run.peak_slots,
       recomputed_steps=run.advances-steps)
end
