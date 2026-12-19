const FORWARD_THREADS = 128

@inline gpu_linear_index() = (blockIdx().x - 1) * blockDim().x + threadIdx().x

@inline function faraday_at(e, g, i, j, k, ::Val{1})
    kp = MHD.next_periodic(k, g.cells[3])
    (e.φ[i,j+1,k] - e.φ[i,j,k]) - (e.z[i,j,kp] - e.z[i,j,k])
end

@inline function faraday_at(e, g, i, j, k, ::Val{2})
    kp = MHD.next_periodic(k, g.cells[3])
    (e.r[i,j,kp] - e.r[i,j,k]) - (e.φ[i+1,j,k] - e.φ[i,j,k])
end

@inline faraday_at(e, g, i, j, k, ::Val{3}) =
    (e.z[i+1,j,k] - e.z[i,j,k]) - (e.r[i,j+1,k] - e.r[i,j,k])

function faraday_kernel!(out, e, g, direction)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i, j, k = Tuple(CartesianIndices(size(out))[index])
            out[index] = faraday_at(e, g, i, j, k, direction)
        end
    end
    return nothing
end

"""Apply negative oriented circulation separately on the three face lattices."""
function faraday_gpu!(out::GPUFaceFluxes, e::GPUEdgeVoltages, g::GPUGrid)
    for direction in (Val(1), Val(2), Val(3))
        launch_faraday!(out, e, g, direction)
    end
    out
end

function launch_faraday!(out, e, g, direction::Val{D}) where {D}
    array = MHD.face_arrays(out)[D]
    CUDA.@cuda threads=FORWARD_THREADS blocks=cld(length(array), FORWARD_THREADS) faraday_kernel!(array, e, g, direction)
    return nothing
end

function divergence_kernel!(out, f, g)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i, j, k = Tuple(CartesianIndices(size(out))[index])
            kp = MHD.next_periodic(k, g.cells[3])
            out[index] = ((f.r[i+1,j,k] - f.r[i,j,k]) + (f.z[i,j+1,k] - f.z[i,j,k]) +
                (f.φ[i,j,kp] - f.φ[i,j,k])) / g.volume[i]
        end
    end
    return nothing
end

"""Compute the signed finite-volume divergence into a device-resident buffer."""
function divergence_gpu!(out::CuArray{Float64,3}, f::GPUFaceFluxes, g::GPUGrid)
    size(out) == g.cells || throw(DimensionMismatch("divergence buffer and grid differ"))
    CUDA.@cuda threads=FORWARD_THREADS blocks=cld(length(out), FORWARD_THREADS) divergence_kernel!(out, f, g)
    out
end

max_divergence_gpu(scratch, f, g) = maximum(abs, divergence_gpu!(scratch, f, g))

@inline gpu_index3(a, index) = @inbounds Tuple(CartesianIndices(size(a))[index])

function launch_points!(kernel::F, n, args::Vararg{Any,N}) where {F,N}
    CUDA.@cuda threads=FORWARD_THREADS blocks=cld(n, FORWARD_THREADS) kernel(args...)
    return nothing
end

# These two cell metric formulas in the oracle have a concrete CPU grid
# signature. The remaining per-point physics can be shared as-is.
@inline function MHD.cell_field(f, g::GPUGrid, i, j, k)
    kp = MHD.next_periodic(k, g.cells[3])
    ((MHD.radial_field(f,g,i,j,k) + MHD.radial_field(f,g,i+1,j,k))/2,
     (MHD.axial_field(f,g,i,j,k) + MHD.axial_field(f,g,i,j+1,k))/2,
     (MHD.azimuthal_field(f,g,i,j,k) + MHD.azimuthal_field(f,g,i,j,kp))/2)
end

@inline function MHD.magnetic_energy_density(f, g::GPUGrid, i, j, k)
    kp = MHD.next_periodic(k, g.cells[3])
    rl = MHD.radial_field(f,g,i,j,k)
    rr = MHD.radial_field(f,g,i+1,j,k)
    zl = MHD.axial_field(f,g,i,j,k)
    zr = MHD.axial_field(f,g,i,j+1,k)
    pl = MHD.azimuthal_field(f,g,i,j,k)
    pr = MHD.azimuthal_field(f,g,i,j,kp)
    radial = (g.rf[i]*rl^2 + g.rf[i+1]*rr^2)/g.r[i]
    (radial + zl^2 + zr^2 + pl^2 + pr^2)/(4MHD.μ₀)
end

@inline rounded_product(a::Float64,b::Float64) = a*b
@inline rounded_sum(a::Float64,b::Float64) = a+b
@inline rounded_difference(a::Float64,b::Float64) = a-b
@inline rounded_quotient(a::Float64,b::Float64) = a/b

CUDA.@device_override @inline rounded_product(a::Float64,b::Float64) =
    CUDA.@asmcall("mul.rn.f64 \$0, \$1, \$2;", "=d,d,d", Float64, Tuple{Float64,Float64}, a, b)
CUDA.@device_override @inline rounded_sum(a::Float64,b::Float64) =
    CUDA.@asmcall("add.rn.f64 \$0, \$1, \$2;", "=d,d,d", Float64, Tuple{Float64,Float64}, a, b)
CUDA.@device_override @inline rounded_difference(a::Float64,b::Float64) =
    CUDA.@asmcall("sub.rn.f64 \$0, \$1, \$2;", "=d,d,d", Float64, Tuple{Float64,Float64}, a, b)
CUDA.@device_override @inline rounded_quotient(a::Float64,b::Float64) =
    CUDA.@asmcall("div.rn.f64 \$0, \$1, \$2;", "=d,d,d", Float64, Tuple{Float64,Float64}, a, b)

@inline rounded_square(a) = rounded_product(a,a)
@inline rounded_field(flux,area) = iszero(area) ? 0.0 : rounded_quotient(flux,area)

# The limiter is sensitive to one-ULP differences on thermally flat stencils.
# Round each product before the subsequent subtraction or sum, as in the CPU EOS.
@inline function reconstruction_primitive(s,g,i,j,k,::Val{F}) where {F}
    ρ = s.mass[i,j,k]
    r = g.r[i]
    v = (rounded_quotient(s.radial_momentum[i,j,k],ρ),rounded_quotient(s.axial_momentum[i,j,k],ρ),
        rounded_quotient(s.angular_momentum[i,j,k],rounded_product(r,ρ)))
    kp = MHD.next_periodic(k,g.cells[3])
    f = s.field
    rl,rr = rounded_field(f.r[i,j,k],g.area_r[i]),rounded_field(f.r[i+1,j,k],g.area_r[i+1])
    zl,zr = rounded_quotient(f.z[i,j,k],g.area_z[i]),rounded_quotient(f.z[i,j+1,k],g.area_z[i])
    pl,pr = rounded_quotient(f.φ[i,j,k],g.area_φ),rounded_quotient(f.φ[i,j,kp],g.area_φ)
    radial = rounded_quotient(rounded_sum(rounded_product(g.rf[i],rounded_square(rl)),
        rounded_product(g.rf[i+1],rounded_square(rr))),r)
    magnetic_sum = rounded_sum(rounded_sum(rounded_sum(rounded_sum(radial,rounded_square(zl)),
        rounded_square(zr)),rounded_square(pl)),rounded_square(pr))
    magnetic = rounded_quotient(magnetic_sum,4MHD.μ₀)
    v² = rounded_sum(rounded_sum(rounded_square(v[1]),rounded_square(v[2])),rounded_square(v[3]))
    kinetic = rounded_product(0.5,rounded_product(ρ,v²))
    thermal = rounded_difference(rounded_difference(s.energy[i,j,k],kinetic),magnetic)
    component = s.ion_energy[i,j,k]
    b = if CPU3D.has_axis_3d(g)
        br = rounded_quotient(rounded_sum(rounded_product(g.rf[i],rl),rounded_product(g.rf[i+1],rr)),
            rounded_product(rounded_product(2.0,r),g.arc_average))
        (br,rounded_product(0.5,rounded_sum(zl,zr)),
            rounded_quotient(rounded_sum(pl,pr),rounded_product(2.0,g.cos_half_angle)))
    else
        (rounded_product(0.5,rounded_sum(rl,rr)),rounded_product(0.5,rounded_sum(zl,zr)),
            rounded_product(0.5,rounded_sum(pl,pr)))
    end
    if F
        fraction = rounded_quotient(component,ρ)
        return MHD.Primitive(ρ,v,b,rounded_product(thermal,fraction),
            rounded_product(thermal,rounded_difference(1.0,fraction)))
    end
    return MHD.Primitive(ρ,v,b,rounded_difference(thermal,component),component)
end

@inline function reconstruction_thermal_component(s,g,i,j,k,::Val{false})
    q = reconstruction_primitive(s,g,i,j,k,Val(false))
    return rounded_product(q.ρ,rounded_quotient(q.ee,rounded_sum(q.ee,q.ei)))
end

@inline reconstruction_thermal_component(s,g,i,j,k,::Val{true}) =
    reconstruction_primitive(s,g,i,j,k,Val(true)).ei

struct FluxBundle{F}
    fields::NTuple{6,F}
end

CUDA.cudaconvert(f::FluxBundle) = FluxBundle(map(CUDA.cudaconvert, f.fields))
CUDA.cudaconvert(q::MHD.PrimitiveView{F}) where {F<:GPUFaceFluxes} =
    MHD.PrimitiveView(CUDA.cudaconvert(q.field), CUDA.cudaconvert(q.mass),
        map(CUDA.cudaconvert, q.primitives))

function background_kernel!(out, f, g)
    index = gpu_linear_index()
    if index <= length(out[1])
        @inbounds begin
            i,j,k = gpu_index3(out[1], index)
            b = CPU3D.cell_field_3d(f,g,i,j,k)
            for d in 1:3
                out[d][index] = b[d]
            end
        end
    end
    return nothing
end

function refresh_background!(w)
    launch_points!(background_kernel!, length(w.background[1]), w.background, w.background_flux, w.grid)
    w
end

@inline background_cell(b, index) = @inbounds (b[1][index], b[2][index], b[3][index])

function cache_kernel!(storage, state, g, mode)
    index = gpu_linear_index()
    if index <= length(state.mass)
        @inbounds begin
            i,j,k = gpu_index3(state.mass, index)
            q = MHD.primitive_values(reconstruction_primitive(state,g,i,j,k,mode))
            for a in 1:9
                storage[a][index] = q[a]
            end
        end
    end
    return nothing
end

function cache_gpu!(w, state, mode)
    launch_points!(cache_kernel!, length(state.mass), w.primitives, state, w.grid, mode)
    MHD.PrimitiveView(state.field, state.mass, w.primitives)
end

@inline function covector_at(f,g,i,j,k,::Val{1})
    half = i == 1 || i == g.cells[1]+1 ? 0.5 : 1.0
    (half*g.dr/MHD.μ₀)*MHD.radial_field(f,g,i,j,k)
end

@inline function covector_at(f,g,i,j,k,::Val{2})
    half = j == 1 || j == g.cells[2]+1 ? 0.5 : 1.0
    (half*g.dz/(MHD.μ₀*g.area_z[i]))*f.z[i,j,k]
end

@inline covector_at(f,g,i,j,k,::Val{3}) = (g.r[i]*g.dφ/(MHD.μ₀*g.area_φ))*f.φ[i,j,k]

function covector_kernel!(out, field, g, direction)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = covector_at(field,g,i,j,k,direction)
        end
    end
    return nothing
end

# Each output edge gathers the incident face covectors of -C' H Φ₁.
@inline function current_at(c,g,i,j,k,::Val{1})
    nz,nφ = g.cells[2],g.cells[3]
    km = MHD.prev_periodic(k,nφ)
    integral = k > 1 ? c.z[i,j,km] : 0.0
    nφ == 1 || (integral -= c.z[i,j,k])
    j > 1 && (integral -= c.φ[i,j-1,k])
    j <= nz && (integral += c.φ[i,j,k])
    k == 1 && nφ > 1 && (integral += c.z[i,j,km])
    -integral
end

@inline function current_at(c,g,i,j,k,::Val{2})
    nr,nφ = g.cells[1],g.cells[3]
    km = MHD.prev_periodic(k,nφ)
    integral = k > 1 ? -c.r[i,j,km] : 0.0
    nφ == 1 || (integral += c.r[i,j,k])
    i > 1 && (integral += c.φ[i-1,j,k])
    i <= nr && (integral -= c.φ[i,j,k])
    k == 1 && nφ > 1 && (integral -= c.r[i,j,km])
    -integral
end

@inline function current_at(c,g,i,j,k,::Val{3})
    nr,nz = g.cells[1],g.cells[2]
    integral = j > 1 ? c.r[i,j-1,k] : 0.0
    j <= nz && (integral -= c.r[i,j,k])
    i > 1 && (integral -= c.z[i-1,j,k])
    i <= nr && (integral += c.z[i,j,k])
    -integral
end

function current_kernel!(out, covector, g, direction)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = current_at(covector,g,i,j,k,direction)
        end
    end
    return nothing
end

@inline function folded_current(raw,g,i,j,k,::Val{2})
    if i == 1 && g.at_axis
        integral = 0.0
        for a in 1:g.cells[3]
            integral += raw[i,j,a]
        end
        return integral/g.cells[3]
    end
    raw[i,j,k]
end

@inline function folded_current(raw,g,i,j,k,direction)
    value = raw[i,j,k]
    if j == 1 && g.periodic_z
        value += raw[i,g.cells[2]+1,k]
    end
    value
end

function normalize_current_kernel!(out, raw, volume, g, direction)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = CPU3D.active_edge(g,i,j,direction) ?
                folded_current(raw,g,i,j,k,direction)*CPU3D.edge_length(g,i,direction)/volume[index] : 0.0
        end
    end
    return nothing
end

function current_gpu!(w, f)
    g = w.grid
    for (d, covector) in enumerate(MHD.face_arrays(w.magnetic_covector))
        launch_points!(covector_kernel!, length(covector), covector, f, g, Val(d))
    end
    for d in 1:3
        raw = MHD.edge_arrays(w.raw_current)[d]
        out = MHD.edge_arrays(w.current)[d]
        volume = MHD.edge_arrays(w.dual_volume)[d]
        launch_points!(current_kernel!, length(raw), raw, w.magnetic_covector, g, Val(d))
        launch_points!(normalize_current_kernel!, length(out), out, raw, volume, g, Val(d))
    end
    w.current
end

@inline ordered_pair(a,b) = a <= b ? (a,b) : (b,a)
@inline adjacent_axial(g,j) = ordered_pair(j, g.periodic_z ? MHD.prev_periodic(j,g.cells[2]) : j-1)
@inline adjacent_phi(g,k) = ordered_pair(k, MHD.prev_periodic(k,g.cells[3]))
@inline edge_neighbors(g,i,j,k,::Val{1}) = ((i,), adjacent_axial(g,j), adjacent_phi(g,k))
@inline edge_neighbors(g,i,j,k,::Val{2}) = ((i-1,i), (j,), adjacent_phi(g,k))
@inline edge_neighbors(g,i,j,k,::Val{3}) = ((i-1,i), adjacent_axial(g,j), (k,))

@inline function gather_edge(cell,g,i,j,k,direction)
    is,js,ks = edge_neighbors(g,i,j,k,direction)
    edge = (i,j,k)
    total = 0.0
    for (kindex,b) in enumerate(ks)
        kindex > 1 && b == ks[1] && continue
        for (jindex,a) in enumerate(js)
            (a < 1 || a > g.cells[2] || (jindex > 1 && a == js[1])) && continue
            for r in is
                (r < 1 || r > g.cells[1]) && continue
                positions, weights = CPU3D.cell_edges(g,r,a,b,direction)
                value = @inbounds cell[r,a,b]
                for q in 1:4
                    if positions[q] == edge
                        total += weights[q]*value
                    end
                end
            end
        end
    end
    total
end

function grid_projection_kernel!(out, cell, g, direction)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = CPU3D.active_edge(g,i,j,direction) ? gather_edge(cell,g,i,j,k,direction) : 0.0
        end
    end
    return nothing
end

@inline edge_projection(arr,g,i,j,k,direction) = @inbounds arr[i,j,k]
@inline function edge_projection(arr,g,i,j,k,::Val{2})
    if i == 1 && g.at_axis
        total = 0.0
        for a in 1:g.cells[3]
            total += @inbounds arr[i,j,a]
        end
        return total/g.cells[3]
    end
    @inbounds arr[i,j,k]
end

function add_emf_kernel!(emf, projected, resistivity, work, current, volume, g, direction, ::Val{R}) where {R}
    index = gpu_linear_index()
    if index <= length(emf)
        @inbounds begin
            i,j,k = gpu_index3(emf,index)
            joule = 0.0
            if CPU3D.active_edge(g,i,j,direction)
                e = edge_projection(projected,g,i,j,k,direction)
                if R
                    j0 = current[index]
                    ηj = edge_projection(resistivity,g,i,j,k,direction)*j0
                    e += ηj
                    joule = ηj*j0
                end
                emf[index] += CPU3D.edge_length(g,i,direction)*e/volume[index]
            end
            if R
                work[index] = joule
            end
        end
    end
    return nothing
end

function add_emf_gpu!(w, mode::Val{R},::Val{D}=Val(true)) where {R,D}
    g = w.grid
    for d in 1:3
        dir = Val(d)
        emf, projected, resistance, work, j, vol = map(e -> MHD.edge_arrays(e)[d],
            (w.emf,w.projected,w.edge_resistance,w.edge_work,w.current,w.dual_volume))
        launch_points!(grid_projection_kernel!, length(emf), projected, w.electric[d], g, dir)
        if R
            launch_points!(grid_projection_kernel!, length(emf), resistance, w.resistivity, g, dir)
        end
        launch_points!(add_emf_kernel!, length(emf), emf, projected, resistance, work, j, vol, g, dir, mode)
    end
    R && D ? sum(sum, MHD.edge_arrays(w.edge_work)) : 0.0
end

function periodic_edges_kernel!(arr)
    index = gpu_linear_index()
    n, nz1, nφ = size(arr)
    if index <= n*nφ
        i = mod(index-1,n)+1
        k = div(index-1,n)+1
        @inbounds arr[i,nz1,k] = arr[i,1,k]
    end
    return nothing
end

function periodic_edges_gpu!(e,g)
    if g.periodic_z
        for arr in (e.r,e.φ)
            launch_points!(periodic_edges_kernel!, size(arr,1)*size(arr,3), arr)
        end
    end
    return nothing
end

struct GPUFacePhysics
    speed_epsilon::Float64
end

# CUDA replaces Base.hypot with libdevice's implementation. Use the same
# Float64 algorithm as the CPU oracle at the two Rusanov characteristic
# bounds, so the subsequent flux differences start from the same rounding.
@inline oracle_hypot(x,y) = Base.Math._hypot(x,y)

@inline function MHD.rusanov_flux(left,right,normal,radius,direction,p::GPUFacePhysics,f_left,f_right)
    l = MHD.with_normal_field(left,normal,direction)
    r = MHD.with_normal_field(right,normal,direction)
    u_l,u_r = MHD.conservative_tuple(l,radius),MHD.conservative_tuple(r,radius)
    f_l,f_r = MHD.physical_flux(l,radius,direction),MHD.physical_flux(r,radius,direction)
    ε = p.speed_epsilon
    a = oracle_hypot(l.v[direction],ε) +
        sqrt((MHD.γ*MHD.pressure(l)+MHD.norm2(l.b)/MHD.μ₀)/l.ρ+ε^2)
    b = oracle_hypot(r.v[direction],ε) +
        sqrt((MHD.γ*MHD.pressure(r)+MHD.norm2(r.b)/MHD.μ₀)/r.ρ+ε^2)
    speed = (a+b+oracle_hypot(a-b,ε))/2
    bulk = ntuple(d -> (f_l[d]+f_r[d]-speed*(u_r[d]-u_l[d]))/2,Val(5))
    outgoing = max(bulk[1],zero(bulk[1]))
    fraction = outgoing*f_left+(bulk[1]-outgoing)*f_right
    a = oracle_hypot(l.v[direction],ε)+sqrt(normal^2/(MHD.μ₀*l.ρ)+ε^2)
    b = oracle_hypot(r.v[direction],ε)+sqrt(normal^2/(MHD.μ₀*r.ρ)+ε^2)
    (bulk...,fraction),(a+b+oracle_hypot(a-b,ε))/2
end

function ideal_face_kernel!(flux, speed, s, g, p, direction)
    index = gpu_linear_index()
    if index <= length(speed)
        @inbounds begin
            i,j,k = gpu_index3(speed,index)
            values, wave = CPU3D.ideal_face_3d(s,g,p,i,j,k,direction)
            area = MHD.face_area(g,i,direction)
            for a in 1:6
                flux[a][index] = area*values[a]
            end
            speed[index] = wave
        end
    end
    return nothing
end

function ideal_edge_kernel!(out,s,speed,g,direction::Val{D}) where {D}
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = D == 2 && i == 1 && CPU3D.has_axis_3d(g) ?
                CPU3D.axis_voltage(s,g,j) : CPU3D.ideal_edge_3d(s,speed,g,i,j,k,direction)
        end
    end
    return nothing
end

function ideal_geometry_gpu!(w,q,p)
    g = w.grid
    face_physics = GPUFacePhysics(p.speed_epsilon)
    for d in 1:3
        speed = MHD.face_arrays(w.speed)[d]
        if d != 3 || g.cells[3] > 1
            flux = map(f -> MHD.face_arrays(f)[d],w.flux)
            launch_points!(ideal_face_kernel!, length(speed), flux, speed, q, g, face_physics, Val(d))
        end
    end
    for d in 1:3
        out = MHD.edge_arrays(w.emf)[d]
        launch_points!(ideal_edge_kernel!, length(out), out, q, w.speed, g, Val(d))
    end
    return nothing
end

function ideal_electric_kernel!(out,q,background,g)
    index = gpu_linear_index()
    if index <= length(out[1])
        @inbounds begin
            i,j,k = gpu_index3(out[1],index)
            v = MHD.primitive_at(q,g,i,j,k).v
            E = CPU3D.cross_cyl(background_cell(background,index),v)
            for d in 1:3
                out[d][index] = g.volume[i]*E[d]
            end
        end
    end
    return nothing
end

function nonideal_electric_kernel!(out,η,work,q,current,background,g,p)
    index = gpu_linear_index()
    if index <= length(η)
        @inbounds begin
            i,j,k = gpu_index3(η,index)
            cell = MHD.primitive_at(q,g,i,j,k)
            J = CPU3D.cell_current(current,g,i,j,k)
            grad = CPU3D.electron_pressure_gradient(q,g,i,j,k)
            hall, pressure = CPU3D.electric_nonideal(cell,J,background_cell(background,index),grad,p)
            V = g.volume[i]
            for d in 1:3
                out[d][index] = V*(hall[d]+pressure[d])
            end
            η[index] = V*MHD.spitzer_resistivity(p.transport,MHD.electron_temperature(cell))
            work[1][index] = -V*MHD.dot3(J,hall)
            work[2][index] = -V*MHD.dot3(J,pressure)
        end
    end
    return nothing
end

function poynting_kernel!(out, field, emf, g, direction)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = CPU3D.poynting_face_3d(field,emf,g,i,j,k,direction)
        end
    end
    return nothing
end

function poynting_gpu!(w,f)
    for (d,out) in enumerate(MHD.face_arrays(w.poynting))
        launch_points!(poynting_kernel!, length(out), out, f, w.emf, w.grid, Val(d))
    end
    return nothing
end

function wall_voltage_kernel!(e,g,drive,time)
    index = gpu_linear_index()
    nr,nz,nφ = g.cells
    if index <= (nz+1)*nφ
        j = mod(index-1,nz+1)+1
        k = div(index-1,nz+1)+1
        @inbounds begin
            if j <= nz
                e.z[nr+1,j,k] = g.dz*drive(g.z[j],(k-1)*g.dφ,time)[1]
            end
            if CPU3D.active_edge(g,nr,j,Val(1))
                e.φ[nr+1,j,k] = g.length_φ[end]*drive(g.zf[j],(k-0.5)*g.dφ,time)[2]
            end
        end
    end
    return nothing
end

function wall_modes_kernel!(out,drive,f,g)
    a = gpu_linear_index()
    if a <= length(out)
        @inbounds begin
            br,bφ,bz = CPU3D.observed_wall_mode(drive,f,g,a)
            out[a] = CPU3D.gain(drive,1,a)*br + CPU3D.gain(drive,2,a)*bφ +
                CPU3D.gain(drive,3,a)*bz
        end
    end
    return nothing
end

function feedback_voltage_kernel!(e,bound,drive,response,g)
    index = gpu_linear_index()
    nr,nz,nφ = g.cells
    if index <= nz*nφ
        j = mod(index-1,nz)+1
        k = div(index-1,nz)+1
        @inbounds begin
            a = ntuple(i -> response[i], Val(length(CPU3D.WALL_MODES_3D)))
            limiter = CPU3D.wall_feedback_limiter(a,drive.design.electric_limit_V_m)
            ez,eφ = 0.0,0.0
            for mode in eachindex(a)
                ez += real(a[mode]*drive.axial_actuator[mode,j,k])
                eφ += real(a[mode]*drive.azimuthal_actuator[mode,j,k])
            end
            e.z[nr+1,j,k] = g.dz*limiter.scale*ez
            e.φ[nr+1,j,k] = g.length_φ[end]*limiter.scale*eφ
            bound[index] = index == 1 ? limiter.scale*sum(abs,a) : 0.0
        end
    end
    return nothing
end

function wall_voltage_gpu!(w,drive,f,t,::Val=Val(true))
    g = w.grid
    launch_points!(wall_voltage_kernel!, (g.cells[2]+1)*g.cells[3], w.emf, g, drive, t)
    periodic_edges_gpu!(w.emf,g)
    0.0
end

function wall_voltage_gpu!(w,drive::GPUWallFeedback,f,t,::Val{D}=Val(true)) where {D}
    g = w.grid
    launch_points!(wall_modes_kernel!, length(w.response), w.response, drive, f, g)
    bound = w.wall_reduction[1]
    launch_points!(feedback_voltage_kernel!, length(bound), w.emf, bound, drive, w.response, g)
    periodic_edges_gpu!(w.emf,g)
    return D ? sum(bound) : 0.0
end

@inline function boundary_component(f,g,a,k,nr,nz)
    radial_faces,axial_faces,_ = f
    radial = a <= nz ? radial_faces[1,a,k]-radial_faces[nr+1,a,k] : 0.0
    axial = !g.periodic_z && a <= nr ? axial_faces[a,1,k]-axial_faces[a,nz+1,k] : 0.0
    return radial+axial
end

function boundary_kernel!(out,faces,g)
    index = gpu_linear_index()
    if index <= length(out[1])
        nr,nz = g.cells[1],g.cells[2]
        n = size(out[1],1)
        a,k = mod(index-1,n)+1,div(index-1,n)+1
        @inbounds for field in eachindex(out)
            out[field][index] = boundary_component(faces[field],g,a,k,nr,nz)
        end
    end
    return nothing
end

@inline add_ledger_components(a,b) = map(+,a,b)

function sum_ledger_components(arrays::NTuple{N}) where {N}
    return mapreduce(tuple,add_ledger_components,arrays...;init=ntuple(_ -> 0.0,Val(N)))
end

function boundary_inflows_gpu(w,faces::NTuple{N}) where {N}
    output = ntuple(i -> w.boundary_reduction[i],Val(N))
    launch_points!(boundary_kernel!,length(output[1]),output,map(MHD.face_arrays,faces),w.grid)
    return sum_ledger_components(output)
end

nonideal_boundary_inflows_gpu(w) = boundary_inflows_gpu(w,(w.flux[3],w.flux[4],w.poynting,w.wall_heat))

@inline function wall_field_norm2(f,b0,g,i,j,k)
    b = CPU3D.radial_wall_field(f,g,i,j,k)
    return MHD.norm2((b[1]+b0[1],b[2]+b0[2],b[3]+b0[3]))
end

function wall_observables_kernel!(out, f, background, poynting, heat, g)
    index = gpu_linear_index()
    if index <= length(out[1])
        i,nz = g.cells[1]+1,g.cells[2]
        j,k = mod(index-1,nz)+1,div(index-1,nz)+1
        @inbounds begin
            b0 = CPU3D.radial_wall_field(background,g,i,j,k)
            out[1][index] = max(0.0,-poynting.r[i,j,k])
            out[2][index] = wall_field_norm2(f,b0,g,i,j,k)
            out[3][index] = abs(heat.r[i,j,k])
        end
    end
    return nothing
end

function wall_observables_gpu(w,f)
    out = w.wall_reduction
    launch_points!(wall_observables_kernel!, length(out[1]), out, f, w.background_flux,
        w.poynting, w.wall_heat, w.grid)
    sum(out[1]),sqrt(maximum(out[2])),sum(out[3])
end

function ideal_wall_peak_kernel!(out,origin,first,second,background,g)
    index = gpu_linear_index()
    if index <= length(out)
        i,nz = g.cells[1]+1,g.cells[2]
        j,k = mod(index-1,nz)+1,div(index-1,nz)+1
        @inbounds begin
            b0 = CPU3D.radial_wall_field(background,g,i,j,k)
            out[index] = max(wall_field_norm2(origin,b0,g,i,j,k),wall_field_norm2(first,b0,g,i,j,k),
                wall_field_norm2(second,b0,g,i,j,k))
        end
    end
    return nothing
end

function ideal_wall_peak_gpu(w,origin,first,second)
    out = w.wall_reduction[2]
    launch_points!(ideal_wall_peak_kernel!,length(out),out,origin.field,first.field,second.field,
        w.background_flux,w.grid)
    return sqrt(maximum(out))
end

function ideal_slope_kernel!(rhs,work,flux,poynting,q,current,background,g)
    index = gpu_linear_index()
    if index <= length(rhs[1])
        @inbounds begin
            i,j,k = gpu_index3(rhs[1],index)
            V = g.volume[i]
            for a in 1:6
                rhs[a][index] = -MHD.outward_difference(flux.fields[a],g,i,j,k)/V
            end
            J = CPU3D.cell_current(current,g,i,j,k)
            f = CPU3D.cross_cyl(J,background_cell(background,index))
            rhs[2][index] += CPU3D.radial_geometry_3d((; flux=flux.fields),q,g,i,j,k)+f[1]
            rhs[3][index] += f[2]
            rhs[4][index] += g.r[i]*f[3]
            rhs[5][index] -= MHD.outward_difference(poynting,g,i,j,k)/V
            sinφ,cosφ = sincos((k-0.5)*g.dφ)
            work[1][index] = V*(cosφ*f[1]-sinφ*f[3])
            work[2][index] = V*(sinφ*f[1]+cosφ*f[3])
            work[3][index] = V*f[2]
            work[4][index] = V*g.r[i]*f[3]
            work[5][index] = V*MHD.dot3(MHD.primitive_at(q,g,i,j,k).v,f)
        end
    end
    return nothing
end

function ideal_rhs_gpu!(w,s,p,::Val{D}=Val(true)) where {D}
    g = w.grid
    q = cache_gpu!(w,s,Val(true))
    ideal_geometry_gpu!(w,q,p.transport)
    current_gpu!(w,s.field)
    launch_points!(ideal_electric_kernel!, length(s.mass), w.electric, q, w.background, g)
    add_emf_gpu!(w,Val(false))
    periodic_edges_gpu!(w.emf,g)
    poynting_gpu!(w,s.field)
    faraday_gpu!(w.slope.field,w.emf,g)
    launch_points!(ideal_slope_kernel!, length(s.mass), MHD.fluid_arrays(w.slope),
        w.reduction, FluxBundle(w.flux), w.poynting, q, w.current, w.background,g)
    D || return nothing
    fr,fz,fφ,torque,work = sum_ledger_components(w.reduction)
    mass,axial,angular,energy,poynting = boundary_inflows_gpu(w,
        (w.flux[1],w.flux[3],w.flux[4],w.flux[5],w.poynting))
    conservation = MHD.MHDLedger(mass,axial,angular,energy,poynting,0.0,0.0,0.0,0.0,0.0,0.0,0.0)
    CPU3D.TwoFluidLedger(conservation,(fr,fz,fφ),torque,work,0.0,0.0)
end

function transport_face_kernel!(flux, heat, s, g, p, wall, direction)
    index = gpu_linear_index()
    if index <= length(heat)
        @inbounds begin
            i,j,k = gpu_index3(heat,index)
            values, thermal = MHD.transport_face(s,g,p,wall,i,j,k,direction)
            area = MHD.face_area(g,i,direction)
            for a in 1:6
                flux[a][index] = area*values[a]
            end
            heat[index] = area*thermal
        end
    end
    return nothing
end

function transport_faces_gpu!(w,q,p,wall)
    for (d,heat) in enumerate(MHD.face_arrays(w.wall_heat))
        flux = map(f -> MHD.face_arrays(f)[d],w.flux)
        launch_points!(transport_face_kernel!, length(heat), flux, heat, q, w.grid, p, wall, Val(d))
    end
    return nothing
end

@inline diagnostic_fusion(n,Ti,::Val{false}) = 0.0

# The CPU fit rejects out-of-domain temperatures. Return a sentinel on device
# and reject the same complete trial on the host, before committing its state.
@inline function diagnostic_fusion(n,Ti,::Val{true})
    Ti_keV = Ti*MHD.k_B/(1e3*MHD.e_charge)
    200 <= Ti/MHD.kelvins_per_eV < 100000 && 0.2 <= Ti_keV < 100 ||
        return NaN
    correction = Ti_keV*(0.0151361+Ti_keV*(0.00460643-Ti_keV*0.00010675)) /
        (1.0+Ti_keV*(0.0751886+Ti_keV*(0.0135+Ti_keV*1.366e-5)))
    θ = Ti_keV/(1.0-correction)
    isfinite(θ) && θ > 0.0 || return NaN
    ξ = (34.3827^2/(4.0*θ))^(1.0/3.0)
    rate = 1.0e-6*1.17302e-9*θ*sqrt(ξ/(1_124_656.0*Ti_keV^3))*exp(-3.0*ξ)
    (n/2)^2*rate*CPU3D.FUSION.DT_RELEASE_ENERGY_J
end

@inline function transport_sources(q,g,p,i,j,k,base,heat,fusion)
    cell = MHD.primitive_at(q,g,i,j,k)
    radial_source,viscous_heat = 0.0,0.0
    if p.viscosity != 0
        radial = MHD.velocity_derivative(q,g,i,j,k,1)[1]
        axial = MHD.velocity_derivative(q,g,i,j,k,2)[2]
        φ = MHD.velocity_derivative(q,g,i,j,k,3)[3] + cell.v[1]/g.r[i]
        hoop = 2cell.ρ*p.viscosity*(φ-(radial+axial+φ)/3)
        radial_source = -(g.area_r[i+1]-g.area_r[i])*hoop/g.volume[i]
        kinetic = cell.v[1]*(base[2]+radial_source)+cell.v[2]*base[3]+(cell.v[3]/g.r[i])*base[4]
        viscous_heat = base[5]+heat-kinetic
    end
    Te,Ti = MHD.electron_temperature(cell),MHD.ion_temperature(cell)
    n = cell.ρ/MHD.m_i
    transfer,brem = MHD.thermal_sources(p,n,Te,Ti,MHD.spitzer_resistivity(p,Te))
    radial_source,viscous_heat+transfer,brem,diagnostic_fusion(n,Ti,fusion)
end

function nonideal_slope_kernel!(rhs,work,flux,poynting,heat,q,g,p,fusion)
    index = gpu_linear_index()
    if index <= length(rhs[1])
        @inbounds begin
            i,j,k = gpu_index3(rhs[1],index)
            V = g.volume[i]
            base = ntuple(a -> -MHD.outward_difference(flux.fields[a],g,i,j,k)/V,Val(6))
            heat_div = MHD.outward_difference(heat,g,i,j,k)/V
            radial,ion,brem,release = transport_sources(q,g,p,i,j,k,base,heat_div,fusion)
            rhs[1][index] = base[1]
            rhs[2][index] = base[2]+radial
            rhs[3][index] = base[3]
            rhs[4][index] = base[4]
            rhs[5][index] = base[5]-MHD.outward_difference(poynting,g,i,j,k)/V-brem
            rhs[6][index] = base[6]+ion
            work[3][index] = V*brem
            work[4][index] = V*release
        end
    end
    return nothing
end

function nonideal_rhs_gpu!(w,s,p,wall,drive,t,diagnostics::Val{D}=Val(true)) where {D}
    g = w.grid
    q = cache_gpu!(w,s,Val(false))
    current_gpu!(w,s.field)
    foreach(e -> fill!(e,0.0),MHD.edge_arrays(w.emf))
    launch_points!(nonideal_electric_kernel!, length(s.mass), w.electric, w.resistivity,
        w.reduction, q, w.current, w.background, g, p)
    ohmic = add_emf_gpu!(w,Val(true),diagnostics)
    electric = wall_voltage_gpu!(w,drive,s.field,t,diagnostics)
    poynting_gpu!(w,s.field)
    transport_faces_gpu!(w,q,p.transport,wall)
    faraday_gpu!(w.slope.field,w.emf,g)
    launch_points!(nonideal_slope_kernel!, length(s.mass), MHD.fluid_arrays(w.slope), w.reduction,
        FluxBundle(w.flux), w.poynting, w.wall_heat, q, g, p.transport, Val(D && p.transport.fusion_diagnostic))
    D || return nothing
    hall,pressure,radiation,fusion = sum_ledger_components(ntuple(a -> w.reduction[a],Val(4)))
    isfinite(fusion) || throw(DomainError(fusion,"invalid D-T fusion diagnostic"))
    axial,angular,poynting,heat = nonideal_boundary_inflows_gpu(w)
    draw,peak,gross_heat = w.measure_wall || drive isa GPUWallFeedback ?
        wall_observables_gpu(w,s.field) : (max(0.0,poynting),0.0,0.0)
    exchange = MHD.MHDLedger(0.0,axial,angular,0.0,poynting,-heat,radiation,ohmic,ohmic,fusion,draw,0.0)
    CPU3D.TwoFluidLedger(exchange,(0.0,0.0,0.0),0.0,0.0,hall,pressure,electric,peak,gross_heat)
end

function rates_kernel!(out,s,background,g,p,wall)
    index = gpu_linear_index()
    if index <= length(s.mass)
        @inbounds begin
            i,j,k = gpu_index3(s.mass,index)
            q = CPU3D.primitive_3d(s,g,i,j,k,Val(false))
            b0 = background_cell(background,index)
            b = (q.b[1]+b0[1],q.b[2]+b0[2],q.b[3]+b0[3])
            bnorm = sqrt(MHD.norm2(b))
            speed = sqrt((MHD.γ*MHD.pressure(q)+bnorm^2/MHD.μ₀)/q.ρ)
            distances = (g.dr,g.dz,g.r[i]*g.dφ)
            out[1][index] = (abs(q.v[1])+speed)/distances[1]+
                (abs(q.v[2])+speed)/distances[2]+(abs(q.v[3])+speed)/distances[3]

            transport = p.transport
            Te = MHD.electron_temperature(q)
            η = MHD.spitzer_resistivity(transport,Te)
            inverse_capacity = MHD.γ_minus_one*MHD.m_i/(MHD.k_B*q.ρ)
            whistler = p.hall*bnorm*MHD.m_i/(MHD.μ₀*MHD.e_charge*q.ρ)
            thermal = inverse_capacity*max(transport.conductivity_e,transport.conductivity_i)
            wall_cell = i == 1 || i == g.cells[1] || (!g.periodic_z && (j == 1 || j == g.cells[2]))
            wall_rate = wall_cell ?
                2inverse_capacity*max(wall.electron_transfer,wall.ion_transfer)/min(g.dr,g.dz) : 0.0
            collisions = transport.exchange ? 3q.ρ*η*MHD.e_charge^2/MHD.m_i^2 : 0.0
            diffusion = (η/MHD.μ₀+whistler+thermal+2transport.viscosity)*
                (inv(distances[1])^2+inv(distances[2])^2+inv(distances[3])^2)
            out[2][index] = diffusion+wall_rate+collisions
        end
    end
    return nothing
end

function maximum_rate_pair_kernel!(out,ideal,nonideal)
    lane=Int(threadIdx().x)
    lanes=Int(blockDim().x)
    a=b=0.0
    for i in lane:lanes:length(ideal)
        @inbounds begin
            a=max(a,ideal[i]);b=max(b,nonideal[i])
        end
    end
    sa=CuStaticSharedArray(Float64,256)
    sb=CuStaticSharedArray(Float64,256)
    @inbounds sa[lane]=a
    @inbounds sb[lane]=b
    sync_threads()
    width=lanes÷2
    while width>0
        if lane<=width
            @inbounds sa[lane]=max(sa[lane],sa[lane+width])
            @inbounds sb[lane]=max(sb[lane],sb[lane+width])
        end
        sync_threads()
        width÷=2
    end
    if lane==1
        @inbounds out[1]=sa[1]
        @inbounds out[2]=sb[1]
    end
    return nothing
end

function step_rates_gpu(w,s,p,wall)
    launch_points!(rates_kernel!, length(s.mass), w.reduction, s, w.background, w.grid,p,wall)
    pairs=view(vec(w.reduction[3]),1:2)
    @cuda threads=256 blocks=1 maximum_rate_pair_kernel!(pairs,w.reduction[1],w.reduction[2])
    ideal,nonideal=Array(pairs)
    isfinite(ideal) && isfinite(nonideal) || throw(DomainError((ideal,nonideal),"invalid step rates"))
    ideal,nonideal
end

function step_counts_gpu(w,s,p,wall,h)
    ideal,nonideal = step_rates_gpu(w,s,p,wall)
    max(1,ceil(Int,h*ideal/0.35)), max(1,ceil(Int,(h/2)*nonideal/0.15))
end

function validity_kernel!(out,s,g,mode)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            q = MHD.primitive_at(s,g,i,j,k,mode)
            valid = isfinite(q.ρ) && q.ρ > 0 && isfinite(q.ee) && q.ee > 0 &&
                isfinite(q.ei) && q.ei > 0 && all(isfinite,q.b) && all(isfinite,q.v)
            out[index] = valid ? out[index] : 1.0
        end
    end
    return nothing
end

function record_gpu_state!(w,s,mode=Val(false))
    out = w.validity
    launch_points!(validity_kernel!, length(out),out,s,w.grid,mode)
    return nothing
end

function copy_gpu_state!(dst::GPUState,src::GPUState)
    if length(dst.mass) <= 65_536
        return update_gpu_state!(identity,dst,src)
    end
    foreach(copyto!, MHD.state_arrays(dst), MHD.state_arrays(src))
    return dst
end

MHD.copy_state!(dst::GPUState,src::GPUState) = copy_gpu_state!(dst,src)

function thermal_kernel!(dst,s,g,mode)
    index = gpu_linear_index()
    if index <= length(dst)
        @inbounds begin
            i,j,k = gpu_index3(dst,index)
            dst[index] = reconstruction_thermal_component(s,g,i,j,k,mode)
        end
    end
    return nothing
end

function convert_gpu_thermal!(dst,s,g,mode)
    dst === s || copy_gpu_state!(dst,s)
    launch_points!(thermal_kernel!, length(dst.ion_energy),dst.ion_energy,s,g,mode)
    dst
end

function state_update_kernel!(out,inputs,operation)
    index = gpu_linear_index()
    @inbounds for channel in eachindex(out)
        field = out[channel]
        if index <= length(field)
            values = map(arrays -> arrays[channel][index],inputs)
            field[index] = operation(values...)
        end
    end
    return nothing
end

function update_gpu_state!(operation,dst,inputs...)
    arrays = MHD.state_arrays(dst)
    launch_points!(state_update_kernel!,maximum(length,arrays),arrays,map(MHD.state_arrays,inputs),operation)
    return dst
end

function euler_gpu!(dst,s,h,slope)
    return update_gpu_state!(dst,s,slope) do base,rhs
        rounded_sum(base,rounded_product(h,rhs))
    end
end

function rk_gpu!(dst,s,previous,h,slope,weight)
    return update_gpu_state!(dst,s,previous,slope) do base,old,rhs
        rounded_sum(base,rounded_product(weight,
            rounded_sum(rounded_difference(old,base),rounded_product(h,rhs))))
    end
end

function ideal_stages_gpu!(s,w,p,h,diagnostics::Val{D}=Val(true)) where {D}
    g = w.grid
    origin = convert_gpu_thermal!(w.ideal_origin,s,g,Val(false))
    l1 = ideal_rhs_gpu!(w,origin,p,diagnostics)
    euler_gpu!(w.first,origin,h,w.slope)
    D && record_gpu_state!(w,w.first,Val(true))
    l2 = ideal_rhs_gpu!(w,w.first,p,diagnostics)
    rk_gpu!(w.second,origin,w.first,h,w.slope,0.5)
    D && record_gpu_state!(w,w.second,Val(true))
    return l1,l2
end

function ideal_substep_gpu!(s,w,p,h,drive,diagnostics::Val{D}=Val(true)) where {D}
    l1,l2 = ideal_stages_gpu!(s,w,p,h,diagnostics)
    origin = w.ideal_origin
    g = w.grid
    convert_gpu_thermal!(s,w.second,g,Val(true))
    D || return nothing
    ledger = (h/2)*(l1+l2)
    if w.measure_wall || drive isa GPUWallFeedback
        peak = ideal_wall_peak_gpu(w,origin,w.first,w.second)
        return CPU3D.TwoFluidLedger(ledger.exchange,ledger.coil_force_Ns,ledger.coil_torque_Nms,
            ledger.coil_work_J,ledger.hall_work_J,ledger.biermann_magnetic_work_J,0.0,peak,0.0)
    end
    ledger
end

function nonideal_stages_gpu!(s,w,p,wall,drive,t,h,diagnostics::Val{D}=Val(true)) where {D}
    l1 = nonideal_rhs_gpu!(w,s,p,wall,drive,t,diagnostics)
    euler_gpu!(w.first,s,h,w.slope)
    D && record_gpu_state!(w,w.first)
    l2 = nonideal_rhs_gpu!(w,w.first,p,wall,drive,t+h,diagnostics)
    rk_gpu!(w.second,s,w.first,h,w.slope,0.25)
    D && record_gpu_state!(w,w.second)
    l3 = nonideal_rhs_gpu!(w,w.second,p,wall,drive,t+h/2,diagnostics)
    return l1,l2,l3
end

function nonideal_substep_gpu!(s,w,p,wall,drive,t,h,diagnostics::Val{D}=Val(true)) where {D}
    l1,l2,l3 = nonideal_stages_gpu!(s,w,p,wall,drive,t,h,diagnostics)
    rk_gpu!(s,s,w.second,h,w.slope,2/3)
    D || return nothing
    record_gpu_state!(w,s)
    (h/6)*(l1+l2+4*l3)
end

function attempt_gpu_step!(w,s,p,wall,drive,t,h,nh,nd,diagnostics::Val{D}=Val(true)) where {D}
    D && fill!(w.validity,0.0)
    working = copy_gpu_state!(w.working,s)
    ledger = CPU3D.TwoFluidLedger()
    δ = (h/2)/nd
    for j in 0:nd-1
        part = nonideal_substep_gpu!(working,w,p,wall,drive,t+j*δ,δ,diagnostics)
        D && (ledger += part)
    end
    for _ in 1:nh
        part = ideal_substep_gpu!(working,w,p,h/nh,drive,diagnostics)
        D && (ledger += part)
    end
    for j in 0:nd-1
        part = nonideal_substep_gpu!(working,w,p,wall,drive,t+h/2+j*δ,δ,diagnostics)
        D && (ledger += part)
    end
    D && !iszero(maximum(w.validity)) && throw(DomainError(t,"MHD stage left the positive state domain"))
    ledger
end

function prepare_gpu_step!(w,s,p,wall,drive,t,h)
    nh,nd = step_counts_gpu(w,s,p,wall,h)
    for trial in 1:5
        try
            ledger = attempt_gpu_step!(w,s,p,wall,drive,t,h,nh,nd)
            return ledger,nh,nd
        catch err
            err isa DomainError && trial < 5 || rethrow()
            nh *= 2
            nd *= 2
        end
    end
    error("split step exhausted its positivity retries")
end

"""Advance one split SSP-RK step, leaving the input untouched on rejection."""
function step_gpu!(s::GPUState,w::GPUForwardWorkspace,p,wall,drive,t,h)
    isfinite(h) && h > 0 || throw(ArgumentError("the time step must be finite and positive"))
    size(s.mass) == w.grid.cells || throw(DimensionMismatch("state and workspace grid differ"))
    ledger,_,_ = prepare_gpu_step!(w,s,p,wall,drive,t,h)
    copy_gpu_state!(s,w.working)
    ledger
end
