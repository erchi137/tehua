# The local derivative carries one analytical direction in registers. Each
# gather owns one input degree of freedom and reads its incident output seeds.
struct RegisterDerivative <: Real
    value::Float64
    slope::Float64
end

@inline component_derivative(x::RegisterDerivative) = x.slope
@inline component_derivative(x::Real) = 0.0
@inline Base.zero(::Type{RegisterDerivative}) = RegisterDerivative(0.0,0.0)
@inline Base.zero(::RegisterDerivative) = zero(RegisterDerivative)
@inline Base.:+(a::RegisterDerivative,b::RegisterDerivative) =
    RegisterDerivative(rounded_sum(a.value,b.value),rounded_sum(a.slope,b.slope))
@inline Base.:+(a::RegisterDerivative,b::Real) = RegisterDerivative(a.value+b,a.slope)
@inline Base.:+(a::Real,b::RegisterDerivative) = b+a
@inline Base.:-(a::RegisterDerivative,b::RegisterDerivative) =
    RegisterDerivative(rounded_difference(a.value,b.value),rounded_difference(a.slope,b.slope))
@inline Base.:-(a::RegisterDerivative,b::Real) = RegisterDerivative(a.value-b,a.slope)
@inline Base.:-(a::Real,b::RegisterDerivative) = RegisterDerivative(a-b.value,-b.slope)
@inline Base.:-(a::RegisterDerivative) = RegisterDerivative(-a.value,-a.slope)
@inline Base.:*(a::RegisterDerivative,b::RegisterDerivative) =
    RegisterDerivative(rounded_product(a.value,b.value),
        rounded_sum(rounded_product(a.slope,b.value),rounded_product(a.value,b.slope)))
@inline Base.:*(a::RegisterDerivative,b::Real) =
    RegisterDerivative(rounded_product(a.value,Float64(b)),rounded_product(a.slope,Float64(b)))
@inline Base.:*(a::Real,b::RegisterDerivative) = b*a
@inline function Base.:/(a::RegisterDerivative,b::RegisterDerivative)
    value = rounded_quotient(a.value,b.value)
    ds = rounded_product(a.slope,rounded_quotient(1.0,b.value))
    dt = rounded_product(b.slope,rounded_quotient(-value,b.value))
    return RegisterDerivative(value,rounded_sum(ds,dt))
end
@inline Base.:/(a::RegisterDerivative,b::Real) = RegisterDerivative(
    rounded_quotient(a.value,Float64(b)),rounded_product(a.slope,rounded_quotient(1.0,Float64(b))))
@inline Base.:/(a::Real,b::RegisterDerivative) =
    RegisterDerivative(a/b.value,(-a/b.value^2)*b.slope)
@inline Base.:^(a::RegisterDerivative,b::AbstractFloat) =
    RegisterDerivative(a.value^b,b*a.value^(b-1)*a.slope)
@inline Base.:^(a::RegisterDerivative,b::Integer) =
    iszero(b) ? RegisterDerivative(1.0,0.0) : RegisterDerivative(a.value^b,b*a.value^(b-1)*a.slope)
@inline Base.literal_pow(::typeof(^),a::RegisterDerivative,::Val{2}) =
    RegisterDerivative(a.value^2,2a.value*a.slope)
@inline Base.literal_pow(::typeof(^),a::RegisterDerivative,::Val{3}) =
    RegisterDerivative(a.value^3,3a.value^2*a.slope)
@inline function Base.sqrt(a::RegisterDerivative)
    value = sqrt(a.value)
    RegisterDerivative(value,0.5/value*a.slope)
end
@inline Base.max(a::RegisterDerivative,b::RegisterDerivative) = a.value >= b.value ? a : b
@inline Base.isfinite(a::RegisterDerivative) = isfinite(a.value)
@inline Base.:<=(a::Real,b::RegisterDerivative) = a <= b.value
@inline Base.:<(a::RegisterDerivative,b::Real) = a.value < b
@inline Base.:>(a::RegisterDerivative,b::Real) = a.value > b
@inline function Base.exp(a::RegisterDerivative)
    value = exp(a.value)
    RegisterDerivative(value,value*a.slope)
end
@inline function oracle_hypot(a::RegisterDerivative,b::Float64)
    value = oracle_hypot(a.value,b)
    RegisterDerivative(value,(a.value/value)*a.slope)
end
@inline Base.hypot(a::RegisterDerivative,b::Float64) = oracle_hypot(a,b)

struct MarkedPoint{A} <: AbstractArray{RegisterDerivative,3}
    data::A
    position::NTuple{3,Int}
    active::Bool
end

Base.size(a::MarkedPoint) = size(a.data)
Base.IndexStyle(::Type{<:MarkedPoint}) = IndexLinear()
@inline function Base.getindex(a::MarkedPoint,i::Integer,j::Integer,k::Integer)
    @inbounds RegisterDerivative(a.data[i,j,k],a.active && (i,j,k) == a.position ? 1.0 : 0.0)
end
@inline function Base.getindex(a::MarkedPoint,index::Integer)
    i,j,k = gpu_index3(a.data,index)
    @inbounds a[i,j,k]
end

@inline mark_point(array,selected,active) = MarkedPoint(array,selected,active)
@inline val_index(::Val{D}) where {D} = D

@inline function mark_faces_at(field,selected,channel,offset=0)
    (r=mark_point(field.r,selected,channel == offset+1),
     z=mark_point(field.z,selected,channel == offset+2),
     φ=mark_point(field.φ,selected,channel == offset+3))
end

@inline function mark_state_at(s,selected,channel)
    (mass=mark_point(s.mass,selected,channel == 1),
     radial_momentum=mark_point(s.radial_momentum,selected,channel == 2),
     axial_momentum=mark_point(s.axial_momentum,selected,channel == 3),
     angular_momentum=mark_point(s.angular_momentum,selected,channel == 4),
     energy=mark_point(s.energy,selected,channel == 5),
     ion_energy=mark_point(s.ion_energy,selected,channel == 6),
     field=mark_faces_at(s.field,selected,channel,6))
end

@inline function mark_primitives_at(q,selected,channel,field_channel=0)
    MHD.PrimitiveView(mark_faces_at(q.field,selected,field_channel),mark_point(q.mass,selected,false),
        ntuple(d -> mark_point(q.primitives[d],selected,d == channel),Val(9)))
end

@inline function incident_cells(g,i,j,k,::Val{1})
    ((i-1,j,k),(i,j,k)), (i > 1,i <= g.cells[1])
end

@inline function incident_cells(g,i,j,k,::Val{2})
    ((i,j-1,k),(i,j,k)), (j > 1,j <= g.cells[2])
end

@inline function incident_cells(g,i,j,k,::Val{3})
    km = MHD.prev_periodic(k,g.cells[3])
    ((i,j,km),(i,j,k)), (true,true)
end

function faraday_transpose_kernel!(out,seed,g,dir)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = -current_at(seed,g,i,j,k,dir)
        end
    end
    return nothing
end

"""Unfolded staggered-edge cotangent of the Faraday update."""
function faraday_transpose_gpu!(out::GPUEdgeVoltages,seed::GPUFaceFluxes,g::GPUGrid)
    for (d,array) in enumerate(MHD.edge_arrays(out))
        launch_points!(faraday_transpose_kernel!,length(array),array,seed,g,Val(d))
    end
    out
end

@inline boundary_face_weight(g,i,j,k,::Val{1}) =
    i == 1 ? 1.0 : i == g.cells[1]+1 ? -1.0 : 0.0

@inline boundary_face_weight(g,i,j,k,::Val{2}) =
    g.periodic_z ? 0.0 : j == 1 ? 1.0 : j == g.cells[2]+1 ? -1.0 : 0.0

@inline boundary_face_weight(g,i,j,k,::Val{3}) = 0.0

@inline function negative_divergence_cotangent(seed,g,i,j,k,dir,boundary)
    cells,active = incident_cells(g,i,j,k,dir)
    lo,hi = cells
    @inbounds begin
        left = active[1] ? seed[lo...]/g.volume[lo[1]] : 0.0
        right = active[2] ? seed[hi...]/g.volume[hi[1]] : 0.0
        right-left+boundary*boundary_face_weight(g,i,j,k,dir)
    end
end

function negative_divergence_transpose_kernel!(out,seed,g,dir,boundary)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = negative_divergence_cotangent(seed,g,i,j,k,dir,boundary)
        end
    end
    return nothing
end

function negative_divergence_transpose_gpu!(out,seed,g,boundary=0.0)
    for (d,array) in enumerate(MHD.face_arrays(out))
        launch_points!(negative_divergence_transpose_kernel!,length(array),array,seed,g,Val(d),boundary)
    end
    out
end

@inline function background_face_cotangent(seed,g,i,j,k,::Val{1})
    iszero(g.area_r[i]) && return 0.0
    cylinder = CPU3D.has_axis_3d(g)
    result = 0.0
    if i > 1
        coeff = cylinder ? g.rf[i]/(g.r[i-1]*CPU3D.arc_average(g)) : 1.0
        result += coeff*seed[1][i-1,j,k]/(2g.area_r[i])
    end
    if i <= g.cells[1]
        coeff = cylinder ? g.rf[i]/(g.r[i]*CPU3D.arc_average(g)) : 1.0
        result += coeff*seed[1][i,j,k]/(2g.area_r[i])
    end
    result
end

@inline function background_face_cotangent(seed,g,i,j,k,::Val{2})
    lo = j > 1 ? seed[2][i,j-1,k]/(2g.area_z[i]) : 0.0
    hi = j <= g.cells[2] ? seed[2][i,j,k]/(2g.area_z[i]) : 0.0
    lo+hi
end

@inline function background_face_cotangent(seed,g,i,j,k,::Val{3})
    km = MHD.prev_periodic(k,g.cells[3])
    scale = CPU3D.has_axis_3d(g) ? inv(cos(g.dφ/2)) : 1.0
    scale*seed[3][i,j,km]/(2g.area_φ)+scale*seed[3][i,j,k]/(2g.area_φ)
end

function background_transpose_kernel!(out,seed,g,dir)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = background_face_cotangent(seed,g,i,j,k,dir)
        end
    end
    return nothing
end

function background_transpose_gpu!(out,seed,g)
    for (d,array) in enumerate(MHD.face_arrays(out))
        launch_points!(background_transpose_kernel!,length(array),array,seed,g,Val(d))
    end
    out
end

@inline function primitive_pullback_at(marked,weights,g,i,j,k,mode)
    variables = MHD.primitive_values(CPU3D.primitive_3d(marked,g,i,j,k,mode))
    result = 0.0
    @inbounds for a in 1:9
        result += weights[a][i,j,k]*component_derivative(variables[a])
    end
    result
end

@inline thermal_pullback_at(marked,weight,g,i,j,k,mode) =
    @inbounds weight[i,j,k]*component_derivative(MHD.thermal_component(marked,g,i,j,k,mode))

@inline function state_local_gather(local_pullback,s,weights,g,pos,::Val{C},mode) where {C}
    marked = mark_state_at(s,pos,C)
    if C <= 6
        return local_pullback(marked,weights,g,pos...,mode)
    end
    dir = Val(C-6)
    points,valid = incident_cells(g,pos...,dir)
    result = 0.0
    for a in 1:2
        if valid[a] && (a == 1 || !valid[1] || points[a] != points[1])
            result += local_pullback(marked,weights,g,points[a]...,mode)
        end
    end
    result
end

function state_local_transpose_kernel!(out,initial,s,weights,g,channel,mode,local_pullback)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            pos = gpu_index3(out,index)
            donor = initial === nothing ? out[index] : initial[index]
            out[index] = donor+state_local_gather(local_pullback,s,weights,g,pos,channel,mode)
        end
    end
    return nothing
end

function primitive_transpose_gpu!(out,s,weights,g,mode=Val(false))
    for (channel,array) in enumerate(MHD.state_arrays(out))
        launch_points!(state_local_transpose_kernel!,length(array),array,nothing,s,weights,g,
            Val(channel),mode,primitive_pullback_at)
    end
    out
end

function thermal_transpose_gpu!(out,seed,s,g,mode)
    for (channel,(dest,source)) in enumerate(zip(MHD.state_arrays(out),MHD.state_arrays(seed)))
        donor = source
        if channel == 6
            fill!(dest,0.0)
            donor = nothing
        end
        launch_points!(state_local_transpose_kernel!,length(dest),dest,donor,s,seed.ion_energy,g,
            Val(channel),mode,thermal_pullback_at)
    end
    out
end

@inline function normalized_seed_at(seed,v,g,i,j,k,dir)
    CPU3D.active_edge(g,i,j,dir) ?
        seed[i,j,k]*CPU3D.edge_length(g,i,dir)/v[i,j,k] : 0.0
end

@inline function current_cotangent_at(seed,v,g,i,j,k,dir::Val{D}) where {D}
    if D == 2 && i == 1 && g.at_axis
        result = 0.0
        for q in 1:g.cells[3]
            result += normalized_seed_at(seed,v,g,i,j,q,dir)
        end
        return result/g.cells[3]
    elseif D != 2 && g.periodic_z && j == g.cells[2]+1
        return normalized_seed_at(seed,v,g,i,1,k,dir)
    end
    normalized_seed_at(seed,v,g,i,j,k,dir)
end

function current_cotangent_kernel!(out,seed,volume,g,dir)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] = current_cotangent_at(seed,volume,g,i,j,k,dir)
        end
    end
    return nothing
end

function subtract_hodge_kernel!(out,work,g,dir)
    index = gpu_linear_index()
    if index <= length(out)
        @inbounds begin
            i,j,k = gpu_index3(out,index)
            out[index] -= covector_at(work,g,i,j,k,dir)
        end
    end
    return nothing
end

"""Accumulate the transpose of the normalized dual-edge current."""
function current_transpose_gpu!(out,seed,edge_work,face_work,dual_volume,g)
    for (d,(dest,weights,volume)) in enumerate(zip(MHD.edge_arrays(edge_work),
            MHD.edge_arrays(seed),MHD.edge_arrays(dual_volume)))
        launch_points!(current_cotangent_kernel!,length(dest),dest,weights,volume,g,Val(d))
    end
    faraday_gpu!(face_work,edge_work,g)
    for (d,dest) in enumerate(MHD.face_arrays(out))
        launch_points!(subtract_hodge_kernel!,length(dest),dest,face_work,g,Val(d))
    end
    out
end

function fold_voltage_kernel!(out)
    index = gpu_linear_index()
    nr,nz,nφ = size(out)
    if index <= nr*nφ
        i,k = mod(index-1,nr)+1,div(index-1,nr)+1
        @inbounds begin
            out[i,1,k] += out[i,nz,k]
            out[i,nz,k] = 0.0
        end
    end
    return nothing
end

function fold_voltage_gpu!(seed,g)
    if g.periodic_z
        for a in (seed.r,seed.φ)
            launch_points!(fold_voltage_kernel!,size(a,1)*size(a,3),a)
        end
    end
    return seed
end

function projection_transpose_kernel!(projection,resistance,current_bar,voltage,current,η,volume,g,dir,power_seed,
        ::Val{RESISTIVE}) where {RESISTIVE}
    index = gpu_linear_index()
    if index <= length(voltage)
        @inbounds begin
            i,j,k = gpu_index3(voltage,index)
            weight,ηbar,Jbar = 0.0,0.0,0.0
            if CPU3D.active_edge(g,i,j,dir)
                weight = voltage[index]*CPU3D.edge_length(g,i,dir)/volume[index]
                if RESISTIVE
                    J = current[index]
                    ηbar = J*(weight+power_seed*J)
                    Jbar = edge_projection(η,g,i,j,k,dir)*(weight+2power_seed*J)
                end
            end
            projection[index] = weight
            resistance[index] = ηbar
            current_bar[index] = Jbar
        end
    end
    return nothing
end

function average_axis_cotangent_kernel!(out,g)
    j = gpu_linear_index()
    if j <= size(out,2)
        @inbounds begin
            average = edge_projection(out,g,1,j,1,Val(2))
            for k in axes(out,3)
                out[1,j,k] = average
            end
        end
    end
    return nothing
end

function projection_transpose_gpu!(projection,resistance,current_bar,voltage,w,power_seed,mode)
    g = w.grid
    arrays = map(MHD.edge_arrays,(projection,resistance,current_bar,voltage,w.current,w.edge_resistance,w.dual_volume))
    for d in 1:3
        args = map(a -> a[d],arrays)
        launch_points!(projection_transpose_kernel!,length(args[1]),args...,g,Val(d),power_seed,mode)
    end
    if g.at_axis
        for a in (projection.z,resistance.z)
            launch_points!(average_axis_cotangent_kernel!,size(a,2),a,g)
        end
    end
    return nothing
end

function ideal_coupling_transpose_kernel!(primitive_bar,background_bar,cell_current_bar,seed,q,current,background,
        projection,g,ledger)
    index = gpu_linear_index()
    if index <= length(seed.mass)
        @inbounds begin
            i,j,k = gpu_index3(seed.mass,index)
            r,V = g.r[i],g.volume[i]
            B = background_cell(background,index)
            J = CPU3D.cell_current(current,g,i,j,k)
            v = MHD.primitive_at(q,g,i,j,k).v
            f = CPU3D.cross_cyl(J,B)
            sinφ,cosφ = sincos((k-0.5)*g.dφ)
            x,y,z = ledger.coil_force_Ns
            work = V*ledger.coil_work_J
            fbar = (seed.radial_momentum[index]+V*(cosφ*x+sinφ*y)+work*v[1],
                seed.axial_momentum[index]+V*z+work*v[2],
                r*(seed.angular_momentum[index]+V*ledger.coil_torque_Nms)+V*(-sinφ*x+cosφ*y)+work*v[3])
            Ebar = CPU3D.biot_scale(V,CPU3D.cell_current(projection,g,i,j,k))
            Jbar = CPU3D.cross_cyl(B,fbar)
            Bbar = CPU3D.biot_add(CPU3D.cross_cyl(fbar,J),CPU3D.cross_cyl(v,Ebar))
            vbar = CPU3D.cross_cyl(Ebar,B)
            for d in 1:3
                cell_current_bar[d][index] = Jbar[d]
                background_bar[d][index] += Bbar[d]
                primitive_bar[d+1][index] += vbar[d]+work*f[d]
            end
        end
    end
    return nothing
end

function nonideal_coupling_transpose_kernel!(primitive_bar,background_bar,cell_current_bar,grad_bar,q,current,
        background,projection,resistance,g,p,ledger)
    index = gpu_linear_index()
    if index <= length(primitive_bar[1])
        @inbounds begin
            i,j,k = gpu_index3(primitive_bar[1],index)
            V = g.volume[i]
            cell = MHD.primitive_at(q,g,i,j,k)
            B₀ = background_cell(background,index)
            B = CPU3D.biot_add(cell.b,B₀)
            J = CPU3D.cell_current(current,g,i,j,k)
            grad = CPU3D.electron_pressure_gradient(q,g,i,j,k)
            hall,pressure = CPU3D.electric_nonideal(cell,J,B₀,grad,p)
            Ebar = CPU3D.cell_current(projection,g,i,j,k)
            ηbar = V*sum(CPU3D.cell_current(resistance,g,i,j,k))
            hallbar = ntuple(d -> V*(Ebar[d]-ledger.hall_work_J*J[d]),Val(3))
            pressurebar = ntuple(d -> V*(Ebar[d]-ledger.biermann_magnetic_work_J*J[d]),Val(3))
            inverse_charge = MHD.m_i/(MHD.e_charge*cell.ρ)
            hall_factor = p.hall*inverse_charge
            Jbar = CPU3D.cross_cyl(B,hallbar)
            Bbar = CPU3D.cross_cyl(hallbar,J)
            Te = MHD.electron_temperature(cell)
            dη = component_derivative(MHD.spitzer_resistivity(p.transport,RegisterDerivative(Te,1.0)))
            temperature_bar = ηbar*dη
            primitive_bar[1][index] -= (MHD.dot3(hallbar,hall)+MHD.dot3(pressurebar,pressure)+temperature_bar*Te)/cell.ρ
            primitive_bar[8][index] += temperature_bar*(MHD.γ_minus_one*(MHD.m_i/MHD.k_B)/cell.ρ)
            for d in 1:3
                cell_current_bar[d][index] = hall_factor*Jbar[d] -
                    V*(ledger.hall_work_J*hall[d]+ledger.biermann_magnetic_work_J*pressure[d])
                grad_bar[d][index] = -p.electron_pressure*inverse_charge*pressurebar[d]
                b = hall_factor*Bbar[d]
                background_bar[d][index] += b
                primitive_bar[d+4][index] += b
            end
        end
    end
    return nothing
end

@inline pressure_width(g,i,lo,hi,::Val{1}) = max(1,hi[1]-lo[1])*g.dr
@inline pressure_width(g,i,lo,hi,::Val{2}) = g.periodic_z ? 2g.dz : max(1,hi[2]-lo[2])*g.dz
@inline pressure_width(g,i,lo,hi,::Val{3}) = 2g.r[i]*g.dφ

@inline function pressure_direction_cotangent(seed,g,pos,dir::Val{D}) where {D}
    left,right = MHD.cell_neighbors(g,pos...,D)
    value = 0.0
    for (n,center) in enumerate((left,pos,right))
        n == 2 && center == left && continue
        n == 3 && (center == left || center == pos) && continue
        lo,hi = MHD.cell_neighbors(g,center...,D)
        sign = Int(hi == pos)-Int(lo == pos)
        if sign != 0
            value += sign*@inbounds(seed[center...])/pressure_width(g,center[1],lo,hi,dir)
        end
    end
    return MHD.γ_minus_one*value
end

function pressure_gradient_transpose_kernel!(out,seed,g)
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        @inbounds out[index] += pressure_direction_cotangent(seed[1],g,pos,Val(1))+
            pressure_direction_cotangent(seed[2],g,pos,Val(2))+pressure_direction_cotangent(seed[3],g,pos,Val(3))
    end
    return nothing
end

function current_reconstruction_transpose_kernel!(out,cell,g,dir)
    index = gpu_linear_index()
    if index <= length(out)
        i,j,k = gpu_index3(out,index)
        @inbounds out[index] += gather_edge(cell,g,i,j,k,dir)
    end
    return nothing
end

function current_reconstruction_transpose_gpu!(out,cell,g)
    for d in 1:3
        a = MHD.edge_arrays(out)[d]
        launch_points!(current_reconstruction_transpose_kernel!,length(a),a,cell[d],g,Val(d))
    end
    return out
end

@inline function axial_faces_using_cell(g,j)
    nz = g.cells[2]
    seam = g.periodic_z && nz > 1 ? (j == 1 ? nz+1 : j == nz ? 1 : 0) : 0
    return (j,j+1,seam)
end

@inline function radial_faces_using_tangent(g,i)
    return (i,i+1,i == g.cells[1]-1 ? i+2 : 0)
end

# Coordinate sets of output faces incident to one transverse voltage edge.
@inline voltage_poynting_faces(g,i,j,k,::Val{1},::Val{2}) = ((i,),(j,),adjacent_phi(g,k))
@inline voltage_poynting_faces(g,i,j,k,::Val{1},::Val{3}) = ((i,),(j-1,j),(k,))
@inline voltage_poynting_faces(g,i,j,k,::Val{2},::Val{1}) = ((i,),(j,),adjacent_phi(g,k))
@inline voltage_poynting_faces(g,i,j,k,::Val{2},::Val{3}) = ((i-1,i),(j,),(k,))
@inline voltage_poynting_faces(g,i,j,k,::Val{3},::Val{1}) = ((i,),(j-1,j),(k,))
@inline voltage_poynting_faces(g,i,j,k,::Val{3},::Val{2}) = ((i-1,i),(j,),(k,))

# At the outer radial wall the tangential field also uses the penultimate ring.
@inline field_poynting_faces(g,i,j,k,::Val{1},::Val{2}) = ((i-1,i),axial_faces_using_cell(g,j),(k,))
@inline field_poynting_faces(g,i,j,k,::Val{1},::Val{3}) =
    ((i-1,i),(j,),ordered_pair(k,MHD.next_periodic(k,g.cells[3])))
@inline field_poynting_faces(g,i,j,k,::Val{2},::Val{1}) = (radial_faces_using_tangent(g,i),(j-1,j),(k,))
@inline field_poynting_faces(g,i,j,k,::Val{2},::Val{3}) =
    ((i,),(j-1,j),ordered_pair(k,MHD.next_periodic(k,g.cells[3])))
@inline field_poynting_faces(g,i,j,k,::Val{3},::Val{1}) = (radial_faces_using_tangent(g,i),(j,),adjacent_phi(g,k))
@inline field_poynting_faces(g,i,j,k,::Val{3},::Val{2}) = ((i,),axial_faces_using_cell(g,j),adjacent_phi(g,k))

@inline transverse_directions(::Val{1}) = (Val(2),Val(3))
@inline transverse_directions(::Val{2}) = (Val(1),Val(3))
@inline transverse_directions(::Val{3}) = (Val(1),Val(2))

@inline function poynting_cotangent_at(seed,f,e,g,coordinates,dir)
    is,js,ks = coordinates
    nr,nz,nφ = size(seed)
    total = 0.0
    for (n,k) in enumerate(ks)
        k > nφ && continue
        n > 1 && k == ks[1] && continue
        for j in js
            1 <= j <= nz || continue
            for i in is
                1 <= i <= nr || continue
                weight = @inbounds seed[i,j,k]
                if !iszero(weight)
                    value = @inbounds CPU3D.poynting_face_3d(f,e,g,i,j,k,dir)
                    total += weight*component_derivative(value)
                end
            end
        end
    end
    return total
end

@inline function poynting_cotangent(seed,field,emf,g,pos,channel::Val{C},mode::Val{FIELD}) where {C,FIELD}
    directions = transverse_directions(channel)
    positions = FIELD ? field_poynting_faces : voltage_poynting_faces
    marked_field = FIELD ? mark_faces_at(field,pos,C) : field
    marked_emf = FIELD ? emf : mark_faces_at(emf,pos,C)
    d1,d2 = directions
    return poynting_cotangent_at(MHD.face_arrays(seed)[val_index(d1)],marked_field,marked_emf,g,
        positions(g,pos...,channel,d1),d1) +
        poynting_cotangent_at(MHD.face_arrays(seed)[val_index(d2)],marked_field,marked_emf,g,
        positions(g,pos...,channel,d2),d2)
end

function poynting_transpose_kernel!(out,seed,field,emf,g,channel,mode)
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        @inbounds out[index] += poynting_cotangent(seed,field,emf,g,pos,channel,mode)
    end
    return nothing
end

function poynting_transpose_gpu!(field_bar,emf_bar,seed,field,emf,g)
    for d in 1:3
        f,e = MHD.face_arrays(field_bar)[d],MHD.edge_arrays(emf_bar)[d]
        launch_points!(poynting_transpose_kernel!,length(f),f,seed,field,emf,g,Val(d),Val(true))
        launch_points!(poynting_transpose_kernel!,length(e),e,seed,field,emf,g,Val(d),Val(false))
    end
    return nothing
end

@inline function axial_reconstruction_faces(g,j)
    nz = g.cells[2]
    if g.periodic_z
        left,right = MHD.prev_periodic(j,nz),MHD.next_periodic(j,nz)
        upper = MHD.next_periodic(right,nz)
        seam = left == 1 || j == 1 || right == 1 || upper == 1 ? nz+1 : 0
        return (left,j,right,upper,seam)
    end
    return (j-1,j,j+1,j+2,0)
end

@inline function phi_reconstruction_faces(g,k)
    nφ = g.cells[3]
    next = MHD.next_periodic(k,nφ)
    return (MHD.prev_periodic(k,nφ),k,next,MHD.next_periodic(next,nφ))
end

@inline reconstructed_faces(g,i,j,k,::Val{1}) = ((i-1,i,i+1,i+2),(j,),(k,))
@inline reconstructed_faces(g,i,j,k,::Val{2}) = ((i,),axial_reconstruction_faces(g,j),(k,))
@inline reconstructed_faces(g,i,j,k,::Val{3}) = ((i,),(j,),phi_reconstruction_faces(g,k))

@inline plus_phi(g,k) = (k,MHD.next_periodic(k,g.cells[3]))
@inline centered_edge_positions(g,i,j,k,::Val{1}) = ((i,),axial_faces_using_cell(g,j),plus_phi(g,k))
@inline centered_edge_positions(g,i,j,k,::Val{2}) = ((i,i+1),(j,),plus_phi(g,k))
@inline centered_edge_positions(g,i,j,k,::Val{3}) = ((i,i+1),axial_faces_using_cell(g,j),(k,))

@inline uct_field_positions(g,i,j,k,::Val{1},::Val{2}) = ((i,),(j,),phi_reconstruction_faces(g,k))
@inline uct_field_positions(g,i,j,k,::Val{1},::Val{3}) = ((i,),axial_reconstruction_faces(g,j),(k,))
@inline uct_field_positions(g,i,j,k,::Val{2},::Val{1}) = ((i,),(j,),phi_reconstruction_faces(g,k))
@inline uct_field_positions(g,i,j,k,::Val{2},::Val{3}) = ((i-1,i,i+1,i+2),(j,),(k,))
@inline uct_field_positions(g,i,j,k,::Val{3},::Val{1}) = ((i,),axial_reconstruction_faces(g,j),(k,))
@inline uct_field_positions(g,i,j,k,::Val{3},::Val{2}) = ((i-1,i,i+1,i+2),(j,),(k,))

@inline uct_speed_positions(g,i,j,k,::Val{1},::Val{2}) = ((i,),(j,),plus_phi(g,k))
@inline uct_speed_positions(g,i,j,k,::Val{1},::Val{3}) = ((i,),axial_faces_using_cell(g,j),(k,))
@inline uct_speed_positions(g,i,j,k,::Val{2},::Val{1}) = ((i,),(j,),plus_phi(g,k))
@inline uct_speed_positions(g,i,j,k,::Val{2},::Val{3}) = ((i,i+1),(j,),(k,))
@inline uct_speed_positions(g,i,j,k,::Val{3},::Val{1}) = ((i,),axial_faces_using_cell(g,j),(k,))
@inline uct_speed_positions(g,i,j,k,::Val{3},::Val{2}) = ((i,i+1),(j,),(k,))

@inline function prior_candidate(coordinates,n,value)
    for a in 1:n-1
        coordinates[a] == value && return true
    end
    return false
end

@inline function gather_stencil(contribution,coordinates,shape)
    is,js,ks = coordinates
    nr,nz,nφ = shape
    total = 0.0
    for (n,k) in enumerate(ks)
        (1 <= k <= nφ && !prior_candidate(ks,n,k)) || continue
        for (m,j) in enumerate(js)
            (1 <= j <= nz && !prior_candidate(js,m,j)) || continue
            for i in is
                1 <= i <= nr || continue
                total += contribution(i,j,k)
            end
        end
    end
    return total
end

@inline function uct_edge_cotangent(q,speed,seed,g,positions,dir::Val{D}) where {D}
    arr = MHD.edge_arrays(seed)[D]
    gather_stencil(positions,size(arr)) do i,j,k
        weight = @inbounds arr[i,j,k]
        if iszero(weight)
            return 0.0
        end
        return weight*component_derivative(@inbounds CPU3D.ideal_edge_3d(q,speed,g,i,j,k,dir))
    end
end

@inline function axis_voltage_cotangent(q,seed,g,i,j,k)
    if CPU3D.near_axis(g,i)
        weight = 0.0
        for a in 1:g.cells[3]
            weight += @inbounds seed.z[1,j,a]
        end
        value = @inbounds MHD.electric_component(q,g,2,i,j,k)
        return g.dz/g.cells[3]*weight*component_derivative(value)
    end
    return 0.0
end

@inline function uct_primitive_cotangent_at(q,speed,seed,g,pos,channel)
    marked = mark_primitives_at(q,pos,channel)
    radial,axial,azimuthal = Val(1),Val(2),Val(3)
    return axis_voltage_cotangent(marked,seed,g,pos...) +
        uct_edge_cotangent(marked,speed,seed,g,centered_edge_positions(g,pos...,radial),radial) +
        uct_edge_cotangent(marked,speed,seed,g,centered_edge_positions(g,pos...,axial),axial) +
        uct_edge_cotangent(marked,speed,seed,g,centered_edge_positions(g,pos...,azimuthal),azimuthal)
end

@inline function uct_transverse_cotangent(q,speed,seed,g,pos,channel,::Val{FIELD}) where {FIELD}
    dir1,dir2 = transverse_directions(channel)
    d = val_index(channel)
    mq = FIELD ? mark_primitives_at(q,pos,0,d) : q
    mspeed = FIELD ? speed : mark_faces_at(speed,pos,d)
    positions = FIELD ? uct_field_positions : uct_speed_positions
    return uct_edge_cotangent(mq,mspeed,seed,g,positions(g,pos...,channel,dir1),dir1) +
        uct_edge_cotangent(mq,mspeed,seed,g,positions(g,pos...,channel,dir2),dir2)
end

function uct_primitive_transpose_kernel!(out,q,speed,seed,g,channel)
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        @inbounds out[index] += uct_primitive_cotangent_at(q,speed,seed,g,pos,channel)
    end
    return nothing
end

function uct_transverse_transpose_kernel!(out,q,speed,seed,g,channel,mode)
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        @inbounds out[index] += uct_transverse_cotangent(q,speed,seed,g,pos,channel,mode)
    end
    return nothing
end

function uct_transpose_gpu!(primitive_bar,field_bar,speed_bar,q,speed,seed,g)
    for (channel,out) in enumerate(primitive_bar)
        launch_points!(uct_primitive_transpose_kernel!,length(out),out,q,speed,seed,g,channel)
    end
    for d in 1:3
        f,s = MHD.face_arrays(field_bar)[d],MHD.face_arrays(speed_bar)[d]
        launch_points!(uct_transverse_transpose_kernel!,length(f),f,q,speed,seed,g,Val(d),Val(true))
        launch_points!(uct_transverse_transpose_kernel!,length(s),s,q,speed,seed,g,Val(d),Val(false))
    end
    return nothing
end

@inline function face_seed(Flux::FluxBundle,dir::Val{D}) where {D}
    map(f -> MHD.face_arrays(f)[D],Flux.fields)
end

@inline function ideal_face_cotangent(q,weights,speed,g,p,i,j,k,dir)
    @inbounds begin
        seed = ntuple(a -> weights[a][i,j,k],Val(6))
        signal_seed = speed[i,j,k]
        all(iszero,seed) && iszero(signal_seed) && return 0.0
        flux,signal = CPU3D.ideal_face_3d(q,g,p,i,j,k,dir)
        return MHD.face_area(g,i,dir)*sum(map((a,b) -> a*component_derivative(b),seed,flux))+
            signal_seed*component_derivative(signal)
    end
end

@inline function ideal_face_primitive_bar(q,flux,speed,g,p,pos,dir::Val{D}) where {D}
    D == 3 && g.cells[3] == 1 && return 0.0
    weights,signal = face_seed(flux,dir),MHD.face_arrays(speed)[D]
    gather_stencil(reconstructed_faces(g,pos...,dir),size(signal)) do i,j,k
        ideal_face_cotangent(q,weights,signal,g,p,i,j,k,dir)
    end
end

function ideal_face_primitive_kernel!(out,q,flux,speed,g,p,channel)
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        marked = mark_primitives_at(q,pos,channel)
        value = ideal_face_primitive_bar(marked,flux,speed,g,p,pos,Val(1)) +
            ideal_face_primitive_bar(marked,flux,speed,g,p,pos,Val(2)) +
            ideal_face_primitive_bar(marked,flux,speed,g,p,pos,Val(3))
        @inbounds out[index] += value
    end
    return nothing
end

function ideal_face_normal_kernel!(out,q,flux,speed,g,p,dir::Val{D}) where {D}
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        marked = mark_primitives_at(q,pos,0,D)
        @inbounds out[index] += ideal_face_cotangent(marked,face_seed(flux,dir),MHD.face_arrays(speed)[D],
            g,p,pos...,dir)
    end
    return nothing
end

function ideal_face_transpose_gpu!(primitive_bar,field_bar,flux,speed,q,g,p)
    f = FluxBundle(flux)
    fp = GPUFacePhysics(p.speed_epsilon)
    for (channel,out) in enumerate(primitive_bar)
        launch_points!(ideal_face_primitive_kernel!,length(out),out,q,f,speed,g,fp,channel)
    end
    for (d,out) in enumerate(MHD.face_arrays(field_bar))
        d == 3 && g.cells[3] == 1 && continue
        launch_points!(ideal_face_normal_kernel!,length(out),out,q,f,speed,g,fp,Val(d))
    end
    return nothing
end

@inline incident_transport_faces(g,i,j,k,::Val{1}) = ((i,i+1),(j,),(k,))
@inline incident_transport_faces(g,i,j,k,::Val{2}) = ((i,),axial_faces_using_cell(g,j),(k,))
@inline incident_transport_faces(g,i,j,k,::Val{3}) = ((i,),(j,),plus_phi(g,k))

@inline function transport_face_cotangent(q,w,heat,g,p,wall,i,j,k,dir)
    @inbounds begin
        weights = ntuple(a -> w[a][i,j,k],Val(6))
        heatbar = heat[i,j,k]
        area = MHD.face_area(g,i,dir)
        (iszero(area) || (all(iszero,weights) && iszero(heatbar))) && return 0.0
        flux,thermal = MHD.transport_face(q,g,p,wall,i,j,k,dir)
        return area*(sum(map((a,b) -> a*component_derivative(b),weights,flux))+heatbar*component_derivative(thermal))
    end
end

@inline function transport_transverse_cotangent(gather_at,g,pos,::Val{D}) where {D}
    left,right = MHD.cell_neighbors(g,pos...,D)
    value = left == pos ? 0.0 : gather_at(left)
    if right != pos && right != left
        value += gather_at(right)
    end
    return value
end

@inline function transport_face_primitive_bar(q,flux,heat,g,p,wall,pos,channel,dir::Val{D}) where {D}
    weights,heatbar = face_seed(flux,dir),MHD.face_arrays(heat)[D]
    gather_at(center) = gather_stencil(incident_transport_faces(g,center...,dir),size(heatbar)) do i,j,k
        transport_face_cotangent(q,weights,heatbar,g,p,wall,i,j,k,dir)
    end
    value = gather_at(pos)
    if 2 <= channel <= 4 && p.viscosity != 0
        first,second = transverse_directions(dir)
        value += transport_transverse_cotangent(gather_at,g,pos,first)
        value += transport_transverse_cotangent(gather_at,g,pos,second)
    end
    return value
end

function transport_face_primitive_kernel!(out,q,flux,heat,g,p,wall,channel)
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        marked = mark_primitives_at(q,pos,channel)
        value = transport_face_primitive_bar(marked,flux,heat,g,p,wall,pos,channel,Val(1)) +
            transport_face_primitive_bar(marked,flux,heat,g,p,wall,pos,channel,Val(2)) +
            transport_face_primitive_bar(marked,flux,heat,g,p,wall,pos,channel,Val(3))
        @inbounds out[index] += value
    end
    return nothing
end

function transport_face_transpose_gpu!(primitive_bar,flux,heat,q,g,p,wall)
    f = FluxBundle(flux)
    for channel in (1,2,3,4,8,9)
        a = primitive_bar[channel]
        launch_points!(transport_face_primitive_kernel!,length(a),a,q,f,heat,g,p,wall,channel)
    end
    return nothing
end

@inline function source_cotangent_at(q,flux,heat,g,p,seed,ledger,pos,fusion)
    i,j,k = pos
    @inbounds begin
        V = g.volume[i]
        base = ntuple(a -> -MHD.outward_difference(flux.fields[a],g,i,j,k)/V,Val(6))
        thermal = MHD.outward_difference(heat,g,i,j,k)/V
        radial,ion,brem,release = transport_sources(q,g,p,i,j,k,base,thermal,fusion)
        return seed.radial_momentum[i,j,k]*component_derivative(radial)+
            seed.ion_energy[i,j,k]*component_derivative(ion)+
            (V*ledger.radiation-seed.energy[i,j,k])*component_derivative(brem)+
            V*ledger.fusion_diagnostic*component_derivative(release)
    end
end

function source_transpose_kernel!(out,q,flux,heat,g,p,seed,ledger,channel,fusion)
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        marked = mark_primitives_at(q,pos,channel)
        value = source_cotangent_at(marked,flux,heat,g,p,seed,ledger,pos,fusion)
        if 2 <= channel <= 4 && p.viscosity != 0
            left,right = MHD.cell_neighbors(g,pos...,channel-1)
            left != pos && (value += source_cotangent_at(marked,flux,heat,g,p,seed,ledger,left,fusion))
            right != pos && right != left && (value += source_cotangent_at(marked,flux,heat,g,p,seed,ledger,right,fusion))
        end
        @inbounds out[index] += value
    end
    return nothing
end

function radial_source_transpose_kernel!(out,q,g,seed,channel)
    index = gpu_linear_index()
    if index <= length(out)
        pos = gpu_index3(out,index)
        i,j,k = pos
        if !CPU3D.near_axis(g,i)
            marked = mark_primitives_at(q,pos,channel)
            @inbounds out[index] += seed[index]*component_derivative(MHD.hyperbolic_radial_source(marked,g,i,j,k))
        end
    end
    return nothing
end

@inline function axis_radial_flux_cotangent(seed,g,i,j,k,::Val{1},channel)
    CPU3D.has_axis_3d(g) && i <= 2 && channel == 2 || return 0.0
    sign = i == 1 ? -1.0 : 1.0
    @inbounds return sign*(1-CPU3D.arc_average(g))*seed[1,j,k]/g.volume[1]
end

@inline axis_radial_flux_cotangent(seed,g,i,j,k,::Val{2},channel) = 0.0

@inline function axis_radial_flux_cotangent(seed,g,i,j,k,::Val{3},channel)
    CPU3D.near_axis(g,i) || return 0.0
    km = MHD.prev_periodic(k,g.cells[3])
    δ = g.dφ/2
    @inbounds begin
        lo,hi = seed[i,j,km]/g.volume[i],seed[i,j,k]/g.volume[i]
        channel == 2 && return (1-cos(δ))*(lo-hi)
        channel == 4 && return (sin(δ)/g.r[i])*(lo+hi)
    end
    return 0.0
end

function axis_radial_flux_kernel!(out,seed,g,dir,channel)
    index = gpu_linear_index()
    if index <= length(out)
        i,j,k = gpu_index3(out,index)
        @inbounds out[index] += axis_radial_flux_cotangent(seed,g,i,j,k,dir,channel)
    end
    return nothing
end

struct MarkedCoefficient{N,A} <: AbstractArray{RegisterDerivative,N}
    data::A
    active::Int
end

MarkedCoefficient(a::AbstractArray{Float64,N},position) where {N} =
    MarkedCoefficient{N,typeof(a)}(a,position)
Base.size(a::MarkedCoefficient) = size(a.data)
Base.IndexStyle(::Type{<:MarkedCoefficient}) = IndexLinear()
@inline Base.getindex(a::MarkedCoefficient,i::Int) =
    @inbounds RegisterDerivative(a.data[i],i == a.active ? 1.0 : 0.0)
@inline Base.getindex(a::MarkedCoefficient{N},indices::Vararg{Int,N}) where {N} =
    @inbounds a[LinearIndices(a.data)[indices...]]

function boundary_drive_transpose_kernel!(control_bar,drive,voltage,g,time)
    coefficient = gpu_linear_index()
    if coefficient <= length(control_bar)
        nr,nz,nφ = g.cells
        active = MHD.BoundaryDrive(drive.basis,MarkedCoefficient(drive.coefficients,coefficient))
        derivative = 0.0
        @inbounds for k in 1:nφ
            for j in 1:nz
                seed = g.dz*voltage.z[nr+1,j,k]
                derivative += seed*component_derivative(active(g.z[j],(k-1)*g.dφ,time)[1])
            end
            for j in 1:nz+1
                CPU3D.active_edge(g,nr,j,Val(1)) || continue
                seed = g.length_φ[end]*voltage.φ[nr+1,j,k]
                derivative += seed*component_derivative(active(g.zf[j],(k-0.5)*g.dφ,time)[2])
            end
        end
        @inbounds control_bar[coefficient] += derivative
    end
    return nothing
end

function wall_actuator_transpose_kernel!(out,drive,voltage,g)
    mode = gpu_linear_index()
    if mode <= length(out)
        nr,nz,nφ = g.cells
        value = 0.0+0.0im
        @inbounds for k in 1:nφ, j in 1:nz
            value += (g.dz*voltage.z[nr+1,j,k])*conj(drive.axial_actuator[mode,j,k])+
                (g.length_φ[end]*voltage.φ[nr+1,j,k])*conj(drive.azimuthal_actuator[mode,j,k])
        end
        @inbounds out[mode] = value
    end
    return nothing
end

function wall_limiter_transpose_kernel!(amplitude_bar,control_bar,mode_bar,drive,response,field,g)
    mode = gpu_linear_index()
    if mode <= length(amplitude_bar)
        @inbounds begin
            amplitudes = ntuple(i -> response[i],Val(length(CPU3D.WALL_MODES_3D)))
            limiter = CPU3D.wall_feedback_limiter(amplitudes,drive.design.electric_limit_V_m)
            scale_bar = 0.0
            for a in eachindex(amplitudes)
                scale_bar += real(conj(mode_bar[a])*amplitudes[a])
            end
            bound_bar = -scale_bar*limiter.scale*(limiter.bound/limiter.denominator)/limiter.denominator
            amplitude = amplitudes[mode]
            seed = limiter.scale*mode_bar[mode]+bound_bar*(amplitude/hypot(abs(amplitude),limiter.δ))
            amplitude_bar[mode] = seed
            observations = CPU3D.observed_wall_mode(drive,field,g,mode)
            for sensor in 1:3
                gradient = seed*conj(observations[sensor])
                control_bar[1,sensor,mode] += real(gradient)
                control_bar[2,sensor,mode] += imag(gradient)
            end
        end
    end
    return nothing
end

function wall_sensor_transpose_kernel!(out,drive,amplitude_bar,g)
    index = gpu_linear_index()
    nr,nz,nφ = g.cells
    if index <= nz*nφ
        j,k = mod(index-1,nz)+1,div(index-1,nz)+1
        br,bφ,bz = 0.0,0.0,0.0
        @inbounds for a in 1:length(amplitude_bar)
            bar = conj(amplitude_bar[a])
            br += real(bar*CPU3D.gain(drive,1,a)*drive.radial_observation[a,j,k])
            bφ += real(bar*CPU3D.gain(drive,2,a)*drive.azimuthal_observation[a,j,k])
            bz += real(bar*CPU3D.gain(drive,3,a)*drive.axial_observation[a,j,k])
        end
        CPU3D.scatter_wall_sensor!(out,g,j,k,br,bφ,bz)
    end
    return nothing
end

wall_transpose_gpu!(field_bar,a,control,drive::CPU3D.ZeroDrive,s,w,time) = nothing

function wall_transpose_gpu!(field_bar,a,control,drive::MHD.BoundaryDrive,s,w,time)
    launch_points!(boundary_drive_transpose_kernel!,length(control),control,drive,a.emf,w.grid,time)
    return nothing
end

function wall_transpose_gpu!(field_bar,a,control,drive::GPUWallFeedback,s,w,time)
    g = w.grid
    launch_points!(wall_actuator_transpose_kernel!,length(a.mode_bar),a.mode_bar,drive,a.emf,g)
    launch_points!(wall_limiter_transpose_kernel!,length(a.amplitude_bar),a.amplitude_bar,control,a.mode_bar,
        drive,w.response,s.field,g)
    launch_points!(wall_sensor_transpose_kernel!,g.cells[2]*g.cells[3],field_bar,drive,a.amplitude_bar,g)
    return nothing
end

struct GPUSpatialAdjoint{A,F,E,C}
    primitive::NTuple{9,A}
    background::NTuple{3,A}
    cell_current::NTuple{3,A}
    pressure_gradient::NTuple{3,A}
    transport_seed::NTuple{5,A}
    flux::NTuple{6,F}
    speed::F
    poynting::F
    heat::F
    face_work::F
    emf::E
    projection::E
    resistance::E
    current::E
    edge_work::E
    mode_bar::C
    amplitude_bar::C
end

function GPUSpatialAdjoint(g::GPUGrid)
    cell() = CUDA.zeros(Float64,g.cells)
    mode() = CUDA.zeros(ComplexF64,length(CPU3D.WALL_MODES_3D))
    GPUSpatialAdjoint(ntuple(_ -> cell(),Val(9)),ntuple(_ -> cell(),Val(3)),ntuple(_ -> cell(),Val(3)),
        ntuple(_ -> cell(),Val(3)),ntuple(_ -> cell(),Val(5)),ntuple(_ -> GPUFaceFluxes(g),Val(6)),
        ntuple(_ -> GPUFaceFluxes(g),Val(4))...,ntuple(_ -> GPUEdgeVoltages(g),Val(5))...,mode(),mode())
end

function prepare_ideal_seeds!(a,seed,g,ledger)
    boundary = (ledger.mass,0.0,ledger.axial_momentum,ledger.angular_momentum,ledger.fluid_energy,0.0)
    arrays = MHD.fluid_arrays(seed)
    for f in 1:6
        negative_divergence_transpose_gpu!(a.flux[f],arrays[f],g,boundary[f])
    end
    if g.at_axis && g.cells[3] >= 3
        for (arr,dir,f) in ((a.flux[2].r,Val(1),2),(a.flux[2].φ,Val(3),2),(a.flux[4].φ,Val(3),4))
            launch_points!(axis_radial_flux_kernel!,length(arr),arr,seed.radial_momentum,g,dir,f)
        end
    end
    foreach(a -> fill!(a,0.0),MHD.face_arrays(a.speed))
    return nothing
end

function transport_seed_kernel!(out,q,seed,g,viscosity)
    index = gpu_linear_index()
    if index <= length(seed.mass)
        i,j,k = gpu_index3(seed.mass,index)
        @inbounds begin
            v = MHD.primitive_at(q,g,i,j,k).v
            ion = viscosity != 0 ? seed.ion_energy[index] : 0.0
            out[1][index] = seed.radial_momentum[index]-ion*v[1]
            out[2][index] = seed.axial_momentum[index]-ion*v[2]
            out[3][index] = seed.angular_momentum[index]-ion*v[3]/g.r[i]
            out[4][index] = seed.energy[index]+ion
            out[5][index] = -ion
        end
    end
    return nothing
end

function prepare_transport_seeds!(a,seed,q,g,p,ledger)
    launch_points!(transport_seed_kernel!,length(seed.mass),a.transport_seed,q,seed,g,p.viscosity)
    boundary = (0.0,0.0,ledger.axial_momentum,ledger.angular_momentum,0.0,0.0)
    arrays = (seed.mass,a.transport_seed[1:4]...,seed.ion_energy)
    for f in 1:6
        negative_divergence_transpose_gpu!(a.flux[f],arrays[f],g,boundary[f])
    end
    negative_divergence_transpose_gpu!(a.heat,a.transport_seed[5],g,-ledger.wall_heat)
    return nothing
end

function wall_draw_seed_kernel!(out,primal,g,weight)
    index = gpu_linear_index()
    nr,nz,nφ = g.cells
    if index <= nz*nφ
        j,k = mod(index-1,nz)+1,div(index-1,nz)+1
        @inbounds if primal[nr+1,j,k] < 0
            out[nr+1,j,k] -= weight
        end
    end
    return nothing
end

function prepare_electric_seeds!(field_bar,a,seed,s,w,ledger,wall_draw,bulk_draw)
    g = w.grid
    faraday_transpose_gpu!(a.emf,seed.field,g)
    extra = bulk_draw ? ledger.drive_input : 0.0
    negative_divergence_transpose_gpu!(a.poynting,seed.energy,g,ledger.poynting+extra)
    if wall_draw && !iszero(ledger.drive_input)
        launch_points!(wall_draw_seed_kernel!,g.cells[2]*g.cells[3],a.poynting.r,w.poynting.r,g,ledger.drive_input)
    end
    poynting_transpose_gpu!(field_bar,a.emf,a.poynting,s.field,w.emf,g)
    fold_voltage_gpu!(a.emf,g)
    return nothing
end

function ideal_rhs_transpose_gpu!(out,a,seed,s,w,p,ledger;reuse_rhs=false)
    reuse_rhs || ideal_rhs_gpu!(w,s,p,Val(false))
    g = w.grid
    q = MHD.PrimitiveView(s.field,s.mass,w.primitives)
    foreach(a -> fill!(a,0.0),a.primitive)
    prepare_ideal_seeds!(a,seed,g,ledger.exchange)
    prepare_electric_seeds!(out.field,a,seed,s,w,ledger.exchange,false,false)
    for (c,arr) in enumerate(a.primitive)
        launch_points!(radial_source_transpose_kernel!,length(arr),arr,q,g,seed.radial_momentum,c)
    end
    projection_transpose_gpu!(a.projection,a.resistance,a.current,a.emf,w,0.0,Val(false))
    launch_points!(ideal_coupling_transpose_kernel!,length(seed.mass),a.primitive,a.background,a.cell_current,
        seed,q,w.current,w.background,a.projection,g,ledger)
    current_reconstruction_transpose_gpu!(a.current,a.cell_current,g)
    current_transpose_gpu!(out.field,a.current,a.edge_work,a.face_work,w.dual_volume,g)
    uct_transpose_gpu!(a.primitive,out.field,a.speed,q,w.speed,a.emf,g)
    ideal_face_transpose_gpu!(a.primitive,out.field,a.flux,a.speed,q,g,p.transport)
    primitive_transpose_gpu!(out,s,a.primitive,g,Val(true))
    return out
end

function nonideal_rhs_transpose_gpu!(out,a,control,seed,s,w,p,wall,drive,t,ledger;reuse_rhs=false)
    reuse_rhs || nonideal_rhs_gpu!(w,s,p,wall,drive,t,Val(false))
    g = w.grid
    q = MHD.PrimitiveView(s.field,s.mass,w.primitives)
    foreach(a -> fill!(a,0.0),a.primitive)
    l = ledger.exchange
    wall_draw = drive isa GPUWallFeedback || w.measure_wall
    bulk_draw = !wall_draw && !iszero(l.drive_input) && nonideal_boundary_inflows_gpu(w)[3] > 0
    prepare_transport_seeds!(a,seed,q,g,p.transport,l)
    prepare_electric_seeds!(out.field,a,seed,s,w,l,wall_draw,bulk_draw)
    wall_transpose_gpu!(out.field,a,control,drive,s,w,t)
    projection_transpose_gpu!(a.projection,a.resistance,a.current,a.emf,w,l.ohmic+l.ohmic_quadrature,Val(true))
    launch_points!(nonideal_coupling_transpose_kernel!,length(seed.mass),a.primitive,a.background,a.cell_current,
        a.pressure_gradient,q,w.current,w.background,a.projection,a.resistance,g,p,ledger)
    launch_points!(pressure_gradient_transpose_kernel!,length(seed.mass),a.primitive[8],a.pressure_gradient,g)
    current_reconstruction_transpose_gpu!(a.current,a.cell_current,g)
    current_transpose_gpu!(out.field,a.current,a.edge_work,a.face_work,w.dual_volume,g)
    flux = FluxBundle(w.flux)
    fusion = Val(p.transport.fusion_diagnostic && !iszero(l.fusion_diagnostic))
    for c in (1,2,3,4,8,9)
        arr = a.primitive[c]
        launch_points!(source_transpose_kernel!,length(arr),arr,q,flux,w.wall_heat,g,p.transport,seed,l,c,fusion)
    end
    transport_face_transpose_gpu!(a.primitive,a.flux,a.heat,q,g,p.transport,wall)
    primitive_transpose_gpu!(out,s,a.primitive,g)
    return out
end

"""Device snapshots for the binomial replay schedule or the full-tape audit."""
struct GPURevolvePlan{S}
    checkpoints::Vector{S}
    scratch::S
    steps::Int
    full_tape::Bool
end

function GPURevolvePlan(grid::GPUGrid,steps::Int;slots=ndigits(steps;base=2),full_tape=false)
    steps > 0 && slots > 0 || throw(ArgumentError("trajectory and checkpoint counts must be positive"))
    full_tape || slots <= 2ndigits(steps;base=2) ||
        throw(ArgumentError("checkpoint slots exceed logarithmic budget"))
    capacity = full_tape ? steps : min(slots,steps)
    GPURevolvePlan([GPUState(grid) for _ in 1:capacity],GPUState(grid),steps,full_tape)
end

function record_gpu_checkpoint!(plan,state,step)
    0 <= step < plan.steps || throw(BoundsError(0:plan.steps-1,step))
    if plan.full_tape || step == 0
        copy_gpu_state!(plan.checkpoints[step+1],state)
    end
    return nothing
end

function replay_gpu_checkpoints!(plan,advance!,reverse!;prefilled_slots=1)
    stats = CPU3D.ReplayCounts()
    if plan.full_tape
        stats.peak_slots = length(plan.checkpoints)
        for j in plan.steps:-1:1
            reverse!(plan.checkpoints[j],j-1)
        end
    elseif prefilled_slots == 1
        # The baseline scheduler calls copy_state!, whose array methods copy
        # device to device for GPUState. Only scalar scheduling stays on host.
        CPU3D.replay_interval!(plan.checkpoints,plan.scratch,1,0,plan.steps,advance!,reverse!,stats)
    else
        # The accepted forward pass can supply the checkpoints visited first
        # on the right branch. The ordinary scheduler still handles all other intervals.
        function replay_right!(depth,start,count)
            if depth == prefilled_slots
                CPU3D.replay_interval!(plan.checkpoints,plan.scratch,depth,start,count,advance!,reverse!,stats)
                return nothing
            end
            split = MHD.revolve_split(count,length(plan.checkpoints)-depth+1)
            replay_right!(depth+1,start+split,count-split)
            CPU3D.replay_interval!(plan.checkpoints,plan.scratch,depth,start,split,advance!,reverse!,stats)
            return nothing
        end
        replay_right!(1,0,plan.steps)
    end
    (;peak_slots=stats.peak_slots,recomputed_steps=stats.advances)
end

mutable struct GPUForwardCheckpoints{P}
    plan::P
    steps::Vector{Int}
    used::Bool
end

function GPUForwardCheckpoints(grid,steps)
    plan = GPURevolvePlan(grid,steps;slots=2ndigits(steps;base=2))
    last_step,count = 0,steps
    checkpoint_steps = [last_step]
    for slots in length(plan.checkpoints):-1:2
        count > 1 || break
        split = MHD.revolve_split(count,slots)
        last_step += split
        count -= split
        push!(checkpoint_steps,last_step)
    end
    return GPUForwardCheckpoints(plan,checkpoint_steps,false)
end

function record_forward_checkpoint!(forward::GPUForwardCheckpoints,state,step)
    index = searchsortedfirst(forward.steps,step)
    if index <= length(forward.steps) && forward.steps[index] == step
        copy_gpu_state!(forward.plan.checkpoints[index],state)
    end
    return nothing
end

struct GPUStepAdjoint{A,W,S}
    spatial::A
    workspace::W
    checkpoints::Vector{S}
    substep_tape::Vector{S}
    scratch::S
    first_bar::S
    second_bar::S
    origin_bar::S
    rhs_seed::S
    input_bar::S
    output_bar::S
end

function GPUStepAdjoint(w::GPUForwardWorkspace)
    g = w.grid
    checkpoints = typeof(w.working)[]
    GPUStepAdjoint(GPUSpatialAdjoint(g),w,checkpoints,empty(checkpoints),
        ntuple(_ -> GPUState(g),Val(7))...)
end

const GPU_SUBSTEP_TAPE_MAX_BYTES = 256_000_000

function scale_gpu_state!(out,scale,input)
    return update_gpu_state!(out,input) do src
        scale*src
    end
end

function add_gpu_state!(out,scale,input)
    return update_gpu_state!(out,out,input) do dst,src
        rounded_sum(dst,rounded_product(scale,src))
    end
end

function ideal_substep_transpose_gpu!(out,a,seed,s,p,h,ledger)
    w = a.workspace
    g = w.grid
    ideal_stages_gpu!(s,w,p,h,Val(false))
    thermal_transpose_gpu!(a.second_bar,seed,w.second,g,Val(true))
    scale_gpu_state!(a.first_bar,0.5,a.second_bar)
    scale_gpu_state!(a.rhs_seed,h/2,a.second_bar)
    l = (h/2)*ledger
    ideal_rhs_transpose_gpu!(a.first_bar,a.spatial,a.rhs_seed,w.first,w,p,l;reuse_rhs=true)
    scale_gpu_state!(a.origin_bar,0.5,a.second_bar)
    add_gpu_state!(a.origin_bar,1.0,a.first_bar)
    scale_gpu_state!(a.rhs_seed,h,a.first_bar)
    ideal_rhs_transpose_gpu!(a.origin_bar,a.spatial,a.rhs_seed,w.ideal_origin,w,p,l)
    return thermal_transpose_gpu!(out,a.origin_bar,s,g,Val(false))
end

function nonideal_substep_transpose_gpu!(out,a,control,seed,s,p,wall,drive,t,h,ledger)
    w = a.workspace
    nonideal_stages_gpu!(s,w,p,wall,drive,t,h,Val(false))
    scale_gpu_state!(a.second_bar,2/3,seed)
    scale_gpu_state!(a.rhs_seed,2h/3,seed)
    nonideal_rhs_transpose_gpu!(a.second_bar,a.spatial,control,a.rhs_seed,w.second,w,p,wall,drive,
        t+h/2,(2h/3)*ledger;reuse_rhs=true)
    scale_gpu_state!(a.first_bar,0.25,a.second_bar)
    scale_gpu_state!(a.rhs_seed,h/4,a.second_bar)
    nonideal_rhs_transpose_gpu!(a.first_bar,a.spatial,control,a.rhs_seed,w.first,w,p,wall,drive,t+h,(h/6)*ledger)
    scale_gpu_state!(out,1/3,seed)
    add_gpu_state!(out,0.75,a.second_bar)
    add_gpu_state!(out,1.0,a.first_bar)
    scale_gpu_state!(a.rhs_seed,h,a.first_bar)
    return nonideal_rhs_transpose_gpu!(out,a.spatial,control,a.rhs_seed,s,w,p,wall,drive,t,(h/6)*ledger)
end

function reverse_split_step_gpu!(out,a,control,seed,s,model,drive,t,ledger,counts)
    p,wall,h = model.physics,model.wall,model.dt
    w = a.workspace
    nh,nd = counts
    substeps = 2nd+nh
    # A recorded accepted split can replay its identical stages without reducing
    # the diagnostic ledger or synchronizing again for the positivity checks.
    δ = (h/2)/nd
    substep_time(j) = j < nd ? t+j*δ : t+h/2+(j-nd-nh)*δ
    function advance!(state,start,count)
        for j in start:start+count-1
            if nd <= j < nd+nh
                ideal_substep_gpu!(state,w,p,h/nh,drive,Val(false))
            else
                nonideal_substep_gpu!(state,w,p,wall,drive,substep_time(j),δ,Val(false))
            end
        end
        return nothing
    end
    function reverse!(state,j)
        out_bar,in_bar = isodd(substeps-1-j) ? (a.output_bar,a.input_bar) : (a.input_bar,a.output_bar)
        if nd <= j < nd+nh
            ideal_substep_transpose_gpu!(out_bar,a,in_bar,state,p,h/nh,ledger)
        else
            nonideal_substep_transpose_gpu!(out_bar,a,control,in_bar,state,p,wall,drive,
                substep_time(j),δ,ledger)
        end
        return nothing
    end
    copy_gpu_state!(a.output_bar,seed)
    state_bytes = sizeof(Float64)*sum(length,MHD.state_arrays(s))
    if substeps <= GPU_SUBSTEP_TAPE_MAX_BYTES ÷ state_bytes
        tape = a.substep_tape
        while length(tape) < substeps
            push!(tape,GPUState(w.grid))
        end
        copy_gpu_state!(tape[1],s)
        for j in 2:substeps
            copy_gpu_state!(tape[j],tape[j-1])
            advance!(tape[j],j-2,1)
        end
        for j in substeps:-1:1
            reverse!(tape[j],j-1)
        end
    else
        while length(a.checkpoints) < max(3,ndigits(substeps;base=2))
            push!(a.checkpoints,GPUState(w.grid))
        end
        copy_gpu_state!(a.checkpoints[1],s)
        CPU3D.replay_interval!(a.checkpoints,a.scratch,1,0,substeps,advance!,reverse!,CPU3D.ReplayCounts())
    end
    return copy_gpu_state!(out,isodd(substeps) ? a.input_bar : a.output_bar)
end

gpu_control_cotangents(::CPU3D.ZeroDrive) = CUDA.zeros(Float64,0,0,0)
gpu_control_cotangents(d::MHD.BoundaryDrive) = CUDA.zeros(Float64,size(d.coefficients))
gpu_control_cotangents(d::GPUWallFeedback) = CUDA.zeros(Float64,size(d.design.gains))

"""Differentiate a fixed accepted trajectory with device-resident primal and adjoint states.

The terminal callback receives the device cotangent, final state, integrated
ledger and GPU grid. Optional snapshot seeds have the same device contract.
The replay keeps the subdivisions chosen by the original forward trajectory.
The accepted forward endpoint and its subdivisions can seed a Revolve run.
"""
function trajectory_adjoint_gpu(initial::GPUState,model::CPU3D.TrajectoryModel3D,w::GPUForwardWorkspace,steps,
        objective!::F;slots=ndigits(steps;base=2),full_tape=false,snapshot_seeds=nothing,accepted_forward=nothing) where {F}
    g = w.grid
    size(initial.mass) == model.grid.cells == g.cells ||
        throw(DimensionMismatch("initial state, trajectory, and CUDA workspace use different grids"))
    h = model.dt
    isfinite(h) && h > 0 || throw(ArgumentError("the time step must be finite and positive"))
    forward_checkpoints = accepted_forward === nothing ? nothing : get(accepted_forward,:checkpoints,nothing)
    if forward_checkpoints === nothing
        plan = GPURevolvePlan(g,steps;slots,full_tape)
        prefilled_slots = 1
    else
        plan = forward_checkpoints.plan
        plan.steps == steps && length(plan.checkpoints) == min(slots,steps) && !full_tape ||
            throw(ArgumentError("accepted forward checkpoints do not match the requested Revolve plan"))
        prefilled_slots = forward_checkpoints.used ? 1 : length(forward_checkpoints.steps)
        forward_checkpoints.used = true
    end
    drive = upload_drive(model.drive)
    bar,input_bar = ntuple(_ -> GPUState(g),Val(2))
    a = GPUStepAdjoint(w)
    p,wall = model.physics,model.wall
    if accepted_forward === nothing
        final = copy_gpu_state!(GPUState(g),initial)
        ledger = CPU3D.TwoFluidLedger()
        subdivisions = Vector{NTuple{2,Int}}(undef,steps)
        for j in 0:steps-1
            record_gpu_checkpoint!(plan,final,j)
            part,nh,nd = prepare_gpu_step!(w,final,p,wall,drive,j*h,h)
            copy_gpu_state!(final,w.working)
            subdivisions[j+1] = (nh,nd)
            ledger += part
        end
    else
        !full_tape || throw(ArgumentError("an accepted forward endpoint cannot supply a full tape"))
        (;final,ledger,subdivisions) = accepted_forward
        size(final.mass) == g.cells && length(subdivisions) == steps ||
            throw(DimensionMismatch("accepted forward trajectory and Revolve plan differ"))
        record_gpu_checkpoint!(plan,initial,0)
    end
    value,ledger_seed = objective!(bar,final,ledger,g)
    control = gpu_control_cotangents(drive)
    function advance!(state,start,count)
        for j in start:start+count-1
            nh,nd = subdivisions[j+1]
            attempt_gpu_step!(w,state,p,wall,drive,j*h,h,nh,nd,Val(false))
            copy_gpu_state!(state,w.working)
        end
        return nothing
    end
    function reverse!(state,j)
        reverse_split_step_gpu!(input_bar,a,control,bar,state,model,drive,j*h,ledger_seed,subdivisions[j+1])
        if snapshot_seeds !== nothing && j in snapshot_seeds.steps
            snapshot_seeds.add_seed!(input_bar,state,j,g)
        end
        copy_gpu_state!(bar,input_bar)
        return nothing
    end
    replay = replay_gpu_checkpoints!(plan,advance!,reverse!;prefilled_slots)
    background_transpose_gpu!(a.spatial.face_work,a.spatial.background,g)
    return (;value,final,ledger,initial_gradient=bar,wall_gradient=vec(control),
        background_gradient=a.spatial.face_work,replay...)
end

function coil_trajectory_adjoint_gpu(initial::GPUState,model::CPU3D.TrajectoryModel3D,layout,x,steps,objective!;
        kwargs...)
    coil = CPU3D.L5Alpha.prepare_field(CPU3D.L5Alpha.windings(layout,x))
    background = CPU3D.project_background(coil,model.grid)
    w = GPUForwardWorkspace(model.grid,background)
    run = trajectory_adjoint_gpu(initial,model,w,steps,objective!;kwargs...)
    background_bar = MHD.FaceFluxes(map(Array,MHD.face_arrays(run.background_gradient))...)
    return (;run...,coil_gradient=CPU3D.background_vjp(layout,coil,model.grid,background_bar))
end
