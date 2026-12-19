struct MHD3DWorkspace
    base::MHDWorkspace{Float64}
    background_flux::FaceFluxes{Float64}
    background::NTuple{3,Array{Float64,3}}
    magnetic_bar::FaceFluxes{Float64}
    dual_volume::EdgeVoltages{Float64}
    current::EdgeVoltages{Float64}
    projected::EdgeVoltages{Float64}
    resistance::EdgeVoltages{Float64}
    measure_wall::Bool
    cell_work::NTuple{6,Array{Float64,3}}
end

function MHD3DWorkspace(g, flux::FaceFluxes;measure_wall=false)
    background = ntuple(_ -> zeros(g.cells),Val(3))
    @inbounds for index in CartesianIndices(g.cells)
        b = cell_field_3d(flux,g,Tuple(index)...)
        for d in 1:3
            background[d][index] = b[d]
        end
    end
    MHD3DWorkspace(MHDWorkspace(g),flux,background,FaceFluxes(g),dual_volumes(g),
        EdgeVoltages(g),EdgeVoltages(g),EdgeVoltages(g),measure_wall,ntuple(_->zeros(g.cells),Val(6)))
end

@inline function background_at(w,i,j,k)
    @inbounds (w.background[1][i,j,k],w.background[2][i,j,k],w.background[3][i,j,k])
end

struct TwoFluidLedger
    exchange::MHDLedger{Float64}
    coil_force_Ns::NTuple{3,Float64}
    coil_torque_Nms::Float64
    coil_work_J::Float64
    hall_work_J::Float64
    biermann_magnetic_work_J::Float64
    peak_electric_V_m::Float64
    peak_radial_wall_T::Float64
    gross_radial_wall_heat_J::Float64
end

TwoFluidLedger(l,f,t,w,h,b) = TwoFluidLedger(l,f,t,w,h,b,0.0,0.0,0.0)

TwoFluidLedger() = TwoFluidLedger(MHDLedger(),(0.0,0.0,0.0),0.0,0.0,0.0,0.0)

@inline function Base.:+(a::TwoFluidLedger,b::TwoFluidLedger)
    TwoFluidLedger(a.exchange+b.exchange,biot_add(a.coil_force_Ns,b.coil_force_Ns),
        a.coil_torque_Nms+b.coil_torque_Nms,a.coil_work_J+b.coil_work_J,
        a.hall_work_J+b.hall_work_J,a.biermann_magnetic_work_J+b.biermann_magnetic_work_J,
        max(a.peak_electric_V_m,b.peak_electric_V_m),max(a.peak_radial_wall_T,b.peak_radial_wall_T),
        a.gross_radial_wall_heat_J+b.gross_radial_wall_heat_J)
end

@inline function Base.:*(scale::Real,x::TwoFluidLedger)
    TwoFluidLedger(scale*x.exchange,biot_scale(scale,x.coil_force_Ns),scale*x.coil_torque_Nms,
        scale*x.coil_work_J,scale*x.hall_work_J,scale*x.biermann_magnetic_work_J,
        x.peak_electric_V_m,x.peak_radial_wall_T,scale*x.gross_radial_wall_heat_J)
end

function balance_defects(initial, final, ledger::TwoFluidLedger)
    l = ledger.exchange
    inclusive = MHDLedger(l.mass,l.axial_momentum+ledger.coil_force_Ns[3],
        l.angular_momentum+ledger.coil_torque_Nms,l.fluid_energy,l.poynting,l.wall_heat,
        l.radiation,l.ohmic,l.ohmic_quadrature,l.fusion_diagnostic,l.drive_input,l.numerical_floor_injection_J)
    L5MHD.balance_defects(initial,final,inclusive)
end

@inline function project_cell_electric!(e,g,i,j,k,E)
    volume = g.volume[i]
    project_to_edges!(e.r,volume*E[1],g,i,j,k,Val(1))
    project_to_edges!(e.z,volume*E[2],g,i,j,k,Val(2))
    project_to_edges!(e.φ,volume*E[3],g,i,j,k,Val(3))
    nothing
end

function average_axis!(arr,g)
    iszero(g.rf[1]) || return nothing
    @inbounds for j in axes(arr,2)
        value = sum(@view arr[1,j,:])/size(arr,3)
        for k in axes(arr,3)
            arr[1,j,k] = value
        end
    end
    nothing
end

function add_projected_direction!(emf,projected,resistance,volume,current,g,direction,resistive)
    work = 0.0
    @inbounds for index in CartesianIndices(emf)
        i,j,k = Tuple(index)
        if active_edge(g,i,j,direction)
            E = projected[index]
            if resistive
                J = current[index]
                ηJ = resistance[index]*J
                E += ηJ
                work += ηJ*J
            end
            emf[index] += edge_length(g,i,direction)*E/volume[index]
        end
    end
    work
end

function add_projected_electric!(w,g,resistive)
    out, e, η, V, J = w.base.emf,w.projected,w.resistance,w.dual_volume,w.current
    average_axis!(e.z,g)
    resistive && average_axis!(η.z,g)
    qr = add_projected_direction!(out.r,e.r,η.r,V.r,J.r,g,Val(1),resistive)
    qz = add_projected_direction!(out.z,e.z,η.z,V.z,J.z,g,Val(2),resistive)
    qφ = add_projected_direction!(out.φ,e.φ,η.φ,V.φ,J.φ,g,Val(3),resistive)
    qr+qz+qφ
end

function close_periodic_edges!(e,g)
    g.periodic_z || return nothing
    @inbounds for arr in (e.r,e.φ), k in axes(arr,3), i in axes(arr,1)
        arr[i,end,k] = arr[i,1,k]
    end
    nothing
end

function prescribe_wall_voltage!(e,g,drive::D,time,f) where {D}
    nr,nz,nφ = g.cells
    @inbounds for k in 1:nφ
        for j in 1:nz
            e.z[nr+1,j,k] = g.dz*drive(g.z[j],(k-1)*g.dφ,time)[1]
        end
        for j in 1:nz+1
            active_edge(g,nr,j,Val(1)) || continue
            e.φ[nr+1,j,k] = g.length_φ[end]*drive(g.zf[j],(k-0.5)*g.dφ,time)[2]
        end
    end
    close_periodic_edges!(e,g)
    0.0
end

function wall_stage_budget(drive,w,s,g,poynting)
    w.measure_wall && return measured_wall_stage(w,s,g)
    max(0.0,poynting),0.0,0.0
end

wall_stage_budget(::BoundWallFeedback3D,w,s,g,poynting) = measured_wall_stage(w,s,g)

function measured_wall_stage(w,s,g)
    nr,nz,nφ = g.cells
    electric_power,wall_heat = 0.0,0.0
    @inbounds for k in 1:nφ, j in 1:nz
        electric_power += max(0.0,-w.base.poynting.r[nr+1,j,k])
        wall_heat += abs(w.base.wall_heat.r[nr+1,j,k])
    end
    electric_power,wall_field_maximum(s,w.background_flux,g),wall_heat
end

ideal_wall_budget(drive,l,w,g) = w.measure_wall ? measured_ideal_wall(l,w,g) : l

ideal_wall_budget(::BoundWallFeedback3D,l,w,g) = measured_ideal_wall(l,w,g)

function measured_ideal_wall(l,w,g)
    b = w.base
    peak = max(wall_field_maximum(b.hyper_origin,w.background_flux,g),
        wall_field_maximum(b.first,w.background_flux,g),wall_field_maximum(b.second,w.background_flux,g))
    TwoFluidLedger(l.exchange,l.coil_force_Ns,l.coil_torque_Nms,l.coil_work_J,l.hall_work_J,
        l.biermann_magnetic_work_J,0.0,peak,0.0)
end

function setup_electrodynamics!(w,s,g)
    perturbation_current!(w.current,w.magnetic_bar,s.field,w.dual_volume,g)
    clear_edges!(w.projected)
    nothing
end

function ideal_rhs!(w,s,g,p)
    b = w.base
    cached = cache_3d!(b.primitives,s,g,Val(true))
    ideal_faces_3d!(b,cached,g,p.transport)
    ideal_edges_3d!(b,cached,g)
    setup_electrodynamics!(w,s,g)
    nr,nz,nφ = g.cells
    @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
        v = L5MHD.primitive_at(cached,g,i,j,k).v
        E = cross_cyl(background_at(w,i,j,k),v)
        project_cell_electric!(w.projected,g,i,j,k,E)
    end
    add_projected_electric!(w,g,false)
    close_periodic_edges!(b.emf,g)
    poynting_faces_3d!(b.poynting,s.field,b.emf,g)
    faraday!(b.slope.field,b.emf,g)
    force, torque, work = (0.0,0.0,0.0),0.0,0.0
    rhs = L5MHD.fluid_arrays(b.slope)
    @inbounds for k in 1:nφ
        sinφ, cosφ = sincos((k-0.5)*g.dφ)
        for j in 1:nz, i in 1:nr
            V = g.volume[i]
            for a in 1:6
                rhs[a][i,j,k] = -L5MHD.outward_difference(b.flux[a],g,i,j,k)/V
            end
            J = cell_current(w.current,g,i,j,k)
            f = cross_cyl(J,background_at(w,i,j,k))
            rhs[2][i,j,k] += radial_geometry_3d(b,cached,g,i,j,k)+f[1]
            rhs[3][i,j,k] += f[2]
            rhs[4][i,j,k] += g.r[i]*f[3]
            rhs[5][i,j,k] -= L5MHD.outward_difference(b.poynting,g,i,j,k)/V
            force = biot_add(force,biot_scale(V,(cosφ*f[1]-sinφ*f[3],sinφ*f[1]+cosφ*f[3],f[2])))
            torque += V*g.r[i]*f[3]
            work += V*biot_dot(L5MHD.primitive_at(cached,g,i,j,k).v,f)
        end
    end
    inflow = ntuple(a -> L5MHD.boundary_inflow(b.flux[a],g),Val(6))
    l = MHDLedger(inflow[1],inflow[3],inflow[4],inflow[5],L5MHD.boundary_inflow(b.poynting,g),
        0.0,0.0,0.0,0.0,0.0,0.0,0.0)
    TwoFluidLedger(l,force,torque,work,0.0,0.0)
end

# One task owns a complete destination plane. Visit the two contributing
# planes in their original CSC-like (k,j,i) order, including the periodic wrap.
function project_work_plane!(w,g,k)
    nr,nz,nφ=g.cells
    e=w.projected;r=w.resistance
    ex,ey,ez,η=w.cell_work
    km=k==1 ? nφ : k-1
    @inbounds for src in minmax(km,k), j in 1:nz, i in 1:nr
        jp=upper_axial_edge(g,j)
        left=radial_left_weight(g,i)/2;right=.5-left
        x=ex[i,j,src];y=ey[i,j,src];v=η[i,j,src]
        e.r[i,j,k]+=.25x;e.r[i,jp,k]+=.25x
        r.r[i,j,k]+=.25v;r.r[i,jp,k]+=.25v
        e.z[i,j,k]+=left*y;e.z[i+1,j,k]+=right*y
        r.z[i,j,k]+=left*v;r.z[i+1,j,k]+=right*v
        if src==k
            z=ez[i,j,k]
            for row in (j,jp)
                e.φ[i,row,k]+=left*z;e.φ[i+1,row,k]+=right*z
                r.φ[i,row,k]+=left*v;r.φ[i+1,row,k]+=right*v
            end
        end
    end
end

function parallel_nonideal_work!(w,cached,g,p)
    nr,nz,nφ=g.cells
    ex,ey,ez,η,hwork,pwork=w.cell_work
    Threads.@threads for k in 1:nφ
        @inbounds for j in 1:nz,i in 1:nr
            q=L5MHD.primitive_at(cached,g,i,j,k)
            J=cell_current(w.current,g,i,j,k)
            grad=electron_pressure_gradient(cached,g,i,j,k)
            hall,pressure=electric_nonideal(q,J,background_at(w,i,j,k),grad,p)
            E=biot_add(hall,pressure)
            V=g.volume[i]
            ex[i,j,k]=V*E[1];ey[i,j,k]=V*E[2];ez[i,j,k]=V*E[3]
            η[i,j,k]=V*L5MHD.spitzer_resistivity(p.transport,L5MHD.electron_temperature(q,p.transport.fuel))
            hwork[i,j,k]=V*biot_dot(J,hall)
            pwork[i,j,k]=V*biot_dot(J,pressure)
        end
    end
    Threads.@threads for k in 1:nφ
        project_work_plane!(w,g,k)
    end
    hall_work=pressure_work=0.
    @inbounds for idx in eachindex(hwork)
        hall_work-=hwork[idx];pressure_work-=pwork[idx]
    end
    hall_work,pressure_work
end

function nonideal_electric!(w,cached,g,p,drive::D,time) where {D}
    setup_electrodynamics!(w,cached,g)
    clear_edges!(w.resistance)
    clear_edges!(w.base.emf)
    hall_work, pressure_work = 0.0,0.0
    nr,nz,nφ = g.cells
    if Threads.nthreads()>1 && nφ>1 && nr*nz*nφ>=8192
        hall_work,pressure_work=parallel_nonideal_work!(w,cached,g,p)
    else
        @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
            q = L5MHD.primitive_at(cached,g,i,j,k)
            J = cell_current(w.current,g,i,j,k)
            grad = electron_pressure_gradient(cached,g,i,j,k)
            hall,pressure = electric_nonideal(q,J,background_at(w,i,j,k),grad,p)
            project_cell_electric!(w.projected,g,i,j,k,biot_add(hall,pressure))
            η = L5MHD.spitzer_resistivity(p.transport,L5MHD.electron_temperature(q,p.transport.fuel))
            project_cell_electric!(w.resistance,g,i,j,k,(η,η,η))
            hall_work -= g.volume[i]*biot_dot(J,hall)
            pressure_work -= g.volume[i]*biot_dot(J,pressure)
        end
    end
    ohmic = add_projected_electric!(w,g,true)
    electric_bound = prescribe_wall_voltage!(w.base.emf,g,drive,time,cached.field)
    ohmic,hall_work,pressure_work,electric_bound
end

function nonideal_rhs!(w,s,g,p,wall,drive::D,time) where {D}
    b = w.base
    cached = cache_3d!(b.primitives,s,g)
    ohmic,hall_work,pressure_work,electric_bound = nonideal_electric!(w,cached,g,p,drive,time)
    poynting_faces_3d!(b.poynting,s.field,b.emf,g)
    tr=p.transport
    insulating=iszero(tr.viscosity) && iszero(tr.conductivity_e) && iszero(tr.conductivity_i) &&
            iszero(wall.electron_transfer) && iszero(wall.ion_transfer)
    if insulating
        # Every face contribution is identically zero. Clear the reused
        # buffers, including wall meters, without recomputing temperatures.
        for f in (b.flux...,b.wall_heat),a in L5MHD.face_arrays(f)
            fill!(a,0.)
        end
    else
        L5MHD.diffusion_faces!(b,cached,g,tr,wall)
    end
    faraday!(b.slope.field,b.emf,g)
    radiation,fusion = 0.0,0.0
    rhs = L5MHD.fluid_arrays(b.slope)
    nr,nz,nφ = g.cells
    if insulating && Threads.nthreads()>1 && nr*nz*nφ>=8192
        loss,production=w.cell_work
        Threads.@threads for k in 1:nφ
            @inbounds for j in 1:nz,i in 1:nr
                V=g.volume[i]
                sources,brem,release=L5MHD.diffusion_sources(cached,g,tr,i,j,k,ntuple(_->0.,Val(6)),0.)
                rhs[1][i,j,k]=0.;rhs[2][i,j,k]=sources[1]
                rhs[3][i,j,k]=0.;rhs[4][i,j,k]=0.
                rhs[5][i,j,k]=-L5MHD.outward_difference(b.poynting,g,i,j,k)/V-brem
                rhs[6][i,j,k]=sources[2]
                loss[i,j,k]=V*brem;production[i,j,k]=V*release
            end
        end
        @inbounds for idx in eachindex(loss)
            radiation+=loss[idx];fusion+=production[idx]
        end
    else
        @inbounds for k in 1:nφ, j in 1:nz, i in 1:nr
            V = g.volume[i]
            base = ntuple(a -> -L5MHD.outward_difference(b.flux[a],g,i,j,k)/V,Val(6))
            heat = L5MHD.outward_difference(b.wall_heat,g,i,j,k)/V
            sources,brem,release = L5MHD.diffusion_sources(cached,g,p.transport,i,j,k,base,heat)
            rhs[1][i,j,k] = base[1]
            rhs[2][i,j,k] = base[2]+sources[1]
            rhs[3][i,j,k] = base[3]
            rhs[4][i,j,k] = base[4]
            rhs[5][i,j,k] = base[5]-L5MHD.outward_difference(b.poynting,g,i,j,k)/V-brem
            rhs[6][i,j,k] = base[6]+sources[2]
            radiation += V*brem
            fusion += V*release
        end
    end
    poynting = L5MHD.boundary_inflow(b.poynting,g)
    draw,wall_field,wall_heat = wall_stage_budget(drive,w,s,g,poynting)
    l = MHDLedger(0.0,L5MHD.boundary_inflow(b.flux[3],g),L5MHD.boundary_inflow(b.flux[4],g),
        0.0,poynting,-L5MHD.boundary_inflow(b.wall_heat,g),radiation,ohmic,ohmic,fusion,draw,0.0)
    TwoFluidLedger(l,(0.0,0.0,0.0),0.0,0.0,hall_work,pressure_work,electric_bound,wall_field,wall_heat)
end

function rk_update!(out,anchor,previous,slope,h,weight)
    arrays = map(L5MHD.state_arrays,(out,anchor,previous,slope))
    for a in eachindex(arrays[1])
        dest,origin,old,rhs = map(x -> x[a],arrays)
        @inbounds for index in eachindex(dest)
            dest[index] = origin[index]+weight*((old[index]-origin[index])+h*rhs[index])
        end
    end
    out
end

function ideal_stages!(s,w,g,p,h)
    b = w.base
    origin = L5MHD.convert_thermal_component!(b.hyper_origin,s,g,Val(false))
    a = ideal_rhs!(w,origin,g,p)
    L5MHD.update_state!(b.first,origin,h,b.slope)
    L5MHD.check_state(b.first,g,:ideal_euler,Val(true))
    c = ideal_rhs!(w,b.first,g,p)
    rk_update!(b.second,origin,b.first,b.slope,h,0.5)
    L5MHD.check_state(b.second,g,:ideal_accepted,Val(true))
    (h/2)*(a+c)
end

function ideal_substep!(s,w,g,p,h,drive)
    ledger = ideal_stages!(s,w,g,p,h)
    L5MHD.convert_thermal_component!(s,w.base.second,g,Val(true))
    ideal_wall_budget(drive,ledger,w,g)
end

function nonideal_stages!(s,w,g,p,wall,drive::D,t,h) where {D}
    b = w.base
    a = nonideal_rhs!(w,s,g,p,wall,drive,t)
    L5MHD.update_state!(b.first,s,h,b.slope)
    L5MHD.check_state(b.first,g,:twofluid_euler)
    c = nonideal_rhs!(w,b.first,g,p,wall,drive,t+h)
    rk_update!(b.second,s,b.first,b.slope,h,0.25)
    L5MHD.check_state(b.second,g,:twofluid_second)
    d = nonideal_rhs!(w,b.second,g,p,wall,drive,t+h/2)
    a,c,d
end

function nonideal_substep!(s,w,g,p,wall,drive::D,t,h) where {D}
    b = w.base
    a,c,d = nonideal_stages!(s,w,g,p,wall,drive,t,h)
    rk_update!(s,s,b.second,b.slope,h,2/3)
    L5MHD.check_state(s,g,:twofluid_accepted)
    (h/6)*(a+c+4*d)
end

# Damped, second-order Runge–Kutta–Chebyshev coefficients. The extended
# interval is on the dissipative real axis. Hall and Biermann paths keep
# the SSP reference unless their dispersive stability is established.
function rkc2_coefficients(stages::Int)
    stages>=2 || throw(ArgumentError("RKC2 needs at least two stages"))
    w0=1+2/(13stages^2)
    T=zeros(stages+1);dT=similar(T);ddT=similar(T)
    T[1]=1;T[2]=w0;dT[1]=0;dT[2]=1;ddT[1]=ddT[2]=0
    for i in 3:stages+1
        T[i]=2w0*T[i-1]-T[i-2]
        dT[i]=2T[i-1]+2w0*dT[i-1]-dT[i-2]
        ddT[i]=4dT[i-1]+2w0*ddT[i-1]-ddT[i-2]
    end
    w1=dT[end]/ddT[end]
    b=zeros(stages+1)
    for i in 3:stages+1; b[i]=ddT[i]/dT[i]^2; end
    b[1]=b[2]=b[3]
    (;w0,w1,T,dT,b)
end

function nonideal_rkc2!(state,w,g,p,wall,drive,t,dt,stages)
    coefficients=rkc2_coefficients(stages)
    (;w0,w1,T,dT,b)=coefficients
    base=w.base
    initial=L5MHD.copy_state!(base.diffusion_origin,state)
    rate0=nonideal_rhs!(w,initial,g,p,wall,drive,t)
    L5MHD.copy_state!(base.diffusion_slope,base.slope)
    old,previous,current=initial,base.diffusion_first,base.diffusion_second
    first_weight=w1*b[2]
    L5MHD.update_state!(previous,initial,dt*first_weight,base.diffusion_slope)
    L5MHD.check_state(previous,g,(:rkc2,1))
    old_ledger=TwoFluidLedger();previous_ledger=(dt*first_weight)*rate0
    for j in 2:stages
        i=j+1
        c=w1*b[i-1]*dT[i-1]
        rate=nonideal_rhs!(w,previous,g,p,wall,drive,t+c*dt)
        mu=2w0*b[i]/b[i-1];nu=-b[i]/b[i-2]
        h=2dt*w1*b[i]/b[i-1]
        h0=-(1-b[i-1]*T[i-1])*h
        L5MHD.rkl_stage!(current,previous,old,initial,base.slope,base.diffusion_slope,mu,nu,h,h0)
        L5MHD.check_state(current,g,(:rkc2,j))
        ledger=mu*previous_ledger+nu*old_ledger+h*rate+h0*rate0
        old_ledger,previous_ledger=previous_ledger,ledger
        old,previous,current=previous,current,previous
    end
    L5MHD.copy_state!(state,previous)
    previous_ledger
end

function step_counts(s,w,g,p,wall,h)
    ideal,nonideal = step_rates(s,w,g,p,wall)
    max(1,ceil(Int,h*ideal/0.35)),max(1,ceil(Int,(h/2)*nonideal/0.15))
end

function step_rates(s,w,g,p,wall)
    hyperbolic,diffusive = 0.0,0.0
    transport = p.transport
    @inbounds for index in CartesianIndices(g.cells)
        i,j,k = Tuple(index)
        q = primitive_3d(s,g,i,j,k,Val(false))
        b = biot_add(q.b,background_at(w,i,j,k))
        bnorm = sqrt(L5MHD.norm2(b))
        speed = sqrt((L5MHD.γ*L5MHD.pressure(q)+bnorm^2/μ₀)/q.ρ)
        distances = (g.dr,g.dz,g.r[i]*g.dφ)
        rate = (abs(q.v[1])+speed)/distances[1] + (abs(q.v[2])+speed)/distances[2] +
            (abs(q.v[3])+speed)/distances[3]
        hyperbolic = max(rate,hyperbolic)
        ion_mass=transport.fuel.effective_mass_kg
        Te = L5MHD.electron_temperature(q,transport.fuel)
        η = L5MHD.spitzer_resistivity(transport,Te)
        inverse_heat_capacity = γ_minus_one*ion_mass/(k_B*q.ρ)
        whistler = p.hall*bnorm*ion_mass/(μ₀*e_charge*q.ρ)
        thermal = inverse_heat_capacity*max(transport.conductivity_e,transport.conductivity_i)
        wall_rate = i == 1 || i == g.cells[1] || (!g.periodic_z && (j == 1 || j == g.cells[2])) ?
            2inverse_heat_capacity*max(wall.electron_transfer,wall.ion_transfer)/min(g.dr,g.dz) : 0.0
        collisions = transport.exchange ? 3q.ρ*η*e_charge^2/ion_mass^2 : 0.0
        diffusion = (η/μ₀+whistler+thermal+2transport.viscosity)*
            (inv(distances[1])^2+inv(distances[2])^2+inv(distances[3])^2)
        diffusive = max(diffusion+wall_rate+collisions,diffusive)
    end
    hyperbolic,diffusive
end

function attempt_step!(s,w,g,p,wall,drive::D,t,h,nh,nd;nonideal_solver::Symbol=:ssp_rk3) where {D}
    working = L5MHD.copy_state!(w.base.accepted_state,s)
    δ = (h/2)/nd
    l = TwoFluidLedger()
    if nonideal_solver==:rkc2
        l += nonideal_rkc2!(working,w,g,p,wall,drive,t,h/2,nd)
    else
        for j in 0:nd-1
            l += nonideal_substep!(working,w,g,p,wall,drive,t+j*δ,δ)
        end
    end
    for _ in 1:nh
        l += ideal_substep!(working,w,g,p,h/nh,drive)
    end
    if nonideal_solver==:rkc2
        l += nonideal_rkc2!(working,w,g,p,wall,drive,t+h/2,h/2,nd)
    else
        for j in 0:nd-1
            l += nonideal_substep!(working,w,g,p,wall,drive,t+h/2+j*δ,δ)
        end
    end
    l
end

function prepare_step!(s,w,g,p,wall,drive::D,t,h;nonideal_solver::Symbol=:ssp_rk3) where {D}
    nonideal_solver in (:ssp_rk3,:rkc2,:auto) || throw(ArgumentError("unsupported MHD nonideal time integrator"))
    dispersive=!iszero(p.hall) || !iszero(p.electron_pressure)
    nonideal_solver==:rkc2 && dispersive && throw(ArgumentError("RKC2 requires a dissipative nonideal operator"))
    ideal,nonideal=step_rates(s,w,g,p,wall)
    nh=max(1,ceil(Int,h*ideal/0.35))
    nd=max(1,ceil(Int,(h/2)*nonideal/0.15))
    stages=max(2,ceil(Int,sqrt(1+h*nonideal)))
    selected=nonideal_solver==:rkc2 || (nonideal_solver==:auto && !dispersive && stages<3nd) ? :rkc2 : :ssp_rk3
    for trial in 1:5
        try
            work_count=selected==:rkc2 ? stages : nd
            ledger=attempt_step!(s,w,g,p,wall,drive,t,h,nh,work_count;nonideal_solver=selected)
            return ledger,nh,work_count
        catch err
            # Recompute from the untouched state. No injected heat or mass is
            # carried into the retry, and the same decisions replay in reverse.
            err isa DomainError && trial < 5 || rethrow()
            nh *= 2
            nd *= 2
            selected=:ssp_rk3
        end
    end
    error("split step exhausted its positivity retries")
end

# Directional derivative of the staggered magnetic energy density (J/m³/s).
@inline function magnetic_rate(f,df,g,i,j,k)
    kp=next_periodic(k,g.cells[3])
    r(a)=L5MHD.radial_field(f,g,a,j,k)*L5MHD.radial_field(df,g,a,j,k)
    z(a)=L5MHD.axial_field(f,g,i,a,k)*L5MHD.axial_field(df,g,i,a,k)
    φ(a)=L5MHD.azimuthal_field(f,g,i,j,a)*L5MHD.azimuthal_field(df,g,i,j,a)
    ((g.rf[i]*r(i)+g.rf[i+1]*r(i+1))/g.r[i]+z(j)+z(j+1)+φ(k)+φ(kp))/(2μ₀)
end

function unsplit_rhs!(w,s,g,p,wall,drive,time)
    b=w.base
    ideal=ideal_rhs!(w,L5MHD.convert_thermal_component!(b.hyper_origin,s,g,Val(false)),g,p)
    a=L5MHD.copy_state!(b.diffusion_slope,b.slope)
    # Ideal flux 6 transports ρ f_e; the common unknown is e_i = (1-f_e)(E-K-M).
    @inbounds for I in CartesianIndices(g.cells)
        i,j,k=Tuple(I)
        q=L5MHD.primitive_at(s,g,i,j,k)
        dK=q.v[1]*a.radial_momentum[I]+q.v[2]*a.axial_momentum[I]+
            q.v[3]*a.angular_momentum[I]/g.r[i]-0.5*L5MHD.norm2(q.v)*a.mass[I]
        dU=a.energy[I]-dK-magnetic_rate(s.field,a.field,g,i,j,k)
        U=q.ee+q.ei
        a.ion_energy[I]=q.ei/U*dU+(q.ee*a.mass[I]-U*a.ion_energy[I])/q.ρ
    end
    nonideal=nonideal_rhs!(w,s,g,p,wall,drive,time)
    for (dst,src) in zip(L5MHD.state_arrays(b.slope),L5MHD.state_arrays(a))
        dst .+= src
    end
    ideal+nonideal
end

function backward_scales(s,g)
    ρ=maximum(s.mass); E=maximum(s.energy); m=sqrt(ρ*E)
    flux=sqrt(2μ₀*E)*max(maximum(g.area_r),maximum(g.area_z),g.dr*g.dz)
    (ρ,m,m,m*maximum(g.r),E,maximum(s.ion_energy),flux,flux,flux)
end

# One inexact Newton correction in dimensionless increments. Arnoldi never
# forms a spatial Jacobian; the small least-squares problem uses QR.
function krylov_correction(residual!,x,f,dimension)
    β=norm(f); n=length(x); m=min(n,dimension)
    V=Matrix{Float64}(undef,n,m+1); H=zeros(m+1,m); rhs=zeros(m+1); rhs[1]=β
    @views V[:,1] .= -f ./ β
    trial=similar(x); y=similar(f)
    δ=sqrt(eps(Float64))*(1+norm(x))
    for j in 1:m
        # A finite-difference probe can cross a positivity boundary even
        # when the nonlinear step stays inside. Only retry that specific
        # state check, never a failure of the physical flux operator.
        for probe in 0:33
            h=ldexp(isodd(probe) ? -δ : δ,-div(probe,2))
            @views @. trial=x+h*V[:,j]
            trial==x && throw(DomainError(h,"unresolved Krylov displacement"))
            try
                residual!(y,trial)
            catch err
                probe<33 && err isa DomainError && err.val isa NamedTuple &&
                    get(err.val,:stage,nothing)===:implicit_trial || rethrow()
                continue
            end
            @. y=(y-f)/h
            break
        end
        for pass in 1:2, i in 1:j
            v=view(V,:,i); c=dot(v,y); H[i,j]+=c
            axpy!(-c,v,y)
        end
        H[j+1,j]=norm(y)
        A=view(H,1:j+1,1:j); b=view(rhs,1:j+1)
        coeff=A\b
        if j==m || iszero(H[j+1,j]) || norm(A*coeff-b)<=0.01β
            return view(V,:,1:j)*coeff
        end
        @views V[:,j+1] .= y ./ H[j+1,j]
    end
    error("empty Krylov space")
end

"""Unsplit backward Euler with endpoint wall forcing and a conservative CT update.

The nonlinear tolerance controls the scaled step residual, not temporal error.
The caller must resolve forcing and verify the step size by refinement.
"""
function implicit_step!(s,w::MHD3DWorkspace,g,p,wall,drive,t,h;
        max_newton::Int=16,krylov_dim::Int=32)
    isfinite(h) && h>0 && isfinite(t+h) && t+h>t || throw(ArgumentError("invalid implicit time interval"))
    max_newton>0 && krylov_dim>0 || throw(ArgumentError("invalid Newton or Krylov budget"))
    L5MHD.check_state(s,g,:implicit_initial)
    scales=backward_scales(s,g)
    base=L5MHD.state_arrays(s); trial=w.base.first
    slopes=L5MHD.state_arrays(w.base.slope)
    function residual!(out,x)
        offset=0
        for (u,u0,scale) in zip(L5MHD.state_arrays(trial),base,scales)
            @inbounds for i in eachindex(u)
                u[i]=u0[i]+scale*x[offset+i]
            end
            offset+=length(u)
        end
        L5MHD.check_state(trial,g,:implicit_trial)
        # A Krylov probe or a projected-endpoint check must not replace
        # the flux ledger that generated the candidate state.
        local flux_ledger=h*unsplit_rhs!(w,trial,g,p,wall,drive,t+h)
        offset=0
        for (a,scale) in zip(slopes,scales)
            @inbounds for i in eachindex(a)
                out[offset+i]=x[offset+i]-h*a[i]/scale
            end
            offset+=length(a)
        end
        all(isfinite,out) || throw(DomainError(t+h,"nonfinite backward Euler residual"))
        flux_ledger
    end
    x=zeros(sum(length,base)); f=similar(x); next=similar(x); fnext=similar(x)
    ledger=residual!(f,x)
    for iteration in 0:max_newton
        defect=norm(f,Inf)
        if defect<1e-12
            # Commit flux differences rather than the Krylov iterate, which
            # need not be exactly solenoidal. Recheck the projected endpoint.
            accepted=L5MHD.update_state!(w.base.accepted_state,s,h,w.base.slope)
            L5MHD.check_state(accepted,g,:implicit_accepted)
            offset=0
            for (u,u0,scale) in zip(L5MHD.state_arrays(accepted),base,scales)
                @inbounds for i in eachindex(u)
                    next[offset+i]=(u[i]-u0[i])/scale
                end
                offset+=length(u)
            end
            residual!(fnext,next)
            if norm(fnext,Inf)<1e-10
                defects=balance_defects(L5MHD.inventory(s,g),L5MHD.inventory(accepted,g),ledger)
                maximum(defects)<1e-12 || throw(DomainError(defects,"implicit inventory mismatch"))
                L5MHD.copy_state!(s,accepted)
                return ledger
            end
        end
        iteration==max_newton && break
        correction=krylov_correction(residual!,x,f,krylov_dim)
        improved=false
        for cut in 0:16
            α=exp2(-cut)
            @. next=x+α*correction
            candidate=try
                residual!(fnext,next)
            catch err
                err isa DomainError || rethrow()
                continue
            end
            if norm(fnext)<(1-1e-4α)*norm(f)
                x,next=next,x; f,fnext=fnext,f; ledger=candidate
                improved=true
                break
            end
        end
        improved || throw(DomainError(defect,"backward Euler line search failed"))
    end
    throw(DomainError(norm(f,Inf),"backward Euler Newton budget exhausted"))
end

"""Advance a split SSP-RK2/SSP-RK3 step using CFL-controlled substeps.

The input is copied only after every substep has accepted a positive state.
Background magnetostatic energy is excluded from the evolved inventory.
"""
function step!(s,w::MHD3DWorkspace,g,p,wall,drive::D,t,h;nonideal_solver::Symbol=:ssp_rk3) where {D}
    isfinite(h) && h > 0 || throw(ArgumentError("the time step must be finite and positive"))
    nonideal_solver==:backward_euler && return implicit_step!(s,w,g,p,wall,drive,t,h)
    ledger,_,_ = prepare_step!(s,w,g,p,wall,drive,t,h;nonideal_solver)
    L5MHD.copy_state!(s,w.base.accepted_state)
    ledger
end
