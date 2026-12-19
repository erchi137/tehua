struct BenchmarkCase
    kind::Symbol
    radial_cells::Int
    axial_cells::Int
    periodic_z::Bool
    radius::Float64
    half_length::Float64
    duration::Float64
    steps::Int
    density::Float64
    temperature::Float64
    bias::Float64
    physics::MHDPhysics
    wall::ThermalWall
    limits::ControlLimits
    time_modes::Int
    axial_modes::Int
    drive_fraction::Float64
end

BenchmarkCase(args::Vararg{Any,16}) = BenchmarkCase(args...,1.0)

function benchmark_cases()
    a = BenchmarkCase(:A,32,28,false,0.035,0.045,6.4e-6,576,3e-7,1.25e5,0.006,
        MHDPhysics(η_min=5e-6,η_max=1.4e-4,viscosity=0.15,conductivity_e=0.002,
            conductivity_i=0.0007),
        ThermalWall(temperature=8e4,electron_transfer=0.03,ion_transfer=0.01),
        ControlLimits(180.0,40.0,0.09,0.35,0.07),4,3)
    # A warmer starting plasma preserves the fit margin during wall-side
    # rarefaction. Lower initial density makes the drive pressure comparable
    # to the adiabatic pressure rise while retaining the field and energy limits.
    # The 41.7 ps base step resolves the driven outer layer. The 108 ns
    # observation retains the rebound following the 96 ns drive.
    b = BenchmarkCase(:B,24,3,true,0.0015,0.00225,1.08e-7,2592,0.00028,
        740kelvins_per_eV,0.2,
        MHDPhysics(η_min=8e-8,η_max=3e-6,viscosity=0.006,conductivity_e=0.15,
            conductivity_i=0.027,fusion_diagnostic=true),
        ThermalWall(temperature=150kelvins_per_eV,electron_transfer=320.0,ion_transfer=70.0),
        ControlLimits(1.2e5,1140.0,46.0,5.0,1.0),4,1,8/9)
    a,b
end

function benchmark_model(c,coefficients; refinement=1,η_scale=1.0)
    g = CylindricalGrid(c.radial_cells*refinement,c.axial_cells*refinement,1;
        rmax=c.radius,zmin=-c.half_length,zmax=c.half_length,periodic_z=c.periodic_z)
    p = c.physics
    physics = MHDPhysics(;p.η_min,p.η_max,p.coulomb_log,η_multiplier=η_scale,
        p.viscosity,p.conductivity_e,p.conductivity_i,p.exchange,p.bremsstrahlung,
        p.fusion_diagnostic,p.speed_epsilon)
    validate_physics(physics)
    basis = WallBasis(g,c.duration*c.drive_fraction;n_time=c.time_modes,n_space=c.axial_modes,
        terminal_zero=c.drive_fraction < 1)
    drive = BoundaryDrive(basis,reshape(copy(coefficients),:,1,1))
    TrajectoryModel(g,physics,c.wall,drive,c.duration/(c.steps*refinement),3)
end

function benchmark_initial(c,g)
    s = MHDState(g)
    @inbounds for j in axes(s.field.z,2), i in axes(s.field.z,1)
        s.field.z[i,j,1] = c.bias*g.area_z[i]
    end
    initialize_fluid!(s,g,(r,z,φ) -> (c.density,(0.0,0.0,0.0),c.temperature,c.temperature))
end

function objective_volumes(c,g,r_begin,r_end)
    lower,upper = r_begin*c.radius,r_end*c.radius
    cutoff_z = 0.62c.half_length
    weights = zeros(g.cells)
    @inbounds for j in axes(weights,2), i in axes(weights,1)
        slab = max(0.0,min(cutoff_z,g.zf[j+1])-max(-cutoff_z,g.zf[j]))
        shell = max(0.0,min(upper,g.rf[i+1])^2-max(lower,g.rf[i])^2)/2
        weights[i,j,1] = slab*shell*g.dφ
    end
    weights
end

core_volumes(c,g) = objective_volumes(c,g,0.0,c.kind == :A ? 0.5 : 0.26)

@inline function radial_reversal_score(core,outer,bias)
    product = -core*outer/bias^2
    product/hypot(1.0,product)
end

function axial_mean(state,g,weights)
    bz = 0.0
    @inbounds for idx in CartesianIndices(weights)
        volume = weights[idx]
        iszero(volume) && continue
        i,j,k = Tuple(idx)
        b = cell_field(state.field,g,i,j,k)
        bz += volume*b[2]
    end
    bz/sum(weights)
end

function closed_flux_weights(c,g)
    nr,nz,nφ = g.cells
    shape = zeros(nr,nz+1,nφ)
    c.kind == :A || return shape
    z = g.zf./c.half_length
    # A flux extremum needs axial as well as radial curvature. Use
    # a center-minus-flanks moment as a smooth objective and leave
    # topological acceptance to the independent O/X contour witness.
    middle = exp.(-z.^2/0.06)
    flanks = exp.(-(abs.(z).-0.58).^2/0.035)
    difference = middle/sum(middle)-flanks/sum(flanks)
    radius = 0.58*c.radius
    @inbounds for j in eachindex(z), i in 1:nr
        rlo,rhi = g.rf[i],g.rf[i+1]
        overlap = max(0.0,min(radius,rhi)^2-rlo^2)/(rhi^2-rlo^2)
        shape[i,j,1] = overlap*difference[j]/(π*c.radius^2*c.bias)
    end
    shape
end

@inline function flux_well_score(core_bz,flux_moment,bias)
    product = (core_bz/bias)*flux_moment
    product/hypot(1.0,product)
end

function core_observation(s,g,c,weights)
    heat,pressure_B,density,temperature_e,temperature_i,bz = ntuple(_ -> 0.0,6)
    min_bz, inward = Inf,0.0
    @inbounds for idx in CartesianIndices(weights)
        volume = weights[idx]
        iszero(volume) && continue
        i,j,k = Tuple(idx)
        q = primitive_at(s,g,i,j,k)
        heat += volume*(q.ee+q.ei)
        pressure_B += volume*norm2(q.b)/(2μ₀)
        density += volume*q.ρ
        temperature_e += volume*electron_temperature(q)
        temperature_i += volume*ion_temperature(q)
        bz += volume*q.b[2]
        min_bz = min(min_bz,q.b[2])
        inward = max(inward,-q.v[1])
    end
    total_volume = sum(weights)
    (heat=heat,beta=γ_minus_one*heat/max(pressure_B,eps(heat)),
        compression=density/(total_volume*c.density),Te=temperature_e/total_volume,
        Ti=temperature_i/total_volume,bz=bz/total_volume,min_bz=min_bz,
        inward_speed=inward)
end

@inline function wall_field_squared(s,g,j,k)
    nr = g.cells[1]
    wall = cell_field(s.field,g,nr,j,k)
    inner = cell_field(s.field,g,max(1,nr-1),j,k)
    bz,bφ = (3wall[2]-inner[2])/2,(3wall[3]-inner[3])/2
    radial_field(s.field,g,nr+1,j,k)^2+bz^2+bφ^2
end

function peak_wall_field(s,g)
    peak,jmax = 0.0,1
    @inbounds for j in 1:g.cells[2]
        value = wall_field_squared(s,g,j,1)
        if value > peak
            peak,jmax = value,j
        end
    end
    sqrt(peak),jmax
end

function inward_lorentz(s,g)
    nr,nz = g.cells[1],g.cells[2]
    peak = 0.0
    @inbounds for j in 1:nz, i in 1:nr-1
        l,r = max(1,i-1),i+1
        ql,qr = primitive_at(s,g,l,j,1),primitive_at(s,g,r,j,1)
        q = primitive_at(s,g,i,j,1)
        dR = g.r[r]-g.r[l]
        jz = (g.r[r]*qr.b[3]-g.r[l]*ql.b[3])/(μ₀*g.r[i]*dR)
        jφ = -(qr.b[2]-ql.b[2])/(μ₀*dR)
        peak = max(peak,jz*q.b[3]-jφ*q.b[2])
    end
    peak
end

function minimum_resistivity(s,g,p)
    lowest = Inf
    @inbounds for idx in CartesianIndices(g.cells)
        i,j,k = Tuple(idx)
        lowest = min(lowest,cell_resistivity(s,g,p,i,j,k))
    end
    lowest
end

@inline function toroidal_wall_pressure(f,g)
    j = cld(g.cells[2],2)
    nr = g.cells[1]
    b = (3azimuthal_field(f,g,nr,j,1)-azimuthal_field(f,g,nr-1,j,1))/2
    b^2/(2μ₀)
end

function benchmark_trajectory(c,coeff;refinement=1,η_scale=1.0,measure_topology=false,record_balance=false)
    m = benchmark_model(c,coeff;refinement,η_scale)
    g = m.grid
    initial, state = benchmark_initial(c,g),MHDState(g)
    copy_state!(state,initial)
    w, weights = MHDWorkspace(g),core_volumes(c,g)
    return_region = objective_volumes(c,g,0.68,0.94)
    flux_weights = closed_flux_weights(c,g)
    ledger = MHDLedger()
    base = core_observation(state,g,c,weights)
    total_steps = c.steps*refinement
    samples = [total_steps*3÷4,total_steps*7÷8,total_steps]
    core = base
    compression_peak,compression_step = base.compression,0
    Te_peak,Ti_peak = base.Te,base.Ti
    wall_peak,wall_j = peak_wall_field(state,g)
    wall_step = 0
    sustained_heat,sustained_reversal,flux_well,inward,lorentz_peak = 0.0,0.0,0.0,0.0,0.0
    outer_bz = axial_mean(state,g,return_region)
    initial_reversal = radial_reversal_score(base.bz,outer_bz,c.bias)
    previous_reversed = base.bz*outer_bz < 0
    reversal_onsets = 0
    max_defect = (0.0,0.0,0.0,0.0)
    late_topology = NamedTuple[]
    balance_samples = NamedTuple[]
    start_inventory = inventory(state,g)
    min_η = minimum_resistivity(state,g,m.physics)
    max_toroidal_wall_pressure = 0.0
    toroidal_wall_step = 0
    minimum_ion_temperature,minimum_ion_step = c.temperature,0
    minimum_ion_cell = (1,1,1)
    axial_drive_integral = 0.0
    for i in 1:total_steps
        ledger += step!(state,w,g,m.physics,m.wall,m.drive,(i-1)*m.dt,m.dt;stages=m.stages)
        core = core_observation(state,g,c,weights)
        if core.compression > compression_peak
            compression_peak,compression_step = core.compression,i
        end
        Te_peak,Ti_peak = max(Te_peak,core.Te),max(Ti_peak,core.Ti)
        inward = max(inward,core.inward_speed)
        lorentz_peak = max(lorentz_peak,inward_lorentz(state,g))
        magnitude,j = peak_wall_field(state,g)
        if c.kind == :B
            pressure = toroidal_wall_pressure(state.field,g)
            if pressure > max_toroidal_wall_pressure
                max_toroidal_wall_pressure,toroidal_wall_step = pressure,i
            end
            @inbounds for idx in CartesianIndices(g.cells)
                temperature = ion_temperature(primitive_at(state,g,Tuple(idx)...))
                if temperature < minimum_ion_temperature
                    minimum_ion_temperature,minimum_ion_step = temperature,i
                    minimum_ion_cell = Tuple(idx)
                end
            end
            t0 = (i-1)*m.dt
            left = m.drive(0.0,0.0,t0+m.dt/4)[1]
            right = m.drive(0.0,0.0,t0+3m.dt/4)[1]
            axial_drive_integral += (m.dt/2)*(left+right)
        end
        if magnitude > wall_peak
            wall_peak,wall_step,wall_j = magnitude,i,j
        end
        if c.kind == :A
            outer_bz = axial_mean(state,g,return_region)
            reversed = core.bz*outer_bz < 0
            reversal_onsets += reversed && !previous_reversed
            previous_reversed = reversed
        end
        if i in samples
            min_η = min(min_η,minimum_resistivity(state,g,m.physics))
            sustained_heat += core.heat/length(samples)
            sustained_reversal += radial_reversal_score(core.bz,outer_bz,c.bias)/length(samples)
            if c.kind == :A
                moment = dot(state.field.z,flux_weights)
                flux_well += flux_well_score(core.bz,moment,c.bias)/length(samples)
            end
            if measure_topology && c.kind == :A
                push!(late_topology,flux_topology(state,g,c.bias))
            end
        end
        measured_inventory = inventory(state,g)
        max_defect = map(max,max_defect,balance_defects(start_inventory,measured_inventory,ledger))
        record_balance && push!(balance_samples,(inventory=measured_inventory,ledger))
    end
    envelope = c.kind == :B ?
        certified_wall_envelope(coeff,UniformWallCertificate(g,c.time_modes;terminal_zero=c.drive_fraction < 1)) : coefficient_envelope(coeff,g)
    pressure0 = 2*(c.density/m_i)*k_B*c.temperature
    acoustic_crossing = c.radius/sqrt(γ*pressure0/c.density)
    toroidal_flux = c.kind == :B ?
        (sum(state.field.φ)-sum(initial.field.φ))/(g.zf[end]-g.zf[1]) : 0.0
    diffusion_cells = sqrt(min_η*c.duration/μ₀)/(c.periodic_z ? g.dr : max(g.dr,g.dz))
    absolute_divergence = max_divergence(state.field,g)
    magnetic_scale = max(c.bias,wall_peak)
    stats = (; core, base, compression_peak,compression_step,Te_peak,Ti_peak,wall_peak,wall_step,wall_j,
        sustained_heat,sustained_reversal,initial_reversal,reversal_onsets,flux_well,outer_bz,inward,lorentz_peak,max_defect,
        field_envelope=envelope.electric_field, voltage_envelope=envelope.voltage,
        minimum_sampled_resistivity=min_η,diffusion_cells,absolute_divergence,
        initial_thermal_pressure_Pa=pressure0,toroidal_wall_pressure_ratio=max_toroidal_wall_pressure/pressure0,
        toroidal_wall_step,minimum_ion_temperature,minimum_ion_step,minimum_ion_cell,
        compression_peak_time_s=compression_step*m.dt,acoustic_crossing_s=acoustic_crossing,
        imposed_faraday_toroidal_flux_per_axial_length_Tm=axial_drive_integral,
        measured_toroidal_flux_change_per_axial_length_Tm=toroidal_flux,
        normalized_divergence=absolute_divergence*min(g.dr,g.dz)/magnetic_scale)
    (; state,initial,ledger,stats,model=m,weights,return_region,flux_weights,samples,late_topology,balance_samples)
end

"""Integrate the poloidal flux function directly from staggered axial flux."""
function poloidal_flux(s,g)
    nr,nz,nφ = g.cells
    nφ == 1 || throw(ArgumentError("poloidal contour audit needs Nφ = 1"))
    ψ = zeros(nr+1,nz+1)
    @inbounds for j in 1:nz+1, i in 1:nr
        ψ[i+1,j] = ψ[i,j]+s.field.z[i,j,1]/(2π)
    end
    ψ
end

function critical_flux_points(ψ,g,flux_scale)
    out = NamedTuple[]
    nr,nz = size(ψ)
    @inbounds for j in 2:nz-1, i in 2:nr-1
        f = ψ[i,j]
        u = (ψ[i+1,j]-ψ[i-1,j])/2
        v = (ψ[i,j+1]-ψ[i,j-1])/2
        a = ψ[i+1,j]+ψ[i-1,j]-2f
        c = ψ[i,j+1]+ψ[i,j-1]-2f
        b = (ψ[i+1,j+1]+ψ[i-1,j-1]-ψ[i-1,j+1]-ψ[i+1,j-1])/4
        determinant = a*c-b^2
        abs(determinant) > (1e-5*flux_scale)^2 || continue
        dr = (-c*u+b*v)/determinant
        dz = (b*u-a*v)/determinant
        max(abs(dr),abs(dz)) <= 0.5 || continue
        r,z = g.rf[i]+dr*g.dr,g.zf[j]+dz*g.dz
        distance = min(r-g.rf[1],g.rf[end]-r,z-g.zf[1],g.zf[end]-z)
        distance > 0.03g.rf[end] || continue
        kind = determinant < 0 ? "X" : a < 0 ? "maximum" : "minimum"
        value = f+(u*dr+v*dz)/2
        push!(out,(;kind,i,j,r,z,value,distance))
    end
    out
end

function axial_x_points(s,g,bias)
    nr,nz,_ = g.cells
    points = NamedTuple[]
    (g.rf[1] == 0 && nr >= 2) || return points
    # Bz is even and Br is odd at the cylindrical axis. At a zero of
    # the axis Bz, the poloidal linearization has opposite-signed slopes
    # when the regularity relation ∂rBr = -∂zBz/2 holds.
    axis_b(j) = (9axial_field(s.field,g,1,j,1)-axial_field(s.field,g,2,j,1))/8
    lower = axis_b(1)
    for j in 1:nz
        upper = axis_b(j+1)
        if lower*upper < 0 && abs(upper-lower) > 1e-5bias
            slope = (upper-lower)/g.dz
            radial_slope = radial_field(s.field,g,2,j,1)/g.rf[2]
            z = g.zf[j]-lower/slope
            distance = min(g.rf[end],z-g.zf[1],g.zf[end]-z)
            if slope*radial_slope < 0 && distance > 0.03g.rf[end]
                push!(points,(kind="X",i=1,j=j,r=0.0,z=z,value=0.0,distance=distance))
            end
        end
        lower = upper
    end
    points
end

function detached_component(ψ,start,polarity,level)
    nr,nz = size(ψ)
    work = [start]
    seen = falses(nr,nz)
    polarity*(ψ[start...]-level) >= 0 || return 0
    seen[start...] = true
    for index in 1:length(ψ)
        index > length(work) && break
        i,j = work[index]
        (i == 1 || i == nr || j == 1 || j == nz) && return 0
        for (l,m) in ((i-1,j),(i+1,j),(i,j-1),(i,j+1))
            if !seen[l,m] && polarity*(ψ[l,m]-level) >= 0
                seen[l,m] = true
                push!(work,(l,m))
            end
        end
    end
    length(work)
end

function flux_topology(s,g,bias)
    ψ = poloidal_flux(s,g)
    scale = bias*g.rf[end]^2/2
    locations = critical_flux_points(ψ,g,scale)
    saddle = filter(row -> row.kind == "X",locations)
    axial_saddles = axial_x_points(s,g,bias)
    append!(saddle,axial_saddles)
    axes = filter(row -> row.kind != "X",locations)
    flux_total = maximum(ψ)-minimum(ψ)
    fraction,area,clearance = 0.0,0.0,0.0
    pair = nothing
    for o in axes, x in saddle
        polarity = o.kind == "maximum" ? 1.0 : -1.0
        width = polarity*(o.value-x.value)
        width > 0.005scale || continue
        for offset in (0.1,0.2,0.35)
            level = x.value+offset*(o.value-x.value)
            count = detached_component(ψ,(o.i,o.j),polarity,level)
            if count >= 4 && width/flux_total > fraction
                fraction = min(1.0,width/flux_total)
                area = count/(g.cells[1]*g.cells[2])
                clearance = min(o.distance,x.distance)
                pair = (o=(o.r,o.z),x=(x.r,x.z),isolated_level_Wb=level*2π)
            end
        end
    end
    (; o_count=length(axes),x_count=length(saddle),axial_x_count=length(axial_saddles),closed_flux_fraction=fraction,
        closed_area_fraction=area,critical_point_clearance_m=clearance,pair)
end

function spectrum_metrics(c,measured)
    run = measured.stats
    ledger = measured.ledger
    w = ledger.drive_input
    efficiency = w > 0 ? (run.sustained_heat-run.base.heat)/w : 0.0
    losses = w > 0 ? (ledger.ohmic+ledger.radiation)/w : 0.0
    topology = c.kind == :A ? flux_topology(measured.state,measured.model.grid,c.bias) : nothing
    (; sustained_heat_J=run.sustained_heat,terminal_heat_J=run.core.heat,core_beta=run.core.beta,
        efficiency,losses,compression=run.compression_peak,peak_Te_K=run.Te_peak,
        peak_Ti_K=run.Ti_peak,min_core_Bz_T=run.core.min_bz,mean_core_Bz_T=run.core.bz,mean_outer_Bz_T=run.outer_bz,
        radial_reversal_onsets=run.reversal_onsets,
        wall_B_T=run.wall_peak,field_V_m=run.field_envelope,voltage_V=run.voltage_envelope,
        drive_J=w,ohmic_J=ledger.ohmic,ohmic_stage_quadrature_J=ledger.ohmic_quadrature,
        radiation_J=ledger.radiation,wall_heat_J=ledger.wall_heat,fusion_J=ledger.fusion_diagnostic,
        net_poynting_J=ledger.poynting,lorentz_inward_N_m3=run.lorentz_peak,
        compression_step=run.compression_step,inward_speed_m_s=run.inward,
        initial_thermal_pressure_Pa=run.initial_thermal_pressure_Pa,
        toroidal_wall_pressure_ratio=run.toroidal_wall_pressure_ratio,
        minimum_accepted_ion_temperature_K=run.minimum_ion_temperature,
        compression_peak_time_s=run.compression_peak_time_s,acoustic_crossing_s=run.acoustic_crossing_s,
        imposed_faraday_toroidal_flux_per_axial_length_Tm=run.imposed_faraday_toroidal_flux_per_axial_length_Tm,
        measured_toroidal_flux_change_per_axial_length_Tm=run.measured_toroidal_flux_change_per_axial_length_Tm,
        max_divergence_T_m=run.absolute_divergence,normalized_divergence=run.normalized_divergence,
        minimum_sampled_resistivity_ohm_m=run.minimum_sampled_resistivity,
        diffusion_length_cells=run.diffusion_cells,topology,
        numerical_floor_injection_J=ledger.numerical_floor_injection_J)
end

@inline function relative_change(x,y)
    x == y && return 0.0
    abs(x-y)/max(abs(x),abs(y))
end

function refinement_deviation(c,coarse,fine)
    if c.kind == :A
        return (heat=relative_change(coarse.sustained_heat_J,fine.sustained_heat_J),
            beta=relative_change(coarse.core_beta,fine.core_beta),
            closed_flux=relative_change(coarse.topology.closed_flux_fraction,fine.topology.closed_flux_fraction))
    end
    (compression=relative_change(coarse.compression,fine.compression),
        electron_temperature=relative_change(coarse.peak_Te_K,fine.peak_Te_K),
        ion_temperature=relative_change(coarse.peak_Ti_K,fine.peak_Ti_K),
        yield=relative_change(coarse.fusion_J,fine.fusion_J))
end

function envelope_met(c,run,budget)
    all(<=(1e-8),constraint_values(c,run,budget)) &&
        run.stats.field_envelope <= c.limits.electric_field*(1+1e-12) &&
        run.stats.voltage_envelope <= c.limits.voltage*(1+1e-12) &&
        run.stats.normalized_divergence < 1e-13 &&
        run.ledger.numerical_floor_injection_J == 0.0
end

function qualified_outcome(c,base,coarse,refined,half)
    deviations = refinement_deviation(c,coarse,refined)
    δ = maximum(deviations)
    physical_change = relative_change(refined.ohmic_stage_quadrature_J,half.ohmic_stage_quadrature_J)
    joule_error = relative_change(coarse.ohmic_stage_quadrature_J,refined.ohmic_stage_quadrature_J)
    η_response = physical_change >= 0.025 && joule_error < physical_change &&
        min(refined.diffusion_length_cells,half.diffusion_length_cells) >= 2.0
    if c.kind == :A
        reversal = all(m -> m.mean_core_Bz_T*m.mean_outer_Bz_T < 0,(coarse,refined))
        islands = min(coarse.topology.closed_flux_fraction,refined.topology.closed_flux_fraction) >= 0.025
        heating = min(coarse.sustained_heat_J,refined.sustained_heat_J) >= 1.05base.sustained_heat_J
        high_beta = min(coarse.core_beta,refined.core_beta) >= 1
        passed = reversal && islands && heating && high_beta && δ < 0.15 && η_response
        return (;passed,reversal,islands,heating,high_beta,deviations,physical_change,joule_error,η_response)
    end
    compressed = min(coarse.compression,refined.compression) >= 3.0
    warmed = min(coarse.peak_Te_K,refined.peak_Te_K) >= 1.15base.peak_Te_K &&
             min(coarse.peak_Ti_K,refined.peak_Ti_K) >= 1.15base.peak_Ti_K
    yield_increase = min(coarse.fusion_J,refined.fusion_J) >= 10base.fusion_J
    force_and_flow = min(coarse.lorentz_inward_N_m3,refined.lorentz_inward_N_m3) > 0 &&
        min(coarse.inward_speed_m_s,refined.inward_speed_m_s) > 0
    passed = compressed && warmed && yield_increase && force_and_flow && δ < 0.15 && η_response
    (;passed,compressed,warmed,yield_increase,force_and_flow,deviations,physical_change,joule_error,η_response)
end

function pareto_values(c,metrics,error)
    if c.kind == :A
        return [metrics.sustained_heat_J,metrics.topology.closed_flux_fraction,metrics.core_beta,
            metrics.efficiency,error]
    end
    [metrics.fusion_J,metrics.compression,metrics.efficiency,metrics.losses,error]
end

function supported_trajectory(c,coeff; options...)
    try
        benchmark_trajectory(c,coeff;options...)
    catch err
        err isa DomainError || rethrow()
        (failure=err.msg,details=err.val)
    end
end

@inline function pinch_temperature_shortfall(c,run)
    guard = 0.62c.temperature
    max(0.0,1-run.stats.minimum_ion_temperature/guard),guard
end

@inline axial_drive_integral_scale(c) = c.limits.electric_field*c.duration*c.drive_fraction

function axial_drive_integral_gradient!(gradient,c,run)
    model = run.model
    basis = model.drive.basis
    half_step = model.dt/2
    normalization = axial_drive_integral_scale(c)
    factor = -6run.stats.imposed_faraday_toroidal_flux_per_axial_length_Tm/normalization^2
    for i in 1:basis.n_time
        quadrature = 0.0
        for j in 1:2c.steps
            t = (j-0.5)*half_step
            τ = clamp(t/basis.duration,0.0,1.0)
            quadrature += wall_ramp(τ,basis.terminal_zero)*chebyshev(2τ-1,i-1)
        end
        gradient[i] += factor*half_step*quadrature
    end
    gradient
end

function objectives(c,run,baseline,weights)
    if c.kind == :A
        return weights[1]*(run.stats.sustained_heat/run.stats.base.heat-1) +
            weights[2]*(run.stats.sustained_reversal-run.stats.initial_reversal+2run.stats.flux_well)
    end
    credit = log1p(run.ledger.fusion_diagnostic/baseline.ledger.fusion_diagnostic)
    # Keep a positive yield gradient but reward compression more once the
    # trajectory already produces the order-of-magnitude yield gain.
    shortfall,_ = pinch_temperature_shortfall(c,run)
    # The time-integrated axial field drives net toroidal flux by Faraday's
    # law. Reward a sustained drive under the peak limit without fixing its
    # sign or the waveform coefficients.
    integrated_field = run.stats.imposed_faraday_toroidal_flux_per_axial_length_Tm/axial_drive_integral_scale(c)
    weights[1]*credit/(1+credit/log(11.0)) + weights[2]*(run.stats.compression_peak-1) +
        0.45log1p(run.stats.toroidal_wall_pressure_ratio)+3integrated_field^2-12shortfall^2
end

function constraint_values(c,run,budget)
    (run.ledger.drive_input/budget-1,run.stats.wall_peak/c.limits.wall_field-1,
     run.ledger.wall_heat/c.limits.wall_heat-1)
end

function snapshot_objective_seed!(bar,s,index,g,c,run,obj_weights,constraint_weights,tape)
    tape.channels = 0
    active = mark_state!(tape,s,bar)
    if c.kind == :A && index in run.samples
        heat_weight = -obj_weights[1]/(run.stats.base.heat*length(run.samples))
        core_bz,outer_bz = axial_mean(s,g,run.weights),axial_mean(s,g,run.return_region)
        product = -core_bz*outer_bz/c.bias^2
        dscore = obj_weights[2]/(c.bias^2*length(run.samples)*hypot(1.0,product)^3)
        moment = dot(s.field.z,run.flux_weights)
        well_product = core_bz*moment/c.bias
        dwell = -2obj_weights[2]/(length(run.samples)*c.bias*hypot(1.0,well_product)^3)
        core_weight = (dscore*outer_bz+dwell*moment)/sum(run.weights)
        outer_weight = dscore*core_bz/sum(run.return_region)
        @. bar.field.z += dwell*core_bz*run.flux_weights
        @inbounds for idx in CartesianIndices(run.weights)
            volume = run.weights[idx]
            iszero(volume) && continue
            i,j,k = Tuple(idx)
            q = primitive_at(active,g,i,j,k)
            seed_kernel!(q.ee+q.ei,volume*heat_weight)
            seed_kernel!(q.b[2],volume*core_weight)
            pullback_kernel!(tape)
        end
        
        @inbounds for idx in CartesianIndices(run.return_region)
            volume = run.return_region[idx]
            iszero(volume) && continue
            i,j,k = Tuple(idx)
            bz = cell_field(active.field,g,i,j,k)[2]
            seed_kernel!(bz,outer_weight*volume)
            pullback_kernel!(tape)
        end
    elseif c.kind == :B
        if index == run.stats.compression_step
            scale = -obj_weights[2]/(c.density*sum(run.weights))
            for (idx,volume) in enumerate(run.weights)
                bar.mass[idx] += scale*volume
            end
        end
        if index == run.stats.minimum_ion_step
            shortfall,guard = pinch_temperature_shortfall(c,run)
            q = primitive_at(active,g,run.stats.minimum_ion_cell...)
            seed_kernel!(ion_temperature(q),-24shortfall/guard)
            pullback_kernel!(tape)
        end
        if index == run.stats.toroidal_wall_step
            pressure = run.stats.initial_thermal_pressure_Pa*(1+run.stats.toroidal_wall_pressure_ratio)
            seed_kernel!(toroidal_wall_pressure(active.field,g),-0.45/pressure)
            pullback_kernel!(tape)
        end
    end
    if index == run.stats.wall_step && constraint_weights[2] > 0
        j = run.stats.wall_j
        seed_kernel!(sqrt(wall_field_squared(active,g,j,1)),constraint_weights[2]/c.limits.wall_field)
        pullback_kernel!(tape)
    end
    nothing
end

function experiment_evaluator(c,baseline,weights,budget,multipliers,penalty,scale;
                              deadline_ns=typemax(UInt64))
    function evaluate(x,with_gradient,measurement=nothing)
        time_ns() <= deadline_ns || return nothing
        coefficients = scale.*x
        measured = measurement === nothing ? supported_trajectory(c,coefficients) : measurement
        hasproperty(measured,:failure) && return nothing
        violations = constraint_values(c,measured,budget)
        shifted_value,shifted = positive_constraint(violations,multipliers,penalty)
        value = -objectives(c,measured,baseline,weights)+shifted_value
        if !with_gradient
            return (; value,measurement=measured)
        end
        selected = c.kind == :A ? copy(measured.samples) :
            [measured.stats.compression_step,measured.stats.minimum_ion_step,measured.stats.toroidal_wall_step]
        push!(selected,measured.stats.wall_step)
        scratch = KernelTape(1)
        function add_snapshot!(bar,state,index,g)
            snapshot_objective_seed!(bar,state,index,g,c,measured,weights,shifted,scratch)
        end
        fusion_weight = if c.kind == :B
            y,y0 = measured.ledger.fusion_diagnostic,baseline.ledger.fusion_diagnostic
            credit = log1p(y/y0)
            -weights[1]/((y+y0)*(1+credit/log(11.0))^2)
        else
            0.0
        end
        ledger_seed = MHDLedger(0.0,0.0,0.0,0.0,0.0,shifted[3]/c.limits.wall_heat,0.0,
            0.0,0.0,fusion_weight,shifted[1]/budget,0.0)
        seed!(bar,final,ledger,g) = ledger_seed
        result = trajectory_adjoint(measured.initial,measured.model,c.steps,seed!;
            snapshot_seeds=SnapshotSeeds(selected,add_snapshot!))
        gradient = result.control_gradient
        c.kind == :B && axial_drive_integral_gradient!(gradient,c,measured)
        (; value,measurement=measured,gradient=scale.*gradient)
    end
    evaluate
end

function benchmark_starts(c)
    c.kind == :A && return ((731,0.65,(1.2,1.2)),(547,1.0,(1.0,2.5)),
                          (1923,0.85,(0.8,4.0)),(832,0.75,(1.8,3.2)))
    ((398,0.65,(1.0,1.5)),(517,1.0,(0.65,2.2)),(1597,0.85,(1.8,1.0)))
end

function run_benchmark(c;iterations=16,outer_passes=1,deadline_ns=typemax(UInt64))
    n = 2c.time_modes*c.axial_modes
    baseline_run = supported_trajectory(c,zeros(n);measure_topology=true)
    hasproperty(baseline_run,:failure) && return (;kind=c.kind,passed=false,baseline_run)
    baseline = spectrum_metrics(c,baseline_run)
    scale = coefficient_limit(baseline_run.model.grid,c.limits)
    certificate = c.kind == :B ? UniformWallCertificate(baseline_run.model.grid,c.time_modes;terminal_zero=c.drive_fraction < 1) : nothing
    function project(x)
        certificate === nothing ? project_controls(x,1.0) :
            project_certified_controls(x,certificate,c.limits,scale)
    end
    starts = benchmark_starts(c)
    function optimize_start((seed,fraction,weights))
        time_ns() <= deadline_ns || return nothing
        budget = fraction*c.limits.drive_energy
        rng = MersenneTwister(seed)
        x = randn(rng,n)
        x .*= 0.02/sum(abs,x)
        start_coefficients = scale.*x
        multipliers = zeros(3)
        result = nothing
        penalty = 22.0
        for _ in 1:outer_passes
            evaluate = experiment_evaluator(c,baseline_run,weights,budget,multipliers,penalty,scale;
                deadline_ns)
            pass = projected_lbfgs(x,project,evaluate;iterations)
            pass === nothing && break
            result = pass
            x = pass.coefficients
            _,multipliers = positive_constraint(constraint_values(c,pass.measurement,budget),
                multipliers,penalty)
            all(iszero,multipliers) && break
            penalty *= 2
        end
        if result === nothing
            return (;seed,budget,weights,start_coefficients,passed=false,status="invalid_start")
        end
        coefficients = scale.*result.coefficients
        metrics = spectrum_metrics(c,result.measurement)
        coarse = supported_trajectory(c,coefficients;measure_topology=true,record_balance=true)
        refined = supported_trajectory(c,coefficients;refinement=2,measure_topology=true,record_balance=true)
        η_half = supported_trajectory(c,coefficients;refinement=2,η_scale=0.5,measure_topology=true)
        trace = result.trace
        if any(x -> hasproperty(x,:failure),(coarse,refined,η_half))
            assessments = (baseline_grid=coarse,refined_grid=refined,half_resistivity=η_half)
            issues = Dict(string(key)=>assessment for (key,assessment) in pairs(assessments) if
                hasproperty(assessment,:failure))
            return (;seed,budget,weights,start_coefficients,coefficients,trace,metrics,
                issues,passed=false,status="replay_failed")
        end
        replay,half = spectrum_metrics(c,refined),spectrum_metrics(c,η_half)
        quality = qualified_outcome(c,baseline,metrics,replay,half)
        persistence = c.kind == :B || (count(x -> x.closed_flux_fraction > 0,coarse.late_topology) >= 2 &&
            count(x -> x.closed_flux_fraction > 0,refined.late_topology) >= 2)
        constraints = all(r -> envelope_met(c,r,budget),(coarse,refined,η_half))
        audit = (baseline_grid=audit_trajectory(c,coarse),refined_grid=audit_trajectory(c,refined))
        passed = quality.passed && constraints && persistence && audit.baseline_grid.passed &&
            audit.refined_grid.passed
        values = pareto_values(c,metrics,maximum(quality.deviations))
        (;seed,budget,weights,start_coefficients,coefficients,trace,metrics,
            replay,half,quality,constraints,persistence,audit,passed,values,status="computed")
    end
    rows = if Threads.nthreads() > 1
        tasks = map(starts) do start
            Threads.@spawn optimize_start(start)
        end
        map(fetch,tasks)
    else
        map(optimize_start,starts)
    end
    records = [row for row in rows if row !== nothing]
    available = findall(row -> row.status == "computed",records)
    directions = c.kind == :A ? [1,1,1,1,-1] : [1,1,1,-1,-1]
    pareto = available[pareto_indices([records[i].values for i in available],directions)]
    contract = (grid=[c.radial_cells,c.axial_cells,1],radial_wall_m=c.radius,
        axial_half_length_m=c.half_length,periodic_z=c.periodic_z,duration_s=c.duration,
        step_s=c.duration/c.steps,steps=c.steps,drive_window_s=c.duration*c.drive_fraction,initial_density_kg_m3=c.density,
        initial_temperature_K=c.temperature,open_bias_T=c.bias,
        resistivity_min_ohm_m=c.physics.η_min,resistivity_max_ohm_m=c.physics.η_max,
        kinematic_viscosity_m2_s=c.physics.viscosity,electron_conductivity_W_m_K=c.physics.conductivity_e,
        ion_conductivity_W_m_K=c.physics.conductivity_i,coulomb_log=c.physics.coulomb_log,
        wall_temperature_K=c.wall.temperature,
        wall_electron_transfer_W_m2_K=c.wall.electron_transfer,
        wall_ion_transfer_W_m2_K=c.wall.ion_transfer,
        voltage_limit_V=c.limits.voltage,wall_field_limit_T=c.limits.wall_field,
        electric_field_limit_V_m=c.limits.electric_field,wall_heat_limit_J=c.limits.wall_heat,
        time_modes=c.time_modes,axial_modes=c.axial_modes,lbfgs_iteration_limit=iterations,
        dimensions=c.kind == :A ?
            ["sustained_heat_J","closed_flux_fraction","core_beta","efficiency","refinement_error"] :
            ["fusion_J","compression","efficiency","ohmic_and_radiative_fraction","refinement_error"])
    complete = time_ns() <= deadline_ns && length(records) == length(starts)
    (;kind=c.kind,contract,baseline,trials=records,pareto,complete,
        passed=complete && any(row -> row.passed,records))
end
