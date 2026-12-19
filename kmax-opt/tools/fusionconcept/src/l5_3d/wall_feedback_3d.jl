const WALL_MODES_3D = ((0,1),(1,1),(-1,1),(0,2),(1,2),(-1,2))
const WALL_GAIN_SHAPE_3D = (2,3,length(WALL_MODES_3D))
const WALL_SENSOR_RADIUS_FRACTION = 1.0
const WALL_FEEDBACK_CONTRACT = "wall_trace_surface_curl_smooth_v2"

"""Complex V/m per tesla gains, packed by quadrature, magnetic component and mode."""
struct WallFeedback3D
    gains::Array{Float64,3}
    electric_limit_V_m::Float64

    function WallFeedback3D(gains,limit)
        size(gains) == WALL_GAIN_SHAPE_3D || throw(DimensionMismatch("invalid wall feedback gain shape"))
        all(isfinite,gains) && isfinite(limit) && limit > 0 || throw(ArgumentError("invalid feedback gains or voltage limit"))
        new(gains,limit)
    end
end

struct BoundWallFeedback3D
    design::WallFeedback3D
    radial_observation::Array{ComplexF64,3}
    azimuthal_observation::Array{ComplexF64,3}
    axial_observation::Array{ComplexF64,3}
    axial_actuator::Array{ComplexF64,3}
    azimuthal_actuator::Array{ComplexF64,3}
end

bind_wall_drive(drive,grid) = drive
bind_wall_drive(drive::BoundWallFeedback3D,grid) = bind_wall_drive(drive.design,grid)

function bind_wall_drive(drive::WallFeedback3D,g)
    nr,nz,nφ = g.cells
    g.periodic_z && nr >= 4 && nz >= 4 && nφ >= 8 ||
        throw(ArgumentError("helical feedback requires a periodic three-dimensional grid"))
    dims = (length(WALL_MODES_3D),nz,nφ)
    radial_sensor,azimuthal_sensor,axial_sensor = ntuple(_ -> zeros(ComplexF64,dims),3)
    axial,azimuthal = zeros(ComplexF64,dims),zeros(ComplexF64,dims)
    L = g.zf[end]-g.zf[1]
    normalization = 2/(nz*nφ)
    @inbounds for k in 1:nφ, j in 1:nz, (a,(m,n)) in enumerate(WALL_MODES_3D)
        zc = 2π*(g.z[j]-g.zf[1])/L
        zf = 2π*(g.zf[j]-g.zf[1])/L
        φc,φf = (k-0.5)*g.dφ,(k-1)*g.dφ
        axial_average,azimuthal_average = sinc(m/nz),sinc(n/nφ)
        # Read each staggered face at its own phase and undo face averaging
        # for this resolved harmonic before applying the same gain on any grid.
        radial_sensor[a,j,k] = normalization*cis(-m*zc-n*φc)/(axial_average*azimuthal_average)
        azimuthal_sensor[a,j,k] = normalization*cis(-m*zc-n*φf)/axial_average
        axial_sensor[a,j,k] = normalization*cis(-m*zf-n*φc)/azimuthal_average
        ez,eφ = surface_curl_direction(m,n,g.rf[end],L)
        # Exact edge averages of the projected continuous Fourier field.
        axial[a,j,k] = ez*axial_average*cis(m*zc+n*φf)
        azimuthal[a,j,k] = eφ*azimuthal_average*cis(m*zf+n*φc)
    end
    BoundWallFeedback3D(drive,radial_sensor,azimuthal_sensor,axial_sensor,axial,azimuthal)
end

@inline function surface_curl_direction(m,n,R,L)
    φ,z = n/R,2π*m/L
    amplitude = hypot(φ,z)
    -φ/amplitude,z/amplitude
end

@inline function sensed_wall_flux(f,g,j,k)
    # These are the same tangential traces as in the wall Poynting flux.
    br = L5MHD.radial_field(f,g,g.cells[1]+1,j,k)
    bφ = L5MHD.outer_wall_tangential(f,g,j,k,Val(2))/g.rf[end]
    bz = L5MHD.outer_wall_tangential(f,g,j,k,Val(3))
    br,bφ,bz
end

@inline function observed_wall_mode(d,f,g,a)
    radial,azimuthal,axial = 0.0+0.0im,0.0+0.0im,0.0+0.0im
    @inbounds for k in 1:g.cells[3], j in 1:g.cells[2]
        br,bφ,bz = sensed_wall_flux(f,g,j,k)
        radial += d.radial_observation[a,j,k]*br
        azimuthal += d.azimuthal_observation[a,j,k]*bφ
        axial += d.axial_observation[a,j,k]*bz
    end
    radial,azimuthal,axial
end

@inline gain(d,sensor,mode) = @inbounds complex(d.design.gains[1,sensor,mode],d.design.gains[2,sensor,mode])

@inline function wall_response(d,f,g)
    ntuple(Val(length(WALL_MODES_3D))) do a
        r,bφ,bz = observed_wall_mode(d,f,g,a)
        gain(d,1,a)*r+gain(d,2,a)*bφ+gain(d,3,a)*bz
    end
end

@inline function wall_feedback_limiter(response,limit)
    # A sum of smoothed modal magnitudes bounds the continuous field norm.
    # Each mode is emitted along a unit vector, so a common factor preserves
    # its surface-curl projection.
    δ = 1e-8*limit
    bound = 0.0
    for a in response
        bound += hypot(abs(a),δ)
    end
    safe_limit = (1-8eps(Float64))*limit
    denominator = hypot(bound,safe_limit)
    scale = safe_limit/denominator
    (;scale,bound,denominator,δ)
end

function prescribe_wall_voltage!(e,g,d::BoundWallFeedback3D,time,f)
    response = wall_response(d,f,g)
    limiter = wall_feedback_limiter(response,d.design.electric_limit_V_m)
    nr,nz,nφ = g.cells
    @inbounds for k in 1:nφ, j in 1:nz
        ez,eφ = 0.0,0.0
        for a in eachindex(response)
            ez += real(response[a]*d.axial_actuator[a,j,k])
            eφ += real(response[a]*d.azimuthal_actuator[a,j,k])
        end
        e.z[nr+1,j,k] = g.dz*limiter.scale*ez
        e.φ[nr+1,j,k] = g.length_φ[end]*limiter.scale*eφ
    end
    close_periodic_edges!(e,g)
    limiter.scale*sum(abs,response)
end

@inline function scatter_wall_sensor!(bar,g,j,k,br,bφ,bz)
    nr = g.cells[1]
    @inbounds begin
        bar.r[nr+1,j,k] += br/g.area_r[nr+1]
        for (i,weight) in ((nr,1.5),(nr-1,-0.5))
            bar.φ[i,j,k] += weight*g.r[i]*bφ/(g.rf[end]*g.area_φ)
            bar.z[i,j,k] += weight*bz/g.area_z[i]
        end
    end
    nothing
end

@inline function add_complex_gain_bar!(bar,sensor,mode,value)
    @inbounds begin
        bar[1,sensor,mode] += real(value)
        bar[2,sensor,mode] += imag(value)
    end
    nothing
end

function wall_actuator_transpose(drive,e,g)
    nr,nz,nφ = g.cells
    ntuple(Val(length(WALL_MODES_3D))) do a
        bar = 0.0+0.0im
        @inbounds for k in 1:nφ, j in 1:nz
            bar += (g.dz*e.z[nr+1,j,k])*conj(drive.axial_actuator[a,j,k]) +
                (g.length_φ[end]*e.φ[nr+1,j,k])*conj(drive.azimuthal_actuator[a,j,k])
        end
        bar
    end
end

function feedback_voltage_vjp!(field_bar,gain_bar,drive,e,g,f)
    _,nz,nφ = g.cells
    response = wall_response(drive,f,g)
    limiter = wall_feedback_limiter(response,drive.design.electric_limit_V_m)
    mode_bars = wall_actuator_transpose(drive,e,g)
    scale_bar = sum(real(conj(mode_bars[a])*response[a]) for a in eachindex(response))
    bound_bar = -scale_bar*limiter.scale*(limiter.bound/limiter.denominator)/limiter.denominator
    @inbounds for a in eachindex(WALL_MODES_3D)
        amplitude = response[a]
        amplitude_bar = limiter.scale*mode_bars[a] +
            bound_bar*(amplitude/hypot(abs(amplitude),limiter.δ))
        observations = observed_wall_mode(drive,f,g,a)
        for sensor in 1:3
            add_complex_gain_bar!(gain_bar,sensor,a,amplitude_bar*conj(observations[sensor]))
        end
        r_bar = conj(gain(drive,1,a))*amplitude_bar
        bφ_bar = conj(gain(drive,2,a))*amplitude_bar
        bz_bar = conj(gain(drive,3,a))*amplitude_bar
        for k in 1:nφ, j in 1:nz
            br_grad = real(conj(r_bar)*drive.radial_observation[a,j,k])
            bφ_grad = real(conj(bφ_bar)*drive.azimuthal_observation[a,j,k])
            bz_grad = real(conj(bz_bar)*drive.axial_observation[a,j,k])
            scatter_wall_sensor!(field_bar,g,j,k,br_grad,bφ_grad,bz_grad)
        end
    end
    nothing
end
