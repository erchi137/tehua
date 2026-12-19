"""Shared low-order time and wall-space basis for both electric components."""
struct WallBasis
    duration::Float64
    z_mid::Float64
    z_half_width::Float64
    n_time::Int
    n_space::Int
    periodic_z::Bool
    terminal_zero::Bool
end

function WallBasis(g,duration;n_time=3,n_space=3,terminal_zero=false)
    duration > 0 && n_time > 0 && n_space > 0 || throw(ArgumentError("invalid wall basis"))
    WallBasis(duration,(g.zf[end]+g.zf[1])/2,(g.zf[end]-g.zf[1])/2,n_time,n_space,g.periodic_z,terminal_zero)
end

@inline function wall_ramp(τ,terminal_zero)
    u = terminal_zero ? min(1.0,8τ,8(1-τ)) : min(1.0,8τ)
    u^2*(3-2u)
end

function (basis::WallBasis)(coeff,z,φ,time)
    τ = clamp(time/basis.duration,0.0,1.0)
    ramp = wall_ramp(τ,basis.terminal_zero)
    s = (z-basis.z_mid)/basis.z_half_width
    t = 2τ-1
    # The finite-cylinder envelope matches zero tangential electric field at
    # the cap corners. The coefficients are free in both electric channels.
    axial = zero(eltype(coeff))
    toroidal = zero(eltype(coeff))
    offset = basis.n_time*basis.n_space
    for j in 1:basis.n_space
        shape = basis.periodic_z ? cospi((j-1)*s) : (1-s^2)*chebyshev(s,j-1)
        for i in 1:basis.n_time
            weight = ramp*shape*chebyshev(t,i-1)
            index = (j-1)*basis.n_time+i
            axial += weight*coeff[index]
            toroidal += weight*coeff[index+offset]
        end
    end
    axial,toroidal
end

@inline function chebyshev(x,n)
    n == 0 && return one(x)
    previous,current = one(x),x
    for _ in 2:n
        previous,current = current,2x*current-previous
    end
    current
end

struct ControlLimits
    electric_field::Float64
    voltage::Float64
    wall_field::Float64
    drive_energy::Float64
    wall_heat::Float64
end

function coefficient_limit(g,limits)
    # Every neutral basis product has magnitude <= 1. The sum bounds the
    # magnitude of both tangential field components across the whole window.
    maximum_path_length = max(g.zf[end]-g.zf[1],2π*g.rf[end])
    min(limits.electric_field,limits.voltage/maximum_path_length)
end

"""Euclidean projection onto the continuous electric-field envelope."""
function project_controls(coeff,limit)
    sum(abs,coeff) <= limit && return copy(coeff)
    magnitudes = sort(abs.(coeff);rev=true)
    running = 0.0
    threshold = 0.0
    for (i,x) in enumerate(magnitudes)
        running += x
        trial = (running-limit)/i
        x > trial && (threshold = trial)
    end
    map(x -> copysign(max(0.0,abs(x)-threshold),x),coeff)
end

function coefficient_envelope(coeff,g)
    field = sum(abs,coeff)
    (; electric_field=field, voltage=field*max(g.zf[end]-g.zf[1],2π*g.rf[end]))
end


struct UniformWallCertificate
    samples::Matrix{Float64}
    interpolation_error::Vector{Float64}
    axial_length::Float64
    circumference::Float64
end

function UniformWallCertificate(g,n_time;intervals=256,terminal_zero=false)
    intervals > 0 && ispow2(intervals) && intervals >= 8 ||
        throw(ArgumentError("the certificate grid must align with the ramp transition"))
    samples = Matrix{Float64}(undef,n_time,intervals+1)
    for j in 0:intervals
        τ = j/intervals
        ramp = wall_ramp(τ,terminal_zero)
        for i in 1:n_time
            samples[i,j+1] = ramp*chebyshev(2τ-1,i-1)
        end
    end
    # Chebyshev derivative bounds on [-1,1], including the τ coordinate
    # change, then the product rule with |R'| <= 12 and |R''| <= 384.
    # A C¹ piecewise C² function differs from its linear interpolant by
    # at most h² sup|f''|/8 on each interval.
    error = [(384+48n^2+4n^2*(n^2-1)/3)/(8intervals^2) for n in 0:n_time-1]
    UniformWallCertificate(samples,error,g.zf[end]-g.zf[1],2π*g.rf[end])
end

function wall_envelope_witness(coeff,certificate::UniformWallCertificate)
    n,m = size(certificate.samples)
    length(coeff) == 2n || throw(DimensionMismatch("uniform wall certificate coefficient count"))
    all(isfinite,coeff) || throw(ArgumentError("wall coefficients must be finite"))
    max_field,max_z,max_φ = 0.0,0.0,0.0
    field_sample,axial_sample,toroidal_sample = 1,1,1
    field_z,field_φ,axial_sign,toroidal_sign = 0.0,0.0,0.0,0.0
    error_z,error_φ = 0.0,0.0
    @inbounds for i in 1:n
        error_z += certificate.interpolation_error[i]*abs(coeff[i])
        error_φ += certificate.interpolation_error[i]*abs(coeff[n+i])
    end
    @inbounds for j in 1:m
        a,b = 0.0,0.0
        for i in 1:n
            weight = certificate.samples[i,j]
            a += weight*coeff[i]
            b += weight*coeff[n+i]
        end
        magnitude = hypot(a,b)
        if magnitude > max_field
            max_field,field_sample,field_z,field_φ = magnitude,j,a,b
        end
        if abs(a) > max_z
            max_z,axial_sample,axial_sign = abs(a),j,sign(a)
        end
        if abs(b) > max_φ
            max_φ,toroidal_sample,toroidal_sign = abs(b),j,sign(b)
        end
    end
    # Enclose roundoff in sample forming, Chebyshev recurrence, contraction
    # and norm evaluation separately from the interpolation error.
    roundoff_slope = 64n^2*eps(Float64)
    roundoff = roundoff_slope*sum(abs,coeff)
    axial_voltage = certificate.axial_length*(max_z+error_z+roundoff)
    toroidal_voltage = certificate.circumference*(max_φ+error_φ+roundoff)
    electric_field = max_field+hypot(error_z,error_φ)+roundoff
    voltage = max(axial_voltage,toroidal_voltage)
    (; electric_field,voltage,max_field,field_sample,field_z,field_φ,error_z,error_φ,
       axial_sample,toroidal_sample,axial_sign,toroidal_sign,axial_voltage,toroidal_voltage,
       roundoff_slope)
end

function certified_wall_envelope(coeff,certificate::UniformWallCertificate)
    witness = wall_envelope_witness(coeff,certificate)
    (; witness.electric_field,witness.voltage)
end

function active_wall_plane!(normal,coeff,certificate,witness,kind)
    n = length(certificate.interpolation_error)
    @. normal = witness.roundoff_slope*sign(coeff)
    if kind == :field
        sample = witness.field_sample
        field_norm = max(witness.max_field,eps(Float64))
        error_norm = max(hypot(witness.error_z,witness.error_φ),eps(Float64))
        for i in 1:n
            weight = certificate.samples[i,sample]
            error = certificate.interpolation_error[i]
            normal[i] += weight*witness.field_z/field_norm + error*sign(coeff[i])*witness.error_z/error_norm
            normal[n+i] += weight*witness.field_φ/field_norm + error*sign(coeff[n+i])*witness.error_φ/error_norm
        end
        return
    end
    axial = witness.axial_voltage >= witness.toroidal_voltage
    offset = axial ? 0 : n
    sample = axial ? witness.axial_sample : witness.toroidal_sample
    polarity = axial ? witness.axial_sign : witness.toroidal_sign
    length_scale = axial ? certificate.axial_length : certificate.circumference
    for i in 1:n
        normal[offset+i] += polarity*certificate.samples[i,sample] +
            certificate.interpolation_error[i]*sign(coeff[offset+i])
    end
    normal .*= length_scale
    nothing
end

# Project toward active peak constraints, then certify the continuous-time bound.
function project_certified_controls(coeff,certificate,limits,scale)
    projected = copy(coeff)
    normal = similar(projected)
    field_limit,voltage_limit = limits.electric_field/scale,limits.voltage/scale
    for _ in 1:12
        witness = wall_envelope_witness(projected,certificate)
        field_gauge,voltage_gauge = witness.electric_field/field_limit,witness.voltage/voltage_limit
        max(field_gauge,voltage_gauge) <= 1 && return projected
        field_active = field_gauge >= voltage_gauge
        excess = field_active ? witness.electric_field-field_limit : witness.voltage-voltage_limit
        active_wall_plane!(normal,projected,certificate,witness,field_active ? :field : :voltage)
        norm_squared = sum(abs2,normal)
        norm_squared > 0 || break
        # Removing the outward component preserves changes tangent to the
        # active peak that can increase the time-averaged axial drive.
        @. projected -= nextfloat(excess/norm_squared)*normal
    end
    envelope = certified_wall_envelope(projected,certificate)
    gauge = max(envelope.electric_field/field_limit,envelope.voltage/voltage_limit)
    gauge > 1 && (projected ./= nextfloat(gauge))
    projected
end
