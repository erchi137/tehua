# Radial orbit quadrature for a static, axisymmetric midplane. ψ is poloidal flux per radian.
function bracketed_root(f,lo,hi)
    flo,fhi=f(lo),f(hi)
    iszero(flo) && return lo
    iszero(fhi) && return hi
    signbit(flo)!=signbit(fhi) || throw(ArgumentError("root is not bracketed"))
    for _ in 1:52
        middle=(lo+hi)/2
        fm=f(middle)
        iszero(fm) && return middle
        if signbit(fm)==signbit(flo)
            lo=middle
        else
            hi=middle
        end
    end
    (lo+hi)/2
end

function rigid_rotor_shape(separatrix,wall)
    0 < separatrix < wall < Inf || throw(ArgumentError("rigid rotor requires an interior separatrix"))
    bracketed_root(k->2tanh(k)/k-2+(separatrix/wall)^2,1e-7,8.0)
end

function rigid_rotor_flux(separatrix,wall,wall_field)
    isfinite(wall_field) && wall_field>0 || throw(ArgumentError("rigid rotor requires a positive wall field"))
    kappa=rigid_rotor_shape(separatrix,wall)
    u(r)=2(r/separatrix)^2-1
    scale=wall_field*separatrix^2/(4kappa*tanh(kappa*u(wall)))
    r->scale*(log(cosh(kappa*u(r)))-log(cosh(kappa)))
end

"""Closed-shell average of sech²(κ(2r²/rₛ²−1)), with optional edge-pressure matching."""
function rigid_rotor_pressure_shape(edges,separatrix,wall; edge_to_mean=nothing)
    first(edges)==0 && last(edges)==separatrix && all(>(0),diff(edges)) ||
        throw(ArgumentError("rigid-rotor pressure shape requires ordered edges spanning the closed region"))
    kappa=if edge_to_mean===nothing
        rigid_rotor_shape(separatrix,wall)
    else
        0<edge_to_mean<1 || throw(ArgumentError("closed pressure must exceed the positive separatrix pressure on average"))
        # The analytic area mean is tanh(κ)/κ and the edge value is sech²(κ).
        residual(k)=2k/sinh(2k)-edge_to_mean
        upper=1.0
        while residual(upper)>0
            upper*=2
        end
        bracketed_root(residual,eps(Float64),upper)
    end
    u=2 .* (edges./separatrix).^2 .- 1
    diff(tanh.(kappa .* u))./(kappa .* diff(u))
end

function radial_orbit_interval(flux,birth,vtheta,vperp,mass,charge,wall)
    0<birth<wall && abs(vtheta)<vperp && isfinite(vperp) && mass>0 ||
        throw(ArgumentError("orbit launch must be inside the wall with nonzero radial speed"))
    canonical=mass*birth*vtheta+charge*flux(birth)
    radial_speed_squared(r)=vperp^2-((canonical-charge*flux(r))/(mass*r))^2
    inner=range(birth,birth*1e-7;length=257)
    outer=range(birth,wall;length=257)
    inside=findfirst(r->radial_speed_squared(r)<=0,inner)
    outside=findfirst(r->radial_speed_squared(r)<=0,outer)
    isnothing(inside) && throw(ArgumentError("radial orbit through the axis requires separate treatment"))
    isnothing(outside) && throw(ArgumentError("prompt wall-intersecting orbits require an explicit escape boundary"))
    lo=bracketed_root(radial_speed_squared,inner[inside],inner[inside-1])
    hi=bracketed_root(radial_speed_squared,outer[outside-1],outer[outside])
    hi<wall || throw(ArgumentError("prompt wall-intersecting orbits require an explicit escape boundary"))
    lo,hi,radial_speed_squared
end

function radial_transit_time(speed_squared,lo,hi,samples)
    lo>=hi && return 0.0
    midpoint=(hi+lo)/2
    span=(hi-lo)/2
    sum(1:samples) do i
        angle=π*(i-0.5)/samples
        span*sin(angle)/sqrt(speed_squared(midpoint-span*cos(angle)))
    end * (π/samples)
end

function benchmark_orbit_residence(geometry,field,separatrix,model,energy,mass,charge)
    wall=last(geometry.edges)
    flux=rigid_rotor_flux(separatrix,wall,field)
    impacts=model["impact_parameters_m"]
    pitches=model["pitch_angles_deg"]
    samples=model["chord_samples"]
    quadrature=model["radial_quadrature"]
    samples isa Integer && samples>=2 && quadrature isa Integer && quadrature>=2 &&
        !isempty(impacts) && !isempty(pitches) && all(b->0<b<separatrix,impacts) &&
        all(angle->0<angle<=90,pitches) || throw(ArgumentError("invalid orbit launch quadrature"))
    weights=zeros(length(geometry.volumes_m3))
    bounce_time=0.0
    for impact in impacts, pitch in pitches, i in 1:samples
        chord=(i-0.5)/samples*sqrt(separatrix^2-impact^2)
        birth=hypot(impact,chord)
        vperp=sqrt(2energy/mass)*sind(pitch)
        lo,hi,speed=radial_orbit_interval(flux,birth,-vperp*impact/birth,vperp,mass,charge,wall)
        times=[radial_transit_time(speed,max(a,lo),min(b,hi),quadrature)
            for (a,b) in zip(geometry.edges,geometry.edges[2:end])]
        transit=sum(times)
        weights .+= times./transit
        bounce_time += 2transit
    end
    weights./sum(weights),bounce_time/(length(impacts)*length(pitches)*samples)
end
