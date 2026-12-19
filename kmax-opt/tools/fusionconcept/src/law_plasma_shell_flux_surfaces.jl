"""Even R and odd Z Fourier coefficients on a stellarator-symmetric surface map."""
struct ToroidalFluxSurfaces
    radii_m::Vector{Float64}
    poloidal_modes::Vector{Int}
    toroidal_modes::Vector{Int}
    radial_coefficients_m::Matrix{Float64}
    vertical_coefficients_m::Matrix{Float64}
end

function toroidal_flux_surfaces(g)
    spec=get(get(g,"toroidal_equilibrium",Dict()),"vacuum_flux_surfaces",nothing)
    spec===nothing && return nothing
    g["metric"]=="toroidal" && iszero(get(g,"plasma_current_A",0)) && haskey(g,"curve_coils") ||
        throw(ArgumentError("vacuum flux surfaces require a current-free toroidal winding field"))
    prefix=String(spec["source"])
    (startswith(prefix,"https://") || startswith(prefix,"doi:")) ||
        throw(ArgumentError("vacuum flux surfaces require a reference source"))
    spec["winding_fingerprint"]==winding_geometry_identity(canonical_winding.(shell_curve_coils(g))) ||
        throw(ArgumentError("vacuum flux surfaces belong to a different winding field"))
    radii=Float64.(spec["radii_m"])
    m=Int.(spec["poloidal_modes"])
    n=Int.(spec["toroidal_modes"])
    length(radii)>=2 && first(radii)==0 && last(radii)>=g["radius_m"] &&
        all(isfinite,radii) && all(>(0),diff(radii)) || throw(ArgumentError("flux surfaces must cover the complete shell grid"))
    length(m)==length(n)>0 && all(>=(0),m) && allunique(zip(m,n)) ||
        throw(ArgumentError("invalid or duplicate toroidal Fourier modes"))
    function coefficients(key)
        rows=spec[key]
        length(rows)==length(radii) && all(row->length(row)==length(m) && all(isfinite,row),rows) ||
            throw(ArgumentError("invalid flux surface coefficients $key"))
        result=reduce(hcat,[Float64.(row) for row in rows])
        all(iszero,result[m.>0,1]) || throw(ArgumentError("poloidal modes must vanish at the magnetic axis"))
        result
    end
    ToroidalFluxSurfaces(radii,m,n,coefficients("radial_coefficients_m"),coefficients("vertical_coefficients_m"))
end

function surface_coefficients(surfaces::ToroidalFluxSurfaces,r)
    radii=surfaces.radii_m
    first(radii)<=r<=last(radii) || throw(DomainError(r,"flux surface coordinate is outside the reference"))
    i=min(searchsortedlast(radii,r),length(radii)-1)
    width=radii[i+1]-radii[i]
    fraction=(r-radii[i])/width
    function at_radius(coefficients)
        low,high=view(coefficients,:,i),view(coefficients,:,i+1)
        slope=(high-low)./width
        ((1-fraction).*low.+fraction.*high,slope)
    end
    at_radius(surfaces.radial_coefficients_m),at_radius(surfaces.vertical_coefficients_m)
end

function flux_surface_point(surfaces::ToroidalFluxSurfaces,r,θ,φ)
    (R,_),(Z,_)=surface_coefficients(surfaces,r)
    phase=surfaces.poloidal_modes.*θ.-surfaces.toroidal_modes.*φ
    (dot(R,cos.(phase)),dot(Z,sin.(phase)))
end

function flux_shell_geometry(surfaces::ToroidalFluxSurfaces,edges)
    m,n=surfaces.poloidal_modes,surfaces.toroidal_modes
    periods=max(1,foldl(gcd,n;init=0))
    nt=max(48,4maximum(m)+4)
    np=max(32,4maximum(abs,n)÷periods+4)
    phases=hcat([m.*(2π*i/nt).-n.*(2π*j/(np*periods)) for i in 0:nt-1 for j in 0:np-1]...)
    C,S=cos.(phases),sin.(phases)
    weight=4π^2/(nt*np)
    orientation=Ref(0.0)
    function metric(r)
        iszero(r) && return (;volume=0.0,derivative=0.0,area=0.0,diffusion=0.0)
        (Rc,Rr),(Zc,Zr)=surface_coefficients(surfaces,r)
        R=C'*Rc
        Rθ=S'*(-m.*Rc)
        Zθ=C'*(m.*Zc)
        Rφ=S'*(n.*Rc)
        Zφ=C'*(-n.*Zc)
        jac=R.*((C'*Rr).*Zθ.-(S'*Zr).*Rθ)
        iszero(orientation[]) && (orientation[]=sign(first(jac)))
        jac .*= orientation[]
        all(>(0),R) && all(>(0),jac) || throw(DomainError(r,"flux surfaces cross or have a singular metric"))
        area2=(R.*Zθ).^2 .+ (Zθ.*Rφ.-Rθ.*Zφ).^2 .+ (R.*Rθ).^2
        volume=orientation[]*0.5weight*dot(R.^2,Zθ)
        (;volume,derivative=weight*sum(jac),area=weight*sum(sqrt,area2),diffusion=weight*sum(area2./jac))
    end
    metrics=Dict{Float64,NamedTuple}()
    sample(r)=get!(() -> metric(r),metrics,Float64(r))
    # Integrate the inverse diffusion metric separately across each coefficient interval.
    function resistance(a,b)
        points=[a;filter(r->a<r<b,surfaces.radii_m);b]
        sum(Geometry._shell_integral(r->inv(sample(r).diffusion),low,high)
            for (low,high) in zip(points,points[2:end]))
    end
    ShellGeometry(edges;volume_derivative=r->sample(r).derivative,
        area=r->sample(r).area,diffusion_metric=r->sample(r).diffusion,resistance,
        cell_volume=(a,b)->sample(b).volume-sample(a).volume)
end

function flux_surface_sections(surfaces::ToroidalFluxSurfaces,r,steps)
    samples=max(64,8maximum(surfaces.poloidal_modes)+8)
    [Tuple{Float64,Float64}[flux_surface_point(surfaces,r,2π*i/samples,2π*j/steps)
        for i in 0:samples-1] for j in 0:steps-1]
end

function flux_winding_segments(coil)
    vertices=coil.vertices_m
    origins=[Tuple(view(vertices,:,i)) for i in axes(vertices,2)]
    segments=[begin
        start=origins[i]
        direction=origins[mod1(i+1,length(origins))].-start
        (;start,direction,length_squared=sum(abs2,direction))
    end for i in eachindex(origins)]
    box=ntuple(i->extrema(view(vertices,i,:)),3)
    (;segments,box,radius=coil.radius_m)
end

function flux_pack_gap(point,windings)
    best=Inf
    for winding in windings
        to_box=ntuple(i->max(winding.box[i][1]-point[i],point[i]-winding.box[i][2],0.0),3)
        sum(abs2,to_box)>=(best+winding.radius)^2 && continue
        nearest=Inf
        for segment in winding.segments
            offset=point.-segment.start
            t=clamp(dot(offset,segment.direction)/segment.length_squared,0.0,1.0)
            nearest=min(nearest,sum(abs2,offset.-t.*segment.direction))
        end
        best=min(best,sqrt(nearest)-winding.radius)
        best<=0 && return best
    end
    best
end

"""Certify the clearance of a uniform Euclidean layer around a mapped plasma surface."""
function flux_radial_clearance(surfaces::ToroidalFluxSurfaces,r,coils,required_gap)
    !isempty(coils) && isfinite(required_gap) && required_gap>0 ||
        throw(ArgumentError("mapped radial build needs windings and a positive layer thickness"))
    (rc,_),(zc,_)=surface_coefficients(surfaces,r)
    m,n=surfaces.poloidal_modes,surfaces.toroidal_modes
    function section_point(θ,φ)
        R=Z=0.0
        for k in eachindex(rc)
            s,c=sincos(m[k]*θ-n[k]*φ)
            R+=rc[k]*c
            Z+=zc[k]*s
        end
        R,Z
    end
    radial_bound=sum(abs,rc)
    poloidal_rate=hypot(sum(abs,m.*rc),sum(abs,m.*zc))
    toroidal_rate=hypot(radial_bound,sum(abs,n.*rc),sum(abs,n.*zc))
    windings=flux_winding_segments.(coils)
    winding_bound=maximum(w->maximum(pair->maximum(abs,pair),w.box)+w.radius,windings)
    roundoff=64eps(max(radial_bound,sum(abs,zc),winding_bound,1.0))
    upper=Inf
    function certify_patch(θ,φ,θhalf,φhalf,depth)
        R,Z=section_point(θ,φ)
        s,c=sincos(φ)
        gap=flux_pack_gap((R*c,R*s,Z),windings)
        upper=min(upper,gap)
        gap+roundoff>=required_gap ||
            throw(DomainError(gap-required_gap,"winding envelope intersects the mapped radial build"))
        θspan,φspan=poloidal_rate*θhalf,toroidal_rate*φhalf
        lower=gap-θspan-φspan-roundoff
        lower>=required_gap && return lower
        depth<36 || throw(DomainError(lower-required_gap,"mapped radial build clearance could not be resolved"))
        if θspan>=φspan
            half=θhalf/2
            return min(certify_patch(θ-half,φ,half,φhalf,depth+1),
                certify_patch(θ+half,φ,half,φhalf,depth+1))
        end
        half=φhalf/2
        min(certify_patch(θ,φ-half,θhalf,half,depth+1),
            certify_patch(θ,φ+half,θhalf,half,depth+1))
    end
    # Derivative bounds enclose each full patch, including locations
    # between samples. Every accepted patch covers all the winding segments.
    nθ,nφ=8,16
    lower=minimum(certify_patch((2i+1)*π/nθ,(2j+1)*π/nφ,π/nθ,π/nφ,0)
        for i in 0:nθ-1 for j in 0:nφ-1)
    # Established boundary separation makes an inside/outside check at one
    # vertex sufficient per continuous winding. The chord error is below the
    # certified clearance, so the polygon preserves the winding test.
    curvature=hypot(sum(abs,m.*(m.*rc)),sum(abs,m.*(m.*zc)))
    samples=max(32,ceil(Int,2π*sqrt(curvature/(4required_gap))))
    samples<=4096 || throw(DomainError(samples,"mapped poloidal section exceeds the resolved clearance domain"))
    bore=Inf
    for winding in windings
        x,y,z=first(winding.segments).start
        φ=atan(y,x)
        section=[section_point(2π*i/samples,φ) for i in 0:samples-1]
        Physics.inside_poloidal_section((hypot(x,y),z),section) &&
            throw(DomainError((x,y,z),"winding lies inside the mapped plasma boundary"))
        for segment in winding.segments
            x,y,_=segment.start
            dx,dy,_=segment.direction
            length_xy=dx^2+dy^2
            t=iszero(length_xy) ? 0.0 : clamp(-(x*dx+y*dy)/length_xy,0.0,1.0)
            bore=min(bore,hypot(x+t*dx,y+t*dy)-winding.radius-roundoff)
        end
    end
    (;lower_m=lower,upper_m=upper+roundoff,bore_m=bore)
end
