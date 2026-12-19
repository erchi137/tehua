"""Reduced flux-surface normal pressure balance for a tangential magnetic field.

Solve d(p+M)/dψ = 2κψ M, M=|B|²/(2μ₀), inward from the vacuum field at the
outer face. Pressure is linear and the projected curvature κψ constant in
each interval. Directions are declared tangent to the surfaces. A sign change
requires a resolved zero-field face. If curvature is omitted, its interval
value is inferred from the vacuum magnetic pressure so that p=0 recovers the
sampled vacuum field. Supply zero curvature for the straight-field limit.

The fixed-surface model needs a prescribed foliation and field direction.
Declare `conserver=(wall_radius_m=..., wall_flux_Wb=..., reversed=...)`
to relax the radial scale at fixed axial flux for a straight tangential
field. The reference field may come from spatial coils.
"""
function shell_magnetic_equilibrium(geometry::ShellGeometry, vacuum_field_T::AbstractMatrix, pressure;
                                     conserver=nothing, kwargs...)
    p=pressure isa AbstractVector ? pressure : pressure.(geometry.edges)
    if conserver!==nothing
        isempty(kwargs) || throw(ArgumentError("conserver balance uses its own boundary contract"))
        size(vacuum_field_T)==(3,length(geometry.edges)) && all(isfinite,vacuum_field_T) ||
            throw(ArgumentError("one finite vacuum reference field per radius is required"))
        reference_field=norm(vacuum_field_T[:,end])
        relaxed=_relax_shell_conserver(geometry.edges,p;reference_field_T=reference_field,conserver...)
        return merge(relaxed,(reference_field_margin_T=reference_field-relaxed.field_needed_T,))
    end
    shell_magnetic_equilibrium(geometry.edges,geometry.volumes_m3,vacuum_field_T,p;kwargs...)
end

function shell_magnetic_equilibrium(edges, volumes, vacuum_field_T::AbstractMatrix, pressure;
                                     direction=vacuum_field_T,
                                     curvature=nothing,
                                     polarity=ones(length(edges)), mu0::Real=LAW_EM_MU0)
    nf=length(edges)
    size(vacuum_field_T)==size(direction)==(3,nf) || throw(DimensionMismatch("one 3D field per shell face is required"))
    p=Float64.(pressure)
    nf>=2 && length(p)==length(polarity)==nf && length(volumes)==nf-1 ||
        throw(DimensionMismatch("pressure and polarity are face data and curvature is interval data"))
    isfinite(mu0) && mu0>0 && all(isfinite,vacuum_field_T) && all(isfinite,direction) &&
        all(isfinite,p) && all(>=(0),p) && all(x->x in (-1,1),polarity) &&
        all(isfinite,edges) && all(>(0),diff(edges)) && all(x->isfinite(x)&&x>0,volumes) ||
        throw(ArgumentError("invalid pressure, field, curvature, or polarity"))
    M=zeros(nf)
    vacuum_pressure=vec(sum(abs2,vacuum_field_T;dims=1))./(2mu0)
    all(isfinite,vacuum_pressure) || throw(ArgumentError("reference magnetic pressure must be finite"))
    M[end]=last(vacuum_pressure)
    M[end]>0 || throw(ArgumentError("outer reference magnetic pressure must be positive"))
    exponent=if curvature===nothing
        all(>(0),vacuum_pressure) || throw(ArgumentError("curvature needs an explicit declaration at a vacuum null"))
        -diff(log.(vacuum_pressure))
    else
        length(curvature)==nf-1 && all(isfinite,curvature) || throw(ArgumentError("one finite curvature per shell interval is required"))
        -2 .* curvature .* diff(edges)
    end
    scale=max(M[end],maximum(p))
    for i in (nf-1):-1:1
        e=exponent[i]
        integral=iszero(e) ? 1.0 : expm1(e)/e
        M[i]=exp(e)*M[i+1]+(p[i+1]-p[i])*integral
        isfinite(M[i]) && M[i]>=-32eps(scale) || throw(ArgumentError("declared pressure exceeds available normal magnetic support at face $i"))
        abs(M[i])<=32eps(scale) && (M[i]=0.0)
    end
    B=zeros(3,nf)
    for i in eachindex(M)
        i>1 && polarity[i]!=polarity[i-1] && min(M[i],M[i-1])>0 &&
            throw(ArgumentError("field reversal requires a zero-field face between the two polarities"))
        iszero(M[i]) && continue
        tangent=view(direction,:,i); magnitude=norm(tangent)
        magnitude>0 || throw(ArgumentError("nonzero magnetic pressure requires a field direction"))
        B[:,i].=polarity[i]*sqrt(2mu0*M[i])/magnitude.*tangent
    end
    total=p+M
    all(x->isfinite(x)&&x>0,total) || throw(ArgumentError("local beta requires finite positive total pressure"))
    p_integral=dot(volumes,(p[1:end-1]+p[2:end])/2)
    m_integral=dot(volumes,(M[1:end-1]+M[2:end])/2)
    (magnetic_field_T=B, plasma_field_change_T=B-vacuum_field_T, pressure_Pa=p,
     magnetic_pressure_Pa=M, total_pressure_Pa=total, beta=p./total,
     volume_beta=p_integral/(p_integral+m_integral))
end

"""Quasistatic normal balance in a straight-field flux conserver.

Interpolate the pressure-balanced field linearly in squared radius. The field
reverses at the pressure maximum for the signed branch, whose separatrix
encloses zero axial flux. For the unidirectional branch the plasma edge is
the zero-pressure face. One radial dilation conserves wall-linked flux.
The section area is πr² by default; use `section_factor` for a declared
self-similar poloidal section in a large-aspect-ratio approximation.
Transport and magnetic work on the dilating surfaces are outside this model.
"""
function _relax_shell_conserver(r, pressure; wall_radius_m, wall_flux_Wb, reference_field_T,
        reversed=true, section_factor=π, max_wall_field_T=nothing, mu0=LAW_EM_MU0)
    length(r)==length(pressure)>=2 && first(r)==0 && all(isfinite,r) && all(>(0),diff(r)) && wall_radius_m>0 &&
        all(x->isfinite(x) && x>0,(wall_radius_m,wall_flux_Wb,reference_field_T,section_factor,mu0)) &&
        all(p->isfinite(p) && p>=0,pressure) && iszero(last(pressure)) ||
        throw(ArgumentError("conserver balance needs radial pressure ending at a vacuum face and positive wall flux"))
    if max_wall_field_T!==nothing
        isfinite(max_wall_field_T) && max_wall_field_T>0 ||
            throw(ArgumentError("wall field capability must be positive"))
    end
    peak,j=findmax(pressure)
    u=r.^2
    mean_required=wall_flux_Wb/(section_factor*wall_radius_m^2)
    if !reversed
        field_needed=sqrt(2mu0*peak)
        field_cap=something(max_wall_field_T,reference_field_T)
        margin=min(field_cap,reference_field_T)-field_needed
        if margin<0
            return (status=:not_met,reason="pressure exceeds the available external field",
                field_needed_T=field_needed,field_margin_T=margin)
        end
        local_field=sqrt.(2mu0.*pressure)
        B=sqrt.((reference_field_T .- local_field).*(reference_field_T .+ local_field))
        deficit=dot(diff(u),reference_field_T .- (B[1:end-1]+B[2:end])./2)
        if deficit<=0 || mean_required>=reference_field_T
            return (status=:not_met,reason="wall flux does not determine a finite supported plasma radius",
                field_needed_T=field_needed,field_margin_T=margin)
        end
        scale=sqrt(wall_radius_m^2*(reference_field_T-mean_required)/deficit)
        radii=scale.*r
        wall_gap=wall_radius_m-last(radii)
        supported=wall_gap>0 && reference_field_T<=field_cap
        return (status=supported ? :computed : :not_met,
            reason=supported ? "directed axial flux and normal pressure balance" : "wall clearance or field capability exceeded",
            radii_m=radii,separatrix_radius_m=last(radii),magnetic_field_T=B,pressure_Pa=pressure,
            magnetic_pressure_Pa=B.^2/(2mu0),total_pressure_Pa=reference_field_T^2/(2mu0),
            field_needed_T=field_needed,field_margin_T=margin,wall_gap_m=wall_gap,
            wall_flux_residual_Wb=section_factor*(wall_radius_m^2*reference_field_T-scale^2*deficit)-wall_flux_Wb)
    end
    B=sqrt.(2mu0 .* (peak .- pressure))
    B[1:j-1].*=-1
    segment(a,b,width)=(a+b)*width/2
    flux=[0.0; cumsum(segment.(B[1:end-1],B[2:end],diff(u)))]
    failure(reason)=(status=:not_met,reason=reason,field_needed_T=last(B))
    if j==1 || flux[j]>=0 || count(==(peak),pressure)!=1
        return failure("pressure has no annular maximum supporting a reversed core")
    end
    if mean_required>=last(B)
        return merge(failure("peak pressure cannot support the conserved wall flux"),
            (wall_flux_margin_T=last(B)-mean_required,))
    end
    function axial_flux(x)
        x>=last(u) && return last(flux)+(x-last(u))*last(B)
        k=min(searchsortedlast(u,x),length(u)-1)
        dx=x-u[k]
        f=dx/(u[k+1]-u[k])
        bx=(1-f)*B[k]+f*B[k+1]
        flux[k]+segment(B[k],bx,dx)
    end
    function crossing(f,lo,hi)
        for _ in 1:48
            mid=(lo+hi)/2
            if f(mid)>0
                hi=mid
            else
                lo=mid
            end
        end
        (lo+hi)/2
    end
    us=last(flux)<=0 ? last(u)-last(flux)/last(B) : crossing(axial_flux,u[j],last(u))
    intercept=last(B)*last(u)-last(flux)
    x_vacuum=intercept/(last(B)-mean_required)
    x_wall=x_vacuum>=last(u) ? x_vacuum :
        crossing(x->axial_flux(x)/x-mean_required,us,last(u))
    scale=wall_radius_m/sqrt(x_wall)
    radii=scale .* r
    rs=scale*sqrt(us)
    k=searchsortedlast(u,x_wall)
    wall_field=k==length(u) ? last(B) :
        B[k]+(B[k+1]-B[k])*(x_wall-u[k])/(u[k+1]-u[k])
    wall_gap=wall_radius_m-rs
    field_margin=max_wall_field_T===nothing ? nothing : max_wall_field_T-wall_field
    supported=wall_gap>0 && (field_margin===nothing || field_margin>=0)
    # Integrate the reconstructed closed-field pressure in its volume metric
    # (proportional to squared radius for a cylindrical column).
    magnetic_integral=0.0
    for i in eachindex(u)
        u[i]>=us && break
        hi=i==length(u) ? us : min(us,u[i+1])
        a=B[i]
        b=i==length(u) ? a : a+(B[i+1]-a)*(hi-u[i])/(u[i+1]-u[i])
        magnetic_integral+=(hi-u[i])*(a^2+a*b+b^2)/3
    end
    beta_closed=(2mu0*peak-magnetic_integral/us)/wall_field^2
    barnes_beta=1-0.5*(rs/wall_radius_m)^2
    (status=supported ? :computed : :not_met,
        reason=supported ? "signed axial flux and normal pressure balance" : "wall clearance or field capability exceeded",
        radii_m=radii, separatrix_radius_m=rs, null_radius_m=radii[j], magnetic_field_T=B,
        pressure_Pa=pressure, magnetic_pressure_Pa=B.^2/(2mu0), total_pressure_Pa=peak,
        field_needed_T=last(B), wall_field_T=wall_field, field_margin_T=field_margin,
        wall_gap_m=wall_gap, barnes_beta=barnes_beta, beta_closed=beta_closed,
        barnes_beta_margin=barnes_beta-beta_closed,
        enclosed_flux_Wb=section_factor*scale^2 .* flux,
        wall_flux_residual_Wb=section_factor*scale^2*axial_flux(x_wall)-wall_flux_Wb)
end

"""Diamagnetic rotation scale at the relaxed separatrix.

The shell reconstruction supplies the local ion pressure gradient.
Independent toroidal main-ion rotation, when available, is compared with
this scale. The ratio is an n=2 susceptibility screen for prolate FRCs.
"""
function frc_diamagnetic_speed(r,pi,ni,field,radius,charge_C)
    j=searchsortedlast(r,radius)
    1<=j<length(r) || return nothing
    lo,hi=r[j],r[j+1]
    f=(radius-lo)/(hi-lo)
    B=(1-f)*field[j]+f*field[j+1]
    n=(1-f)*ni[j]+f*ni[j+1]
    speed=abs(pi[j+1]-pi[j])/((hi-lo)*charge_C*n*abs(B))
    isfinite(speed) && speed>0 ? speed : nothing
end

"""Paraxial Rosenbluth–Longmire screen with one mean per open-line segment.

Pressure is p_parallel+p_perpendicular plus represented ram pressure.
Curvature is positive outwards. Paraxial flux conservation sets the
segment radius from the midplane field and radius.
"""
function flute_curvature_integral(path_m, field_T, curvature_per_m, effective_pressure_Pa, midplane_radius_m)
    n=length(field_T)
    length(path_m)==n+1 && length(curvature_per_m)==length(effective_pressure_Pa)==n ||
        throw(DimensionMismatch("flute integration requires one mean per path segment"))
    n>0 && all(isfinite,path_m) && all(>(0),diff(path_m)) &&
        all(x->isfinite(x) && x>0,field_T) && all(isfinite,curvature_per_m) &&
        all(x->isfinite(x) && x>=0,effective_pressure_Pa) &&
        isfinite(midplane_radius_m) && midplane_radius_m>0 ||
        throw(ArgumentError("invalid paraxial open-line data"))
    sum(diff(path_m) .* effective_pressure_Pa .* curvature_per_m .*
        sqrt.(field_T ./ first(field_T)) ./ field_T.^2)/midplane_radius_m
end

"""Prolate kinetic tilt proxy S*/E, using the peak-density ion skin depth."""
function frc_kinetic_tilt(separatrix_m,length_m,ion_density_m3,mass_kg,charge_C)
    all(x->isfinite(x) && x>0,(separatrix_m,length_m,ion_density_m3,mass_kg,charge_C)) ||
        throw(ArgumentError("kinetic tilt needs positive dimensions and ion properties"))
    elongation=length_m/(2separatrix_m)
    skin=sqrt(mass_kg/(LAW_EM_MU0*ion_density_m3*charge_C^2))
    (s_over_e=separatrix_m/(skin*elongation),elongation=elongation)
end

const _FRC_STABILITY_DIAGNOSTIC_UNITS=Dict("frc_s_over_e"=>"1","frc_elongation"=>"1","frc_diamagnetic_speed"=>"m/s")

function _shell_reversal_diagnostics(pressure, centers, ni, ti, wall, flux, reference_field, length_m, mass, z)
    r=[0.0; centers; wall]
    p=[first(pressure); pressure; 0.0]
    b=_relax_shell_conserver(r,p;wall_radius_m=wall,wall_flux_Wb=flux,reference_field_T=reference_field)
    result=Dict{String,Any}("status"=>String(b.status),"reason"=>b.reason,
        "field_needed_T"=>b.field_needed_T,"reference_field_margin_T"=>reference_field-b.field_needed_T)
    for k in (:separatrix_radius_m,:null_radius_m,:wall_field_T,:wall_gap_m,:barnes_beta,:beta_closed,
            :barnes_beta_margin,:wall_flux_residual_Wb)
        hasproperty(b,k) && (result[String(k)]=getproperty(b,k))
    end
    b.status==:computed || return result
    rs=b.separatrix_radius_m
    thermal_ion_pressure=_LAW_PARTICLE_KB_J_K.*ni.*ti
    q=z*_LAW_PARTICLE_E_CHARGE_C
    # The pressure amplitude comes from all kinetic inventories; the
    # skin depth and diamagnetic speed use the thermal main ions.
    interior=b.radii_m[2:end-1].<rs
    any(interior) || return result
    tilt=frc_kinetic_tilt(rs,length_m,maximum(ni[interior]),mass,q)
    result["frc_s_over_e"]=tilt.s_over_e
    result["frc_elongation"]=tilt.elongation
    result["magnetic_field_min_T"]=minimum(b.magnetic_field_T)
    result["magnetic_field_max_T"]=maximum(b.magnetic_field_T)
    pd=[first(thermal_ion_pressure); thermal_ion_pressure; 0.0]
    nn=[first(ni);ni;last(ni)]
    rotation=frc_diamagnetic_speed(b.radii_m,pd,nn,b.magnetic_field_T,rs,q)
    rotation===nothing || (result["frc_diamagnetic_speed"]=rotation)
    result
end
