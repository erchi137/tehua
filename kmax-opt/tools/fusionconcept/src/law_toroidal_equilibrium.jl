const _TOROIDAL_DIAGNOSTIC_UNITS=Dict("ballooning_energy"=>"1","vertical_elongation_limit"=>"1",
    "maximum_ripple_overlap"=>"1","edge_pitch_lower"=>"1","edge_pitch_upper"=>"1")

# Differentiate the local quadratic on the actual cell centres.
# The two end cells use the nearest three centres without a ghost value.
function radial_profile_derivative(values,r)
    n=length(r)
    n==2 && return fill((values[2]-values[1])/(r[2]-r[1]),2)
    map(eachindex(r)) do i
        j=clamp(i-1,1,n-2)
        h=r[j+1]-r[j]
        k=r[j+2]-r[j+1]
        left=(values[j+1]-values[j])/h
        right=(values[j+2]-values[j+1])/k
        left+(right-left)*(2(r[i]-r[j])-h)/(h+k)
    end
end

# Fixed-boundary, shifted-surface reduction of the toroidal equilibrium.
# The input pressure is the current conservative shell inventory observation.
function toroidal_surface_profile(pressure,radii,volumes,field,major,minor,elongation,triangularity,
        current,current_exponent)
    length(pressure)==length(radii)==length(volumes)>=2 || throw(DimensionMismatch("toroidal equilibrium shell grid"))
    0<first(radii)<last(radii)<minor<major && all(>(0),diff(radii)) && all(>(0),volumes) &&
        field>0 && current>0 && elongation>=1 && abs(triangularity)<1 && current_exponent>=0 ||
        throw(DomainError((major,minor,current),"invalid fixed-boundary toroidal equilibrium data"))
    enclosed(r)=current*(-expm1((1+current_exponent)*log1p(-(r/minor)^2)))
    θ=range(0,2π;length=33)[1:end-1]
    δ=asin(triangularity)
    horizontal=cos.(θ.+δ.*sin.(θ))
    line_element=hypot.(sin.(θ.+δ.*sin.(θ)).*(1 .+ δ.*cos.(θ)),elongation.*cos.(θ))
    circumference=sum(line_element)*(2π/length(θ))
    bp(r)=LAW_EM_MU0*enclosed(r)/(r*circumference)
    # Integrate actual profile-weighted poloidal beta and inductance over each
    # interior flux surface. Midpoint quadrature resolves the regular axis.
    pmean=cumsum(pressure.*volumes)./cumsum(volumes)
    βp=2LAW_EM_MU0.*(pmean.-pressure)./bp.(radii).^2
    function inductance(r)
        m=32
        x=r/m.*((1:m).-0.5)
        sum(x.*(bp.(x)./bp(r)).^2)*2/(m*r)
    end
    li=inductance.(radii)
    slope=radii./major.*(βp.+li./2)./(1 .- (radii./major).^2)
    all(x->isfinite(x) && abs(x)<1,slope) || throw(DomainError(slope,"neighboring shifted flux surfaces intersect"))
    shift=zeros(length(radii))
    edge_slope=last(slope)
    shift[end]=(minor-radii[end])*edge_slope
    for i in length(radii)-1:-1:1
        shift[i]=shift[i+1]+(radii[i+1]-radii[i])*(slope[i+1]+slope[i])/2
    end
    axis_shift=first(shift)+first(radii)*first(slope)/2
    abs(axis_shift)<minor || throw(DomainError(axis_shift,"shifted magnetic axis leaves the last closed surface"))
    function safety(r,d)
        surface_radius=major+d.+r.*horizontal
        minimum(surface_radius)>0 || throw(DomainError(surface_radius,"shifted flux surface crosses the central bore"))
        # F = R B_phi. The line integral gives toroidal winding per transit.
        field*major*r/bp(r)*sum(line_element./surface_radius.^2)/length(θ)
    end
    q=safety.(radii,shift)
    q95=safety(minor*sqrt(0.95),edge_slope*minor*(1-sqrt(0.95)))
    derivative(a)=radial_profile_derivative(a,radii)
    shear=radii.*derivative(q)./q
    α=-2LAW_EM_MU0 .* q.^2 .* (major .+ shift) .* derivative(pressure) ./ field^2
    (;q,q95,iota=inv.(q),shear,alpha=α,axis_shift,shift,li,beta_p=βp,poloidal_field=bp.(radii),
        current_enclosed=enclosed.(radii),connection_length=π.*q.*(major.+shift))
end

function ballooning_energy(shear,pressure_drive)
    # Finite-domain Connor–Hastie–Taylor energy test with vanishing endpoints.
    theta=range(-3π,3π;length=97)
    step=theta[2]-theta[1]
    mid=(theta[1:end-1]+theta[2:end])/2
    θ=theta[2:end-1]
    bending(x)=1+(shear*x-pressure_drive*sin(x))^2
    tension=bending.(mid)./step^2
    curvature=pressure_drive.*(cos.(θ).+(shear.*θ.-pressure_drive.*sin.(θ)).*sin.(θ))
    eigmin(SymTridiagonal(tension[1:end-1]+tension[2:end]-curvature,-tension[2:end-1]))
end

function vertical_elongation_limit(aspect,li,beta_p,gap,feedback,triangularity)
    # Coefficients of sections 4.2–4.3 in Lee et al., arXiv:1703.07827.
    # Piecewise-linear interpolation between the tabulated triangularities.
    0.01<=aspect<=0.6 && 0.4<=li<=1.4 && 0.2<=beta_p<=2.0 &&
        0.05<=gap<=0.3 && 0.5<=feedback<=3.0 && 0<=triangularity<=0.7 ||
        throw(DomainError((aspect,li,beta_p,gap,feedback,triangularity),"outside vertical stability fit support"))
    deltas=(0.0,0.33,0.5,0.7)
    c0=((0.54,-0.68,0.62,-3.52),(0.54,-0.47,0.71,-4.0),
        (0.55,-0.08,0.82,-4.74),(0.63,1.2,1.14,-6.67))
    c1=((0.04,-6.98,-2.67,-1.47,1.84),(0.35,-1.42,-0.04,-0.27,0.42),
        (0.41,-1.21,0.06,-0.18,0.68),(0.52,-2.0,0.17,-0.5,2.32))
    i=findfirst(d->triangularity<=d,deltas[2:end])
    function fit(j)
        a,b,c,d=c0[j]
        e,li_exp,g,h,k=c1[j]
        1+a*li^b*feedback^c*(1+gap)^d +
            e*li^li_exp*beta_p^g*feedback^h*(1+gap)^k*(2aspect-aspect^2)
    end
    weight=(triangularity-deltas[i])/(deltas[i+1]-deltas[i])
    (1-weight)*fit(i)+weight*fit(i+1)
end

function toroidal_equilibrium_diagnostics(a;residual_trial)
    profile=toroidal_surface_profile(a[1:10]...)
    residual_trial && return profile.q95,Dict{String,Any}()
    pressure,radii,volumes,field,major,minor,elongation,triangularity,current=a[1:9]
    gap,feedback=a[11:12]
    edge_field=LAW_EM_MU0*current/minor/(2π*sqrt((1+elongation^2)/2))
    edge_pressure=pressure[end]*(minor-radii[end])/max(minor-radii[end-1],eps())
    edge_beta_p=2LAW_EM_MU0*(dot(volumes,pressure)/sum(volumes)-edge_pressure)/edge_field^2
    diag=Dict{String,Any}("magnetic_axis_shift_m"=>profile.axis_shift,"surface_shift_m"=>profile.shift,
        "q_profile"=>profile.q,"iota_profile"=>profile.iota,"magnetic_shear"=>profile.shear,
        "ballooning_alpha"=>profile.alpha,"poloidal_field_T"=>profile.poloidal_field,
        "connection_length_m"=>profile.connection_length,"enclosed_current_A"=>profile.current_enclosed,
        "beta_p"=>edge_beta_p,"internal_inductance"=>last(profile.li),
        "ballooning_energy"=>minimum(ballooning_energy.(profile.shear,profile.alpha)),
        "vertical_elongation_limit"=>vertical_elongation_limit(minor/major,last(profile.li),edge_beta_p,gap,feedback,triangularity))
    length(a)==12 && return profile.q95,diag
    coils=decode_toroidal_coils(a[13:16]...)
    references=[radii;minor*sqrt(0.95)]
    shifts=[profile.shift;last(profile.shift)*(minor-last(references))/(minor-last(radii))]
    edge_bp=LAW_EM_MU0*current*(-expm1((1+a[10])*log1p(-0.95)))/(2π*last(references)*sqrt((1+elongation^2)/2))
    bp=[profile.poloidal_field;edge_bp]
    # Each field line has independent state. Balance the fine edge trace
    # against the interior surfaces. Reassemble in the original shell order
    # and propagate the physical exception, not a wrapped task failure.
    segments=packed_winding_segments(prepare_coil_point_field(coils))
    n=length(references)
    jobs=[(n,4,0.),(n,2,0.),(n,2,π/length(coils))]
    append!(jobs,[(i,1,0.) for i in eachindex(references)])
    results=Vector{Any}(undef,length(jobs))
    function follow(j)
        i,refinement,toroidal_phase=jobs[j]
        results[j]=try
            trace_toroidal_surface(coils,references[i],major+shifts[i],elongation,bp[i],minor;
                segments,refinement,toroidal_phase)
        catch err
            err isa Union{DomainError,ArgumentError} || rethrow()
            err
        end
    end
    if Threads.nthreads()>1
        @sync for j in eachindex(jobs)
            Threads.@spawn follow(j)
        end
    else
        foreach(follow,eachindex(jobs))
    end
    for result in results
        result isa Exception && throw(result)
    end
    traced=identity.(results[4:end])
    closed=traced[1:end-1]
    q=getproperty.(closed,:q)
    shear=radii.*radial_profile_derivative(q,radii)./q
    alpha=profile.alpha.*(q./profile.q).^2
    ripple=getproperty.(closed,:ripple)
    overlap=toroidal_ripple_overlap(q,shear,ripple,radii,field,major,length(coils))
    merge!(diag,Dict("q_profile"=>q,"iota_profile"=>inv.(q),"magnetic_shear"=>shear,
        "ballooning_alpha"=>alpha,"ballooning_energy"=>minimum(ballooning_energy.(shear,alpha)),
        "connection_length_m"=>getproperty.(closed,:connection_length),"field_ripple"=>ripple,
        "mirror_ratio"=>getproperty.(closed,:mirror_ratio),"curvature_integral"=>getproperty.(closed,:curvature),
        "maximum_ripple_overlap"=>maximum(overlap)))
    # Recompute the same poloidal crossing with independent toroidal
    # step sizes. Include the discrepancy of the shifted-surface model
    # and a launch halfway between coils. These are finite-support bounds
    # for the prescribed winding and current, not an experimental fit.
    coarse=last(traced).q
    fine,medium,other=results[1].q,results[2].q,results[3].q
    gap=abs(medium-fine)
    spread=abs(coarse-medium)
    # Bound the remaining tail conditional on at least first order decay.
    # Never assign a narrow bound to oscillating or unresolved traces.
    numerical=gap<=spread/2+64eps(fine) ? gap+64eps(fine) : Inf
    lower=min(coarse,medium,fine,other,profile.q95)-numerical
    upper=max(coarse,medium,fine,other,profile.q95)+numerical
    if isfinite(numerical)
        diag["edge_pitch_lower"]=max(0.,prevfloat(lower))
        diag["edge_pitch_upper"]=nextfloat(upper)
    end
    coarse,diag
end

function toroidal_ripple_overlap(q,shear,ripple,radii,field,major,winding_count)
    rho=sqrt(2*(4.0015*SI_ATOMIC_MASS_KG)*DT_ALPHA_ENERGY_J)/(2*_LAW_PARTICLE_E_CHARGE_C*field)
    # Goldston–White–Boozer overlap uses the magnitude of the pitch.
    ripple.*rho.*abs.(shear.*q./radii).*(winding_count*π.*abs.(q).*major./radii).^1.5
end

function toroidal_vacuum_diagnostics(a;residual_trial)
    pressure,radii,field,major,count,q95,q,connection,ripple,curvature,mirror=a
    residual_trial && return q95,Dict{String,Any}()
    diagnostics=Dict{String,Any}("q_profile"=>q,"iota_profile"=>inv.(q),"connection_length_m"=>connection,
        "field_ripple"=>ripple,"mirror_ratio"=>mirror,"average_curvature_m_inv"=>curvature)
    if length(radii)==1
        # The traced transform exists on this surface. A cell-centre gradient
        # of pressure or pitch is underdetermined on a one-shell partition.
        diagnostics["radial_stability_status"]="unresolved_single_shell"
    else
        shear=radii.*radial_profile_derivative(q,radii)./q
        alpha=-2LAW_EM_MU0 .* q.^2 .* major .* radial_profile_derivative(pressure,radii) ./ field^2
        overlap=toroidal_ripple_overlap(q,shear,ripple,radii,field,major,count)
        merge!(diagnostics,Dict("magnetic_shear"=>shear,"ballooning_alpha"=>alpha,
            "ballooning_energy"=>minimum(ballooning_energy.(shear,alpha)),"maximum_ripple_overlap"=>maximum(overlap)))
    end
    q95,diagnostics
end

function decode_toroidal_coils(vertices,counts,currents,cores)
    coils=CurveCoil[]
    start=1
    for (n,I,a) in zip(counts,currents,cores)
        stop=start+3Int(n)-1
        push!(coils,CurveCoil(reshape(vertices[start:stop],3,:);current_A=I,radius_m=a))
        start=stop+1
    end
    start==length(vertices)+1 && length(coils)==length(counts)==length(currents)==length(cores) ||
        throw(DimensionMismatch("invalid toroidal coil coordinates"))
    coils
end

# Structure-of-arrays storage is read-only across concurrent traces.
# Each integrator owns its scratch columns. The final sum follows wire
# order exactly, avoiding reassociation near magnetic nulls.
struct PackedWindingSegments
    data::Matrix{Float64}
end

function packed_winding_segments(segments)
    data=Matrix{Float64}(undef,length(segments),9)
    for (j,s) in pairs(segments)
        data[j,:].=(s.origin...,s.axis...,s.length_m,s.radius2,s.factor)
    end
    PackedWindingSegments(data)
end

function winding_sampler(w::PackedWindingSegments)
    a=w.data
    flux=Matrix{Float64}(undef,size(a,1),3)
    function sample(point)
        x,y,z=point
        @inbounds @simd for i in axes(a,1)
            rx,ry,rz=x-a[i,1],y-a[i,2],z-a[i,3]
            u,v,b=a[i,4],a[i,5],a[i,6]
            tx,ty,tz=v*rz-b*ry,b*rx-u*rz,u*ry-v*rx
            ell=a[i,7]
            t0=u*rx+v*ry+b*rz
            t1=t0-ell
            rho2=tx^2+ty^2+tz^2+a[i,8]
            r0,r1=sqrt(t0^2+rho2),sqrt(t1^2+rho2)
            gain=a[i,9]*_coil_segment_curl(t0,t1,rho2,r0,r1,ell)
            flux[i,1]=gain*tx
            flux[i,2]=gain*ty
            flux[i,3]=gain*tz
        end
        bx=by=bz=0.
        @inbounds for i in axes(a,1)
            bx+=flux[i,1];by+=flux[i,2];bz+=flux[i,3]
        end
        [bx,by,bz]
    end
end
winding_sampler(segments)=point->coil_point_magnetic_field(segments,point)

function toroidal_midplane_ripple(coils,major_radius;segments=prepare_coil_point_field(coils),field_at=winding_sampler(segments))
    samples=range(0,2π;length=max(65,8length(coils)+1))[1:end-1]
    magnitude=[norm(field_at((major_radius*cos(φ),major_radius*sin(φ),0.0))) for φ in samples]
    lo,hi=extrema(magnitude)
    lo>0 || throw(DomainError(lo,"toroidal winding produces a field null"))
    (hi-lo)/(hi+lo)
end

# Vacuum integration uses the toroidal angle as the independent variable.
# The periodic axis and the shell lines use the same Biot–Savart field and step.
vacuum_line_field(segments,point)=coil_point_magnetic_field(segments,point)
vacuum_line_field(field::Function,point)=field(point)

function vacuum_toroidal_step(segments,RZ,φ,h)
    function direction(p,angle)
        R,Z=p
        R>0 || throw(DomainError(p,"toroidal field line reaches the bore"))
        sinφ,cosφ=sincos(angle)
        B=vacuum_line_field(segments,(R*cosφ,R*sinφ,Z))
        Bφ=-sinφ*B[1]+cosφ*B[2]
        abs(Bφ)>1e-8 || throw(DomainError(Bφ,"toroidal field line has a turning point"))
        BR=cosφ*B[1]+sinφ*B[2]
        magnitude=norm(B)
        speed=R*magnitude/abs(Bφ)
        (;slope=(R*BR/Bφ,R*B[3]/Bφ),speed,B=magnitude,unit=(sign(Bφ)/magnitude).*B)
    end
    shift(p,a,x)=(p[1]+a*x[1],p[2]+a*x[2])
    a=direction(RZ,φ)
    b=direction(shift(RZ,h/2,a.slope),φ+h/2)
    c=direction(shift(RZ,h/2,b.slope),φ+h/2)
    d=direction(shift(RZ,h,c.slope),φ+h)
    next=ntuple(i->RZ[i]+h*(a.slope[i]+2b.slope[i]+2c.slope[i]+d.slope[i])/6,2)
    ds=h*(a.speed+2b.speed+2c.speed+d.speed)/6
    angle=φ+h/2
    bend=(d.unit[1]-a.unit[1])*cos(angle)+(d.unit[2]-a.unit[2])*sin(angle)
    (;next,ds,bend,field=a.B)
end

# The clearance callback returns a signed lower bound on the distance to the
# absorbing surface. Shorten steps near it to resolve the first contact.
function trace_vacuum_wall_line(field,clearance,point,φ,h,max_length;closed=false)
    margin=clearance(point,φ)
    margin>0 || throw(DomainError(margin,"vacuum field line launches on or beyond the physical wall"))
    length_m=0.0
    minimum_clearance=margin
    angle_left=20π
    increment=h
    contact_tolerance_m=1e-5
    while length_m<max_length && angle_left>8eps(20π)
        increment=sign(h)*min(abs(increment),angle_left)
        step=vacuum_toroidal_step(field,point,φ,increment)
        arc=abs(step.ds)
        next_angle=mod2pi(φ+increment)
        next_margin=clearance(step.next,next_angle)
        if next_margin<=0
            closed && throw(DomainError(next_margin,"vacuum closed-core field line touches the physical wall"))
            # Keep the bracket inside one accepted angular resolution. The
            # step starts at the last point with a positive wall clearance.
            lo,hi=0.0,1.0
            contact_arc=arc
            strike=step.next
            while (hi-lo)*arc>contact_tolerance_m
                mid=(lo+hi)/2
                partial=vacuum_toroidal_step(field,point,φ,mid*increment)
                if clearance(partial.next,mod2pi(φ+mid*increment))>0
                    lo=mid
                else
                    hi=mid
                    contact_arc=abs(partial.ds)
                    strike=partial.next
                end
            end
            R,Z=strike
            s,c=sincos(φ+hi*increment)
            strike_field=norm(vacuum_line_field(field,(R*c,R*s,Z)))
            isfinite(strike_field) && strike_field>0 ||
                throw(DomainError(strike_field,"vacuum strike point has no resolved magnetic field"))
            return (;length_m=length_m+contact_arc,hit=length_m+contact_arc<=max_length,
                minimum_clearance,strike_field)
        elseif margin+next_margin>1.01arc
            length_m+arc<=max_length || break
            minimum_clearance=min(minimum_clearance,(margin+next_margin-1.01arc)/2)
            length_m+=arc
            angle_left-=abs(increment)
            point,φ,margin=step.next,next_angle,next_margin
            increment=h
            continue
        elseif arc<=contact_tolerance_m
            throw(DomainError(next_margin,"vacuum field line has unresolved grazing contact with the physical wall"))
        end
        increment/=2
    end
    (;length_m,hit=false,minimum_clearance)
end

function vacuum_flux_section(field,clearance,launches,h,max_length)
    area=parallel_target_area=weighted_length=0.0
    lengths=Float64[]
    for (point,φ,patch_area) in launches
        clearance(point,φ)>0 || continue
        forward=trace_vacuum_wall_line(field,clearance,point,φ,h,max_length)
        backward=trace_vacuum_wall_line(field,clearance,point,φ,-h,max_length)
        forward.hit && backward.hit || continue
        R,Z=point
        s,c=sincos(φ)
        B=vacuum_line_field(field,(R*c,R*s,Z))
        # The launch plane tiles a fixed toroidal cross-section once.
        # Flux through each tile is |Bφ| dS. Its upstream area normal to
        # the field is dΦ/|B_up|, independent of the target inclination.
        flux=patch_area*abs(-s*B[1]+c*B[2])
        tube_area=flux/norm(B)
        target_tube_area=flux*(inv(forward.strike_field)+inv(backward.strike_field))/2
        length_m=(forward.length_m+backward.length_m)/2
        area+=tube_area
        parallel_target_area+=target_tube_area
        weighted_length+=tube_area*length_m
        push!(lengths,length_m)
    end
    (;area,parallel_target_area,weighted_length,lengths)
end

"""Effective one-leg connection length and flux-normal upstream area of wall-connected tubes."""
function trace_vacuum_open_connection(field,clearance,sections;step_rad,max_length_m,reference_sections=())
    isfinite(step_rad) && 0<step_rad<π && isfinite(max_length_m) && max_length_m>0 ||
        throw(ArgumentError("vacuum trace needs positive finite integration bounds"))
    rows=[vacuum_flux_section(field,clearance,section,step_rad,max_length_m) for section in sections]
    area=sum(row->row.area,rows)/length(rows)
    area>0 || throw(DomainError(area,"vacuum SOL has no field line connected to the physical wall in both directions"))
    length_m=sum(row->row.weighted_length,rows)/(area*length(rows))
    sampled_lengths=reduce(vcat,getproperty.(rows,:lengths))
    reference=[vacuum_flux_section(field,clearance,section,step_rad,max_length_m) for section in reference_sections]
    sampled_rows=[rows;reference]
    parallel_target_area=sum(row->row.parallel_target_area,rows)/length(rows)
    (;area,length_m,parallel_target_area,
        length_range=extrema(t for row in sampled_rows for t in row.lengths),
        area_range=extrema(row.area for row in sampled_rows),
        target_area_range=extrema(row.parallel_target_area for row in sampled_rows),
        connected_count=length(sampled_lengths),
        launch_count=sum(length,sections))
end

function trace_vacuum_toroidal_axis(segments,major,minor;steps,initial=(major,0.0),search_radius=minor)
    h=2π/steps
    function orbit(start;record=false)
        point=start
        path=Tuple{Float64,Float64}[]
        for k in 0:steps-1
            record && push!(path,point)
            point=vacuum_toroidal_step(segments,point,k*h,h).next
            hypot(point[1]-major,point[2])<max(3minor,major/4) ||
                throw(DomainError(point,"toroidal axis search leaves the represented region"))
        end
        record ? path : collect(point).-collect(start)
    end
    length(initial)==2 && all(isfinite,initial) && first(initial)>0 &&
        hypot(first(initial)-major,last(initial))<max(3minor,major/4) ||
        throw(ArgumentError("vacuum axis seed must be within the represented toroidal region"))
    x=(Float64(first(initial)),Float64(last(initial)))
    hdiff=1e-5minor
    for _ in 1:12
        residual=orbit(x)
        if norm(residual)<1e-8minor
            return orbit(x;record=true)
        end
        jac=hcat((orbit((x[1]+hdiff,x[2]))-residual)/hdiff,
            (orbit((x[1],x[2]+hdiff))-residual)/hdiff)
        abs(det(jac))>1e-12 || throw(DomainError(residual,"vacuum winding has no isolated periodic axis"))
        δ=jac\residual
        norm(δ)<=search_radius || throw(DomainError(δ,"vacuum magnetic axis is outside the supplied search region"))
        x=(x[1]-δ[1],x[2]-δ[2])
    end
    throw(DomainError(x,"vacuum winding has no converged periodic axis"))
end

function inside_poloidal_section(point,section)
    R,Z=point
    inside=false
    previous=last(section)
    for current in section
        if (previous[2]>Z)!=(current[2]>Z)
            crossing=previous[1]+(Z-previous[2])*(current[1]-previous[1])/(current[2]-previous[2])
            inside=xor(inside,R<crossing)
        end
        previous=current
    end
    inside
end

function trace_vacuum_toroidal_surface(r,axis,elongation,minor,launch_angle;segments,launch=nothing,sections=nothing)
    steps=length(axis)
    h=2π/steps
    isfinite(launch_angle) || throw(ArgumentError("invalid vacuum trace launch angle"))
    point=launch===nothing ? (axis[1][1]+r*cos(launch_angle),axis[1][2]+elongation*r*sin(launch_angle)) : launch
    angle(offset)=atan(offset[2]/elongation,offset[1])
    sections===nothing || (length(sections)==steps && inside_poloidal_section(point,first(sections))) ||
        throw(DomainError(point,"field line launch is outside the declared flux surface"))
    previous=launch===nothing ? launch_angle : angle((point[1]-axis[1][1],point[2]-axis[1][2]))
    rotation=length_m=bend=0.0
    lo,hi=Inf,0.0
    connection=NaN
    for k in 0:10steps-1
        step=vacuum_toroidal_step(segments,point,mod(k,steps)*h,h)
        point=step.next
        section_index=mod1(k+2,steps)
        centre=axis[section_index]
        dr,dz=point[1]-centre[1],point[2]-centre[2]
        contained=sections===nothing ? hypot(dr,dz/elongation)<1.2minor : inside_poloidal_section(point,sections[section_index])
        contained ||
            throw(DomainError(point,"field line leaves the represented nested toroidal region"))
        next=angle((dr,dz))
        advance=atan(sin(next-previous),cos(next-previous))
        sum_angle=rotation+advance
        if isnan(connection) && abs(sum_angle)>=π
            connection=length_m+(copysign(π,sum_angle)-rotation)/advance*step.ds
        end
        rotation=sum_angle
        previous=next
        length_m+=step.ds
        bend+=step.bend
        lo=min(lo,step.field)
        hi=max(hi,step.field)
    end
    abs(rotation)>=2π && isfinite(connection) ||
        throw(DomainError(rotation,"field line does not complete a poloidal transit within ten toroidal turns"))
    (;q=20π/rotation,connection_length=connection,ripple=(hi-lo)/(hi+lo),mirror_ratio=hi/lo,
        curvature=bend,average_curvature=bend/length_m)
end

function trace_toroidal_surface(coils,r,axis_R,elongation,poloidal_field,minor;
        segments=prepare_coil_point_field(coils),axis=nothing,launch_angle=0.0,refinement=1,toroidal_phase=0.)
    if iszero(poloidal_field)
        steps=max(192,24length(coils))
        path=axis===nothing ? trace_vacuum_toroidal_axis(segments,axis_R,minor;steps) : axis
        return trace_vacuum_toroidal_surface(r,path,elongation,minor,launch_angle;segments)
    end
    refinement isa Integer && refinement>=1 && isfinite(toroidal_phase) ||
        throw(ArgumentError("invalid trace refinement or launch phase"))
    point=[(axis_R+r)*cos(toroidal_phase),(axis_R+r)*sin(toroidal_phase),0.0]
    field_at=winding_sampler(segments)
    ripple=toroidal_midplane_ripple(coils,axis_R+r;segments,field_at)
    function line_vector(x)
        R=hypot(x[1],x[2])
        R>0 || throw(DomainError(x,"toroidal field line reaches the bore"))
        e_R=[x[1]/R,x[2]/R,0.0]
        e_φ=[-x[2]/R,x[1]/R,0.0]
        vacuum=field_at(x)
        bφ=dot(vacuum,e_φ)
        abs(bφ)>1e-8 || throw(DomainError(bφ,"toroidal field line has a turning point"))
        θ=atan(x[3]/elongation,R-axis_R)
        tangent=-sin(θ)*e_R+[0.0,0.0,elongation*cos(θ)]
        total=vacuum+(sign(bφ)*poloidal_field/norm(tangent))*tangent
        (;derivative=R*total/bφ,θ,B=norm(total),unit=total/norm(total),e_R)
    end
    slices=refinement*max(64,6length(coils))
    dφ=2π/slices
    previous=line_vector(point)
    θsum=0.0
    length_m=0.0
    connection=NaN
    bend=0.0
    min_B=max_B=previous.B
    for i in 1:10slices
        mid=line_vector(point+(dφ/2)*previous.derivative)
        point+=dφ*mid.derivative
        next=line_vector(point)
        δθ=atan(sin(next.θ-previous.θ),cos(next.θ-previous.θ))
        dl=dφ*norm(mid.derivative)
        R=hypot(point[1],point[2])
        hypot(R-axis_R,point[3]/elongation)<1.2minor ||
            throw(DomainError(point,"field line leaves the represented nested toroidal region"))
        bend+=dot(next.unit-previous.unit,mid.e_R)
        if isnan(connection) && θsum+δθ>=π
            connection=length_m+(π-θsum)/δθ*dl
        end
        if θsum+δθ>=2π
            return (;q=(i-1+(2π-θsum)/δθ)*dφ/(2π),connection_length=connection,
                ripple,mirror_ratio=max_B/min_B,curvature=bend,average_curvature=bend/(length_m+dl))
        end
        min_B=min(min_B,next.B)
        max_B=max(max_B,next.B)
        length_m+=dl
        θsum+=δθ
        previous=next
    end
    throw(DomainError(θsum,"field line does not complete a poloidal transit within ten toroidal turns"))
end

function _critical_gradient_diffusivity(te,ti,ne,ni,mi,z,B,gyrobohm,shear,r,q,p,major,critical,stiffness,width,beta_weight)
    0<critical && stiffness>0 && width>0 && beta_weight>=0 && major>last(r) &&
        all(>(0),q) && all(>(0),B) || throw(DomainError(critical,"invalid critical-gradient closure parameters"))
    kb,e,eps0=_LAW_PARTICLE_KB_J_K,_LAW_PARTICLE_E_CHARGE_C,_LAW_PARTICLE_EPS0_F_M
    positive(x)=x<=0 ? 0.0 : x<width ? x^2/(2width) : x-width/2
    # ln(T) is even on the axis of the prescribed shell foliation.
    dlogT=-2 .* r .* radial_profile_derivative(log.(ti),r.^2)
    s_over_q=r.*radial_profile_derivative(q,r)./q.^2
    broadcast(te,ti,ne,ni,B,gyrobohm,shear,r,q,p,dlogT,s_over_q) do Te,Ti,ne_i,ni_i,field,gb,ω,ρ,safety,pressure,gradient,σ
        epsilon=ρ/major
        speed=sqrt(kb*Ti/mi)
        gyro=z*e*field/mi
        log_lambda=_plasma_coulomb_log(Te,Ti,ne_i,mi,z).log_lambda
        collision=ni_i*(z*e)^4*log_lambda/(12π^(3/2)*eps0^2*sqrt(mi)*(kb*Ti)^(3/2))
        classical=speed^2*collision/(gyro^2+collision^2)
        collisionality=collision*safety*major/(speed*epsilon^1.5)
        neoclassical=classical*(1+safety^2/(epsilon^1.5*(1+collisionality)))
        beta=2LAW_EM_MU0*pressure/field^2
        # The three sensitivities are declared with the fit. The square-root
        # scaling follows the acoustic/ion speed ratio used in the ITG drive.
        threshold=critical*sqrt((1+Te/Ti)/2)*hypot(1.0,σ)*(1+beta_weight*beta)
        decorrelation=sqrt(kb*(Te+Ti)/mi)/major
        neoclassical+gb*(1+stiffness*positive(major*gradient-threshold))/(1+(ω/decorrelation)^2)
    end
end

"""Local 1/ν electron diffusion on an externally resolved effective-ripple profile."""
function neoclassical_electron_diffusivity(Te,ne,zeff,B,ripple,L,Er,minor,major,log_Λ)
    all(isfinite,(Te,ne,zeff,B,ripple,L,Er,minor,major,log_Λ)) &&
        min(Te,ne,zeff,B,L,minor,major)>0 && 0<=ripple<=1 && log_Λ>=5 ||
        throw(DomainError(ripple,"invalid 1/nu electron transport inputs"))
    temperature_eV=SI_BOLTZMANN_J_K*Te/SI_ELEMENTARY_CHARGE_C
    v=sqrt(2SI_BOLTZMANN_J_K*Te/SI_ELECTRON_MASS_KG)
    ρ=v*SI_ELECTRON_MASS_KG/(SI_ELEMENTARY_CHARGE_C*B)
    ν=2.91e-12*ne*zeff*log_Λ/temperature_eV^1.5
    precession=abs(Er)/(minor*B)
    ν*L/v<=0.1 && precession<=0.1ν && ripple*v*ρ/(major*ν)<=0.1minor ||
        throw(DomainError(ν,"orbit, bounce or electric-precession ordering leaves the 1/nu support"))
    (sqrt(8)/(9π^1.5))*ripple^1.5*(v*ρ/major)^2/ν
end

function sudo_density_ratio(n,absorbed,B,a,R)
    all(isfinite,(n,absorbed,B,a,R)) && min(absorbed,B,a,R)>0 && n>=0 ||
        throw(DomainError(absorbed,"Sudo scaling requires absorbed power and positive geometry"))
    n/(0.25e20*sqrt((absorbed/1e6)*B/(a^2*R)))
end

function local_mercier_minimum(pressure,radius,base,linear,quadratic,gradient_min,gradient_max)
    gradient=radial_profile_derivative(pressure,radius)
    all(gradient_min .<= gradient .<= gradient_max) ||
        throw(DomainError(gradient,"pressure gradients leave the finite-beta Mercier reference support"))
    minimum(base.+linear.*gradient.+quadratic.*gradient.^2)
end
