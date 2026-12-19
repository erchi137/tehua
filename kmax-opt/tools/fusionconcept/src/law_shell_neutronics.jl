function toroidal_quadrature(major,elongation,triangularity,radius,npol,nphi;azimuth_offset=0.5,poloidal_offset=0.5)
    δ=asin(triangularity)
    dθ,dφ=2π/npol,2π/nphi
    [begin
        θ=(i-poloidal_offset)*dθ
        φ=(j-azimuth_offset)*dφ
        angle=θ+δ*sin(θ)
        R=major+radius*cos(angle)
        dR=-radius*sin(angle)*(1+δ*cos(θ))
        Z=elongation*radius*sin(θ)
        dZ=elongation*radius*cos(θ)
        n=hypot(dR,dZ)
        x=(R*cos(φ),R*sin(φ),Z)
        normal=(dZ*cos(φ),dZ*sin(φ),-dR)./n
        area=n*R*dθ*dφ
        volume_weight=abs(cos(angle)*dZ-elongation*sin(θ)*dR)*R*dθ*dφ
        (;x,normal,area,volume_weight,θ,φ)
    end for i in 1:npol for j in 1:nphi]
end

function toroidal_contains(x,major,radius,elongation,triangularity)
    z=x[3]/(elongation*radius)
    abs(z)<1 || return false
    θ=asin(z)
    R=hypot(x[1],x[2])
    δ=asin(triangularity)
    major-radius*cos(θ-δ*z)<R<major+radius*cos(θ+δ*z)
end

# Midpoint panels in azimuth and z on the barrel, and in azimuth and R²
# on both caps. Split the cap quadrature at the physical exhaust aperture.
function cylindrical_quadrature(radius,half_length,nz,nphi;aperture=nothing)
    dφ=2π/nphi
    edges=range(-half_length,half_length;length=nz+1)
    barrel=[begin
        φ=(j-0.5)*dφ
        normal=(cos(φ),sin(φ),0.0)
        area=radius*(hi-lo)*dφ
        (;x=(radius*normal[1],radius*normal[2],(lo+hi)/2),normal,area,
            volume_weight=area,θ=0.0,φ,open=false)
    end for (lo,hi) in zip(edges[1:end-1],edges[2:end]) for j in 1:nphi]
    aperture===nothing && return barrel
    radial_panels=max(2,nz÷2)
    caps=[begin
        φ=(j-0.5)*dφ
        r=sqrt(lo+(hi-lo)*(i-0.5)/radial_panels)
        (;x=(r*cos(φ),r*sin(φ),sign*half_length),normal=(0.0,0.0,sign),
            area=(hi-lo)*dφ/(2radial_panels),volume_weight=0.0,θ=0.0,φ,open)
    end for sign in (-1.0,1.0) for (lo,hi,open) in
        ((0.0,aperture^2,true),(aperture^2,radius^2,false)) for i in 1:radial_panels for j in 1:nphi]
    [barrel;caps]
end

# Ray intersections are unioned within each winding tube. Adjacent
# segments overlap at joints, while distinct winding packs contribute
# separate optical depths along the same direction.
function winding_normal_depth(panel,coils)
    depth=0.0
    intervals=Tuple{Float64,Float64}[]
    direction=panel.normal
    for coil in coils
        empty!(intervals)
        v=coil.vertices_m
        radius2=coil.radius_m^2
        for i in axes(v,2)
            j=mod1(i+1,size(v,2))
            offset=(v[1,i],v[2,i],v[3,i]).-panel.x
            segment=(v[1,j]-v[1,i],v[2,j]-v[2,i],v[3,j]-v[3,i])
            axial=dot(segment,direction)
            center=dot(offset,direction)
            projected=segment.-axial.*direction
            transverse=offset.-center.*direction
            scale=dot(projected,projected)
            t=scale>0 ? clamp(-dot(transverse,projected)/scale,0.0,1.0) : 0.0
            sum(abs2,transverse.+t.*projected)<radius2 || continue
            # End spheres plus the finite cylindrical interior.
            for end_offset in (offset,offset.+segment)
                s=dot(end_offset,direction)
                half2=radius2-sum(abs2,end_offset.-s.*direction)
                half2>0 || continue
                half=sqrt(half2)
                s+half>0 && push!(intervals,(max(0.0,s-half),s+half))
            end
            length2=dot(segment,segment)
            length2>0 || continue
            along=dot(offset,segment)/length2
            slope=axial/length2
            radial=offset.-along.*segment
            ray=direction.-slope.*segment
            A=dot(ray,ray)
            B=dot(ray,radial)
            C=dot(radial,radial)-radius2
            radial_lo,radial_hi=if A>eps(Float64)
                discriminant=B^2-A*C
                discriminant>0 || continue
                root=sqrt(discriminant)
                ((B-root)/A,(B+root)/A)
            else
                C<0 || continue
                (-Inf,Inf)
            end
            axial_lo,axial_hi=if iszero(slope)
                0<=-along<=1 || continue
                (-Inf,Inf)
            else
                minmax(along/slope,(along+1)/slope)
            end
            lo=max(0.0,radial_lo,axial_lo)
            hi=min(radial_hi,axial_hi)
            hi>lo && push!(intervals,(lo,hi))
        end
        right=0.0
        for (lo,hi) in sort!(intervals)
            depth+=max(0.0,hi-max(right,lo))
            right=max(right,hi)
        end
    end
    depth
end

# Project a fixed set of real winding samples onto the enclosing wall for
# layer incidence. Receiver fluence uses the source-to-winding distance.
# Wall integration refinement does not change the receiver positions.
function winding_receivers(g,coils,radius;cap=nothing,aperture=nothing)
    receivers=NamedTuple{(:point,:x,:normal,:φ,:θ,:open,:volume,:tangent,:radius),
        Tuple{NTuple{3,Float64},NTuple{3,Float64},NTuple{3,Float64},Float64,Float64,Bool,
            Float64,NTuple{3,Float64},Float64}}[]
    for coil in coils
        v=coil.vertices_m
        segments=[ntuple(k->v[k,mod1(i+1,size(v,2))]-v[k,i],3) for i in axes(v,2)]
        lengths=norm.(segments)
        edges=round.(Int,range(0,size(v,2);length=min(16,size(v,2))+1))
        for (lo,hi) in zip(edges[1:end-1],edges[2:end])
            i=(lo+hi+1)÷2
            point=ntuple(k->v[k,i]+segments[i][k]/2,3)
            tangent=segments[i]./lengths[i]
            volume=π*coil.radius_m^2*sum(view(lengths,lo+1:hi))
            R=hypot(point[1],point[2])
            phi=atan(point[2],point[1])
            if cap===nothing
                major=g["major_radius_m"]
                k=g["elongation"]
                delta=asin(g["triangularity"])
                theta=atan(point[3]/k,R-major)
                angle=theta+delta*sin(theta)
                r=major+radius*cos(angle)
                wall=(r*cos(phi),r*sin(phi),k*radius*sin(theta))
                dr=-sin(angle)*(1+delta*cos(theta))
                dz=k*cos(theta)
                normal=(dz*cos(phi),dz*sin(phi),-dr)./hypot(dr,dz)
                open=false
            else
                theta=0.0
                barrel=radius/R
                end_cap=cap/abs(point[3])
                wall=point.*min(barrel,end_cap)
                normal=barrel<=end_cap ? (cos(phi),sin(phi),0.0) : (0.0,0.0,sign(point[3]))
                open=end_cap<barrel && hypot(wall[1],wall[2])<aperture
            end
            push!(receivers,(;point,x=wall,normal,φ=phi,θ=theta,open,volume,tangent,radius=coil.radius_m))
        end
    end
    receivers
end

function winding_receiver_weights!(result,receivers,wrapped,source,weights,stack_depth,removal,visible)
    absorbed=0.0
    for (j,panel) in enumerate(receivers), (origin,weight) in zip(source,weights)
        ray=panel.x.-origin.x
        μ=dot(ray,panel.normal)/norm(ray)
        μ>0 && visible(origin.x,ray) || continue
        transmission=wrapped[j] ? exp(-stack_depth/μ) : 1.0
        winding_ray=panel.point.-origin.x
        distance=norm(winding_ray)
        incident=weight*transmission/(4π*distance^2)
        result[j]+=incident
        # Cross-section-averaged chord of a circular tube along this ray.
        # Its optically thin limit is removal times the resolved volume.
        direction=winding_ray./distance
        transverse=norm(direction.-dot(direction,panel.tangent).*panel.tangent)
        if transverse>0
            depth=removal*π*panel.radius/(2transverse)
            absorbed+=incident*removal*panel.volume*(-expm1(-depth)/depth)
        end
    end
    absorbed
end

function wall_ray_integrals(panel,source,weights,wall_depth,blanket_depth,visible)
    flux=first=blanket=0.0
    for (origin,weight) in zip(source,weights)
        ray=panel.x.-origin.x
        distance=norm(ray)
        μ=dot(ray,panel.normal)/distance
        μ>0 || continue
        visible(origin.x,ray) || continue
        density=weight*μ/(4π*distance^2)
        flux+=density
        first+=density*(-expm1(-wall_depth/μ))
        blanket+=density*exp(-wall_depth/μ)*(-expm1(-blanket_depth/μ))
    end
    (;flux,first,blanket)
end

# Resolve the angular integrand on the clearance scale around each
# receiver. Toroidal symmetry lets all azimuths share this integral.
function graded_ray_angles(center,clearance,scale;half_panels=16)
    ratio=max(clearance/scale,eps(Float64))
    extent=asinh(π/ratio)
    h=extent/half_panels
    [(center+ratio*sinh((i+0.5)*h),ratio*cosh((i+0.5)*h)*h)
        for i in -half_panels:half_panels-1]
end

function toroidal_wall_source(g,wall_radius,panel,radii)
    major,k,δ=g["major_radius_m"],g["elongation"],asin(g["triangularity"])
    rays=[begin
        gap=wall_radius-r
        poloidal=graded_ray_angles(panel.θ,gap,r*max(k,1.0))
        azimuth=graded_ray_angles(panel.φ,gap,major+wall_radius)
        [(begin
            angle=θ+δ*sin(θ)
            R=major+r*cos(angle)
            dR=-r*sin(angle)*(1+δ*cos(θ))
            dZ=k*r*cos(θ)
            x=(R*cos(φ),R*sin(φ),k*r*sin(θ))
            jacobian=abs(cos(angle)*dZ-k*sin(θ)*dR)*R/r
            (;x,weight=jacobian*wθ*wφ)
        end) for (θ,wθ) in poloidal for (φ,wφ) in azimuth]
    end for r in radii]
    source=reduce(vcat,rays)
    weights=getproperty.(source,:weight)
    weights./=sum(weights)
    source,weights
end

function cylindrical_wall_source(half_length,panel,radii)
    z0=clamp(panel.x[3],-half_length,half_length)
    receiver_radius=hypot(panel.x[1],panel.x[2])
    rays=[begin
        gap=hypot(receiver_radius-r,panel.x[3]-z0)
        azimuth=graded_ray_angles(panel.φ,gap,max(r,receiver_radius))
        axial=[(z0+sign*gap*sinh((i-0.5)*h),gap*cosh((i-0.5)*h)*h)
            for (sign,limit) in ((-1.0,-half_length),(1.0,half_length)) if limit!=z0
            for h in (asinh(abs(limit-z0)/gap)/16,) for i in 1:16]
        [(;x=(r*cos(φ),r*sin(φ),z),weight=wφ*wz) for (φ,wφ) in azimuth for (z,wz) in axial]
    end for r in radii]
    source=reduce(vcat,rays)
    weights=getproperty.(source,:weight)
    weights./=sum(weights)
    source,weights
end

function mapped_neutron_geometry_digest(g,surfaces,edges)
    if surfaces===nothing
        shape=Dict(k=>g[k] for k in ("metric","radius_m","length_m","major_radius_m","elongation",
            "triangularity","first_wall_radius_m") if haskey(g,k))
        openings=Dict(k=>g["neutron_transport"][k] for k in ("end_aperture_radius_m","apertures")
            if haskey(get(g,"neutron_transport",Dict()),k))
        return discovery_contract_digest(Dict("shell_edges_m"=>Float64.(edges),"shape"=>shape,
            "openings"=>openings,"winding"=>winding_geometry_identity(canonical_winding.(shell_curve_coils(g))),
            "radial_build"=>g["radial_build"],"winding_material"=>g["magnet_engineering"]["material"],
            "winding_composition"=>Dict(k=>g["magnet_engineering"][k]
                for k in ("copper_fraction","superconducting_fraction","winding_pack_radius_m") if haskey(g["magnet_engineering"],k))))
    end
    discovery_contract_digest(Dict("shell_edges_m"=>Float64.(edges),
        "flux_radii_m"=>surfaces.radii_m,"poloidal_modes"=>surfaces.poloidal_modes,
        "toroidal_modes"=>surfaces.toroidal_modes,
        "radial_coefficients_m"=>collect.(eachcol(surfaces.radial_coefficients_m)),
        "vertical_coefficients_m"=>collect.(eachcol(surfaces.vertical_coefficients_m)),
        "winding"=>g["toroidal_equilibrium"]["vacuum_flux_surfaces"]["winding_fingerprint"],
        "radial_build"=>g["radial_build"],"winding_material"=>g["magnet_engineering"]["material"],
        "winding_composition"=>Dict(k=>g["magnet_engineering"][k]
            for k in ("copper_fraction","superconducting_fraction","winding_pack_radius_m") if haskey(g["magnet_engineering"],k))))
end

# Reconstruct the admitted response from individual analog histories grouped by
# source. A conserved total across coolants and breeder regions is insufficient.
function neutron_origin_columns(data,mesh,n)
    require(x)=x===true || throw(ArgumentError("inconsistent analog tritium provenance"))
    number(x)=x isa Real && !(x isa Bool) && isfinite(x) && x>=0
    index(x)=x isa Integer && !(x isa Bool) && x>=1
    same(x,y)=number(x) && number(y) && isapprox(x,y;rtol=1e-12,atol=0)
    require(mesh isa String && occursin(r"^[a-f0-9]{64}$",mesh))
    require(data isa AbstractVector && !isempty(data))
    ids=Dict{Int,Any}()
    layout=nothing
    for q in data
        require(q isa AbstractDict && get(q,"geometry_sha256",nothing)==mesh &&
            get(q,"order",nothing)==["lithium","other","unresolved"] &&
            all(k->index(get(q,k,nothing)),("source_shell","source_group","histories")) &&
            q["source_shell"]<=n && q["histories"]>=2 &&
            all(k->number(get(q,k,nothing)) && q[k]>0,("source_rate_s","source_energy_eV")))
        id=get(q,"seed",nothing)
        require(id isa Integer && !(id isa Bool) && id>=0 && !haskey(ids,id))
        ids[id]=q
        rows=get(q,"rows",nothing)
        require(rows isa AbstractVector && !isempty(rows))
        h=q["histories"]
        # The sum and sum of squares of integer scores have equal parity.
        function moments(x,s)
            require(number(x) && number(s))
            a=x*h
            b=(s^2*(h-1)+x^2)*h
            require(isfinite(a) && isfinite(b) && abs(a-round(a))<=1e-11*max(1,a) &&
                abs(b-round(b))<=1e-11*max(1,b) && round(a)<=round(b)<=round(a)^2 &&
                isinteger((round(b)-round(a))/2))
        end
        labels=map(eachindex(rows)) do i
            r=rows[i]
            require(r isa AbstractDict && get(r,"region",0)==i &&
                all(k->get(r,k,nothing) isa String && !isempty(r[k]),("name","material","role")))
            errors=get(r,"standard_errors",nothing)
            require(errors isa AbstractVector && length(errors)==3)
            for (j,key) in enumerate(q["order"])
                moments(get(r,key,nothing),errors[j])
            end
            (r["name"],r["material"],r["role"])
        end
        layout===nothing ? (layout=labels) : require(labels==layout)
        for key in q["order"]
            require(same(get(q,key,nothing),sum(r[key] for r in rows)))
        end
        selected=filter(r->r["role"]=="blanket",rows)
        require(same(get(q,"blanket_lithium",nothing),sum((r["lithium"] for r in selected);init=0.)) &&
            same(get(q,"outside_lithium",nothing),sum((r["lithium"] for r in rows if r["role"]!="blanket");init=0.)))
        moments(q["blanket_lithium"],get(q,"blanket_standard_error",nothing))
        length(selected)==1 && require(same(q["blanket_standard_error"],only(selected)["standard_errors"][1]))
    end
    columns=map(1:n) do shell
        group=filter(q->q["source_shell"]==shell,data)
        require(!isempty(group))
        rate=sum(q["source_rate_s"] for q in group)
        avg(k)=sum(q["source_rate_s"]*q[k] for q in group)/rate
        (;rate,energy=avg("source_energy_eV"),fuel=avg("blanket_lithium"),outside=avg("outside_lithium"),
            total=avg("lithium")+avg("other"),unresolved=avg("unresolved"),
            error=sqrt(sum((q["source_rate_s"]*q["blanket_standard_error"])^2 for q in group))/rate)
    end
    (;ids,columns,layout)
end

neutron_origin_digest(data)=discovery_contract_digest(Dict("tritium_origins"=>data))

"""Audit signed, non-fusion reaction energy and particle yields of a mapped response.

The evaluated-data hashes bind provenance; they do not replace nuclear-data
processing or transport validation. Event counts and exit tallies must come
from the same histories. Incoming neutrons, residual nuclei and all charged
products are explicit so a large breeding yield cannot bypass stoichiometry.
"""
function mapped_neutron_reaction_evidence(row,n,birth_energy_eV)
    number(x)=x isa Real && !(x isa Bool) && isfinite(x)
    function vector(key;nonnegative=true)
        v=get(row,key,nothing)
        v isa AbstractVector && length(v)==n &&
            all(x->number(x) && (!nonnegative || x>=0),v) ||
            throw(ArgumentError("invalid coupled neutron $key"))
        Float64.(v)
    end
    release=vector("nuclear_mass_release_eV_per_source";nonnegative=false)
    escaped=vector("escaped_neutrons_per_source")
    events=get(row,"nuclear_reactions",nothing)
    events isa AbstractVector && all(r->r isa AbstractDict,events) ||
        throw(ArgumentError("coupled neutron transport needs explicit nuclear reactions"))
    energy=zeros(n);neutrons=ones(n);tritons=zeros(n);lithium=zeros(n);unresolved=zeros(n);ids=Set{String}()
    lower=zeros(n);upper=zeros(n);aggregate_present=false;bounded_present=false
    for reaction in events
        id=get(reaction,"id",nothing);source=get(reaction,"source",nothing)
        digest=get(reaction,"evaluation_sha256",nothing)
        id isa AbstractString && !isempty(id) && id ∉ ids &&
            source isa AbstractString && (startswith(source,"https://") || startswith(source,"doi:")) &&
            digest isa AbstractString && occursin(r"^[0-9a-f]{64}$",digest) ||
            throw(ArgumentError("reaction evidence needs unique IDs, sources and evaluated-data SHA-256"))
        push!(ids,String(id))
        q=get(reaction,"Q_eV",nothing);count=get(reaction,"events_per_source",nothing)
        number(q) && count isa AbstractVector && length(count)==n && all(x->number(x)&&x>=0,count) ||
            throw(ArgumentError("invalid nuclear reaction energy or event counts"))
        target=get(reaction,"target",nothing);products=get(reaction,"products",nothing)
        basis=get(reaction,"product_basis","exclusive_event")
        basis in ("exclusive_event","evaluated_aggregate_expectation","bounded_inclusive_evaluation") || throw(ArgumentError("unknown nuclear product basis"))
        bounded=basis=="bounded_inclusive_evaluation"
        aggregate=basis!="exclusive_event"
        qlimits=aggregate ? get(reaction,"Q_interval_eV",nothing) : [q,q]
        qlimits isa AbstractVector && length(qlimits)==2 && all(number,qlimits) &&
            qlimits[1]<=q<=qlimits[2] && (!aggregate || qlimits[1]<qlimits[2]) ||
            throw(ArgumentError("aggregate Q requires independent evaluated bounds"))
        valid_nuclide(r)=r isa AbstractDict && all(k->haskey(r,k)&&number(r[k])&&isinteger(r[k]),
            ("nucleon_number","charge_number")) && r["nucleon_number"]>=1 &&
            0<=r["charge_number"]<=r["nucleon_number"]
        if bounded
            get(row,"aggregate_MT5_basis",nothing)==basis && endswith(id,"_MT5") && valid_nuclide(target) &&
                50<=target["nucleon_number"]<=208 && products===nothing &&
                qlimits==[-15e6,10e6] && all(x->0<x<=-first(qlimits),birth_energy_eV isa Real ? (birth_energy_eV,) : birth_energy_eV) && q==sum(qlimits)/2 ||
                throw(ArgumentError("invalid bounded inclusive MT5 declaration"))
            # The reaction carries a mass-energy interval and the separately scored
            # analog neutron net. Its exclusive charged products remain unresolved.
            bounded_present=true;aggregate_present=true;unresolved .+= count
            energy.+=q.*count;lower.+=qlimits[1].*count;upper.+=qlimits[2].*count
            continue
        end
        valid_nuclide(target) && target["charge_number"]>0 && products isa AbstractVector &&
            !isempty(products) && all(r->valid_nuclide(r)&&number(get(r,"count",nothing))&&
                (aggregate||isinteger(r["count"]))&&r["count"]>0,products) ||
            throw(ArgumentError("incomplete target or nuclear products"))
        totals(k)=sum(p[k]*p["count"] for p in products)
        closed(a,b)=aggregate ? isapprox(a,b;rtol=1e-12,atol=0) : a==b
        closed(totals("nucleon_number"),target["nucleon_number"]+1) &&
            closed(totals("charge_number"),target["charge_number"]) ||
            throw(ArgumentError("neutron reaction does not conserve nucleons and charge"))
        multiplicity(a,z)=sum((p["count"] for p in products if
            p["nucleon_number"]==a&&p["charge_number"]==z);init=0.0)
        energy .+= q .* count
        lower .+= qlimits[1] .* count; upper .+= qlimits[2] .* count
        if aggregate
            aggregate_present=true
        else
            neutrons .+= (multiplicity(1,0)-1) .* count
            target["charge_number"]==3 && (lithium .+= multiplicity(3,1).*count)
        end
        tritons .+= (multiplicity(3,1)-(target["nucleon_number"]==3&&target["charge_number"]==1)) .* count
    end
    if aggregate_present
        neutron_basis=get(row,"aggregate_neutron_tally_basis",nothing)
        neutron_basis=="recorded analog MT5 births less MT5 absorptions" ||
            throw(ArgumentError("inclusive products need an explicit transported-neutron counter"))
        neutrons .+= vector("aggregate_analog_neutron_net_per_source";nonnegative=false)
    end
    energy_defect=maximum(abs.(energy.-release)./max.(birth_energy_eV,abs.(energy),abs.(release)))
    neutron_defect=maximum(abs.(neutrons.-escaped)./max.(1.0,abs.(neutrons),escaped))
    tbr=vector("tritons_per_source_neutron")
    tritium_defect=maximum(abs.(tritons.-tbr)./max.(1.0,abs.(tritons),tbr))
    all(x->isfinite(x)&&x<1e-12,(energy_defect,neutron_defect,tritium_defect)) ||
        throw(DomainError((energy_defect,neutron_defect,tritium_defect),"mapped nuclear reaction tallies do not close"))
    admitted=if haskey(row,"breeding_observable")
        row["breeding_observable"]=="blanket_lithium_tritons" ||
            throw(ArgumentError("unsupported neutron breeding partition"))
        fuel=vector("blanket_lithium_per_source")
        outside=vector("outside_lithium_per_source")
        all(isapprox.(fuel.+outside,lithium;rtol=1e-12,atol=0)) &&
            all(fuel .<= tbr.+1e-12.*abs.(tbr)) ||
            throw(ArgumentError("inconsistent lithium tritium reaction partition"))
        sigma=vector("blanket_lithium_standard_error")
        data=get(row,"tritium_origins",nothing)
        trace=neutron_origin_columns(data,get(row,"transport_mesh_sha256",nothing),n)
        energy=birth_energy_eV isa Real ? fill(birth_energy_eV,n) : birth_energy_eV
        get(row,"tritium_origins_sha256",nothing)==neutron_origin_digest(data) &&
            all(enumerate(trace.columns)) do (i,c)
                all(isapprox(x,y;rtol=1e-12,atol=0) for (x,y) in ((c.fuel,fuel[i]),(c.outside,outside[i]),
                    (c.total,tbr[i]),(c.unresolved,unresolved[i]),(c.error,sigma[i]),(c.energy,energy[i])))
            end || throw(ArgumentError("mapped breeding columns disagree with analog histories"))
        mult=get(row,"sampling_sigma_multiplier",nothing)
        number(mult) && mult>0 || throw(ArgumentError("invalid sampling multiplier"))
        span=maximum((mult*sigma[i]/fuel[i] for i in eachindex(fuel) if fuel[i]>0);init=0.)
        bounds=get(row,"breeding_relative_error",nothing)
        bounds isa AbstractVector && length(bounds)==2 && all(number,bounds) &&
            first(bounds)<=-min(span,1.) && last(bounds)>=span ||
            throw(ArgumentError("mapped uncertainty excludes blanket sampling error"))
        fuel
    else
        any(k->haskey(row,k),("tritium_origins","tritium_origins_sha256","blanket_lithium_per_source",
            "outside_lithium_per_source","blanket_lithium_standard_error")) &&
            throw(ArgumentError("missing neutron breeding observable"))
        tbr
    end
    initial_mass_energy=vector("initial_nuclear_mass_energy_J")
    all(i->release[i]<=0 || initial_mass_energy[i]>0,1:n) ||
        throw(ArgumentError("positive nuclear mass release needs a finite declared mass-energy inventory"))
    (;admitted_tritons=admitted,release_eV=release,initial_mass_energy_J=initial_mass_energy,
      energy_defect,neutron_defect,tritium_defect,channel_kind="non_fusion",
      aggregate_present,bounded_present,release_lower_eV=lower,release_upper_eV=upper)
end

"""Validate source columns independently of their rate-weighted mean."""
function neutron_column_energies(row,source,n,mean_eV)
    keys=("shell_neutron_energies_eV","shell_neutron_rates_s")
    spatial(x)=x!==nothing && any(k->haskey(x,k),keys)
    scalar=fill(Float64(mean_eV),n)
    !spatial(row) && !spatial(source) && return scalar
    source isa AbstractDict && spatial(source) && spatial(row) &&
        _neutron_source_energy_matches(get(source,"mean_neutron_energy_eV",nothing),mean_eV) ||
        throw(ArgumentError("missing independent shell source declaration"))
    function vector(record,key)
        v=get(record,key,nothing)
        v isa AbstractVector && length(v)==n && all(x->finite_concept_value(x)&&x>0,v) ||
            throw(ArgumentError("invalid shell neutron source column: "*key))
        Float64.(v)
    end
    energies,rates=map(k->vector(source,k),keys)
    total=get(source,"source_rate_s",nothing)
    finite_concept_value(total) && total>0 && isapprox(sum(rates),total;rtol=1e-12,atol=0.) &&
        _neutron_source_energy_matches(sum(energies.*rates)/total,mean_eV) &&
        all(_neutron_source_energy_matches.(energies,vector(row,first(keys)))) &&
        all(isapprox.(rates,vector(row,last(keys));rtol=1e-12,atol=0.)) ||
        throw(ArgumentError("shell rates or energies disagree with the measured burn"))
    energies
end

function mapped_shell_neutron_transport(g,geometry,magnet,surfaces,declaration;birth_energy_eV=BENCHMARK_DT_NEUTRON_EV)
    responses=get(declaration,"mapped_responses",[])
    responses isa AbstractVector && all(row->row isa AbstractDict,responses) ||
        throw(ArgumentError("mapped neutron responses must be a list of tables"))
    isempty(responses) && throw(DomainError(g["metric"],
        "mapped three-dimensional walls require geometry-resolved neutron transport"))
    digest=mapped_neutron_geometry_digest(g,surfaces,geometry.edges)
    legacy_single=length(responses)==1 && !haskey(only(responses),"geometry_sha256")
    matches=legacy_single ? responses : filter(row->get(row,"geometry_sha256",nothing)==digest,responses)
    length(matches)==1 || throw(DomainError(digest,"mapped neutron response must uniquely match the source grid and build"))
    row=only(matches)
    source=get(declaration,"source","")
    source isa AbstractString && (startswith(source,"https://") || startswith(source,"doi:")) &&
        _neutron_source_energy_matches(get(row,"source_neutron_energy_eV",nothing),birth_energy_eV) ||
        throw(ArgumentError("mapped neutron response needs a reference at the declared birth energy"))
    if haskey(declaration,"dt_finite_burn_source")
        get(row,"coupled_neutron_gamma",false)===true ||
            throw(ArgumentError("D-T burn-window source needs a coupled neutron response for the selected geometry"))
    end
    n=length(geometry.centers)
    column_eV=neutron_column_energies(row,get(declaration,"dt_finite_burn_source",nothing),n,birth_energy_eV)
    function coefficients(key;count=nothing)
        values=get(row,key,nothing)
        values isa AbstractVector && (count===nothing || length(values)==count) &&
            all(x->finite_concept_value(x) && x>=0,values) ||
            throw(ArgumentError("invalid mapped neutron $key"))
        Float64.(values)
    end
    function receiver_map(measure_key,key)
        measures=coefficients(measure_key)
        !isempty(measures) && all(>(0),measures) || throw(ArgumentError("mapped neutron receiver measures must be positive"))
        maps=get(row,key,nothing)
        valid_weights(v)=v isa AbstractVector && length(v)==n && all(x->finite_concept_value(x) && x>=0,v)
        maps isa AbstractVector && length(maps)==length(measures) && all(valid_weights,maps) ||
            throw(ArgumentError("mapped neutron receiver weights must cover every source shell"))
        measures,reduce(vcat,[permutedims(Float64.(v)) for v in maps])
    end
    coupled=get(row,"coupled_neutron_gamma",false)
    coupled isa Bool || throw(ArgumentError("coupled_neutron_gamma must be a Boolean opt-in"))
    area,wall_weights=receiver_map("wall_area_m2","wall_load_per_W_m2_inv")
    winding_volumes,fast_weights=receiver_map("winding_volume_m3",coupled ?
        "winding_fast_flux_per_source_m2" : "winding_fast_flux_per_W_m2_inv")
    winding_volume=sum(π*c.radius_m^2*l for (c,l) in zip(magnet.coils,magnet.loads.lengths))
    # A bin volume and the winding heat coefficient must refer to the same winding pack used by the ledger.
    removal=get(declaration,"winding_removal_m_inv",nothing)
    coupled || (finite_concept_value(removal) && removal>0) ||
        throw(ArgumentError("invalid winding neutron removal coefficient"))
    isapprox(sum(winding_volumes),winding_volume;rtol=1e-6,atol=0) ||
        throw(DomainError(winding_volumes,"mapped neutron winding tally does not cover the declared winding volume"))
    first_wall_heat=coefficients("first_wall_heat_fraction";count=n)
    breeder_heat=coefficients("blanket_heat_fraction";count=n)
    winding_heat=coefficients("winding_heat_fraction";count=n)
    tritium_yield=coefficients("tritons_per_source_neutron";count=n)
    if any(k->haskey(row,k),("breeding_observable","blanket_lithium_per_source",
            "outside_lithium_per_source","blanket_lithium_standard_error"))
        coupled && haskey(row,"breeding_observable") ||
            throw(ArgumentError("blanket tritium requires coupled reaction evidence"))
    end
    end_escape_fraction=coefficients("escape_fraction";count=n)
    incidence=vec(transpose(area)*wall_weights)
    extra=if coupled
        evidence=mapped_neutron_reaction_evidence(row,n,column_eV)
        tritium_yield=evidence.admitted_tritons
        get(row,"fast_neutron_threshold_eV",nothing)==1e5 ||
            throw(ArgumentError("fast-neutron fluence must use E > 0.1 MeV"))
        _,heat_per_source=receiver_map("winding_volume_m3","winding_heat_eV_per_source_m3")
        heat_weights=heat_per_source./transpose(column_eV)
        tracks=coefficients("winding_fast_track_length_m_per_source";count=n)
        relative(a,b)=maximum(abs.(a.-b)./max.(abs.(a),abs.(b),floatmin(Float64)))
        heat_integral=vec(transpose(winding_volumes)*heat_weights)
        fast_integral=vec(transpose(winding_volumes)*fast_weights)
        relative(heat_integral,winding_heat)<1e-12 ||
            throw(DomainError(winding_heat,"coupled winding heat volume integral disagrees"))
        relative(fast_integral,tracks)<1e-12 ||
            throw(DomainError(tracks,"coupled fast-neutron track-length volume integral disagrees"))
        source_escape=coefficients("source_unintercepted_fraction";count=n)
        all(>=(0),incidence) && maximum(abs.(incidence.+source_escape.-1))<1e-12 ||
            throw(DomainError(incidence,"primary neutron incidence does not account for the source"))
        photon_escape=coefficients("photon_escape_fraction";count=n)
        all(photon_escape.<=end_escape_fraction) || throw(DomainError(photon_escape,"photon escape exceeds total escape"))
        other=coefficients("other_heat_fraction";count=n)
        deposited=first_wall_heat.+breeder_heat.+winding_heat.+other
        available=1 .+evidence.release_eV./column_eV
        residual=maximum(abs.(deposited.+end_escape_fraction.-available)./max.(1.0,abs.(available),deposited))
        all(>=(0),available) && isfinite(residual) && residual<1e-12 ||
            throw(DomainError(residual,"coupled neutron-photon energy does not include the signed nuclear mass release"))
        (;coupled_neutron_gamma=true,winding_heat_weights=heat_weights,
          winding_fast_track_lengths=tracks,photon_escape_fraction=photon_escape,
          neutron_escape_fraction=end_escape_fraction.-photon_escape,
          nuclear_mass_release_fraction=evidence.release_eV./column_eV,
          initial_nuclear_mass_energy_J=evidence.initial_mass_energy_J,
          non_fusion_reaction_evidence=evidence,energy_balance_relative_defect=residual,
          other_heat_fraction=other)
    else
        all(isapprox.(vec(transpose(winding_volumes)*fast_weights).*removal,winding_heat;rtol=1e-6,atol=1e-12)) ||
            throw(DomainError(winding_heat,"mapped neutron winding heat disagrees with its local flux integral"))
        all(>(0),incidence) && all(isapprox.(incidence.+end_escape_fraction,1;rtol=1e-6,atol=0)) &&
            all(first_wall_heat.+breeder_heat.<=incidence) ||
            throw(DomainError(incidence,"mapped neutron wall incidence and escape do not account for emitted power"))
        all(tritium_yield.<=1.30) || throw(DomainError(tritium_yield,"mapped neutron breeding exceeds reduced model support"))
        (;)
    end
    uncovered_fraction=coupled ? extra.other_heat_fraction :
        1 .-first_wall_heat.-breeder_heat.-winding_heat.-end_escape_fraction
    all(>=(0),uncovered_fraction) || throw(DomainError(uncovered_fraction,"mapped neutron deposition exceeds emitted power"))
    function relative_error(table,key)
        bounds=get(table,key,nothing)
        bounds isa AbstractVector && length(bounds)==2 && all(finite_concept_value,bounds) &&
            -1<=first(bounds)<=0<=last(bounds) || throw(ArgumentError("invalid mapped neutron $key"))
        Tuple(bounds)
    end
    relative_error(declaration,"relative_error")
    breeding_error=relative_error(row,"breeding_relative_error")
    merge((;wall_area=sum(area),wall_weights,fast_weights,first_wall_heat,breeder_heat,winding_heat,tritium_yield,breeding_error,
        source_neutron_energy_eV=birth_energy_eV,source_shell_energies_eV=column_eV,
        end_escape_fraction,uncovered_fraction,winding_volume),extra)
end

_neutron_source_energy_matches(a,b) = finite_concept_value(a) && finite_concept_value(b) &&
    isapprox(Float64(a),Float64(b);rtol=1e-12,atol=1e-6)

function shell_neutron_transport(g,geometry,magnet;birth_energy_eV=BENCHMARK_DT_NEUTRON_EV)
    declaration=get(g,"neutron_transport",nothing)
    declaration===nothing && return nothing
    magnet!==nothing || throw(ArgumentError("neutron transport needs the radial build and winding volume"))
    burn_source=get(declaration,"dt_finite_burn_source",nothing)
    if burn_source!==nothing
        keys=("mean_neutron_energy_eV","source_rate_s","duration_s")
        _neutron_source_energy_matches(birth_energy_eV,BENCHMARK_DT_NEUTRON_EV) && !haskey(declaration,"reaction_channel") &&
            burn_source isa AbstractDict && all(k->haskey(burn_source,k) &&
                finite_concept_value(burn_source[k]) && burn_source[k]>0,keys) ||
            throw(ArgumentError("D-T burn-window source does not match its coupled neutron response"))
        birth_energy_eV=burn_source["mean_neutron_energy_eV"]
    end
    surfaces=toroidal_flux_surfaces(g)
    surfaces===nothing || return mapped_shell_neutron_transport(g,geometry,magnet,surfaces,declaration;birth_energy_eV)
    responses=get(declaration,"mapped_responses",[])
    if burn_source!==nothing ||
            (responses isa AbstractVector && any(row->row isa AbstractDict && get(row,"coupled_neutron_gamma",false)===true,responses))
        return mapped_shell_neutron_transport(g,geometry,magnet,nothing,declaration;birth_energy_eV)
    end
    toroidal=g["metric"]=="toroidal"
    toroidal || g["metric"]=="cylindrical" || throw(ArgumentError("unsupported neutron transport metric"))
    wall_radius=magnet.build.first_wall_radius
    npol,nphi=declaration["poloidal_panels"],declaration["toroidal_panels"]
    8<=npol<=40 && 12<=nphi<=72 || throw(ArgumentError("invalid neutron ray quadrature dimensions"))
    thickness=magnet.build.thickness
    cap=aperture=nothing
    if toroidal
        major,elongation,triangularity=g["major_radius_m"],g["elongation"],g["triangularity"]
        wall=toroidal_quadrature(major,elongation,triangularity,wall_radius,npol,nphi)
        source_panels=r->toroidal_quadrature(major,elongation,triangularity,r,8,12)
        visible=let major=major,radius=wall_radius,elongation=elongation,triangularity=triangularity
            (origin,ray)->all(f->toroidal_contains(origin.+f.*ray,major,radius,elongation,triangularity),
                (0.125,0.25,0.375,0.5,0.625,0.75,0.875))
        end
        open_panel=fill(false,length(wall))
    else
        half_length=g["length_m"]/2
        cap=half_length+thickness[1]+thickness[2]
        aperture=declaration["end_aperture_radius_m"]
        0<aperture<wall_radius || throw(DomainError(aperture,"invalid cylindrical neutron escape aperture"))
        # Wall incidence has its own grid. The winding receivers below
        # still follow the actual coil paths and evaluate the full layer stack.
        wall=cylindrical_quadrature(wall_radius,cap,npol,nphi;aperture)
        source_panels=r->cylindrical_quadrature(r,half_length,8,12)
        # Cylinder and caps form a convex envelope.
        visible=(origin,ray)->true
        open_panel=getproperty.(wall,:open)
    end
    area=getproperty.(wall,:area)
    removal=Float64[declaration["first_wall_removal_m_inv"],declaration["blanket_removal_m_inv"],
        declaration["shield_removal_m_inv"]]
    all(x->isfinite(x)&&x>0,removal) || throw(ArgumentError("neutron removal coefficients need positive cross sections"))
    tritons=declaration["tritons_per_blanket_collision"]
    0<=tritons<=1.30 && (tritons>0 || haskey(declaration,"reaction_channel")) ||
        throw(ArgumentError("invalid reduced breeding yield per captured neutron"))
    receiver=declaration["winding_removal_m_inv"]
    receiver>0 || throw(DomainError(receiver,"winding neutron removal coefficient must be positive"))
    winding_volume=sum(π*c.radius_m^2*l for (c,l) in zip(magnet.coils,magnet.loads.lengths))
    apertures=get(declaration,"apertures",[])
    angular_distance(a,b)=abs(atan(sin(a-b),cos(a-b)))
    is_port(panel)=any(aperture->angular_distance(panel.φ,aperture["toroidal_center_rad"])<=aperture["toroidal_halfwidth_rad"] &&
        angular_distance(panel.θ,aperture["poloidal_center_rad"])<=aperture["poloidal_halfwidth_rad"],apertures)
    all(p->0<p["poloidal_halfwidth_rad"]<π && 0<p["toroidal_halfwidth_rad"]<π,apertures) ||
        throw(ArgumentError("invalid angular port aperture"))
    wrapped=.!(is_port.(wall) .| open_panel)
    receivers=winding_receivers(g,magnet.coils,wall_radius;cap,aperture)
    receiver_wrapped=[!p.open && !is_port(p) for p in receivers]
    stack_depth=dot(removal,thickness[2:4])
    wall_depth,blanket_depth=removal[1:2].*thickness[2:3]
    wall_weights=zeros(length(wall),length(geometry.centers))
    fast_weights=zeros(length(receivers),length(geometry.centers))
    first_wall=zeros(length(geometry.centers))
    quilt=zero(first_wall)
    coils=zero(quilt)
    breed=zero(quilt)
    escape=zero(quilt)
    for (i,(r0,r1)) in enumerate(zip(geometry.edges[1:end-1],geometry.edges[2:end]))
        # Two radial points integrate with the r dr measure. The toroidal
        # Jacobian is retained in the source weights for each section.
        annulus=[sqrt(r0^2+(r1^2-r0^2)*(1+d/sqrt(3))/2) for d in (-1,1)]
        quadrature=source_panels.(annulus)
        source=reduce(vcat,quadrature)
        weights=reduce(vcat,[getproperty.(q,:volume_weight)./r for (q,r) in zip(quadrature,annulus)])
        weights./=sum(weights)
        local_sources=if toroidal
            panel->toroidal_wall_source(g,wall_radius,panel,annulus)
        else
            panel->cylindrical_wall_source(half_length,panel,annulus)
        end
        axisymmetric=map(view(wall,1:nphi:length(wall))) do panel
            local_source,local_weights=local_sources(panel)
            wall_ray_integrals(panel,local_source,local_weights,wall_depth,blanket_depth,visible)
        end
        wall_rays=repeat(axisymmetric;inner=nphi)
        wall_weights[:,i].=getproperty.(wall_rays,:flux)
        first_wall[i]=sum((area[j]*wall_rays[j].first for j in eachindex(wall) if wrapped[j]);init=0.0)
        quilt[i]=sum((area[j]*wall_rays[j].blanket for j in eachindex(wall) if wrapped[j]);init=0.0)
        coils[i]=winding_receiver_weights!(view(fast_weights,:,i),receivers,receiver_wrapped,
            source,weights,stack_depth,receiver,visible)
        incident=dot(area,view(wall_weights,:,i))
        incident>0 || throw(DomainError(incident,"neutron quadrature found no visible wall"))
        escape[i]=dot(area[open_panel],wall_weights[open_panel,i])/incident
        wall_weights[open_panel,i].=0
        wall_weights[:,i]./=incident
        first_wall[i]/=incident
        quilt[i]/=incident
        breed[i]=tritons*quilt[i]
    end
    uncovered=1 .- first_wall .- quilt .- coils .- escape
    all(>=(0),uncovered) || throw(DomainError(minimum(uncovered),"neutron absorption exceeds emitted power"))
    (;wall_radius,wall_area=sum(area[.!open_panel]),wall_weights,fast_weights,first_wall_heat=first_wall,breeder_heat=quilt,winding_heat=coils,
        tritium_yield=breed,end_escape_fraction=escape,uncovered_fraction=uncovered,winding_volume)
end

function bind_shell_neutronics!(g,transport,neutron_energy,parameter,compute,obs)
    spec=g["neutron_transport"]
    source=spec["source"]
    error=Tuple(spec["relative_error"])
    peak(id,weights)=compute(id,["p"=>"process:neutron_transit","v"=>"parameter:cell_volume",
            "weights"=>parameter(id*"_matrix","1/m^2",vec(permutedims(weights));shape="vector")],
        "out"=>benchmark_node("shell_ray_peak","W/m^2","scalar","\$p","\$v","\$weights"))
    wall_peak=peak("surface_ray_wall_peak",transport.wall_weights)
    obs("ray_wall_peak",wall_peak,source;unit="W/m^2",relative=error)
    # shell_ray_peak acts on powers. Convert each source column to a
    # common energy before the peak reduction and lifetime conversion.
    fast=transport.fast_weights
    reference_J=neutron_energy
    if get(transport,:coupled_neutron_gamma,false)
        reference_J=transport.source_neutron_energy_eV*BENCHMARK_EV
        isfinite(reference_J) && reference_J>0 || throw(DomainError(reference_J,"invalid reference energy"))
        energies=get(transport,:source_shell_energies_eV,fill(transport.source_neutron_energy_eV,size(fast,2)))
        fast=fast.*transpose(reference_J./(energies.*BENCHMARK_EV))
    end
    winding_flux=peak("winding_fast_neutron_flux",fast)
    local_heat=if hasproperty(transport,:coupled_neutron_gamma) && transport.coupled_neutron_gamma
        # Contract each independent heat receiver with source-cell powers,
        # retaining its physical 1/m^3 weight rather than a removal coefficient.
        inputs=Pair{String,String}[]
        for (i,weights) in enumerate(eachrow(transport.winding_heat_weights))
            receiver=compute("winding_heat_receiver_$i",["p"=>"process:neutron_transit","v"=>"parameter:cell_volume",
                    "w"=>parameter("winding_heat_weights_$i","1/m^3",collect(weights);shape="cells")],
                "weighted"=>benchmark_node("multiply","W/m^6","cells","\$p","\$w"),
                "out"=>benchmark_node("cell_integral","W/m^3","scalar","weighted","\$v"))
            push!(inputs,"h$i"=>receiver)
        end
        nodes=Pair{String,Any}[];left="\$h1"
        for i in 2:length(inputs)
            next="maximum_$i"
            push!(nodes,next=>benchmark_node("maximum","W/m^3","scalar",left,"\$h$i"))
            left=next
        end
        compute("winding_peak_nuclear_heat",inputs,nodes...,
            "out"=>benchmark_node("scale","W/m^3","scalar",left))
    else
        compute("winding_peak_nuclear_heat",["flux"=>winding_flux,
                "absorption"=>parameter("winding_removal_cross_section","1/m",spec["winding_removal_m_inv"])],
            "out"=>benchmark_node("multiply","W/m^3","scalar","\$flux","\$absorption"))
    end
    obs("winding_peak_nuclear_heat",local_heat,source;unit="W/m^3",relative=error)
    lifetime=spec["irradiation_time_s"]
    isfinite(lifetime)&&lifetime>0 || throw(DomainError(lifetime,"irradiation time must be positive"))
    exposure=compute("winding_fast_neutron_fluence",["flux"=>winding_flux,
            "factor"=>parameter("fast_fluence_per_power_flux","s/J",lifetime/reference_J)],
        "out"=>benchmark_node("multiply","1/m^2","scalar","\$flux","\$factor"))
    obs("winding_fast_neutron_fluence",exposure,source;unit="1/m^2",relative=error)
end
