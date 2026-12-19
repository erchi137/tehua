"""Vacuum reference used by transport and the normal magnetic balance."""
function shell_vacuum_field(g,geometry)
    edges=geometry.edges
    if !haskey(g,"curve_coils")
        return [zeros(2,length(edges)); fill(g["external_field_T"],1,length(edges))]
    end
    shell_vacuum_field(g,edges,shell_curve_coils(g))
end

function shell_midplane_samples(g,radii,coils)
    surfaces=toroidal_flux_surfaces(g)
    if surfaces!==nothing
        points=[(R,0.0,Z) for (R,Z) in (flux_surface_point(surfaces,r,0.0,0.0) for r in radii)]
        return curve_coil_field(reduce(hcat,collect.(points)),coils).magnetic_field_T
    end
    r=g["metric"]=="toroidal" ? g["major_radius_m"].+radii : radii
    curve_coil_field([reshape(r,1,:);zeros(2,length(r))],coils).magnetic_field_T
end

function shell_vacuum_field(g,edges,coils)
    raw=shell_midplane_samples(g,edges,coils)
    # Prescribed shell foliation. Retain the midplane tangential projection;
    # a full 3D flux-surface reconstruction would need a separate closure.
    field=zeros(size(raw))
    tangent=g["metric"]=="toroidal" ? 2 : 3
    field[tangent,:].=raw[tangent,:]
    all(x->isfinite(x)&&x!=0,field[tangent,:]) &&
        all(==(sign(field[tangent,1])),sign.(field[tangent,:])) ||
        throw(ArgumentError("coil field has a null or incompatible polarity on the prescribed shell faces"))
    field
end

"""Trace both open ends in the prescribed vacuum field using z as the path coordinate."""
function shell_coil_end_line(coils,radius,axial_end;steps=32)
    # The reduction uses a representative midplane launch per shell.
    # Nulls and axial turning points invalidate a z-parameterized passage.
    point=[radius,0.0,0.0]
    field_at(p)=only(eachcol(curve_coil_field(reshape(p,3,1),coils).magnetic_field_T))
    function direction(B)
        unit=B/norm(B)
        abs(unit[3])>sqrt(eps(Float64)) || throw(DomainError(B,"open coil line turns or encounters a field null"))
        unit
    end
    B=field_at(point)
    b=direction(B)
    strengths=[norm(B)]
    path=[0.0]
    curvature=Float64[]
    dz=axial_end/steps
    for _ in 1:steps
        mid=point+(dz/2)*(b/b[3])
        bm=direction(field_at(mid))
        next=point+dz*(bm/bm[3])
        Bnext=field_at(next)
        bn=direction(Bnext)
        sign(b[3])==sign(bm[3])==sign(bn[3]) ||
            throw(DomainError(Bnext,"open coil line crosses an axial turning point"))
        ds=abs(dz/bm[3])
        radial=hypot(mid[1],mid[2])
        radial>0 || throw(DomainError(mid,"open shell trace reaches the cylindrical axis"))
        # Outward normal curvature is favorable in the flute integral.
        push!(curvature,sign(dz/bm[3])*dot(bn-b,[mid[1],mid[2],0.0])/(ds*radial))
        push!(strengths,norm(Bnext))
        push!(path,last(path)+ds)
        point,b=next,bn
    end
    segment_field=(strengths[1:end-1]+strengths[2:end])/2
    hi=maximum(strengths)
    # Only the upstream mirror enters the loss cone. The two apertures
    # are related by magnetic flux conservation, including deep expanders.
    (;ratio=hi/first(strengths),expansion=hi/last(strengths),length=last(path),path,strengths,segment_field,curvature,radius,
        weight=flute_curvature_integral(path,segment_field,
        curvature,ones(steps),radius))
end

# Isothermal magnetic nozzle, A B = const, sonic at the field maximum.
# The second branch is the isentropic monatomic sensitivity calculation.
function nozzle_pressure_ratio(b,downstream,adiabatic)
    0<b<=1 || throw(DomainError(b,"invalid normalized nozzle field"))
    b==1 && return 1.0
    f(M)=log(M)-log(b)+(adiabatic ? 2log(4/(3+M^2)) : (1-M^2)/2)
    M=downstream ? bracketed_root(f,1.,4/b) : bracketed_root(f,b/4,1.)
    adiabatic ? (4/(3+M^2))^2.5 : exp((1-M^2)/2)
end

function axial_flute_profiles(line,kinetic)
    (;path,strengths,segment_field,curvature,radius)=line
    peak,j=findmax(strengths)
    j>1 && all(>=(0),diff(strengths[1:j])) && all(<=(0),diff(strengths[j:end])) ||
        return nothing
    field=segment_field./peak
    mid=first(strengths)/peak
    mid<1 || return nothing
    integral(p)=flute_curvature_integral(path,segment_field,curvature,p,radius)
    # Gaussian and flat profiles are sensitivity cases, never the fitted state.
    gaussian=integral([2exp(-((i-0.5)/length(field))^2) for i in eachindex(field)])
    if kinetic
        # Empty cone: trapped particles satisfy |v_parallel/v| < c.
        # Integrate parallel and one transverse moment of an isotropic
        # source truncated at c. Normalize by scalar midplane pressure.
        # Beyond the turning surface only the escaping population remains.
        c0=sqrt(1-mid)
        c=[i<j ? sqrt(1-field[i]) : 0.0 for i in eachindex(field)]
        trapped=integral((1.5 .* c .+ 0.5 .* c.^3)./c0)
        isotropic=integral(2 .* c ./ c0)
        return [trapped,isotropic,gaussian,2line.weight]
    end
    nozzle(ad)=integral([2nozzle_pressure_ratio(b,i>=j,ad)/nozzle_pressure_ratio(mid,false,ad)
                         for (i,b) in pairs(field)])
    [nozzle(false),nozzle(true),gaussian,2line.weight]
end

# Enclose all declared profiles separately on each shell. Include both
# changes in the joint winding/trace refinement, without cancellation.
function flute_weight_envelope(grids)
    a,b,c=grids
    padding=abs.(b.-a).+abs.(c.-b)
    (;value=c[1],lower=minimum(min.(a,b,c).-padding),upper=maximum(max.(a,b,c).+padding),
        gaussian=c[3],flat=c[4],mesh=maximum(padding))
end

function shell_coil_coupling(g,geometry,bulk;flute_closure=nothing)
    haskey(g,"curve_coils") || return nothing
    coils=shell_curve_coils(g)
    vacuum=shell_vacuum_field(g,geometry.edges,coils)
    local_field=sqrt.(vec(sum(abs2,shell_midplane_samples(g,geometry.centers,coils);dims=1)))
    all(x->isfinite(x) && x>0,local_field) || throw(DomainError(local_field,"shell sample has a vacuum null"))
    bulk=="closed_field_core" && return (;vacuum,local_field,ratios=Float64[],curvature=Float64[],
        throat_per_speed=Float64[],connection_length=Float64[])
    inner=bulk=="gas_dynamic" ? 0.0 : g["closed_radius_m"]
    outer=get(g,"axial_exhaust_radius_m",last(geometry.edges))
    ratios,curvature,throat_per_speed=zeros(length(geometry.centers)),zeros(length(geometry.centers)),zeros(length(geometry.centers))
    connection_length=zero(ratios)
    expansions=zero(ratios)
    inverse_mirror=zero(ratios)
    anchor=get(g,"expander_hydrogen",nothing)
    anchor_moments=(value=zero(ratios),lower=zero(ratios),upper=zero(ratios))
    if anchor!==nothing
        bulk=="gas_dynamic" && all(k->finite_concept_value(anchor[k]) && anchor[k]>0,
            ("particles_s","electric_W","efficiency")) && anchor["efficiency"]<=1 ||
            throw(ArgumentError("requires independent steady proton source, electricity and efficiency"))
    end
    axial_end=g["length_m"]*get(g["curve_coils"],"end_extent_fraction",0.5)
    d=g["curve_coils"]
    supported=flute_closure in ("pitch_angle_scattering","gas_dynamic") &&
        g["metric"]=="cylindrical" && !haskey(d,"paths_m") && iszero(d["helical_pitch_m"]) &&
        d["count"]%get(d,"stations",2)==0
    refined=supported ? [shell_curve_coils(g;axial_segments=n) for n in (64,128)] : nothing
    nominal=zero(ratios)
    bounds=(lower=zero(ratios),upper=zero(ratios),flat=zero(ratios),gaussian=zero(ratios),mesh=zero(ratios))
    for (i,r) in pairs(geometry.centers)
        inner<r<outer || continue
        lines=[shell_coil_end_line(coils,r,z) for z in (-axial_end,axial_end)]
        ratios[i]=minimum(line.ratio for line in lines)
        inverse_mirror[i]=sum(inv(l.ratio) for l in lines)/2
        expansions[i]=sum(l.expansion/l.ratio for l in lines)/(2inverse_mirror[i])
        curvature[i]=sum(line.weight for line in lines)
        if supported
            grids=[lines,([shell_coil_end_line(set,r,z;steps=n) for z in (-axial_end,axial_end)]
                for (set,n) in zip(refined,(64,128)))...]
            profiles=[[axial_flute_profiles(line,flute_closure=="pitch_angle_scattering") for line in grid]
                      for grid in grids]
            if any(p->any(isnothing,p),profiles)
                supported=false
            else
                if anchor!==nothing
                    # Independent sonic hydrogen stream launched at each throat.
                    # Uniform source per midplane area, A(s) B(s) constant.
                    # 5 kT pair enthalpy + kT drift + atomic binding per pair.
                    area=2π*(outer^2-inner^2)
                    flux=anchor["particles_s"]/area
                    kT=(anchor["electric_W"]*anchor["efficiency"]/anchor["particles_s"]-
                        13.5984346BENCHMARK_EV)/6
                    kT>0 || throw(DomainError(kT,"expander power cannot ionize the feed"))
                    speed=sqrt(2kT/(1.00727647BENCHMARK_U))
                    function stream(l)
                        j=argmax(l.strengths)
                        j<length(l.path) || throw(ArgumentError("anchor has no downstream path"))
                        p=[i>=j ? 2kT*flux/speed*b/first(l.strengths) : 0.0
                            for (i,b) in pairs(l.segment_field)]
                        all(2BENCHMARK_MU0 .*p .< l.segment_field.^2) ||
                            throw(ArgumentError("anchor exceeds local magnetic pressure"))
                        flute_curvature_integral(l.path,l.segment_field,l.curvature,2 .*p,l.radius)
                    end
                    a,b,c=[sum(stream,grid) for grid in grids]
                    pad=abs(b-a)+abs(c-b)
                    anchor_moments.value[i]=c
                    anchor_moments.lower[i]=min(a,b,c)-pad
                    anchor_moments.upper[i]=max(a,b,c)+pad
                end
                envelope=flute_weight_envelope(sum.(profiles))
                nominal[i]=envelope.value
                for key in keys(bounds)
                    bounds[key][i]=envelope[key]
                end
            end
        end
        connection_length[i]=sum(line.length for line in lines)/length(lines)
        # Flux-tube reduction of the two end areas and density drops, divided
        # by the represented path length. Recovers 2d/(LR) for a symmetric tube.
        throat_per_speed[i]=sum(benchmark_throat_density_ratio(line.ratio)/line.ratio for line in lines)/
            sum(line.length for line in lines)
    end
    supported && (curvature=nominal)
    (;vacuum,local_field,ratios,curvature,throat_per_speed,connection_length,expansions,inverse_mirror,anchor_moments,
        flute_bounds=supported ? bounds : nothing)
end

function cylindrical_winding_positions(length_m,count,stations,spacing,core,pitch;separate_packs,
        pack_spacing_m=2.05*(core+abs(pitch)))
    2<=stations<=count || throw(ArgumentError("invalid mirror winding stations"))
    center=length_m*spacing
    0<center<=length_m/2 || throw(ArgumentError("mirror winding must lie within the modeled axial region"))
    pack_spacing=pack_spacing_m
    isfinite(pack_spacing) && pack_spacing>2*(core+abs(pitch)) ||
        throw(ArgumentError("axial winding pack spacing must clear both conductors"))
    if separate_packs
        half_widths=[pack_spacing*((count-j)÷stations)/2 for j in 1:stations]
        step=maximum(half_widths[1:end-1].+half_widths[2:end])+pack_spacing
        center=max(center,step*(stations-1)/2)
        center<=length_m/2 || throw(DomainError(center,"mirror winding packs cannot fit within the station span"))
    end
    centers=range(-center,center;length=stations)
    positions=map(1:count) do i
        j=mod1(i,stations)
        n=(count-j)÷stations+1
        offset=(i-j)÷stations-(n-1)/2
        centers[j]+(separate_packs ? pack_spacing*offset : 0.0)
    end
    if separate_packs
        all(>(2*(core+abs(pitch))),diff(sort(positions))) ||
            throw(DomainError(positions,"mirror winding packs intersect"))
    end
    positions
end

function shell_curve_coils(g;axial_segments=32)
    design=g["curve_coils"]
    core=design["wire_radius_m"]
    I=design["current_A"]
    isfinite(I) && !iszero(I) || throw(ArgumentError("coil current must be finite and nonzero"))
    if haskey(design,"paths_m")
        paths=design["paths_m"]
        ratios=get(design,"path_relative_currents",ones(length(paths)))
        length(paths)==length(ratios) && all(x->isfinite(x) && !iszero(x),ratios) ||
            throw(ArgumentError("explicit paths require one finite nonzero current ratio per winding"))
        return [CurveCoil(reduce(hcat,points);current_A=I*ratio,radius_m=core)
            for (points,ratio) in zip(paths,ratios)]
    end
    radius=g["radius_m"]+design["clearance_m"]
    design["clearance_m"]>core || throw(ArgumentError("wire envelope intersects the plasma boundary"))
    pitch=design["helical_pitch_m"]
    count=design["count"]
    mode=design["mode"]
    count isa Integer && count>=2 && mode isa Integer && mode>=1 ||
        throw(ArgumentError("coil winding needs an integer multiplicity and mode"))
    if g["metric"]=="toroidal"
        if haskey(design,"tilt_rad")
            major=get(design,"center_radius_m",g["major_radius_m"])
            radius+core<major || throw(DomainError(radius,"tilted toroidal winding crosses the bore"))
            tilt=design["tilt_rad"]
            abs(tilt)<π/2 || throw(DomainError(tilt,"tilted toroidal winding has no toroidal orientation"))
            coils=map(range(0,2π;length=count+1)[1:end-1]) do φ
                function curve(θ)
                    x=major+radius*cos(θ)
                    y=radius*sin(θ)*sin(tilt)
                    azimuth=iszero(pitch) ? φ : φ+pitch/radius*sin(mode*θ)
                    (x*cos(azimuth)-y*sin(azimuth),x*sin(azimuth)+y*cos(azimuth),radius*sin(θ)*cos(tilt))
                end
                CurveCoil(curve;current_A=I,radius_m=core,segments=64)
            end
            for row in get(design,"poloidal_field_coils",[]), sign in (-1,1)
                R,Z,relative=row["radius_m"],row["height_m"],row["relative_current"]
                R>core && Z>core && isfinite(relative) && !iszero(relative) ||
                    throw(DomainError(row,"invalid auxiliary poloidal winding"))
                curve(θ)=(R*cos(θ),R*sin(θ),sign*Z)
                push!(coils,CurveCoil(curve;current_A=I*relative,radius_m=core,segments=64))
            end
            return coils
        end
        major=g["major_radius_m"]
        radius+core<major || throw(ArgumentError("poloidal coil does not fit the major radius"))
        return map(range(0,2π;length=count+1)[1:end-1]) do φ
            curve(θ)=((major+radius*cos(θ))*cos(φ+pitch/radius*sin(mode*θ)),
                (major+radius*cos(θ))*sin(φ+pitch/radius*sin(mode*θ)),radius*sin(θ))
            CurveCoil(curve;current_A=I,radius_m=core,segments=32)
        end
    end
    stations=get(design,"stations",2)
    stations isa Integer || throw(ArgumentError("invalid mirror winding stations"))
    centers=cylindrical_winding_positions(g["length_m"],count,stations,get(design,"spacing_fraction",0.4),
        core,pitch;separate_packs=haskey(g,"radial_build"),pack_spacing_m=get(design,"pack_spacing_m",2.05*(core+abs(pitch))))
    map(centers) do center
        curve(θ)=(radius*cos(θ),radius*sin(θ),center+pitch*sin(mode*θ))
        CurveCoil(curve;current_A=I,radius_m=core,segments=axial_segments)
    end
end

"""Canonical closed polygon and oriented current in the existing SI frame."""
function canonical_winding(coil::CurveCoil)
    vertices=Tuple.(eachcol(map(x->iszero(x) ? 0.0 : x,coil.vertices_m)))
    first_vertex=minimum(vertices)
    n=length(vertices)
    candidates=[([vertices[mod1(i+d*j,n)] for j in 0:n-1],d)
        for i in findall(==(first_vertex),vertices) for d in (-1,1)]
    path,direction=argmin(first,candidates)
    (path=path,current_A=direction*coil.current_A,radius_m=coil.radius_m)
end

winding_geometry_identity(windings)=concept_digest(sort(windings;by=w->(w.path,w.current_A,w.radius_m)))

"""Trace the same reduced normal equilibrium used for external benchmarks."""
function shell_magnetic_screen(g,geometry,traces;vacuum=shell_vacuum_field(g,geometry))
    if get(g,"reversed_topology",false)
        trace=traces["semantic_computed_relaxed_magnetic_equilibrium"]
        return Dict{String,Any}(k[5:end]=>v for (k,v) in trace if startswith(k,"out."))
    end
    pressure=traces["semantic_computed_total_kinetic_pressure"]["out"]
    face_pressure=[first(pressure);(pressure[1:end-1]+pressure[2:end])/2;0.0]
    peak=maximum(face_pressure)
    field=norm(vacuum[:,end])
    # Normal support at each face is linear in the vacuum pressure profile.
    reference_pressure=vec(sum(abs2,vacuum;dims=1))./(2BENCHMARK_MU0)
    report=Dict{String,Any}("reference_field_T"=>field,"field_needed_T"=>sqrt(2BENCHMARK_MU0*peak),
        "normal_support_margin_Pa"=>minimum(reference_pressure.-face_pressure))
    try
        balance=shell_magnetic_equilibrium(geometry,vacuum,face_pressure)
        report["status"]="computed"
        report["magnetic_field_min_T"]=minimum(balance.magnetic_field_T[3,:])
        report["magnetic_field_max_T"]=maximum(balance.magnetic_field_T[3,:])
        report["minimum_field_magnitude_T"]=minimum(sqrt.(vec(sum(abs2,balance.magnetic_field_T;dims=1))))
    catch err
        err isa ArgumentError || rethrow()
        report["status"]="not_met"
        report["reason"]=sprint(showerror,err)
    end
    if haskey(traces,"semantic_computed_toroidal_equilibrium")
        tokamak=traces["semantic_computed_toroidal_equilibrium"]
        report["toroidal_equilibrium"]=Dict(k[5:end]=>v for (k,v) in tokamak if startswith(k,"out."))
        report["toroidal_equilibrium"]["q95"]=tokamak["out"]
    end
    report
end

function bind_shell_plant!(task,plant,drives,categories,uses,processes,releases)
    basis="Steady reduced concept boundary with modeled blanket and explicit utility draw"
    efficiency(value,lo,hi,basis)=Dict("value"=>value,"basis"=>basis,"uncertainty"=>
        Dict("effect"=>"additive_output","lower"=>lo-value,"upper"=>hi-value,"unit"=>"1","basis"=>basis))
    wall=plant["wall_plug_efficiency"]
    0<wall[1]<=wall[2]<=wall[3]<=1 || throw(ArgumentError("invalid wall plug efficiency support"))
    direct=filter(id->categories[id]=="electric" && uses[id]=="useful_output",collect(keys(uses)))
    thermal=filter(id->categories[id]=="heat" && uses[id]=="useful_output",collect(keys(uses)))
    auxiliary=sort!([id for (id,use) in uses if use=="input" && categories[id]=="electric"])
    contract=Dict{String,Any}("basis"=>basis,"complete_electric_boundary"=>true,
        "delivered_drive_inputs"=>drives,"thermal_outputs"=>thermal,"auxiliary_inputs"=>auxiliary,
        "gross_electric_outputs"=>direct,"wall_plug_efficiency"=>
        efficiency(wall[2],wall[1],wall[3],"Declared design envelope for plasma heating electricity"))
    contract["conditioned_fuel_enthalpy_inputs"]=[id for id in drives if categories[id]=="material"]
    if !isempty(thermal)
        engine=plant["heat_engine"]
        hot,cold=engine["hot_K"],engine["cold_K"]
        lo,mid,hi=engine["fraction_of_carnot"]
        0<cold<hot && 0<lo<=mid<=hi<=1 || throw(ArgumentError("heat engine must be bounded by Carnot efficiency"))
        limit=1-cold/hot
        contract["thermal_efficiency"]=efficiency(mid*limit,lo*limit,hi*limit,
            "Declared fraction of Carnot limit at fixed hot and cold reservoirs")
    else
        contract["absent_thermal_recovery_basis"]="All blanket heat is deliberately rejected by this design"
    end
    task["system_energy_contract"]["engineering_gain"]=contract
    meter(f)=Dict("effect"=>"relative_output","lower"=>-f,"upper"=>f,"unit"=>"1",
        "scope"=>"integrated_meter","basis"=>"Declared fractional allowance on the integrated concept meter",
        "source"=>"Stage 6 design sensitivity contract","fidelity"=>"reduced design envelope",
        "validation"=>"Conditional envelope for the specified meter factors; full model form uncertainty unresolved")
    δ=plant["meter_relative_error"]
    0<=δ<1 || throw(ArgumentError("meter envelope must keep nonzero readings positive"))
    # Enclose [3%, 10%] cooling and [0.5, 2] times nominal magnet draw.
    # The envelope applies to their sum with the fixed services and meter error.
    aux_meter=merge(meter(δ),Dict("lower"=>0.5*(1-δ)-1,"upper"=>2*(1+δ)-1,
        "basis"=>"Union fractional allowance for utility scaling coefficients and the integrated electric meter",
        "source"=>"https://doi.org/10.1016/j.fusengdes.2022.113080"))
    meters=Dict("release:"*id=>meter(δ) for id in releases)
    "plant_auxiliary" in auxiliary && (meters["input:plant_auxiliary"]=aux_meter)
    for id in setdiff(auxiliary,["plant_auxiliary"])
        meters["input:"*id]=meter(δ)
    end
    for id in drives
        meters["input:"*id]=meter(δ)
        # Spectral injection uses several receiving inventories. Bound those
        # meters on the same allowance as the total drive.
        for p in processes
            get(p,"boundary_id",nothing)==id || continue
            for term in p["contributions"]
                meters["q_drive:$id:$(term["store"])"]=meter(δ)
            end
        end
    end
    for id in [thermal;direct]
        meters["output:"*id]=meter(δ)
    end
    task["ledger_uncertainty"]=meters
end
