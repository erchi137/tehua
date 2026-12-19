using LinearAlgebra: cross

function shell_radial_build(g,geometry,coils)
    layers=g["radial_build"]
    keys=("sol_m","first_wall_m","blanket_m","shield_m","vessel_and_gap_m","support_m")
    thickness=Float64[layers[key] for key in keys]
    all(x->isfinite(x) && x>0,thickness) || throw(DomainError(thickness,"radial build layers must have positive thickness"))
    last_face=last(geometry.edges)
    required=last_face+sum(thickness)
    toroidal=g["metric"]=="toroidal"
    (toroidal || g["metric"]=="cylindrical") || throw(ArgumentError("radial build lacks an enclosing metric"))
    surfaces=toroidal_flux_surfaces(g)
    if surfaces!==nothing
        gap=flux_radial_clearance(surfaces,last_face,coils,sum(thickness))
        minimum_bore=layers["minimum_bore_radius_m"]
        isfinite(minimum_bore) && 0<minimum_bore<=gap.bore_m ||
            throw(DomainError(gap.bore_m,"radial build closes the central bore"))
        return (;clearance=gap.lower_m-sum(thickness),thickness)
    end
    major=toroidal ? g["major_radius_m"] : 0.0
    k=toroidal ? g["elongation"] : 1.0
    # Conservative shaped contour envelope. The triangular deformation is
    # bounded by |asin(delta)| r in the rescaled poloidal section.
    shape=toroidal ? 1+abs(asin(g["triangularity"])) : 1.0
    clearance=Inf
    bore=Inf
    for coil in coils
        vertices=coil.vertices_m
        for i in axes(vertices,2)
            a=vertices[:,i]
            d=vertices[:,mod1(i+1,size(vertices,2))]-a
            panels=max(1,ceil(Int,norm(d)/min(coil.radius_m,minimum(thickness))))
            allowance=norm(d)/(2panels)+coil.radius_m
            for j in 1:panels
                x=a+d*((j-0.5)/panels)
                R=hypot(x[1],x[2])
                # Dividing by the outer shaped-contour bound gives a lower
                # bound on the equivalent poloidal radius of the conductor.
                # The wire and panel allowances then reduce this clearance.
                # A coil above a cylindrical end cap still needs the full stack.
                radius=toroidal ? hypot(R-major,x[3]/k)/shape :
                    hypot(R,max(0.0,abs(x[3])-g["length_m"]/2))
                clearance=min(clearance,radius-allowance-required)
                toroidal && (bore=min(bore,R-allowance))
            end
        end
    end
    clearance>=0 || throw(DomainError(clearance,"winding envelope intersects the radial build"))
    if toroidal
        minimum_bore=layers["minimum_bore_radius_m"]
        isfinite(minimum_bore) && 0<minimum_bore<=bore || throw(DomainError(bore,"radial build closes the central bore"))
    end
    (;first_wall_radius=last_face+thickness[1],outer_radius=required,clearance,thickness)
end

function magnet_critical_current(material,field,temperature)
    family=material["family"]
    field>0 && temperature>0 || throw(DomainError((field,temperature),"invalid magnet working point"))
    if family=="Nb3Sn"
        return Physics.nb3sn_critical_density(field,temperature,material["critical_temperature_K"],
            material["upper_critical_field_T"],material["pinning_scale_AT_m2"])
    elseif family=="REBCO"
        return Physics.rebco_critical_density(field,temperature,material["reference_current_density_A_m2"],
            material["reference_field_T"],material["field_exponent"],material["reference_temperature_K"],
            material["temperature_scale_K"])
    end
    throw(ArgumentError("unrecognized superconducting material family $family"))
end

function winding_loads(coils,design,build)
    support=design["support_section_m2"]
    width=design["support_span_m"]
    0<support<=width*last(build.thickness) || throw(DomainError(support,"winding support section exceeds the radial build"))
    max_field=max_stress=max_hoop=0.0
    total_energy=0.0
    lengths=Float64[]
    for coil in coils
        vertices=coil.vertices_m
        segments=vertices[:,[2:size(vertices,2);1]]-vertices
        centers=vertices+segments/2
        length_m=sqrt.(vec(sum(abs2,segments;dims=1)))
        tangents=segments./reshape(length_m,1,:)
        probes=Matrix{Float64}(undef,3,5size(vertices,2))
        probes[:,1:size(vertices,2)].=centers
        for i in axes(centers,2)
            t=tangents[:,i]
            n=cross(t,abs(t[3])<0.8 ? [0.0,0.0,1.0] : [0.0,1.0,0.0])
            n/=norm(n)
            b=cross(t,n)
            for (j,dir) in enumerate((n,b,-n,-b))
                probes[:,j*size(vertices,2)+i]=centers[:,i]+coil.radius_m*dir
            end
        end
        out=curve_coil_field(probes,coils)
        peak_field=sqrt(maximum(sum(abs2,out.magnetic_field_T;dims=1)))
        max_field=max(max_field,peak_field)
        force=0.0
        for i in axes(centers,2)
            total_energy+=coil.current_A*dot(segments[:,i],out.vector_potential_T_m[:,i])/2
            force+=abs(coil.current_A)*norm(cross(segments[:,i],out.magnetic_field_T[:,i]))
        end
        hoop=force/(2π*support)
        magnetic_pressure=peak_field^2/(2BENCHMARK_MU0)
        # Tensile hoop load and compressive magnetic pressure act along
        # orthogonal directions in this winding-pack screening model.
        max_stress=max(max_stress,sqrt(hoop^2+hoop*magnetic_pressure+magnetic_pressure^2))
        max_hoop=max(max_hoop,hoop)
        push!(lengths,sum(length_m))
    end
    total_energy>0 && max_field>0 || throw(DomainError(total_energy,"magnet system has no positive inductive energy"))
    (;max_field,max_stress,max_hoop,total_energy,lengths)
end

function winding_pack_segment_distance2(a,b)
    u,v,w=a.direction,b.direction,a.start.-b.start
    uv,uw,vw=dot(u,v),dot(u,w),dot(v,w)
    uu,vv=a.length_squared,b.length_squared
    d=uu*vv-uv^2
    segment_distance(offset,axis,axis2)=sum(abs2,offset.-clamp(dot(offset,axis)/axis2,0.0,1.0).*axis)
    if d>0
        s,t=(uv*vw-vv*uw)/d,(uu*vw-uv*uw)/d
        0<=s<=1 && 0<=t<=1 && return sum(abs2,w.+s.*u.-t.*v)
    end
    min(segment_distance(w,v,vv),segment_distance(w.+u,v,vv),
        segment_distance(map(-,w),u,uu),segment_distance(v.-w,u,uu))
end

function shell_winding_pack_coils(g,field_coils)
    radius=get(g["magnet_engineering"],"winding_pack_radius_m",nothing)
    radius===nothing && return field_coils
    finite_concept_value(radius) && all(coil->radius>=coil.radius_m,field_coils) ||
        throw(ArgumentError("winding pack radius must enclose the magnetic source core"))
    coils=[CurveCoil(coil.vertices_m;current_A=coil.current_A,radius_m=radius) for coil in field_coils]
    packs=flux_winding_segments.(coils)
    for i in 1:length(packs)-1, j in i+1:length(packs)
        a,b=packs[i],packs[j]
        gap=ntuple(k->max(a.box[k][1]-b.box[k][2],b.box[k][1]-a.box[k][2],0.0),3)
        sum(abs2,gap)>(2radius)^2 && continue
        for x in a.segments, y in b.segments
            winding_pack_segment_distance2(x,y)>(2radius)^2 ||
                throw(DomainError((i,j),"distinct winding pack envelopes intersect"))
        end
    end
    coils
end

function shell_magnet_engineering(g,geometry)
    haskey(g,"radial_build")==haskey(g,"magnet_engineering") ||
        throw(ArgumentError("radial build and magnet engineering require a common physical declaration"))
    haskey(g,"radial_build") || return nothing
    coils=shell_winding_pack_coils(g,shell_curve_coils(g))
    build=shell_radial_build(g,geometry,coils)
    design=g["magnet_engineering"]
    material=design["material"]
    loads=winding_loads(coils,design,build)
    turns=design["turns_per_winding"]
    T=design["operating_temperature_K"]
    reservoir=design["heat_sink_temperature_K"]
    copper=design["copper_fraction"]
    turns isa Integer && turns>0 && 0<T<=reservoir && 0<copper<=1 ||
        throw(DomainError((turns,T,copper),"invalid winding material or thermal data"))
    winding_currents=[abs(c.current_A)/turns for c in coils]
    circuits=get(design,"series_winding_circuits",[[i] for i in eachindex(coils)])
    flat=reduce(vcat,circuits;init=Int[])
    all(x->x isa Integer && !(x isa Bool),flat) && sort(flat)==collect(eachindex(coils)) ||
        throw(ArgumentError("winding circuits must cover every winding exactly once"))
    circuit_currents=map(circuits) do circuit
        currents=winding_currents[circuit]
        !isempty(currents) && all(i->isapprox(i,first(currents);rtol=1e-10),currents) ||
            throw(ArgumentError("series windings must carry the same conductor current"))
        first(currents)
    end
    je=maximum(c->abs(c.current_A)/(π*c.radius_m^2),coils)
    family=material["family"]
    if family=="copper"
        rho=material["resistivity_ohm_m"]
        isfinite(rho) && rho>0 || throw(DomainError(rho,"copper needs a positive operating resistivity"))
        cooling=design["maximum_winding_heat_rejection_W_m3"]
        isfinite(cooling) && cooling>0 || throw(DomainError(cooling,"copper needs a declared winding cooling capacity"))
        ohmic=rho*sum((coil.current_A^2/(copper*π*coil.radius_m^2))*length_m
            for (coil,length_m) in zip(coils,loads.lengths))
        rating=sqrt(cooling*copper/rho)
        return (;loads,build,coils,ohmic,current_density=je,critical_current_rating=rating,
            critical_current_error=(0.0,0.0),refrigeration_ratio=0.0,cold_static_W=0.0)
    end
    fraction=design["superconducting_fraction"]
    0<fraction<=1-copper || throw(DomainError(fraction,"superconductor and stabilizer overfill the winding"))
    T_margin=design["minimum_temperature_margin_K"]
    field_upper=loads.max_field*(1+last(design["field_relative_error"]))
    limit=design["maximum_critical_current_fraction"]
    0<limit<1 && T_margin>0 || throw(DomainError((limit,T_margin),"missing critical-current and temperature reserves"))
    rating=magnet_critical_current(material,field_upper,T+T_margin)*fraction*limit
    voltage=design["maximum_dump_voltage_V"]
    detection=design["detection_time_s"]
    voltage>0 && detection>=0 || throw(DomainError((voltage,detection),"invalid quench circuit ratings"))
    # Bound the discharge time using the full stored energy and the lowest
    # rated dump power among the independent lead circuits.
    table=material["stabilizer"]
    temperatures=Float64.(table["temperature_K"])
    heat=Float64.(table["heat_capacity_J_m3_K"])
    resistivity=Float64.(table["resistivity_ohm_m"])
    length(temperatures)==length(heat)==length(resistivity)>=2 && temperatures[1]==T &&
        temperatures[end]==design["maximum_hotspot_temperature_K"] && all(>(0),diff(temperatures)) &&
        all(>(0),heat) && all(>(0),resistivity) || throw(ArgumentError("stabilizer table must cover the permitted hotspot interval"))
    eta=design["refrigerator_fraction_of_carnot"]
    0<eta<1 && T<reservoir || throw(DomainError(eta,"invalid cryogenic efficiency"))
    # Each independent series string has a pair of optimized normal-metal leads.
    # At the fixed optimum the warm-end conductive flux vanishes.
    # Integrated Ohmic dissipation therefore equals the cold-end lead heat.
    # This identity does not apply to intercepted, gas-cooled or ramped leads.
    lead_W=2sum(circuit_currents)*sqrt(2.44e-8*(reservoir^2-T^2))
    static_W=design["static_leak_W_m2"]*sum(2π*c.radius_m*l for (c,l) in zip(coils,loads.lengths))
    static_W>0 || throw(DomainError(static_W,"cryostat needs declared static heat leak"))
    (;loads,build,coils,ohmic=0.0,current_density=je,critical_current_rating=rating,field_upper,rating_temperature=T+T_margin,
        stabilizer=(;temperatures,heat,resistivity),dump_current=minimum(circuit_currents),
        critical_current_error=Tuple(material["critical_current_relative_error"]),
        refrigeration_ratio=(reservoir/T-1)/eta,cold_static_W=lead_W+static_W,lead_W,static_W,
        lead_electric_W=lead_W,lead_cold_K=T,lead_warm_K=reservoir)
end

function fixed_lead_service_W(m)
    if !hasproperty(m,:lead_W)
        iszero(get(m,:lead_electric_W,0.)) && iszero(get(m,:refrigeration_ratio,0.)) ||
            throw(ArgumentError("missing fixed current-lead model for refrigerated winding"))
        return 0.
    end
    hasproperty(m,:lead_electric_W) && card_number(m.lead_electric_W) && m.lead_electric_W>=0 &&
        m.lead_W==m.lead_electric_W && m.cold_static_W==m.lead_W+m.static_W ||
        throw(ArgumentError("unbound optimized lead heat and electric power"))
    m.lead_electric_W
end

"""Explicit steady refrigerator design for J/K. The heat engine has a separate 295 K sink."""
function benchmark_refrigerator(m,design,mode)
    mode in ("legacy_295","magnet_rated_v1") || throw(ArgumentError("unknown benchmark refrigerator"))
    lead_electric_W=fixed_lead_service_W(m)
    rated=mode=="magnet_rated_v1" && hasproperty(m,:lead_W)
    cold_temperature_K=rated ? design["operating_temperature_K"] : 4.5
    ambient_temperature_K=rated ? design["heat_sink_temperature_K"] : 295.
    cryogenic_second_law_efficiency=rated ? design["refrigerator_fraction_of_carnot"] : .25
    if hasproperty(m,:lead_W)
        all(card_number,(cold_temperature_K,ambient_temperature_K,cryogenic_second_law_efficiency)) &&
            0<cold_temperature_K==m.lead_cold_K<ambient_temperature_K==m.lead_warm_K &&
            ambient_temperature_K>=295. && 0<cryogenic_second_law_efficiency<1 &&
            isapprox(m.refrigeration_ratio,(ambient_temperature_K/cold_temperature_K-1)/cryogenic_second_law_efficiency;
                rtol=1e-12,atol=0.) || throw(ArgumentError("benchmark refrigerator differs from magnet or needs a colder external sink"))
    end
    (;cold_temperature_K,ambient_temperature_K,cryogenic_second_law_efficiency,lead_electric_W,cold_static_heat_W=m.cold_static_W)
end

function bind_winding_observations!(g,magnet,parameter,compute,obs)
    design=g["magnet_engineering"]
    source=design["source"]
    reference(id,unit,value;error=(0.0,0.0))=
        obs(id,parameter(id,unit,value),source;unit,relative=error)
    reference("winding_peak_field","T",magnet.loads.max_field;error=Tuple(design["field_relative_error"]))
    reference("winding_structural_stress","Pa",magnet.loads.max_stress;error=Tuple(design["stress_relative_error"]))
    reference("winding_allowable_stress","Pa",design["allowable_stress_Pa"])
    energy=parameter("winding_stored_magnetic_energy","J",magnet.loads.total_energy)
    obs("winding_stored_magnetic_energy",energy,source;unit="J",relative=(0.0,0.0))
    reference("winding_peak_magnetic_pressure","Pa",magnet.loads.max_field^2/(2BENCHMARK_MU0))
    reference("winding_peak_hoop_stress","Pa",magnet.loads.max_hoop)
    current=parameter("winding_operating_current_density","A/m^2",magnet.current_density)
    obs("winding_operating_current_density",current,source;unit="A/m^2",relative=(0.0,0.0))
    if !hasproperty(magnet,:stabilizer)
        reference("winding_critical_current_rating","A/m^2",magnet.critical_current_rating)
        return
    end
    material=design["material"]
    family=material["family"]
    specification,op=if family=="Nb3Sn"
        (("critical_temperature_K"=>"K","upper_critical_field_T"=>"T","pinning_scale_AT_m2"=>"A*T/m^2"),
            "magnet_nb3sn_critical_density")
    elseif family=="REBCO"
        (("reference_current_density_A_m2"=>"A/m^2","reference_field_T"=>"T","field_exponent"=>"1",
            "reference_temperature_K"=>"K","temperature_scale_K"=>"K"),"magnet_rebco_critical_density")
    else
        throw(ArgumentError("unrecognized superconducting material family $family"))
    end
    refs=["field"=>parameter("critical_surface_field","T",magnet.field_upper),
        "temperature"=>parameter("critical_surface_temperature","K",magnet.rating_temperature)]
    append!(refs,[key=>parameter("conductor_"*key,unit,material[key]) for (key,unit) in specification])
    push!(refs,"superconducting_fraction"=>parameter("winding_superconducting_fraction","1",design["superconducting_fraction"]))
    node(op,unit,args...;factor=1.0)=benchmark_node(op,unit,"scalar",args...;factor)
    jc=compute("magnet_critical_current_density",refs,
        "out"=>node(op,"A/m^2",["\$"*key for (key,_) in refs]...);card_category="magnet_critical_current_density")
    rating=compute("winding_critical_current_rating",["Jc"=>jc,
            "reserve"=>parameter("winding_current_reserve_fraction","1",design["maximum_critical_current_fraction"])],
        "out"=>node("multiply","A/m^2","\$Jc","\$reserve"))
    obs("winding_critical_current_rating",rating,source;unit="A/m^2",relative=magnet.critical_current_error)
    voltage=parameter("winding_dump_voltage","V",design["maximum_dump_voltage_V"])
    dump_current=parameter("winding_dump_current","A",magnet.dump_current)
    dump_time=compute("winding_dump_time",["stored_energy"=>energy,"dump_voltage"=>voltage,"dump_current"=>dump_current],
        "power"=>node("multiply","W","\$dump_voltage","\$dump_current"),
        "time"=>node("divide","s","\$stored_energy","power"),
        "out"=>node("scale","s","time";factor=2.0))
    refs=["current_density"=>current,"dump_time"=>dump_time,
            "copper_fraction"=>parameter("winding_copper_fraction","1",design["copper_fraction"]),
            "detection_time"=>parameter("winding_quench_detection_time","s",design["detection_time_s"])]
    integrand_unit="A^2*s/(m^4*K)"
    integral_unit="A^2*s/m^4"
    table=magnet.stabilizer
    nodes=Pair{String,Dict{String,Any}}[]
    capacity=nothing
    for i in eachindex(table.temperatures)
        for (key,unit,value) in (("temperature_$i","K",table.temperatures[i]),
                ("heat_$i","J/(m^3*K)",table.heat[i]),("resistivity_$i","Ohm*m",table.resistivity[i]))
            push!(refs,key=>parameter("stabilizer_"*key,unit,value))
        end
        push!(nodes,"integrand_$i"=>node("divide",integrand_unit,"\$heat_$i","\$resistivity_$i"))
        i==1 && continue
        push!(nodes,"width_$i"=>node("subtract","K","\$temperature_$i","\$temperature_$(i-1)"),
            "sum_$i"=>node("add",integrand_unit,"integrand_$i","integrand_$(i-1)"),
            "mean_$i"=>node("scale",integrand_unit,"sum_$i";factor=0.5),
            "interval_$i"=>node("multiply",integral_unit,"mean_$i","width_$i"))
        if capacity===nothing
            capacity="interval_$i"
        else
            push!(nodes,"capacity_$i"=>node("add",integral_unit,capacity,"interval_$i"))
            capacity="capacity_$i"
        end
    end
    hotspot=compute("winding_quench_hotspot_index",refs,nodes...,
        "copper_current"=>node("divide","A/m^2","\$current_density","\$copper_fraction"),
        "current_squared"=>node("multiply","A^2/m^4","copper_current","copper_current"),
        "half_dump"=>node("scale","s","\$dump_time";factor=0.5),
        "time"=>node("add","s","\$detection_time","half_dump"),
        "integral"=>node("multiply","A^2*s/m^4","current_squared","time"),
        "out"=>node("divide","1","integral",capacity);card_category="magnet_quench_hotspot_index")
    obs("winding_quench_hotspot_index",hotspot,source;relative=Tuple(design["quench_relative_error"]))
    obs("winding_dump_time",dump_time,source;unit="s",relative=(0.0,0.0))
end
