function vacuum_sol_geometry_digest(g,target)
    equilibrium=g["toroidal_equilibrium"]
    geometry=Dict{String,Any}(k=>g[k] for k in ("radius_m","major_radius_m","elongation","triangularity") if haskey(g,k))
    surfaces=get(equilibrium,"vacuum_flux_surfaces",nothing)
    surfaces===nothing || (geometry["surfaces"]=filter(p->first(p)!="source",surfaces))
    geometry["winding"]=winding_geometry_identity(canonical_winding.(shell_curve_coils(g)))
    if haskey(g,"first_wall_radius_m") || haskey(get(g,"radial_build",Dict()),"sol_m")
        geometry["first_wall_radius_m"]=vacuum_first_wall_radius(g)
    end
    geometry["collector"]=Dict(k=>target[k] for k in ("incidence_angle_rad","flux_expansion","open_field_surface") if haskey(target,k))
    discovery_contract_digest(geometry)
end

function vacuum_sol_connection(g,target,model)
    connection=get(model,"vacuum_open_connection",nothing)
    connection===nothing && throw(DomainError(g["metric"],
        "vacuum toroidal exhaust requires a referenced open field-line connection to the collector"))
    connection isa AbstractDict || throw(ArgumentError("vacuum SOL connection must be a table"))
    source=get(connection,"source","")
    source isa AbstractString && (startswith(source,"https://") || startswith(source,"doi:")) ||
        throw(ArgumentError("vacuum toroidal SOL connection needs a reference source"))
    digest=get(connection,"geometry_sha256",nothing)
    digest==vacuum_sol_geometry_digest(g,target) ||
        throw(DomainError(digest,"vacuum SOL connection belongs to a different field or collector"))
    area,length_m=get(connection,"upstream_area_m2",nothing),get(connection,"connection_length_m",nothing)
    all(x->finite_concept_value(x) && x>0,(area,length_m)) ||
        throw(ArgumentError("vacuum SOL connection needs positive area and length"))
    (;area,length_m,source,parallel_target_area=nothing,area_error=nothing,length_error=nothing,target_area_error=nothing)
end

const NATIVE_VACUUM_SOL_GAP="Native vacuum field-line tracing covers a finite launch grid. Finite-beta equilibrium deformation, 3D cross-field drifts and coupled neutral transport remain unquantified. The collector footprint and detachment require independent 3D verification such as EMC3-EIRENE."

function native_vacuum_sol_connection(result)
    relative(range,value)=(min(0.0,first(range)/value-1),max(0.0,last(range)/value-1))
    (;result...,source="Native 3D Biot–Savart tracing to the declared material envelope",
        area_error=relative(result.area_range,result.area),
        target_area_error=relative(result.target_area_range,result.parallel_target_area),
        length_error=relative(result.length_range,result.length_m))
end

function bind_two_zone_exhaust!(g,geometry,target,model,ne,mi,field,sol_power,outflows,
        parameter,compute,power_port,boundary,obs;coil,open_sol,bulk,traced,radial_volume_ratio=nothing)
    maximum_detachment=model["maximum_detached_temperature_eV"]*BENCHMARK_EV/BENCHMARK_KB
    knots=model["table_temperature_K"]
    !isempty(knots) && isfinite(maximum_detachment) && first(knots)<maximum_detachment ||
        throw(ArgumentError("SOL cooling table must start below the detachment temperature limit"))
    incidence=target["incidence_angle_rad"]
    expansion=target["flux_expansion"]
    0<incidence<=π/2 && expansion>=1 || throw(DomainError(incidence,"invalid target angle or flux expansion"))
    connection=traced===nothing ? nothing : traced.connection
    upstream_area,length_m,upstream_density=if open_sol
        inner=bulk=="gas_dynamic" ? 0.0 : g["closed_radius_m"]
        outer=get(g,"axial_exhaust_radius_m",last(geometry.edges))
        areas=2π.*diff(geometry.edges.^2).*(inner .< geometry.centers .< outer)
        sum(areas)>0 || throw(ArgumentError("open two-zone exhaust needs a nonempty throat"))
        ratios=coil===nothing ? fill(g["mirror_ratio"],length(areas)) : coil.ratios
        throat=sum(areas[i]/ratios[i] for i in eachindex(areas) if areas[i]>0)
        length_m=coil===nothing ? g["length_m"]/2 : dot(areas,coil.connection_length)/sum(areas)
        measured=get(model,"vacuum_open_connection",nothing)
        if measured isa AbstractDict && get(measured,"method","")=="l5_axial_wall_connections_v1"
            value=measured["connection_length_m"]
            span=measured["sampled_length_range_m"]
            err=measured["maximum_refinement_difference_m"]
            length(span)==2 && all(finite_concept_value,[value;span;err]) &&
                0<span[1]<=value<=span[2] && 0<=err<0.01span[1] ||
                throw(ArgumentError("invalid paired L5 axial connection observation"))
            length_m=value
        end
        weights=parameter("collector_flux_tube_density_weights","1/m^3",areas./(sum(areas).*geometry.volumes_m3);shape="cells")
        density=compute("collector_upstream_density",["n"=>ne,"w"=>weights,"v"=>"parameter:cell_volume"],
            "weighted"=>benchmark_node("multiply","1/m^6","cells","\$n","\$w"),
            "out"=>benchmark_node("cell_integral","1/m^3","scalar","weighted","\$v"))
        (throat,length_m,density)
    elseif connection!==nothing
        (connection.area,connection.length_m,ne)
    else
        R,a,elongation=g["major_radius_m"],g["radius_m"],g["elongation"]
        Bp=BENCHMARK_MU0*g["plasma_current_A"]/(2π*a*sqrt((1+elongation^2)/2))
        0.15<=Bp<=0.8 || throw(DomainError(Bp,"upstream field leaves Eich target-width support"))
        length_m=if haskey(g,"curve_coils")
            Physics.trace_toroidal_surface(shell_curve_coils(g),0.97a,R,elongation,Bp,a).connection_length
        else
            π*a*field/Bp
        end
        (2π*R*0.00063*Bp^(-1.19),length_m,ne)
    end
    function current_area(id,value)
        reference=parameter(id,"m^2",value)
        radial_volume_ratio===nothing && return reference
        # Homologous transverse motion keeps the declared flux expansion and incidence fixed.
        compute(id*"_current",["reference"=>reference,"volume_ratio"=>radial_volume_ratio],
            "out"=>benchmark_node("multiply","m^2","scalar","\$reference","\$volume_ratio"))
    end
    parallel_area=if connection!==nothing && connection.parallel_target_area!==nothing
        connection.parallel_target_area*expansion
    else
        upstream_area*expansion
    end
    target_area=current_area("two_zone_projected_target_area",parallel_area/sin(incidence))
    conductivity=parameter("sol_reference_conductivity","W/(m K)",model["reference_conductivity_W_m_K"])
    if haskey(model,"mirror_flux_tube")
        profile=model["mirror_flux_tube"]
        g["metric"]=="toroidal" && length(profile)>=3 && isodd(length(profile)) &&
            all(x->finite_concept_value(x) && x>0,profile) && profile[(length(profile)+1)÷2]==1 ||
            throw(ArgumentError("invalid normalized mirror flux tube at the toroidal exhaust"))
        # A(s)*B(s) is constant. Integrating the existing Spitzer law at
        # fixed conducting power gives A_up*∫ds/A(s)/L = mean(B/B_up).
        # Keep the geometric length and target area in the radiation and
        # sheath closures. Only the integrated conductive resistance changes.
        resistance=(sum(profile)-(first(profile)+last(profile))/2)/(length(profile)-1)
        ratio=parameter("mirror_tube_relative_conductive_resistance","1",resistance)
        conductivity=compute("mirror_tube_conductivity",["uniform"=>conductivity,"resistance"=>ratio],
            "out"=>benchmark_node("divide","W/(m K)","scalar","\$uniform","\$resistance"))
    end
    refs=["ne"=>upstream_density,"power"=>sol_power,"length"=>parameter("sol_connection_length","m",length_m),
        "upstream"=>current_area("two_zone_upstream_area",upstream_area),"target"=>target_area,
        "fz"=>parameter("sol_impurity_fraction","1",model["impurity_fraction"]),
        "neutral"=>parameter("sol_neutral_density","1/m^3",model["neutral_density_m3"]),
        "cx"=>parameter("sol_charge_exchange","m^2",model["momentum_cross_section_m2"]),
        "rad_length"=>parameter("sol_radiating_length_fraction","1",model["radiating_length_fraction"]),
        "mass"=>mi,"conductivity"=>conductivity,
        "reference_t"=>parameter("sol_conductivity_reference_temperature","K",model["conductivity_reference_temperature_K"]),
        "flux_limit"=>parameter("sol_free_streaming_fraction","1",model["free_streaming_fraction"]),
        "sheath"=>parameter("sol_sheath_energy_transmission","1",model["sheath_energy_transmission"]),
        "T"=>"parameter:sol_atomic_temperatures","L"=>"parameter:sol_atomic_lines",
        "parallel_area"=>current_area("two_zone_parallel_target_area",parallel_area)]
    arguments=["\$"*key for (key,_) in refs]
    scalar_density=if open_sol
        upstream_density
    else
        endpoint=benchmark_node("boundary_cell","1/m^3","scalar","\$ne")
        endpoint["edge"]="outer"
        compute("sol_upstream_electron_density",["ne"=>upstream_density],"out"=>endpoint)
    end
    fraction=compute("two_zone_sol_radiation_fraction",refs,
        "out"=>benchmark_node("shell_sol_fraction","1","scalar",arguments...);
        card_category="shell_sol_radiated_fraction",
        available_context_ports=["sol_upstream_electron_density"=>scalar_density])
    fraction=compute("bounded_sol_radiation_fraction",["f"=>fraction],
        "out"=>benchmark_node("shell_checked_fraction","1","scalar","\$f"))
    state=compute("two_zone_sol_state",[refs;"fraction"=>fraction],
        "out"=>benchmark_node("shell_sol_state_for_fraction","1","scalar",arguments...,"\$fraction"))
    obs("two_zone_target_temperature",state,model["source"];unit="K",diagnostic="target_temperature_K",
        relative=Tuple(model["target_temperature_relative_error"]))
    for (role,diagnostic) in (("sol_upstream_temperature","upstream_temperature_K"),
            ("sol_upstream_density","upstream_density_m3"),("sol_upstream_total_pressure","upstream_pressure_Pa"),
            ("sol_target_total_pressure","target_pressure_Pa"),("sol_parallel_heat_flux","parallel_heat_flux_W_m2"),
            ("sol_target_ion_flux","target_ion_flux_m2_s"),("sol_target_density","target_density_m3"),
            ("sol_neutral_drag","neutral_drag"))
        obs(role,state,model["source"];unit=Physics._SOL_DIAGNOSTIC_UNITS[diagnostic],
            diagnostic,bounds=(0.0,0.0))
    end
    for (role,ref,unit) in (("sol_connection_length","length","m"),("sol_upstream_area","upstream","m^2"),
            ("sol_parallel_target_area","parallel_area","m^2"),("sol_impurity_fraction","fz","1"),
            ("sol_neutral_density","neutral","1/m^3"),("sol_radiating_length_fraction","rad_length","1"),
            ("sol_sheath_energy_transmission","sheath","1"))
        from_connection=connection!==nothing && ref in ("length","upstream","parallel_area")
        source=from_connection ? connection.source : model["source"]
        relative=if from_connection
            ref=="length" ? connection.length_error :
                ref=="parallel_area" ? connection.target_area_error : connection.area_error
        end
        obs(role,only(v for (k,v) in refs if k==ref),source;unit,relative)
    end
    obs("sol_ion_mass",mi,model["source"];unit="kg",bounds=(0.0,0.0))
    obs("sol_boltzmann_constant",parameter("sol_boltzmann_constant","J/K",BENCHMARK_KB),
        "SI definition of the Boltzmann constant";unit="J/K",bounds=(0.0,0.0))
    obs("maximum_detachment_temperature",parameter("maximum_detachment_temperature","K",
        maximum_detachment),model["source"];
        unit="K",bounds=(0.0,0.0))
    rehit=get(model,"target_radiation_fraction",0.0)
    0<=rehit<1 || throw(DomainError(rehit,"invalid SOL radiative return to the target"))
    one=parameter("sol_total_power_fraction","1",1.0)
    away_fraction=if iszero(rehit)
        fraction
    else
        returned=parameter("sol_target_radiation_return_fraction","1",rehit)
        obs("sol_target_radiation_return_fraction",returned,model["source"];unit="1",bounds=(0.0,0.0))
        escaping=compute("sol_radiation_away_from_target",["f"=>fraction,"r"=>returned,
                "one"=>one],
            "elsewhere"=>benchmark_node("subtract","1","scalar","\$one","\$r"),
            "out"=>benchmark_node("multiply","1","scalar","elsewhere","\$f"))
        escaping
    end
    target_flux=compute("sol_target_total_heat_flux",["P"=>sol_power,"A"=>target_area,"f"=>away_fraction,"one"=>one],
        "fraction"=>benchmark_node("subtract","1","scalar","\$one","\$f"),
        "arriving"=>benchmark_node("multiply","W","scalar","\$P","fraction"),
        "out"=>benchmark_node("divide","W/m^2","scalar","arriving","\$A"))
    obs("sol_target_peak_heat_flux",target_flux,model["source"];unit="W/m^2",
        relative=Tuple(model["footprint_relative_error"]))
    port_rad=boundary("sol_impurity_radiation","loss")
    port_target=boundary("conducted_target_heat","loss")
    for (id,total) in zip(("electron","ion"),outflows)
        radiation=compute(id*"_sol_radiation",["p"=>total,"f"=>away_fraction],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$p","\$f"))
        conducted=compute(id*"_target_conduction",["p"=>total,"r"=>radiation],
            "out"=>benchmark_node("subtract","W/m^3","cells","\$p","\$r"))
        power_port(id*"_sol_radiation",id*"_energy",radiation,"loss";port=port_rad,recovery="first_wall")
        power_port(id*"_target_conduction",id*"_energy",conducted,"loss";port=port_target,recovery="target")
    end
    (;fraction=away_fraction,area=target_area)
end
