function bind_shell_current_drive!(config,plant,has_fuel,x_core,v,volume,ue,ui,line_density,
        thermal_collision,parameter,compute,average,obs,boundary,power_port)
    g=config["geometry"]
    n=length(v)
    thermal_args=["\$"*first(binding) for binding in thermal_collision]
    current=get(g,"plasma_current_A",0.0)
    bootstrap_source=nothing
    if has_fuel && current>0
        major=g["major_radius_m"]
        drive=get(config,"current_drive",Dict())
        gamma=get(drive,"efficiency_1e20_A_W_m2",0.3)
        gamma>0 && isfinite(gamma) || throw(ArgumentError("invalid current drive efficiency"))
        if haskey(drive,"bootstrap_pressure_coefficient")
            haskey(drive,"bootstrap_fraction") && throw(ArgumentError("bootstrap current needs one source"))
            coefficient=drive["bootstrap_pressure_coefficient"]
            isfinite(coefficient) && 0<coefficient<=1 || throw(ArgumentError("invalid bootstrap pressure coefficient"))
            a,elongation=g["radius_m"],g["elongation"]
            Bp=BENCHMARK_MU0*current/(2π*a*sqrt((1+elongation^2)/2))
            profile=compute("bootstrap_thermal_pressure",["e"=>ue,"i"=>ui],
                "sum"=>benchmark_node("add","J/m^3","cells","\$e","\$i"),
                "out"=>benchmark_node("scale","Pa","cells","sum";factor=2/3))
            mean=average("bootstrap_mean_pressure",profile,"Pa")
            edge=compute("bootstrap_edge_pressure",["p"=>profile,"v"=>"parameter:cell_volume",
                    "w"=>parameter("bootstrap_edge_weight","1/m^3",[zeros(n-1);1/last(v)];shape="cells")],
                "cell"=>benchmark_node("multiply","Pa/m^3","cells","\$p","\$w"),
                "out"=>benchmark_node("cell_integral","Pa","scalar","cell","\$v"))
            factor=parameter("bootstrap_pressure_to_fraction","1/Pa",coefficient*sqrt(a/major)*2BENCHMARK_MU0/Bp^2)
            bootstrap_source=compute("bootstrap_pressure_fraction",["p"=>mean,"edge"=>edge,"scale"=>factor],
                "gradient"=>benchmark_node("subtract","Pa","scalar","\$p","\$edge"),
                "out"=>benchmark_node("multiply","1","scalar","gradient","\$scale"))
            obs("bootstrap_pressure_fraction",bootstrap_source,
                "Pressure-gradient bootstrap scaling https://www.osti.gov/servlets/purl/10167485";unit="1",bounds=(0.0,0.0))
            share=compute("externally_driven_current_fraction",["f"=>bootstrap_source,
                    "zero"=>parameter("bootstrap_zero","1",0.0),"one"=>parameter("bootstrap_one","1",1.0)],
                "positive"=>benchmark_node("maximum","1","scalar","\$f","\$zero"),
                "bounded"=>benchmark_node("minimum","1","scalar","positive","\$one"),
                "out"=>benchmark_node("subtract","1","scalar","\$one","bounded"))
        else
            bootstrap=get(drive,"bootstrap_fraction",0.0)
            0<=bootstrap<1 || throw(ArgumentError("invalid prescribed bootstrap fraction"))
            share=parameter("externally_driven_current_fraction","1",1-bootstrap)
        end
        weights=(1 .- x_core.^2).^get(get(g,"toroidal_equilibrium",Dict()),"current_profile_exponent",1.0)
        profile=current.*weights./dot(weights,v./(2π*major))
        external_density=compute("external_toroidal_current_density",["f"=>share,
                "j"=>parameter("external_toroidal_current_density_reference","A/m^2",profile;shape="cells")],
            "out"=>benchmark_node("multiply","A/m^2","cells","\$j","\$f"))
        ohmic=compute("spitzer_resistive_heating",[thermal_collision;
                "j"=>external_density],
            "out"=>benchmark_node("shell_spitzer_heating","W/m^3","cells",thermal_args...,"\$j");card_category="shell_spitzer_resistive_heating")
        noninductive=get(drive,"noninductive",plant!==nothing)
        if noninductive
            demand=compute("current_drive_delivered_density",["n"=>line_density,"f"=>share,
                    "c"=>parameter("current_drive_density_scale","W",current*major/gamma),
                    "n0"=>parameter("current_drive_reference_density","1/m^3",1e20),
                    "v"=>"parameter:volume",
                    "w"=>parameter("current_drive_deposition_shape","1",volume.*weights./dot(weights,v);shape="cells"),
                    "ohm"=>ohmic],
                "normalized"=>benchmark_node("divide","1","scalar","\$n","\$n0"),
                "request"=>benchmark_node("multiply","W","scalar","normalized","\$c"),
                "power"=>benchmark_node("multiply","W","scalar","request","\$f"),
                "density"=>benchmark_node("divide","W/m^3","scalar","power","\$v"),
                "deposition"=>benchmark_node("multiply","W/m^3","cells","density","\$w"),
                "out"=>benchmark_node("maximum","W/m^3","cells","deposition","\$ohm"))
            extra=compute("nonresistive_current_drive_heating",["total"=>demand,"ohm"=>ohmic],
                "out"=>benchmark_node("subtract","W/m^3","cells","\$total","\$ohm"))
            port=boundary("noninductive_current_drive","input")
            power_port("ohmic_plasma_heating","electron_energy",ohmic,"input";port)
            power_port("current_drive_plasma_heating","electron_energy",extra,"input";port)
        else
            power_port("ohmic_plasma_heating","electron_energy",ohmic,"input")
        end
    end
    bootstrap_source
end
