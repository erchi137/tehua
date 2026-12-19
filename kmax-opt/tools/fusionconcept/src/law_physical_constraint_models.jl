function _register_screening_model(id,category,activation,ports,ranges,unit,comparison,threshold,source,fidelity,validation,f;
        output_factor=ModelInterval(1.0), diagnostics=nothing, automatic=true, threshold_is_rating=true)
    register_physical_constraint!(PhysicalConstraintModel(;id,category,activation,inputs=Dict(ports),
        domain=Dict{String,Tuple{Float64,Float64}}(ranges),unit,comparison,threshold,source,fidelity,
        validation,output_factor,evaluate=f,automatic,diagnostics,threshold_is_rating))
end

const _PHYSICAL_SCREEN_FALLBACKS=Dict("frc_tilt"=>"frc_kinetic_tilt",
    "frc_rotation"=>"frc_diamagnetic_rotation")

let
    positive=(nextfloat(0.0),Inf)
    nonnegative=(0.0,Inf)
    fraction=(0.0,1.0)
    toroidal="toroidal_plasma_current"
    reversed="poloidal_field_reversal"
    mhd="plasma_stability"
    eng="engineering"
    register=_register_screening_model
    register("troyon_beta_n",mhd,[toroidal],
        (toroidal=>"A","volume_beta_toroidal"=>"1","minor_radius"=>"m","toroidal_field"=>"T"),
        (toroidal=>positive,"volume_beta_toroidal"=>nonnegative,"minor_radius"=>positive,"toroidal_field"=>positive),
        "1","<=",3.0,"https://doi.org/10.1088/0741-3335/26/1A/319",
        "empirical ideal-MHD screening for current-carrying closed toroidal flux surfaces",
        "Troyon et al. ideal-MHD cases and reported normalized pressure coefficient",
        x->_interval_like(x[toroidal],1e8)*x["volume_beta_toroidal"]*x["minor_radius"]*x["toroidal_field"]/x[toroidal])
    register("kruskal_shafranov_q95",mhd,[toroidal],
        (toroidal=>"A","q95"=>"1"),(toroidal=>positive,"q95"=>nonnegative),
        "1",">=",2.0,"https://doi.org/10.1063/1.3647567",
        "edge kink necessary screen using measured 95% flux safety factor as edge proxy",
        "published external kink threshold scan; q95 proxy requires an edge equilibrium basis",
        x->x["q95"])
    register("greenwald_density",mhd,[toroidal],
        (toroidal=>"A","line_averaged_electron_density"=>"1/m^3","minor_radius"=>"m"),
        (toroidal=>positive,"line_averaged_electron_density"=>nonnegative,"minor_radius"=>positive),
        "1","<=",1.0,"https://doi.org/10.1088/0029-5515/28/12/009",
        "empirical density screen for a current-carrying closed toroidal plasma",
        "multi-device empirical density limit in Greenwald et al.",
        x->_interval_like(x[toroidal],pi*1e-14)*x["line_averaged_electron_density"]*x["minor_radius"]^2/x[toroidal])
    register("ballooning_s_alpha",mhd,["ideal_ballooning_energy"],
        ("ideal_ballooning_energy"=>"1",),(),"1",">=",0.0,"https://doi.org/10.1103/PhysRevLett.40.396",
        "finite-field-line variational screen of the ideal high-n s-alpha equation",
        "Compare the first-stability boundary with an independent line-following eigenmode calculation",
        x->x["ideal_ballooning_energy"])
    register("sudo_density_limit",mhd,["sudo_density_fraction"],("sudo_density_fraction"=>"1",),(),
        "1","<=",1.0,"https://doi.org/10.1088/0029-5515/30/1/002",
        "Empirical radiation density limit at the represented absorbed power",
        "Applicability requires independent absorbed-power and density-limit evidence for the equilibrium",
        x->x["sudo_density_fraction"])
    register("mercier_local_interchange",mhd,["local_mercier_minimum"],("local_mercier_minimum"=>"1",),(),
        "1",">=",0.0,"https://doi.org/10.1088/1741-4326/ae54ad",
        "Necessary local ideal-MHD interchange condition on declared three-dimensional equilibrium response",
        "Compare shear, magnetic well and geodesic terms to independently resolved finite-beta equilibria",
        x->x["local_mercier_minimum"])
    register("vertical_elongation_stability",mhd,["maximum_stable_elongation"],
        ("maximum_stable_elongation"=>"1","plasma_elongation"=>"1"),
        ("maximum_stable_elongation"=>positive,"plasma_elongation"=>(1.0,Inf)),
        "1",">=","plasma_elongation","https://arxiv.org/abs/1703.07827",
        "axisymmetric resistive-wall elongation fit with prescribed feedback capability",
        "Compare with a free-boundary n=0 mode analysis using the actual conducting wall and feedback",
        x->x["maximum_stable_elongation"];threshold_is_rating=false)
    register("field_ripple_island_screen",mhd,["ripple_overlap_index"],
        ("ripple_overlap_index"=>"1",),("ripple_overlap_index"=>nonnegative,),"1","<=",1.0,
        "https://doi.org/10.1103/PhysRevLett.47.647","stochastic banana-tip overlap on traced toroidal winding fields",
        "Independent fast-ion orbit following with resolved field harmonics and collision effects",
        x->x["ripple_overlap_index"])
    register("magnet_critical_surface",eng,["winding_operating_current_density"],
        ("winding_operating_current_density"=>"A/m^2","winding_critical_current_rating"=>"A/m^2","winding_peak_field"=>"T"),
        ("winding_operating_current_density"=>positive,"winding_critical_current_rating"=>nonnegative,"winding_peak_field"=>positive),
        "A/m^2","<=","winding_critical_current_rating","https://botturl.web.cern.ch/Lu/papers/IEEETAS19_1521-1524_2009.pdf",
        "winding current density at the peak field and required temperature reserve, or at the copper cooling limit",
        "Confirm superconducting performance at the relevant field and strain or measure the copper cooling limit",
        x->x["winding_operating_current_density"];
        diagnostics=x->Dict("winding_peak_field_T"=>x["winding_peak_field"]))
    register("magnet_structural_stress",eng,["winding_structural_stress"],
        ("winding_structural_stress"=>"Pa","winding_allowable_stress"=>"Pa",
            "winding_peak_magnetic_pressure"=>"Pa","winding_peak_hoop_stress"=>"Pa"),
        ("winding_structural_stress"=>nonnegative,"winding_allowable_stress"=>positive),
        "Pa","<=","winding_allowable_stress","https://www.osti.gov/pages/servlets/purl/1559018",
        "winding-integrated Lorentz force and orthogonal magnetic pressure in two support sections",
        "Compare with structural analysis of the actual coil supports, preload and stress concentrations",
        x->x["winding_structural_stress"];
        diagnostics=x->Dict("peak_magnetic_pressure_Pa"=>x["winding_peak_magnetic_pressure"],
            "peak_hoop_stress_Pa"=>x["winding_peak_hoop_stress"]))
    register("magnet_quench_protection",eng,["winding_quench_hotspot_index"],
        ("winding_quench_hotspot_index"=>"1","winding_stored_magnetic_energy"=>"J","winding_dump_time"=>"s"),
        ("winding_quench_hotspot_index"=>nonnegative,"winding_stored_magnetic_energy"=>positive,"winding_dump_time"=>positive),
        "1","<=",1.0,"https://www.osti.gov/pages/servlets/purl/1559018",
        "adiabatic stabilizer current integral and voltage-limited resistive discharge",
        "Independently verify dump circuit, current sharing, normal zone propagation and hot-spot temperature",
        x->x["winding_quench_hotspot_index"];
        diagnostics=x->Dict("stored_magnetic_energy_J"=>x["winding_stored_magnetic_energy"],
            "dump_time_constant_s"=>x["winding_dump_time"]))
    nuclear_source="https://doi.org/10.1016/j.fusengdes.2019.01.141"
    register("magnet_nuclear_heating",eng,["winding_peak_nuclear_heat"],
        ("winding_peak_nuclear_heat"=>"W/m^3",),("winding_peak_nuclear_heat"=>nonnegative,),
        "W/m^3","<=",50.0,nuclear_source,"local winding heating from the layered neutron removal kernel",
        "Independent 3D coupled neutron-gamma transport in the actual layers and penetrations",
        x->x["winding_peak_nuclear_heat"])
    register("divertor_detachment_temperature",eng,["two_zone_target_temperature"],
        ("two_zone_target_temperature"=>"K","maximum_detachment_temperature"=>"K"),
        ("two_zone_target_temperature"=>nonnegative,"maximum_detachment_temperature"=>positive),
        "K","<=","maximum_detachment_temperature","https://pure.mpg.de/pubman/item/item_3356949_4/component/file_3357394/Rozhansky_Multi.pdf",
        "target electron temperature of the steady two-zone radiating exhaust solution",
        "Verify momentum loss, detachment regime and plasma–neutral recycling in an independent SOL calculation",
        x->x["two_zone_target_temperature"])
    register("coil_fast_neutron_fluence",eng,["winding_fast_neutron_fluence"],
        ("winding_fast_neutron_fluence"=>"1/m^2",),("winding_fast_neutron_fluence"=>nonnegative,),
        "1/m^2","<=",1e22,nuclear_source,"high-energy component of integrated winding fluence over declared operation",
        "Independent fluence spectrum and conductor lifetime for the actual winding material",
        x->x["winding_fast_neutron_fluence"])
    register("mirror_interchange",mhd,["open_field_mirror_ratio"],
        ("open_field_mirror_ratio"=>"1","flute_curvature_integral"=>"Pa/(m*T^2)"),
        ("open_field_mirror_ratio"=>(nextfloat(1.0),Inf),),
        "Pa/(m*T^2)",">",0.0,"https://doi.org/10.1017/S0022377826101263",
        "paraxial axisymmetric flute screen from signed pressure-weighted curvature integral",
        "published Rosenbluth–Longmire criterion and gas-dynamic-trap curvature stabilization",
        x->x["flute_curvature_integral"])
    for (id,role,mode) in (("frc_tilt","tilt_growth_rate","n=1 tilt"),("frc_rotation","rotation_growth_rate","n=2 rotation"))
        register(id,mhd,[reversed],(reversed=>"1",role=>"1/s"),(reversed=>(1.0,1.0),),
            "1/s","<=",0.0,"https://doi.org/10.1088/0029-5515/46/1/018",
            "linear signed $mode amplitude-growth limit from independent mode observations or closure",
            "Belova et al. hybrid simulations distinguish mode growth and ion spin-up",
            x->x[role])
    end
    register("frc_kinetic_tilt",mhd,[reversed],
        (reversed=>"1","frc_s_over_e"=>"1","frc_elongation"=>"1"),
        (reversed=>(1.0,1.0),"frc_s_over_e"=>positive,"frc_elongation"=>(nextfloat(1.0),Inf)),
        "1","<=",3.5,"https://doi.org/10.1103/PhysRevE.92.023105",
        "prolate axisymmetric kinetic tilt envelope using peak-density ion skin depth",
        "published hybrid simulations and empirical prolate tilt envelope",
        x->x["frc_s_over_e"];automatic=false)
    register("frc_diamagnetic_rotation",mhd,[reversed],
        (reversed=>"1","ion_rotation_speed"=>"m/s","frc_diamagnetic_speed"=>"m/s","frc_elongation"=>"1"),
        (reversed=>(1.0,1.0),"ion_rotation_speed"=>nonnegative,"frc_diamagnetic_speed"=>positive,
         "frc_elongation"=>(nextfloat(1.0),Inf)),
        "1","<=",1.2,"https://doi.org/10.1088/1741-4326/ac1e5f",
        "conditional prolate n=2 spin-up screen, conservatively taking main-ion rotation speed in the driving direction",
        "rotation to diamagnetic velocity threshold discussed by Gota et al. in the edge bias section",
        x->x["ion_rotation_speed"]/x["frc_diamagnetic_speed"];automatic=false)

    sol_ports=("attached_inter_elm_h_mode"=>"1","target_conducted_power"=>"W",
        "target_peak_radiated_flux"=>"W/m^2","omp_poloidal_field"=>"T",
        "omp_major_radius"=>"m","target_area_expansion"=>"1","target_flux_limit"=>"W/m^2")
    width(x)=_interval_like(x["omp_poloidal_field"],0.00063)*x["omp_poloidal_field"]^(-1.19)
    function peak_flux(x)
        lambda=width(x)
        if lambda isa ModelInterval
            # Reported coefficient/exponent error band enters only the conducted part.
            field=x["omp_poloidal_field"]
            lambda=ModelInterval(0.00055,0.00071)*ModelInterval(field.hi^(-1.11),field.lo^(-1.27))
        end
        x["target_conducted_power"]/(_interval_like(lambda,2pi)*x["omp_major_radius"]*lambda*x["target_area_expansion"]) +
            x["target_peak_radiated_flux"]
    end
    register("divertor_peak_heat_flux",eng,["target_conducted_power"],sol_ports,
        ("attached_inter_elm_h_mode"=>(1.0,1.0),"target_conducted_power"=>nonnegative,
         "target_peak_radiated_flux"=>nonnegative,"omp_poloidal_field"=>(0.15,0.8),
         "omp_major_radius"=>positive,"target_area_expansion"=>positive,"target_flux_limit"=>positive),
        "W/m^2","<=","target_flux_limit","https://doi.org/10.1088/0029-5515/53/9/093031",
        "Eich regression 14; attached inter-ELM exponential SOL with projected wetted area and radiative peak added",
        "six-machine regression and ITER divertor target high-heat-flux qualification",
        peak_flux;diagnostics=x->Dict("lambda_q_m"=>width(x)))
    register("partially_detached_target_load",eng,["sol_exhaust_power"],
        ("sol_exhaust_power"=>"W","sol_radiation_fraction"=>"1","effective_target_heat_area"=>"m^2","target_flux_limit"=>"W/m^2"),
        ("sol_exhaust_power"=>nonnegative,"sol_radiation_fraction"=>fraction,"effective_target_heat_area"=>positive,
         "target_flux_limit"=>positive),
        "W/m^2","<=","target_flux_limit","https://pure.mpg.de/pubman/item/item_3356949_4/component/file_3357394/Rozhansky_Multi.pdf",
        "conditional 1D power-to-peak screen with effective area for an assumed partially detached branch",
        "effective area calibrated to the declared SOL reference, which includes outer-target radiative loading; linear scaling is conditional on the branch",
        x->(_interval_like(x["sol_radiation_fraction"],1.0)-x["sol_radiation_fraction"])*
            x["sol_exhaust_power"]/x["effective_target_heat_area"];
        diagnostics=x->begin
            unmitigated=x["sol_exhaust_power"]/x["effective_target_heat_area"]
            required=unmitigated>0 ? max(0.0,1-x["target_flux_limit"]/unmitigated) : 0.0
            Dict("divertor_unmitigated_flux_W_m2"=>unmitigated,
                "divertor_required_radiation_fraction"=>required,
                "divertor_radiation_fraction_headroom"=>x["sol_radiation_fraction"]-required,
                "divertor_peak_sample_sol_power_W"=>x["sol_exhaust_power"])
        end)
    register("helium_ash_dilution",eng,["helium_ash_density"],
        ("helium_ash_density"=>"1/m^3","electron_density"=>"1/m^3","helium_ash_charge_fraction_limit"=>"1"),
        ("helium_ash_density"=>nonnegative,"electron_density"=>positive,"helium_ash_charge_fraction_limit"=>fraction),
        "1","<=","helium_ash_charge_fraction_limit","https://doi.org/10.1088/1741-4326/acf3fb",
        "fully ionized helium charge fraction from quasi-neutrality",
        "independent quasineutrality identity and published ash/fuel balance",
        x->_interval_like(x["electron_density"],2.0)*x["helium_ash_density"]/x["electron_density"])
    register("core_radiation_balance",eng,["core_impurity_radiation_power"],
        ("core_impurity_radiation_power"=>"W","core_other_radiation_power"=>"W",
         "core_heating_power"=>"W","core_transport_reserve"=>"W"),
        ("core_impurity_radiation_power"=>nonnegative,"core_other_radiation_power"=>nonnegative,
         "core_heating_power"=>positive,"core_transport_reserve"=>nonnegative),
        "W",">=",0.0,"https://doi.org/10.1088/1741-4326/ABBF35",
        "core heat balance with independently supplied line and continuum radiation and transport reserve",
        "independent balance identity from sources and losses",
        x->x["core_heating_power"]-x["core_impurity_radiation_power"]-x["core_other_radiation_power"]-x["core_transport_reserve"])
    register("tritium_breeding_ratio",eng,["tritium_burn_rate"],
        ("tritium_burn_rate"=>"1/s","tritium_breeding_rate"=>"1/s","required_tbr"=>"1"),
        ("tritium_burn_rate"=>positive,"tritium_breeding_rate"=>nonnegative,"required_tbr"=>(1.0,Inf)),
        "1",">=","required_tbr","https://doi.org/10.1088/1741-4326/ABBF35",
        "effective delivered breeding divided by tritium consumption",
        "published fuel-cycle inventory and self-sufficiency assessment",
        x->x["tritium_breeding_rate"]/x["tritium_burn_rate"])
    register("neutron_wall_load",eng,["first_wall_neutron_power"],
        ("first_wall_neutron_power"=>"W","first_wall_area"=>"m^2","neutron_peak_to_mean"=>"1","neutron_wall_limit"=>"W/m^2"),
        ("first_wall_neutron_power"=>nonnegative,"first_wall_area"=>positive,
         "neutron_peak_to_mean"=>(1.0,Inf),"neutron_wall_limit"=>positive),
        "W/m^2","<=","neutron_wall_limit","https://doi.org/10.1080/15361055.2022.2151818",
        "area-average incident neutron loading times independently supplied peaking factor",
        "area integral reconstructs incident wall power; separate neutronics inputs carry transport uncertainty",
        x->x["first_wall_neutron_power"]/x["first_wall_area"]*x["neutron_peak_to_mean"])
    register("volumetric_neutron_wall_load",eng,["first_wall_neutron_power"],
        ("first_wall_neutron_power"=>"W","ray_wall_peak"=>"W/m^2","neutron_wall_limit"=>"W/m^2"),
        ("first_wall_neutron_power"=>nonnegative,"ray_wall_peak"=>nonnegative,"neutron_wall_limit"=>positive),
        "W/m^2","<=","neutron_wall_limit",nuclear_source,"3D volumetric source and visible first-wall surface quadrature",
        "Compare wall incident flux with an independently resolved mesh tally and angular convergence",
        x->x["ray_wall_peak"];automatic=false)
end
