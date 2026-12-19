function bind_shell_radiation!(config,field,has_fuel,sol_model,core_seed,
        ue,te_ref,ne,zeff,core_radius,parameter,compute,power_port,integrate,reference_power)
    g=config["geometry"]
    free_free=compute("free_free",["u"=>ue,"ne"=>ne,"Z"=>zeff],
        "weighted_ni"=>benchmark_node("multiply","1/m^3","cells","\$ne","\$Z"),
        "out"=>benchmark_node("optically_thin_bremsstrahlung","W/m^3","cells","\$u","\$ne","weighted_ni");
        card_category="shell_bremsstrahlung",
        model_error=Dict("status"=>"unknown","propagate_in_concept"=>false,
            "basis"=>"Svensson (1982), equations (17) and (19), DOI 10.1086/160082",
            "applicability"=>"Optically thin fully ionized thermal plasma, negligible positrons, 0 < kTₑ/(mₑc²) ≤ 1",
            "unquantified"=>"Optical trapping and deviations from a thermal electron distribution"))
    free_free=reference_power("free_free",free_free)
    power_port("free_free_radiation","electron_energy",free_free,"loss";recovery="first_wall")
    radiation=free_free
    if has_fuel && g["metric"]=="toroidal"
        B0=if haskey(g,"curve_coils")
            abs(shell_midplane_samples(g,[0.0],shell_curve_coils(g))[2,1])
        else
            field
        end
        sync_config=get(config,"synchrotron",Dict())
        sync=compute("synchrotron_radiation_density",
            ["T"=>te_ref,"n"=>ne,"V"=>"parameter:cell_volume",
                "R"=>parameter("synchrotron_major_radius","m",g["major_radius_m"]),
                "a"=>parameter("synchrotron_minor_radius","m",core_radius),
                "k"=>parameter("synchrotron_elongation","1",g["elongation"]),
                "B"=>parameter("synchrotron_axis_field","T",B0),
                "Rw"=>parameter("synchrotron_wall_reflectivity","1",get(sync_config,"wall_reflectivity",0.0))],
            "out"=>benchmark_node("shell_synchrotron","W/m^3","cells","\$T","\$n","\$V","\$R","\$a","\$k","\$B","\$Rw");
            card_category="shell_synchrotron_emission",
            model_error=Dict("status"=>"unknown","propagate_in_concept"=>false,
                "basis"=>"Albajar et al. (2001), DOI 10.1088/0029-5515/41/6/301, and Fidone et al. (2001), DOI 10.1088/0029-5515/41/12/102",
                "applicability"=>"Thermal toroidal emission on the reduced opacity and wall reflection geometry",
                "unquantified"=>"Profile shape, directional wall reflectivity, and spatial radiative transfer"))
        sync=reference_power("synchrotron",sync)
        power_port("synchrotron_radiation","electron_energy",sync,"loss";recovery="first_wall")
        integrate("synchrotron_radiated_power",sync,"W")
        radiation=compute("continuum_radiation",["ff"=>free_free,"sync"=>sync],
            "out"=>benchmark_node("add","W/m^3","cells","\$ff","\$sync"))
    end
    if sol_model!==nothing
        seed_density=compute("core_exhaust_seed_density",["ne"=>ne],
            "out"=>benchmark_node("scale","1/m^3","cells","\$ne";factor=core_seed))
        temperatures=parameter("sol_atomic_temperatures","K",sol_model["table_temperature_K"];shape="vector")
        line_coefficients=parameter("sol_atomic_lines","W*m^3",sol_model["table_line_coefficients_W_m3"];shape="vector")
        lines=compute("core_radiation_from_sol_seed",["te"=>te_ref,"ne"=>ne,"nz"=>seed_density,
            "T"=>temperatures,"L"=>line_coefficients],
            "out"=>benchmark_node("optically_thin_impurity_lines","W/m^3","cells","\$te","\$ne","\$nz","\$T","\$L");
            card_category="shell_impurity_line_emission")
        lines=reference_power("core_radiation_from_sol_seed",lines)
        power_port("exhaust_seed_core_radiation","electron_energy",lines,"loss";recovery="first_wall")
        radiation=compute("seeded_core_radiation",["continuum"=>radiation,"lines"=>lines],
            "out"=>benchmark_node("add","W/m^3","cells","\$continuum","\$lines"))
    end
    if haskey(config,"impurity_lines")
        model=config["impurity_lines"]
        fraction=parameter("trace_impurity_fraction","1",model["electron_fraction"])
        densityZ=compute("trace_impurity_density",["ne"=>ne,"f"=>fraction],
            "out"=>benchmark_node("multiply","1/m^3","cells","\$ne","\$f"))
        knots=parameter("impurity_table_temperatures","K",model["temperature_eV"] .* (BENCHMARK_EV/BENCHMARK_KB);shape="vector")
        coefficient=parameter("impurity_table_line_coefficients","W*m^3",
            model["total_cooling_W_m3"]-model["continuum_cooling_W_m3"];shape="vector")
        lines=compute("impurity_line_emission",["te"=>te_ref,"ne"=>ne,"nz"=>densityZ,"T"=>knots,"L"=>coefficient],
            "out"=>benchmark_node("optically_thin_impurity_lines","W/m^3","cells","\$te","\$ne","\$nz","\$T","\$L");
            card_category="shell_impurity_line_emission")
        lines=reference_power("impurity_line_emission",lines)
        power_port("impurity_line_radiation","electron_energy",lines,"loss";recovery="first_wall")
        integrate("line_radiated_power",lines,"W")
        integrate("free_free_radiated_power",free_free,"W")
        radiation=compute("core_radiation",["continuum"=>radiation,"lines"=>lines],
            "out"=>benchmark_node("add","W/m^3","cells","\$continuum","\$lines"))
    end
    radiated_power=integrate("radiated_power",radiation,"W")
    radiated_power
end
