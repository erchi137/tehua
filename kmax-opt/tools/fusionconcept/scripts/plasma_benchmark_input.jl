using FusionConceptStage01: BENCHMARK_EV, BENCHMARK_KB, BENCHMARK_MU0, BENCHMARK_U,
    benchmark_node, benchmark_annular_power_density, benchmark_atomic_cx_rate,
    benchmark_open_profile, benchmark_radial_atomic_neutrals, benchmark_throat_density_ratio,
    plasma_shell_input, rigid_rotor_pressure_shape, rigid_rotor_flux, rigid_rotor_shape, radial_orbit_interval, radial_transit_time
using LinearAlgebra: dot

# Legacy benchmark comparison. Open constructors do not supply this closure.
function ipb98_benchmark_exhaust!(config,scenario,geometry,line_density,ue,ui,radiation,
        parameter,compute,integrate,power_port)
    g,p=config["geometry"],config["plasma"]
    # IPB98(y,2) uses power loss including core radiation. Invert
    # W=C P^0.31 to obtain the instantaneous total loss. Subtract
    # the explicit core radiation before assigning exhaust.
    volume=sum(geometry.volumes_m3)
    elongation=volume/(2π^2*g["major_radius_m"]*g["radius_m"]^2)
    c=0.0562*(g["plasma_current_A"]/1e6)^0.93*g["external_field_T"]^0.15*p["ion_mass_u"]^0.19*
        g["major_radius_m"]^1.97*(g["radius_m"]/g["major_radius_m"])^0.58*elongation^0.78
    energy_scale=parameter("ipb98_energy_at_1MW","J",c*1e6*scenario["confinement"])
    density_scale=parameter("ipb98_density_scale","1/m^3",1e19)
    mw=parameter("one_megawatt","W",1e6)
    u=compute("thermal_energy_density",["e"=>ue,"i"=>ui],
        "out"=>benchmark_node("add","J/m^3","cells","\$e","\$i"))
    W=integrate("thermal_energy",u,"J")
    invtau=compute("ipb98_exhaust_frequency",["u"=>W,"s"=>energy_scale,"mw"=>mw,"pr"=>radiation,
            "n"=>line_density,"n0"=>density_scale],
        "n19"=>benchmark_node("divide","1","scalar","\$n","\$n0"),
        "dens"=>benchmark_node("dimensionless_power","1","scalar","n19";factor=0.41),
        "Wscale"=>benchmark_node("multiply","J","scalar","\$s","dens"),
        "normal"=>benchmark_node("divide","1","scalar","\$u","Wscale"),
        "fit"=>benchmark_node("dimensionless_power","1","scalar","normal";factor=1/0.31),
        "loss"=>benchmark_node("multiply","W","scalar","fit","\$mw"),
        "sol"=>benchmark_node("subtract","W","scalar","loss","\$pr"),
        "out"=>benchmark_node("divide","1/s","scalar","sol","\$u"))
    exhausts=map((("electron",ue),("ion",ui))) do (id,e)
        rate=compute(id*"_bulk_exhaust",["u"=>e,"f"=>invtau],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$u","\$f"))
        power_port(id*"_separatrix_exhaust",id*"_energy",rate,"loss")
        rate
    end
    haskey(config,"sol_screen") || return nothing
    density=compute("total_separatrix_exhaust_density",["e"=>first(exhausts),"i"=>last(exhausts)],
        "out"=>benchmark_node("add","W/m^3","cells","\$e","\$i"))
    return integrate("total_separatrix_exhaust",density,"W")
end

plasma_benchmark_input(config,scenario)=plasma_shell_input(config,scenario;
    benchmark_exhaust=ipb98_benchmark_exhaust!)
