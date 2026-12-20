# Reference profiles shared by the Stage 9.1 acceptance and discovery seeds.
function stage9_preloaded_pulse(reversed;circuit)
    cfg=deepcopy(reversed)
    cfg["transport"]["parallel_boundary"]="axial_exhaust"
    delete!(cfg["transport"],"bulk")
    # At 0.75 m the nominal static plasma provides 2.350109 MN of pressure
    # force. Balance it against the specified magnetic preload and the mean
    # (-2 MN) of the sinusoidal actuator force. The full varying loads remain
    # in the common mechanical, electrical and loss ledgers during both cycles.
    radial=Dict{String,Any}("liner_thermal_inventory_J"=>1e4,"period_s"=>0.02,
        "cycles"=>2,"drag_N_s_m"=>1e10,"pulse_force_N"=>-4e6,"actuator_efficiency"=>0.8)
    plasma_force=2.35010941543575e6
    mean_pulse_force=radial["pulse_force_N"]/2
    if circuit
        # Use a 1 V swing around the 250 V bias point of the 1.25 MA circuit.
        radial["bias_force_N"]=-(plasma_force-3.75e6+mean_pulse_force)
        radial["coaxial_circuit"]=Dict("initial_current_A"=>1.25e6,"return_radius_m"=>8.0,
            "resistance_ohm"=>2e-4,"bias_voltage_V"=>249.5,"pulse_voltage_V"=>1.0)
    else
        radial["bias_force_N"]=-(plasma_force+6.73605259825685e7+mean_pulse_force)
        radial["frozen_axial_flux"]=true
    end
    cfg["radial_dynamics"]=radial
    cfg
end

function stage91_macro_pulse_config(reversed;circuit)
    cfg=stage9_preloaded_pulse(reversed;circuit)
    radial=cfg["radial_dynamics"]
    radial["step_method"]="implicit_trapezoid"
    radial["drag_N_s_m"]=8e5
    force=circuit ? -13e6 : -24e6
    # Decrease the damping and raise the sinusoidal load while retaining the mean preload.
    radial["bias_force_N"]+=(radial["pulse_force_N"]-force)/2
    radial["pulse_force_N"]=force
    if circuit
        radial["coaxial_circuit"]["bias_voltage_V"]=225.0
        radial["coaxial_circuit"]["pulse_voltage_V"]=50.0
    end
    cfg
end
