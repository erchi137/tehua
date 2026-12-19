function shell_cycle_period(spec,duration_s)
    period=Float64(spec["period_s"])
    cycles=spec["cycles"]
    isfinite(period) && period/4>0 && cycles isa Integer && !(cycles isa Bool) && cycles>=2 &&
        isapprox(period*cycles,duration_s;rtol=1e-12,atol=0) ||
        throw(ArgumentError("the declared radial cycle must cover the complete audit window"))
    period
end

function shell_cycle_contract(spec,run)
    period=shell_cycle_period(spec,run["duration_s"])
    phase_lengths=period/(4run["step_s"])
    isapprox(phase_lengths,round(phase_lengths);atol=1e-12,rtol=0) && phase_lengths>=1 ||
        throw(ArgumentError("every radial cycle phase edge must be on the time grid"))
    Dict("cycles"=>spec["cycles"],"phase_edges_s"=>[period*j/4 for j in 0:4],
        "phase_names"=>["preparation","operation","recovery","reset"])
end

function shell_radial_meter_parameters(parameters)
    available=Set(row["id"] for row in parameters)
    controls=("radial_bias_force","radial_force_amplitude","radial_period","radial_bias_voltage","radial_voltage_amplitude")
    services=("radial_reference_radius","radial_axial_energy_reference","radial_drag","radial_zero_force","radial_inductance_scale",
        "radial_force_inductance_scale","radial_return_radius","radial_current_scale_squared","radial_current_scale")
    (;controls=[id for id in controls if id in available],services=[id for id in services if id in available])
end

"""Radial work and coaxial co-energy on a common lumped liner force balance."""
function bind_shell_compression!(spec,g,geometry,field,ue,ui,scalar_store,parameter,compute,
        process,boundary,integrate,obs,energy_offsets;recovery=nothing,module_limit=nothing)
    g["metric"]=="cylindrical" || throw(ArgumentError("radial motion requires cylindrical volume and area measures"))
    radius=last(geometry.edges)
    drag=Float64(spec["drag_N_s_m"])
    isfinite(drag) && drag>0 || throw(ArgumentError("radial liner drag must be strictly positive"))
    drive_speed=max(abs(spec["bias_force_N"]),abs(spec["bias_force_N"]+spec["pulse_force_N"]))/drag
    # Solve for the displacement so sub-nanometre accepted increments can
    # be balanced without subtracting two independently rounded bore radii.
    # Resolve its rate at the applied force/drag scale. The independent
    # inventory reference and the DAE acceptance tolerance are unchanged.
    displacement=scalar_store("liner_displacement","geometry_displacement","m",0.0;
        region="radial_liner",domain="signed",lower_bound=nextfloat(-radius),
        rate_scale=isfinite(drive_speed) && drive_speed>0 ? drive_speed : nothing)
    liner=scalar_store("liner_heat","energy","J",spec["liner_thermal_inventory_J"];region="radial_liner")
    p(id,units,value)=parameter("radial_"*id,units,value)
    function x(id,op,unit,refs...;factor=1.0)
        inputs=["x$i"=>ref for (i,ref) in enumerate(refs)]
        compute("radial_"*id,inputs,
            "out"=>benchmark_node(op,unit,"scalar",("\$x$i" for i in eachindex(refs))...;factor))
    end
    reference=p("reference_radius","m",radius)
    r=x("radius","add","m",reference,displacement)
    stretch=x("radius_ratio","divide","1",r,reference)
    x("volume_ratio","multiply","1",stretch,stretch)
    function exchange(id,from,to,power)
        process(id,"internal_exchange",[(from,-1.0,"1"),(to,1.0,"1")],["p"=>power],
            "out"=>benchmark_node("scale","W","scalar","\$p"))
    end
    function port(id,store,power,use;category="heat")
        sign=use=="input" ? 1.0 : -1.0
        process(id*"_port","external_boundary",[(store,sign,"1")],["p"=>power],
            "out"=>benchmark_node("scale","W","scalar","\$p");boundary_id=boundary(id,use;category))
    end
    measure="parameter:cell_volume"
    electron=integrate("compression_electron_energy",ue,"J")
    ion=integrate("compression_ion_energy",ui,"J")
    thermal=x("thermal_energy","add","J",electron,ion)
    pressure_force=x("pressure_force","scale","N",x("energy_per_radius","divide","N",thermal,r);factor=4/3)
    damping=p("drag","N*s/m",drag)
    envelope=x("phase","shell_periodic_envelope","1","time",p("period","s",spec["period_s"]))
    zero_force=p("zero_force","N",0.0)
    fdrive=x("drive_force","add","N",p("bias_force","N",spec["bias_force_N"]),
        x("pulse_force","multiply","N",envelope,p("force_amplitude","N",spec["pulse_force_N"])))
    axial_force=zero_force
    if get(spec,"frozen_axial_flux",false)
        axial_energy=field^2*sum(geometry.volumes_m3)/(2BENCHMARK_MU0)
        # Retain millijoule increments near a turning point without subtracting
        # two independently rounded multi-megajoule states in the balance.
        az=scalar_store("compressed_axial_field","energy","J",0.0;region="radial_liner",
            domain="signed",lower_bound=nextfloat(-axial_energy),scale=axial_energy)
        total=x("axial_energy","add","J",p("axial_energy_reference","J",axial_energy),az)
        energy_offsets["compressed_axial_field"]="radial_axial_energy_reference"
        axial_force=x("axial_field_force","scale","N",x("axial_energy_per_radius","divide","N",total,r);factor=2.0)
    end
    pinch_force=zero_force
    circuit=get(spec,"coaxial_circuit",nothing)
    if circuit!==nothing
        K=BENCHMARK_MU0*g["length_m"]/(2π)
        L0=Physics.coaxial_inductance(radius,circuit["return_radius_m"],K)
        I0=Float64(circuit["initial_current_A"])
        resistance=Float64(circuit["resistance_ohm"])
        isfinite(I0) && I0>0 && isfinite(resistance) && resistance>0 ||
            throw(ArgumentError("the unipolar coaxial circuit needs positive current and resistance"))
        magnetic=scalar_store("coaxial_magnetic_energy","energy","J",L0*I0^2/2;region="radial_liner")
        radial_L=x("inductance","shell_coaxial_inductance","H",r,p("return_radius","m",circuit["return_radius_m"]),p("inductance_scale","H",K))
        I2=x("current_squared","scale","A^2",x("coenergy_per_inductance","divide","A^2",magnetic,radial_L);factor=2.0)
        normalized_I2=x("normalized_current_squared","divide","1",I2,p("current_scale_squared","A^2",I0^2))
        normalized_I=x("normalized_current","dimensionless_power","1",normalized_I2;factor=0.5)
        I=x("circuit_current","multiply","A",normalized_I,p("current_scale","A",I0))
        voltage=x("drive_voltage","add","V",p("bias_voltage","V",circuit["bias_voltage_V"]),
            x("pulse_voltage","multiply","V",p("voltage_amplitude","V",circuit["pulse_voltage_V"]),envelope))
        min(circuit["bias_voltage_V"],circuit["bias_voltage_V"]+circuit["pulse_voltage_V"])>=0 ||
            throw(ArgumentError("unipolar supply declares a nonnegative voltage throughout its envelope"))
        port("pinch_circuit_supply","coaxial_magnetic_energy",x("supply_power","multiply","W",I,voltage),"input";category="electric")
        port("pinch_circuit_ohmic_rejection","coaxial_magnetic_energy",
            x("ohmic_power","multiply","W",I2,p("resistance","Ohm",resistance)),"loss")
        if recovery!==nothing
            m=recovery
            # Average the commutator duty over its fast switching timescale.
            # The measured current still determines the power in each resolved
            # pulse phase. The ordinary winding loss remains a separate debit.
            R=p("recovery_effective_resistance","Ohm",m.values["load_resistance"])
            discharge=x("recovery_magnetic_discharge","multiply","W",I2,R)
            capacitor_id=module_name(m,"capacitor_energy")
            initial_energy=m.card.stores["capacitor_inventory"]["initial_value"]
            capacitor=scalar_store(capacitor_id,"energy","J",initial_energy;region="radial_liner",domain="nonnegative",
                scale=max(1.0,m.values["capacitor_time"]*I0^2*m.values["load_resistance"]))
            eta=p("recovery_efficiency","1",m.values["conversion_fraction"])
            recovered=x("recovery_capacitor_charge","multiply","W",discharge,eta)
            exchange(module_name(m,"to_capacitor"),"coaxial_magnetic_energy",capacitor_id,recovered)
            heat=x("recovery_switch_heat","subtract","W",discharge,recovered)
            allocated=compute(module_name(m,"switch_heat_density"),
                ["P"=>heat,"V"=>"parameter:volume","mask"=>"parameter:uniform_utility_allocation"],
                "mean"=>benchmark_node("divide","W/m^3","scalar","\$P","\$V"),
                "out"=>benchmark_node("multiply","W/m^3","cells","mean","\$mask"))
            process(module_name(m,"switch_loss"),"integrated_exchange",
                [("plant_utility_heat",1.0,"1"),("coaxial_magnetic_energy",-1.0,"1")],
                ["p"=>allocated,"volume"=>"parameter:cell_volume"],
                "out"=>benchmark_node("scale","W/m^3","cells","\$p");
                extra=Dict("spatial_relation"=>Dict("volume_input"=>"volume")))
            delivered=x("recovery_bus_power","divide","W",capacitor,p("recovery_time","s",m.values["capacitor_time"]))
            port(module_name(m,"bus"),capacitor_id,delivered,"useful_output";category="electric")
            module_limit(m,"commutation_voltage",x("recovery_terminal_voltage","multiply","V",I,R))
        end
        pinch_force=x("pinch_force","scale","N",
            x("pinch_coenergy_per_radius","divide","N",x("pinch_twice_coenergy","multiply","J",I2,p("force_inductance_scale","H",K)),r);factor=-0.5)
        obs("coaxial_circuit_current",I,"Unipolar current recovered from actual dynamic magnetic energy and inductance";unit="A")
    end
    total_force=x("unbalanced_force","add","N",
        x("plasma_and_axial_force","add","N",pressure_force,axial_force),
        x("circuit_and_actuator_force","add","N",pinch_force,fdrive))
    velocity=x("speed","divide","m/s",total_force,damping)
    process("radial_liner_motion","source",[("liner_displacement",1.0,"1")],["v"=>velocity],
        "out"=>benchmark_node("scale","m/s","scalar","\$v"))
    log_volume_rate=x("log_volume_rate","scale","1/s",x("radial_rate","divide","1/s",velocity,r);factor=2.0)
    for (id,u) in (("electron",ue),("ion",ui))
        expansion_power=compute("radial_"*id*"_pdv",["u"=>u,"f"=>log_volume_rate],
            "p"=>benchmark_node("multiply","W/m^3","cells","\$u","\$f"),
            "out"=>benchmark_node("scale","W/m^3","cells","p";factor=2/3))
        process("radial_"*id*"_work_transfer","integrated_exchange",[(id*"_energy",-1.0,"1"),("liner_heat",1.0,"1")],
            ["p"=>expansion_power,"volume"=>measure],"out"=>benchmark_node("scale","W/m^3","cells","\$p");
            extra=Dict("spatial_relation"=>Dict("volume_input"=>"volume")))
    end
    # The coaxial co-energy force is (I²/2)dL/dr. Paired energy transfers
    # give VI − RI² − (I²/2)dL/dt, equivalent to the common RL flux equation.
    get(spec,"frozen_axial_flux",false) &&
        exchange("radial_axial_field_work","compressed_axial_field","liner_heat",
            x("axial_field_power","multiply","W",axial_force,velocity))
    circuit===nothing || exchange("radial_pinch_work","coaxial_magnetic_energy","liner_heat",
        x("coaxial_field_work","multiply","W",pinch_force,velocity))
    if !iszero(spec["bias_force_N"]) || !iszero(spec["pulse_force_N"])
        efficiency=Float64(spec["actuator_efficiency"])
        0<efficiency<=1 || throw(ArgumentError("radial actuator requires a positive efficiency"))
        drive_work=x("actuator_work","multiply","W",fdrive,velocity)
        draw=x("actuator_draw","scale","W",x("actuator_positive_work","maximum","W",drive_work,p("no_work","W",0.0));factor=inv(efficiency))
        rejection=x("actuator_heat_rejection","subtract","W",draw,drive_work)
        port("radial_actuator_supply","liner_heat",draw,"input";category="electric")
        port("radial_actuator_rejection","liner_heat",rejection,"loss")
    end
    speed_square=x("speed_square","multiply","m^2/s^2",velocity,velocity)
    port("radial_liner_dissipation","liner_heat",x("liner_drag_power","multiply","W",speed_square,damping),"loss")
    obs("compression_radius",r,"Evolved radius of the overdamped homologous liner";unit="m")
    obs("compression_speed",velocity,"Shared material pressure, magnetic co-energy and actuator force balance";unit="m/s")
    nothing
end
