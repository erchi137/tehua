function sonic_end_frequency(config,geometry,coil,te,ti,parameter,compute;module_barrier=0.0)
    transport,g,p=config["transport"],config["geometry"],config["plasma"]
    model=transport["bulk"]
    # Two sonic throats of area A/R with density n*=d*n0. The electron
    # and ion losses share this flux and retain distinct energies per pair.
    cs= sqrt(BENCHMARK_KB/(p["ion_mass_u"]*BENCHMARK_U))
    inputs=["te"=>te,"ti"=>ti]
    nodes=Dict(
        "sum"=>benchmark_node("add","K","cells","\$te","\$ti"),
        "ratio"=>benchmark_node("divide","1","cells","sum","\$t"),
        "sound"=>benchmark_node("dimensionless_power","1","cells","ratio";factor=0.5))
    if coil!==nothing
        push!(inputs,"scale"=>parameter("two_throat_frequency_per_sqrt_K","1/s",cs.*coil.throat_per_speed;shape="cells"))
        nodes["out"]=benchmark_node("multiply","1/s","cells","sound","\$scale")
    else
        R=g["mirror_ratio"]
        density_ratio=parameter("throat_to_upstream_density_ratio","1",benchmark_throat_density_ratio(R))
        scale=parameter("two_throat_frequency_per_sqrt_K","1/s",2cs/(g["length_m"]*R))
        append!(inputs,["scale"=>scale,"d"=>density_ratio])
        nodes["throat_scale"]=benchmark_node("multiply","1/s","scalar","\$scale","\$d")
        nodes["out"]=benchmark_node("multiply","1/s","cells","sound","throat_scale")
    end
    push!(inputs,"t"=>parameter("one_kelvin","K",1.0))
    if model=="open_shell_gas_dynamic"
        inner=g["closed_radius_m"]
        outer=get(g,"axial_exhaust_radius_m",last(geometry.edges))
        inner<outer && outer in geometry.edges ||
            throw(ArgumentError("axial exhaust must terminate at a shell face outside the closed core"))
        opened=Float64.((inner .< geometry.centers) .& (geometry.centers .< outer))
        if coil===nothing
            push!(inputs,"open"=>parameter("open_field_shell_mask","1",opened;shape="cells"))
            nodes["unmasked"]=pop!(nodes,"out")
            nodes["out"]=benchmark_node("multiply","1/s","cells","unmasked","\$open")
        end
    end
    barrier=get(transport,"end_barrier_V",module_barrier)
    if haskey(transport,"end_barrier_V") || !iszero(module_barrier)
        isfinite(barrier) && barrier>0 || throw(ArgumentError("barrier potential must be positive"))
        base="base"
        nodes[base]=pop!(nodes,"out")
        push!(inputs,"E"=>parameter("end_barrier_temperature","K",barrier*BENCHMARK_EV/BENCHMARK_KB))
        nodes["ratio_barrier"]=benchmark_node("divide","1","cells","\$E","\$ti")
        nodes["negative_barrier"]=benchmark_node("negate","1","cells","ratio_barrier")
        nodes["transmitted"]=benchmark_node("shell_boltzmann_transmission","1","cells","negative_barrier")
        nodes["out"]=benchmark_node("multiply","1/s","cells",base,"transmitted")
    end
    compute("end_particle_frequency",inputs,nodes...)
end

function add_benchmark_exhaust!(config,scenario,geometry,line_density,ue,ui,te,ti,radiation,parameter,compute,integrate,power_port,boundary;
        benchmark_exhaust,plant,coil,ni,mi,zi,deferred_losses=nothing,modules=Dict(),module_limit=nothing,module_utility_drive=nothing)
    transport,g=config["transport"],config["geometry"]
    model=transport["bulk"]
    if model=="ipb98y2"
        benchmark_exhaust===nothing && throw(ArgumentError("IPB98(y,2) is restricted to legacy benchmark comparison"))
        return benchmark_exhaust(config,scenario,geometry,line_density,ue,ui,radiation,
            parameter,compute,integrate,power_port)
    elseif model=="gas_dynamic" || model=="open_shell_gas_dynamic"
        extraction=get(modules,"charged_end_exhaust",nothing)
        plug=get(modules,"open_end_escape_frequency",nothing)
        module_barrier=plug===nothing ? 0.0 : plug.values["barrier_voltage"]
        if plug!==nothing
            wall=parameter(module_name(plug,"wall_power"),"W",plug.values["wall_power"])
            module_utility_drive(plug,"wall_drive",wall)
            module_limit(plug,"coupled_power_density",parameter(module_name(plug,"coupled_power_density"),
                "W/m^2",plug.values["coupled_power"]/plug.host["antenna_area"]))
        end
        rate=if get(transport,"end_loss_closure","gas_dynamic")=="pitch_angle_scattering"
            cells=geometry.centers
            R=coil===nothing ? fill(g["mirror_ratio"],length(cells)) : coil.ratios
            opened=if model=="gas_dynamic"
                ones(length(cells))
            else
                inner=g["closed_radius_m"]
                outer=get(g,"axial_exhaust_radius_m",last(geometry.edges))
                inner<outer && outer in geometry.edges ||
                    throw(ArgumentError("axial exhaust must terminate at a shell face outside the closed core"))
                Float64.((inner .< cells) .& (cells .< outer))
            end
            barrier=get(transport,"end_barrier_V",module_barrier)
            barrier>=0 && isfinite(barrier) || throw(ArgumentError("invalid retarding potential"))
            inputs=["ti"=>ti,"ni"=>ni,"m"=>mi,"z"=>zi,
                "R"=>parameter("pitch_scattering_mirror_ratio","1",R;shape="cells"),
                "open"=>parameter("pitch_scattering_shell_mask","1",opened;shape="cells"),
                "barrier"=>parameter("pitch_scattering_barrier_temperature","K",barrier*BENCHMARK_EV/BENCHMARK_KB)]
            compute("end_particle_frequency",inputs,
                "out"=>benchmark_node("shell_pitch_scattering_loss","1/s","cells",["\$"*k for (k,_) in inputs]...))
        else
            sonic_end_frequency(config,geometry,coil,te,ti,parameter,compute;module_barrier)
        end
        losses=String[]
        for (id,e,enthalpy) in (("electron",ue,transport["electron_end_energy_kTe"]),
                ("ion",ui,transport["ion_end_energy_kTi"]))
            loss=compute(id*"_axial_outflow",["u"=>e,"f"=>rate],
                "flow"=>benchmark_node("multiply","W/m^3","cells","\$u","\$f"),
                "out"=>benchmark_node("scale","W/m^3","cells","flow";factor=enthalpy/1.5))
            if id=="ion" && extraction!==nothing
                m=extraction
                interception=parameter(module_name(m,"intercept_fraction"),"1",m.values["intercept_fraction"])
                captured=compute(module_name(m,"intercepted_density"),["p"=>loss,"f"=>interception],
                    "out"=>benchmark_node("multiply","W/m^3","cells","\$p","\$f"))
                fraction=parameter(module_name(m,"conversion_fraction"),"1",m.values["conversion_fraction"])
                voltage=parameter(module_name(m,"collector_voltage"),"V",m.values["collector_voltage"])
                charge=parameter(module_name(m,"elementary_charge"),"C",BENCHMARK_EV)
                recovered=compute(module_name(m,"recovered_power"),
                    ["p"=>captured,"eta"=>fraction,"capture"=>interception,"n"=>ni,"frequency"=>rate,
                     "voltage"=>voltage,"e"=>charge,"z"=>zi],
                    "proposed"=>benchmark_node("multiply","W/m^3","cells","\$p","\$eta"),
                    "stream"=>benchmark_node("multiply","1/(m^3 s)","cells","\$n","\$frequency"),
                    "intercepted"=>benchmark_node("multiply","1/(m^3 s)","cells","stream","\$capture"),
                    "ion_charge"=>benchmark_node("multiply","C","scalar","\$e","\$z"),
                    "extraction_energy"=>benchmark_node("multiply","J","scalar","ion_charge","\$voltage"),
                    "electrostatic_cap"=>benchmark_node("multiply","W/m^3","cells","intercepted","extraction_energy"),
                    "out"=>benchmark_node("minimum","W/m^3","cells","proposed","electrostatic_cap"))
                rejected=compute(module_name(m,"residual_power"),["p"=>captured,"electric"=>recovered],
                    "out"=>benchmark_node("subtract","W/m^3","cells","\$p","\$electric"))
                bus=module_name(m,"bus")
                power_port(bus,id*"_energy",recovered,"useful_output";port=boundary(bus,"useful_output";category="electric"))
                # The collector is upstream of the thermal recovery circuit.
                # Its ion residual is recorded as heat rejection at its own surface.
                power_port(module_name(m,"collector_heat"),id*"_energy",rejected,"loss")
                total=integrate(module_name(m,"intercepted"),captured,"W")
                rejected_total=integrate(module_name(m,"collector_rejection"),rejected,"W")
                bias_fraction=parameter(module_name(m,"bias_fraction"),"1",m.values["bias_fraction"])
                bias=compute(module_name(m,"bias_power"),["p"=>total,"f"=>bias_fraction],
                    "out"=>benchmark_node("multiply","W","scalar","\$p","\$f"))
                module_utility_drive(m,"bias_drive",bias)
                area=parameter(module_name(m,"collector_area"),"m^2",m.host["collector_area"])
                flux=compute(module_name(m,"collector_heat_flux"),["p"=>rejected_total,"a"=>area],
                    "out"=>benchmark_node("divide","W/m^2","scalar","\$p","\$a"))
                module_limit(m,"collector_heat_flux",flux)
                module_limit(m,"collector_voltage",voltage)
                transmitted=compute(module_name(m,"unintercepted_heat"),["p"=>loss,"removed"=>captured],
                    "out"=>benchmark_node("subtract","W/m^3","cells","\$p","\$removed"))
                deferred_losses===nothing && power_port(module_name(m,"downstream_heat"),id*"_energy",transmitted,
                    "loss";recovery="target")
                push!(losses,transmitted)
            elseif id=="ion" && plant!==nothing && haskey(plant,"direct_recovery_fraction")
                fraction=plant["direct_recovery_fraction"]
                0<fraction<1 || throw(ArgumentError("direct recovery fraction must be in (0, 1)"))
                recovered=compute("axial_electric_recovery",["p"=>loss],
                    "out"=>benchmark_node("scale","W/m^3","cells","\$p";factor=fraction))
                rejected=compute("axial_rejected_heat",["p"=>loss],
                    "out"=>benchmark_node("scale","W/m^3","cells","\$p";factor=1-fraction))
                power_port("axial_recovery",id*"_energy",recovered,"useful_output";
                    port=boundary("axial_recovery","useful_output";category="electric"))
                deferred_losses===nothing && power_port("axial_rejection",id*"_energy",rejected,"loss";recovery="target")
                push!(losses,rejected)
            else
                deferred_losses===nothing && power_port(id*"_axial_loss",id*"_energy",loss,"loss";recovery="target")
                push!(losses,loss)
            end
        end
        deferred_losses===nothing || append!(deferred_losses,losses)
        if haskey(config,"target")
            combined=compute("exhaust_to_collector",["pe"=>first(losses),"pi"=>last(losses)],
                "out"=>benchmark_node("add","W/m^3","cells","\$pe","\$pi"))
            return integrate("axial_collector_power",combined,"W")
        end
    elseif model!="closed_field_core"
        error("unrecognized bulk transport closure")
    end
    nothing
end
