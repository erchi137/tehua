function bind_shell_external_heating!(config,scenario,geometry,field,core_radius,core,x,fuel,
        energetic_group,sum_cell_powers,parameter,compute,process,boundary,categories,
        driver_profile,driver_bypass,power_port,exchange,redistribute)
    g=config["geometry"]
    v=geometry.volumes_m3
    n=length(v)
    radius=last(geometry.edges)
    if haskey(config,"beam")
        beam=config["beam"]
        count=get(beam,"slowing_groups",1)
        count isa Integer && count>=1 || throw(ArgumentError("slowing_groups must be a positive integer"))
        source_energies,power_fractions=benchmark_beam_spectrum(beam)
        spectral=length(source_energies)>1
        groups=if count==1
            spectral && throw(ArgumentError("a beam spectrum requires multiple slowing groups"))
            [energetic_group("beam_energy",beam)]
        else
            low, birth = beam["lowest_group_eV"], beam["energy_eV"]
            0 < low <= last(source_energies) && low<birth || throw(ArgumentError("energy grid must span the source spectrum"))
            energies=exp.(range(log(birth),log(low);length=count))
            energies[1]=birth
            energies[end]=low
            # Retain each injection energy exactly, even when it nearly coincides with a grid node.
            if spectral
                filter!(energy->!any(birth_energy->isapprox(energy,birth_energy),source_energies),energies)
                energies=sort!([energies;source_energies];rev=true)
            end
            [energetic_group("beam_group_$i",beam,e;initial_J=i==1 ? beam["initial_inventory_J"] : 0.0)
                for (i,e) in enumerate(energies)]
        end
        if haskey(beam,"orbit_residence")
            g["metric"]=="cylindrical" && haskey(g,"closed_radius_m") && core_radius<radius ||
                throw(ArgumentError("rigid-rotor residence requires cylindrical core and open shells"))
            for group in groups
                fractions,period=benchmark_orbit_residence(geometry,field,core_radius,beam["orbit_residence"],
                    group.energy_eV*BENCHMARK_EV,beam["mass_u"]*BENCHMARK_U,beam["charge"]*BENCHMARK_EV)
                residence=parameter(group.id*"_orbit_residence","1",fractions;shape="cells")
                time=parameter(group.id*"_orbit_period","s",period)
                flux=compute(group.id*"_orbit_flux",["u"=>group.u,"v"=>"parameter:cell_volume","f"=>residence,"t"=>time],
                    "out"=>benchmark_node("shell_inventory_relaxation_flux","W","faces","\$u","\$v","\$f","\$t"))
                redistribute(group.id*"_orbit_redistribution",group.id,flux)
            end
        end
        for (upper,lower) in zip(groups,groups[2:end])
            transfer=compute(upper.id*"_downscatter",["pe"=>upper.electron,"pi"=>upper.ion,
                    "e1"=>upper.energy,"e2"=>lower.energy],
                "out"=>benchmark_node("energetic_ion_downscatter","W/m^3","cells","\$pe","\$pi","\$e1","\$e2"))
            exchange(upper.id*"_to_"*lower.id,upper.id,lower.id,transfer)
        end
        if count>1
            sum_cell_powers("beam_energy_to_electron",getproperty.(groups,:electron))
            sum_cell_powers("beam_energy_to_ion",getproperty.(groups,:ion))
        end
        footprint=core .* exp.(-((x.-beam["deposition_radius_fraction"])./beam["deposition_width_fraction"]).^2)
        power=beam["injected_power_W"]
        input=driver_profile("beam_incident_profile",power .*footprint ./dot(v,footprint),beam)
        incident_port=boundary("neutral_beam","input")
        bypass_port=nothing
        if haskey(beam,"shine_through")
            haskey(beam,"untrapped_fraction") && throw(ArgumentError("declare either total beam bypass or shine-through"))
            bypass_port=boundary("beam_shine_through","loss")
            bypass_fraction=beam["shine_through"]+scenario["shine_delta"]
        elseif haskey(beam,"untrapped_fraction")
            bypass_port=boundary("beam_untrapped","loss")
            bypass_fraction=beam["untrapped_fraction"]
        end
        for (component,(energy,fraction)) in enumerate(zip(source_energies,power_fractions))
            group=groups[findfirst(g->g.energy_eV==energy,groups)]
            suffix=spectral ? "_component_$component" : ""
            rate=spectral ? compute("beam_incident"*suffix,["p"=>input],
                "out"=>benchmark_node("scale","W/m^3","cells","\$p";factor=fraction)) : input
            power_port(incident_port*suffix,group.id,rate,"input";port=incident_port)
            isnothing(bypass_port) || driver_bypass(bypass_port*suffix,group.id,rate,bypass_fraction;port=bypass_port)
            if fuel!==nothing
                deuterium_fraction=get(beam,"deuterium_particle_fraction",nothing)
                deuterium_fraction isa Real && 0<=deuterium_fraction<=1 ||
                    throw(ArgumentError("D–T beam needs a declared deuterium particle fraction"))
                captured=isnothing(bypass_port) ? 1.0 : 1-bypass_fraction
                particle_rate=compute("beam_captured_particle_rate"*suffix,["p"=>rate,"E"=>group.energy],
                    "out"=>benchmark_node("divide","1/(m^3 s)","cells","\$p","\$E";factor=captured))
                material_port=haskey(categories,"beam_particles_in") ? "beam_particles_in" :
                    boundary("beam_particles_in","input";category="material",exchange="species")
                contributions=[(species,fraction,"1") for (species,fraction) in
                    (("deuterium",deuterium_fraction),("tritium",1-deuterium_fraction)) if fraction>0]
                process("beam_captured_particles"*suffix,"external_boundary",contributions,["r"=>particle_rate],
                    "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=material_port)
            end
        end
        if any(k->haskey(beam,k),("neutral_density_m3","atomic_neutral_profile","cx_lifetime_reference"))
            nn=benchmark_radial_atomic_neutrals(beam,geometry.centers)
            neutral=parameter("beam_atomic_neutral_density","1/m^3",nn.*scenario["neutrals"];shape="cells")
            cx_boundary=boundary("beam_charge_exchange_escape","loss")
            losses=map(groups) do group
                rate_coefficient=parameter(group.id*"_cx_rate_coefficient","m^3/s",
                    benchmark_atomic_cx_rate(group.energy_eV,beam["mass_u"]))
                cx=compute(group.id*"_cx_loss",["u"=>group.u,"n"=>neutral,"sv"=>rate_coefficient],
                    "frequency"=>benchmark_node("multiply","1/s","cells","\$n","\$sv"),
                    "out"=>benchmark_node("multiply","W/m^3","cells","\$u","frequency"))
                power_port(group.id*"_cx_escape",group.id,cx,"loss";port=cx_boundary)
                cx
            end
            sum_cell_powers("beam_charge_exchange",losses)
        end
    end
    for (key,mask) in (("rf",haskey(config,"end_rf") ? core : trues(n)),("end_rf",.!core))
        haskey(config,key) || continue
        rf=config[key]
        weights=if haskey(rf,"annular_deposition")
            g["metric"]=="cylindrical" || throw(ArgumentError("annular RF deposition needs a cylindrical shell metric"))
            benchmark_annular_power_density(geometry.edges,rf["annular_deposition"])
        else
            shape=exp.(-((geometry.centers.-get(rf,"center_m",0.0))./rf["footprint_m"]).^2)
            haskey(rf,"deposition_radius_m") && (shape .*= geometry.centers .< rf["deposition_radius_m"])
            shape
        end
        weights .*= mask
        weighted_volume=dot(v,weights)
        weighted_volume>0 || throw(ArgumentError("RF footprint has no support on the shell grid"))
        id=key*"_heating"
        input=driver_profile(id*"_profile",rf["power_W"].*weights./weighted_volume,rf)
        ion_fraction=get(rf,"ion_power_fraction",0.0)
        0<=ion_fraction<1 || throw(ArgumentError("RF ion heating fraction must be in [0, 1)"))
        if ion_fraction>0
            port=boundary(id,"input")
            bypass=get(rf,"outside_core_fraction",nothing)
            bypass_port=bypass===nothing ? nothing : boundary(key*"_outside_core","loss")
            for (species,fraction) in (("electron",1-ion_fraction),("ion",ion_fraction))
                rate=compute(id*"_"*species,["p"=>input],
                    "out"=>benchmark_node("scale","W/m^3","cells","\$p";factor=fraction))
                power_port(id*"_"*species,species*"_energy",rate,"input";port)
                bypass===nothing || driver_bypass(key*"_outside_core_"*species,
                    species*"_energy",rate,bypass;port=bypass_port)
            end
        else
            power_port(id,"electron_energy",input,"input")
            haskey(rf,"outside_core_fraction") &&
                driver_bypass(key*"_outside_core","electron_energy",input,rf["outside_core_fraction"])
        end
    end

    nothing
end
