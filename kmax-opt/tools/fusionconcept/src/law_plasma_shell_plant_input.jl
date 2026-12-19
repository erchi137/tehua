# The legacy service aggregate excludes magnets and throughput-dependent pumps.
function shell_fixed_services_W(plant)
    keys=("tritium_processing_W","vacuum_W","utilities_W")
    if haskey(plant,"fixed_services_W")
        power=plant["fixed_services_W"]
        power isa Real && !(power isa Bool) && isfinite(power) && power>=0 &&
            !any(k->haskey(plant,k),keys) ||
            throw(ArgumentError("fixed_services_W must be a nonnegative aggregate without duplicate components"))
        return Float64(power)
    end
    any(k->haskey(plant,k),keys) || return 1e6
    all(k->haskey(plant,k) && plant[k] isa Real && !(plant[k] isa Bool) &&
        isfinite(plant[k]) && plant[k]>=0,keys) ||
        throw(ArgumentError("declare tritium processing, vacuum and utilities together in W"))
    sum(k->Float64(plant[k]),keys)
end

function bind_shell_plant_observations!(config,scenario,geometry,magnet,neutron_transport,blanket,
        fuel,has_fuel,plant,neutron_e,he,ne,ue,ui,local_field,thermal_exhaust,plant_heat,
        sem,observations,parameter,compute,integrate,average,obs,sum_cell_powers,store,
        power_port,boundary,exchange,region_start,finish_region;energy_offsets,reaction_reservoirs)
    g=config["geometry"]
    n=length(geometry.centers)
    v=geometry.volumes_m3
    volume=sum(v)
    wall_region=region_start()
    if neutron_transport!==nothing && hasproperty(neutron_transport,:coupled_neutron_gamma) &&
            neutron_transport.coupled_neutron_gamma
        declaration=g["neutron_transport"]
        bind_neutron_mass_exchange!(neutron_transport,geometry,sem,store,parameter,compute,
            exchange,integrate,obs,declaration["source"];finite_burn_source=get(declaration,"dt_finite_burn_source",nothing),
            energy_offsets,reaction_reservoirs)
    end
    if neutron_e!==nothing && (neutron_transport!==nothing || blanket!==nothing || haskey(g,"first_wall_radius_m"))
        wall=hasproperty(neutron_transport,:breeding_error) ? nothing : shell_first_wall(g,geometry)
        exact=(0.0,0.0)
        if fuel===nothing || (neutron_transport!==nothing && get(neutron_transport,:coupled_neutron_gamma,false))
            wall_basis="Represented first-wall surface and neutron transport at the declared reaction birth energy"
            obs("first_wall_neutron_power",integrate("integrated_neutron_transit","process:neutron_transit","W"),
                wall_basis;bounds=exact,unit="W")
        else
            wall_basis="Represented first-wall surface and 14.1 MeV neutron source from the conserved D–T reaction"
            obs("first_wall_neutron_power","process:dt_reaction",wall_basis;bounds=exact,unit="W")
            merge!(observations["first_wall_neutron_power"],Dict("multiplier"=>neutron_e,
                "multiplier_unit"=>"J","cell_integral_parameter"=>"cell_volume"))
        end
        area=neutron_transport===nothing ? wall.area : neutron_transport.wall_area
        wall_area_parameter=parameter("first_wall_area","m^2",area)
        obs("first_wall_area",wall_area_parameter,wall_basis;bounds=exact,unit="m^2")
        if neutron_transport===nothing
            obs("neutron_peak_to_mean",parameter("neutron_peaking","1",1.35),
                "Reduced first-wall source peaking envelope [1.15, 1.55] pending transport validation";bounds=(-0.2,0.2))
        else
            bind_shell_neutronics!(g,neutron_transport,neutron_e,parameter,compute,obs)
        end
        obs("neutron_wall_limit",parameter("neutron_wall_limit","W/m^2",2e6),
            "Common peak first-wall neutron-load limit";bounds=exact,unit="W/m^2")
        if g["metric"]=="toroidal" && neutron_transport===nothing
            inverse_aspect=wall.radius/g["major_radius_m"]
            obs("first_wall_inverse_aspect_ratio",parameter("first_wall_inverse_aspect_ratio","1",inverse_aspect),
                "Midplane wall offset divided by the magnetic-axis major radius";bounds=exact,card_observation_only=true)
        end
    end
    finish_region("nuclear_wall_observations","First-wall incidence, neutron shielding and component exposure",wall_region)
    if plant!==nothing && has_fuel
        if fuel!==nothing
            thermal=compute("plasma_thermal_inventory",["e"=>ue,"i"=>ui],
                "out"=>benchmark_node("add","J/m^3","cells","\$e","\$i"))
            thermal_loss=integrate("plasma_thermal_exhaust",sum_cell_powers("thermal_exhaust_density",thermal_exhaust),"W")
            # Effective recycling/pumping time is 6–10 energy confinement times.
            # Sonic material outflow in open shells remains a separate loss port.
            ratio=get(scenario,"ash_confinement_ratio",8.0)
            6<=ratio<=10 || throw(ArgumentError("helium pumping support requires 6–10 energy confinement times"))
            compute("helium_pumping_frequency",["p"=>thermal_loss,"w"=>integrate("plasma_thermal_energy",thermal,"J")],
                "inverse_tau_E"=>benchmark_node("divide","1/s","scalar","\$p","\$w"),
                "out"=>benchmark_node("scale","1/s","scalar","inverse_tau_E";factor=inv(ratio)))

            exact=(0.0,0.0)
            ash_basis="Evolved helium and electron inventories averaged over the common shell volume"
            obs("helium_ash_density",average("mean_helium_ash",he,"1/m^3"),ash_basis;bounds=exact,unit="1/m^3")
            obs("electron_density",average("mean_electron_density",ne,"1/m^3"),ash_basis;bounds=exact,unit="1/m^3")
            obs("helium_ash_charge_fraction_limit",parameter("ash_charge_fraction_limit","1",0.10),
                "Common limit on electron charge carried by fully ionized ash";bounds=exact)
            obs("tritium_burn_rate","process:dt_reaction","One triton consumed per executed D–T event";bounds=exact,unit="1/s")
            if neutron_transport===nothing
                obs("tritium_breeding_rate","process:dt_reaction",
                    "D–T events times effective blanket coverage and delivered local yield, with a reduced ±5% envelope";
                    unit="1/s",relative=(-0.05,0.05))
                observations["tritium_breeding_rate"]["cell_integral_parameter"]="cell_volume"
                observations["tritium_breeding_rate"]["multiplier"]=blanket.coverage*blanket.local_yield
            else
                per_particle=hasproperty(neutron_transport,:source_shell_energies_eV) ?
                    neutron_transport.source_shell_energies_eV.*BENCHMARK_EV :
                    get(neutron_transport,:source_neutron_energy_eV,neutron_e/BENCHMARK_EV)*BENCHMARK_EV
                flux=compute("neutron_transit_count_rate",["p"=>"process:neutron_transit",
                        "energy"=>parameter("neutron_energy_per_particle","J",per_particle;shape=per_particle isa Real ? "scalar" : "cells")],
                    "out"=>benchmark_node("divide","1/(m^3 s)","cells","\$p","\$energy"))
                weighted=compute("tritium_production_density",["r"=>flux,
                    "yield"=>parameter("ray_tritium_yield","1",neutron_transport.tritium_yield;shape="cells")],
                    "out"=>benchmark_node("multiply","1/(m^3 s)","cells","\$r","\$yield"))
                mapped=hasproperty(neutron_transport,:breeding_error)
                obs("tritium_breeding_rate",integrate("tritium_production",weighted,"1/s"),
                    mapped ? g["neutron_transport"]["source"] : "3D ray incidence and attenuated blanket capture";
                    unit="1/s",relative=mapped ? neutron_transport.breeding_error : (-0.05,0.05))
            end
            observations["tritium_burn_rate"]["cell_integral_parameter"]="cell_volume"
            obs("required_tbr",parameter("required_tbr","1",1.05),"Common tritium self-sufficiency floor";bounds=exact)

        end
        plant_region=region_start()
        τ=plant["auxiliary_thermal_time_s"]
        isfinite(τ) && τ>0 || throw(ArgumentError("plant utility heat rejection time must be positive"))
        heat=integrate("plant_thermal_throughput",sum_cell_powers("plant_heat_exhaust_density",plant_heat),"W")
        magnetic_energy=sum(v.*local_field.^2)/(2BENCHMARK_MU0)
        services_W=shell_fixed_services_W(plant)
        lead=magnet===nothing ? 0. : fixed_lead_service_W(magnet)
        if haskey(plant,"lead_electric_W")
            declared=plant["lead_electric_W"]
            card_number(declared) && isapprox(declared,lead;rtol=1e-12,atol=0.) ||
                throw(ArgumentError("plant lead draw differs from the fixed winding supply"))
        end
        fixed_W=magnet===nothing ? services_W+0.001magnetic_energy :
            services_W+magnet.ohmic+lead+magnet.refrigeration_ratio*magnet.cold_static_W
        magnet===nothing || bind_winding_observations!(g,magnet,parameter,compute,obs)
        aux_refs=["p"=>heat,"v"=>"parameter:volume",
                "base"=>parameter("plant_service_and_magnet_draw","W",fixed_W),
                "uniform"=>parameter("uniform_utility_allocation","1",ones(n);shape="cells")]
        aux_nodes=[
            "pumps"=>benchmark_node("scale","W","scalar","\$p";factor=0.06),
            "warm_demand"=>benchmark_node("add","W","scalar","pumps","\$base")]
        demand="warm_demand"
        if neutron_transport!==nothing && magnet.refrigeration_ratio>0
            push!(aux_refs,"coil_heat"=>integrate("integrated_winding_nuclear_heat","process:winding_nuclear_heat_power","W"))
            push!(aux_nodes,"cryogenic_demand"=>benchmark_node("scale","W","scalar","\$coil_heat";factor=magnet.refrigeration_ratio),
                "total_demand"=>benchmark_node("add","W","scalar","warm_demand","cryogenic_demand"))
            demand="total_demand"
        end
        aux=compute("auxiliary_dissipation",aux_refs,aux_nodes...,
            "density"=>benchmark_node("divide","W/m^3","scalar",demand,"\$v"),
            "out"=>benchmark_node("multiply","W/m^3","cells","density","\$uniform");layer="G3")
        push!(sem["regions"],Dict("id"=>"services","geometry_kind"=>"shells","owner"=>"plant utilities"))
        stages=get(plant,"auxiliary_cooling_stages",1)
        stages in (1,2) && stages isa Integer && !(stages isa Bool) ||
            throw(ArgumentError("utility cooling needs one or two declared well-mixed stages"))
        # Two equal residence volumes in series keep the total initial heat
        # inventory and the mean residence time of the single-volume system.
        residence=parameter("utility_thermal_time","s",τ/stages)
        initial=fill(fixed_W*τ/(stages*volume),n)
        utility=store("plant_utility_heat",initial;region="services")
        radiator=utility
        if stages==2
            radiator=store("utility_coolant_heat",copy(initial);region="services")
            transferred=compute("utility_coolant_enthalpy_transfer",["u"=>utility,"t"=>residence],
                "out"=>benchmark_node("divide","W/m^3","cells","\$u","\$t"))
            exchange("utility_heat_to_coolant","plant_utility_heat","utility_coolant_heat",transferred)
        end
        rejected=compute("utility_heat_rejection",["u"=>radiator,"t"=>residence],
            "out"=>benchmark_node("divide","W/m^3","cells","\$u","\$t"))
        power_port("plant_auxiliary","plant_utility_heat",aux,"input";
            port=boundary("plant_auxiliary","input";category="electric"))
        power_port("plant_auxiliary_heat",stages==2 ? "utility_coolant_heat" : "plant_utility_heat",rejected,"loss")
        finish_region("plant_utilities","Electrical supply, winding refrigerator and heat rejection",plant_region)
    end
    nothing
end
