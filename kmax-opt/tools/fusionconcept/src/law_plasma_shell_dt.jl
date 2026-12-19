const BENCHMARK_DT_NEUTRON_EV=14.1e6

function measured_dt_window(config)
    fuel=get(config,"dt_fuel",Dict())
    keys=("l5_measured_DT_fusion_power_W","l5_measured_neutron_source_rate_s","l5_window_duration_s")
    any(k->haskey(fuel,k),keys) || return nothing
    values=map(k->get(fuel,k,nothing),keys)
    all(v->finite_concept_value(v) && v>0,values) ||
        throw(ArgumentError("L5 measured D–T power, neutron rate, and window must be supplied together"))
    (;fusion_power_W=Float64(values[1]),neutron_source_rate_s=Float64(values[2]),duration_s=Float64(values[3]))
end

"""Represent neutron-induced mass conversion as a conserved non-fusion transfer.

The finite material rest-energy inventory is mapped to the same reference
source cells as the transport response. It is bookkeeping on that source grid,
not plasma thermal energy. Signed Q moves energy to/from the neutron transport
inventory, and the measured heat/escape ports remove the complete response.
Neither this transfer nor its inventory is added to fusion release_processes.
"""
function bind_neutron_mass_exchange!(transport,geometry,sem,store,parameter,compute,exchange,integrate,obs,source;
    finite_burn_source=nothing,energy_offsets,reaction_reservoirs)
    hasproperty(transport,:coupled_neutron_gamma) && transport.coupled_neutron_gamma || return
    transit=only(filter(row->row["id"]=="neutron_transit",sem["computed_processes"]))
    neutron_ref=get(transit["inputs"],"u","")
    startswith(neutron_ref,"store:") || throw(ArgumentError("coupled neutron transit needs an explicit energy inventory"))
    inventory=neutron_ref[length("store:")+1:end]
    neutron=only(filter(row->row["id"]==inventory,sem["stores"]))
    initial=transport.initial_nuclear_mass_energy_J./geometry.volumes_m3
    id_mass="neutron_target_mass_energy"
    if finite_burn_source===nothing
        store(id_mass,initial;nonnegative=true,scale=max(maximum(initial),1.0),
            rate_scale=max(maximum(abs,transport.nuclear_mass_release_fraction)*1e6,1.0),region=neutron["region_id"])
    else
        # The constant physical mass reference cancels over this window. Evolve
        # its change directly so a signed reaction energy survives rounding.
        mean_neutron_power_W=finite_burn_source["source_rate_s"]*finite_burn_source["mean_neutron_energy_eV"]*BENCHMARK_EV
        rate_scale=max(mean_neutron_power_W*maximum(abs,transport.nuclear_mass_release_fraction)/sum(geometry.volumes_m3),1.)
        scale=max(rate_scale*finite_burn_source["duration_s"],1.)
        mass_change=store(id_mass,zeros(length(initial));scale,rate_scale,region=neutron["region_id"])
        mass=only(row for row in sem["stores"] if row["id"]==id_mass)
        mass["physical_domain"]="signed"
        mass["lower_bound"]=-minimum(initial)
        reference_id="neutron_target_initial_rest_energy_density"
        reference=parameter(reference_id,"J/m^3",initial;shape="cells")
        energy_offsets[id_mass]=reference_id
        obs("neutron_target_rest_energy_reference",integrate("integrated_neutron_target_initial_rest_energy",reference,"J"),
            "Physical initial rest energy retained separately from its finite-window change";bounds=(0.,0.),unit="J")
        obs("neutron_target_rest_energy_change",integrate("integrated_neutron_target_rest_energy_change",mass_change,"J"),
            "Signed change of the neutron target rest energy relative to its initial reference";bounds=(0.,0.),unit="J")
    end
    coefficient=parameter("non_fusion_nuclear_Q_fraction","1",transport.nuclear_mass_release_fraction;shape="cells")
    power=compute("non_fusion_nuclear_mass_release_power",["p"=>"process:neutron_transit","q"=>coefficient],
        "out"=>benchmark_node("multiply","W/m^3","cells","\$p","\$q"))
    id="non_fusion_neutron_mass_conversion"
    exchange(id,id_mass,inventory,power)
    reaction=only(filter(row->row["id"]==id,sem["conserved_processes"]))
    reaction["account_role"]="non_fusion"
    finite_burn_source===nothing || (reaction_reservoirs[id_mass]=id)
    obs("non_fusion_nuclear_mass_release",integrate("integrated_non_fusion_nuclear_mass_release",power,"W"),
        source;unit="W",bounds=(0.0,0.0))
    nothing
end

function bind_neutron_heat!(g,transport,plant,blanket,inventory,neutron_loss,parameter,compute,power_port)
    recovered=transport===nothing ? blanket.coverage : transport.breeder_heat
    remainder=transport===nothing ? 1 .- recovered : transport.uncovered_fraction
    channels=[("blanket_heat",recovered,haskey(plant,"heat_engine") ? "useful_output" : "loss"),
        ("uncovered_neutron_heat",remainder,"loss")]
    if transport!==nothing
        push!(channels,("first_wall_nuclear_heat",transport.first_wall_heat,"loss"))
        push!(channels,("winding_nuclear_heat",transport.winding_heat,"loss"))
        coupled=hasproperty(transport,:coupled_neutron_gamma) && transport.coupled_neutron_gamma
        escaped=coupled ? transport.neutron_escape_fraction : transport.end_escape_fraction
        coupled && any(>(0),transport.photon_escape_fraction) &&
            push!(channels,("secondary_photon_escape",transport.photon_escape_fraction,"loss"))
        if g["metric"]=="cylindrical"
            push!(channels,("end_aperture_neutron_escape",escaped,"loss"))
        elseif any(>(0),escaped)
            push!(channels,("aperture_neutron_escape",escaped,"loss"))
        end
    end
    for (id,fraction,use) in channels
        all(>=(0),fraction) || throw(DomainError(fraction,"negative neutron allocation"))
        weight=parameter(id*"_fraction","1",fraction;shape=fraction isa Real ? "scalar" : "cells")
        power=compute(id*"_power",["p"=>neutron_loss,"f"=>weight],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$p","\$f"))
        power_port(id,inventory,power,use;recovery=id=="first_wall_nuclear_heat" ? "first_wall" : nothing)
    end
end

function bind_dt_channels!(config,geometry,coil,traced,core_radius,local_field,
        fuel_ports,plant,blanket,neutron_transport,open_sol,bulk,uses,releases,computed,
        parameter,compute,process,store,power_port,exchange,energetic_group,region_start,finish_region;
        radial_volume_ratio=nothing,neutron_flight)
    g=config["geometry"]
    measured=measured_dt_window(config)
    if measured!==nothing
        parameter("l5_reference_DT_fusion_power","W",measured.fusion_power_W)
        parameter("l5_reference_DT_neutron_source_rate","1/s",measured.neutron_source_rate_s)
        parameter("l5_reference_window_duration","s",measured.duration_s)
    end
    n=length(geometry.centers)
    radius=last(geometry.edges)
    (;d,t,ue,ne,ui,ni)=fuel_ports
    alpha_e=3.5e6BENCHMARK_EV
    neutron_e=BENCHMARK_DT_NEUTRON_EV*BENCHMARK_EV
    alpha_group=Dict("energy_eV"=>3.5e6,"mass_u"=>4.0015,"charge"=>2.0,
        "initial_inventory_J"=>0.0,"reference_inventory_J"=>1e7)
    energetic_group("alpha_energy",alpha_group)
    zero=parameter("prompt_deposition_fraction","1",0.0)
    retained=parameter("initial_alpha_retention_fraction","1",1.0)
    reaction_inputs=["nD"=>d,"nT"=>t,"Ee"=>ue,"ne"=>ne,"ion_energy"=>ui,"ion_density"=>ni,
        "alpha_deposition"=>zero,"alpha_inventory"=>retained,"neutron_deposition"=>zero]
    # The published fixture keeps its observation-only clock binding.
    # A stationary task exposes only actual physics dependencies.
    plant===nothing && push!(reaction_inputs,"time"=>"time")
    reaction_category=plant===nothing ? "g9_dt_ion_temperature_rate" : "dt_ion_temperature_state_rate"
    function dt_birth_rate(id)
        push!(computed,Dict("id"=>id,"layer"=>"G1","inputs"=>Dict(reaction_inputs),
            "required_closure_category"=>reaction_category))
        source="process:"*id
        if radial_volume_ratio!==nothing
            source=compute(id*"_reference_volume",["rate"=>source,"volume_ratio"=>radial_volume_ratio],
                "out"=>benchmark_node("multiply","1/(m^3 s)","cells","\$rate","\$volume_ratio"))
        end
        source
    end
    function alpha_escape!(population,loss_name,birth_fraction,escape_frequency)
        any(>(0),birth_fraction) || return
        alpha=energetic_group(population,alpha_group)
        # Partition births into the directly escaping pitch population.
        # Both groups slow down. Only the populated loss cone or ripple
        # wells see the short transit or vertical drift time.
        source=dt_birth_rate(population*"_birth_events")
        birth=compute(population*"_birth_power",["r"=>source,
                "E"=>parameter(population*"_birth_energy_density_scale","J",alpha_e.*birth_fraction;shape="cells")],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$E"))
        exchange(population*"_birth_partition","alpha_energy",population,birth)
        rate=parameter(population*"_escape_frequency","1/s",escape_frequency;shape="cells")
        loss=compute(loss_name*"_power_density",["u"=>alpha.u,"rate"=>rate],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$u","\$rate"))
        power_port(loss_name,population,loss,"loss";confinement_loss=false)
    end
    if haskey(g,"toroidal_equilibrium") && haskey(g,"curve_coils")
        winding=shell_curve_coils(g)
        ripple=if traced===nothing
            segments=Physics.prepare_coil_point_field(winding)
            map(r->Physics.toroidal_midplane_ripple(winding,g["major_radius_m"]+r;segments),geometry.centers)
        else
            getproperty.(traced.profile,:ripple)
        end
        trapped=sqrt.(2 .* ripple ./ (1 .+ ripple))
        drift=alpha_e ./ (2BENCHMARK_EV .* local_field .* (g["major_radius_m"].+geometry.centers))
        alpha_escape!("ripple_trapped_alpha","ripple_alpha_loss",trapped,drift./(core_radius*g["elongation"]))
    elseif open_sol
        opened=bulk=="gas_dynamic" ? trues(n) :
            ((core_radius .< geometry.centers) .& (geometry.centers .< get(g,"axial_exhaust_radius_m",radius)))
        ratios=coil===nothing ? fill(g["mirror_ratio"],n) : coil.ratios
        lengths=coil===nothing ? fill(g["length_m"]/2,n) : coil.connection_length
        barrier=2BENCHMARK_EV*get(config["transport"],"end_barrier_V",0.0)
        birth_fraction=zeros(n)
        escape_frequency=zeros(n)
        for i in findall(opened)
            # Stable loss-cone fraction 1-sqrt(1-delta) and mean
            # |v_parallel| over the outgoing isotropic cone.
            delta=clamp((1-barrier/alpha_e)/ratios[i],0.0,1.0)
            pitch=sqrt(1-delta)
            birth_fraction[i]=delta/(1+pitch)
            escape_frequency[i]=sqrt(2alpha_e/(4.0015BENCHMARK_U))*(1+pitch)/(2lengths[i])
        end
        alpha_escape!("open_loss_cone_alpha","axial_alpha_loss",birth_fraction,escape_frequency)
    end
    push!(releases,"dt_reaction")
    neutron_region=region_start()
    neutron_inventory=store("neutron_energy",zeros(n);nonnegative=true,scale=1.0,rate_scale=1e6)
    neutron_loss=compute("neutron_transit",["u"=>neutron_inventory,"tau"=>neutron_flight],
        "out"=>benchmark_node("divide","W/m^3","cells","\$u","\$tau"))
    if plant===nothing
        power_port("neutron_kinetic_escape","neutron_energy",neutron_loss,"loss";port="neutrons_out")
    else
        delete!(uses,"neutrons_out")
        bind_neutron_heat!(g,neutron_transport,plant,blanket,"neutron_energy",neutron_loss,parameter,compute,power_port)
    end
    source_eV=neutron_transport===nothing ? BENCHMARK_DT_NEUTRON_EV :
        get(neutron_transport,:source_shell_energies_eV,get(neutron_transport,:source_neutron_energy_eV,BENCHMARK_DT_NEUTRON_EV))
    kinetic_e=source_eV.*BENCHMARK_EV.-neutron_e
    if !iszero(kinetic_e)
        # The burn-window source includes reactant kinetic energy in addition to D-T rest-mass release.
        energy=parameter("neutron_birth_ion_energy_per_reaction","J",kinetic_e;shape=kinetic_e isa Real ? "scalar" : "cells")
        rate=dt_birth_rate("neutron_birth_ion_energy_events")
        transfer=compute("neutron_birth_ion_energy_power",["r"=>rate,"e"=>energy],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$e"))
        exchange("neutron_birth_ion_energy_transfer","ion_energy","neutron_energy",transfer)
    end
    finish_region("neutron_transport","Neutron transit, wall, blanket and winding heat routing",neutron_region)
    allocations=[Dict("name"=>"alpha","energy"=>Dict("value"=>alpha_e,"unit"=>"J"),
            "destinations"=>[Dict("store"=>"alpha_energy","value"=>alpha_e,"unit"=>"J")]),
        Dict("name"=>"neutron","energy"=>Dict("value"=>neutron_e,"unit"=>"J"),
            "destinations"=>[Dict("store"=>"neutron_energy","value"=>neutron_e,"unit"=>"J")])]
    extra=Dict("required_closure_category"=>reaction_category,
        "conservation_laws"=>["nucleon_number","charge_number"],
        "release_energy"=>Dict("value"=>alpha_e+neutron_e,"unit"=>"J"),"reaction_channels"=>allocations)
    if radial_volume_ratio!==nothing
        push!(reaction_inputs,"volume_ratio"=>radial_volume_ratio)
        extra["spatial_relation"]=Dict("volume_ratio_input"=>"volume_ratio")
    end
    process("dt_reaction","reaction",[("deuterium",-1.0,"1"),("tritium",-1.0,"1"),("helium",1.0,"1"),
            ("neutrons",1.0,"1"),("alpha_energy",alpha_e,"J"),("neutron_energy",neutron_e,"J")],
        reaction_inputs;extra)
    neutron_e .+ kinetic_e
end
