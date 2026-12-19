"""Return the area of the two physical axial openings in the accepted mesh.

The filled area of each opening is the explicitly declared uniform SOL load
footprint on its end plane. Collector structures and local heat peaking are
outside this boundary contract.
"""
function open_bore_footprint(assembly)
    geometry=assembly.geometry
    port=geometry.solids[only(assembly.port_indices)]
    box=first(port.nodes)
    half_area=port.volume_m3/(box.hi[3]-box.lo[3])
    wall=first(geometry.solids[assembly.first_wall_boundary].nodes)
    (;area_m2=2half_area,patches=[(z_m=z,area_m2=half_area) for z in (wall.lo[3],wall.hi[3])])
end

"""Seed the seven populations from the local measured D/T/e Maxwellian card.

Trace ash and tungsten populations are explicit initial modelling inputs.
Their charge is taken from the fuel share to preserve electron density.
"""
function k_open_burn_population(grid,species;ash_fraction=1e-6,tungsten_fraction_per_charge=1e-8)
    D,T,electron=species
    [(s.charge_number) for s in species]==[1,1,-1] || throw(ArgumentError("expected D, T and electron profiles"))
    all(x->isfinite(x)&&x>0,(ash_fraction,tungsten_fraction_per_charge)) ||
        throw(ArgumentError("positive finite initial impurity fractions required"))
    ne=electron.density_m3/Edge.density_unit
    ash=ne*ash_fraction;w=ne*tungsten_fraction_per_charge
    fuel=ne-2ash-sum(Edge.charge_numbers[5:7])*w
    fuel>0 || throw(ArgumentError("trace ion charges exceed the electron density"))
    ratio=D.density_m3/(D.density_m3+T.density_m3)
    density=(ratio*fuel,(1-ratio)*fuel,ash,ne,w,w,w)
    ion_temperature=(D.temperature_J+T.temperature_J)/(2Edge.keV_J)
    temperature=(D.temperature_J/Edge.keV_J,T.temperature_J/Edge.keV_J,ion_temperature,
        electron.temperature_J/Edge.keV_J,ion_temperature,ion_temperature,ion_temperature)
    hcat((Edge.maxwell_population(grid,i,density[i],temperature[i]) for i in 1:7)...)
end

"""Project the recorded thermal moments onto the existing uniform mainline shell card."""
function project_open_burn_shell_start!(config,moments,shell_volume_m3)
    labels=moments["species"]
    labels==string.(collect(Edge.species_ids)) || throw(ArgumentError("unexpected burn inventory species"))
    density=moments["density_m3"];energy=moments["kinetic_energy_J_m3"]
    length(density)==length(energy)==length(labels) &&
        all(x->isfinite(x) && x>=0,density) && all(x->isfinite(x) && x>=0,energy) ||
        throw(ArgumentError("invalid beginning-of-window thermal moments"))
    volume=moments["volume_m3"]
    all(x->isfinite(x) && x>0,(volume,shell_volume_m3,density[4],sum(density[1:3]))) ||
        throw(ArgumentError("burn and mainline shell require positive physical inventories and volumes"))
    volume_ratio=volume/shell_volume_m3
    electron_density=density[4]*volume_ratio
    ash_fraction=density[3]/density[4]
    sol=get(config,"sol_two_zone",Dict())
    trace=get(config,"impurity_lines",Dict())
    displaced_charge=get(sol,"mean_charge",0.)*get(sol,"impurity_fraction",0.)*get(sol,"core_penetration",0.)+
        get(trace,"electron_fraction",0.)*get(trace,"mean_charge",0.)
    represented_ion_density=electron_density*(1-ash_fraction-displaced_charge)
    isfinite(represented_ion_density) && represented_ion_density>0 &&
        1-2ash_fraction-displaced_charge>0 || throw(ArgumentError("projected thermal fuel density is nonpositive"))
    e=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    electron_eV=2energy[4]*volume_ratio/(3electron_density*e)
    ion_eV=2sum(energy[1:3])*volume_ratio/(3represented_ion_density*e)
    all(x->isfinite(x) && x>0,(electron_eV,ion_eV)) || throw(ArgumentError("projected thermal temperature is nonpositive"))
    plasma=config["plasma"]
    plasma["axis_density_m3"]=electron_density
    plasma["edge_density_fraction"]=1.
    for (species,temperature) in (("electron",electron_eV),("ion",ion_eV)), location in ("axis","edge")
        plasma["initial_$(species)_$(location)_eV"]=temperature
    end
    config["dt_fuel"]["initial_ash_density_fraction"]=ash_fraction
    initial_fuel=electron_density*(1-2ash_fraction-displaced_charge)*shell_volume_m3/2
    Dict("scope"=>"uniform shell projection of measured initial electron and represented thermal ion inventories",
        "upstream_volume_m3"=>volume,"shell_volume_m3"=>shell_volume_m3,
        "projected_electron_density_m3"=>electron_density,"projected_ash_density_fraction"=>ash_fraction,
        "native_fuel_displaced_charge_fraction"=>displaced_charge,
        "projected_electron_temperature_eV"=>electron_eV,"projected_ion_temperature_eV"=>ion_eV,
        "projected_DT_atoms_each"=>initial_fuel,"upstream_D_atoms"=>density[1]*volume,"upstream_T_atoms"=>density[2]*volume,
        "unrepresented_fast_alpha_energy_J"=>moments["fast_alpha_energy_J_m3"]*volume,
        "upstream_fast_alpha_atoms"=>moments["fast_alpha_density_m3"]*volume,
        "upstream_tungsten_thermal_energy_J"=>sum(energy[5:7])*volume,
        "limitations"=>["mainline fuel starts with equal D and T inventories",
            "radial profiles, non-Maxwellian tails and initial fast alphas are outside the shell projection"])
end

"""Bind measured fuel throughput and enthalpy through the existing open shell material port."""
function project_open_burn_fuel_inlet!(config,source,displaced_charge)
    geometry=config["geometry"]
    geometry["metric"]=="cylindrical" && !get(geometry,"reversed_topology",false) ||
        throw(ArgumentError("metered open fuel must enter a cylindrical non-reversed plasma"))
    deuterium,tritium=map(1:2) do i
        sum(source["signed_particle_ports_s"][port][i] for port in ("quasineutral_fuel","edge_neutral_gas"))
    end
    power=source["measured_fuel_feed_enthalpy_W"]
    all(x->isfinite(x) && x>0,(deuterium,tritium,power)) && 0<=displaced_charge<1 &&
        isapprox(deuterium,tritium;rtol=1e-12,atol=0) ||
        throw(ArgumentError("positive metered enthalpy and equal open-shell D/T feed required"))
    pair_rate=(deuterium+tritium)/2
    enthalpy=power/pair_rate
    k_B=FusionConceptStage01.Types.SI_BOLTZMANN_J_K
    equivalent_temperature=enthalpy/(5k_B)
    fuel=config["dt_fuel"]
    fuel["open_particles_per_species_s"]=pair_rate/(1-displaced_charge)
    fuel["inlet_temperature_K"]=equivalent_temperature
    Dict("expected_pair_rate_s"=>pair_rate,"expected_feed_enthalpy_W"=>power,
        "equivalent_inlet_temperature_K"=>equivalent_temperature,"enthalpy_J_per_pair"=>enthalpy,
        "scope"=>"metered total fuel enthalpy deposited through the existing mainline ion enthalpy port",
        "limitations"=>["the shell port lumps the upstream electron and ion feed enthalpy into the ion inventory",
            "the equivalent temperature is a port parameter; it does not resolve feed species or deposition spectra"])
end
