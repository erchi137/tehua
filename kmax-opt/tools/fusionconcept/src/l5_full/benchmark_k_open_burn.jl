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

function compiled_density_impurity(sol,sem,parameters)
    F=FusionConceptStage01
    any(k->haskey(sol,k),("low_temperature_hydrogen","table_density_slices","table_electron_density_m3")) &&
        throw(ArgumentError("conflicting L5 impurity closures"))
    identity=F.sol_density_line_contract(sol)
    species=identity["species"]
    species isa AbstractString && !isempty(strip(species)) &&
        sol["source"] isa AbstractString && !isempty(strip(sol["source"])) &&
        get(sem,"sol_density_line_contract",nothing)==identity ||
        throw(ArgumentError("missing or inconsistent compiled impurity species, source or charge contract"))
    n=sol["table_electron_densities_m3"]
    t=sol["table_temperature_K"]
    rows=sol["table_line_coefficients_W_m3"]
    length(rows)==length(n) && all(x->x isa AbstractVector && length(x)==length(t),rows) ||
        throw(DimensionMismatch("invalid L5 density-major line table"))
    coeff=reduce(vcat,rows)
    F.Physics.density_line_table(t,coeff,n)
    fz,penetration,charge,extent=(identity[k] for k in
        ("fraction","core_penetration","mean_charge","radiating_length_fraction"))
    all(F.card_number,(fz,penetration,charge,extent)) && 0<fz<1 && 0<penetration<=1 &&
        charge>=1 && 0<extent<=1 && fz*penetration*charge<.15 ||
        throw(ArgumentError("unsupported L5 trace impurity"))
    for (key,value) in (("sol_atomic_temperatures",t),("sol_atomic_densities",n),("sol_atomic_lines",coeff),
            ("sol_impurity_fraction",fz),("sol_radiating_length_fraction",extent))
        get(parameters,key,nothing)==value || throw(ArgumentError("compiled L5 impurity differs at $key"))
    end
    for (id,op) in (("core_radiation_from_sol_seed","density_impurity_lines"),("two_zone_sol_state","shell_density_sol"))
        row=only(x for x in sem["computed_processes"] if x["id"]==id)
        expr=row["expression"]
        expr["nodes"][expr["root"]]["op"]==op &&
            all(get(row["inputs"],key,nothing)=="parameter:sol_atomic_"*label
                for (key,label) in (("density","densities"),("T","temperatures"),("L","lines"))) ||
            throw(ArgumentError("missing density-dependent $id operator"))
    end
    length_m=get(parameters,"sol_connection_length",nothing)
    F.card_number(length_m) && length_m>0 || throw(ArgumentError("missing compiled SOL connection length"))
    seed=only(x for x in sem["computed_processes"] if x["id"]=="core_exhaust_seed_density")
    expr=seed["expression"]
    node=expr["nodes"][expr["root"]]
    node["op"]=="scale" && node["factor"]==fz*penetration ||
        throw(ArgumentError("core trace dilution differs from the declared impurity penetration"))
    (;fraction=fz,penetration,mean_charge=charge,knots_K=t,coefficients_W_m3=coeff,densities_m3=n,
        connection_length_m=length_m,
        radiating_length_fraction=extent,species,table_sha256=identity["table_sha256"])
end

function shell_external_drive_protocol(config,sem,parameters,volumes;edges=nothing)
    inputs=Set(b["id"] for b in sem["boundaries"] if b["category"]=="input")
    plasma=Set(p["id"] for p in sem["stores"] if get(p,"region_id","")=="plasma")
    ports=sort!(unique([p["boundary_id"] for p in sem["conserved_processes"]
        if get(p,"boundary_id",nothing) in inputs &&
            any(t->t["store"] in plasma && t["coefficient"]>0,p["contributions"])]))
    declared=get(config["dt_fuel"],"external_SOL_neutral_particles_s",nothing)
    closed_valve=declared isa Real && !(declared isa Bool) && iszero(declared) && "external_SOL_neutral_in" in ports &&
        haskey(parameters,"external_SOL_neutral_pairs_rate") && all(iszero,parameters["external_SOL_neutral_pairs_rate"])
    gaps=String[]
    gas=(;)
    source=get(config["dt_fuel"],"external_SOL_neutral_source",nothing)
    if source!==nothing
        rates=parameters["external_SOL_neutral_pairs_rate"]
        schedule=Dict(k=>source[k] for k in ("startup_s","startup_ramp_s","shutdown_s","shutdown_ramp_s") if haskey(source,k))
        prefix="external_SOL_neutral_pairs_rate_"
        "external_SOL_neutral_in" in ports && length(rates)==length(volumes) &&
            all(iszero,rates[1:end-1]) && isapprox(2last(rates)*last(volumes),declared;rtol=1e-12,atol=0) &&
            all(get(parameters,prefix*chop(k;tail=2),nothing)==v for (k,v) in schedule) ||
            throw(ArgumentError("compiled atomic gas profile differs from its outer-shell declaration"))
        common=(;initial_pairs=source["initial_pairs"],peak_pairs_s=declared/2,schedule,model=source["model"])
        if source["model"]=="finite_neutral_inventory"
            gas=(;atomic_gas=merge(common,(;contract=deepcopy(source["contract"]))))
        else
            gas=(;atomic_gas=merge(common,(;conversion_error="unknown")))
            iszero(declared) || push!(gaps,"Outer-shell complete ionization has no independent conversion or escape bound")
        end
    elseif !closed_valve
        push!(gaps,"No common zero external SOL neutral gas inlet was declared and compiled")
    end
    beam=get(config,"beam",Dict())
    resolved_beam=(;)
    known=["cold_fuel_in","external_SOL_neutral_in","rf_heating","end_rf_heating"]
    if haskey(beam,"kinetic_capture")
        incident=parameters["beam_incident_profile"].*volumes
        energy=parameters["beam_energy_energy"]
        schedule=Dict(k=>beam[k] for k in ("startup_s","startup_ramp_s","shutdown_s","shutdown_ramp_s") if haskey(beam,k))
        all(k->k in ports,("neutral_beam","beam_particles_in")) &&
            all(x->isfinite(x)&&x>=0,incident) && isapprox(sum(incident),beam["injected_power_W"];rtol=1e-12,atol=0) &&
            energy==beam["energy_eV"]*FusionConceptStage01.BENCHMARK_EV &&
            all(get(parameters,"beam_incident_profile_"*chop(k;tail=2),nothing)==v for (k,v) in schedule) ||
            throw(ArgumentError("compiled incident beam differs from its spectrum, ports or timing"))
        efficiency=get(get(get(config,"l5_verification",Dict()),"power_services",Dict()),"wall_plug_efficiency",nothing)
        efficiency isa Real && !(efficiency isa Bool) && isfinite(efficiency) && 0<efficiency<=1 ||
            throw(ArgumentError("resolved atomic D beam requires a declared installed wall-plug efficiency"))
        nominal=config["plant"]["wall_plug_efficiency"][2]
        isapprox(efficiency,nominal;rtol=1e-12,atol=0) ||
            throw(ArgumentError("installed auxiliary efficiency differs from the nominal shell supply"))
        resolved_beam=(;atomic_beam=(;incident_shell_W=incident,energy_J=energy,
            bypass=beam["shine_through"],schedule,wall_plug_efficiency=efficiency))
        append!(known,["neutral_beam","beam_particles_in"])
        if beam["kinetic_capture"]=="ray_attenuated_beam"
            compiled=FusionConceptStage01.compile_beam_rays(beam,edges,config["geometry"]["length_m"])
            profile=beam["injected_power_W"].*compiled.footprint./sum(compiled.footprint)
            isapprox(incident,profile;rtol=1e-12) || throw(ArgumentError("compiled ray profile differs from chord geometry"))
            resolved_beam=(;atomic_beam=merge(resolved_beam.atomic_beam,compiled))
        else
            push!(gaps,"Isotropic D capture lacks independent transmission, pitch, stopping and supply-efficiency validation")
        end
    end
    for port in setdiff(ports,known)
        push!(gaps,"Unmatched shell plasma input port: $port")
    end
    for key in ("beam","current_drive","radial_dynamics")
        key=="beam" && hasproperty(resolved_beam,:atomic_beam) && continue
        haskey(config,key) && push!(gaps,"The $key actuator has no matched injection model")
    end
    neutral=get(parameters,"sol_neutral_density",nothing)
    impurity=get(parameters,"sol_impurity_fraction",nothing)
    neutral===nothing || iszero(neutral) || push!(gaps,"SOL neutral density (m^-3) is not a measured inlet flux")
    # A fixed trace fraction is a radiation coefficient, not a fuel inlet.
    # Apply its declared radiating fraction on each side of the separatrix.
    # The prescribed core charge is not a transported kinetic species.
    edge=(;)
    sol=get(config,"sol_two_zone",Dict())
    if haskey(sol,"table_electron_densities_m3")
        edge=(;edge_impurity=compiled_density_impurity(sol,sem,parameters))
    elseif haskey(parameters,"sol_atomic_densities") || haskey(sem,"sol_density_line_contract")
        throw(ArgumentError("compiled impurity density axis missing from original declaration"))
    elseif !iszero(something(impurity,0.)) || !iszero(get(sol,"impurity_fraction",0.))
        bindings=(("sol_impurity_fraction","impurity_fraction"),
            ("sol_atomic_temperatures","table_temperature_K"),
            ("sol_atomic_lines","table_line_coefficients_W_m3"),
            ("sol_radiating_length_fraction","radiating_length_fraction"))
        if 0<get(sol,"core_penetration",0.)<=1 && get(sol,"mean_charge",0.)>=1 &&
                all(p->haskey(parameters,p[1]) && parameters[p[1]]==get(sol,p[2],nothing),bindings)
            edge=(;edge_impurity=(;fraction=impurity,penetration=sol["core_penetration"],
                mean_charge=sol["mean_charge"],knots_K=parameters["sol_atomic_temperatures"],
                coefficients_W_m3=parameters["sol_atomic_lines"],
                radiating_length_fraction=parameters["sol_radiating_length_fraction"]))
        else
            push!(gaps,"SOL impurity requires matched fractions, core charge and the same radiation table")
        end
    end
    ion_W=electron_W=0.
    rf_ports=NamedTuple[]
    for key in ("rf","end_rf")
        haskey(config,key) || continue
        rf=config[key]
        profile=parameters[key*"_heating_profile"]
        incident=profile.*volumes
        bypass=get(rf,"outside_core_fraction",0.)
        power=sum(incident)*(1-bypass)
        fraction=get(rf,"ion_power_fraction",0.)
        ion_W+=power*fraction;electron_W+=power*(1-fraction)
        schedule=Dict(k=>rf[k] for k in ("startup_s","startup_ramp_s","shutdown_s","shutdown_ramp_s","sin2_period_s") if haskey(rf,k))
        if haskey(rf,"cycle_duty")
            edges=FusionConceptStage01.shell_fixed_cycle(config)["phase_edges_s"]
            rf["cycle_duty"]=="linear_ramps" && isempty(schedule) &&
                all(i->get(parameters,key*"_heating_profile_edge_$i",nothing)==edges[i+1],1:4) ||
                throw(ArgumentError("compiled RF duty differs from the phase clock"))
            schedule=Dict("cycle_edges_s"=>copy(edges))
        elseif haskey(schedule,"sin2_period_s")
            period=schedule["sin2_period_s"]
            get(parameters,key*"_heating_profile_period",nothing)==period &&
                length(schedule)==1 && period>0 || throw(ArgumentError("unmatched periodic RF declaration"))
        end
        push!(rf_ports,(;key,incident_shell_W=incident,bypass,ion_fraction=fraction,schedule))
        key*"_heating" in ports || push!(gaps,"Missing compiled $key plasma port")
    end
    (;edge...,gas...,resolved_beam...,closed_valve,declared_external_SOL_neutral_particles_s=something(declared,"undeclared"),
        rf_ports,current_drive_declared=haskey(config,"current_drive"),task_duration_s=config["run"]["duration_s"],
        sol_neutral_density_m3=something(neutral,"undeclared"),sol_impurity_fraction=something(impurity,"undeclared"),
        wall_plug_source="incident RF requires separate plant efficiency and bypass accounting",
        parallel_circuit=get(get(config,"target",Dict()),"parallel_circuit","resistive_return"),
        plasma_input_ports=ports,ion_W,electron_W,unmatched_drives=gaps)
end

"""Read the original differential inventories assembled by the mainline, before any trajectory."""
function original_shell_burn_inventory(config;task_key=nothing,shell_edges=nothing,
        task=FusionConceptStage01.concept_task_from_key(task_key,config))
    F=FusionConceptStage01
    cold_fuel=(;status="unbound",reason="no fixed-shell D/T feed is bound")
    unsupported(reason)=(;status="unsupported",reason,cold_fuel)
    haskey(config,"dt_fuel") && !haskey(config,"fuel_mixture") ||
        return unsupported("the seven-species burn projection requires the D鈥揟 shell stores")
    haskey(config,"radial_dynamics") && return unsupported("a moving shell requires a time-dependent volume map")
    subject=F.discovery_contract_digest(config)
    if task!==nothing
        # The bundle keeps the author's original candidate. Reapply the same
        # physical window and radial refinement used by the nominal solve.
        config=F.concept_config(config,task)
    elseif !haskey(config,"concept_boundary")
        throw(ArgumentError("original shell initialization requires the evaluated mainline task boundary"))
    end
    startup_moments=Ref{Any}(nothing)
    data,shells=F.concept_shell_input(config,F.CONCEPT_NOMINAL;startup_moments)
    shell_edges===nothing || shells.edges==shell_edges ||
        throw(ArgumentError("original shell grid differs from the independently exported terminal profile grid"))
    parameters=Dict(p["id"]=>p["value"] for p in data["semantic"]["parameters"])
    sol=get(config,"sol_two_zone",Dict())
    trace=get(config,"impurity_lines",Dict())
    displaced=get(sol,"mean_charge",0.)*get(parameters,"sol_impurity_fraction",0.)*get(sol,"core_penetration",0.)+
        get(trace,"mean_charge",0.)*get(trace,"electron_fraction",0.)
    if all(k->haskey(parameters,k),("cold_fuel_rate","two_neutral_fuel_enthalpy","two_fuel_ionization_energy"))
        rates=parameters["cold_fuel_rate"]
        all(x->isfinite(x)&&x>=0,rates) || throw(ArgumentError("invalid original D/T shell feed"))
        pairs_s=dot(shells.volumes_m3,rates)
        enthalpy=parameters["two_neutral_fuel_enthalpy"]
        ionization=parameters["two_fuel_ionization_energy"]
        all(x->isfinite(x)&&x>=0,(pairs_s,enthalpy,ionization)) || throw(ArgumentError("invalid original cold-fuel ports"))
        cold_fuel=(;status="computed",source="compiled_shell_cold_fuel_v1",subject,
            pairs_s,inlet_D_fraction=get(config["dt_fuel"],"cold_inlet_deuterium_fraction",0.5),
            ion_enthalpy_J_per_pair=enthalpy,electron_ionization_J_per_pair=ionization,
            shell_pair_rates_s=collect(shells.volumes_m3.*rates),prescribed_impurity_charge_fraction=displaced,
            drives=shell_external_drive_protocol(config,data["semantic"],parameters,shells.volumes_m3;edges=shells.edges))
    end
    stores=Dict(s["id"]=>s["initial_value"] for s in data["semantic"]["stores"])
    for (id,value) in stores
        if (startswith(id,"beam_group_") || id in ("beam_energy","alpha_energy","ripple_trapped_alpha","open_loss_cone_alpha")) &&
                any(!iszero,value)
            return unsupported("the shell has an initial $id inventory with no declared kinetic spectrum")
        end
    end
    d,t,he,ue,ui=(Float64.(stores[id]) for id in ("deuterium","tritium","helium","electron_energy","ion_energy"))
    0<=displaced<.15 || throw(ArgumentError("invalid shell trace-ion charge"))
    electron=(d.+t.+2he)./(1-displaced)
    ni=d.+t.+he
    all(>(0),ni) || throw(ArgumentError("empty initial shell ion inventory"))
    # The shell owns one common thermal-ion energy store and a separate electron store.
    density=hcat(d,t,he,electron)
    energy=hcat(ui.*d./ni,ui.*t./ni,ui.*he./ni,ue)
    # Carry the nominal radial closure and its physical metric with the
    # differential stores. Do not infer an internal flux from the SOL face.
    bulk=F.concept_parallel_bulk(config["geometry"],config["transport"])
    local_gb=get(config["transport"],"radial_model","local_gyro_bohm")=="local_gyro_bohm" &&
        !haskey(config,"current_free_transport")
    shell_transport=(;geometry=shells,scale=parameters["gyro_bohm_scale"],
        temperature_K=parameters["temperature_scale"],local_gb,bulk,
        outer=config["transport"]["outer"],reservoir_K=parameters["edge_temperature"],
        outer_metric_m_inv=parameters["outer_metric"])
    primitive=startup_moments[]
    startup_profiles=if primitive!==nothing
        # Repeated products and quotients can spuriously reverse an isotherm
        # by one ulp. Only the exact factors of the compiled stores may be used.
        ne=primitive.ne; ratio=primitive.ni_over_ne
        heat=1.5*F.BENCHMARK_KB
        heat.*ne.*primitive.electron_K==ue && heat.*(ne.*ratio).*primitive.ion_K==ui ||
            throw(ArgumentError("startup temperatures do not reproduce the compiled energy stores"))
        to_eV=F.BENCHMARK_KB/F.Types.SI_ELEMENTARY_CHARGE_C
        (ne,to_eV.*primitive.ion_K.*ratio,to_eV.*primitive.electron_K)
    end
    (;status="computed",volumes=shells.volumes_m3,density,energy,cold_fuel,shell_transport,
        background_charge_m3=electron.*displaced,subject,startup_profiles)
end

function thermal_shell_population(energy,volume,density,mean)
    first(energy)<mean<dot(energy,volume)/sum(volume) ||
        throw(DomainError(mean,"shell mean energy is outside the positive-temperature burn grid"))
    probability(beta)=volume.*exp.(-beta.*(energy.-first(energy)))
    mean_at(beta)=begin p=probability(beta); dot(energy,p)/sum(p) end
    lo=0.;hi=1/mean
    while mean_at(hi)>mean
        hi*=2
    end
    for _ in 1:64
        mid=(lo+hi)/2
        mean_at(mid)>mean ? (lo=mid) : (hi=mid)
    end
    p=probability((lo+hi)/2)
    (density/sum(p)).*p
end

discrete_thermal_population(grid,k,density,mean)=thermal_shell_population(grid.energy,view(grid.volumes,:,k),density,mean)

"""Recover each thermal spectrum on its original shell volume."""
function shell_burn_populations(inventory,grid,burn_volume)
    weights=inventory.volumes
    all(>(0),weights) && isfinite(burn_volume) && burn_volume>0 ||
        throw(ArgumentError("invalid shell-to-burn volume map"))
    zones=[zeros(length(grid.energy),length(Edge.species_ids)) for _ in weights]
    for k in 1:4, i in eachindex(weights)
        n=inventory.density[i,k]; u=inventory.energy[i,k]
        iszero(n) && iszero(u) && continue
        isfinite(n) && n>0 && isfinite(u) && u>0 || throw(ArgumentError("invalid declared thermal shell inventory"))
        mean=u/(n*Edge.keV_J)
        # Invert the discrete thermal moment, including truncation at the top
        # of the grid. A shell outside positive-temperature support is a gap.
        zones[i][:,k].=discrete_thermal_population(grid,k,n/Edge.density_unit,mean)
    end
    zones
end

"""Retain initial shell sources on the original volumes and the legacy mixed seed."""
function project_shell_burn_population(inventory,grid,burn_volume;zone_volumes=nothing)
    weights=inventory.volumes
    zones=shell_burn_populations(inventory,grid,burn_volume)
    sources=Edge.shell_reaction_sources(grid,zones,weights)
    pop=zeros(size(first(zones)))
    for i in eachindex(weights)
        pop.+=zones[i].*(weights[i]/burn_volume)
        all(isapprox.(sources[i].particles[1:4],inventory.density[i,:].*weights[i];rtol=1e-12,atol=0)) &&
            all(isapprox.(sources[i].thermal_J[1:4],inventory.energy[i,:].*weights[i];rtol=1e-12,atol=0)) ||
            error("local projection lost a thermal moment")
    end
    original_n=vec(inventory.density'*weights);original_J=vec(inventory.energy'*weights)
    projected_n=vec(sum(pop[:,1:4];dims=1)).*(burn_volume*Edge.density_unit)
    projected_J=vec(pop[:,1:4]'*grid.energy).*(burn_volume*Edge.density_unit*Edge.keV_J)
    all(isapprox.(original_n,projected_n;rtol=1e-12,atol=0)) &&
        all(isapprox.(original_J,projected_J;rtol=1e-12,atol=0)) || error("shell-to-burn projection lost an extensive moment")
    background=dot(weights,inventory.background_charge_m3)
    evidence=Dict{String,Any}("status"=>"computed","method"=>"shell_initial_differential_moments_v1",
        "concept_fingerprint"=>inventory.subject,"species"=>string.(collect(Edge.species_ids[1:4])),
        "shell_particles"=>original_n,"burn_particles"=>projected_n,"shell_thermal_energy_J"=>original_J,
        "burn_thermal_energy_J"=>projected_J,"shell_volume_m3"=>sum(weights),"burn_volume_m3"=>burn_volume,
        "static_background_positive_charges"=>background,
        "initial_shell_sources"=>Receipts.portable_mhd(sources),
        "source_time_s"=>0.,"source_species"=>string.(collect(Edge.species_ids)),
        "initial_shell_neutron_s"=>sum(row.neutron_s for row in sources),
        "mixed_seed_neutron_s"=>Edge.reaction_moments(grid,pop).events*burn_volume*Edge.density_unit,
        "limitations"=>["Unresolved shell spectra use discrete thermal distributions; subsequent burn transport is spatially lumped.",
            "Prescribed trace-ion charge has no independent shell energy store or declared kinetic spectrum. Its dynamics are unrepresented."])
    seed=(;initial_population=pop,background_charge_m3=background/burn_volume,initial_projection=evidence)
    zone_volumes===nothing && return seed
    length(zone_volumes)==length(weights) && all(v->isfinite(v) && v>0,zone_volumes) &&
        isapprox(sum(zone_volumes),burn_volume;rtol=1e-12,atol=0) ||
        throw(DimensionMismatch("one nested physical emission region per mainline shell required"))
    closure=get(inventory,:shell_transport,nothing)
    if closure===nothing || !closure.local_gb || !(closure.bulk in ("gas_dynamic","closed_field_core"))
        evidence["spatial_gap"]="no matched internal spectral exchange law for the declared transport and topology"
        return seed
    end
    # Conserve extensive moments shell by shell when the transport mesh
    # approximates a curved analytic surface with flat faces.
    populations=[zones[i].*(weights[i]/zone_volumes[i]) for i in eachindex(weights)]
    evidence["actual_shell_volumes_m3"]=collect(zone_volumes)
    evidence["mapped_shell_sources"]=Receipts.portable_mhd(Edge.shell_reaction_sources(grid,populations,zone_volumes))
    evidence["limitations"]=["Isotropic thermal seed and local gyro-Bohm exchange of thermal spectra.",
        "The orbit loss probability and measured transport response are shared over the flux tubes.",
        "No independent trace-ion spectrum or inter-shell fast-alpha orbit redistribution."]
    merge(seed,(;shell_state=(;populations,volumes=collect(zone_volumes),closure)))
end

"""Map extensive inventories back to the corresponding analytic shells at the observation start."""
function project_open_burn_shell_start!(config,moments,shell_volume_m3;
        shell_moments=nothing,shell_volumes=nothing)
    shell_moments===nothing && return project_uniform_burn_start!(config,moments,shell_volume_m3)
    shell_volumes!==nothing && length(shell_volumes)==length(shell_moments)==config["run"]["shells"] &&
        all(v->isfinite(v) && v>0,shell_volumes) &&
        isapprox(sum(shell_volumes),shell_volume_m3;rtol=1e-12) &&
        isapprox(sum(m["volume_m3"] for m in shell_moments),moments["volume_m3"];rtol=1e-12) ||
        throw(ArgumentError("inconsistent kinetic or analytic shell volume partition"))
    for key in ("density_m3","kinetic_energy_J_m3","fast_alpha_density_m3","fast_alpha_energy_J_m3")
        local_sum=sum(m[key]*m["volume_m3"] for m in shell_moments)
        total=moments[key]*moments["volume_m3"]
        all(isapprox.(local_sum,total;rtol=1e-12,atol=0)) ||
            throw(ArgumentError("shell inventories disagree with total $key"))
    end
    scratch=deepcopy(config)
    rows=[project_uniform_burn_start!(scratch,m,v) for (m,v) in zip(shell_moments,shell_volumes)]
    for row in rows, fuel in ("D","T")
        isapprox(row["upstream_$(fuel)_atoms"],row["projected_DT_atoms_each"];rtol=1e-12) ||
            throw(ArgumentError("shell charge and equal D-T fuel are incompatible with measured $fuel"))
    end
    summary=project_uniform_burn_start!(config,moments,shell_volume_m3)
    config["plasma"]["initial_shell_thermal_profile"]=Dict(
        "volumes_m3"=>collect(shell_volumes),
        "electron_density_m3"=>[r["projected_electron_density_m3"] for r in rows],
        "ash_fraction"=>[r["projected_ash_density_fraction"] for r in rows],
        "electron_eV"=>[r["projected_electron_temperature_eV"] for r in rows],
        "ion_eV"=>[r["projected_ion_temperature_eV"] for r in rows])
    merge(summary,Dict("scope"=>"shell-resolved thermal projection; scalar moments are volume summaries",
        "shells"=>rows,"limitations"=>["Equal D-T inventory in each shell; no nonthermal tail or fast-alpha projection."]))
end

function project_uniform_burn_start!(config,moments,shell_volume_m3)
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
    haskey(plasma,"closed_mean_density_m3") && (plasma["closed_mean_density_m3"]=electron_density)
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
    if haskey(config["dt_fuel"],"external_SOL_neutral_source") || haskey(get(config,"beam",Dict()),"kinetic_capture") ||
            get(config["dt_fuel"],"cold_inlet_deuterium_fraction",0.5)!=0.5
        throw(ArgumentError("independent gas and beam sources cannot be merged into a uniform fuel port"))
    end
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
