# A conventional throat collector specifies its *total* downstream
# expansion. Only a collector physically installed at the trace end sees
# Bmax/Bend in addition. The end of the magnetic trace alone does not
# locate a material collector. Share this choice with installation sizing.
function axial_collector_expansion(g,target,coil,areas)
    anchored=haskey(g,"expander_hydrogen")
    plane=get(target,"collector_plane",anchored ? "trace_end" : "throat")
    plane=="throat" && !anchored && return 1.
    plane=="trace_end" && coil!==nothing ||
        throw(ArgumentError("a downstream collector requires a resolved axial field line"))
    weights=areas.*coil.inverse_mirror
    expansion=dot(weights,coil.expansions)/sum(weights)
    isfinite(expansion) && expansion>=1 || throw(DomainError(expansion,"invalid flux expansion"))
    expansion
end

function vacuum_sol_geometry_digest(g,target)
    equilibrium=g["toroidal_equilibrium"]
    geometry=Dict{String,Any}(k=>g[k] for k in ("radius_m","major_radius_m","elongation","triangularity") if haskey(g,k))
    surfaces=get(equilibrium,"vacuum_flux_surfaces",nothing)
    surfaces===nothing || (geometry["surfaces"]=filter(p->first(p)!="source",surfaces))
    geometry["winding"]=winding_geometry_identity(canonical_winding.(shell_curve_coils(g)))
    if haskey(g,"first_wall_radius_m") || haskey(get(g,"radial_build",Dict()),"sol_m")
        geometry["first_wall_radius_m"]=vacuum_first_wall_radius(g)
    end
    geometry["collector"]=Dict(k=>target[k] for k in ("incidence_angle_rad","flux_expansion","open_field_surface") if haskey(target,k))
    discovery_contract_digest(geometry)
end

function vacuum_sol_connection(g,target,model)
    connection=get(model,"vacuum_open_connection",nothing)
    connection===nothing && throw(DomainError(g["metric"],
        "vacuum toroidal exhaust requires a referenced open field-line connection to the collector"))
    connection isa AbstractDict || throw(ArgumentError("vacuum SOL connection must be a table"))
    source=get(connection,"source","")
    source isa AbstractString && (startswith(source,"https://") || startswith(source,"doi:")) ||
        throw(ArgumentError("vacuum toroidal SOL connection needs a reference source"))
    digest=get(connection,"geometry_sha256",nothing)
    digest==vacuum_sol_geometry_digest(g,target) ||
        throw(DomainError(digest,"vacuum SOL connection belongs to a different field or collector"))
    area,length_m=get(connection,"upstream_area_m2",nothing),get(connection,"connection_length_m",nothing)
    all(x->finite_concept_value(x) && x>0,(area,length_m)) ||
        throw(ArgumentError("vacuum SOL connection needs positive area and length"))
    (;area,length_m,source,parallel_target_area=nothing,area_error=nothing,length_error=nothing,target_area_error=nothing)
end

const NATIVE_VACUUM_SOL_GAP="Native vacuum field-line tracing covers a finite launch grid. Finite-beta equilibrium deformation, 3D cross-field drifts and coupled neutral transport remain unquantified. The collector footprint and detachment require independent 3D verification such as EMC3-EIRENE."

function native_vacuum_sol_connection(result)
    relative(range,value)=(min(0.0,first(range)/value-1),max(0.0,last(range)/value-1))
    (;result...,source="Native 3D Biot–Savart tracing to the declared material envelope",
        area_error=relative(result.area_range,result.area),
        target_area_error=relative(result.target_area_range,result.parallel_target_area),
        length_error=relative(result.length_range,result.length_m))
end

# The records bind declared upstream table bytes. They cannot demonstrate
# that a supplied source really is independent of an undisclosed dataset.
function validation_lineage(c,base,origin)
    fit=get(c,"calibration_tables",nothing)
    selected=get(c,"selection_tables",nothing)
    hashes=get(c,"table_sha256",nothing)
    fit isa AbstractVector && !isempty(fit) && selected isa AbstractVector &&
        hashes isa AbstractDict || throw(ArgumentError("missing calibration or selection history"))
    used=[fit;selected]
    all(x->x isa AbstractString && !isempty(strip(x)),[used;base;origin]) ||
        throw(ArgumentError("missing validation provenance"))
    canonical(x)=lowercase(strip(x))
    all(x->canonical(x) ∉ (canonical(base),canonical(origin)),used) ||
        throw(ArgumentError("validation table used for calibration or selection"))
    all([used;base]) do k
        h=get(hashes,k,nothing)
        h isa AbstractString && occursin(r"^[0-9a-f]{64}$",h)
    end || throw(ArgumentError("missing source table digest"))
    all(k->hashes[k]!=hashes[base],used) || throw(ArgumentError("shared validation table bytes"))
    (;calibration_tables=fit,selection_tables=selected,table_sha256=hashes)
end

const HYDROGEN_SOL_FIELDS=("Tmin_K","Tmax_K","nmin_m3","nmax_m3","molecular_density_m3",
    "effective_MAR_m3_s","temperature_exponent")
hydrogen_sol_fields()=zip(HYDROGEN_SOL_FIELDS,("K","K","1/m^3","1/m^3","1/m^3","m^3/s","1"))

function hydrogen_sol_contract(c,sigma)
    keys_expected=HYDROGEN_SOL_FIELDS
    c isa AbstractDict && Set(keys(c))==Set((keys_expected...,"rate_source","holdout_source","holdout",
        "relative_error","calibration_tables","selection_tables","table_sha256","holdout_table")) &&
        all(k->card_number(c[k]),keys_expected) && all(k->c[k] isa AbstractString && !isempty(strip(c[k])),
        ("rate_source","holdout_source")) && c["rate_source"]!=c["holdout_source"] ||
        throw(ArgumentError("incomplete hydrogen reaction contract"))
    lineage=validation_lineage(c,c["holdout_table"],c["holdout_source"])
    c["rate_source"] in lineage.calibration_tables &&
        0<c["nmin_m3"]<=c["nmax_m3"] && c["effective_MAR_m3_s"]>0 &&
        c["molecular_density_m3"]>=0 && card_number(sigma) && sigma>0 ||
        throw(ArgumentError("untraced molecular calibration or invalid density"))
    bound=c["relative_error"]
    card_number(bound) && 0<bound<1 && c["holdout"] isa AbstractVector && !isempty(c["holdout"]) ||
        throw(ArgumentError("missing independent molecular error envelope"))
    for row in c["holdout"]
        row isa AbstractDict || throw(ArgumentError("invalid molecular holdout row"))
        T=get(row,"temperature_K",nothing)
        rate=get(row,"effective_MAR_m3_s",nothing)
        n=get(row,"electron_density_m3",nothing)
        card_number(T) && card_number(rate) && card_number(n) && c["nmin_m3"]<=n<=c["nmax_m3"] &&
            get(row,"electron_distribution",nothing)=="Maxwellian" &&
            get(row,"species",nothing)=="H/H2" ||
            throw(ArgumentError("hydrogen holdout species, distribution or density outside model"))
        0.5<=T*BENCHMARK_KB/BENCHMARK_EV<=5 ||
            throw(ArgumentError("hydrogen holdout outside 0.5 to 5 eV"))
        measured=get(row,"momentum_cross_section_m2",nothing)
        card_number(measured) && measured>0 && abs(sigma/measured-1)<=bound ||
            throw(ArgumentError("missing or inconsistent momentum holdout"))
        t=T*BENCHMARK_KB/BENCHMARK_EV
        c["Tmin_K"]<=T<=c["Tmax_K"] && !isapprox(t,1.) && isfinite(rate) && rate>0 &&
            abs(c["effective_MAR_m3_s"]*t^c["temperature_exponent"]/rate-1)<=bound ||
            throw(ArgumentError("molecular holdout reused, outside domain or above error limit"))
    end
    hydrogen_sol_fields()
end

function bind_two_zone_exhaust!(g,geometry,target,model,ne,mi,field,sol_power,outflows,
        parameter,compute,power_port,boundary,obs;coil,open_sol,bulk,traced,radial_volume_ratio=nothing,core_flow=nothing)
    maximum_detachment=model["maximum_detached_temperature_eV"]*BENCHMARK_EV/BENCHMARK_KB
    knots=model["table_temperature_K"]
    !isempty(knots) && isfinite(maximum_detachment) && first(knots)<maximum_detachment ||
        throw(ArgumentError("SOL cooling table must start below the detachment temperature limit"))
    incidence=target["incidence_angle_rad"]
    expansion=target["flux_expansion"]
    0<incidence<=π/2 && expansion>=1 || throw(DomainError(incidence,"invalid target angle or flux expansion"))
    connection=traced===nothing ? nothing : traced.connection
    upstream_area,length_m,upstream_density=if open_sol
        inner=bulk=="gas_dynamic" ? 0.0 : g["closed_radius_m"]
        outer=get(g,"axial_exhaust_radius_m",last(geometry.edges))
        areas=2π.*diff(geometry.edges.^2).*(inner .< geometry.centers .< outer)
        sum(areas)>0 || throw(ArgumentError("open two-zone exhaust needs a nonempty throat"))
        ratios=coil===nothing ? fill(g["mirror_ratio"],length(areas)) : coil.ratios
        throat=sum(areas[i]*(coil===nothing ? inv(ratios[i]) : coil.inverse_mirror[i])
            for i in eachindex(areas) if areas[i]>0)
        expansion*=axial_collector_expansion(g,target,coil,areas)
        length_m=coil===nothing ? g["length_m"]/2 : dot(areas,coil.connection_length)/sum(areas)
        measured=get(model,"vacuum_open_connection",nothing)
        if measured isa AbstractDict && get(measured,"method","")=="l5_axial_wall_connections_v1"
            value=measured["connection_length_m"]
            span=measured["sampled_length_range_m"]
            err=measured["maximum_refinement_difference_m"]
            length(span)==2 && all(finite_concept_value,[value;span;err]) &&
                0<span[1]<=value<=span[2] && 0<=err<0.01span[1] ||
                throw(ArgumentError("invalid paired L5 axial connection observation"))
            length_m=value
        end
        weights=parameter("collector_flux_tube_density_weights","1/m^3",areas./(sum(areas).*geometry.volumes_m3);shape="cells")
        density=compute("collector_upstream_density",["n"=>ne,"w"=>weights,"v"=>"parameter:cell_volume"],
            "weighted"=>benchmark_node("multiply","1/m^6","cells","\$n","\$w"),
            "out"=>benchmark_node("cell_integral","1/m^3","scalar","weighted","\$v"))
        (throat,length_m,density)
    elseif connection!==nothing
        (connection.area,connection.length_m,ne)
    else
        R,a,elongation=g["major_radius_m"],g["radius_m"],g["elongation"]
        Bp=BENCHMARK_MU0*g["plasma_current_A"]/(2π*a*sqrt((1+elongation^2)/2))
        0.15<=Bp<=0.8 || throw(DomainError(Bp,"upstream field leaves Eich target-width support"))
        length_m=if haskey(g,"curve_coils")
            Physics.trace_toroidal_surface(shell_curve_coils(g),0.97a,R,elongation,Bp,a).connection_length
        else
            π*a*field/Bp
        end
        (2π*R*0.00063*Bp^(-1.19),length_m,ne)
    end
    function current_area(id,value)
        reference=parameter(id,"m^2",value)
        radial_volume_ratio===nothing && return reference
        # Homologous transverse motion keeps the declared flux expansion and incidence fixed.
        compute(id*"_current",["reference"=>reference,"volume_ratio"=>radial_volume_ratio],
            "out"=>benchmark_node("multiply","m^2","scalar","\$reference","\$volume_ratio"))
    end
    parallel_area=if connection!==nothing && connection.parallel_target_area!==nothing
        connection.parallel_target_area*expansion
    else
        upstream_area*expansion
    end
    target_area=current_area("two_zone_projected_target_area",parallel_area/sin(incidence))
    conductivity=parameter("sol_reference_conductivity","W/(m K)",model["reference_conductivity_W_m_K"])
    if haskey(model,"mirror_flux_tube")
        profile=model["mirror_flux_tube"]
        g["metric"]=="toroidal" && length(profile)>=3 && isodd(length(profile)) &&
            all(x->finite_concept_value(x) && x>0,profile) && profile[(length(profile)+1)÷2]==1 ||
            throw(ArgumentError("invalid normalized mirror flux tube at the toroidal exhaust"))
        # A(s)*B(s) is constant. Integrating the existing Spitzer law at
        # fixed conducting power gives A_up*∫ds/A(s)/L = mean(B/B_up).
        # Keep the geometric length and target area in the radiation and
        # sheath closures. Only the integrated conductive resistance changes.
        resistance=(sum(profile)-(first(profile)+last(profile))/2)/(length(profile)-1)
        ratio=parameter("mirror_tube_relative_conductive_resistance","1",resistance)
        conductivity=compute("mirror_tube_conductivity",["uniform"=>conductivity,"resistance"=>ratio],
            "out"=>benchmark_node("divide","W/(m K)","scalar","\$uniform","\$resistance"))
    end
    refs=["ne"=>upstream_density,"power"=>sol_power,"length"=>parameter("sol_connection_length","m",length_m),
        "upstream"=>current_area("two_zone_upstream_area",upstream_area),"target"=>target_area,
        "fz"=>parameter("sol_impurity_fraction","1",model["impurity_fraction"]),
        "neutral"=>parameter(core_flow===nothing ? "sol_neutral_density" : "sol_neutral_capacity",
            "1/m^3",model["neutral_density_m3"]),
        "cx"=>parameter("sol_charge_exchange","m^2",model["momentum_cross_section_m2"]),
        "rad_length"=>parameter("sol_radiating_length_fraction","1",model["radiating_length_fraction"]),
        "mass"=>mi,"conductivity"=>conductivity,
        "reference_t"=>parameter("sol_conductivity_reference_temperature","K",model["conductivity_reference_temperature_K"]),
        "flux_limit"=>parameter("sol_free_streaming_fraction","1",model["free_streaming_fraction"]),
        "sheath"=>parameter("sol_sheath_energy_transmission","1",model["sheath_energy_transmission"]),
        "T"=>"parameter:sol_atomic_temperatures","L"=> (haskey(model,"coronal_density_interval_m3") ? "parameter:coronal_target_lines" : "parameter:sol_atomic_lines"),
        "parallel_area"=>current_area("two_zone_parallel_target_area",parallel_area)]
    arguments=["\$"*key for (key,_) in refs]
    scalar_density=if open_sol
        upstream_density
    else
        endpoint=benchmark_node("boundary_cell","1/m^3","scalar","\$ne")
        endpoint["edge"]="outer"
        compute("sol_upstream_electron_density",["ne"=>upstream_density],"out"=>endpoint)
    end
    hydrogen=get(model,"low_temperature_hydrogen",nothing)
    hydrogen_fraction=nothing
    resolved=haskey(model,"table_electron_densities_m3") || haskey(model,"coronal_density_interval_m3")
    atomic=haskey(model,"atomic_hydrogen")
    if atomic
        resolved && hydrogen===nothing && model["atomic_hydrogen"]=="maxwellian_ground_state" ||
            throw(ArgumentError("atomic hydrogen needs a density table and no molecular closure"))
        hydrogen=Dict("Tmin_K"=>0.3BENCHMARK_EV/BENCHMARK_KB,"Tmax_K"=>1000BENCHMARK_EV/BENCHMARK_KB,
            "nmin_m3"=>1e17,"nmax_m3"=>1e22,"molecular_density_m3"=>0.0,"effective_MAR_m3_s"=>0.0,
            "temperature_exponent"=>0.0,"rate_source"=>"H BEB, detailed balance, Verner-Ferland RR and cold-neutral momentum transfer")
    end
    if resolved && hydrogen===nothing
        push!(refs,"density"=>"parameter:sol_atomic_densities")
        state=compute("two_zone_sol_state",refs,
            "out"=>benchmark_node("shell_density_sol","1","scalar",arguments...,"\$density"))
        fraction=compute("two_zone_sol_radiation_fraction",["f"=>state],
            "out"=>benchmark_node("shell_checked_fraction","1","scalar","\$f"))
        fraction=compute("bounded_sol_radiation_fraction",["f"=>fraction],
            "out"=>benchmark_node("shell_checked_fraction","1","scalar","\$f"))
    elseif hydrogen===nothing
        fraction=compute("two_zone_sol_radiation_fraction",refs,
            "out"=>benchmark_node("shell_sol_fraction","1","scalar",arguments...);
            card_category="shell_sol_radiated_fraction",
            available_context_ports=["sol_upstream_electron_density"=>scalar_density])
        fraction=compute("bounded_sol_radiation_fraction",["f"=>fraction],
            "out"=>benchmark_node("shell_checked_fraction","1","scalar","\$f"))
        state=compute("two_zone_sol_state",[refs;"fraction"=>fraction],
            "out"=>benchmark_node("shell_sol_state_for_fraction","1","scalar",arguments...,"\$fraction"))
    else
        contract=atomic ? hydrogen_sol_fields() : hydrogen_sol_contract(hydrogen,model["momentum_cross_section_m2"])
        for (key,unit) in contract
            push!(refs,key=>parameter("sol_hydrogen_"*key,unit,hydrogen[key]))
        end
        if resolved
            !isempty(strip(get(model,"table_species",""))) || throw(ArgumentError("identify reactive SOL emitter"))
            push!(refs,"density"=>"parameter:sol_atomic_densities")
        end
        recycled=core_flow!==nothing
        if recycled
            branch=model["thermal_branch"]
            branch in ("hottest","coldest") || throw(ArgumentError("unknown stable SOL branch"))
            push!(refs,"core"=>core_flow,"recycling"=>parameter("wall_recycling","1",model["recycling_fraction"]),
                "branch"=>parameter("stable_thermal_branch","1",branch=="hottest" ? 1.0 : -1.0))
        end
        arguments=["\$"*key for (key,_) in refs]
        state=compute("two_zone_hydrogen_balance",refs,
            "out"=>benchmark_node(recycled ? "shell_recycled_sol" : resolved ? "shell_reactive_sol" : "shell_hydrogen_sol","1","scalar",arguments...))
        hydrogen_fraction=compute("hydrogen_loss_fraction",refs,
            "out"=>benchmark_node(recycled ? "shell_recycled_loss" : resolved ? "shell_reactive_loss" : "shell_hydrogen_loss","1","scalar",arguments...))
        fraction=compute("two_zone_sol_radiation_fraction",["total"=>state,"hydrogen"=>hydrogen_fraction],
            "out"=>benchmark_node("subtract","1","scalar","\$total","\$hydrogen"))
        units=recycled ? Physics._RECYCLED_SOL_UNITS : Physics._H_SOL_UNITS
        for diagnostic in sort!(collect(setdiff(keys(units),keys(Physics._SOL_DIAGNOSTIC_UNITS))))
            obs(diagnostic,state,hydrogen["rate_source"];unit=units[diagnostic],
                diagnostic,bounds=(0.,0.))
        end
    end
    obs("two_zone_target_temperature",state,model["source"];unit="K",diagnostic="target_temperature_K",
        relative=Tuple(model["target_temperature_relative_error"]))
    for (role,diagnostic) in (("sol_upstream_temperature","upstream_temperature_K"),
            ("sol_upstream_density","upstream_density_m3"),("sol_upstream_total_pressure","upstream_pressure_Pa"),
            ("sol_target_total_pressure","target_pressure_Pa"),("sol_parallel_heat_flux","parallel_heat_flux_W_m2"),
            ("sol_target_ion_flux","target_ion_flux_m2_s"),("sol_target_density","target_density_m3"),
            ("sol_neutral_drag","neutral_drag"))
        obs(role,state,model["source"];unit=Physics._SOL_DIAGNOSTIC_UNITS[diagnostic],
            diagnostic,bounds=(0.0,0.0))
    end
    for (role,ref,unit) in (("sol_connection_length","length","m"),("sol_upstream_area","upstream","m^2"),
            ("sol_parallel_target_area","parallel_area","m^2"),("sol_impurity_fraction","fz","1"),
            ("sol_neutral_density","neutral","1/m^3"),("sol_radiating_length_fraction","rad_length","1"),
            ("sol_sheath_energy_transmission","sheath","1"))
        from_connection=connection!==nothing && ref in ("length","upstream","parallel_area")
        source=from_connection ? connection.source : model["source"]
        relative=if from_connection
            ref=="length" ? connection.length_error :
                ref=="parallel_area" ? connection.target_area_error : connection.area_error
        end
        if core_flow!==nothing && ref=="neutral"
            obs(role,state,source;unit,diagnostic="hydrogen_cold_density_m3",bounds=(0.,0.))
        else
            obs(role,only(v for (k,v) in refs if k==ref),source;unit,relative)
        end
    end
    obs("sol_ion_mass",mi,model["source"];unit="kg",bounds=(0.0,0.0))
    obs("sol_boltzmann_constant",parameter("sol_boltzmann_constant","J/K",BENCHMARK_KB),
        "SI definition of the Boltzmann constant";unit="J/K",bounds=(0.0,0.0))
    obs("maximum_detachment_temperature",parameter("maximum_detachment_temperature","K",
        maximum_detachment),model["source"];
        unit="K",bounds=(0.0,0.0))
    rehit=get(model,"target_radiation_fraction",0.0)
    0<=rehit<1 || throw(DomainError(rehit,"invalid SOL radiative return to the target"))
    one=parameter("sol_total_power_fraction","1",1.0)
    away_fraction=if iszero(rehit)
        fraction
    else
        returned=parameter("sol_target_radiation_return_fraction","1",rehit)
        obs("sol_target_radiation_return_fraction",returned,model["source"];unit="1",bounds=(0.0,0.0))
        escaping=compute("sol_radiation_away_from_target",["f"=>fraction,"r"=>returned,
                "one"=>one],
            "elsewhere"=>benchmark_node("subtract","1","scalar","\$one","\$r"),
            "out"=>benchmark_node("multiply","1","scalar","elsewhere","\$f"))
        escaping
    end
    total_away=hydrogen_fraction===nothing ? away_fraction :
        compute("sol_total_escaping_fraction",["line"=>away_fraction,"atomic"=>hydrogen_fraction],
            "out"=>benchmark_node("add","1","scalar","\$line","\$atomic"))
    target_flux=compute("sol_target_total_heat_flux",["P"=>sol_power,"A"=>target_area,"f"=>total_away,"one"=>one],
        "fraction"=>benchmark_node("subtract","1","scalar","\$one","\$f"),
        "arriving"=>benchmark_node("multiply","W","scalar","\$P","fraction"),
        "out"=>benchmark_node("divide","W/m^2","scalar","arriving","\$A"))
    obs("sol_target_peak_heat_flux",target_flux,model["source"];unit="W/m^2",
        relative=Tuple(model["footprint_relative_error"]))
    port_rad=boundary("sol_impurity_radiation","loss")
    port_target=boundary("conducted_target_heat","loss")
    port_h=hydrogen_fraction===nothing ? nothing : boundary("sol_hydrogen_losses","loss")
    for (id,total) in zip(("electron","ion"),outflows)
        radiation=compute(id*"_sol_radiation",["p"=>total,"f"=>away_fraction],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$p","\$f"))
        remaining=total
        if hydrogen_fraction!==nothing
            loss=compute(id*"_hydrogen_power",["p"=>total,"f"=>hydrogen_fraction],
                "out"=>benchmark_node("multiply","W/m^3","cells","\$p","\$f"))
            power_port(id*"_hydrogen_loss",id*"_energy",loss,"loss";port=port_h)
            remaining=compute(id*"_after_hydrogen",["p"=>total,"loss"=>loss],
                "out"=>benchmark_node("subtract","W/m^3","cells","\$p","\$loss"))
        end
        conducted=compute(id*"_target_conduction",["p"=>remaining,"r"=>radiation],
            "out"=>benchmark_node("subtract","W/m^3","cells","\$p","\$r"))
        power_port(id*"_sol_radiation",id*"_energy",radiation,"loss";port=port_rad,recovery="first_wall")
        power_port(id*"_target_conduction",id*"_energy",conducted,"loss";port=port_target,recovery="target")
    end
    (;fraction=total_away,area=target_area)
end
