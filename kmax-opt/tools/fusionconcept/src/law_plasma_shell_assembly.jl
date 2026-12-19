"""Assemble shell plasma physics as an ordinary conserved semantic input."""
function plasma_shell_input(config, scenario; benchmark_exhaust=nothing, geometry_reference=nothing,module_error_sample=Dict{String,Float64}(),startup_moments=nothing)
    modules=shell_module_bindings(config;error_sample=module_error_sample)
    module_limits=Dict{String,Any}()
    g, p, run = (config[k] for k in ("geometry","plasma","run"))
    radius, n = g["radius_m"], run["shells"]
    edges = Float64.(get(run,"shell_edges_m",range(0.0,radius;length=n+1)))
    length(edges)==n+1 && first(edges)==0 && last(edges)==radius && all(>(0),diff(edges)) ||
        throw(ArgumentError("shell edges must increase from zero to the declared outer radius"))
    geometry=benchmark_shell_geometry(g,edges)
    if geometry_reference===nothing
        prepared=shell_geometry_inputs(config,geometry)
    else
        isassigned(geometry_reference) || (geometry_reference[]=shell_geometry_inputs(config,geometry); true)
        prepared=geometry_reference[]
    end
    magnet=prepared.magnet
    neutron_transport=prepared.neutron
    v=geometry.volumes_m3
    volume=sum(v)
    core_radius=get(g,"closed_radius_m",radius)
    core_radius in edges[2:end] || throw(ArgumentError("closed plasma edge must coincide with a shell face"))
    x=geometry.centers/core_radius
    core=x.<1
    coil=prepared.coil
    traced=prepared.traced
    vacuum=coil===nothing ? shell_vacuum_field(g,geometry) : coil.vacuum
    has_surface_map=haskey(get(g,"toroidal_equilibrium",Dict()),"vacuum_flux_surfaces")
    field=norm(vacuum[:,has_surface_map ? 1 : size(vacuum,2)])
    local_field=coil===nothing ? field : coil.local_field
    field_shape=coil===nothing ? "scalar" : "cells"
    mixture_spec=get(config,"fuel_mixture",nothing)
    mixture=mixture_spec===nothing ? nothing : shell_fuel_mixture(mixture_spec)
    mass=(mixture===nothing ? p["ion_mass_u"] : mixture.mass_u)*BENCHMARK_U
    x_core=min.(x,1.0)
    density_shape=1 .- (1-p["edge_density_fraction"]).*x_core.^2
    axis_density=if haskey(p,"closed_mean_density_m3")
        p["closed_mean_density_m3"]*sum(v[core])/dot(v[core],density_shape[core])
    else
        p["axis_density_m3"]
    end
    density=axis_density.*density_shape.*scenario["density"]
    fuel_shape = if haskey(config,"dt_fuel") && haskey(config["dt_fuel"],"annular_closed_fueling")
        annulus=config["dt_fuel"]["annular_closed_fueling"]
        0<annulus["center_fraction"]<1 && annulus["width_fraction"]>0 && annulus["relative_peak"]>0 ||
            throw(ArgumentError("invalid annular fueling footprint"))
        profile=1 .+ annulus["relative_peak"].*exp.(-((x.-annulus["center_fraction"])./annulus["width_fraction"]).^2)
        density[core].*=profile[core] ./ (dot(v[core],profile[core])/sum(v[core]))
        profile
    else
        ones(n)
    end
    initial_temperature(axis,edge) = BENCHMARK_EV/BENCHMARK_KB .* (axis .+ (edge-axis).*x_core.^2)
    te=initial_temperature(p["initial_electron_axis_eV"],p["initial_electron_edge_eV"])
    ti=initial_temperature(p["initial_ion_axis_eV"],p["initial_ion_edge_eV"])
    thermal_profile=get(p,"initial_shell_thermal_profile",nothing)
    if thermal_profile!==nothing
        all(core) && mixture===nothing && haskey(config,"dt_fuel") &&
            !haskey(config["dt_fuel"],"annular_closed_fueling") && !haskey(p,"initial_closed_pressure_shape") ||
            throw(ArgumentError("incompatible fuel or pressure profile for measured D-T shells"))
        for key in ("volumes_m3","electron_density_m3","electron_eV","ion_eV","ash_fraction")
            values=get(thermal_profile,key,nothing)
            values isa AbstractVector && length(values)==n &&
                all(a->isfinite(a) && (key=="ash_fraction" ? 0<=a<0.5 : a>0),values) ||
                throw(ArgumentError("invalid shell thermal profile $key"))
        end
        all(isapprox.(thermal_profile["volumes_m3"],v;rtol=1e-12,atol=0)) ||
            throw(ArgumentError("shell volume changed since thermal projection"))
        density=thermal_profile["electron_density_m3"].*scenario["density"]
        te=thermal_profile["electron_eV"].*(BENCHMARK_EV/BENCHMARK_KB)
        ti=thermal_profile["ion_eV"].*(BENCHMARK_EV/BENCHMARK_KB)
    end
    if any(.!core)
        profile=p["open_shell_profile"]
        n_open,te_open,ti_open=benchmark_open_profile(profile,geometry.centers[.!core].-core_radius,radius-core_radius,
            get(scenario,"open_decay",1.0),axis_density*p["edge_density_fraction"],
            p["initial_electron_edge_eV"],p["initial_ion_edge_eV"])
        density[.!core]=n_open.*scenario["density"]
        te[.!core]=te_open.*(BENCHMARK_EV/BENCHMARK_KB)
        ti[.!core]=ti_open.*(BENCHMARK_EV/BENCHMARK_KB)
    end
    name=config["case"]["id"]
    parameters=Dict{String,Any}[]; stores=Dict{String,Any}[]
    computed=Dict{String,Any}[]; processes=Dict{String,Any}[]
    boundaries=Dict{String,Any}[]; observations=Dict{String,Any}()
    categories=Dict{String,String}(); uses=Dict{String,String}()
    thermal_exhaust=String[]; plant_heat=String[]
    releases=String[]; energy_owners=Dict{String,String}(); material_stores=String[]
    energy_offsets=Dict{String,String}()
    reaction_reservoirs=Dict{String,String}()
    material_terms=String[]; energy_terms=String[]
    sem=Dict{String,Any}("version"=>1,"model_id"=>name,
        "regions"=>[Dict("id"=>"plasma","geometry_kind"=>"shells","owner"=>"plasma")],
        "parameters"=>parameters,"stores"=>stores,"computed_processes"=>computed,
        "conserved_processes"=>processes,"boundaries"=>boundaries)
    data=Dict("candidate"=>Dict("id"=>name,"name"=>config["case"]["name"],"format_version"=>1),
        "semantic"=>sem)
    regions=Tuple{String,String,Dict}[]
    region_start()=shell_region_start(sem)
    function finish_region(id,basis,start)
        push!(regions,(id,basis,shell_region_members(sem,start)))
    end
    function typed(unit,shape)
        result=Dict{String,Any}("unit"=>unit,"shape"=>shape)
        shape=="scalar" || merge!(result,Dict("space"=>"radial","spatial_extents"=>[shape=="cells" ? n : n+1]))
        result
    end
    function parameter(id,unit,value;shape="scalar")
        type=shape=="vector" ? Dict("unit"=>unit,"shape"=>shape,"component_extents"=>[length(value)]) : typed(unit,shape)
        push!(parameters,merge(type,Dict("id"=>id,"value"=>value)))
        "parameter:"*id
    end
    function store(id,value; species=nothing, nonnegative=false, scale=maximum(value),
            rate_scale=scale/run["duration_s"],region="plasma")
        quantity,unit=species===nothing ? ("energy_density","J/m^3") : ("species_density","1/m^3")
        row=merge(typed(unit,"cells"),Dict("id"=>id,"quantity"=>quantity,"initial_value"=>value,
            "reference_scale"=>scale,"reference_rate_scale"=>rate_scale,"region_id"=>region,"ownership"=>id,
            "thermal"=>false,"physical_domain"=>nonnegative ? "nonnegative" : "positive","initial_role"=>"independent"))
        if species===nothing
            row["energy_role"]="inventory"
            energy_owners[id]=id
        else
            row["conserved_properties"]=Dict("nucleon_number"=>species[1],"charge_number"=>species[2])
            push!(material_stores,id)
        end
        push!(stores,row)
        "store:"*id
    end
    function scalar_store(id,quantity,unit,value;region,domain="positive",lower_bound=nothing,
            scale=max(abs(value),1.0),rate_scale=nothing,initial_rate_guess=nothing)
        row=Dict("id"=>id,"quantity"=>quantity,"unit"=>unit,"shape"=>"scalar","initial_value"=>value,
            "reference_scale"=>scale,"reference_rate_scale"=>min(scale/run["duration_s"],something(rate_scale,Inf)),
            "region_id"=>region,
            "ownership"=>id,"thermal"=>false,"physical_domain"=>domain,
            "initial_role"=>"independent")
        lower_bound===nothing || (row["lower_bound"]=lower_bound)
        initial_rate_guess===nothing || (row["initial_rate_guess"]=initial_rate_guess)
        if quantity=="energy"
            row["energy_role"]="inventory"
            energy_owners[id]=id
        end
        push!(stores,row)
        "store:"*id
    end
    function expression(args;root="out")
        Dict("root"=>root,"nodes"=>Dict(args))
    end
    function compute(id,inputs,pairs...;layer="G1",card_category="",model_error=nothing,available_context_ports=Pair{String,String}[])
        nodes=Dict(pairs)
        if !isempty(card_category)
            nodes["root"]=pop!(nodes,"out")
        end
        root=isempty(card_category) ? "out" : "root"
        row=Dict("id"=>id,"layer"=>layer,"inputs"=>Dict(inputs),"expression"=>expression(nodes;root))
        isempty(card_category) || (row["model_card_category"]=card_category)
        isempty(available_context_ports) || (row["available_context_ports"]=Dict(available_context_ports))
        model_error===nothing || (row["model_error"]=model_error)
        push!(computed,row)
        "process:"*id
    end
    function process(id,kind,contributions,inputs,pairs...;boundary_id="",extra=Dict())
        terms=Dict{String,Any}[]
        for (store_id,coefficient,unit) in contributions
            if store_id in material_stores
                push!(material_terms,"$id:$store_id")
            elseif haskey(energy_owners,store_id)
                push!(energy_terms,"$id:$store_id")
            end
            push!(terms,Dict("store"=>store_id,"coefficient"=>coefficient,"unit"=>unit))
        end
        row=merge(Dict{String,Any}("id"=>id,"balance_kind"=>kind,"contributions"=>terms,"inputs"=>Dict(inputs)),extra)
        isempty(boundary_id) || (row["boundary_id"]=boundary_id)
        isempty(pairs) || (row["expression"]=expression(pairs))
        push!(processes,row)
    end
    function boundary(id,use;category="heat", exchange="power")
        push!(boundaries,Dict("id"=>id,"exchange_type"=>exchange,"external_medium"=>replace(id,"_"=>" "),
            "category"=>use,"side"=>"system_boundary_exchange","sign"=>use=="input" ? -1.0 : 1.0))
        categories[id]=category
        exchange in ("power","material") && (uses[id]=use)
        id
    end
    function exchange(id,from,to,rate)
        process(id,"internal_exchange",[(from,-1.0,"1"),(to,1.0,"1")],["rate"=>rate],
            "out"=>benchmark_node("scale","W/m^3","cells","\$rate"))
    end
    function redistribute(id,inventory,flux)
        process(id,"closed_spatial_flux",[(inventory,1.0,"1")],
            ["flux"=>flux,"volume"=>"parameter:cell_volume"],
            "df"=>benchmark_node("face_difference","W","cells","\$flux"),
            "div"=>benchmark_node("divide","W/m^3","cells","df","\$volume"),
            "out"=>benchmark_node("negate","W/m^3","cells","div"))
    end
    function power_port(id,inventory,rate,use;port=nothing,confinement_loss=true,recovery=nothing)
        engine=plant===nothing ? nothing : get(plant,"heat_engine",nothing)
        if recovery!==nothing && engine!==nothing
            fraction=get(engine,recovery*"_recovery_fraction",0.0)
            0<=fraction<=1 || throw(DomainError(fraction,"invalid $recovery heat recovery fraction"))
            if fraction>0
                recovered=compute(id*"_recovered_power",["p"=>rate],
                    "out"=>benchmark_node("scale","W/m^3","cells","\$p";factor=fraction))
                sink="recovered_"*recovery*"_heat"
                haskey(uses,sink) || boundary(sink,"useful_output")
                power_port(id*"_recovered",inventory,recovered,"useful_output";port=sink,confinement_loss)
                rate=compute(id*"_unrecovered_power",["p"=>rate],
                    "out"=>benchmark_node("scale","W/m^3","cells","\$p";factor=1-fraction))
            end
        end
        port===nothing && (port=boundary(id,use))
        process(id*"_port","external_boundary",[(inventory,use=="input" ? 1.0 : -1.0,"1")],["rate"=>rate],
            "out"=>benchmark_node("scale","W/m^3","cells","\$rate");boundary_id=port)
        if use!="input"
            categories[port]!="electric" && push!(plant_heat,rate)
            confinement_loss && inventory in ("electron_energy","ion_energy") && push!(thermal_exhaust,rate)
        end
    end
    fixed_cycle=shell_fixed_cycle(config)
    function driver_profile(id,power_density,driver;units="W/m^3")
        profile=parameter(id,units,power_density;shape="cells")
        if haskey(driver,"cycle_duty")
            driver["cycle_duty"]=="linear_ramps" && fixed_cycle!==nothing &&
                id in ("rf_heating_profile","end_rf_heating_profile") &&
                !any(k->haskey(driver,k),("sin2_period_s","startup_s","startup_ramp_s","shutdown_s","shutdown_ramp_s")) ||
                throw(ArgumentError("cyclic RF duty requires a single fixed-volume phase clock"))
            edges=fixed_cycle["phase_edges_s"]
            params=["edge_$i"=>parameter(id*"_edge_$i","s",edges[i+1]) for i in 1:4]
            return compute(id*"_during_cycle",["p"=>profile,"t"=>"time",params...],
                "fraction"=>benchmark_node("shell_cycle_duty","1","scalar","\$t",["\$edge_$i" for i in 1:4]...),
                "out"=>benchmark_node("multiply",units,"cells","\$p","fraction"))
        end
        if haskey(driver,"sin2_period_s")
            period=driver["sin2_period_s"]
            fixed_cycle!==nothing && id in ("rf_heating_profile","end_rf_heating_profile") &&
                card_number(period) && period==last(fixed_cycle["phase_edges_s"]) &&
                !any(k->haskey(driver,k),("startup_s","shutdown_s","startup_ramp_s","shutdown_ramp_s")) ||
                throw(ArgumentError("periodic RF needs an unambiguous fixed-volume cycle with the same period"))
            return compute(id*"_during_cycle",["p"=>profile,"t"=>"time","period"=>parameter(id*"_period","s",period)],
                "fraction"=>benchmark_node("shell_periodic_envelope","1","scalar","\$t","\$period"),
                "out"=>benchmark_node("multiply",units,"cells","\$p","fraction"))
        end
        if haskey(driver,"startup_s")
            start,ramp=driver["startup_s"],driver["startup_ramp_s"]
            0 <= start < start+ramp <= get(driver,"shutdown_s",run["duration_s"])-get(driver,"shutdown_ramp_s",0.0) ||
                throw(ArgumentError("invalid driver startup interval"))
            profile=compute(id*"_after_startup",["p"=>profile,"t"=>"time",
                    "start"=>parameter(id*"_startup","s",start),"ramp"=>parameter(id*"_startup_ramp","s",ramp),
                    "zero"=>parameter(id*"_startup_off","1",0.0),"one"=>parameter(id*"_startup_on","1",1.0)],
                "elapsed"=>benchmark_node("subtract","s","scalar","\$t","\$start"),
                "fraction"=>benchmark_node("divide","1","scalar","elapsed","\$ramp"),
                "positive"=>benchmark_node("maximum","1","scalar","fraction","\$zero"),
                "limited"=>benchmark_node("minimum","1","scalar","positive","\$one"),
                "out"=>benchmark_node("multiply",units,"cells","\$p","limited"))
        end
        haskey(driver,"shutdown_s") || return profile
        stop,ramp=driver["shutdown_s"],driver["shutdown_ramp_s"]
        0 < ramp < stop <= run["duration_s"] || throw(ArgumentError("invalid driver shutdown interval"))
        compute(id*"_during_pulse",["p"=>profile,"t"=>"time",
                "stop"=>parameter(id*"_shutdown","s",stop),"ramp"=>parameter(id*"_shutdown_ramp","s",ramp),
                "zero"=>parameter(id*"_off","1",0.0),"one"=>parameter(id*"_on","1",1.0)],
            "remaining"=>benchmark_node("subtract","s","scalar","\$stop","\$t"),
            "fraction"=>benchmark_node("divide","1","scalar","remaining","\$ramp"),
            "positive"=>benchmark_node("maximum","1","scalar","fraction","\$zero"),
            "limited"=>benchmark_node("minimum","1","scalar","positive","\$one"),
            "out"=>benchmark_node("multiply",units,"cells","\$p","limited"))
    end
    function driver_bypass(id,inventory,incident_power,fraction;port=nothing)
        0 <= fraction <= 1 || throw(ArgumentError("driver bypass fraction must be between zero and one"))
        bypass=compute(id*"_power",["p"=>incident_power],
            "out"=>benchmark_node("scale","W/m^3","cells","\$p";factor=fraction))
        power_port(id,inventory,bypass,"loss";port,confinement_loss=false)
    end
    function integrate(id,ref,unit)
        compute(id,["a"=>ref,"v"=>"parameter:cell_volume"],"out"=>benchmark_node("cell_integral",unit,"scalar","\$a","\$v"))
    end
    function average(id,ref,unit)
        compute(id,["v"=>integrate(id*"_integral",ref,unit*"*m^3"),"V"=>"parameter:volume"],
            "out"=>benchmark_node("divide",unit,"scalar","\$v","\$V"))
    end
    function obs(role,src,basis;bounds=nothing,unit="1",diagnostic=nothing,relative=nothing,card_observation_only=false)
        row=Dict{String,Any}("source"=>src,"basis"=>basis,"unit"=>unit)
        card_observation_only && (row["card_observation_only"]=true)
        if diagnostic!==nothing
            row["diagnostic"]=diagnostic
        end
        if bounds!==nothing
            row["uncertainty"]=Dict("effect"=>"additive_output","lower"=>first(bounds),"upper"=>last(bounds),
                "unit"=>unit,"basis"=>basis)
        end
        if relative!==nothing
            row["uncertainty"]=Dict("effect"=>"relative_output","lower"=>first(relative),
                "upper"=>last(relative),"unit"=>"1","basis"=>basis)
        end
        observations[role]=row
    end
    function module_limit(m,name,ref)
        limit=m.card.constraints[name]
        id=module_name(m,name)
        obs(id,ref,limit["basis"];unit=limit["unit"],bounds=(0.0,0.0))
        push!(get!(Vector{Dict{String,Any}},module_limits,m.card.id),Dict("quantity"=>id,
            "unit"=>limit["unit"],"comparison"=>"<=","value"=>limit["upper"],"basis"=>limit["basis"]))
    end
    function module_utility_drive(m,suffix,power)
        density=compute(module_name(m,suffix*"_density"),
            ["p"=>power,"V"=>"parameter:volume","mask"=>parameter(module_name(m,suffix*"_allocation"),"1",ones(n);shape="cells")],
            "mean"=>benchmark_node("divide","W/m^3","scalar","\$p","\$V"),
            "out"=>benchmark_node("multiply","W/m^3","cells","mean","\$mask");layer="G3")
        id=module_name(m,suffix)
        power_port(id,"plant_utility_heat",density,"input";port=boundary(id,"input";category="electric"))
    end


    parameter("cell_volume","m^3",v;shape="cells")
    parameter("volume","m^3",volume)
    radial_dynamics=get(config,"radial_dynamics",nothing)
    radial_volume_ratio=radial_dynamics===nothing ? nothing : "process:radial_volume_ratio"
    # Inventories and their paired contributions use reference cell volumes.
    # Local closures consume densities per current physical cell volume.
    function physical_density(id,ref,unit)
        radial_volume_ratio===nothing && return ref
        compute(id*"_physical_density",["value"=>ref,"volume_ratio"=>radial_volume_ratio],
            "out"=>benchmark_node("divide",unit,"cells","\$value","\$volume_ratio"))
    end
    function reference_power(id,ref)
        radial_volume_ratio===nothing && return ref
        compute(id*"_reference_power_density",["power"=>ref,"volume_ratio"=>radial_volume_ratio],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$power","\$volume_ratio"))
    end
    function ballistic_flight_time(id,lifetime)
        reference=parameter(id,"s",lifetime)
        radial_dynamics===nothing && return reference
        compute(id*"_current",["reference"=>reference,"radius_ratio"=>"process:radial_radius_ratio"],
            "out"=>benchmark_node("multiply","s","scalar","\$reference","\$radius_ratio"))
    end
    parameter("left_metric","1/m",geometry.left_resistance_m_inv;shape="faces")
    parameter("right_metric","1/m",[0.0;geometry.right_resistance_m_inv[2:end]];shape="faces")
    parameter("outer_metric","1/m",last(geometry.left_resistance_m_inv))
    parameter("edge_temperature","K",p["reservoir_eV"]*BENCHMARK_EV/BENCHMARK_KB)
    kb=parameter("heat_capacity_per_particle","J/K",1.5BENCHMARK_KB)
    mi=parameter("ion_mass","kg",mass)
    zi=parameter("effective_ion_charge","1",p["effective_ion_charge"])
    fuel=get(config,"dt_fuel",nothing)
    has_fuel=fuel!==nothing || mixture!==nothing
    fuel!==nothing && mixture!==nothing && throw(ArgumentError("choose one explicit fuel declaration"))
    plant=get(config,"plant",nothing)
    magnet===nothing || (plant!==nothing && has_fuel) ||
        throw(ArgumentError("winding engineering requires the metered plant boundary"))
    sol_model=get(config,"sol_two_zone",nothing)
    shield=get(modules,"seeded_sol_exhaust",nothing)
    if shield!==nothing
        total=sol_model["impurity_fraction"]+shield.values["seed_increment"]
        sol_model=merge(sol_model,Dict("impurity_fraction"=>total))
        charge=total*sol_model["core_penetration"]*sol_model["mean_charge"]
        module_limit(shield,"core_impurity_charge_fraction",
            parameter(module_name(shield,"penetrating_charge_share"),"1",charge))
    end
    bulk=config["transport"]["bulk"]
    outer=get(config["transport"],"outer",nothing)
    outer in ("conducting_reservoir","bulk_exhaust") ||
        throw(ArgumentError("unknown plasma outer thermal boundary"))
    haskey(get(config,"l5_verification",Dict()),"radial_heat_receiver") &&
        !(outer=="conducting_reservoir" && bulk=="gas_dynamic") &&
        throw(ArgumentError("a direct radial heat receiver requires an open conducting thermal boundary"))
    closed_sol=bulk=="closed_field_core" && g["metric"]=="toroidal" &&
        (get(g,"plasma_current_A",0)>0 || traced!==nothing) &&
        config["transport"]["outer"]=="conducting_reservoir"
    open_sol=bulk in ("gas_dynamic","open_shell_gas_dynamic") && g["metric"]=="cylindrical"
    end_closure=get(config["transport"],"end_loss_closure","gas_dynamic")
    open_sol && !(end_closure in ("gas_dynamic","pitch_angle_scattering")) &&
        throw(ArgumentError("unknown open field end-loss closure"))
    kinetic_ends=end_closure=="pitch_angle_scattering"
    if mixture!==nothing
        bulk=="closed_field_core" && !haskey(config,"beam") ||
            throw(ArgumentError("general fuel mixtures currently require a closed core without neutral beam injection"))
        (magnet===nothing || neutron_transport!==nothing || !shell_mixture_has_neutrons(mixture)) ||
            throw(ArgumentError("a neutron-producing mixture needs channel-specific first-wall and winding exposure"))
    end
    if sol_model!==nothing && haskey(sol_model,"table_electron_densities_m3")
        sem["sol_density_line_contract"]=sol_density_line_contract(sol_model)
    end
    sol_penetration=sol_model===nothing ? 0.0 : sol_model["core_penetration"]
    sol_charge=sol_model===nothing ? 0.0 : sol_model["mean_charge"]
    sol_seed=sol_model===nothing ? 0.0 : sol_model["impurity_fraction"]
    sol_charge2=sol_model===nothing ? 0. : get(sol_model,"mean_squared_charge",sol_charge^2)
    isfinite(sol_charge2) && sol_charge2>=sol_charge^2-8eps(sol_charge^2) ||
        throw(ArgumentError("inconsistent seed charge moments"))
    core_seed=sol_seed*sol_penetration
    trace_impurity=get(config,"impurity_lines",Dict())
    trace_number=get(trace_impurity,"electron_fraction",0.0)
    trace_charge=get(trace_impurity,"mean_charge",0.0)
    0<=trace_number<1 && trace_charge>=0 && (trace_number==0 || !has_fuel || trace_charge>=1) ||
        throw(ArgumentError("fusion trace impurity needs a physical charge and concentration"))
    displaced_charge=sol_charge*core_seed+trace_charge*trace_number
    0<=displaced_charge<0.15 || throw(DomainError(displaced_charge,"core impurity charge fraction exceeds support"))
    if bulk=="open_shell_gas_dynamic" && fuel!==nothing && !get(g,"reversed_topology",false)
        throw(ArgumentError("mixed closed and open cylindrical burn needs field reversal supporting its closed core"))
    end
    if sol_model!==nothing
        has_fuel && 0<sol_penetration<=1 && sol_charge>=1 && 0<=sol_seed<1 &&
            0<=displaced_charge<0.15 && (closed_sol || open_sol) && haskey(config,"target") &&
            !haskey(config,"sol_screen") || throw(ArgumentError("two-zone exhaust needs a represented collector and bounded core dilution"))
    end
    blanket=plant!==nothing && fuel!==nothing && !hasproperty(neutron_transport,:breeding_error) ?
        shell_blanket(config,geometry,coil,core_radius) : nothing
    coupled_radial=closed_sol && sol_model!==nothing && haskey(sol_model,"recycling_fraction")
    fuel_exhaust=nothing
    mixture_state=nothing
    neutron_flight=nothing
    if mixture!==nothing
        mixture_state=bind_shell_mixture!(mixture_spec,mixture,density,displaced_charge,geometry,
            store,parameter,compute,process,boundary)
        ne,ni=mixture_state.ne,mixture_state.ni
        initial_ne,initial_ni=density,mixture_state.ion_density
    elseif fuel===nothing
        ne=ni=parameter("background_density","1/m^3",density;shape="cells")
        initial_ni=initial_ne=density
    else
        ash=thermal_profile===nothing ? fuel["initial_ash_density_fraction"] : thermal_profile["ash_fraction"]
        all(>(0),0.5 .- ash .- displaced_charge/2) || throw(ArgumentError("nonpositive initial D-T fraction"))
        initial_ne=density
        initial_ni=density.*(1 .- ash .- displaced_charge)
        d=store("deuterium",density.*(0.5 .- ash .- displaced_charge/2);species=(2.0,1.0),rate_scale=1e19)
        t=store("tritium",density.*(0.5 .- ash .- displaced_charge/2);species=(3.0,1.0),rate_scale=1e19)
        helium=density.*ash
        # Scale an empty inventory for the solver without injecting any ash.
        helium_scale=iszero(ash) ? 1e12 : maximum(helium)
        he=store("helium",helium;species=(4.0,2.0),nonnegative=true,scale=helium_scale,rate_scale=1e19)
        ns=store("neutrons",zeros(n);species=(1.0,0.0),nonnegative=true,scale=1e12,rate_scale=1e19)
        ni=compute("ion_density",["d"=>d,"t"=>t,"h"=>he],
            "fuel"=>benchmark_node("add","1/m^3","cells","\$d","\$t"),
            "out"=>benchmark_node("add","1/m^3","cells","fuel","\$h"))
        ne=if iszero(displaced_charge)
            compute("electron_density",["ni"=>ni,"h"=>he],
                "ash"=>benchmark_node("scale","1/m^3","cells","\$h"),
                "out"=>benchmark_node("add","1/m^3","cells","\$ni","ash"))
        else
            compute("electron_density",["ni"=>ni,"h"=>he],
                "base"=>benchmark_node("add","1/m^3","cells","\$ni","\$h"),
                "out"=>benchmark_node("scale","1/m^3","cells","base";factor=inv(1-displaced_charge)))
        end
        for (id,ref) in (("helium",he),("neutrons",ns))
            rate=if id=="helium" && plant!==nothing
                compute("helium_escape_rate",["n"=>ref,"f"=>"process:helium_pumping_frequency"],
                    "out"=>benchmark_node("multiply","1/(m^3 s)","cells","\$n","\$f"))
            else
                flight=if id=="helium"
                    parameter("helium_residence","s",fuel["ash_residence_s"])
                else
                    neutron_flight=ballistic_flight_time("neutrons_residence",2radius/5.2e7)
                end
                compute(id*"_escape_rate",["n"=>ref,"tau"=>flight],
                    "out"=>benchmark_node("divide","1/(m^3 s)","cells","\$n","\$tau"))
            end
            bid=boundary(id*"_out","loss";category="material",exchange="material")
            process(id*"_out_port","external_boundary",[(id,-1.0,"1")],["r"=>rate],
                "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=bid)
        end
        supply=fill(fuel["particles_per_species_s"]/volume,n)
        if haskey(config,"plant")
            bulk=config["transport"]["bulk"]
            opened=bulk=="gas_dynamic" ? trues(n) : bulk=="open_shell_gas_dynamic" ? .!core : falses(n)
            if any(.!opened)
                τ=fuel["closed_fuel_residence_s"]
                τ>0 || throw(ArgumentError("closed particle exhaust needs a positive residence time"))
                mask=parameter("closed_particle_exhaust_frequency","1/s",Float64.(.!opened)./τ;shape="cells")
                supply[.!opened].=fuel["particles_per_species_s"].*fuel_shape[.!opened]./
                    dot(v[.!opened],fuel_shape[.!opened])
                port=boundary("closed_fuel_exhaust","loss";category="material",exchange="material")
                coupled_radial && delete!(uses,port) # enthalpy leaves via the SOL power ports
                for (id,ref) in (("deuterium",d),("tritium",t))
                    stream=compute(id*"_closed_exhaust",["n"=>ref,"f"=>mask],
                        "out"=>benchmark_node("multiply","1/(m^3 s)","cells","\$n","\$f"))
                    process(id*"_closed_exhaust_port","external_boundary",[(id,-1.0,"1")],["r"=>stream],
                        "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=port)
                end
                fuel_exhaust=compute("closed_fuel_outflow",["d"=>"process:deuterium_closed_exhaust",
                    "t"=>"process:tritium_closed_exhaust"],
                    "out"=>benchmark_node("add","1/(m^3 s)","cells","\$d","\$t"))
            end
            if any(opened)
                supply[opened].=fuel["open_particles_per_species_s"]/sum(v[opened])
                port=boundary("end_particles","loss";category="material",exchange="material")
                delete!(uses,port)
                for (id,ref) in (("deuterium",d),("tritium",t),("helium",he))
                    stream=compute(id*"_end_particles",["n"=>ref,"f"=>"process:end_particle_frequency"],
                        "out"=>benchmark_node("multiply","1/(m^3 s)","cells","\$n","\$f"))
                    process(id*"_end_port","external_boundary",[(id,-1.0,"1")],["r"=>stream],
                        "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=port)
                end
            end
        end
        feed=parameter("cold_fuel_rate","1/(m^3 s)",supply.*(1-displaced_charge);shape="cells")
        bid=boundary("cold_fuel_in","input";category="material",exchange="material")
        # Meter a fixed total atom throughput in two-atom units. The cold
        # inlet composition is independent of both plasma and gas valve.
        fraction=get(fuel,"cold_inlet_deuterium_fraction",0.5)
        fraction isa Real && !(fraction isa Bool) && 0<fraction<1 ||
            throw(ArgumentError("invalid cold inlet D atom fraction"))
        process("cold_fuel_in_port","external_boundary",[("deuterium",2.0*fraction,"1"),("tritium",2.0*(1-fraction),"1")],["r"=>feed],
            "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=bid)
        gas=get(fuel,"external_SOL_neutral_particles_s",nothing)
        source=get(fuel,"external_SOL_neutral_source",nothing)
        source===nothing || gas!==nothing || throw(ArgumentError("neutral source requires an explicit gas flow"))
        if gas!==nothing
            gas isa Real && !(gas isa Bool) && isfinite(gas) && gas>=0 || throw(ArgumentError("invalid external SOL neutral supply"))
            if source===nothing
                iszero(gas) || throw(ArgumentError("positive external SOL neutral supply requires a neutral inventory, ionization and enthalpy balance in the shell model"))
                off=parameter("external_SOL_neutral_pairs_rate","1/(m^3 s)",zeros(n);shape="cells")
            else
                source isa AbstractDict && valid_atomic_source(source) &&
                    config["transport"]["bulk"]=="gas_dynamic" && g["metric"]=="cylindrical" &&
                    !haskey(config,"radial_dynamics") && fixed_cycle===nothing ||
                    throw(ArgumentError("atomic gas needs a fixed open cylindrical D/T shell and a finite single-pass source"))
                valid(x)=x isa Real && !(x isa Bool) && isfinite(x) && x>0
                valid(get(source,"initial_pairs",nothing)) && valid(get(fuel,"inlet_temperature_K",nothing)) ||
                    throw(ArgumentError("atomic gas requires a positive D/T pair inventory and explicit inlet temperature"))
                for key in ("startup","shutdown")
                    haskey(source,key*"_s")==haskey(source,key*"_ramp_s") ||
                        throw(ArgumentError("incomplete gas valve timing"))
                    haskey(source,key*"_s") || continue
                    valve_time=source[key*"_s"]
                    valve_time isa Real && !(valve_time isa Bool) && isfinite(valve_time) && valve_time>=0 && valid(source[key*"_ramp_s"]) ||
                        throw(ArgumentError("invalid gas valve timing"))
                end
                rates=zeros(n)
                rates[end]=gas/(2last(v))
                off=driver_profile("external_SOL_neutral_pairs_rate",rates,source;units="1/(m^3 s)")
                # External reservoir, one D and one T per pair. Its exact
                # depletion is the time integral of this piecewise linear valve.
                exposure=get(source,"shutdown_s",run["duration_s"])-get(source,"startup_s",0.)-
                    (get(source,"startup_ramp_s",0.)+get(source,"shutdown_ramp_s",0.))/2
                gas*exposure/2<=source["initial_pairs"] || throw(DomainError(gas,"atomic gas reservoir is exhausted"))
            end
            gas_port=boundary("external_SOL_neutral_in","input";category="material",exchange="material")
            finite=source!==nothing && source["model"]=="finite_neutral_inventory"
            admitted_rate=off
            recipients=finite ? ("mobile_D","mobile_T") : ("deuterium","tritium")
            if finite
                # Resolve both isotopes before summing. Only charge cancels
                # identically under unlike-isotope exchange.
                c=source["contract"]
                for key in ("electron_eV","density_m3")
                    bounds=get(c,key,nothing)
                    bounds isa AbstractVector && length(bounds)==2 && all(valid,bounds) &&
                        first(bounds)<=last(bounds) || throw(ArgumentError("invalid atomic gas domain: "*key))
                end
                Tmin,Tmax=c["electron_eV"].*(BENCHMARK_EV/BENCHMARK_KB)
                nmin,nmax=c["density_m3"]
                # Couple to the accepted electronic state, including the
                # post-valve tail. The mobile inventory has no radial link.
                ion=compute("neutral_ion_frequency",["T"=>"process:electron_temperature","n"=>ne,
                        "Tmin"=>parameter("neutral_ion_Tmin","K",Tmin),
                        "Tmax"=>parameter("neutral_ion_Tmax","K",Tmax),
                        "nmin"=>parameter("neutral_ion_nmin","1/m^3",nmin),
                        "nmax"=>parameter("neutral_ion_nmax","1/m^3",nmax)],
                    "out"=>benchmark_node("shell_neutral_ion_frequency","1/s","scalar",
                        "\$T","\$n","\$Tmin","\$Tmax","\$nmin","\$nmax"))
                loss=Dict(k=>parameter("neutral_"*k,"1/s",c[k*"_s_inv"]) for k in ("wall","return","pump","escape"))
                for (label,mass) in (("D",2.),("T",3.)), pool in ("mobile_","fast_neutral_","wall_")
                    scale=max(last(rates)*run["duration_s"],1.)
                    store(pool*label,zeros(n);species=(mass,1.),nonnegative=true,scale,
                        rate_scale=max(last(rates),1.))
                end
            end
            process("external_SOL_neutral_in_port","external_boundary",[(id,1.0,"1") for id in recipients],["r"=>off],
                "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=gas_port)
            if finite
                # Direct ionization of either mobile population creates an
                # ion. A CX event instead swaps a cold atom and an ion.
                labels=(("D","deuterium",2.014),("T","tritium",3.016))
                for (label,target,mass) in labels
                    mobile="mobile_"*label
                    fast="fast_neutral_"*label
                    wall="wall_"*label
                    for (key,from,to,k) in (("ionization",mobile,target,ion),("wall",mobile,wall,loss["wall"]),
                            ("return",wall,mobile,loss["return"]),("pump",mobile,nothing,loss["pump"]),
                            ("escape",mobile,nothing,loss["escape"]),("fast_ionization",fast,target,ion),
                            ("fast_wall",fast,wall,loss["wall"]),("fast_pump",fast,nothing,loss["pump"]),
                            ("fast_escape",fast,nothing,loss["escape"]))
                        id="neutral_"*key*"_"*label
                        rate=compute(id*"_rate",["n"=>"store:"*from,"k"=>k],
                            "out"=>benchmark_node("multiply","1/(m^3 s)","cells","\$n","\$k"))
                        if to===nothing
                            bid=boundary(id*"_out","loss";category="material",exchange="material")
                            process(id,"external_boundary",[(from,-1.,"1")],["r"=>rate],
                                "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=bid)
                        else
                            process(id,"internal_exchange",[(from,-1.,"1"),(to,1.,"1")],["r"=>rate],
                                "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r"))
                        end
                    end
                    freq=compute("neutral_cx_frequency_"*label,["T"=>"process:ion_temperature","n"=>"store:"*target,
                            "mass"=>parameter("neutral_cx_mass_u_"*label,"1",mass)],
                        "out"=>benchmark_node("shell_neutral_cx_frequency","1/s","scalar","\$T","\$n","\$mass"))
                    for (cold,recipient,_) in labels
                        id="neutral_cx_"*cold*"_"*label
                        rate=compute(id*"_rate",["n"=>"store:mobile_"*cold,"k"=>freq],
                            "out"=>benchmark_node("multiply","1/(m^3 s)","cells","\$n","\$k"))
                        moves=[("mobile_"*cold,-1.,"1"),(fast,1.,"1")]
                        if cold!=label
                            push!(moves,(target,-1.,"1"),(recipient,1.,"1"))
                        end
                        process(id,"internal_exchange",moves,["r"=>rate],
                            "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r"))
                    end
                end
                # Ionization work is specified per pair, but CX makes the
                # individual atomic ionization rates unequal.
                off=compute("neutral_ionized_pairs",["d"=>"process:neutral_ionization_D_rate",
                        "t"=>"process:neutral_ionization_T_rate","f"=>"process:neutral_fast_ionization_D_rate",
                        "g"=>"process:neutral_fast_ionization_T_rate"],
                    "cold"=>benchmark_node("add","1/(m^3 s)","cells","\$d","\$t"),
                    "fast"=>benchmark_node("add","1/(m^3 s)","cells","\$f","\$g"),
                    "atoms"=>benchmark_node("add","1/(m^3 s)","cells","cold","fast"),
                    "out"=>benchmark_node("scale","1/(m^3 s)","cells","atoms";factor=0.5))
            end
        end
    end
    line_weights=parameter("line_measure_weights","1",volume .*diff(edges)./(radius.*v);shape="cells")
    line_field=compute("chord_weighted_density",["n"=>ne,"w"=>line_weights],
        "out"=>benchmark_node("multiply","1/m^3","cells","\$n","\$w"))
    line_density=average("line_averaged_density",line_field,"1/m^3")
    initial_electron_energy=1.5BENCHMARK_KB .*initial_ne.*te
    initial_ion_energy=1.5BENCHMARK_KB .*initial_ni.*ti
    if haskey(p,"initial_closed_pressure_shape")
        p["initial_closed_pressure_shape"]=="rigid_rotor" && get(g,"reversed_topology",false) &&
            g["metric"]=="cylindrical" ||
            throw(ArgumentError("rigid-rotor initialization requires a cylindrical field reversal"))
        closed_volumes=v[core]
        edge_ne=axis_density*p["edge_density_fraction"]*scenario["density"]
        edge_ni=fuel===nothing ? edge_ne : (1-fuel["initial_ash_density_fraction"])*edge_ne
        edge_pressure=BENCHMARK_EV*(edge_ne*p["initial_electron_edge_eV"]+edge_ni*p["initial_ion_edge_eV"])
        mean_pressure=(2/3)*dot(closed_volumes,initial_electron_energy[core]+initial_ion_energy[core])/sum(closed_volumes)
        shape=rigid_rotor_pressure_shape(edges[1:length(closed_volumes)+1],core_radius,g["conserver_radius_m"];
            edge_to_mean=edge_pressure/mean_pressure)
        shape./=dot(closed_volumes,shape)
        # Reshape each thermal inventory at fixed integral. The outer plasma
        # keeps its separately specified profile and initial inventory.
        for energy in (initial_electron_energy,initial_ion_energy)
            energy[core].=dot(closed_volumes,energy[core]).*shape
        end
    elseif startup_moments!==nothing && g["metric"]=="toroidal" && all(core) && fuel!==nothing && mixture===nothing
        # The pressure-equivalent ion temperature uses n_i/n_e, not n_i.
        # Preserve the factors before multiplying by n_e and splitting ion stores.
        startup_moments[]=(;ne=copy(initial_ne),ni_over_ne=1 .- ash .- displaced_charge,
            electron_K=copy(te),ion_K=copy(ti))
    end
    ue=store("electron_energy",initial_electron_energy)
    ui=store("ion_energy",initial_ion_energy)
    function thermal_state(id,energy,dens)
        cap=compute(id*"_heat_capacity",["n"=>dens,"kb"=>kb],
            "out"=>benchmark_node("multiply","J/(m^3 K)","cells","\$n","\$kb"))
        temp=compute(id*"_temperature",["u"=>energy,"c"=>cap],
            "out"=>benchmark_node("divide","K","cells","\$u","\$c"))
        average(id*"_mean_temperature",temp,"K")
        cap,temp
    end
    ce,te_ref=thermal_state("electron",ue,ne)
    ci,ti_ref=thermal_state("ion",ui,ni)
    if mixture_state!==nothing
        bind_shell_mixture_enthalpy!(mixture_spec,mixture_state,te_ref,ti_ref,parameter,compute,power_port)
    elseif fuel!==nothing
        enthalpy_factor=parameter("monatomic_enthalpy_per_kelvin","J/K",2.5BENCHMARK_KB)
        fuel_temperature=get(fuel,"inlet_temperature_K",300.0)
        fuel_temperature>0 && isfinite(fuel_temperature) || throw(DomainError(fuel_temperature,"invalid fuel inlet temperature"))
        inlet_energy=parameter("two_neutral_fuel_enthalpy","J",5BENCHMARK_KB*fuel_temperature)
        feed_heat=compute("fuel_inlet_ion_enthalpy",["r"=>feed,"h"=>inlet_energy],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$h"))
        power_port("fuel_inlet_enthalpy","ion_energy",feed_heat,"input";port="cold_fuel_in")
        if gas!==nothing
            # The valve meters admitted pairs. For a delayed source the
            # plasma receives only the ionized fraction. Carry inlet enthalpy
            # with mobile and wall atoms until ionization, pumping or escape.
            gas_heat=compute("external_SOL_neutral_enthalpy",["r"=>admitted_rate,"h"=>inlet_energy],
                "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$h"))
            if finite
                tank="neutral_enthalpy"
                rate_scale=max(last(rates),1.)*5BENCHMARK_KB*fuel_temperature
                store(tank,zeros(n);nonnegative=true,scale=rate_scale*run["duration_s"],rate_scale)
                power_port("external_SOL_neutral_heat",tank,gas_heat,"input";port=gas_port)
                excess="neutral_fast_excess"
                # This state carries the kinetic energy of ion donors above
                # the incoming enthalpy, not the cold enthalpy a second time.
                # Use the same incoming pair flux as for the two fast particle
                # stores and the edge donor energy at the installed initial state.
                donor_energy=1.5BENCHMARK_KB*last(ti)
                cold_energy=2.5BENCHMARK_KB*fuel_temperature
                hot_rate=2max(last(rates),1.)*abs(donor_energy-cold_energy)
                hot_rate>0 || (hot_rate=rate_scale)
                store(excess,zeros(n);nonnegative=true,scale=hot_rate*run["duration_s"],rate_scale=hot_rate)
                for cold in ("D","T"), donor in ("D","T")
                    id="neutral_cx_"*cold*"_"*donor
                    rate=compute(id*"_excess",["r"=>"process:"*id*"_rate","T"=>ti_ref,"kb"=>kb,"h"=>inlet_energy],
                        "given"=>benchmark_node("multiply","J","cells","\$T","\$kb"),
                        "taken"=>benchmark_node("scale","J","scalar","\$h";factor=0.5),
                        "work"=>benchmark_node("subtract","J","cells","given","taken"),
                        "out"=>benchmark_node("multiply","W/m^3","cells","work","\$r"))
                    exchange(id*"_work","ion_energy",excess,rate)
                end
                for (path,k) in (("ionization",ion),("pump",loss["pump"]),("wall",loss["wall"]),("escape",loss["escape"]))
                    id="neutral_fast_excess_"*path
                    rate=compute(id*"_rate",["u"=>"store:"*excess,"k"=>k],
                        "out"=>benchmark_node("multiply","W/m^3","cells","\$u","\$k"))
                    if path=="ionization"
                        exchange(id,excess,"ion_energy",rate)
                    else
                        power_port(id,excess,rate,"loss";confinement_loss=false)
                    end
                end
                for label in ("D","T"), path in ("ionization","pump","escape","fast_ionization","fast_pump","fast_escape")
                    id="neutral_"*path*"_"*label
                    heat=compute(id*"_enthalpy_rate",["r"=>"process:"*id*"_rate","h"=>inlet_energy],
                        "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$h";factor=0.5))
                    if path in ("ionization","fast_ionization")
                        exchange(id*"_enthalpy",tank,"ion_energy",heat)
                    else
                        power_port(id*"_enthalpy",tank,heat,"loss";port=id*"_out",confinement_loss=false)
                    end
                end
            else
                power_port("external_SOL_neutral_heat","ion_energy",gas_heat,"input";port=gas_port)
            end
        end
        ionization_energy=parameter("two_fuel_ionization_energy","J",2*13.5984BENCHMARK_EV)
        if source!==nothing
            gas_cost=compute("external_SOL_ionization_power",["r"=>off,"E"=>ionization_energy],
                "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$E"))
            power_port("external_SOL_ionization","electron_energy",gas_cost,"loss";confinement_loss=false)
        end
        ionization=compute("fuel_ionization_power",["r"=>feed,"E"=>ionization_energy],
            "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$E"))
        power_port("fuel_ionization","electron_energy",ionization,"loss";confinement_loss=false)
        for (id,temp,multiplicity) in (("electron",te_ref,2.0),("ion",ti_ref,1.0))
            advective=compute(id*"_ash_enthalpy",["r"=>"process:helium_escape_rate","T"=>temp,"h"=>enthalpy_factor],
                "enthalpy"=>benchmark_node("multiply","J","cells","\$T","\$h";factor=multiplicity),
                "out"=>benchmark_node("multiply","W/m^3","cells","enthalpy","\$r"))
            power_port(id*"_ash_thermal_escape",id*"_energy",advective,"loss";
                port="helium_out",confinement_loss=false)
            if fuel_exhaust!==nothing
                advective=compute(id*"_fuel_enthalpy",["r"=>fuel_exhaust,"T"=>temp,"h"=>enthalpy_factor],
                    "enthalpy"=>benchmark_node("multiply","J","cells","\$T","\$h"),
                    "out"=>benchmark_node("multiply","W/m^3","cells","enthalpy","\$r"))
                coupled_radial || power_port(id*"_fuel_thermal_escape",id*"_energy",advective,"loss";port="closed_fuel_exhaust")
            end
        end
    end
    principal_charge=if mixture===nothing
        has_fuel ? parameter("principal_fuel_ion_charge","1",1.0) : zi
    else
        dominant=argmax(k->mixture.fractions[k],mixture.reactants)
        parameter("principal_fuel_ion_charge","1",Float64(dominant[2]))
    end
    collision=["te"=>te_ref,"ti"=>ti_ref,"ne"=>ne,"ni"=>ni,"mi"=>mi,"zi"=>principal_charge]
    zeff=if mixture_state!==nothing
        compute("dynamic_effective_charge",["base"=>mixture_state.ionic_charge_square,"ne"=>ne],
            "impurities"=>benchmark_node("scale","1/m^3","cells","\$ne";factor=sol_charge2*core_seed+trace_charge^2*trace_number),
            "total"=>benchmark_node("add","1/m^3","cells","\$base","impurities"),
            "out"=>benchmark_node("divide","1","cells","total","\$ne"))
    elseif fuel===nothing
        parameter("radiation_zeff","1",p["free_free_zeff"])
    else
        charge_square=sol_charge2*core_seed+trace_charge^2*trace_number
        compute("dynamic_effective_charge",["d"=>d,"t"=>t,"h"=>he,"ne"=>ne],
            "fuel"=>benchmark_node("add","1/m^3","cells","\$d","\$t"),
            "ash"=>benchmark_node("scale","1/m^3","cells","\$h";factor=4.0),
            "thermal"=>benchmark_node("add","1/m^3","cells","fuel","ash"),
            "impurities"=>benchmark_node("scale","1/m^3","cells","\$ne";factor=charge_square),
            "weighted"=>benchmark_node("add","1/m^3","cells","thermal","impurities"),
            "out"=>benchmark_node("divide","1","cells","weighted","\$ne"))
    end
    collision_charge=if !has_fuel
        zi
    else
        compute("collision_charge_rms",["Z"=>zeff,"ne"=>ne,"ni"=>ni],
            "density_ratio"=>benchmark_node("divide","1","cells","\$ne","\$ni"),
            "charge_square"=>benchmark_node("multiply","1","cells","\$Z","density_ratio"),
            "out"=>benchmark_node("dimensionless_power","1","cells","charge_square";factor=0.5))
    end
    thermal_collision=[collision[1:5];"zi"=>collision_charge]
    collision_args=["\$"*first(binding) for binding in collision]
    thermal_args=["\$"*first(binding) for binding in thermal_collision]
    physical_ne=physical_density("electron_number",ne,"1/m^3")
    physical_ni=physical_density("ion_number",ni,"1/m^3")
    spitzer_inputs=["te"=>te_ref,"ti"=>ti_ref,"ne"=>physical_ne,"ni"=>physical_ni,"mi"=>mi,"zi"=>collision_charge]
    spitzer=compute("coulomb_ei",spitzer_inputs,
        "out"=>benchmark_node("plasma_spitzer_exchange","W/m^3","cells",thermal_args...);
        card_category="shell_spitzer_electron_ion_exchange",
        model_error=Dict("status"=>"unknown","propagate_in_concept"=>false,
            "basis"=>"NRL Plasma Formulary thermal equilibration and Coulomb-logarithm branches",
            "applicability"=>"Maxwellian electrons and ions, electron-dominated Coulomb-logarithm branches, ln Λ ≥ 5",
            "unquantified"=>"Non-Maxwellian distributions and multi-ion mass weighting"))
    min_log=compute("minimum_coulomb_log",spitzer_inputs,
        "out"=>benchmark_node("plasma_minimum_coulomb_log","1","scalar",thermal_args...))
    obs("minimum_coulomb_log",min_log,"Minimum electron–ion Coulomb logarithm on the shell grid")
    exchange("electron_ion_exchange","electron_energy","ion_energy",reference_power("coulomb_ei",spitzer))
    physical_ue=physical_density("electron_energy",ue,"J/m^3")
    radiated_power=bind_shell_radiation!(config,field,has_fuel,sol_model,core_seed,
        physical_ue,te_ref,physical_ne,zeff,core_radius,parameter,compute,power_port,integrate,reference_power)
    bootstrap_source=bind_shell_current_drive!(config,plant,has_fuel,x_core,v,volume,ue,ui,line_density,
        thermal_collision,parameter,compute,average,obs,boundary,power_port)

    inventory_refs=[ue,ui]
    function energetic_group(id,group,energy_eV=group["energy_eV"];initial_J=group["initial_inventory_J"])
        scale=max(group["reference_inventory_J"]/volume,1.0)
        u=store(id,fill(initial_J/volume,n);nonnegative=true,scale)
        push!(inventory_refs,u)
        energy=parameter(id*"_energy","J",energy_eV*BENCHMARK_EV)
        physical_u=physical_density(id,u,"J/m^3")
        inputs=vcat(spitzer_inputs,["u"=>physical_u,"E"=>energy,
            "m"=>parameter(id*"_mass","kg",group["mass_u"]*BENCHMARK_U),
            "z"=>parameter(id*"_charge","1",group["charge"])])
        function to_thermal(species,op)
            rate_id=id*"_to_"*species
            rate=compute(rate_id,inputs,
                "out"=>benchmark_node(op,"W/m^3","cells",("\$"*first(b) for b in inputs)...);
                card_category="shell_fast_ion_"*species*"_slowing")
            rate=reference_power(rate_id,rate)
            exchange(id*"_heats_"*species,id,species*"_energy",rate)
            rate
        end
        (;id,u,energy,energy_eV,electron=to_thermal("electron","energetic_ion_electron_heating"),
            ion=to_thermal("ion","energetic_ion_ion_heating"))
    end
    function sum_cell_powers(id,refs)
        inputs=["p$i"=>ref for (i,ref) in enumerate(refs)]
        nodes=Dict{String,Any}()
        left="\$p1"
        for i in 2:length(inputs)
            next="sum$i"
            nodes[next]=benchmark_node("add","W/m^3","cells",left,"\$p$i")
            left=next
        end
        nodes["out"]=benchmark_node("scale","W/m^3","cells",left)
        compute(id,inputs,nodes...)
    end
    bind_shell_external_heating!(config,scenario,geometry,field,core_radius,core,x,fuel,
        energetic_group,sum_cell_powers,parameter,compute,process,boundary,categories,
        driver_profile,driver_bypass,power_port,exchange,redistribute)
    neutron_e=nothing
    if mixture!==nothing
        mix_region=region_start()
        route=neutron_transport===nothing ? nothing : (inventory,power)->
            bind_neutron_heat!(g,neutron_transport,plant,nothing,inventory,power,parameter,compute,power_port)
        neutron_e=bind_shell_mixture_reactions!(mixture_spec,mixture,mixture_state,geometry,ti_ref,releases,energetic_group,
            store,parameter,compute,process,boundary,power_port,physical_density,ballistic_flight_time;
            radial_volume_ratio,neutron_routing=route)
        finish_region("thermal_fusion_channels","State-driven reaction, material, neutron and charged product energy ports",mix_region)
    elseif fuel!==nothing
        d_rate=physical_density("deuterium",d,"1/m^3")
        t_rate=physical_density("tritium",t,"1/m^3")
        physical_ui=physical_density("ion_energy",ui,"J/m^3")
        neutron_e=bind_dt_channels!(config,geometry,coil,traced,core_radius,local_field,
            (d=d_rate,t=t_rate,ue=physical_ue,ne=physical_ne,ui=physical_ui,ni=physical_ni),plant,blanket,
            neutron_transport,open_sol,bulk,uses,releases,computed,parameter,compute,process,store,
            power_port,exchange,energetic_group,region_start,finish_region;radial_volume_ratio,neutron_flight)
    end

    # Local vacuum magnetization sets the orbit scale in rho_s^2 c_s/a.
    e0=1000BENCHMARK_EV
    cs0=sqrt(e0/mass)
    chi0=mass*cs0./(BENCHMARK_EV.*local_field).^2*e0/core_radius
    scale=coil===nothing ? fill(chi0,n) : chi0
    c0=parameter("gyro_bohm_scale","m^2/s",scale*scenario["radial"];shape="cells")
    radial=get(config["transport"],"radial_model","local_gyro_bohm")
    homologous_gyro_bohm=radial_dynamics!==nothing && radial=="local_gyro_bohm"
    if homologous_gyro_bohm
        # At fixed axial length, a/a₀=√J. Frozen axial flux gives B/B₀=1/J.
        exponent=get(radial_dynamics,"frozen_axial_flux",false) ? 1.5 : -0.5
        c0=compute("gyro_bohm_motion_scale",["reference"=>c0,"volume_ratio"=>radial_volume_ratio],
            "factor"=>benchmark_node("dimensionless_power","1","scalar","\$volume_ratio";factor=exponent),
            "out"=>benchmark_node("multiply","m^2/s","cells","\$reference","factor"))
    end
    t0=parameter("temperature_scale","K",e0/BENCHMARK_KB)
    baseline_radial_error=if haskey(config,"concept_boundary") && haskey(g,"toroidal_equilibrium")
        # Invert the confinement-time multiplier [0.76, 1.32] and round
        # outward for a fixed-profile diffusivity sensitivity.
        Dict("status"=>"bounded","effect"=>"relative_output","unit"=>"1","shape"=>"same_as_output",
            "input_dependence"=>"constant","factor"=>"baseline_gyro_bohm","lower"=>-0.25,"upper"=>0.32,
            "basis"=>"Mukhovatov et al., H98(y,2) log nonlinear interval, DOI 10.1088/0741-3335/45/12A/016",
            "unquantified"=>"Confinement database scatter translated at fixed profile. Local profile and cross-topology model error unquantified.",
            "propagate_in_concept"=>true,"fallback_for_registered_card"=>true,
            "domain"=>[Dict("input"=>key,"unit"=>"K","comparison"=>">","value"=>0.0) for key in ("te","ti")])
    elseif haskey(config,"concept_boundary")
        Dict("status"=>"unknown","propagate_in_concept"=>false,
            "basis"=>"Local gyro-Bohm scaling on the declared open or cylindrical shell geometry",
            "unquantified"=>"The H98(y,2) toroidal confinement envelope does not establish this topology's radial transport error")
    else
        nothing
    end
    chi=compute("gyro_bohm_diffusivity",["te"=>te_ref,"ti"=>ti_ref,"T"=>t0,"scale"=>c0],
        "Tsum"=>benchmark_node("add","K","cells","\$te","\$ti"),
        "normalized"=>benchmark_node("divide","1","cells","Tsum","\$T"),
        "power"=>benchmark_node("dimensionless_power","1","cells","normalized";factor=1.5),
        "out"=>benchmark_node("multiply","m^2/s","cells","power","\$scale");
        card_category=g["metric"]=="toroidal" && core_radius==radius &&
            config["transport"]["bulk"] in ("closed_field_core","ipb98y2") ?
            "closed_surface_radial_heat_diffusivity" : "",model_error=baseline_radial_error)
    transport_geometry=Pair{String,String}[]
    if radial in ("classical_shear","critical_gradient") && haskey(g,"toroidal_equilibrium")
        pitch=traced===nothing ? "process:toroidal_safety_factor_profile" :
            parameter("toroidal_vacuum_pitch_magnitude","1",abs.(getproperty.(traced.profile,:q));shape="cells")
        r="parameter:toroidal_shell_centers"
        major="parameter:toroidal_major_radius"
        shear_hat=compute("local_magnetic_shear",["q"=>pitch,"r"=>r],
            "out"=>benchmark_node("shell_magnetic_shear","1","cells","\$q","\$r"))
        function normalized_gradient(id,profile,unit)
            reference=parameter(id*"_reference",unit,1.0)
            compute(id,["profile"=>profile,"reference"=>reference,"r"=>r,"R"=>major],
                "relative"=>benchmark_node("divide","1","cells","\$profile","\$reference"),
                "out"=>benchmark_node("shell_normalized_log_gradient","1","cells","relative","\$r","\$R"))
        end
        append!(transport_geometry,["q"=>pitch,"s_hat"=>shear_hat,
            "R_over_LT"=>normalized_gradient("local_R_over_LT",ti_ref,"K"),
            "R_over_Ln"=>normalized_gradient("local_R_over_Ln",physical_ne,"1/m^3")])
    end
    if radial=="classical_shear"
        shear=config["radial_shear"]
        width=shear["shear_width_m"]
        shear_rate=(get(scenario,"shear",1.0)*shear["electric_field_V_m"])./(local_field.*width)
        # The unsuppressed flute decorrelation scale is the curvature drive
        # c_s sqrt(2/(R_c L_p)). Both lengths are declared in metres.
        rate_per_speed=sqrt(2/(shear["curvature_radius_m"]*shear["pressure_length_m"]))
        refs=[collision; "B"=>parameter("radial_reference_field","T",local_field;shape=field_shape);
            "gb"=>chi; "shear"=>parameter("radial_shearing_rate","1/s",shear_rate;shape=field_shape);
            "rate"=>parameter("turbulence_rate_per_sound_speed","1/m",rate_per_speed)]
        collisionality=compute("local_ion_collisionality",[collision;"rate"=>last(refs).second],
            "out"=>benchmark_node("shell_ion_collisionality","1","cells",collision_args...,"\$rate"))
        context=["collisionality"=>collisionality]
        if !isempty(transport_geometry)
            aspect=compute("local_inverse_aspect_ratio",["r"=>r,"R"=>major],
                "out"=>benchmark_node("divide","1","cells","\$r","\$R"))
            append!(context,transport_geometry,["magnetic_shear"=>shear_hat,"safety_factor"=>pitch,
                "inverse_aspect_ratio"=>aspect,"major_radius"=>major])
        end
        chi=compute("shear_suppressed_diffusivity",refs,
            "out"=>benchmark_node("shear_suppressed_diffusivity","m^2/s","cells",
                collision_args...,"\$B","\$gb","\$shear","\$rate");
            card_category="shell_shear_suppressed_diffusivity",available_context_ports=context,
            model_error=Dict("status"=>"unknown","propagate_in_concept"=>false,"fallback_for_registered_card"=>true,
                "basis"=>"Analytic local gyro-Bohm transport and effective flow shear",
                "unquantified"=>"Independent finite-window gyrokinetic and neoclassical response is required on these SI profiles."))
    elseif radial=="critical_gradient"
        haskey(g,"toroidal_equilibrium") || throw(ArgumentError("critical-gradient transport needs the toroidal shear profile"))
        model=config["critical_gradient"]
        ω=model["electric_field_gradient_V_m2"]./local_field
        pitch=first(transport_geometry).second
        refs=[collision;"B"=>parameter("stiff_transport_field","T",local_field;shape=field_shape);
            "gb"=>chi;"shear"=>parameter("stiff_transport_shear","1/s",ω;shape=field_shape);
            "r"=>"parameter:toroidal_shell_centers";"q"=>pitch;
            "p"=>"process:total_kinetic_pressure";"R"=>"parameter:toroidal_major_radius";
            "critical"=>parameter("critical_R_over_LT","1",model["critical_R_over_LT"]);
            "stiffness"=>parameter("transport_stiffness","1",model["stiffness"]);
            "width"=>parameter("transport_threshold_width","1",model["transition_width"]);
            "beta"=>parameter("electromagnetic_threshold_response","1",model["electromagnetic_response"])]
        lower,upper=model["relative_error"]
        -0.6<=lower<0<upper<=0.6 || throw(ArgumentError("invalid critical-gradient sensitivity band"))
        error=Dict("status"=>"bounded","effect"=>"relative_output","unit"=>"1","shape"=>"same_as_output",
            "input_dependence"=>"constant","factor"=>"critical_gradient_transport","basis"=>model["source"],
            "model_form_status"=>"sensitivity_band_only","propagate_in_concept"=>true,
            "unquantified"=>"Nonlocal and species-resolved turbulent transport; gyrokinetic calibration remains open",
            "lower"=>lower,"upper"=>upper,"domain"=>[Dict("input"=>key,"unit"=>"K","comparison"=>">","value"=>0.0)
                for key in ("te","ti")])
        chi=compute("critical_gradient_diffusivity",[refs;transport_geometry[2:end]],
            "out"=>benchmark_node("critical_gradient_diffusivity","m^2/s","cells",["\$"*key for (key,_) in refs]...);
            model_error=error,card_category="shell_critical_gradient_diffusivity")
    elseif radial!="local_gyro_bohm"
        throw(ArgumentError("unrecognized radial transport model $radial"))
    end
    current_free=haskey(config,"current_free_transport") ?
        bind_current_free_transport!(config,geometry,traced,te_ref,ne,zeff,min_log,local_field,chi,parameter,compute) : nothing
    radial_outflows=String[]
    for (id,cap,temp) in (("electron",ce,te_ref),("ion",ci,ti_ref))
        inventory=id*"_energy"
        diffusivity=id=="electron" && current_free!==nothing ? current_free.mixed : chi
        if homologous_gyro_bohm
            # Cylindrical ∫dr/A is invariant under a uniform radial stretch.
            cap=physical_density(id*"_heat_capacity",cap,"J/(m^3 K)")
        end
        k=compute(id*"_conductivity",["chi"=>diffusivity,"c"=>cap],
            "out"=>benchmark_node("multiply","W/(m K)","cells","\$chi","\$c"))
        G=compute(id*"_face_conductance",["k"=>k,"a"=>"parameter:left_metric","b"=>"parameter:right_metric"],
            "out"=>benchmark_node("shell_thermal_conductance","W/K","faces","\$k","\$a","\$b"))
        q=compute(id*"_face_flux",["T"=>temp,"g"=>G,"edge"=>"parameter:edge_temperature"],
            "out"=>benchmark_node("shell_conductive_flux","W","faces","\$T","\$g","\$edge","\$edge"))
        redistribute(id*"_radial_redistribution",inventory,q)
        if config["transport"]["outer"]=="conducting_reservoir"
            rate=compute(id*"_edge_outflow",["k"=>k,"T"=>temp,"v"=>"parameter:cell_volume",
                    "R"=>"parameter:outer_metric","edge"=>"parameter:edge_temperature"],
                "out"=>benchmark_node("shell_outer_loss","W/m^3","cells","\$k","\$T","\$v","\$R","\$edge"))
            (sol_model===nothing || open_sol) && power_port(id*"_radial_loss",inventory,rate,"loss";recovery="first_wall")
            # Carry each species' advected and conducted power together.
            # Keep the shell localization of each sink, even though the
            # field-line solve uses the volume integral at the separatrix.
            if coupled_radial
                fuel_exhaust===nothing && throw(ArgumentError("missing closed fuel residence flow"))
                rate=sum_cell_powers(id*"_radial_exhaust",[rate,"process:"*id*"_fuel_enthalpy"])
            end
            push!(radial_outflows,rate)
        end
    end

    exhaust_region=region_start()
    axial_losses=sol_model!==nothing && open_sol ? String[] : nothing
    sol_power=add_benchmark_exhaust!(config,scenario,geometry,line_density,ue,ui,te_ref,ti_ref,radiated_power,
        parameter,compute,integrate,power_port,boundary;benchmark_exhaust,plant,coil,ni=physical_ni,mi,zi,
        deferred_losses=axial_losses,modules,module_limit,module_utility_drive)
    if open_sol
        opened=bulk=="gas_dynamic" ? ones(n) :
            Float64.((core_radius .< geometry.centers) .& (geometry.centers .< get(g,"axial_exhaust_radius_m",radius)))
        ratios=coil===nothing ? fill(g["mirror_ratio"],n) : max.(1.0,coil.ratios)
        lengths=coil===nothing ? fill(g["length_m"],n) : 2 .*coil.connection_length
        collision_role=kinetic_ends ? "pitch_scattering_collisionality" : "gas_dynamic_collisionality"
        collision_op=kinetic_ends ? "shell_pitch_scattering_collisionality" : "shell_gas_dynamic_collisionality"
        collisionality=compute(collision_role,
            ["T"=>ti_ref,"n"=>physical_ni,"m"=>mi,"z"=>zi,
             "R"=>parameter("gas_dynamic_mirror_ratio","1",ratios;shape="cells"),
             "L"=>parameter("gas_dynamic_two_throat_length","m",lengths;shape="cells"),
             "o"=>parameter("gas_dynamic_shell_mask","1",opened;shape="cells")],
            "out"=>benchmark_node(collision_op,"1","scalar","\$T","\$n","\$m","\$z","\$R","\$L","\$o"))
        collision_basis=kinetic_ends ? "https://doi.org/10.1017/S0022377825000418" :
            "https://doi.org/10.1088/0741-3335/55/6/063001"
        obs(collision_role,collisionality,collision_basis;unit="1",bounds=kinetic_ends ? (0.0,0.0) : nothing)
        if haskey(config["transport"],"end_barrier_V")
            voltage=config["transport"]["end_barrier_V"]
            energy=parameter("end_barrier_energy_per_unit_charge","J",BENCHMARK_EV*voltage)
            draw=compute("end_barrier_electrical_demand",["n"=>ne,"f"=>"process:end_particle_frequency","E"=>energy],
                "flux"=>benchmark_node("multiply","1/(m^3 s)","cells","\$n","\$f"),
                "out"=>benchmark_node("multiply","W/m^3","cells","flux","\$E"))
            service="plant_utility_heat"
            if plant===nothing
                push!(sem["regions"],Dict("id"=>"end_services","geometry_kind"=>"shells","owner"=>"end barrier service"))
                service="end_barrier_service_energy"
                store(service,zeros(n);region="end_services",nonnegative=true,scale=1.0)
            end
            power_port("end_barrier_electrical_supply",service,draw,"input";
                port=boundary("end_barrier_electrical_supply","input";category="electric"))
            power_port("end_barrier_pumping_rejection",service,draw,"loss";confinement_loss=false)
        end
    end
    finish_region(open_sol ? "open_field_exhaust" : "core_exhaust",
        "Typed conducted and advected exhaust with explicit end services",exhaust_region)
    collector_region=region_start()
    anchor=get(g,"expander_hydrogen",nothing)
    if anchor!==nothing
        coil!==nothing && !isempty(coil.ratios) && coil.flute_bounds!==nothing &&
            radial_volume_ratio===nothing && fixed_cycle===nothing && plant!==nothing ||
            throw(ArgumentError("expander requires fixed resolved open coils and plant accounting"))
        # Separate neutral H feed and spent stream, never drawn from D/T.
        region="expander_service"
        push!(sem["regions"],Dict("id"=>region,"geometry_kind"=>"shells","owner"=>"hydrogen plasma source"))
        store("expander_atoms",zeros(n);species=(1.,0.),region,nonnegative=true,scale=anchor["particles_s"]/sum(v))
        store("expander_energy",zeros(n);region,nonnegative=true,scale=anchor["electric_W"]/sum(v))
        flow=parameter("expander_feed","1/(m^3 s)",fill(anchor["particles_s"]/sum(v),n);shape="cells")
        for (id,use,sgn) in (("anchor_supply","input",1.),("anchor_exhaust","loss",-1.))
            port=boundary(id,use;category="material",exchange="material")
            delete!(uses,port)
            process(id*"_port","external_boundary",[("expander_atoms",sgn,"1")],["r"=>flow],
                "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=port)
        end
        power=parameter("anchor_electrical_density","W/m^3",fill(anchor["electric_W"]/sum(v),n);shape="cells")
        power_port("anchor_drive","expander_energy",power,"input";
            port=boundary("anchor_drive","input";category="electric"))
        power_port("anchor_rejection","expander_energy",power,"loss";confinement_loss=false)
    end
    if sol_power===nothing && !isempty(radial_outflows) && haskey(config,"target")
        sol_power=integrate("target_radial_power",sum_cell_powers("outer_radial_power",radial_outflows),"W")
    end
    core_flow=if sol_model!==nothing && haskey(sol_model,"recycling_fraction")
        (open_sol || coupled_radial) && has_fuel && haskey(sol_model,"atomic_hydrogen") &&
            iszero(get(fuel,"external_SOL_neutral_particles_s",0.0)) ||
            throw(ArgumentError("recycled SOL requires D/T end ports and no external gas"))
        dt=coupled_radial ? fuel_exhaust : compute("sol_fuel_end_particles",["d"=>"process:deuterium_end_particles","t"=>"process:tritium_end_particles"],
            "out"=>benchmark_node("add","1/(m^3 s)","cells","\$d","\$t"))
        integrate("sol_core_particles",dt,"1/s")
    end
    sol_geometry=sol_model===nothing ? nothing : bind_two_zone_exhaust!(g,geometry,config["target"],sol_model,
        physical_ne,mi,field,sol_power,something(axial_losses,radial_outflows),parameter,compute,power_port,boundary,obs;
        coil,open_sol,bulk,traced,radial_volume_ratio,core_flow)
    finish_region("sol_and_collector","Target footprint, sonic sheath and target/radiated heat split",collector_region)
    bind_shell_plant_observations!(config,scenario,geometry,magnet,neutron_transport,blanket,
        fuel,has_fuel,plant,neutron_e,fuel===nothing ? nothing : he,ne,ue,ui,
        local_field,thermal_exhaust,plant_heat,sem,observations,parameter,compute,integrate,average,obs,
        sum_cell_powers,store,power_port,boundary,exchange,region_start,finish_region;energy_offsets,reaction_reservoirs)
    if haskey(config,"target")
        target=config["target"]
        sol_power===nothing && throw(ArgumentError("target needs a connected exhaust stream"))
        basis="Declared exhaust collector footprint and independently specified surface rating"
        exact=(0.0,0.0)
        obs("sol_exhaust_power",sol_power,"Conserved exhaust carried to collector";bounds=exact,unit="W")
        if sol_geometry===nothing
            obs("sol_radiation_fraction",parameter("collector_radiation_credit","1",0.0),
                "No radiative credit is assigned to the collector";bounds=exact)
            area=parameter("collector_area","m^2",target["base_area_m2"])
            if haskey(target,"flux_expansion")
                area=compute("flux_expanded_collector",["base"=>area,"expansion"=>parameter("target_flux_expansion","1",target["flux_expansion"])],
                    "out"=>benchmark_node("multiply","m^2","scalar","\$base","\$expansion");layer="G2")
            end
            obs("effective_target_heat_area",area,basis;bounds=exact,unit="m^2")
        else
            obs("sol_radiation_fraction",sol_geometry.fraction,sol_model["source"];bounds=exact)
            area_basis=open_sol ? (radial_volume_ratio===nothing ?
                "Magnetic flux-tube area and declared target incidence geometry" :
                "Moving magnetic flux-tube area at declared fixed expansion and target incidence") :
                "Eich width and declared target incidence geometry"
            obs("effective_target_heat_area",sol_geometry.area,area_basis;
                unit="m^2",relative=Tuple(sol_model["footprint_relative_error"]))
        end
        obs("target_flux_limit",parameter("target_flux_limit","W/m^2",target["rating_W_m2"]),
            target["rating_source"];bounds=exact,unit="W/m^2")
    end
    if haskey(config,"sol_screen")
        screen=config["sol_screen"]
        reference_power=screen["reference_power_W"]
        reference_flux=screen["outer_reference_peak_W_m2"]
        f_lo,f_hi=screen["radiation_fraction"]
        0<=f_lo<f_hi<1 && reference_power>0 && reference_flux>0 ||
            throw(ArgumentError("invalid partial-detachment calibration"))
        fraction=(f_lo+f_hi)/2
        area(f)=(1-f)*reference_power/reference_flux
        model_basis=screen["basis"]*" "*screen["source"]
        obs("sol_exhaust_power",sol_power,"Sum of the conserved electron and ion separatrix exhaust powers";
            bounds=(0.0,0.0),unit="W")
        obs("sol_radiation_fraction",parameter("sol_radiation_fraction","1",fraction),model_basis;
            bounds=(f_lo-fraction,f_hi-fraction))
        obs("effective_target_heat_area",parameter("effective_target_heat_area","m^2",area(fraction)),model_basis;
            bounds=(area(f_hi)-area(fraction),area(f_lo)-area(fraction)),unit="m^2")
        rating=parameter("target_flux_limit","W/m^2",screen["target_rating_W_m2"])
        obs("target_flux_limit",rating,screen["rating_source"];bounds=(0.0,0.0),unit="W/m^2")
    end
    pressure_inputs=["energy$i"=>ref for (i,ref) in enumerate(inventory_refs)]
    pressure_nodes=Dict{String,Any}()
    left="\$energy1"
    for i in 2:length(inventory_refs)
        id="sum$i"
        pressure_nodes[id]=benchmark_node("add","J/m^3","cells",left,"\$energy$i")
        left=id
    end
    pressure_nodes["out"]=benchmark_node("scale","Pa","cells",left;factor=2/3)
    pressure=compute("total_kinetic_pressure",pressure_inputs,pressure_nodes...)
    mean_pressure=if all(core)
        average("mean_pressure",pressure,"Pa")
    else
        selected=parameter("closed_field_shell_mask","1",Float64.(core);shape="cells")
        closed_volume=parameter("closed_volume","m^3",sum(v[core]))
        compute("mean_pressure",["p"=>pressure,"f"=>selected,"v"=>"parameter:cell_volume","V"=>closed_volume],
            "closed_pressure"=>benchmark_node("multiply","Pa","cells","\$p","\$f"),
            "integral"=>benchmark_node("cell_integral","J","scalar","closed_pressure","\$v"),
            "out"=>benchmark_node("divide","Pa","scalar","integral","\$V"))
    end
    field_axis=haskey(g,"toroidal_equilibrium") && coil!==nothing ? norm(vacuum[:,1]) : field
    beta=compute("beta_external_field",["p"=>mean_pressure,"m"=>parameter("external_magnetic_pressure","Pa",field_axis^2/(2BENCHMARK_MU0))],
        "out"=>benchmark_node("divide","1","scalar","\$p","\$m"))
    magnetic_region=region_start()
    current_free===nothing || bind_current_free_screens!(config,current_free.reference,geometry,pressure,line_density,
        field_axis,parameter,compute,obs)
    q_profile=bind_toroidal_equilibrium!(g,geometry,pressure,field_axis,parameter,compute,obs;
        stiff=!isempty(transport_geometry),traced)
    bind_benchmark_observations!(config,parameter,obs,beta,line_density;coil,q_profile,field=field_axis)
    if q_profile!==nothing && traced===nothing && haskey(g,"curve_coils") && get(g,"plasma_current_A",0)>0
        observations["q95"]["trace_pitch_interval"]=true
        observations["q95"]["basis"]="Prescribed-current 3D trace, shifted-surface and half-period launch spread with conditional crossing-grid remainder"
    end
    use_coil=coil!==nothing && !isempty(coil.ratios)
    if use_coil || haskey(g,"paraxial_open_line")
        line=get(g,"paraxial_open_line",nothing)
        # Each weight includes both parallel and perpendicular pressure.
        weight=use_coil ? coil.curvature : 2flute_curvature_integral(line["path_m"],line["field_T"],
            line["curvature_per_m"],line["effective_pressure_ratio"],line["midplane_radius_m"])
        open=use_coil ? coil.ratios .> 0 : geometry.centers .>= get(g,"closed_radius_m",0.0)
        any(open) || throw(ArgumentError("open-line observation needs open shells"))
        normalized=Float64.(open)./sum(v[open])
        function flute_integral(w,suffix)
            weights=parameter("flute_curvature_weight"*suffix,"1/(m^4*T^2)",w.*normalized;shape="cells")
            core=compute("flute_curvature_integral"*suffix,["p"=>pressure,"w"=>weights,"V"=>"parameter:cell_volume"],
                "weighted"=>benchmark_node("multiply","Pa/(m^4*T^2)","cells","\$p","\$w"),
                "out"=>benchmark_node("cell_integral","Pa/(m*T^2)","scalar","weighted","\$V");
                card_category=isempty(suffix) && anchor===nothing ? "shell_open_interchange_curvature" : "")
            anchor===nothing && return core
            moments=coil.anchor_moments
            profile=isempty(suffix) ? moments.value : suffix=="_lower" ? moments.lower : moments.upper
            component=parameter("anchor_flute"*suffix,"Pa/(m*T^2)",dot(v.*normalized,profile))
            compute("coupled_flute"*suffix,["core"=>core,"anchor"=>component],
                "out"=>benchmark_node("add","Pa/(m*T^2)","scalar","\$core","\$anchor"))
        end
        flute=flute_integral(weight,"")
        bounded=use_coil && coil.flute_bounds!==nothing && !haskey(config["transport"],"end_barrier_V") &&
            !haskey(modules,"open_end_escape_frequency")
        basis=!use_coil ? line["basis"]*" "*line["source"] : bounded ?
            "Paraxial $end_closure pressure moments, Gaussian and flat sensitivity, 32/64/128 winding and line grids" :
            "Vacuum projection only, axial pressure or field geometry unresolved"
        obs("flute_curvature_integral",flute,basis;unit="Pa/(m*T^2)",
            relative=use_coil ? nothing : Tuple(line["relative_model_error"]))
        if bounded
            observations["flute_curvature_integral"]["sample_envelope"]=[
                flute_integral(coil.flute_bounds.lower,"_lower"),flute_integral(coil.flute_bounds.upper,"_upper")]
        end
    end
    if get(g,"reversed_topology",false)
        wall=g["conserver_radius_m"]
        flux=get(g,"conserver_flux_Wb",π*(wall^2-core_radius^2)*field)
        stability=config["reversal_screen"]
        refs=["p"=>pressure,"r"=>parameter("shell_centers","m",geometry.centers;shape="cells"),
            "ni"=>ni,"ti"=>ti_ref,"wall"=>parameter("conserver_radius","m",wall),
            "flux"=>parameter("conserver_axial_flux","Wb",flux),"B"=>parameter("external_reference_field","T",field),
            "L"=>parameter("separatrix_length","m",stability["separatrix_length_m"]),"mi"=>mi,"zi"=>zi]
        equilibrium=compute("relaxed_magnetic_equilibrium",refs,
            "out"=>benchmark_node("shell_reversal_diagnostic","T","scalar",["\$"*k for (k,_) in refs]...))
        for (role,unit) in (("frc_s_over_e","1"),("frc_elongation","1"),("frc_diamagnetic_speed","m/s"))
            obs(role,equilibrium,stability["basis"];diagnostic=role,unit,
                relative=Tuple(stability[role*"_relative_error"]))
        end
        if haskey(stability,"rotation_speed_m_s")
            lo,hi=stability["rotation_speed_m_s"]
            nominal=(lo+hi)/2
            obs("ion_rotation_speed",parameter("main_ion_rotation_speed","m/s",nominal),
                stability["rotation_basis"];unit="m/s",bounds=(lo-nominal,hi-nominal))
        end
    end

    finish_region("magnetic_equilibrium","Winding geometry, topology and local magnetic equilibrium observations",magnetic_region)
    radial_cycle=nothing
    if haskey(config,"radial_dynamics")
        pulse_region=region_start()
        radial=config["radial_dynamics"]
        radial_cycle=shell_cycle_contract(radial,run)
        push!(sem["regions"],Dict("id"=>"radial_liner","geometry_kind"=>"lumped","owner"=>"radial mechanical and magnetic components"))
        bind_shell_compression!(radial,g,geometry,field,ue,ui,scalar_store,parameter,compute,process,boundary,integrate,obs,energy_offsets;
            recovery=get(modules,"pulsed_magnetic_energy",nothing),module_limit,step_s=run["step_s"])
        finish_region("radial_compression","Liner work, magnetic co-energy, driver consumption and damping heat",pulse_region)
    end
    absent=Dict(k=>"No $k exchange crosses the represented plasma energy boundary" for k in
        setdiff(["heat","material","electric","mechanical"],collect(values(categories))))
    model_gaps=config["case"]["model_gaps"]
    if haskey(get(config,"dt_fuel",Dict()),"external_SOL_neutral_source")
        gap=config["dt_fuel"]["external_SOL_neutral_source"]["model"]=="finite_neutral_inventory" ?
            "The neutral exchange law assumes cold atomic targets and mean ion speed. Fast neutral collisions, isotope scaling and wall coefficients lack calibration." :
            "Outer-shell neutral conversion is prescribed. Independent ionization and escape bounds are missing."
        model_gaps=union(model_gaps,[gap])
    end
    if haskey(get(config,"beam",Dict()),"kinetic_capture")
        gap=config["beam"]["kinetic_capture"]=="ray_attenuated_beam" ?
            "The reduced shell uses the steady chord projection. Only the resolved kinetic trajectory tracks flight delay and component spectra." :
            "Beam capture and isotropization are prescribed. Independent transmission, pitch and stopping validation is missing."
        model_gaps=union(model_gaps,[gap])
    end
    if traced!==nothing && traced.connection!==nothing && traced.connection.area_error!==nothing
        model_gaps=union(model_gaps,[NATIVE_VACUUM_SOL_GAP])
    end
    task=Dict{String,Any}("scope"=>"shell-resolved plasma kinetic energy of "*config["case"]["name"],
        "energy_boundary"=>"Represented plasma heating, kinetic inventories and explicit loss ports","initial_time_s"=>0.0,
        "missing_physics"=>model_gaps,"cell_volume_measures"=>Dict(s["id"]=>"cell_volume" for s in stores if s["shape"]=="cells"),
        "boundary_categories"=>categories,"absent_boundary_categories"=>absent,"boundary_uses"=>uses,
        "physical_observations"=>observations,"physical_model_domains"=>Dict("maxwellian_coulomb"=>[
            Dict("quantity"=>"minimum_coulomb_log","unit"=>"1","comparison"=>">=","value"=>5.0,
                "basis"=>"Weak-coupling domain enforced by the shared thermal exchange closure")]),
        "system_energy_contract"=>Dict("complete_boundary"=>true,"scope"=>"explicit kinetic energy ports only",
            "release_processes"=>releases,"inventory_owners"=>energy_owners,
            "required_contributions"=>energy_terms,"required_contributions_basis"=>"All declared state and boundary contributions"))
    dynamics=get(config,"radial_dynamics",Dict())
    linked=get(get(dynamics,"coaxial_circuit",Dict()),"work_scheme",nothing)=="discrete_gradient"
    if linked || get(dynamics,"axial_work_scheme",nothing)=="discrete_gradient"
        clock=linked ? "radial_elapsed_step" : "radial_displacement_step"
        task["numerical_step_inputs"]=Dict(clock=>"x2")
    end
    if radial=="classical_shear"
        task["process_model_gaps"]=Dict("shell_shear_suppressed_diffusivity"=>Dict(
            "missing_physics"=>"The analytic shear closure does not measure kinetic heat transport on the operating profiles.",
            "required_validation"=>"Evaluate independently resolved gyrokinetic and neoclassical responses across the active SI envelope."))
    end
    isempty(energy_offsets) || (task["system_energy_contract"]["inventory_reference_parameters"]=energy_offsets)
    isempty(reaction_reservoirs) || (task["system_energy_contract"]["non_fusion_reaction_reservoirs"]=reaction_reservoirs)
    if open_sol && kinetic_ends
        task["physical_model_domains"]["pitch_scattering_end_flow"]=[
            Dict("quantity"=>"pitch_scattering_collisionality","unit"=>"1","comparison"=>"<=","value"=>0.1,
                "basis"=>"Empty-loss-cone ordering across every open shell, one decade below the gas-dynamic boundary")]
    elseif open_sol
        task["physical_model_domains"]["gas_dynamic_end_flow"]=[
            Dict("quantity"=>"gas_dynamic_collisionality","unit"=>"1","comparison"=>">=","value"=>1.0,
                "basis"=>"Necessary lower bound on L divided by the mean free path for scattering into the loss cone")]
    end
    if bootstrap_source!==nothing
        task["physical_model_domains"]["bootstrap_current_balance"]=[
            Dict("quantity"=>"bootstrap_pressure_fraction","unit"=>"1","comparison"=>">=","value"=>0.0,
                "basis"=>"Pressure falls outward for the represented co-current bootstrap branch"),
            Dict("quantity"=>"bootstrap_pressure_fraction","unit"=>"1","comparison"=>"<=","value"=>1.0,
                "basis"=>"Total prescribed current bounds co-current bootstrap without counter-drive")]
    end
    plasma_drives=sort!([id for (id,use) in uses if use=="input" && categories[id] in ("heat","material")])
    drive_design=[row["id"] for row in parameters if any(prefix->startswith(row["id"],prefix),
        ("beam_incident_profile","rf_heating_profile","end_rf_heating_profile","external_toroidal_current_density",
         "current_drive_density_scale","current_drive_deposition_shape","externally_driven_current_fraction",
         "bootstrap_","cold_fuel_rate","external_SOL_neutral_pairs_rate","two_neutral_fuel_enthalpy","mixture_fuel_rate","mixture_neutral_enthalpy"))]
    drive_services=[row["id"] for row in parameters if row["id"] in
        ("cell_volume","volume","current_drive_reference_density","line_measure_weights","heat_capacity_per_particle","ion_mass")]
    if !isempty(material_stores)
        task["material_inventories"]=material_stores
        task["required_material_contributions"]=material_terms
        task["required_material_contributions_basis"]="Fuel, charged products and neutron particles on the explicit material boundary"
        task["search_metric"]="fusion_Q"
        task["fusion_q"]=Dict("boundary"=>"plasma kinetic energy","boundary_basis"=>"External heating delivered at plasma boundary",
            "regions"=>["plasma"],"drive_boundaries"=>plasma_drives,"window_kind"=>"burn_window",
            "external_service_parameters"=>drive_services,"drive_design_parameters"=>drive_design,
            "start_s"=>0.0,"end_s"=>run["duration_s"],"target"=>get(mixture_spec===nothing ? fuel : mixture_spec,"q_design",1.0),"target_basis"=>"Published design mission",
            "initial_resource_basis"=>"Independently declared initial kinetic and particle inventories",
            "input_resolution_J"=>1.0,"absolute_resolution"=>1e-6,"resolution_basis"=>"SI power meter integration")
    end
    if haskey(config,"reversal_screen")
        window=get(config["reversal_screen"],"window",nothing)
        window===nothing || (task["physical_screen_windows"]=Dict(id=>window for id in ("frc_kinetic_tilt","frc_diamagnetic_rotation")))
    end
    if plant!==nothing
        has_fuel || throw(ArgumentError("the plant task requires an explicit fusion reaction and material ledger"))
        isempty(plasma_drives) && throw(ArgumentError("the plasma drive must cross a typed metering surface"))
        task["fusion_q"]["target_basis"]="Scientific break-even at the delivered plasma heating meter"
        task["scope"]="Closed-operation fusion concept plant"
        task["energy_boundary"]=config["concept_boundary"]
        task["fusion_q"]["initial_resource_basis"]=finite_drive_window(config) ?
            "Declared initial inventories and time-integrated active fuel and heating ports" :
            "Solved stationary inventories supplied by the declared active fuel and heating ports"
        task["system_energy_contract"]["scope"]="Metered kinetic flows, electric auxiliaries and declared conversions"
        task["require_step_balance"]=true
        bind_shell_plant!(task,plant,plasma_drives,categories,uses,processes,releases)
    end
    if neutron_transport!==nothing
        task["physical_constraint_models"]=Dict("neutron_wall_load"=>"volumetric_neutron_wall_load")
    end
    if fixed_cycle!==nothing
        task["cycle_evaluation"]=fixed_cycle
        task["cycle_required"]=true
    end
    if radial_cycle!==nothing
        task["cycle_evaluation"]=radial_cycle
        task["cycle_required"]=true
        task["missing_physics"]=[task["missing_physics"];
            "Liner inertia, evolving mirror ratios and target incidence, non-gyro-Bohm moving-volume transport, resolved magnetic diffusion and instability remain outside the homologous radial model."]
        if haskey(radial_dynamics,"winding_sheet")
            push!(task["missing_physics"],"Small-displacement winding response uses frozen sheet inductance and resistance, a common fixed current terminal and linearized linkage. Material and converter uncertainties unresolved.")
        end
        if haskey(task,"fusion_q")
            q=task["fusion_q"]
            meter=shell_radial_meter_parameters(parameters)
            append!(q["drive_design_parameters"],meter.controls)
            append!(q["external_service_parameters"],meter.services)
            q["boundary_basis"]="External heating and inward radial work delivered across the plasma boundary"
            q["initial_resource_basis"]="Actual initial coaxial, axial-field, thermal and material inventories of the pulsed graph"
            q["window_kind"]="integrated_window"
        end
    end
    if !isempty(modules)
        task["mechanism_modules"]=shell_module_metadata(modules)
        merge!(task["physical_model_domains"],module_limits)
        task["missing_physics"]=[task["missing_physics"];[m.card.error["unquantified"] for m in values(modules)]]
    end
    sem["physical_task"]=task
    sem["mechanism_subgraphs"]=shell_mechanism_declarations(sem,regions)
    data, geometry
end
