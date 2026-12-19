shell_nuclide_id(nuclide)="nuclide_"*join(nuclide,"_")

function shell_fuel_mixture(spec)
    ids=Symbol.(spec["channels"])
    !isempty(ids) && allunique(ids) && all(id->hasproperty(Physics.THERMAL_FUSION_CHANNELS,id),ids) ||
        throw(ArgumentError("fuel mixture requires unique evaluated fusion channel IDs"))
    channel(id)=getproperty(Physics.THERMAL_FUSION_CHANNELS,id)
    models=channel.(ids)
    reactants=sort!(unique([k for model in models for k in model.reactants]))
    nuclides=sort!(unique([reactants;[k for model in models for (k,_) in model.products]]))
    supplied=spec["number_fractions"]
    names=Dict(join(k,"_")=>k for k in reactants)
    Set(keys(names))==Set(keys(supplied)) || throw(ArgumentError("fuel fractions must name every channel reactant"))
    fractions=Dict(names[key]=>Float64(value) for (key,value) in supplied)
    all(x->isfinite(x) && x>0,values(fractions)) && isapprox(sum(values(fractions)),1.0;rtol=0,atol=1e-12) ||
        throw(ArgumentError("fuel ion number fractions must be positive and sum to unity"))
    avgcharge=sum(k[2]*fractions[k] for k in reactants)
    mass_u=sum(Physics.NUCLEAR_ATOMIC_MASS_U[k]*fractions[k] for k in reactants)
    (;ids,models,reactants,nuclides,fractions,avgcharge,mass_u)
end

shell_mixture_has_neutrons(mixture)=any(model->any(p->first(p)==(1,0),model.products),mixture.models)

function shell_mixture_neutron_births(mixture)
    [id=>energy/(BENCHMARK_EV*Dict(model.products)[nuclide])
        for (id,model) in zip(mixture.ids,mixture.models)
        for (nuclide,energy) in Physics.nuclear_product_energies(model) if nuclide==(1,0)]
end

function shell_weighted_field(id,unit,sources,weights,compute)
    inputs=["n$i"=>source for (i,source) in enumerate(sources)]
    nodes=Pair{String,Dict{String,Any}}[]
    for (i,w) in enumerate(weights)
        push!(nodes,"term$i"=>benchmark_node("scale",unit,"cells","\$n$i";factor=w))
        i==1 || push!(nodes,"sum$i"=>benchmark_node("add",unit,"cells",i==2 ? "term1" : "sum$(i-1)","term$i"))
    end
    last_node=length(inputs)==1 ? "term1" : "sum$(length(inputs))"
    compute(id,inputs,nodes...,"out"=>benchmark_node("scale",unit,"cells",last_node))
end

function bind_shell_mixture!(spec,mixture,density,displaced_charge,geometry,store,parameter,compute,process,boundary)
    volume=sum(geometry.volumes_m3)
    ion_density=density.*((1-displaced_charge)/mixture.avgcharge)
    fractions=mixture.fractions
    ions=filter(k->k[2]>0,mixture.nuclides)
    refs=Dict(k=>store(shell_nuclide_id(k),ion_density.*get(fractions,k,0.0);species=k,
        nonnegative=!haskey(fractions,k),scale=maximum(ion_density),rate_scale=maximum(ion_density))
        for k in mixture.nuclides)
    τ=Float64(spec["fuel_residence_s"])
    flux=Float64(spec["particles_s"])
    isfinite(τ) && τ>0 && isfinite(flux) && flux>0 || throw(ArgumentError("fuel intake and residence time must be positive"))
    feed=parameter("mixture_fuel_rate","1/(m^3 s)",fill(flux/volume,length(density));shape="cells")
    inlet=boundary("mixture_fuel_in","input";category="material",exchange="material")
    outlet=boundary("mixture_ions_out","loss";category="material",exchange="material")
    feed_terms=[(shell_nuclide_id(k),fractions[k],"1") for k in mixture.reactants]
    process("mixture_fuel_in_port","external_boundary",feed_terms,["r"=>feed],
        "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=inlet)
    time=parameter("mixture_particle_residence","s",τ)
    losses=String[]
    for k in ions
        id=shell_nuclide_id(k)
        rate=compute(id*"_particle_escape",["n"=>refs[k],"tau"=>time],
            "out"=>benchmark_node("divide","1/(m^3 s)","cells","\$n","\$tau"))
        push!(losses,rate)
        process(id*"_out_port","external_boundary",[(id,-1.0,"1")],["r"=>rate],
            "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=outlet)
    end
    density_inputs=getindex.(Ref(refs),ions)
    Z=last.(ions)
    ni=shell_weighted_field("ion_density","1/m^3",density_inputs,ones(length(ions)),compute)
    ne=shell_weighted_field("electron_density","1/m^3",density_inputs,Z./(1-displaced_charge),compute)
    ionic_charge_square=shell_weighted_field("mixture_charge_square_density","1/m^3",density_inputs,Z.^2,compute)
    (;refs,ni,ne,ion_density,ionic_charge_square,feed,inlet,outlet,losses,Z)
end

function bind_shell_mixture_enthalpy!(spec,state,te,ti,parameter,compute,power_port)
    temperature=Float64(spec["inlet_temperature_K"])
    ionization=Float64(spec["ionization_eV_per_fuel_ion"])
    isfinite(temperature) && temperature>0 && isfinite(ionization) && ionization>0 ||
        throw(ArgumentError("mixture intake requires positive neutral inlet temperature and ionization energy"))
    sensible=parameter("mixture_neutral_enthalpy","J",2.5BENCHMARK_KB*temperature)
    cost=parameter("mixture_ionization_energy","J",BENCHMARK_EV*ionization)
    p=compute("mixture_fuel_inlet_enthalpy",["r"=>state.feed,"h"=>sensible],
        "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$h"))
    power_port("mixture_fuel_intake","ion_energy",p,"input";port=state.inlet)
    p=compute("mixture_fuel_ionization",["r"=>state.feed,"h"=>cost],
        "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$h"))
    power_port("mixture_fuel_ionization_cost","electron_energy",p,"loss";confinement_loss=false)
    h=parameter("mixture_enthalpy_per_kelvin","J/K",2.5BENCHMARK_KB)
    for (kind,temp,charge_weight) in (("electron",te,state.Z),("ion",ti,ones(length(state.Z))))
        flow=shell_weighted_field("mixture_"*kind*"_outflow","1/(m^3 s)",state.losses,charge_weight,compute)
        energy=compute("mixture_"*kind*"_outflow_enthalpy",["r"=>flow,"T"=>temp,"h"=>h],
            "per_particle"=>benchmark_node("multiply","J","cells","\$T","\$h"),
            "out"=>benchmark_node("multiply","W/m^3","cells","\$r","per_particle"))
        power_port("mixture_"*kind*"_material_enthalpy",kind*"_energy",energy,"loss";port=state.outlet)
    end
end

function bind_shell_mixture_reactions!(spec,mixture,state,geometry,ti,releases,energetic_group,
        store,parameter,compute,process,boundary,power_port,physical_density,ballistic_flight_time;
        radial_volume_ratio=nothing,neutron_routing=nothing)
    confinement=Float64(spec["charged_product_representation_time_s"])
    isfinite(confinement) && confinement>0 || throw(ArgumentError("charged products require a finite modeled confinement time"))
    reactant_density=Dict(k=>physical_density(shell_nuclide_id(k),state.refs[k],"1/m^3") for k in mixture.reactants)
    neutron_energy=nothing
    for (id,model) in zip(mixture.ids,mixture.models)
        pid=String(id)*"_reaction"
        energies=Physics.nuclear_product_energies(model)
        terms=[(shell_nuclide_id(k),-Float64(n),"1") for (k,n) in Physics.nuclear_reactant_counts(model)]
        append!(terms,[(shell_nuclide_id(k),Float64(n),"1") for (k,n) in model.products])
        partitions=Dict{String,Any}[]
        for (k,q) in energies
            inventory=pid*"_"*shell_nuclide_id(k)*"_energy"
            count=Dict(model.products)[k]
            energy=q/count
            mass=Physics.NUCLEAR_ATOMIC_MASS_U[k]
            if k[2]==0
                u=store(inventory,zeros(length(geometry.centers));nonnegative=true,scale=1.0,rate_scale=1e6)
                τ=2last(geometry.edges)/sqrt(2energy/(mass*BENCHMARK_U))
                flight=ballistic_flight_time(inventory*"_flight_time",τ)
                transit=neutron_routing===nothing ? inventory*"_escape" : "neutron_transit"
                power=compute(transit,["u"=>u,"t"=>flight],
                    "out"=>benchmark_node("divide","W/m^3","cells","\$u","\$t"))
                particle=state.refs[k]
                rate=compute(pid*"_neutral_escape",["n"=>particle,"t"=>flight],
                    "out"=>benchmark_node("divide","1/(m^3 s)","cells","\$n","\$t"))
                port=boundary(pid*"_neutral_out","loss";category="material",exchange="material")
                process(pid*"_neutral_outflow","external_boundary",[(shell_nuclide_id(k),-1.0,"1")],["r"=>rate],
                    "out"=>benchmark_node("scale","1/(m^3 s)","cells","\$r");boundary_id=port)
                if neutron_routing===nothing
                    power_port(inventory*"_loss",inventory,power,"loss";port)
                else
                    neutron_routing(inventory,power)
                    neutron_energy=energy
                end
            else
                group=energetic_group(inventory,Dict("energy_eV"=>energy/BENCHMARK_EV,
                    "mass_u"=>mass,"charge"=>Float64(k[2]),"initial_inventory_J"=>0.0,"reference_inventory_J"=>1e7))
                τ=parameter(inventory*"_confinement_time","s",confinement)
                power=compute(inventory*"_escape",["u"=>group.u,"t"=>τ],
                    "out"=>benchmark_node("divide","W/m^3","cells","\$u","\$t"))
                power_port(inventory*"_loss",inventory,power,"loss";recovery="first_wall")
            end
            push!(terms,(inventory,q,"J"))
            push!(partitions,Dict("name"=>shell_nuclide_id(k),"energy"=>Dict("value"=>q,"unit"=>"J"),
                "destinations"=>[Dict("store"=>inventory,"value"=>q,"unit"=>"J")]))
        end
        a,b=model.reactants
        inputs=["left_density"=>reactant_density[a],"right_density"=>reactant_density[b],"ion_temperature"=>ti]
        extra=Dict("required_closure_category"=>"thermal_fusion_"*String(id),
            "conservation_laws"=>["nucleon_number","charge_number"],"reaction_channels"=>partitions,
            "release_energy"=>Dict("value"=>sum(last,energies),"unit"=>"J"))
        if radial_volume_ratio!==nothing
            push!(inputs,"volume_ratio"=>radial_volume_ratio)
            extra["spatial_relation"]=Dict("volume_ratio_input"=>"volume_ratio")
        end
        process(pid,"reaction",terms,inputs;extra)
        push!(releases,pid)
    end
    neutron_energy
end
