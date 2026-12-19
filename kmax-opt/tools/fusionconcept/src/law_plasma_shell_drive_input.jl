function linear_drive_exposure(t,a,b)
    knots=[a,b]
    for (key,sign) in (("startup",1),("shutdown",-1))
        haskey(t,key*"_s") || continue
        endpoint=t[key*"_s"]
        for point in (endpoint,endpoint+sign*t[key*"_ramp_s"])
            a<point<b && push!(knots,point)
        end
    end
    sort!(knots)
    function envelope(time)
        on=haskey(t,"startup_s") ? clamp((time-t["startup_s"])/t["startup_ramp_s"],0.,1.) : 1.
        off=haskey(t,"shutdown_s") ? clamp((t["shutdown_s"]-time)/t["shutdown_ramp_s"],0.,1.) : 1.
        on*off
    end
    sum((r-l)*(envelope(l)+envelope(r))/2 for (l,r) in zip(knots,Iterators.drop(knots,1)))
end

# Work back from the metered full pulse on the closing ramp: subtracting an
# almost complete withdrawal from the tank can erase its last atoms.
function valve_remaining_pairs(schedule,peak,initial,start,t)
    T=Rational{BigInt}
    t==start && return Float64(initial)
    0<=start<t<Inf || throw(ArgumentError("invalid valve stock clock"))
    if haskey(schedule,"shutdown_s")
        stop=schedule["shutdown_s"]
        start>=stop && return Float64(initial)
        width=schedule["shutdown_ramp_s"]
        if t>=stop-width
            full=peak*linear_drive_exposure(schedule,start,stop)
            tail=max(zero(T),T(stop)-T(t))
            return Float64(T(initial)-T(full)+T(peak)*tail^2/(2T(width)))
        end
    end
    function primitive(x)
        haskey(schedule,"startup_s") || return T(x)
        z=max(zero(T),T(x)-T(schedule["startup_s"]))
        h=T(schedule["startup_ramp_s"])
        z<=h ? z^2/(2h) : z-h/2
    end
    Float64(T(initial)-T(peak)*(primitive(t)-primitive(start)))
end

function valid_atomic_source(source)
    fields=["model","initial_pairs","startup_s","startup_ramp_s","shutdown_s","shutdown_ramp_s"]
    if get(source,"model","")=="finite_neutral_inventory"
        push!(fields,"contract")
        c=get(source,"contract",nothing)
        c isa AbstractDict || return false
        rates=("wall_s_inv","return_s_inv","pump_s_inv","escape_s_inv")
        all(k->card_number(get(c,k,nothing)) && c[k]>=0,rates) &&
            get(c,"equations","")=="Voronov1997_HI+JUEL4105_eq44" &&
            issubset(keys(c),(rates...,"equations","electron_eV","density_m3","independent_error_bound")) ||
            return false
    elseif get(source,"model","")!="outer_shell_atomic_DT_complete_ionization"
        return false
    end
    issubset(keys(source),fields)
end

function shell_rf_power_density(geometry,rf,mask,g)
    v=geometry.volumes_m3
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
    rf["power_W"].*weights./weighted_volume
end

function bind_shell_external_heating!(config,scenario,geometry,field,core_radius,core,x,fuel,
        energetic_group,sum_cell_powers,parameter,compute,process,boundary,categories,
        driver_profile,driver_bypass,power_port,exchange,redistribute)
    g=config["geometry"]
    v=geometry.volumes_m3
    n=length(v)
    radius=last(geometry.edges)
    if haskey(config,"beam")
        beam=config["beam"]
        if haskey(beam,"kinetic_capture")
            # A directional source cannot be represented by the isotropic
            # capture law. Do not silently drop pitch, ray or supply inputs.
            supported=("kinetic_capture","mass_u","charge","injected_power_W","energy_eV","shine_through",
                "initial_inventory_J","reference_inventory_J","deuterium_particle_fraction","slowing_groups",
                "deposition_radius_fraction","deposition_width_fraction","startup_s","startup_ramp_s",
                "shutdown_s","shutdown_ramp_s")
            if beam["kinetic_capture"]=="ray_attenuated_beam"
                haskey(beam,"ray_contract") || throw(ArgumentError("missing ray declaration"))
                supported=(supported...,"ray_contract")
            end
            unknown=setdiff(keys(beam),supported)
            isempty(unknown) || throw(ArgumentError("unrepresented isotropic beam inputs: "*join(sort!(collect(unknown)),", ")))
            all(k->haskey(beam,k) && card_number(beam[k]),("deposition_radius_fraction","deposition_width_fraction")) &&
                0<=beam["deposition_radius_fraction"]<=1 && beam["deposition_width_fraction"]>0 ||
                throw(ArgumentError("invalid beam footprint in normalized radius"))
            haskey(config,"dt_fuel") && !haskey(config,"fuel_mixture") && !haskey(config,"radial_dynamics") &&
                g["metric"]=="cylindrical" && config["transport"]["bulk"]=="gas_dynamic" &&
                get(beam,"mass_u",nothing)==2.014 && get(beam,"charge",nothing) in (1,1.) && !(beam["charge"] isa Bool) &&
                all(k->haskey(beam,k) && beam[k] isa Real && !(beam[k] isa Bool) && isfinite(beam[k]),
                    ("injected_power_W","energy_eV","shine_through","initial_inventory_J","deuterium_particle_fraction")) &&
                beam["injected_power_W"]>=0 && 0<=beam["shine_through"]<=1 &&
                0<beam["energy_eV"]<=360e3 ||
                throw(ArgumentError("isotropic D capture needs a fixed open cylinder, 2.014 u singly charged D and a resolved energy up to 360 keV"))
            for key in ("startup","shutdown")
                haskey(beam,key*"_s")==haskey(beam,key*"_ramp_s") ||
                    throw(ArgumentError("incomplete beam timing"))
                haskey(beam,key*"_s") || continue
                all(x->x isa Real && !(x isa Bool) && isfinite(x),
                    (beam[key*"_s"],beam[key*"_ramp_s"])) ||
                    throw(ArgumentError("invalid beam timing"))
            end
        end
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
        if get(beam,"kinetic_capture","")=="ray_attenuated_beam"
            footprint=compile_beam_rays(beam,geometry.edges,g["length_m"]).footprint./v
        end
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
                if haskey(beam,"kinetic_capture")
                    beam["kinetic_capture"] in ("isotropic_atomic_D","ray_attenuated_beam") && haskey(config,"dt_fuel") &&
                        !spectral && count==1 && deuterium_fraction==1 && beam["charge"]==1 &&
                        iszero(beam["initial_inventory_J"]) && haskey(beam,"shine_through") &&
                        all(k->!haskey(beam,k),("orbit_residence","neutral_density_m3","atomic_neutral_profile",
                            "cx_lifetime_reference","ion_power_fraction","untrapped_fraction")) ||
                        throw(ArgumentError("resolved beam needs single-energy atomic D, explicit transmission and no initial beam or separate CX model"))
                    cost=compute("beam_electron_ionization",["r"=>particle_rate,"E"=>"parameter:two_fuel_ionization_energy"],
                        "out"=>benchmark_node("multiply","W/m^3","cells","\$r","\$E";factor=0.5))
                    power_port("beam_ionization","electron_energy",cost,"loss";confinement_loss=false)
                end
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
        id=key*"_heating"
        input=driver_profile(id*"_profile",shell_rf_power_density(geometry,rf,mask,g),rf)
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

# Static cylindrical absorber. Each quadrature ray is one angular and
# energy component; power weights (not particle weights) sum to unity.
function compile_beam_rays(beam,edges,length_m)
    c=beam["ray_contract"]
    allowed=("origin_m","axis","divergence_rad","rays","electron_eV","density_m3","absorber_m3",
        "independent_error_bound","cross_section_source","relative_cross_section_error",
        "efficiency_absolute_error","return_work_bound_J","initial_inflight_J")
    issubset(keys(c),allowed) || throw(ArgumentError("unrepresented ray input"))
    origin=Float64.(c["origin_m"])
    axis=Float64.(c["axis"])
    length(origin)==length(axis)==3 && all(isfinite,origin) && isapprox(norm(axis),1.;rtol=1e-12) &&
        isapprox(hypot(origin[1],origin[2]),last(edges);rtol=1e-12) && abs(origin[3])<length_m/2 &&
        0<=c["divergence_rad"]<pi/2 || throw(ArgumentError("invalid ray aperture or axis"))
    density=c["absorber_m3"]
    length(density)==length(edges)-1 && all(x->card_number(x) && x>0,density) ||
        throw(ArgumentError("invalid fixed absorber profile"))
    # A non-empty beamline needs a prehistory, never a zero-time deposit.
    get(c,"initial_inflight_J",nothing)==0 || throw(ArgumentError("finite pulse requires explicitly empty beamline at t=0"))
    rays=map(c["rays"]) do row
        Set(keys(row))==Set(("direction","energy_eV","power_fraction","sigma_m2")) ||
            throw(ArgumentError("missing ray fields or prescribed flight time"))
        d=Float64.(row["direction"])
        length(d)==3 && isapprox(norm(d),1.;rtol=1e-12) && dot(d,axis)>=cos(c["divergence_rad"])-1e-14 &&
            all(k->card_number(row[k]) && row[k]>0,("energy_eV","power_fraction","sigma_m2")) &&
            row["energy_eV"]<=360e3 || throw(ArgumentError("ray outside energy or angular contract"))
        energy=row["energy_eV"]*BENCHMARK_EV
        speed=sqrt(2energy/(beam["mass_u"]*BENCHMARK_U))
        0<speed<299792458 || throw(ArgumentError("noncausal beam speed"))
        a=d[1]^2+d[2]^2
        b=origin[1]*d[1]+origin[2]*d[2]
        b<0 || throw(ArgumentError("ray must point into cylinder"))
        stop=min(-2b/a,iszero(d[3]) ? Inf : (copysign(length_m/2,d[3])-origin[3])/d[3])
        knots=[0.,stop]
        for r in edges[2:end-1]
            disc=b^2-a*(last(edges)^2-r^2)
            disc>0 || continue
            for t in ((-b-sqrt(disc))/a,(-b+sqrt(disc))/a)
                0<t<stop && push!(knots,t)
            end
        end
        sort!(unique!(knots))
        tau=0.
        segments=NamedTuple[]
        for (l,r) in zip(knots,Iterators.drop(knots,1))
            mid=(l+r)/2
            i=searchsortedlast(edges,hypot(origin[1]+mid*d[1],origin[2]+mid*d[2]))
            k=density[i]*row["sigma_m2"]
            push!(segments,(;shell=i,l,r,k,tau))
            tau+=(r-l)*k
        end
        isfinite(tau) && tau>0 || throw(ArgumentError("invalid optical thickness"))
        (;segments,speed,energy,pitch=d[3],weight=row["power_fraction"],tau,stop)
    end
    !isempty(rays) && isapprox(sum(x.weight for x in rays),1.;rtol=1e-12) &&
        isapprox(sum(x.weight/x.energy for x in rays)*beam["energy_eV"]*BENCHMARK_EV,1.;rtol=1e-12) ||
        throw(ArgumentError("beam spectrum does not conserve declared energy and particle rate"))
    transmission=sum(x.weight*exp(-x.tau) for x in rays)
    isapprox(transmission,beam["shine_through"];rtol=1e-10,atol=0) ||
        throw(ArgumentError("declared transmission differs from ray optical thickness"))
    footprint=zeros(length(density))
    for x in rays,q in x.segments
        footprint[q.shell]+=x.weight*exp(-q.tau)*(-expm1(-q.k*(q.r-q.l)))
    end
    (;rays,footprint,contract=deepcopy(c))
end
