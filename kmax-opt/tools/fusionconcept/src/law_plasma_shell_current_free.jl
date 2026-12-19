function current_free_reference(spec,g,geometry,traced)
    traced!==nothing && g["metric"]=="toroidal" && iszero(get(g,"plasma_current_A",0.0)) ||
        throw(ArgumentError("current-free transport requires nonzero traced rotational transform on closed toroidal surfaces"))
    identity=winding_geometry_identity(canonical_winding.(shell_curve_coils(g)))
    get(spec,"winding_fingerprint","")==identity ||
        throw(ArgumentError("effective ripple and equilibrium response are bound to a different winding geometry"))
    source=String(spec["source"])
    (startswith(source,"https://") || startswith(source,"doi:")) ||
        throw(ArgumentError("effective ripple and equilibrium response need trace provenance"))
    mercier_source=String(get(spec,"mercier_source",source))
    (startswith(mercier_source,"https://") || startswith(mercier_source,"doi:")) ||
        throw(ArgumentError("Mercier response requires finite-beta equilibrium provenance"))
    radii=Float64.(spec["radii_m"])
    length(radii)>=2 && all(isfinite,radii) && all(>(0),diff(radii)) &&
        first(radii)<=first(geometry.centers)<=last(geometry.centers)<=last(radii) ||
        throw(ArgumentError("current-free reference does not cover the represented radial mesh"))
    function profile(key)
        values=Float64.(spec[key])
        length(values)==length(radii) && all(isfinite,values) || throw(ArgumentError("invalid current-free field $key"))
        map(geometry.centers) do r
            i=min(searchsortedlast(radii,r),length(radii)-1)
            f=(r-radii[i])/(radii[i+1]-radii[i])
            (1-f)*values[i]+f*values[i+1]
        end
    end
    ripple=profile("effective_ripple")
    all(r->0<=r<=1,ripple) || throw(ArgumentError("effective ripple must lie in [0,1]"))
    gradient_min=profile("mercier_gradient_min_Pa_m")
    gradient_max=profile("mercier_gradient_max_Pa_m")
    length(geometry.centers)>=2 && all(gradient_min .< gradient_max) ||
        throw(ArgumentError("Mercier response requires a resolved pressure profile and finite gradient support"))
    (;mercier_source,ripple,electric_field=profile("radial_electric_field_V_m"),
        mercier_base=profile("mercier_base"),mercier_linear=profile("mercier_linear_m_Pa"),
        mercier_quadratic=profile("mercier_quadratic_m2_Pa2"),gradient_min,gradient_max)
end

function bind_current_free_transport!(config,geometry,traced,te,ne,zeff,min_log,local_field,chi,
        parameter,compute)
    g=config["geometry"]
    reference=current_free_reference(config["current_free_transport"],g,geometry,traced)
    refs=["te"=>te,"ne"=>ne,"zeff"=>zeff,"log"=>min_log]
    for (key,unit,row) in (("B","T",local_field),("epsilon","1",reference.ripple),
            ("L","m",getproperty.(traced.profile,:connection_length)),("Er","V/m",reference.electric_field),
            ("r","m",geometry.centers))
        push!(refs,key=>parameter("current_free_"*key,unit,row;shape="cells"))
    end
    push!(refs,"R"=>parameter("current_free_major_radius","m",g["major_radius_m"]))
    neo=compute("electron_neoclassical_diffusivity",refs,
        "out"=>benchmark_node("shell_electron_neoclassical_diffusivity","m^2/s","cells",
            ("\$"*k for k in ("te","ne","zeff","B","epsilon","L","Er","r","R","log"))...);
        card_category="shell_current_free_neoclassical_diffusivity")
    mixed=compute("electron_total_radial_diffusivity",["t"=>chi,"n"=>neo],
        "out"=>benchmark_node("add","m^2/s","cells","\$t","\$n"))
    (;reference,mixed)
end

function bind_current_free_screens!(config,reference,geometry,pressure,line_density,field,
        parameter,compute,obs)
    g=config["geometry"]
    rf=get(config,"rf",nothing)
    rf!==nothing && !haskey(rf,"startup_s") && iszero(get(rf,"outside_core_fraction",0.0)) && !haskey(config,"beam") ||
        throw(ArgumentError("Sudo screen requires a metered absorbed power port for the represented RF drive"))
    absorbed=parameter("current_free_absorbed_rf","W",rf["power_W"])
    ratio=compute("sudo_density_fraction",["n"=>line_density,"P"=>absorbed,
            "B"=>parameter("current_free_axis_field","T",field),
            "a"=>parameter("current_free_minor_radius","m",g["radius_m"]),
            "R"=>"parameter:current_free_major_radius"],
        "out"=>benchmark_node("shell_sudo_density_ratio","1","scalar","\$n","\$P","\$B","\$a","\$R");
        card_category="shell_current_free_sudo_prediction")
    obs("sudo_density_fraction",ratio,"Empirical absorbed RF and line-density screen https://doi.org/10.1088/0029-5515/30/1/002";
        bounds=Tuple(config["current_free_transport"]["sudo_absolute_error"]))
    refs=["pressure"=>pressure,"r"=>"parameter:current_free_r"]
    for (key,unit,row) in (("base","1",reference.mercier_base),("linear","m/Pa",reference.mercier_linear),
            ("quadratic","m^2/Pa^2",reference.mercier_quadratic),
            ("gradient_min","Pa/m",reference.gradient_min),("gradient_max","Pa/m",reference.gradient_max))
        push!(refs,key=>parameter("current_free_mercier_"*key,unit,row;shape="cells"))
    end
    mercier=compute("local_mercier_minimum",refs,
        "out"=>benchmark_node("shell_mercier_minimum","1","scalar",["\$"*key for (key,_) in refs]...);
        card_category="shell_mercier_stability")
    obs("local_mercier_minimum",mercier,"Local pressure-gradient response from "*reference.mercier_source;
        bounds=Tuple(config["current_free_transport"]["mercier_absolute_error"]))
end
