# Number fractions refer to nuclei. Charge-state populations have already
# weighted the emissivities. Missing stages never increase a tabulated rate.
function sol_seed_mixture(components,source)
    isempty(components) && throw(ArgumentError("empty seed mixture"))
    parts=collect(components)
    sumw=sum(p.weight for p in parts)
    abs(sumw-1)<=32eps() && all(p->0<p.weight<=1,parts) && !isempty(strip(source)) ||
        throw(ArgumentError("expected normalized seed number fractions and atomic provenance"))
    t=first(parts).target["temperature_K"]
    n=first(parts).target["density_m3"]
    tc=first(parts).core["temperature_K"]
    loss=zeros(length(n),length(t))
    hot=zeros(length(tc))
    Z=Z2=0.
    for p in parts
        a,b=p.target,p.core
        a["element"]==b["element"] && a["charge_max"]==b["charge_max"]>=1 &&
            a["temperature_K"]==t && b["temperature_K"]==tc && a["density_m3"]==n &&
            length(b["line_W_m3"])==length(b["density_m3"]) ||
            throw(ArgumentError("incompatible charge-state grids"))
        for table in (a,b)
            Physics.density_line_table(table["temperature_K"],reduce(vcat,table["line_W_m3"]),table["density_m3"])
        end
        for i in eachindex(n)
            loss[i,:] .+= p.weight .* a["line_W_m3"][i]
        end
        # The core operator is one-dimensional. Use the largest tabulated
        # coefficient at each knot, and stripped charges for core dilution.
        hot .+= p.weight .* reduce((x,y)->max.(x,y),b["line_W_m3"])
        Z+=p.weight*a["charge_max"]
        Z2+=p.weight*a["charge_max"]^2
    end
    Dict{String,Any}("table_electron_densities_m3"=>n,"table_temperature_K"=>t,
        "table_line_coefficients_W_m3"=>collect.(eachrow(loss)),
        "source"=>source,"mean_charge"=>Z,"mean_squared_charge"=>Z2,
        "table_species"=>join([string(p.weight," ",p.target["element"]) for p in parts],"+"),
        "core_line_table"=>Dict("source"=>source,"temperature_K"=>tc,"line_coefficients_W_m3"=>hot))
end

# Bind the table independently of the interpolation layout used by the AST.
function sol_density_line_contract(sol)
    table=Dict("species"=>get(sol,"table_species",""),"source"=>sol["source"],
        "temperature_K"=>sol["table_temperature_K"],"electron_density_m3"=>sol["table_electron_densities_m3"],
        "line_coefficients_W_m3"=>sol["table_line_coefficients_W_m3"])
    digest=discovery_contract_digest(table)
    get(sol,"table_sha256",digest)==digest || throw(ArgumentError("density line table digest differs"))
    Dict("table_sha256"=>digest,"species"=>table["species"],"core_penetration"=>sol["core_penetration"],
        "mean_charge"=>sol["mean_charge"],"fraction"=>sol["impurity_fraction"],
        "radiating_length_fraction"=>sol["radiating_length_fraction"])
end

function bind_shell_radiation!(config,field,has_fuel,sol_model,core_seed,
        ue,te_ref,ne,zeff,core_radius,parameter,compute,power_port,integrate,reference_power)
    g=config["geometry"]
    free_free=compute("free_free",["u"=>ue,"ne"=>ne,"Z"=>zeff],
        "weighted_ni"=>benchmark_node("multiply","1/m^3","cells","\$ne","\$Z"),
        "out"=>benchmark_node("optically_thin_bremsstrahlung","W/m^3","cells","\$u","\$ne","weighted_ni");
        card_category="shell_bremsstrahlung",
        model_error=Dict("status"=>"unknown","propagate_in_concept"=>false,
            "basis"=>"Svensson (1982), equations (17) and (19), DOI 10.1086/160082",
            "applicability"=>"Optically thin fully ionized thermal plasma, negligible positrons, 0 < kTₑ/(mₑc²) ≤ 1",
            "unquantified"=>"Optical trapping and deviations from a thermal electron distribution"))
    free_free=reference_power("free_free",free_free)
    power_port("free_free_radiation","electron_energy",free_free,"loss";recovery="first_wall")
    radiation=free_free
    if has_fuel && g["metric"]=="toroidal"
        B0=if haskey(g,"curve_coils")
            abs(shell_midplane_samples(g,[0.0],shell_curve_coils(g))[2,1])
        else
            field
        end
        sync_config=get(config,"synchrotron",Dict())
        sync=compute("synchrotron_radiation_density",
            ["T"=>te_ref,"n"=>ne,"V"=>"parameter:cell_volume",
                "R"=>parameter("synchrotron_major_radius","m",g["major_radius_m"]),
                "a"=>parameter("synchrotron_minor_radius","m",core_radius),
                "k"=>parameter("synchrotron_elongation","1",g["elongation"]),
                "B"=>parameter("synchrotron_axis_field","T",B0),
                "Rw"=>parameter("synchrotron_wall_reflectivity","1",get(sync_config,"wall_reflectivity",0.0))],
            "out"=>benchmark_node("shell_synchrotron","W/m^3","cells","\$T","\$n","\$V","\$R","\$a","\$k","\$B","\$Rw");
            card_category="shell_synchrotron_emission",
            model_error=Dict("status"=>"unknown","propagate_in_concept"=>false,
                "basis"=>"Albajar et al. (2001), DOI 10.1088/0029-5515/41/6/301, and Fidone et al. (2001), DOI 10.1088/0029-5515/41/12/102",
                "applicability"=>"Thermal toroidal emission on the reduced opacity and wall reflection geometry",
                "unquantified"=>"Profile shape, directional wall reflectivity, and spatial radiative transfer"))
        sync=reference_power("synchrotron",sync)
        power_port("synchrotron_radiation","electron_energy",sync,"loss";recovery="first_wall")
        integrate("synchrotron_radiated_power",sync,"W")
        radiation=compute("continuum_radiation",["ff"=>free_free,"sync"=>sync],
            "out"=>benchmark_node("add","W/m^3","cells","\$ff","\$sync"))
    end
    if sol_model!==nothing
        seed_density=compute("core_exhaust_seed_density",["ne"=>ne],
            "out"=>benchmark_node("scale","1/m^3","cells","\$ne";factor=core_seed))
        temperatures=parameter("sol_atomic_temperatures","K",sol_model["table_temperature_K"];shape="vector")
        resolved=haskey(sol_model,"table_electron_densities_m3")
        # Explicit coronal approximation. Lift the existing 1D curve
        # exactly into its declared density slab, without extrapolating
        # a density-resolved table or changing its temperature support.
        coronal=get(sol_model,"coronal_density_interval_m3",nothing)
        if coronal!==nothing
            !resolved && haskey(sol_model,"recycling_fraction") && length(coronal)==2 &&
                1e17<=first(coronal)<last(coronal)<=1e22 ||
                throw(ArgumentError("invalid independent coronal density interval"))
            densities=coronal
        end
        coefficients=sol_model["table_line_coefficients_W_m3"]
        if resolved
            any(k->haskey(sol_model,k),("table_density_slices","table_electron_density_m3")) &&
                throw(ArgumentError("density-dependent line table conflicts with legacy slices"))
            densities=sol_model["table_electron_densities_m3"]
            length(coefficients)==length(densities) &&
                all(row->row isa AbstractVector && length(row)==length(sol_model["table_temperature_K"]),coefficients) ||
                throw(DimensionMismatch("expected one temperature row per electron density"))
            coefficients=reduce(vcat,coefficients)
            Physics.density_line_table(sol_model["table_temperature_K"],coefficients,densities)
        end
        if coronal!==nothing
            parameter("sol_atomic_densities","1/m^3",densities;shape="vector")
            parameter("coronal_target_lines","W*m^3",repeat(coefficients,2);shape="vector")
        end
        line_coefficients=parameter("sol_atomic_lines","W*m^3",coefficients;shape="vector")
        # A charge-resolved cold target table need not cover the hot
        # penetrating population. Keep its independently declared curve.
        if resolved
            density=parameter("sol_atomic_densities","1/m^3",densities;shape="vector")
        end
        if haskey(sol_model,"core_line_table")
            core=sol_model["core_line_table"]
            resolved && (haskey(sol_model,"atomic_hydrogen") || haskey(sol_model,"low_temperature_hydrogen")) &&
                Set(keys(core))==Set(("source","temperature_K","line_coefficients_W_m3")) &&
                !isempty(strip(core["source"])) || throw(ArgumentError("invalid separate core cooling declaration"))
            temperatures=parameter("penetrating_seed_temperatures","K",core["temperature_K"];shape="vector")
            line_coefficients=parameter("penetrating_seed_lines","W*m^3",core["line_coefficients_W_m3"];shape="vector")
            resolved=false
        end
        inputs=["te"=>te_ref,"ne"=>ne,"nz"=>seed_density,"T"=>temperatures,"L"=>line_coefficients]
        resolved && push!(inputs,"density"=>density)
        op=resolved ? "density_impurity_lines" : "optically_thin_impurity_lines"
        lines=compute("core_radiation_from_sol_seed",inputs,
            "out"=>benchmark_node(op,"W/m^3","cells",("\$"*k for (k,_) in inputs)...);
            card_category=haskey(sol_model,"table_electron_densities_m3") ? "" : "shell_impurity_line_emission")
        lines=reference_power("core_radiation_from_sol_seed",lines)
        power_port("exhaust_seed_core_radiation","electron_energy",lines,"loss";recovery="first_wall")
        radiation=compute("seeded_core_radiation",["continuum"=>radiation,"lines"=>lines],
            "out"=>benchmark_node("add","W/m^3","cells","\$continuum","\$lines"))
    end
    if haskey(config,"impurity_lines")
        model=config["impurity_lines"]
        fraction=parameter("trace_impurity_fraction","1",model["electron_fraction"])
        densityZ=compute("trace_impurity_density",["ne"=>ne,"f"=>fraction],
            "out"=>benchmark_node("multiply","1/m^3","cells","\$ne","\$f"))
        knots=parameter("impurity_table_temperatures","K",model["temperature_eV"] .* (BENCHMARK_EV/BENCHMARK_KB);shape="vector")
        coefficient=parameter("impurity_table_line_coefficients","W*m^3",
            model["total_cooling_W_m3"]-model["continuum_cooling_W_m3"];shape="vector")
        lines=compute("impurity_line_emission",["te"=>te_ref,"ne"=>ne,"nz"=>densityZ,"T"=>knots,"L"=>coefficient],
            "out"=>benchmark_node("optically_thin_impurity_lines","W/m^3","cells","\$te","\$ne","\$nz","\$T","\$L");
            card_category="shell_impurity_line_emission")
        lines=reference_power("impurity_line_emission",lines)
        power_port("impurity_line_radiation","electron_energy",lines,"loss";recovery="first_wall")
        integrate("line_radiated_power",lines,"W")
        integrate("free_free_radiated_power",free_free,"W")
        radiation=compute("core_radiation",["continuum"=>radiation,"lines"=>lines],
            "out"=>benchmark_node("add","W/m^3","cells","\$continuum","\$lines"))
    end
    radiated_power=integrate("radiated_power",radiation,"W")
    radiated_power
end
