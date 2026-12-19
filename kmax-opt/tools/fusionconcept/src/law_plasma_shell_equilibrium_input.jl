function bind_toroidal_equilibrium!(g,geometry,pressure,field,parameter,compute,obs;stiff=false,traced=nothing)
    model=get(g,"toroidal_equilibrium",nothing)
    model===nothing && return nothing
    g["metric"]=="toroidal" || throw(ArgumentError("toroidal equilibrium needs toroidal surfaces"))
    if traced!==nothing
        refs=["p"=>pressure,"r"=>parameter("toroidal_shell_centers","m",geometry.centers;shape="cells"),
            "B"=>parameter("toroidal_equilibrium_reference_B","T",field),
            "R"=>parameter("toroidal_major_radius","m",g["major_radius_m"]),
            "count"=>parameter("toroidal_winding_count","1",traced.count),
            "q95"=>parameter("vacuum_q95","1",traced.q95)]
        for (key,unit,prop) in (("q","1",:q),("length","m",:connection_length),("ripple","1",:ripple),
                ("curvature","1/m",:average_curvature),("mirror","1",:mirror_ratio))
            push!(refs,key=>parameter("toroidal_vacuum_"*key,unit,getproperty.(traced.profile,prop);shape="cells"))
        end
        result=compute("toroidal_equilibrium",refs,
            "out"=>benchmark_node("shell_toroidal_vacuum_diagnostic","1","scalar",["\$"*key for (key,_) in refs]...))
        obs("ideal_ballooning_energy",result,"CHT variational screen on the traced vacuum pitch and shell pressure";
            diagnostic="ballooning_energy",bounds=Tuple(model["ballooning_energy_error"]))
        obs("ripple_overlap_index",result,"Goldston–White–Boozer screen on the traced winding field";
            diagnostic="maximum_ripple_overlap",relative=Tuple(model["ripple_relative_error"]))
        return result
    end
    get(g,"plasma_current_A",0)>0 || throw(ArgumentError("shifted toroidal equilibrium needs positive plasma current"))
    minor=g["radius_m"]
    refs=["p"=>pressure,"r"=>parameter("toroidal_shell_centers","m",geometry.centers;shape="cells"),
        "v"=>"parameter:cell_volume","B"=>parameter("toroidal_equilibrium_reference_B","T",field),
        "R"=>parameter("toroidal_major_radius","m",g["major_radius_m"]),
        "a"=>parameter("toroidal_minor_radius","m",minor),
        "k"=>parameter("plasma_elongation","1",g["elongation"]),
        "d"=>parameter("plasma_triangularity","1",g["triangularity"]),
        "I"=>parameter("equilibrium_plasma_current","A",g["plasma_current_A"]),
        "j"=>parameter("plasma_current_exponent","1",model["current_profile_exponent"]),
        "gap"=>parameter("vertical_wall_gap_ratio","1",(model["conducting_wall_radius_m"]-minor)/minor),
        "feedback"=>parameter("vertical_feedback_gamma_tau","1",model["feedback_gamma_tau"])]
    op="shell_toroidal_diagnostic"
    if haskey(g,"curve_coils")
        coils=shell_curve_coils(g)
        length(coils)>=2 || throw(ArgumentError("three-dimensional toroidal tracing needs a winding set"))
        push!(refs,
            "x"=>parameter("toroidal_coil_coordinates","m",reduce(vcat,[vec(c.vertices_m) for c in coils]);shape="vector"),
            "n"=>parameter("toroidal_coil_vertices","1",[size(c.vertices_m,2) for c in coils];shape="vector"),
            "currents"=>parameter("toroidal_coil_currents","A",getproperty.(coils,:current_A);shape="vector"),
            "cores"=>parameter("toroidal_coil_cores","m",getproperty.(coils,:radius_m);shape="vector"))
        op="shell_toroidal_3d_diagnostic"
    end
    result=compute("toroidal_equilibrium",refs,
        "out"=>benchmark_node(op,"1","scalar",["\$"*key for (key,_) in refs]...))
    if stiff
        profile_refs=refs[1:10]
        compute("toroidal_safety_factor_profile",profile_refs,
            "out"=>benchmark_node("shell_q_profile","1","cells",["\$"*key for (key,_) in profile_refs]...);
            card_category="shell_toroidal_safety_factor_profile")
    end
    obs("ideal_ballooning_energy",result,"Shifted-surface CHT variational screen";
        diagnostic="ballooning_energy",bounds=Tuple(model["ballooning_energy_error"]))
    obs("maximum_stable_elongation",result,"Lee et al. resistive-wall fit; uncertainty scale from section 4";
        diagnostic="vertical_elongation_limit",bounds=(-0.14,0.14))
    obs("plasma_elongation",refs[7].second,"Declared shape of the last closed surface";bounds=(0.0,0.0))
    if haskey(g,"curve_coils")
        obs("ripple_overlap_index",result,"Goldston–White–Boozer threshold on traced total fields";
            diagnostic="maximum_ripple_overlap",relative=Tuple(model["ripple_relative_error"]))
    end
    result
end

function bind_benchmark_observations!(config,parameter,obs,beta,line_density;coil,q_profile,field)
    g=config["geometry"]
    if get(g,"plasma_current_A",0)>0
        q_source=q_profile===nothing ? parameter("q95","1",g["q95"]) : q_profile
        obs("q95",q_source,q_profile===nothing ? "Independent fixed-equilibrium scenario input" :
            "95% enclosed toroidal flux on the evolving shifted surfaces")
        for (role,unit,value,basis) in (
                ("toroidal_plasma_current","A",g["plasma_current_A"],"Published inductive scenario setting"),
                ("minor_radius","m",g["radius_m"],"Reference last closed surface"),
                ("toroidal_field","T",q_profile===nothing ? g["external_field_T"] : field,"Toroidal vacuum field reference"))
            # Plasma current is the fixed input of the equilibrium solve.
            # Do not assign this enclosure to an inferred/measured current.
            prescribed=role=="toroidal_plasma_current" && q_profile!==nothing && haskey(g,"curve_coils")
            obs(role,parameter(role,unit,value),prescribed ? "Fixed total current of the traced equilibrium" : basis;
                unit,bounds=prescribed ? (0.,0.) : nothing)
        end
        obs("volume_beta_toroidal",beta,"Kinetic shell pressure relative to prescribed toroidal magnetic pressure")
        obs("line_averaged_electron_density",line_density,"Midplane diameter average of the evolving shell density")
    end
    if coil!==nothing && !isempty(coil.ratios)
        R=minimum(filter(>(0),coil.ratios))
        obs("open_field_mirror_ratio",parameter("mirror_ratio","1",R),
            "Minimum of both ends and all open shells from 3D vacuum lines";bounds=(0.0,0.0))
    elseif haskey(g,"mirror_ratio")
        obs("open_field_mirror_ratio",parameter("mirror_ratio","1",g["mirror_ratio"]),
            "Declared mirror ratio held fixed on this finite support";bounds=(0.0,0.0))
    end
    if get(g,"reversed_topology",false)
        obs("poloidal_field_reversal",parameter("reversal_regime_input","1",1.0),
            "Declared topology for activating the screens. The trace diagnoses actual reversal on this support";
            bounds=(0.0,0.0))
    end
end
