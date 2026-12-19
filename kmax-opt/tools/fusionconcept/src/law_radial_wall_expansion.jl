"""Expand declared ideal radial-wall fidelity into ordinary conserved semantic components.

The explicit profile is an assumption, and the added wall inventory is separately
accounted. The caller retains its input; no undeclared wall is transformed.
"""
function _sem_expand_radial_walls(raw::AbstractDict)
    expanded=deepcopy(raw); s=expanded["semantic"]; specs=pop!(s,"radial_wall_expansions")
    specs isa AbstractVector && !isempty(specs) || throw(ArgumentError("radial_wall_expansions must be a nonempty array"))
    task=s["physical_task"]; reports=Dict{String,Any}[]; seen=Set{String}()
    for spec in specs
        profile=String(get(spec,"initial_profile",""))
        required=profile=="steady_logarithmic" ? Set(["process_id","cells","initial_profile"]) :
            profile=="uniform" ? Set(["process_id","cells","initial_profile","initial_temperature_K"]) :
            throw(ArgumentError("unsupported radial wall initial profile"))
        spec_keys=Set(String.(keys(spec)))
        (spec_keys==required || spec_keys==union(required,Set(["region_id"]))) || throw(ArgumentError("invalid radial expansion profile declaration"))
        uniform_temperature=profile=="uniform" ? Float64(spec["initial_temperature_K"]) : NaN
        profile!="uniform" || (isfinite(uniform_temperature) && uniform_temperature>0) || throw(ArgumentError("uniform initial temperature must be positive and finite"))
        process_id=String(spec["process_id"]); process_id in seen && throw(ArgumentError("duplicate radial expansion"));push!(seen,process_id)
        n=spec["cells"]; n isa Integer && !(n isa Bool) && n>=2 || throw(ArgumentError("radial cells must be an integer of at least 2"))
        matches=filter(p->String(p["id"])==process_id,s["conserved_processes"])
        length(matches)==1 || throw(ArgumentError("radial transfer must identify exactly one process"))
        link=only(matches);get(link,"required_closure_category","")=="cylindrical_wall_heat_transfer" || throw(ArgumentError("radial expansion requires a cylindrical wall transfer"))
        get(link,"balance_kind","")=="internal_exchange" || throw(ArgumentError("radial transfer must be an internal exchange"))
        Set(String.(keys(link)))==Set(["id","balance_kind","account_role","required_closure_category","inputs","contributions"]) || throw(ArgumentError("radial expansion cannot discard additional process declarations"))
        get(link,"account_role","")=="internal_heat_transfer" || throw(ArgumentError("radial expansion requires internal heat transfer accounting"))
        bindings=link["inputs"];stores=Dict(String(x["id"])=>x for x in s["stores"]);params=Dict(String(x["id"])=>x for x in s["parameters"])
        Set(String.(keys(bindings)))==Set(["temperature_from","temperature_to","conductivity","inner_radius","outer_radius","axial_length","diffusivity","variation_time"]) || throw(ArgumentError("radial expansion cannot discard additional inputs"))
        function target(name,prefix)
            ref=String(bindings[name]); startswith(ref,prefix*":") || throw(ArgumentError("radial $name requires a $prefix binding"))
            ref[length(prefix)+2:end]
        end
        hot=target("temperature_from","temperature");cold=target("temperature_to","temperature");hot!=cold || throw(ArgumentError("radial endpoints must differ"))
        hot_region=String(stores[hot]["region_id"]);cold_region=String(stores[cold]["region_id"])
        haskey(spec,"region_id") || hot_region==cold_region || throw(ArgumentError("radial wall region must be declared when endpoints differ"))
        wall_region=String(get(spec,"region_id",hot_region))
        any(x->String(x["id"])==wall_region,s["regions"]) || throw(ArgumentError("radial wall region does not exist"))
        function scalar_parameter(name,unit)
            p=params[target(name,"parameter")]; get(p,"shape","")=="scalar" || throw(ArgumentError("radial parameters must be scalar"))
            Float64(p["value"])*unit_conversion_factor(parse_si_unit(String(p["unit"])),parse_si_unit(unit))
        end
        ri=scalar_parameter("inner_radius","m");ro=scalar_parameter("outer_radius","m");k=scalar_parameter("conductivity","W/(m K)");ell=scalar_parameter("axial_length","m");alpha=scalar_parameter("diffusivity","m^2/s")
        declared_variation_time=scalar_parameter("variation_time","s")
        isfinite(declared_variation_time) && declared_variation_time>0 || throw(ArgumentError("invalid declared variation time"))
        all(isfinite,(ri,ro,k,ell,alpha)) && 0<ri<ro && k>0 && ell>0 && alpha>0 || throw(ArgumentError("invalid radial wall properties"))
        function temperature(id)
            x=stores[id]; get(x,"thermal",false)===true || throw(ArgumentError("radial endpoint must be thermal"))
            capacity=Float64(x["heat_capacity"])*unit_conversion_factor(parse_si_unit(String(x["heat_capacity_unit"])),parse_si_unit("J/K"))
            energy=Float64(x["initial_value"])*unit_conversion_factor(parse_si_unit(String(x["unit"])),parse_si_unit("J"))
            isfinite(capacity) && capacity>0 && isfinite(energy) && energy>0 || throw(ArgumentError("invalid radial endpoint"))
            value=energy/capacity
            isfinite(value) && value>0 || throw(ArgumentError("invalid radial endpoint temperature")); value
        end
        th=temperature(hot);tc=temperature(cold)
        contributions=get(link,"contributions",Any[])
        length(contributions)==2 || throw(ArgumentError("radial transfer requires exactly two contributions"))
        for (store,coefficient) in ((hot,-1.0),(cold,1.0))
            c=filter(x->String(x["store"])==store,contributions)
            length(c)==1 && Float64(only(c)["coefficient"])==coefficient && String(only(c)["unit"])=="1" || throw(ArgumentError("radial transfer must have paired signed contributions"))
        end
        meta=Dict{String,Any}("mode"=>"spatial","source_transfer"=>process_id,"hot_store"=>hot,"cold_store"=>cold,
            "initial_hot_K"=>th,"initial_cold_K"=>tc,"inner_radius_m"=>ri,"outer_radius_m"=>ro,
            "conductivity_W_mK"=>k,"diffusivity_m2_s"=>alpha,"axial_length_m"=>ell,
            "scope"=>"ideal radial wall; no device validation")
        n>=2 || error("radial finite volume needs at least two cells")
        id=String(link["id"]);contract=task["system_energy_contract"]
        removed=[id*":"*hot,id*":"*cold]
        all(x->x in contract["required_contributions"],removed) || error("original paired transfer is not fully declared")
        filter!(p->p["id"]!=id,s["conserved_processes"])
        contract["required_contributions"]=[x for x in contract["required_contributions"] if !(x in removed)]
        geometry=cylindrical_shell_geometry(range(ri,ro;length=n+1);length_m=ell)
        centers=geometry.centers
        conductances=shell_diffusive_conductance(geometry,k)
        all_ids=Set(vcat([String(x["id"]) for x in s["stores"]],[String(x["id"]) for x in s["parameters"]],
                          [String(x["id"]) for x in s["conserved_processes"]]))
        cellids=String[];wall_initial=0.0
        for i in 1:n
            sid="radial_"*_sem_safe_id(id)*"_cell_"*string(i);sid in all_ids && error("cell ID collision");push!(all_ids,sid);push!(cellids,sid)
            capacity=(k/alpha)*geometry.volumes_m3[i]
            temperature=profile=="steady_logarithmic" ? th+(tc-th)*log(centers[i]/ri)/log(ro/ri) : uniform_temperature
            energy=capacity*temperature;wall_initial+=energy
            width=geometry.edges[i+1]-geometry.edges[i]
            # An initially uniform cell can have zero net power. Use its
            # diffusion time rather than the initial residual to scale watts.
            rate_scale=energy/(width^2/alpha)
            all(x->isfinite(x)&&x>0,(capacity,energy,rate_scale)) ||
                throw(ArgumentError("invalid radial cell capacity, energy or thermal rate scale"))
            push!(s["stores"],Dict("id"=>sid,"quantity"=>"energy","unit"=>"J","shape"=>"scalar",
                "initial_value"=>energy,"reference_scale"=>max(energy,1e-8),"reference_rate_scale"=>rate_scale,"region_id"=>wall_region,
                "ownership"=>"system","thermal"=>true,"heat_capacity"=>capacity,"heat_capacity_unit"=>"J/K",
                "temperature_domain_K"=>[floatmin(Float64),floatmax(Float64)],"physical_domain"=>"positive","initial_role"=>"independent",
                "layer"=>"G1","energy_role"=>"inventory","account_class"=>"thermal_inventory"))
            contract["inventory_owners"][sid]="ideal radial wall cell $(i)"
        end
        nodes=vcat([hot],cellids,[cold]);faceids=String[]
        for i in 1:n+1
            pid="radial_"*_sem_safe_id(id)*"_face_"*string(i);gid=pid*"_conductance"
            (pid in all_ids || gid in all_ids) && error("face ID collision");push!(all_ids,pid);push!(all_ids,gid);push!(faceids,pid)
            conductance=conductances[i]
            isfinite(conductance) && conductance>0 || throw(ArgumentError("invalid radial face conductance"))
            push!(s["parameters"],Dict("id"=>gid,"unit"=>"W/K","shape"=>"scalar","value"=>conductance))
            push!(s["conserved_processes"],Dict("id"=>pid,"balance_kind"=>"internal_exchange","account_role"=>"internal_heat_transfer",
                "inputs"=>Dict("hot"=>"temperature:"*nodes[i],"cold"=>"temperature:"*nodes[i+1],"conductance"=>"parameter:"*gid),
                "expression"=>Dict("root"=>"power","nodes"=>Dict(
                    "difference"=>Dict("op"=>"subtract","args"=>["\$hot","\$cold"],"unit"=>"K","shape"=>"scalar"),
                    "power"=>Dict("op"=>"multiply","args"=>["\$conductance","difference"],"unit"=>"W","shape"=>"scalar"))),
                "contributions"=>[Dict("store"=>nodes[i],"coefficient"=>-1.0,"unit"=>"1"),
                                    Dict("store"=>nodes[i+1],"coefficient"=>1.0,"unit"=>"1")]))
            append!(contract["required_contributions"],[pid*":"*nodes[i],pid*":"*nodes[i+1]])
        end
        contract["required_contributions_basis"]="original coupled task plus every conservative radial finite-volume face"
        missing_physics=get!(task,"missing_physics",String[])
        missing_physics isa AbstractVector || throw(ArgumentError("missing_physics must be an array"))
        push!(missing_physics,"radial wall initial profile is explicitly declared as $(profile); material properties and hardware are unverified")
        meta["radial_cells"]=n;meta["wall_initial_energy_J"]=wall_initial;meta["cell_ids"]=cellids;meta["face_ids"]=faceids
        meta["wall_region_id"]=wall_region
        meta["initial_profile"]=profile=="steady_logarithmic" ? "steady logarithmic evaluated at radial cell centers" : "uniform $(uniform_temperature) K"
        meta["material_volumetric_heat_capacity_J_m3K"]=k/alpha

        push!(reports,meta)
    end
    expanded,reports
end
