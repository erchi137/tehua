using LinearAlgebra: svdvals

concept_digest(x)=bytes2hex(sha256(repr(x)))
concept_dimension(unit)=Types.parse_si_unit(unit).dimension.exponents
concept_port_type(t;quadrature=false)=(t.physical.unit.dimension.exponents,t.shape,t.physical.shape.location,
    quadrature ? () : t.physical.shape.component_extents,length(t.physical.shape.spatial_extents))

function concept_macro_confinement(config)
    g,t=config["geometry"],config["transport"]
    metric,bulk,reversed=concept_topology(g,t)
    if metric=="toroidal"
        haskey(get(config,"sol_two_zone",Dict()),"mirror_flux_tube") && return "closed_open_hybrid"
        return iszero(get(g,"plasma_current_A",0)) ? "current_free" : "inductive"
    end
    reversed && return "reversed_open"
    if bulk in ("gas_dynamic","open_shell_gas_dynamic")
        return bulk=="gas_dynamic" ? "open_mirror" : "closed_open_hybrid"
    end
    "closed"
end

function concept_fuel_family(config)
    mixture=get(config,"fuel_mixture",nothing)
    mixture===nothing && return "d_t"
    # The first listed reaction is the design's primary channel. The two D–D
    # product branches occupy one fuel slot.
    channel=first(mixture["channels"])
    startswith(channel,"dd_") ? "dd" : channel
end

function niche_key(config,_coil_family;mechanisms=get(config,"mechanism_modules",[]))
    g=config["geometry"]
    motion=haskey(config,"radial_dynamics") ? "pulsed" : "stationary"
    classes=sort!(unique([haskey(m,"category") ? m["category"] : mechanism_registry()[m["id"]].category
        for m in mechanisms]))
    module_class=isempty(classes) ? "none" : first(classes)
    join((g["metric"],concept_macro_confinement(config),motion,concept_fuel_family(config),module_class),"|")
end

function winding_topology(winding,metric)
    points=reduce(hcat,collect.(winding.path))
    σ=svdvals(points.-points[:,1])
    σ[end]<=1e-10σ[1] && return ("planar",0)
    if metric=="cylindrical"
        displaced=points[3,:]
    else
        x,y=sum(points[1,:]),sum(points[2,:])
        displaced=x.*points[2,:].-y.*points[1,:]
    end
    lo,hi=extrema(displaced)
    direction=filter(!iszero,sign.(displaced.-(lo+hi)/2))
    crossings=sum(i->direction[i]!=direction[mod1(i+1,length(direction))],eachindex(direction);init=0)
    ("spatial",div(crossings,2))
end

"""Structural features of the executable hypergraph. Local IDs and numeric values are omitted."""
function concept_graph_features(candidate::Candidate;observation_only=Set{String}())
    structural_ports(op)=setdiff(keys(op.inputs),get(op.metadata,"model_context_inputs",()))
    edges=filter(e->e.target.port ∉ get(candidate.operators[e.target.operator].metadata,"model_context_inputs",()),
        candidate.connections)
    connected=Set(endpoint.operator for edge in edges for endpoint in (edge.source,edge.target))
    ops=filter(p->first(p) ∉ observation_only || first(p) in connected,candidate.operators)
    colors=Dict{String,String}()
    port_roles=Dict{Tuple{String,String},String}()
    # The third operand of shell_ray_peak is a packed numerical receiver
    # table. Its extent has no independent physical meaning. Keep cell
    # operands, expression structure, units, and all graph edges in the key.
    quadrature_inputs=Set{Tuple{String,String}}()
    for (id,op) in ops
        node=get(op.ast,op.root,nothing)
        if node!==nothing && node.op==:shell_ray_peak && startswith(node.args[3],"\$")
            push!(quadrature_inputs,(id,node.args[3][2:end]))
        end
    end
    consumers=Dict{Tuple{String,String},Bool}()
    for edge in edges
        source=(edge.source.operator,edge.source.port)
        consumers[source]=get(consumers,source,true) && (edge.target.operator,edge.target.port) in quadrature_inputs
    end
    input_type(id,name)=concept_port_type(ops[id].inputs[name];quadrature=(id,name) in quadrature_inputs)
    output_type(id,name)=concept_port_type(ops[id].outputs[name].type;
        quadrature=ops[id].kind==:input_data && get(consumers,(id,name),false))
    for (id,op) in ops
        expression=haskey(op.metadata,"structural_expression") ? IR._ast(op.metadata["structural_expression"]) : op.ast
        root=get(op.metadata,"structural_root",op.root)
        kind=haskey(op.metadata,"structural_expression") ? "computed_expression" : get(op.metadata,"semantic_kind","")
        paths=Dict(p=>String[] for p in structural_ports(op))
        function walk(ref,path)
            if startswith(ref,"\$")
                port=ref[2:end]
                push!(paths[port],path)
                return (:input,input_type(id,port))
            end
            node=expression[ref]
            (node.op,concept_dimension(node.unit),node.shape,[walk(child,"$path/$i") for (i,child) in enumerate(node.args)])
        end
        syntax=isempty(root) ? () : walk(root,"")
        colors[id]=concept_digest((op.kind,op.layer,kind,
            sort!([input_type(id,name) for name in structural_ports(op)]),
            sort!([output_type(id,name) for name in keys(op.outputs)]),syntax))
        for (port,refs) in paths
            port_roles[(id,port)]=concept_digest((input_type(id,port),sort!(refs)))
        end
    end
    features=["operator:"*c for c in values(colors)]
    incoming=Dict(id=>Tuple{String,String,String}[] for id in keys(ops))
    outgoing=Dict(id=>Tuple{String,String,String}[] for id in keys(ops))
    for e in edges
        a,b=e.source.operator,e.target.operator
        # State value and rate are distinct output roles. AST output names
        # themselves are immaterial because the root specifies the output.
        role=ops[a].kind==:state ? e.source.port : string(output_type(a,e.source.port))
        path=port_roles[(b,e.target.port)]
        push!(incoming[b],(a,role,path))
        push!(outgoing[a],(b,role,path))
    end
    # Refine local expression colors with typed incidence on both sides.
    for _ in 1:3
        labels(edges)=sort!([(colors[id],role,path) for (id,role,path) in edges])
        colors=Dict(id=>concept_digest((colors[id],labels(incoming[id]),labels(outgoing[id]))) for id in keys(ops))
        append!(features,["incidence:"*c for c in values(colors)])
    end
    features
end

# The historical graph already contains the typed operator and port
# incidence. Only the release-dependent attachment labels and physical
# installation roles changed between graph schemas v2 and v3.
function physical_graph_identity!(features,cfg,modules)
    append!(features,["attached_mechanism:"*concept_digest((m["category"],m["connection"])) for m in modules])
    installation=get(cfg,"l5_verification",nothing)
    if installation isa AbstractDict && !isempty(get(installation,"target_patches",[]))
        # Geometry dimensions belong to the subject fingerprint. The physical
        # graph records installed collector and cooling connections, and mounts.
        for host in sort!(unique([p["region"] for p in installation["target_patches"]]))
            push!(features,"installed_target:"*host)
        end
        for passage in get(installation,"coolant_passages",[])
            push!(features,"installed_coolant:"*passage["host_region"]*":"*passage["material"])
        end
        winding=get(installation,"winding",Dict())
        for _ in get(winding,"anchor_stations",[])
            push!(features,"installed_winding_mount:"*get(winding,"support_elastic_material",""))
        end
    end
    sort!(features)
    counts=Dict{String,Int}()
    for f in features
        counts[f]=get(counts,f,0)+1
    end
    (;fingerprint=concept_digest(features),counts)
end

function plasma_structure(concept)
    cfg=concept.config
    g,t=cfg["geometry"],cfg["transport"]
    edges=concept.geometry.edges
    core=t["bulk"]=="gas_dynamic" ? 0 : count(<=(get(g,"closed_radius_m",last(edges))),edges[2:end])
    topology=concept_topology(g,t)
    partition=(closed_shells=core,open_shells=length(edges)-1-core)
    windings=haskey(g,"curve_coils") ? canonical_winding.(shell_curve_coils(g)) : []
    winding_fingerprint=winding_geometry_identity(windings)
    pack_radius=get(get(g,"magnet_engineering",Dict()),"winding_pack_radius_m",nothing)
    if pack_radius!==nothing && any(w->w.radius_m!=pack_radius,windings)
        winding_fingerprint=concept_digest((winding_fingerprint,Float64(pack_radius)))
    end
    winding_features=sort!([winding_topology(w,g["metric"]) for w in windings])
    coil_family=isempty(windings) ? ["prescribed_vacuum_field"] : sort!(first.(winding_features))
    sem=concept.data["semantic"]
    task=sem["physical_task"]
    observation_only=Set("semantic_parameter_"*IR._sem_safe_id(split(o["source"],':';limit=2)[2])
        for o in values(get(task,"physical_observations",Dict())) if get(o,"card_observation_only",false) &&
            startswith(o["source"],"parameter:"))
    features=concept_graph_features(concept.compilation.candidate;observation_only)
    modules=get(task,"mechanism_modules",[])
    for p in sem["conserved_processes"]
        boundary=get(p,"boundary_id","")
        types=sort!([(sign(term["coefficient"]),concept_dimension(term["unit"])) for term in p["contributions"]])
        push!(features,"mechanism:"*concept_digest((p["balance_kind"],types,
            get(task["boundary_categories"],boundary,""),get(task["boundary_uses"],boundary,""))))
    end
    # The number of numerical cells per region is evidence for replication.
    # A new separatrix or a wall-connected region changes the physical graph.
    physical_regions=(closed=core>0,open=core<length(edges)-1,
        distinct_wall_halo=get(g,"axial_exhaust_radius_m",last(edges))<last(edges))
    append!(features,["topology:"*repr(topology),"partition:"*repr(physical_regions),"coils:"*repr(coil_family)])
    append!(features,["winding:"*repr(branch) for branch in winding_features])
    if haskey(cfg,"fuel_mixture")
        append!(features,["fusion_channel:"*id for id in cfg["fuel_mixture"]["channels"]])
    end
    if !isempty(windings) && g["metric"]=="cylindrical"
        # Count coincident axial envelopes by multiplicity. Distinct envelopes
        # describe separate windings even when their coil packs share a label.
        envelopes=Dict{Tuple{Float64,Float64},Int}()
        for winding in windings
            envelope=extrema(last.(winding.path))
            envelopes[envelope]=get(envelopes,envelope,0)+1
        end
        push!(features,"axial_winding_multiplicity:"*repr(sort!(collect(values(envelopes)))))
    end
    (;fingerprint,counts)=physical_graph_identity!(features,cfg,modules)
    (;fingerprint,winding_fingerprint,counts,topology,partition,coil_family,
        niche=niche_key(cfg,coil_family;mechanisms=modules))
end

function concept_structural_distance(left,right)
    keys_union=union(keys(left),keys(right))
    overlap=sum(k->min(get(left,k,0),get(right,k,0)),keys_union;init=0)
    total=sum(k->max(get(left,k,0),get(right,k,0)),keys_union;init=0)
    total==0 ? 0.0 : 1-overlap/total
end

"""Minimum distance for sampling: normalize WL counts by their graph histogram mass."""
function concept_novelty_distance(left,right)
    function normalized(features)
        wl(k)=startswith(k,"operator:") || startswith(k,"incidence:")
        total=sum(v for (k,v) in features if wl(k);init=0)
        Dict(k=>(wl(k) ? v/total : Float64(v)) for (k,v) in features)
    end
    concept_structural_distance(normalized(left),normalized(right))
end

function concept_lineage(child,parents)
    isempty(parents) && return Dict("change"=>"seed","structure_added"=>0,"structure_removed"=>0)
    parent=first(parents)
    keys_union=union(keys(child.counts),keys(parent.counts))
    differences=[get(child.counts,k,0)-get(parent.counts,k,0) for k in keys_union]
    added=sum(x->max(0,x),differences;init=0)
    removed=sum(x->max(0,-x),differences;init=0)
    changed=[k for k in keys_union if get(child.counts,k,0)!=get(parent.counts,k,0)]
    has(prefix)=any(k->startswith(k,prefix),changed)
    level=any(has,("topology:","partition:","fusion_channel:","mechanism:")) ? "N3" :
        has("attached_mechanism:") ? "N2" :
        any(has,("installed_","coils:","winding:","axial_winding_")) ? "N1" :
        isempty(changed) ? "N0" : "unclassified"
    Dict("edit_level"=>level,"change"=>added+removed==0 ? "non_structural" : "structure_edit",
        "structure_added"=>added,"structure_removed"=>removed,
        "added_features"=>sort!([k for k in keys_union if get(child.counts,k,0)>get(parent.counts,k,0)]),
        "removed_features"=>sort!([k for k in keys_union if get(child.counts,k,0)<get(parent.counts,k,0)]),
        "parent_fingerprints"=>[p.fingerprint for p in parents])
end

function concept_margins(constraints)
    result=ConstraintMargin[]
    for (id,r) in constraints
        all(finite_concept_value,(get(r,"margin",nothing),get(r,"worst_value",nothing),get(r,"threshold",nothing))) || continue
        push!(result,ConstraintMargin(id,r["worst_value"],r["threshold"],r["margin"],r["unit"]))
    end
    result
end

function resize_installed_support(config)
    data=config["l5_verification"]
    # Historical winding-only requests are incomplete design inputs. Update
    # both dimensions, but never synthesize an installed hardware certificate.
    if !haskey(data,"design_basis") && issubset(keys(data),("winding",))
        child=deepcopy(config)
        g=child["geometry"]
        w=child["l5_verification"]["winding"]
        wire=get(g["magnet_engineering"],"winding_pack_radius_m",g["curve_coils"]["wire_radius_m"])
        requested=w["support_half_width_m"]
        isfinite(requested) && requested>0 || throw(ArgumentError("invalid winding support request"))
        width=max(wire,requested)*sqrt(1.2)
        profile=get(w,"support_profile","square")
        profile in ("square","circular") || throw(ArgumentError("unknown winding jacket profile"))
        section=(profile=="square" ? 4. : π)*width^2-π*wire^2
        0<section<=2width*g["radial_build"]["support_m"] ||
            throw(ArgumentError("proposed jacket exceeds radial support section"))
        w["support_half_width_m"]=width
        merge!(g["magnet_engineering"],Dict("support_span_m"=>2width,"support_section_m2"=>section))
        delete!(child,"hifi_observations")
        return child
    end
    ensure_l5_backend!()
    # The registered dispatcher exposes installation but not resizing.
    backend=Base.require(Base.identify_package("L5Full"))
    width=config["l5_verification"]["winding"]["support_half_width_m"]
    Base.invokelatest(backend.resize_axial_support,config,width*sqrt(1.2))
end

function rebuild_sol_installation(config,child)
    delete!(child,"hifi_observations")
    for key in ("l5_measured_DT_fusion_power_W","l5_measured_neutron_source_rate_s","l5_window_duration_s")
        delete!(get(child,"dt_fuel",Dict()),key)
    end
    haskey(config,"l5_verification") || return child
    data=config["l5_verification"]
    basis=get(data,"design_basis",Dict())
    get(basis,"schema","")=="axial_installed_engineering_v1" ||
        throw(ArgumentError("SOL edit requires a rebuildable axial installation"))
    ensure_l5_backend!()
    # Revalidate the actual installation, including any resized support. The
    # initial installer selects *new* hardware and may reset SOL controls.
    backend=Base.require(Base.identify_package("L5Full"))
    checked=Base.invokelatest(backend.resize_axial_support,config,data["winding"]["support_half_width_m"])
    for key in ("geometry","target","plant","l5_controls")
        get(checked,key,nothing)==get(child,key,nothing) ||
            throw(ArgumentError("SOL control proposal changed fixed hardware or limits: $key"))
    end
    proposed=child["l5_verification"]
    for key in union(keys(data),keys(proposed))
        key=="design_basis" && continue
        get(data,key,nothing)==get(proposed,key,nothing) ||
            throw(ArgumentError("SOL control proposal changed installed $key"))
    end
    # Keep every requested process and operating coordinate. Only the
    # auxiliary source derived from the declared RF load needs rebuilding.
    rebuilt=deepcopy(child)
    installed=rebuilt["l5_verification"]=checked["l5_verification"]
    if get(checked,"rf",nothing)!=get(child,"rf",nothing)
        get(installed,"auxiliary_heating_mode","")=="declared_power" ||
            throw(ArgumentError("RF edit needs a declared power source"))
        old=Base.invokelatest(backend.reference_auxiliary_heater,checked)
        installed["auxiliary_power_W"]==old.total_power_W && installed["auxiliary_ion_fraction"]==old.ion_fraction ||
            throw(ArgumentError("existing auxiliary power differs from the installed drive"))
        drive=Base.invokelatest(backend.reference_auxiliary_heater,child)
        installed["auxiliary_power_W"]=drive.total_power_W
        installed["auxiliary_ion_fraction"]=drive.ion_fraction
    end
    installed["design_basis"]["installation_sha256"]=axial_installation_digest(rebuilt)
    installed["design_basis"]["parent_fingerprint"]=review_subject_fingerprint(config)
    rebuilt
end

"""Propose an exhaust edit from a measured hot sheath. No constraint is evaluated here.

At fixed incoming power the two-zone sheath term is proportional to
A_parallel * drag * T_up * sqrt(T_target). The conductive part of the
temperature rise gives a scale for T_up as the target cools. Radiation,
core feedback and branch existence are resolved again in the actual trial.
"""
function sol_pressure_recovery(config,record)
    haskey(config,"l5_verification") && return nothing
    sol=config["sol_two_zone"];target=config["target"]
    haskey(sol,"vacuum_open_connection") && return nothing
    constraint=get(record["constraints"],"divertor_detachment_temperature",Dict())
    get(constraint,"status","")=="not_met" && get(constraint,"unit","")=="K" || return nothing
    ceiling=get(constraint,"threshold",nothing)
    density=get(sol,"neutral_density_m3",nothing)
    expansion=get(target,"flux_expansion",nothing)
    all(x->finite_concept_value(x) && x>0,(ceiling,density,expansion)) &&
        density<SOL_NEUTRAL_DENSITY_MAX_M3 && expansion>=1 || return nothing
    errors=get(sol,"target_temperature_relative_error",nothing)
    errors isa AbstractVector && length(errors)==2 && finite_concept_value(last(errors)) && last(errors)>=0 ||
        return nothing
    samples=get(record,"support",[])
    isempty(samples) && return nothing
    area=max(expansion,min(20.,2.2expansion))
    limit=ceiling/(1+last(errors))
    formal=get(record,"support_constraints",[])
    length(formal)==length(samples) || isempty(formal) || return nothing
    fraction=1.
    for (i,sample) in enumerate(samples)
        get(sample,"status","")=="computed" || return nothing
        observation=get(sample,"sol",Dict())
        hot,upstream,drag=(get(observation,k,nothing) for k in
            ("target_temperature_K","upstream_temperature_K","neutral_drag"))
        all(finite_concept_value,(hot,upstream,drag)) && 0<hot<upstream && 0<drag<1 || return nothing
        # The accepted constraint may use a separate sheath closure. Keep
        # paired pressures and temperatures on the same support index.
        measured=hot
        if !isempty(formal)
            metric=get(formal[i],"divertor_detachment_temperature",Dict())
            value=get(metric,"worst_value",nothing)
            get(metric,"unit","")=="K" && get(metric,"threshold",nothing)==ceiling &&
                finite_concept_value(value) && value>=0 || return nothing
            measured=max(hot,value)
        end
        measured>limit || continue
        rise_scale=(1-(hot/upstream)^3.5)^(1/3.5)
        desired=drag*sqrt(measured/limit)*expansion/(area*rise_scale)
        desired>drag || continue
        # Invert drag = 1/(1+n*sigma*L). An unreachable pressure is not
        # implemented by deleting the neutral population.
        desired<1 || return nothing
        fraction=min(fraction,(1/desired-1)/(1/drag-1))
    end
    0<density*fraction<density || return nothing
    child=deepcopy(config)
    child["sol_two_zone"]["neutral_density_m3"]=density*fraction
    child["target"]["flux_expansion"]=area
    rebuild_sol_installation(config,child)
end

# Two unresolved upper envelopes can justify a single hardware trial.
# The winding area controls copper current density, while the support
# must also grow to carry the force. Never rewrite ratings or a fixed
# winding path. The coupled solve must recompute field, stress and quench.
function coupled_winding_repair(config,record)
    g=config["geometry"]
    haskey(config,"l5_verification") && return nothing
    haskey(g,"magnet_engineering") && haskey(g,"radial_build") && haskey(g,"curve_coils") &&
        !haskey(g["curve_coils"],"paths_m") || return nothing
    :winding_section in concept_coordinates(config) || return nothing
    function excess(id)
        r=get(record["constraints"],id,Dict())
        cut=get(r,"threshold",nothing);lo=get(r,"margin_lower",nothing)
        get(r,"status","") in ("not_met","unknown") && get(r,"comparison","")=="<=" &&
            finite_concept_value(cut) && cut>0 && finite_concept_value(lo) && lo<0 || return nothing
        -lo/cut
    end
    q=excess("magnet_quench_protection")
    (q===nothing || excess("magnet_structural_stress")===nothing) && return nothing
    proposed=reinforce_winding_support(config)
    child=step_concept_coordinate(proposed,:winding_section,min(0.20,log1p(q));preserve_engineering_limits=true)
    # Discard all evidence tied to the old physical input.
    rebuild_sol_installation(config,child)
end

function reinforce_winding_support(config)
    haskey(config,"l5_verification") && return resize_installed_support(config)
    child=deepcopy(config)
    design=child["geometry"]["magnet_engineering"]
    design["support_section_m2"]*=1.2
    child["geometry"]["radial_build"]["support_m"]*=1.2
    keep_concept_winding_clear!(child["geometry"])
    child
end

"""Propose physical repairs from Stage 4 failure records and Stage 5.5 gap contracts."""
function gap_guided_concept(config,record;excluded_operations=())
    g=config["geometry"]
    constraints=record["constraints"]
    gaps=record["constraint_model_gaps"]
    failures=Set(get(r,"constraint","") for r in record["failure_reasons"])
    margins=concept_margins(constraints)
    observed=sort!(margins;by=m->(m.margin/max(abs(m.value),abs(m.threshold),eps()),m.name))
    ids=unique([m.name for m in observed if m.margin<=0 || m.name in failures || haskey(gaps,m.name)])
    if "no_normal_magnetic_equilibrium" in record["hard_reasons"] && !haskey(g,"curve_coils")
        return ("restore_normal_support",mutate_concept_coils(config;count=10,clearance_fraction=0.5))
    end
    for id in ids
        # A missing enclosure cannot identify a direction for a hardware edit.
        r=constraints[id]
        get(r,"status","")=="unknown" && !finite_concept_value(get(r,"margin_lower",nothing)) && continue
        if id in ("divertor_detachment_temperature","partially_detached_target_load","divertor_peak_heat_flux") &&
                haskey(config,"sol_two_zone") && haskey(config,"target") &&
                !("improve_sol_detachment" in excluded_operations)
            recovery=sol_pressure_recovery(config,record)
            recovery===nothing || return ("improve_sol_detachment",recovery)
            child=deepcopy(config)
            sol=child["sol_two_zone"]
            target=child["target"]
            original=(sol["impurity_fraction"],sol["neutral_density_m3"],target["flux_expansion"])
            charge=sol["mean_charge"]*sol["core_penetration"]
            limit=min(0.20,charge>0 ? 0.12/charge : 0.20)
            sol["impurity_fraction"]=max(original[1],min(limit,max(0.01,2original[1])))
            # Installed normal-incidence cap tiles have a fixed footprint and
            # no external flux expander. Propose impurity control alone here.
            if !haskey(sol,"vacuum_open_connection") && !haskey(config,"l5_verification")
                target["flux_expansion"]=max(original[3],min(20.0,2.2original[3]))
                # The momentum sink alone reduces sheath pressure. Grow
                # the available area faster than the neutral drag penalty.
                gain=target["flux_expansion"]/original[3]
                neutral_factor=min(1.4,sqrt(gain))
                sol["neutral_density_m3"]=max(original[2],min(SOL_NEUTRAL_DENSITY_MAX_M3,neutral_factor*original[2]))
            end
            original!=(sol["impurity_fraction"],sol["neutral_density_m3"],target["flux_expansion"]) &&
                return ("improve_sol_detachment",rebuild_sol_installation(config,child))
        elseif id in ("greenwald_density","troyon_beta_n","ballooning_s_alpha","kruskal_shafranov_q95") &&
                haskey(g,"toroidal_equilibrium")
            coordinate=id=="kruskal_shafranov_q95" ? :plasma_current : id=="ballooning_s_alpha" ? :field : :fuel
            coordinate in concept_coordinates(config) || continue
            step=coordinate==:field ? 0.14 : -0.14
            return ("adjust_mhd_operating_point",step_concept_coordinate(config,coordinate,step))
        elseif id=="field_ripple_island_screen" && :winding_clearance in concept_coordinates(config)
            winding=g["curve_coils"]
            count=winding["count"]+2
            inner=get(winding,"center_radius_m",g["major_radius_m"])-g["radius_m"]-winding["clearance_m"]
            if winding["wire_radius_m"]<inner*sinpi(1/count)
                child=deepcopy(config)
                coils=child["geometry"]["curve_coils"]
                ratio=count/coils["count"]
                coils["count"]=count
                coils["current_A"]/=ratio
                for pf in get(coils,"poloidal_field_coils",[])
                    pf["relative_current"]*=ratio
                end
                return ("increase_winding_count",clear_vacuum_sol_connection!(child))
            end
            return ("increase_winding_standoff",step_concept_coordinate(config,:winding_clearance,0.12))
        elseif id=="tritium_breeding_ratio" && :blanket_thickness in concept_coordinates(config)
            return ("thicken_breeding_blanket",step_concept_coordinate(config,:blanket_thickness,0.16))
        elseif id in ("magnet_nuclear_heating","coil_fast_neutron_fluence") && :shield_thickness in concept_coordinates(config)
            return ("thicken_neutron_shield",step_concept_coordinate(config,:shield_thickness,0.20))
        elseif id in ("magnet_support_von_mises_Pa","magnet_winding_elastic_strain") &&
                constraints[id]["status"]=="not_met" && haskey(g,"curve_coils")
            winding=get(get(config,"l5_verification",Dict()),"winding",Dict())
            if haskey(winding,"support_half_width_m") && !("enlarge_l5_winding_support" in excluded_operations)
                return ("enlarge_l5_winding_support",resize_installed_support(config))
            end
            if !("reduce_winding_current" in excluded_operations)
                return ("reduce_winding_current",step_concept_coordinate(config,:field,-0.14))
            end
        elseif id=="magnet_structural_stress" && haskey(g,"magnet_engineering")
            return ("reinforce_winding_support",reinforce_winding_support(config))
        elseif id in ("magnet_critical_surface","magnet_quench_protection") && :winding_section in concept_coordinates(config)
            return ("enlarge_winding_section",step_concept_coordinate(config,:winding_section,0.20))
        elseif id in ("partially_detached_target_load","divertor_peak_heat_flux") && haskey(config,"target")
            child=deepcopy(config)
            r=constraints[id]
            current=get(config["target"],"flux_expansion",1.0)
            ratio=max(r["worst_value"]/r["threshold"],1.0)
            expansion=min(20.0,current*max(1.15,1.2ratio))
            if expansion>current
                child["target"]["flux_expansion"]=expansion
                return ("expand_exhaust_footprint",rebuild_sol_installation(config,child))
            end
        elseif id in ("neutron_wall_load","helium_ash_dilution") && constraints[id]["status"]=="not_met"
            # Reduce the fuel throughput per volume while keeping both ratings
            # and the physical exhaust closure fixed.
            coordinate=concept_parallel_bulk(g,config["transport"])=="gas_dynamic" ? :open_fuel : :fuel
            coordinate in concept_coordinates(config) || continue
            return ("reduce_fusion_power_density",step_concept_coordinate(config,coordinate,-0.15))
        elseif id=="mirror_interchange" && !haskey(g,"curve_coils")
            return ("reshape_mirror_field",mutate_concept_coils(config;stations=2,spacing_fraction=0.35))
        elseif id=="mirror_interchange" && !haskey(config,"radial_shear")
            r=g["radius_m"]
            return ("add_shear_layer",mutate_concept_mechanism(config,:shear,Dict(
                "shear_width_m"=>0.15r,"electric_field_V_m"=>2e3,
                "curvature_radius_m"=>g["length_m"],"pressure_length_m"=>r)))
        elseif id=="mirror_interchange" && !haskey(g["curve_coils"],"paths_m")
            child=deepcopy(config)
            coil=child["geometry"]["curve_coils"]
            spacing=get(coil,"spacing_fraction",0.4)
            # Moving the mirror packs inward lengthens the curved expansion
            # region at fixed collector position. The new throat and margin
            # are recomputed from the changed vacuum lines.
            if spacing>0.24
                coil["spacing_fraction"]=0.86spacing
                return ("extend_mirror_expansion_region",child)
            end
        elseif id in ("frc_tilt","frc_kinetic_tilt") && haskey(config,"reversal_screen") &&
                get(constraints[id],"unit","")=="1"
            child=deepcopy(config)
            factor=clamp(1.15constraints[id]["worst_value"]/constraints[id]["threshold"],1.15,1.5)
            child["geometry"]["length_m"]*=factor
            child["reversal_screen"]["separatrix_length_m"]*=factor
            for key in ("particles_per_species_s","open_particles_per_species_s")
                child["dt_fuel"][key]*=factor
            end
            return ("elongate_reversed_core",child)
        end
    end
    nothing
end

const CONCEPT_ENGINEERING_SCREENS=("magnet_critical_surface","magnet_structural_stress","magnet_quench_protection",
    "magnet_nuclear_heating","coil_fast_neutron_fluence","divertor_detachment_temperature",
    "tritium_breeding_ratio","neutron_wall_load")
const CONCEPT_3D_SCREENS=("ballooning_s_alpha","field_ripple_island_screen")
const CONCEPT_INDUCTIVE_SCREENS=("greenwald_density","troyon_beta_n","kruskal_shafranov_q95","vertical_elongation_stability")

function concept_engineering_screens(g;has_neutron_source=true,has_tritium_cycle=true,current_free_transport=false)
    screens=filter(CONCEPT_ENGINEERING_SCREENS) do id
        id=="tritium_breeding_ratio" && return has_tritium_cycle
        id in ("magnet_nuclear_heating","coil_fast_neutron_fluence","neutron_wall_load") && return has_neutron_source
        true
    end
    g["metric"]!="toroidal" && return screens
    toroidal=(screens...,CONCEPT_3D_SCREENS...)
    get(g,"plasma_current_A",0)>0 && return (toroidal...,CONCEPT_INDUCTIVE_SCREENS...)
    current_free_transport ? (toroidal...,"sudo_density_limit","mercier_local_interchange") : toroidal
end

function concept_candidate_engineering_screens(config)
    has_tritium_cycle=haskey(config,"dt_fuel")
    has_neutron_source=has_tritium_cycle || shell_mixture_has_neutrons(shell_fuel_mixture(config["fuel_mixture"]))
    concept_engineering_screens(config["geometry"];has_neutron_source,has_tritium_cycle,
        current_free_transport=haskey(config,"current_free_transport"))
end

function concept_burn_window(temperatures,closed_shells)
    ions=temperatures["ion_keV"]
    any(t->8<=t<=25,closed_shells>0 ? view(ions,1:closed_shells) : ions)
end

function concept_net_gain(bucket,constraint_gaps,process_model_gaps,gains;capabilities=nothing,hifi_review=nothing)
    scope=bucket=="A" && isempty(constraint_gaps) && isempty(process_model_gaps) &&
        all(x->finite_concept_value(x) && x>0,(gains["Q_eng_lower"],gains["E_net_adj"]))
    verified=compute_verified_net_gain(scope,capabilities,hifi_review)
    Dict("model_scope_net_gain"=>scope,"full_physics_verified_net_gain"=>verified,"verified_net_gain"=>verified)
end

function select_concept_gaps(gaps,constraints)
    chosen=Dict{String,Any}()
    for (id,row) in constraints
        row["status"] in ("not_met","unknown","outside_applicability") || continue
        if !isempty(get(row,"card_digest",""))
            chosen[id]=Dict("missing_physics"=>row["unquantified"],"source"=>row["threshold_basis"],
                "required_validation"=>"Independently resolve the remaining model-form effects at the actual geometry and operating point",
                "card_id"=>row["model"],"card_digest"=>row["card_digest"],"card_priority"=>row["card_priority"],
                "verification_tier"=>row["verification_tier"])
            if get(get(gaps,id,Dict()),"requires_higher_fidelity_card",false)===true
                chosen[id]["requires_higher_fidelity_card"]=true
            end
        elseif haskey(gaps,id)
            chosen[id]=deepcopy(gaps[id])
        else
            chosen[id]=Dict("missing_physics"=>get(row,"reason","Unresolved limit or observation"),
                "required_validation"=>get(row,"validation","Independent validation of observed power, geometry and local boundary model"),
                "source"=>get(row,"threshold_basis",get(row,"source",id)))
        end
    end
    chosen
end

function assess_plasma_concept(concept,task::ConceptTask;novelty=0.0,time_limit_s=Inf,jacobian_workers=1,
        record_starts=false,replay_source=nothing)
    context=get(concept,:registry_context,current_registry_context())
    with_registry_context(context) do
        evaluate_plasma_concept(concept,task;novelty,time_limit_s,jacobian_workers,record_starts,replay_source)
    end
end

# Preserve exactly the report inputs read by the shared evaluator. Constraint
# observations live separately from the finite-support physical constraints.
function concept_review_report(report)
    fields=("failure_reasons","physical_constraint_status","model_applicability_status",
        "capabilities","process_model_gaps")
    energy=("operating_regime","conservation_admission","Q_sci","Q_sci_lower",
        "E_net_adj","Q_eng_lower","Q_eng","fusion_q")
    data=Dict{String,Any}(k=>report[k] for k in fields if haskey(report,k))
    data["system_energy"]=filter(p->first(p) in energy,report["system_energy"])
    data
end

function concept_review_support(s,report,constraints)
    (;status=s["status"],solved_point=s["solved_point"],report=merge(report,Dict("physical_constraints"=>constraints)),
        magnetic=s["magnetic"],residual=s["relative_conservation_defect"],balance=s["conservation"],
        temperatures=s["temperatures"],alpha_W=s["alpha_deposited_W"],transport=s["transport"],
        metered=s["metered"],equilibrium=s["equilibrium_inputs"],sol=s["sol"],
        solver_start=get(s,"solver_start",nothing),replayed_start=s["used_previous_support_start"],
        steady_residual=s["steady_scaled_residual"],step_count=s["step_count"],step_attempts=s["step_attempts"],
        cold_status=s["cold_status"],nominal_start=s["nominal_start"],nominal_retry=s["nominal_retry"],
        warm_steps=s["warm_steps"],warm_attempts=s["warm_attempts"])
end

# Legacy density slices only support the exact one-dimensional curve.
# The explicit density grid is evaluated by the kernel, but its physical
# and interpolation errors still require independent qualification.
function sol_cooling_support_gap(model,observations;seed_increment=0.0)
    knots=model["table_temperature_K"]
    err=model["target_temperature_relative_error"]
    grid=get(model,"table_electron_densities_m3",nothing)
    slices=get(model,"table_density_slices",Any[])
    densities=Float64[]
    if slices isa AbstractVector
        for row in slices
            row isa AbstractDict || continue
            n=get(row,"electron_density_m3",nothing)
            card_number(n) && n>0 && get(row,"temperature_K",nothing)==knots &&
                get(row,"line_coefficients_W_m3",nothing)==model["table_line_coefficients_W_m3"] &&
                push!(densities,n)
        end
    end
    single=get(model,"table_electron_density_m3",nothing)
    card_number(single) && single>0 && push!(densities,single)
    hydrogen=get(model,"low_temperature_hydrogen",nothing)
    bad=Dict{String,Any}[]
    for (i,s) in enumerate(observations)
        power=get(s,"exhaust_power_W",nothing)
        card_number(power) && iszero(power) && continue
        T=get(s,"target_temperature_K",nothing)
        n=get(s,"target_density_m3",nothing)
        if !all(card_number,(T,n,power)) || min(T,n,power)<=0
            push!(bad,Dict("index"=>i,"issue"=>"missing positive SOL state"))
            continue
        end
        low,high=T.*(1 .+ err)
        issues=String[]
        first(knots)<=low<=T<=high<=last(knots) || push!(issues,"temperature envelope outside line table")
        # A zero *applied* abundance leaves no density-dependent line
        # power to qualify. Never infer absence from a tiny emitted power
        # or a missing density. Keep the temperature and H checks below.
        if grid===nothing && iszero(seed_increment) && get(model,"impurity_fraction",nothing)===0.0 &&
                get(s,"radiated_fraction",nothing)===0.0 && hydrogen===nothing
            nothing
        elseif grid===nothing
            n in densities || push!(issues,isempty(densities) ? "unidentified density slice" : "density outside applied slices")
        else
            first(grid)<=n<=last(grid) || push!(issues,"target density outside line table")
            push!(issues,"density-dependent emissivity and interpolation uncertainty lack independent validation")
        end
        if hydrogen!==nothing
            hydrogen["Tmin_K"]<=low<=high<=hydrogen["Tmax_K"] &&
                hydrogen["nmin_m3"]<=n<=hydrogen["nmax_m3"] ||
                push!(issues,"hydrogen response outside declared domain")
        end
        isempty(issues) || push!(bad,Dict("index"=>i,"issue"=>join(issues,", "),
            "temperature_range_K"=>[low,high],"target_density_m3"=>n))
    end
    grid!==nothing && isempty(bad) && push!(bad,Dict("issue"=>"core density-dependent emissivity lacks independent validation"))
    isempty(bad) && return nothing
    Dict{String,Any}("source"=>model["source"],"observations"=>bad,
        "missing_physics"=>"Target cooling response not covered at the measured density and temperature envelope",
        "required_validation"=>grid===nothing ?
            "Match the applied line curve to supported density slices and cover the temperature interval" :
            "Validate core and target line power and interpolation errors over the sampled temperature and density range")
end

function evaluate_plasma_concept(concept,task::ConceptTask;novelty,time_limit_s,jacobian_workers=1,
        record_starts=false,replay_source=nothing,review_supports=nothing)
    started=time_ns()
    function check_deadline()
        (time_ns()-started)/1e9<time_limit_s || throw(ConceptDeadlineExceeded())
    end
    concept.config==concept_config(concept.config,task) ||
        throw(ArgumentError("compiled concept belongs to a different physical task"))
    applied_review=get(concept,:authenticated_hifi_review,nothing)
    if applied_review!==nothing && applied_review.task_sha256!==nothing
        applied_review.task_sha256==concept_task_digest(task,concept.config) ||
            card_fail("hifi_scope","the assessment uses a different mainline comparison task")
    end
    factors=concept_support_factors(concept.compilation)
    sampling_mode=concept_sampling_mode(factors;samples=task.joint_support_samples)
    plan=joint_concept_support_plan(task.radial_support,factors;samples=task.joint_support_samples)
    attempt_budget=concept_attempt_plan(concept,task,plan,factors)
    supports=review_supports===nothing ?
        concept_support(concept,task,plan;check_deadline,attempt_budget,factors,jacobian_workers,record_starts,replay_source) :
        review_supports
    if review_supports!==nothing
        length(factors)>3 && append_signed_concept_corners!(plan,task.radial_support,factors,
            supports[1:length(plan)],task.joint_support_samples)
        length(plan)==length(supports) && all(i->supports[i].status=="computed" &&
            supports[i].solved_point==Dict("index"=>i,"radial"=>plan[i].radial,
                "error_sample"=>plan[i].error_sample,"task_sha256"=>concept_task_digest(task,concept.config)),
            eachindex(plan)) || throw(ArgumentError("reviewed solutions do not match the compiled support"))
    end
    validation=shear_transport_validation(concept,task,plan,supports)
    covered=validation!==nothing && validation["status"]=="independently_enclosed" ? SHEAR_PROCESS_CATEGORY : nothing
    reasons=unique(vcat([concept_hard_reasons(s,covered) for s in supports]...))
    computed=filter(s->s.status=="computed",supports)
    all_computed=length(computed)==length(plan)
    process_errors=merge(concept_process_errors(concept.compilation),module_support_errors(concept.compilation))
    nominal=first(supports)
    constraints=Dict{String,Any}()
    nominal_constraints=Dict{String,Any}()
    support_constraints=[s.status=="computed" ? s.report["physical_constraints"] : Dict{String,Any}() for s in supports]
    gains=Dict{String,Any}(id=>"unknown" for id in ("Q_sci","Q_sci_lower","Q_eng","Q_eng_lower","E_net_adj"))
    failures=Dict{String,Any}[]
    gap_contract=get(concept.config["case"],"constraint_model_gaps",Dict())
    uncertain_width="unknown"
    if nominal.status=="computed"
        report=nominal.report
        energy=report["system_energy"]
        nominal_constraints=report["physical_constraints"]
        constraints=nominal_constraints
        gains["Q_sci"]=get(energy,"Q_sci","unknown")
        gains["E_net_adj_nominal"]=get(energy,"E_net_adj","unknown")
        gains["E_net_adj"]=gains["E_net_adj_nominal"]
        gains["Q_sci_threshold_margin"]=get(get(energy,"fusion_q",Dict()),"threshold_margin","unknown")
        gains["Q_eng"]=get(energy["Q_eng"],"value","unknown")
        if all_computed
            constraints=Accounting.finite_support_constraints([s.report["physical_constraints"] for s in supports];
                scope="Finite support ($sampling_mode) with Stage 4 observation enclosures. No continuous joint enclosure is inferred.")
            net=[get(s.report["system_energy"],"E_net_adj","unknown") for s in supports]
            gains["E_net_adj"]=all(finite_concept_value,net) ? minimum(net) : "unknown"
            widths=Float64[]
            for metric in ("Q_sci","Q_eng")
                energy_rows=[s.report["system_energy"] for s in supports]
                lows=[get(e,metric*"_lower","unknown") for e in energy_rows]
                highs=[get(get(e,metric=="Q_sci" ? "fusion_q" : metric,Dict()),"upper","unknown") for e in energy_rows]
                if all(finite_concept_value,lows) && all(finite_concept_value,highs)
                    gains[metric*"_lower"]=minimum(lows)
                    gains[metric*"_upper"]=maximum(highs)
                    push!(widths,(maximum(highs)-minimum(lows))/max(1,abs(gains[metric])))
                end
            end
            length(widths)==2 && (uncertain_width=maximum(widths))
        end
        for s in computed
            append!(failures,s.report["failure_reasons"])
        end
    end
    unique!(failures)
    observations=get(concept.config,"hifi_observations",Dict())
    engineering=get(observations,"engineering_bounds",nothing)
    if engineering!==nothing
        constraints=merge(constraints,hifi_engineering_constraints(
            engineering["bounds"],engineering["model_error"],engineering["attachment"];
            allow_reference=!haskey(concept.config,"l5_verification")))
    end
    orbit=get(observations,"alpha_orbit_confinement",nothing)
    orbit_evidence=get(observations,"alpha_orbit_provenance",nothing)
    if orbit!==nothing && orbit_evidence!==nothing
        constraints=merge(constraints,hifi_alpha_orbit_constraints(orbit,orbit_evidence["model_error"],orbit_evidence["attachment"]))
    end
    gaps=select_concept_gaps(gap_contract,constraints)
    if task.require_engineering_bounds && all_computed
        for id in concept_candidate_engineering_screens(concept.config)
            represented=all(c->haskey(c,id) && finite_concept_value(get(c[id],"worst_value",nothing)),support_constraints)
            represented || push!(reasons,"engineering_screen_unresolved:"*id)
        end
    end
    shells=count(<(get(concept.config["geometry"],"closed_radius_m",last(concept.geometry.edges))),concept.geometry.centers)
    burn=all_computed && all(s->concept_burn_window(s.temperatures,shells),computed)
    gain=gains["Q_sci_lower"]
    burn_eligible=burn && finite_concept_value(gain) && gain>=0.01
    bucket=concept_bucket(reasons,constraints,gains,novelty)
    task.require_engineering_bounds && !burn_eligible && bucket in ("A","B") && (bucket="outside_frontiers")
    bounds=Float64[]
    for r in values(constraints)
        margin=get(r,"margin_lower",nothing)
        span=get(r,"support_margin_span",nothing)
        # A resolved violation stays adverse in the search even when its
        # model-form enclosure is missing. Keep the reported enclosure unknown.
        if !finite_concept_value(margin) && r["status"]=="not_met" && span isa AbstractVector
            margin=minimum(span)
        end
        value,threshold=get(r,"worst_value",nothing),get(r,"threshold",nothing)
        all(finite_concept_value,(margin,value,threshold)) || continue
        push!(bounds,margin/max(abs(value),abs(threshold),eps()))
    end
    worst_margin=isempty(bounds) ? "unknown" : minimum(bounds)
    modules=get(concept.compilation.model.physical_task,"mechanism_modules",[])
    model_gaps=union(concept.config["case"]["model_gaps"],[m["uncertainty"]["unquantified"] for m in modules])
    g=concept.config["geometry"]
    if haskey(g,"toroidal_equilibrium")
        push!(model_gaps,"Independent free-boundary equilibrium and non-linear MHD with the actual pressure, current and winding profiles.")
    end
    if haskey(concept.config,"sol_two_zone")
        push!(model_gaps,"Multi-species divertor transport with dynamic neutrals, recycling, sputtering and core impurity penetration.")
    end
    if haskey(g,"neutron_transport")
        push!(model_gaps,"3D multienergy neutron and gamma scattering, activation, spectrum changes and local shielding of penetrations.")
    end
    if haskey(g,"magnet_engineering")
        push!(model_gaps,"Winding strain and angle-resolved Jc, support stress concentrations and transient normal-zone propagation.")
    end
    process_model_gaps=Dict{String,Any}()
    for s in computed
        merge!(process_model_gaps,unresolved_concept_process_gaps(s.report,covered))
    end
    if haskey(concept.config,"sol_two_zone") && !isempty(computed)
        shield=get(shell_module_bindings(concept.config),"seeded_sol_exhaust",nothing)
        increment=shield===nothing ? 0.0 : shield.values["seed_increment"]
        cooling_gap=sol_cooling_support_gap(concept.config["sol_two_zone"],[s.sol for s in computed];seed_increment=increment)
        cooling_gap===nothing || (process_model_gaps["sol_cooling_domain"]=cooling_gap)
    end
    all_corners=sampling_mode in ("full_corners","full_corners_and_latin_hypercube")
    if !all_corners
        process_model_gaps["joint_support"]=Dict("missing_physics"=>"Unresolved higher-order joint extrema",
            "required_validation"=>"Enclose the missing interactions or solve the complete corner set for the declared support",
            "source"=>sampling_mode)
    end
    hifi_review=authenticated_hifi_evidence(applied_review)
    assessment=merge(Dict{String,Any}("bucket"=>bucket,"hard_reasons"=>reasons,"constraints"=>constraints,
        "nominal_constraints"=>nominal_constraints,"failure_reasons"=>failures,"constraint_model_gaps"=>gaps,
        "burn_eligible"=>burn_eligible,
        "support_constraints"=>support_constraints,"declared_constraint_model_gaps"=>gap_contract,
        "gains"=>gains,"uncertainty_width"=>uncertain_width,
        "joint_support_evidence"=>Dict("factor_count"=>length(factors),"evaluated"=>length(computed),
            "requested"=>length(plan),"all_computed"=>all_computed,"all_sign_corners"=>all_computed && all_corners,
            "scope"=>"finite support extrema and per-observation bounds","continuous_coverage"=>"not_established"),
        "worst_normalized_margin"=>worst_margin,"novelty"=>novelty,
        "task"=>collect(string.(concept_task_key(task,concept.config))),
        "model_gaps"=>model_gaps,"mechanism_modules"=>modules,"sampling_mode"=>sampling_mode,"support_plan"=>[Dict("sampling_mode"=>sampling_mode,
            "radial"=>p.radial,"error_sample"=>p.error_sample,
            "status"=>i<=length(supports) ? supports[i].status : "unevaluated_after_failure") for (i,p) in enumerate(plan)],
        "sampled_process_errors"=>sort!(collect(keys(merge(concept_process_errors(concept.compilation;sampled_only=true),
            module_support_errors(concept.compilation))))),
        "process_card_uncertainty"=>process_errors,"process_model_gaps"=>process_model_gaps,
        "capabilities"=>(nominal.status=="computed" ? nominal.report["capabilities"] : Dict{String,Any}()),
        "support"=>[s.status=="computed" ? Dict("status"=>s.status,"solved_point"=>s.solved_point,"relative_conservation_defect"=>s.residual,
            "operating_regime"=>s.report["system_energy"]["operating_regime"],"magnetic"=>s.magnetic,
            "step_count"=>s.step_count,"step_attempts"=>s.step_attempts,"temperatures"=>s.temperatures,
            "cold_status"=>s.cold_status,"nominal_start"=>s.nominal_start,"nominal_retry"=>s.nominal_retry,
            "warm_steps"=>s.warm_steps,"warm_attempts"=>s.warm_attempts,
            "alpha_deposited_W"=>s.alpha_W,"transport"=>s.transport,"metered"=>s.metered,
            "equilibrium_inputs"=>s.equilibrium,"sol"=>s.sol,
            "gains"=>Dict(k=>get(s.report["system_energy"],k,"unknown") for k in ("Q_sci_lower","Q_eng_lower","E_net_adj")),
            "steady_scaled_residual"=>s.steady_residual,"conservation"=>Dict(string(k)=>v for (k,v) in pairs(s.balance))) :
            Dict(string(k)=>v for (k,v) in pairs(s))
            for s in supports]),concept_net_gain(bucket,gaps,process_model_gaps,gains;
                capabilities=nominal.status=="computed" ? nominal.report["capabilities"] : nothing,
                hifi_review))
    if review_supports!==nothing
        attempt_budget["used"]=0
        attempt_budget["reused"]=length(supports)
    end
    assessment["attempt_budget"]=attempt_budget
    validation===nothing || (assessment["shear_transport_validation"]=validation)
    hifi_review===nothing || (assessment["hifi_review"]=hifi_review)
    if applied_review!==nothing && !isempty(applied_review.period_limits)
        assessment["periodic_necessary_conditions"]=copy(applied_review.period_limits)
    end
    if haskey(concept.config,"hifi_observations")
        assessment["hifi_observations"]=deepcopy(concept.config["hifi_observations"])
    end
    if record_starts
        all_computed && (assessment["review_reports"]=[concept_review_report(s.report) for s in supports])
        for (entry,s) in zip(assessment["support"],supports)
            s.status=="computed" || continue
            s.solver_start===nothing || (entry["solver_start"]=s.solver_start)
            entry["used_previous_support_start"]=s.replayed_start
        end
    end
    assessment
end

# Diagnostic reconstruction is useful for old receipts, but only a caller
# with the task and compiled operators can establish the external contract.
function concept_recorded_axes(row)
    key=row["task"]
    length(key) in (11,12,13,14) && key[2]=="steady_or_closed_cycle" || throw(ArgumentError("invalid task key"))
    radial=key[5]
    startswith(radial,"(") && endswith(radial,")") || throw(ArgumentError("invalid radial support"))
    radii=Tuple(parse.(Float64,strip.(split(chop(radial;head=1,tail=1),',';keepempty=false))))
    !isempty(radii) && all(x->isfinite(x) && x>0,radii) || throw(ArgumentError("invalid radial support"))
    samples=length(key)>=13 ? parse(Int,key[13]) : 0
    length(key)<13 || key[12]=="latin_hypercube" && samples>0 || throw(ArgumentError("invalid sampling key"))
    radii,samples
end

function concept_recorded_factors(row)
    factors=Dict{String,Tuple{Float64,Float64}}()
    errors=row["process_card_uncertainty"]
    sampled=get(row,"sampled_process_errors",nothing)
    for (id,error) in errors
        if sampled!==nothing && !(id in sampled)
            get(error,"reuses_host_observation_band",false)===true || throw(ArgumentError("missing process factor"))
            continue
        elseif sampled===nothing && get(error,"reuses_host_observation_band",false)===true &&
                !any(p->haskey(p["error_sample"],error["factor"]),row["support_plan"])
            continue
        end
        name=error["factor"]
        bounds=(error["lower"],error["upper"])
        all(card_number,bounds) && first(bounds)<=last(bounds) && get!(factors,name,bounds)==bounds ||
            throw(ArgumentError("inconsistent sampled error bounds"))
    end
    factors
end

function concept_solution_matches(s,p,ev)
    all(k->get(s,k,nothing) isa AbstractDict,("temperatures","transport","equilibrium_inputs","gains")) &&
        get(s,"step_count",nothing) isa Integer && !(s["step_count"] isa Bool) && s["step_count"]>=0 || return false
    shear=get(s["transport"],"shear_evidence",Dict())
    get(shear,"status","")=="numerical_only" || return true
    observations=shear["observations"]
    length(observations)==s["step_count"]+1 || return false
    id=shear["card_id"]
    ev===nothing || get(ev["active_dependencies"],id,nothing)==shear["card_sha256"] || return false
    scale=1+get(p.error_sample,id,0.)
    all(observations) do obs
        a,b=obs["applied_m2_s"],obs["prediction_m2_s"]
        !isempty(a) && length(a)==length(b) && all(i->card_number(a[i]) && card_number(b[i]) &&
            isapprox(a[i],scale*b[i];rtol=64eps(Float64),atol=0),eachindex(a))
    end
end

function concept_solver_build()
    src=@__DIR__
    sources=filter(p->endswith(p,".jl"),readdir(src;join=true))
    append!(sources,[joinpath(dirname(src),p) for p in ("Project.toml","Manifest.toml","models/oracles/registry.toml")])
    discovery_contract_digest(Dict("julia"=>string(VERSION),"machine"=>Sys.MACHINE,
        "implementation"=>Dict(basename(p)=>card_sha(read(p)) for p in sources)))
end

function concept_compiled_support(compilation)
    discovery_contract_digest(Dict("physical_task"=>compilation.model.physical_task,
        "graph"=>sort!(concept_graph_features(compilation.candidate))))
end

function concept_support_binding(row)
    fields=("solver_build","compiled_support_sha256","effective_evidence","support","support_plan",
        "support_constraints","sampled_process_errors","joint_support_evidence","process_card_uncertainty")
    discovery_contract_digest(Dict(k=>row[k] for k in fields))
end

function concept_support_receipt_matches(row,task,config,compilation,require_bound)
    support=row["support"]
    listed=row["support_plan"]
    joint=row["joint_support_evidence"]
    support isa AbstractVector && listed isa AbstractVector && !isempty(support) &&
        length(support)==length(listed)==length(row["support_constraints"])==joint["requested"]==joint["evaluated"] &&
        joint["all_computed"]===true && all(q->q["status"]=="computed",support) || return false
    ev=get(row,"effective_evidence",nothing)
    if task===nothing
        radial,samples=concept_recorded_axes(row)
    else
        row["task"]==collect(string.(concept_task_key(task,config))) || return false
        radial,samples=task.radial_support,task.joint_support_samples
    end
    if ev!==nothing
        ev["task"]==concept_task_digest(row["task"]) &&
            ev["duration_s"]==parse(Float64,row["task"][3]) && ev["step_s"]==parse(Float64,row["task"][4]) || return false
    end
    if compilation===nothing
        factors=concept_recorded_factors(row)
    else
        errors=merge(concept_process_errors(compilation),module_support_errors(compilation))
        isequal(row["process_card_uncertainty"],errors) || return false
        sampled=sort!(collect(keys(merge(concept_process_errors(compilation;sampled_only=true),module_support_errors(compilation)))))
        get(row,"sampled_process_errors",sampled)==sampled || return false
        factors=concept_support_factors(compilation)
        if ev!==nothing
            ev["physical_input"]==hifi_physical_digest(config) || return false
            active=plasma_model_card_usage(compilation,row)
            loaded=loaded_model_cards()
            all(k->haskey(loaded,k),active) && Dict(k=>loaded[k] for k in active)==ev["active_dependencies"] || return false
        end
    end
    mode=concept_sampling_mode(factors;samples)
    mode==row["sampling_mode"] && length(factors)==joint["factor_count"] &&
        joint["all_sign_corners"]===(mode in ("full_corners","full_corners_and_latin_hypercube")) &&
        joint["continuous_coverage"]=="not_established" || return false
    samples<=length(support) || length(factors)<=3 || return false
    plan=joint_concept_support_plan(radial,factors;samples)
    length(plan)<=length(support) || return false
    if length(factors)>3
        pilot=[(;report=Dict("system_energy"=>support[i]["gains"],
            "physical_constraints"=>row["support_constraints"][i])) for i in eachindex(plan)]
        append_signed_concept_corners!(plan,radial,factors,pilot,samples)
    end
    length(plan)==length(support) || return false
    bound=haskey(row,"sampled_process_errors")
    if require_bound
        bound && compilation!==nothing && task!==nothing && config!==nothing && ev isa AbstractDict &&
            ev["active_dependencies_known"]===true && ev["evaluated_model_library"]==model_library_fingerprint() &&
            row["solver_build"]==concept_solver_build() &&
            row["compiled_support_sha256"]==concept_compiled_support(compilation) &&
            row["support_binding"]==concept_support_binding(row) &&
            haskey(row,"review_reports")==haskey(row,"review_binding") || return false
    end
    for (i,(p,s,q)) in enumerate(zip(plan,support,listed))
        q["status"]=="computed" && q["sampling_mode"]==mode &&
            card_number(q["radial"]) && q["radial"]==p.radial && all(card_number,values(q["error_sample"])) &&
            q["error_sample"]==p.error_sample && concept_solution_matches(s,p,ev) || return false
        if bound || haskey(s,"solved_point")
            s["solved_point"]==Dict("index"=>i,"radial"=>p.radial,"error_sample"=>p.error_sample,
                "task_sha256"=>concept_task_digest(row["task"])) || return false
        end
    end
    if haskey(row,"review_binding")
        fields=("support","support_plan","support_constraints","review_reports","effective_evidence")
        length(row["review_reports"])==length(plan) &&
            row["review_binding"]==discovery_contract_digest(Dict("solver"=>row["solver_build"],
                "inputs"=>Dict(k=>row[k] for k in fields))) || return false
    end
    true
end

function concept_dependency_support_complete(row;task=nothing,config=nothing,compilation=nothing,require_bound=false)
    try
        concept_support_receipt_matches(row,task,config,compilation,require_bound)
    catch err
        err isa Union{KeyError,ArgumentError,BoundsError,MethodError,TypeError,DimensionMismatch,OverflowError} || rethrow()
        false
    end
end

# Older compact comparison summaries contain no physical task or samples.
# They can compare dependency labels, but cannot authorize a solver replay.
function concept_comparison_support(row)
    if !haskey(row,"joint_support_evidence") && !haskey(row,"sampling_mode") &&
            length(get(row,"task",[]))<2 && !haskey(row,"process_card_uncertainty")
        s,p=get(row,"support",nothing),get(row,"support_plan",nothing)
        return s isa AbstractVector && p isa AbstractVector && !isempty(s) && length(s)==length(p) &&
            all(q->q isa AbstractDict && isequal(get(q,"status",nothing),"computed"),Iterators.flatten((s,p)))
    end
    concept_dependency_support_complete(row)
end

function concept_reassessment_comparable(left,right)
    a=get(left,"effective_evidence",Dict())
    b=get(right,"effective_evidence",Dict())
    # Attachments can replace a closure in the effective physical input.
    # A matching submitted design still identifies a reassessment.
    same(x,y,k)=get(x,k,nothing) isa AbstractString && !isempty(x[k]) && x[k]==get(y,k,nothing)
    same(a,b,"physical_input") || same(a,b,"input") ||
        same(get(left,"assessment_binding",Dict()),get(right,"assessment_binding",Dict()),"proposal_sha256") ||
        return true
    # Some archived failed trials claimed an empty known dependency set.
    # A full receipt takes precedence over that flag on reassessment.
    for row in (left,right)
        if haskey(row,"support") || haskey(row,"support_plan")
            concept_comparison_support(row) || return false
        end
    end
    all(e->get(e,"active_dependencies_known",false)===true,(a,b)) || return false
    all(k->haskey(a,k) && haskey(b,k) && a[k]==b[k],("active_dependencies","attachments","physical_input"))
end

"""Within-task non-dominance on lower gains, energy, margins and uncertainty."""
function compare_plasma_concepts(left,right)
    left["task"]==right["task"] || return "not_comparable"
    concept_reassessment_comparable(left,right) || return "not_comparable"
    for row in (left,right)
        get(get(row,"capabilities",Dict()),"stability_status","not_applicable") in ("computed","not_applicable") ||
            return "not_comparable"
    end
    function objectives(row)
        g=row["gains"]
        width=row["uncertainty_width"]
        (g["Q_sci_lower"],g["Q_eng_lower"],g["E_net_adj"],row["worst_normalized_margin"],
            finite_concept_value(width) ? -width : "unknown")
    end
    a,b=objectives(left),objectives(right)
    all(finite_concept_value,a) && all(finite_concept_value,b) || return "not_comparable"
    all(a.>=b) && any(a.>b) && return "dominates"
    all(a.<=b) && any(a.<b) && return "dominated"
    "nondominated"
end

function plasma_frontiers(records)
    fronts=Dict{String,Vector{Dict{String,Any}}}()
    for bucket in ("A","B")
        eligible=filter(r->r["bucket"]==bucket,records)
        fronts[bucket]=[r for r in eligible if !any(other->compare_plasma_concepts(other,r)=="dominates",eligible)]
    end
    fronts
end

"""Search-only repair parents with complete trajectories and bounded local violations."""
function near_feasible_plasma_concept(row;search_pool=false)
    get(row,"bucket","")=="outside_frontiers" && isempty(get(row,"hard_reasons",[])) || return false
    constraints=get(row,"constraints",Dict())
    gain=get(get(row,"gains",Dict()),"Q_sci_lower",nothing)
    samples=get(row,"support",[])
    !isempty(samples) && length(samples)==length(get(row,"support_plan",[])) &&
        all(s->s["status"]=="computed",samples) || return false
    search_pool && return finite_concept_value(get(row,"worst_normalized_margin",nothing)) ||
        (finite_concept_value(gain) && gain>=0.5)
    (get(row,"burn_eligible",false) || (finite_concept_value(gain) && gain>=1)) || return false

    # A different SOL branch can change target temperature discontinuously.
    # Its temperature gate remains strict and cannot make a row an elite by itself.
    detachment=false
    violations=0
    for (id,c) in constraints
        get(c,"required",true) && c["status"]=="not_met" || continue
        if id=="divertor_detachment_temperature"
            detachment=true
            continue
        end
        violations+=1
        margin=get(c,"margin_lower",nothing)
        if !finite_concept_value(margin)
            span=get(c,"support_margin_span",[])
            isempty(span) && return false
            margin=minimum(span)
        end
        threshold=get(c,"threshold",nothing)
        all(finite_concept_value,(margin,threshold)) || return false
        scale=iszero(threshold) && get(c,"unit","1")=="1" ? 1.0 : abs(threshold)
        limit=id=="partially_detached_target_load" ? 0.6 : 0.25
        margin>=-limit*scale || return false
    end
    0<violations<=3 && (!detachment || (finite_concept_value(gain) && gain>=1))
end

function update_niche_elites!(niches,row)
    key=get(row,"niche_key",nothing)
    key===nothing && return
    row["bucket"]=="hard_reject" && return
    pool=get!(niches,key,Dict{String,Any}[])
    any(other->compare_plasma_concepts(other,row)=="dominates",pool) && return
    filter!(other->compare_plasma_concepts(row,other)!="dominates",pool)
    push!(pool,row)
end

function plasma_niche_elites(records)
    niches=Dict{String,Vector{Dict{String,Any}}}()
    for row in records
        update_niche_elites!(niches,row)
    end
    niches
end
