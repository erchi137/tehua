const REFERENCE_ENVELOPE_PROVENANCE="parametric_reference_envelope_v2"

function reference_point_segment_distance2(p,a,b)
    N=Neutronics
    u=N.sub3(b,a); w=N.sub3(p,a); scale=N.dot3(u,u)
    offset=scale>0 ? N.sub3(w,N.mul3(u,clamp(N.dot3(w,u)/scale,0.,1.))) : w
    N.dot3(offset,offset)
end

function reference_segment_segment_distance2(a,b,p,q)
    N=Neutronics
    u=N.sub3(b,a); v=N.sub3(q,p); w=N.sub3(p,a)
    n=N.cross3(u,v); denom=N.dot3(n,n)
    nearest=min(reference_point_segment_distance2(a,p,q),reference_point_segment_distance2(b,p,q),
        reference_point_segment_distance2(p,a,b),reference_point_segment_distance2(q,a,b))
    if denom>0
        s=N.dot3(N.cross3(w,v),n)/denom
        t=N.dot3(N.cross3(w,u),n)/denom
        if 0<=s<=1 && 0<=t<=1
            nearest=min(nearest,N.dot3(w,n)^2/denom)
        end
    end
    nearest
end

function reference_segment_triangle_distance2(a,b,triangle)
    N=Neutronics
    p=triangle.a; q=N.add3(p,triangle.u); r=N.add3(p,triangle.v)
    normal=N.cross3(triangle.u,triangle.v)
    da=N.dot3(N.sub3(a,p),normal); db=N.dot3(N.sub3(b,p),normal)
    if da!=db && min(da,db)<=0<=max(da,db)
        intersection=N.add3(a,N.mul3(N.sub3(b,a),da/(da-db)))
        tolerance=64eps(maximum(abs,(p...,q...,r...,a...,b...,1.)))
        N.triangle_distance_squared(triangle,intersection)<=tolerance^2 && return 0.
    end
    min(N.triangle_distance_squared(triangle,a),N.triangle_distance_squared(triangle,b),
        reference_segment_segment_distance2(a,b,p,q),reference_segment_segment_distance2(a,b,q,r),
        reference_segment_segment_distance2(a,b,r,p))
end

function reference_capsule_clears_solid(segment,solid,radius)
    N=Neutronics
    a,b=segment.points
    limit=radius+64eps(maximum(abs,(a...,b...,radius,1.)))
    stack=[1]
    while !isempty(stack)
        node=solid.nodes[pop!(stack)]
        benchmark_k_support_aabb_gap(segment,node)>limit && continue
        if node.left==0
            for j in node.first:node.last
                tri=solid.triangles[solid.order[j]]
                benchmark_k_support_aabb_gap(segment,tri)>limit && continue
                reference_segment_triangle_distance2(a,b,tri)>limit^2 || return false
            end
        else
            push!(stack,node.left,node.right)
        end
    end
    !N.contains_point(solid,a)
end

function reference_centerline_segments(coil)
    points=Neutronics.point3.(eachcol(coil.vertices_m))
    map(eachindex(points)) do i
        a,b=points[i],points[mod1(i+1,length(points))]
        (;points=(a,b),lo=min.(a,b),hi=max.(a,b))
    end
end

function reference_winding_support_clears(assembly,g,coils,width;profile::Symbol,clearance_m::Float64=1e-4,
        pair_spacing_m=nothing)
    profile in (:square,:circular) || throw(ArgumentError("unsupported winding support profile"))
    !isempty(coils) && isfinite(width) && all(c->width>c.radius_m,coils) || return false
    circular=profile==:circular
    extent=circular ? width : sqrt(2)*width
    if all(c->extent-c.radius_m+clearance_m<assembly.mainline_radial_build.clearance,coils)
        spacing=pair_spacing_m===nothing ? reference_winding_pair_clearance(coils).spacing : pair_spacing_m
        spacing>2extent+clearance_m && return true
    end
    solids=assembly.geometry.solids
    cold=Set(assembly.winding_regions)
    layers=Set(layer.outer for layer in assembly.layer_records)
    warm=[solids[last(assembly.layer_records).outer];
        [solids[r.outer] for (i,r) in enumerate(assembly.geometry.regions) if i ∉ cold &&
            r.outer ∉ layers && assembly.region_roles[i]!=:coolant]]
    ports=[solids[i] for i in assembly.port_indices]
    axial=g["metric"]=="cylindrical"
    axial && isempty(ports) && return false
    bore=axial ? maximum(hypot(p[1],p[2]) for port in ports for triangle in port.triangles
        for p in wall_face_vertices(triangle)) : g["radial_build"]["minimum_bore_radius_m"]
    axial || append!(warm,ports)
    sections=circular ? reference_centerline_segments.(coils) :
        [benchmark_k_support_segments(coil,width) for coil in coils]
    for section in Iterators.flatten(sections)
        if circular
            a,b=section.points
            radial2=reference_point_segment_distance2((0.,0.,0.),(a[1],a[2],0.),(b[1],b[2],0.))
            radial2>=(bore+width+clearance_m)^2 || return false
            all(solid->reference_capsule_clears_solid(section,solid,width+clearance_m),warm) || return false
        else
            hypot(max(section.lo[1],-section.hi[1],0.),max(section.lo[2],-section.hi[2],0.))>=
                bore+clearance_m || return false
            all(solid->benchmark_k_support_clears_solid(section,solid,clearance_m),warm) || return false
        end
    end
    for i in eachindex(sections),j in i+1:length(sections),a in sections[i],b in sections[j]
        if circular
            gap=2width+clearance_m
            benchmark_k_support_aabb_gap(a,b)>gap && continue
            reference_segment_segment_distance2(a.points...,b.points...)>gap^2 || return false
        else
            benchmark_k_support_hulls_separated(a,b;clearance_m) || return false
        end
    end
    true
end

function reference_winding_pair_clearance(coils)
    sections=reference_centerline_segments.(coils)
    spacing=Inf
    radius_scale=Inf
    for i in eachindex(coils), j in i+1:length(coils)
        diameter=coils[i].radius_m+coils[j].radius_m
        distance2=minimum(reference_segment_segment_distance2(a.points...,b.points...)
            for a in sections[i], b in sections[j])
        distance=sqrt(distance2)
        spacing=min(spacing,distance)
        radius_scale=min(radius_scale,distance/diameter)
    end
    (;spacing,radius_scale)
end

function reference_winding_support(assembly,g,coils;pair_spacing_m=reference_winding_pair_clearance(coils).spacing)
    r=maximum(c.radius_m for c in coils)
    clearance=assembly.mainline_radial_build.clearance
    maximum_width=1.35r
    square_limit=0.95*(clearance+r)/sqrt(2)
    clears(width,profile)=reference_winding_support_clears(assembly,g,coils,width;profile,pair_spacing_m)
    # Leave the same separation used by the detailed support-clearance check.
    pair_limit=(pair_spacing_m-1e-4)/2
    square_limit=min(square_limit,pair_limit/sqrt(2))
    if square_limit>=1.05r
        width=clamp(maximum_width,1.05r,square_limit)
        clears(width,:square) && return (width,:square)
    end
    for (profile,minimum_width,margin) in ((:square,1.05r,.95),(:circular,1.015r,.90))
        width_limit=min(maximum_width,profile==:square ? pair_limit/sqrt(2) : pair_limit)
        width_limit>=minimum_width || continue
        if profile==:circular
            trial=min(clamp(r+.90clearance,1.02r,maximum_width),width_limit)
            clears(trial,profile) && return (trial,profile)
        end
        clears(minimum_width,profile) || continue
        low=minimum_width;high=width_limit
        if clears(high,profile)
            low=high
        else
            for _ in 1:8
                mid=(low+high)/2
                if clears(mid,profile)
                    low=mid
                else
                    high=mid
                end
            end
        end
        return (max(minimum_width,r+margin*(low-r)),profile)
    end
    throw(ArgumentError("insufficient radial clearance for winding support"))
end

function reference_cap_patches(radius,aperture,z,area;allow_flux_expansion=false)
    # Rectangular tiles wholly within the inscribed cap annulus. Preserve the
    # physical target area, including the last partial tile on each end.
    pitch=radius/12
    clear_radius=radius*cospi(1/16)
    tiles=Tuple{Vector{Float64},Vector{Float64}}[]
    for j in -12:11,i in -12:11
        lo=pitch.*[i,j];hi=pitch.*[i+1,j+1]
        nearest=hypot(clamp(0.,lo[1],hi[1]),clamp(0.,lo[2],hi[2]))
        farthest=hypot(max(abs(lo[1]),abs(hi[1])),max(abs(lo[2]),abs(hi[2])))
        nearest>aperture && farthest<clear_radius && push!(tiles,(lo,hi))
    end
    patches=Dict{String,Any}[]
    if area/2>length(tiles)*pitch^2
        allow_flux_expansion && !isempty(tiles) && return patches
        throw(DomainError(area,"reference target exceeds the usable end-cap annulus"))
    end
    sort!(tiles;by=tile->norm(first(tile)+last(tile)))
    remaining=area/2
    for (lo,hi) in tiles
        covered=min(remaining,prod(hi-lo))
        covered>0 || break
        edge=covered==prod(hi-lo) ? hi : [min(hi[1],lo[1]+covered/(hi[2]-lo[2])),hi[2]]
        for sign in (-1,1)
            push!(patches,Dict("region"=>"first_wall_m_1","axis"=>3,"normal"=>-sign,
                "plane_m"=>sign*z,"lower_m"=>lo,"upper_m"=>edge))
        end
        remaining-=covered
        remaining<=1e-14area && break
    end
    patches
end

function mainline_l5_shell_edges(cfg)
    run=cfg["run"]
    radius=Float64(cfg["geometry"]["radius_m"])
    count=Int(run["shells"])
    if get(get(cfg,"transport",Dict()),"radial_model","")=="critical_gradient" && count<8
        refined_run=Dict{String,Any}("shells"=>count)
        if haskey(run,"shell_edges_m")
            refined_run["shell_edges_m"]=Float64.(run["shell_edges_m"])
        end
        refined=Dict("geometry"=>Dict("radius_m"=>radius),"run"=>refined_run)
        while refined_run["shells"]<8
            FusionConceptStage01.refine_concept_shells!(refined)
        end
        return Float64.(refined_run["shell_edges_m"])
    end
    Float64.(get(()->collect(range(0.,radius;length=count+1)),run,"shell_edges_m"))
end

function reference_auxiliary_heater(cfg)
    ion_W=0.
    electron_W=0.
    for (key,power_key,bypass_key,default_ion_fraction) in
            (("rf","power_W","outside_core_fraction",0.),
             ("end_rf","power_W","outside_core_fraction",0.),
             ("beam","injected_power_W","shine_through",.5))
        drive=get(cfg,key,nothing)
        drive===nothing && continue
        # A resolved captured spectrum is billed at injection, never as RF.
        key=="beam" && get(drive,"kinetic_capture","") in ("isotropic_atomic_D","ray_attenuated_beam") && continue
        power=get(drive,power_key,0.)
        bypass=get(drive,bypass_key,key=="beam" ? get(drive,"untrapped_fraction",0.) : 0.)
        fraction=get(drive,"ion_power_fraction",default_ion_fraction)
        all(p->p isa Real && isfinite(p),(power,bypass,fraction)) &&
            power>=0 && 0<=bypass<=1 && 0<=fraction<=1 ||
            throw(ArgumentError("invalid declared auxiliary power or partition for $key"))
        coupled=power*(1-bypass)
        ion_W+=coupled*fraction
        electron_W+=coupled*(1-fraction)
    end
    total_power_W=ion_W+electron_W
    (;total_power_W,ion_fraction=iszero(total_power_W) ? 0. : ion_W/total_power_W)
end

function synthesize_l5_reference_envelope(design;fidelity::Int=2,coolant_passages_per_layer::Int=8)
    F=FusionConceptStage01
    l5_verification_fidelity_preset(fidelity)
    design.applicable && design.config!==nothing && !isempty(design.coils) ||
        throw(ArgumentError("the reference envelope requires a scoped D–T winding and plasma"))
    cfg=design.config; g=cfg["geometry"]; a=g["radius_m"]
    mainline_declared_dt(cfg)
    cylindrical=g["metric"]=="cylindrical"
    (cylindrical || g["metric"]=="toroidal") || throw(ArgumentError("unsupported reference topology"))
    run=cfg["run"]; edges=mainline_l5_shell_edges(cfg)
    shells=F.benchmark_shell_geometry(g,edges)
    build=try
        F.shell_radial_build(g,shells,design.coils)
    catch error
        error isa DomainError && error.msg=="winding envelope intersects the radial build" || rethrow()
        throw(ArgumentError("insufficient radial clearance for winding support"))
    end
    sol,wall,blanket,shield,vessel,support=build.thickness
    min(wall,blanket,support)>max(1e-6,1e-5a) ||
        throw(ArgumentError("reference wall, blanket or support is too thin for an interior duct or mount"))
    vertices=minimum(size(c.vertices_m,2) for c in design.coils)
    vertices>=4 || throw(ArgumentError("at least four physical winding mount stations are required"))
    anchors=round.(Int,range(1,vertices;length=5)[1:4])
    allunique(anchors) || (anchors=[1+fld(i*vertices,4) for i in 0:3])
    target=cfg["target"]
    area=get(design.sol,"target_area_m2",target["base_area_m2"])
    isfinite(area) && area>0 || throw(ArgumentError("positive reference SOL footprint required"))
    neutron=get(g,"neutron_transport",Dict())
    aperture=get(neutron,"end_aperture_radius_m",0.)
    cap=cylindrical ? g["length_m"]/2+sol : 0.
    patches=cylindrical ? reference_cap_patches(a,aperture,cap,area;allow_flux_expansion=true) : Dict{String,Any}[]
    major=cylindrical ? 0. : g["major_radius_m"]
    outer=a+sum(build.thickness)
    half_length=cylindrical ? min(.42g["length_m"],1.5a) : π*major/2
    z_outer=cylindrical ? g["length_m"]/2+sum(build.thickness) :
        g["elongation"]*a+sum(build.thickness)
    z_mount=z_outer-.8support
    width_xy=major+2outer
    material(element,density,k,limits,displacement;elastic=nothing)=begin
        row=Dict{String,Any}("density_kg_m3"=>density,"element_mass_fractions"=>element,
            "conductivity_W_m_K"=>k,"temperature_limits_K"=>limits,"displacement_threshold_eV"=>displacement)
        elastic===nothing || (row["elastic"]=elastic)
        row
    end
    elastic(E,ν,α,σ)=Dict("young_Pa"=>E,"poisson"=>ν,"expansion_per_K"=>α,"yield_Pa"=>σ)
    steel=Dict("Fe"=>.88,"Cr"=>.09,"W"=>.02,"V"=>.01)
    lipb=Dict("Li"=>.006,"Pb"=>.994)
    # A homogenized breeding zone with 70% LiPb and 30% load-bearing RAFM
    # by volume. The elastic properties represent the steel skeleton.
    breeder_density=.70*9550+.30*7800
    breeder=merge(Dict(k=>.70*9550*v/breeder_density for (k,v) in lipb),
        Dict(k=>.30*7800*v/breeder_density for (k,v) in steel))
    materials=Dict("steel"=>material(steel,7800.,28.,[623.15,823.15],Dict(k=>40. for k in keys(steel));
            elastic=elastic(200e9,.30,11.5e-6,400e6)),
        "breeder"=>material(breeder,breeder_density,18.2,[500.,1000.],
            Dict(k=>(k in ("Li","Pb") ? 25. : 40.) for k in keys(breeder));
            elastic=elastic(60e9,.30,11.5e-6,120e6)),
        "copper"=>material(Dict("Cu"=>1.),8960.,350.,[4.,400.],Dict("Cu"=>40.);elastic=elastic(110e9,.34,17e-6,200e6)),
        "coolant"=>material(lipb,9550.,14.,[510.,900.],Dict("Li"=>25.,"Pb"=>25.)))
    materials["breeder"]["isotope_atom_fractions"]=Dict("Li"=>Dict("Li6"=>.8,"Li7"=>.2))
    magnet=g["magnet_engineering"]; plant=cfg["plant"]; fuel=get(cfg,"dt_fuel",Dict())
    winding_elastic="copper"
    if magnet["operating_temperature_K"]<100.
        # The steel jacket carries the mechanical load. Keep the conservative
        # winding yield value and the copper transport composition separately.
        winding_elastic="steel_jacketed_superconductor"
        materials[winding_elastic]=merge(materials["copper"],
            Dict("elastic"=>elastic(110e9,.34,11.5e-6,200e6)))
    end
    controls=get(cfg,"l5_controls",Dict())
    mounting_temperature=get(controls,"reference_winding_assembly_temperature_K",295.)
    mounting_temperature isa Real && isfinite(mounting_temperature) &&
        magnet["operating_temperature_K"]<=mounting_temperature ||
        throw(ArgumentError("reference winding assembly temperature must be at or above its operating temperature"))
    sink=max(633.15,get(magnet,"heat_sink_temperature_K",310.))
    warm_spacing=cylindrical ? 2outer/18 : max(2outer/22,major/18)
    B=abs(g["external_field_T"]); B>0 || throw(ArgumentError("reference time windows require a positive declared field scale"))
    SI=F.Types; q=SI.SI_ELEMENTARY_CHARGE_C; m=Edge.masses[1]
    alfven=a*sqrt(4π*1e-7*m*cfg["plasma"]["axis_density_m3"])/B
    gyro=m/(q*B); observation=run["duration_s"]
    supply_efficiency=plant["wall_plug_efficiency"]
    efficiency=supply_efficiency isa Real ? supply_efficiency : sum(supply_efficiency)/length(supply_efficiency)
    supply=F.shell_magnet_engineering(g,shells)
    supply===nothing && throw(ArgumentError("winding service boundary requires a magnet declaration"))
    fixed=F.shell_fixed_services_W(plant)
    components=("tritium_processing_W","vacuum_W","utilities_W")
    services=Dict{String,Any}("wall_plug_efficiency"=>efficiency,"pump_efficiency"=>.75,
        "cold_static_heat_W"=>supply.cold_static_W,"winding_ohmic_W"=>supply.ohmic,
        "lead_electric_W"=>get(supply,:lead_electric_W,0.),
        "ambient_temperature_K"=>magnet["heat_sink_temperature_K"],
        "cryogenic_second_law_efficiency"=>magnet["refrigerator_fraction_of_carnot"])
    if all(k->haskey(plant,k),components)
        merge!(services,Dict(k=>plant[k] for k in components))
    else
        # Preserve a declared total or the same legacy aggregate as the shell
        # model. Neither is evidence for the individual service loads.
        services["fixed_services_W"]=fixed
        services["fixed_services_basis"]=haskey(plant,"fixed_services_W") ? "declared_total" : "legacy_shell_estimate"
    end
    data=Dict{String,Any}("materials"=>materials,
        "layer_materials"=>Dict("first_wall_m"=>"steel","blanket_m"=>"breeder","shield_m"=>"steel",
            "vessel_and_gap_m"=>"steel","support_m"=>"steel"),
        "target_patches"=>patches,"target_area_m2"=>area,
        "toroidal_reference_target"=>!cylindrical,
        "wall_anchors"=>[Dict("components"=>[1,2,3],"lower_m"=>[-width_xy,-width_xy,-2z_outer],
            "upper_m"=>[width_xy,width_xy,-z_mount])],
        "winding"=>Dict("elastic_material"=>winding_elastic,"transport_material"=>"copper",
            "support_elastic_material"=>"steel","assembly_temperature_K"=>mounting_temperature,"anchor_stations"=>anchors,
            "anchor_components"=>[1,2,3],"strain_limit"=>get(magnet,"maximum_elastic_strain",.004)),
        "wall_reference_K"=>sink,"thermal_maximum_cell_m"=>max(min(wall,blanket)/2,warm_spacing),
        "support_heat_rejection"=>Dict("film_W_m2_K"=>100.,"sink_K"=>sink),
        "power_services"=>services,
        "fuel_cycle"=>Dict("residence_s"=>[get(fuel,"closed_fuel_residence_s",.1),600.,1800.,1200.],
            "permeation_s_inv"=>fill(1e-8,5),"horizon_s"=>get(neutron,"irradiation_time_s",observation)),
        "coolant_field"=>"vacuum","kinetic_seed_radius_fraction"=>.45,"kinetic_half_length_m"=>half_length,
        "kinetic_duration_s"=>min(observation,.002gyro),"kinetic_modes"=>[1,.55,.65],"kinetic_amplitude"=>1e-7,
        "mhd_duration_s"=>min(observation,.002alfven),"orbit_duration_s"=>min(observation,gyro),
        "burn_duration_s"=>min(observation,.1a/sqrt(cfg["plasma"]["initial_ion_axis_eV"]*q/m)),
        "sol_connection_length_m"=>(cylindrical ? g["length_m"]/2 : π*major),
        "burn_controls"=>get(controls,"burn_controls",[.10,.65,.25,0.,.10,.05]),
        "terminal_impurities"=>Dict("ash_fraction"=>get(fuel,"initial_ash_density_fraction",1e-6),
            "tungsten_fraction_per_charge"=>1e-8))
    if haskey(controls,"fuel_initialization")
        initial=controls["fuel_initialization"]
        all(k->haskey(initial,k),("initial_inventory_kg","initial_pumped_kg")) &&
            length(initial)==2 && initial["initial_inventory_kg"] isa AbstractVector &&
            length(initial["initial_inventory_kg"])==6 &&
            all(x->F.card_number(x)&&x>=0,[initial["initial_inventory_kg"];initial["initial_pumped_kg"]]) ||
            throw(ArgumentError("six initial tritium inventories and a pump partition are required"))
        merge!(data["fuel_cycle"],deepcopy(initial))
    end
    if haskey(controls,"mhd_duration_s") || haskey(controls,"mhd_maximum_step_s")
        requested=get(controls,"mhd_duration_s",nothing)
        maximum_step=get(controls,"mhd_maximum_step_s",nothing)
        all(F.card_number,(requested,maximum_step)) && 0<maximum_step<=requested<=observation ||
            throw(ArgumentError("provide a resolved Hybrid duration and maximum step inside the task window"))
        data["mhd_duration_s"]=requested
        data["mhd_maximum_step_s"]=maximum_step
    end
    if haskey(controls,"hybrid_fluid_solver")
        data["hybrid_fluid_solver"]=controls["hybrid_fluid_solver"]
    end
    if haskey(controls,"winding_anchor_frame")
        frame=controls["winding_anchor_frame"]
        frame in ("fixed","cooled_support_ring") || throw(ArgumentError("unknown winding anchor frame"))
        data["winding"]["anchor_frame"]=frame
    end
    pair=reference_winding_pair_clearance(design.coils)
    pair.radius_scale>1 || throw(ArgumentError("declared winding packs intersect"))
    pair_spacing_m=pair.spacing
    isfinite(pair.radius_scale) && (data["reference_winding_radius_scale_limit"]=pair.radius_scale)
    if cylindrical && isempty(patches)
        data["cylindrical_reference_target"]=true
    end
    data["auxiliary_heating_mode"]=get(controls,"auxiliary_heating_mode","declared_power")
    if data["auxiliary_heating_mode"]=="declared_power"
        heater=reference_auxiliary_heater(cfg)
        data["auxiliary_power_W"]=heater.total_power_W
        data["auxiliary_ion_fraction"]=heater.ion_fraction
    end
    base=mainline_l5_transport_geometry(g,shells,design.coils,data,fidelity;radial_build=build)
    width,profile=reference_winding_support(base,g,design.coils;pair_spacing_m)
    data["winding"]["support_half_width_m"]=width
    profile==:square || (data["winding"]["support_profile"]=string(profile))
    data["reference_geometry_sha256"]=base.geometry_sha256
    measured=get(fuel,"l5_measured_DT_fusion_power_W",0.)
    exhaust=get(design.sol,"exhaust_power_W",0.)
    power=max(get(get(cfg,"rf",Dict()),"power_W",0.)+(F.finite_concept_value(measured) ? measured : 0.),
        F.finite_concept_value(exhaust) ? exhaust : 0.)
    sizing=get(controls,"thermal_sizing",nothing)
    if sizing!==nothing
        heat=sizing["design_heat_W"]
        target=get(sizing,"target_heat_W",exhaust)
        limit=min(15e6,get(cfg["target"],"rating_W_m2",15e6))
        all(v->isfinite(v)&&v>=0,(heat,target,limit)) && heat>0 && limit>0 ||
            throw(ArgumentError("invalid installed heat duty or target rating"))
        power=max(power,heat,target,get(data,"auxiliary_power_W",0.))
        target<=area*limit || throw(DomainError(target/area,"collector footprint exceeds heat flux rating"))
        data["thermal_sizing"]=merge(Dict{String,Any}(sizing),Dict("design_heat_W"=>power,
            "target_heat_W"=>target,"target_flux_W_m2"=>target/area,"target_limit_W_m2"=>limit))
    end
    cooling=reference_coolant_passages(base,g,data,power;passages_per_layer=coolant_passages_per_layer)
    data["coolant_passages"]=cooling.passages
    for key in ("external_loops","dec_stages","wall_power_patches","thermal_initialization","service_initialization",
            "service_response","nominal_secondary","steady_overlap","breeding_uncertainty","electric_uncertainty","burn_energy_cells","sol_boundary",
            "periodic_initialization","fast_periodic_initialization","live_alpha_births","periodic_dispatch","neutron_time_strata","neutron_breaks_eV")
        haskey(controls,key) && (data[key]=deepcopy(controls[key]))
    end
    mainline_dec_stages(data,g)
    if cooling.reduced && fidelity==2
        # The smaller array keeps every duct interface in the fitted grid.
        # Its lower heat load uses the original reference bulk spacing.
        data["thermal_maximum_cell_m"]=max(min(wall,blanket)/2,2outer/18,major/13)
    end
    if cylindrical
        planes=g["length_m"]/2 .+ cumsum(Float64.(build.thickness))
        data["thermal_edges_m"]=Any[Float64[],Float64[],sort!([-planes;planes])]
    end
    (;data,base,provenance=REFERENCE_ENVELOPE_PROVENANCE,envelope_sha256=F.discovery_contract_digest(data))
end

# Proposed pipe specification follows the Benchmark K supply/return stock.
# Size each bank using the installed passages, not a desired pump power.
# K, roughness and stray-field envelope are declared design assumptions.
function axial_primary_pipes(passages,g)
    names=unique(p["primary_loop"] for p in passages)
    diameter=.10
    ceiling=1.25
    thickness=("sol_m","first_wall_m","blanket_m","shield_m","vessel_and_gap_m","support_m")
    extent=g["length_m"]+2sum(g["radial_build"][k] for k in thickness)
    Dict(map(names) do name
        group=filter(p->p["primary_loop"]==name,passages)
        flow=sum(group) do p
            area=prod(p["upper_m"][i]-p["lower_m"][i] for i in 1:3 if i!=p["axis"])
            area*p["mean_velocity_m_s"]
        end
        sigma=only(unique(p["electrical_conductivity_S_m"] for p in group))
        isfinite(flow) && flow>0 && isfinite(sigma) && sigma>=0 ||
            throw(ArgumentError("nonphysical installed coolant flow or conductivity"))
        single_Rm=4π*1e-7*sigma*ceiling*flow*diameter/(π*diameter^2/4)
        pipe=Dict{String,Any}("parallel_pipes"=>max(1,ceil(Int,single_Rm/.1)),
            "diameter_m"=>diameter,"length_m"=>max(12.,2extent),"roughness_m"=>5e-5,
            "minor_loss_coefficient"=>6.,"minor_loss_coefficient_upper"=>12.,
            "transverse_field_upper_T"=>.3,"velocity_ceiling_factor"=>ceiling)
        name=>Dict("supply"=>pipe,"return_pipe"=>copy(pipe))
    end)
end

"""Propose installed cap collectors and winding jackets for a stationary cylindrical D–T concept."""
function propose_axial_engineering(parent;variant::Int=1,qualification_duration_s=parent["run"]["duration_s"])
    F=FusionConceptStage01
    variant in 1:3 || throw(ArgumentError("unknown axial engineering design variant"))
    child=deepcopy(parent)
    qualification_duration_s isa Real && isfinite(qualification_duration_s) && qualification_duration_s>0 ||
        throw(ArgumentError("a positive qualification duration is required"))
    child["run"]["duration_s"]=qualification_duration_s
    g=child["geometry"]
    haskey(get(g,"neutron_transport",Dict()),"dt_finite_burn_source") &&
        throw(ArgumentError("new engineering hardware requires the parent's unreviewed neutron declaration"))
    g["metric"]=="cylindrical" && haskey(g,"curve_coils") && !haskey(child,"radial_dynamics") ||
        throw(ArgumentError("stationary cylindrical coil and end-cap geometry required"))
    mainline_declared_dt(child)
    haskey(child,"l5_verification") && throw(ArgumentError("parent already has an installed engineering declaration"))
    delete!(child,"hifi_observations")
    if haskey(child,"dt_fuel")
        # This proposed collector uses core fuel and recycled target neutrals.
        # Preserve an external gas supply explicitly requested by its parent.
        get!(child["dt_fuel"],"external_SOL_neutral_particles_s",0.)
        # The external valve is not an inventory measurement. Preserve
        # separately specified SOL gas and impurity populations.
    end
    for key in ("l5_measured_DT_fusion_power_W","l5_measured_neutron_source_rate_s","l5_window_duration_s")
        delete!(get(child,"dt_fuel",Dict()),key)
    end
    F.clear_vacuum_sol_connection!(child)
    radial=g["radial_build"]
    if variant!=1
        radial["first_wall_m"]*=(1.,.90,1.15)[variant]
        F.keep_concept_winding_clear!(g)
    end
    winding_design=g["curve_coils"]
    if !haskey(winding_design,"paths_m") && winding_design["count"]>get(winding_design,"stations",2)
        # Space adjacent turns for both proposed jackets. Existing explicit
        # paths retain their measured clearance and may reject the proposal.
        wire=get(g["magnet_engineering"],"winding_pack_radius_m",winding_design["wire_radius_m"])
        pitch=abs(get(winding_design,"helical_pitch_m",0.))
        installed_spacing=2*(sqrt(2)*1.35wire+pitch)+1e-4
        winding_design["pack_spacing_m"]=max(get(winding_design,"pack_spacing_m",0.),installed_spacing)
    end
    coils=F.shell_winding_pack_coils(g,F.shell_curve_coils(g))
    isempty(coils) && throw(ArgumentError("physical winding paths required"))
    all(c->c.radius_m==first(coils).radius_m,coils) ||
        throw(ArgumentError("the common jacket section requires equal conductor radii"))
    target=child["target"]
    if iszero(get(g,"plasma_current_A",0.)) && iszero(get(target,"bias_V",0.)) &&
            !any(k->haskey(child,k),("current_drive","beam"))
        get!(target,"parallel_circuit","open_circuit")
    end
    # A normal-incidence end collector has no external flux expander. Calculate
    # its footprint from the same vacuum flux tubes used by the shell SOL.
    target["incidence_angle_rad"]=π/2
    target["flux_expansion"]=1.
    area=if haskey(child,"sol_two_zone")
        shells=F.benchmark_shell_geometry(g,mainline_l5_shell_edges(child))
        bulk=F.concept_parallel_bulk(g,child["transport"])
        bulk in ("gas_dynamic","open_shell_gas_dynamic") ||
            throw(ArgumentError("the SOL requires an open axial throat"))
        inner=bulk=="gas_dynamic" ? 0. : g["closed_radius_m"]
        outer=get(g,"axial_exhaust_radius_m",last(shells.edges))
        coupling=F.shell_coil_coupling(g,shells,bulk)
        areas=2π.*diff(shells.edges.^2).*(inner .< shells.centers .< outer)
        throat=sum(areas.*coupling.inverse_mirror)
        throat*F.axial_collector_expansion(g,target,coupling,areas)
    else
        aperture=get(get(g,"neutron_transport",Dict()),"end_aperture_radius_m",0.)
        (0.08,0.12,0.16)[variant]*π*(g["radius_m"]^2-aperture^2)
    end
    target["base_area_m2"]=area
    a=g["radius_m"]
    patches=reference_cap_patches(a,get(get(g,"neutron_transport",Dict()),"end_aperture_radius_m",0.),
        g["length_m"]/2+radial["sol_m"],area)
    isempty(patches) && throw(ArgumentError("no physical end-cap footprint"))
    # The material and layout library provides nominal concept-design inputs.
    # Instantiate a dimensioned jacket, mount pattern and loop operating point.
    template=synthesize_l5_reference_envelope((;applicable=true,config=child,coils,sol=Dict("target_area_m2"=>area));
        coolant_passages_per_layer=(8,6,10)[variant])
    data=template.data
    delete!(data,"reference_geometry_sha256")
    delete!(data,"toroidal_reference_target")
    data["target_patches"]=patches
    # The proposed end collectors are passive by default. This is a
    # declared footprint approximation, not a direct conversion credit.
    if !haskey(data,"wall_power_patches")
        names=["cx_neutrals","ambipolar_fast_loss_electrons"]
        haskey(data,"dec_stages") || push!(names,"fast_alpha_wall")
        data["wall_power_patches"]=Dict(k=>deepcopy(patches) for k in names)
    end
    if get(child["transport"],"outer","")=="conducting_reservoir" &&
            F.concept_parallel_bulk(g,child["transport"])=="gas_dynamic"
        data["radial_heat_receiver"]="cylindrical_first_wall"
    end
    data["burn_windows"]=Dict("screening_duration_s"=>data["burn_duration_s"],
        "qualification_duration_s"=>qualification_duration_s,
        "maximum_inventory_fraction_per_step"=>0.1)
    winding=data["winding"]
    r=first(coils).radius_m
    width=r+(winding["support_half_width_m"]-r)*(0.65,0.82,1.)[variant]
    merge!(g["magnet_engineering"],axial_support_dimensions(template.base,g,coils,winding,width))
    winding["support_half_width_m"]=width
    stations=minimum(size(c.vertices_m,2) for c in coils)
    mounts=min(stations,(6,8,10)[variant])
    winding["anchor_stations"]=[1+fld(i*stations,mounts) for i in 0:mounts-1]
    for passage in data["coolant_passages"]
        if !haskey(data,"external_loops") || !haskey(data["external_loops"],passage["primary_loop"])
            passage["primary_loop"]="axial wall and blanket LiPb primary"
        end
        haskey(data,"thermal_sizing") || (passage["mean_velocity_m_s"]=(1.,2.,3.)[variant])
    end
    get!(data,"external_loops") do
        axial_primary_pipes(data["coolant_passages"],g)
    end
    mainline_external_loops(data,data["coolant_passages"])
    child["l5_verification"]=data
    data["design_basis"]=Dict("schema"=>"axial_installed_engineering_v1","variant"=>variant,
        "parent_fingerprint"=>F.review_subject_fingerprint(parent),"template"=>REFERENCE_ENVELOPE_PROVENANCE,
        "installation_sha256"=>F.axial_installation_digest(child),
        "scope"=>"stationary cylindrical D–T concept with two first-wall cap collectors",
        "assumptions"=>["Nominal material properties and bonded winding jackets require independent material and joint qualification.",
            "Normal-incidence cap tiles use the declared SOL footprint; independent field-line landing and erosion remain unverified.",
            "Non-target wall loads use uniform receiving patches. Losses without a receiver leave the boundary with no electric credit.",
            "Supply and return geometry, losses, field ceiling, loop and cycle inputs are proposed operating conditions requiring validation. Observation windows cover finite transients."])
    child
end

function reference_coolant_passages(base,g,data,power_W;passages_per_layer::Int=8)
    a=g["radius_m"]
    design=(;mapping=(;geometry=g))
    cylindrical=g["metric"]=="cylindrical"
    aperture=get(get(g,"neutron_transport",Dict()),"end_aperture_radius_m",0.)
    cap_radius=min((a+aperture)/2,sqrt(aperture^2+data["target_area_m2"]/(4π)))
    probes=cylindrical ? benchmark_k_cylindrical_cooling_probes(design;azimuths=4,cap_radii_m=[cap_radius]) :
        benchmark_k_toroidal_cooling_probes(design;toroidal_stations=4,poloidal_stations=4)
    # Fit evenly spaced stations first. The remaining probes fill stations
    # displaced by a clearance or missing host layer.
    preferred=cylindrical ? [1,4,7,10,2,3,8,9] :
        [1+4k+j for k in 0:3 for j in (3,1)]
    ordered=probes[[preferred;setdiff(eachindex(probes),preferred)]]
    cycle=Dict(string(k)=>v for (k,v) in pairs(open_target_cycle_parameters()))
    sizing=get(data,"thermal_sizing",nothing)
    inlet=sizing===nothing ? data["wall_reference_K"] : sizing["inlet_K"]
    ρ=data["materials"]["coolant"]["density_kg_m3"]
    cp=190.
    area(p)=prod(p.upper_m[i]-p.lower_m[i] for i in 1:3 if i!=p.axis)
    required=0.
    if sizing!==nothing
        margin=sizing["solid_and_film_allowance_K"]
        vmax=sizing["maximum_velocity_m_s"]
        623.15<=inlet<823.15 && 0<margin<823.15-inlet && 0<vmax<=4. ||
            throw(ArgumentError("LiPb design point outside steel or flow envelope"))
        mass=power_W/(cp*(823.15-inlet-margin))
        required=mass/(ρ*vmax)
        merge!(sizing,Dict("required_mass_flow_kg_s"=>mass,"minimum_section_m2"=>required))
    end
    radial=g["radial_build"]
    # A common binary placement grid keeps coincident duct faces and their
    # midplanes identical across the array, including symmetric stations.
    pitch=2.0^floor(log2(min(radial["first_wall_m"],radial["blanket_m"])/(cylindrical ? 16 : 2)))
    function card(scale,layer)
        thickness=radial[layer]
        halfwidth=scale*thickness
        placement=min(pitch,2.0^(ceil(log2(halfwidth))-1))
        (;minimum_length_m=.40thickness,maximum_length_m=min(max(a,thickness),(cylindrical ? 5 : 22)*thickness),
            section_halfwidth_m=halfwidth,placement_grid_m=placement,end_margin_m=.06thickness,passage=(;))
    end
    available=NamedTuple[]
    for (role,layer) in ((:first_wall,"first_wall_m"),(:blanket,"blanket_m"))
        # Size each layer for its own duty. Keep only passages that fit
        # the actual geometry and clear all other installed solids.
        scales=cylindrical ? (.15,.08) : (.28,.36)
        if sizing!==nothing
            scales=(scales...,.2,.25,.3,.35,.4)
        end
        share=sizing===nothing || get(sizing,"separate_target_cooling",false) ? 0. : sizing["target_heat_W"]/power_W
        fraction=role==:first_wall ? share : 1-share
        candidates=NamedTuple[]
        for scale in scales
            layout=benchmark_k_warm_cooling(base,ordered,Dict(role=>card(scale,layer));roles=(role,))
            isempty(layout.passages) && continue
            count=min(length(layout.passages),passages_per_layer)
            while count<length(layout.passages) && sum(area,layout.passages[1:count])<required*fraction
                count+=1
            end
            trial=layout.passages[1:count]
            sum(area,trial)>sum(area,candidates;init=0.) && (candidates=trial)
            sum(area,candidates)>=required*fraction && break
        end
        sum(area,candidates;init=0.)>=required*fraction ||
            throw(DomainError(required*fraction,"insufficient installed section in $role"))
        append!(available,candidates)
        any(p->base.region_roles[p.host_region]==role,available) ||
            throw(ArgumentError("no strictly interior reference coolant passage fits $role"))
    end
    reduced=false
    if !cylindrical && sizing===nothing
        # One passage at every azimuth, alternating lower and upper wall, is
        # sufficient when that array has the required thermal capacity with
        # reserve below the maximum velocity. Keep the full array at high load.
        stations=Set(probes[1+4k+(iseven(k) ? 3 : 1)].name for k in 0:3)
        smaller=filter(p->last(split(p.name,' ';limit=2)) in stations,available)
        if all(role->count(p->base.region_roles[p.host_region]==role,smaller)==4,(:first_wall,:blanket)) &&
                power_W<=ρ*190.0*sum(area,smaller)*120.0*3.5
            available=smaller
            reduced=true
        end
    end
    velocity=clamp(power_W/(ρ*190.0*sum(area,available)*120.0),.5,4.)
    function installed_velocity(p)
        sizing===nothing && return velocity
        role=base.region_roles[p.host_region]
        share=get(sizing,"separate_target_cooling",false) ? 0. : sizing["target_heat_W"]/power_W
        duty=role==:first_wall ? share : 1-share
        section=sum(area,q for q in available if base.region_roles[q.host_region]==role)
        max(min(.5,sizing["maximum_velocity_m_s"]),duty*sizing["required_mass_flow_kg_s"]/(ρ*section))
    end
    if sizing!==nothing
        get(sizing,"separate_target_cooling",false) && cylindrical &&
            throw(ArgumentError("axial first wall must include the collector duty"))
        sizing["installed_section_m2"]=sum(area,available)
        sizing["installed_mass_flow_kg_s"]=ρ*sum(area(q)*installed_velocity(q) for q in available)
        sizing["scope"]="bulk-flow sizing only; local steel temperature and heat flux require spatial verification"
    end
    passages=[Dict("name"=>p.name,"material"=>"coolant","host_region"=>base.geometry.regions[p.host_region].name,
        "axis"=>p.axis,"direction"=>1,"lower_m"=>collect(p.lower_m),"upper_m"=>collect(p.upper_m),
        "inlet_K"=>inlet,"heat_capacity_J_kg_K"=>190.,"outlet_gauge_pressure_Pa"=>1e5,
        "viscosity_Pa_s"=>.0018,"electrical_conductivity_S_m"=>8e5,"mean_velocity_m_s"=>installed_velocity(p),
        "primary_loop"=>"reference LiPb primary","cycle"=>cycle) for p in available]
    (;passages,reduced)
end

function reference_toroidal_target(warm,assembly,area)
    grid=Plant.shared_thermal_grid(warm.grid)
    N=Neutronics
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    faces=Tuple{Float64,Int}[]
    for (i,face) in pairs(grid.boundary)
        assembly.region_roles[warm.cell_regions[face.cell]]==:first_wall || continue
        x=grid.centres_m[:,face.cell]
        point=ntuple(a->x[a]+(a==face.axis ? 2face.side*face.distance_m : 0.),3)
        N.contains_point(wall,point) || continue
        push!(faces,(x[3],i))
    end
    sort!(faces)
    left=area
    patches=Pair{Int,Float64}[]
    for (_,i) in faces
        width=min(grid.boundary[i].area_m2,left)
        push!(patches,i=>width)
        left-=width
        left<=1e-14area && break
    end
    target_footprint_areas(grid,patches,area)
end

"""Inward-facing side of the cylindrical first wall, excluding the two caps."""
function cylindrical_wall_receiver(warm,assembly)
    grid=Plant.shared_thermal_grid(warm.grid)
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    faces=Pair{Int,Float64}[]
    for (i,face) in pairs(grid.boundary)
        face.axis in (1,2) && assembly.region_roles[warm.cell_regions[face.cell]]==:first_wall || continue
        x=grid.centres_m[:,face.cell]
        x[face.axis]*face.side<0 || continue
        point=ntuple(a->x[a]+(a==face.axis ? 2face.side*face.distance_m : 0.),3)
        Neutronics.contains_point(wall,point) || continue
        push!(faces,i=>face.area_m2)
    end
    isempty(faces) && throw(ArgumentError("no resolved plasma-facing cylindrical wall surface"))
    target_footprint_areas(grid,faces,sum(last,faces))
end

function reference_cylindrical_target(warm,assembly,area)
    grid=Plant.shared_thermal_grid(warm.grid)
    wall=assembly.geometry.solids[assembly.first_wall_boundary]
    negative=Int[]
    positive=Int[]
    for (i,face) in pairs(grid.boundary)
        face.axis==3 && assembly.region_roles[warm.cell_regions[face.cell]]==:first_wall || continue
        x,y,z=grid.centres_m[:,face.cell]
        !iszero(z) && face.side==(z>0 ? -1 : 1) || continue
        point=(x,y,z+2face.side*face.distance_m)
        Neutronics.contains_point(wall,point) || continue
        push!(z<0 ? negative : positive,i)
    end
    patches=Pair{Int,Float64}[]
    for faces in (negative,positive)
        cap_area=sum(i->grid.boundary[i].area_m2,faces;init=0.)
        cap_area>0 || throw(DomainError(area,"reference target requires two usable end caps"))
        append!(patches,(i=>(area/2)*(grid.boundary[i].area_m2/cap_area) for i in faces))
    end
    target_footprint_areas(grid,patches,area)
end

function axial_support_dimensions(base,g,coils,winding,width)
    profile=Symbol(get(winding,"support_profile","square"))
    reference_winding_support_clears(base,g,coils,width;profile) ||
        throw(ArgumentError("proposed winding jacket violates clearance"))
    r=first(coils).radius_m
    all(c->c.radius_m==r,coils) || throw(ArgumentError("common support requires equal wire radii"))
    section=(profile==:square ? 4. : π)*width^2-π*r^2
    0<section<=2width*g["radial_build"]["support_m"] ||
        throw(ArgumentError("proposed winding jacket exceeds the radial support section"))
    Dict("support_section_m2"=>section,"support_span_m"=>2width)
end

function check_axial_support(cfg,base,coils)
    F=FusionConceptStage01
    g=cfg["geometry"]
    data=cfg["l5_verification"]
    w=data["winding"]
    dims=axial_support_dimensions(base,g,coils,w,w["support_half_width_m"])
    all(get(g["magnet_engineering"],k,nothing)==v for (k,v) in dims) ||
        throw(ArgumentError("mainline span or section differs from installed jacket"))
    digest=get(data["design_basis"],"installation_sha256",nothing)
    digest==F.axial_installation_digest(cfg) ||
        (!haskey(data,"external_loops") && !haskey(data,"dec_stages") && digest==F.axial_installation_digest(cfg;legacy=true)) ||
        throw(ArgumentError("axial installation differs from declared hardware or loads"))
end

"""Return a new installed candidate after checking both the original and proposed jacket."""
function resize_axial_support(parent,width::Real)
    F=FusionConceptStage01
    child=deepcopy(parent)
    g=child["geometry"]
    data=get(child,"l5_verification",Dict())
    basis=get(data,"design_basis",Dict())
    get(basis,"schema","")=="axial_installed_engineering_v1" && g["metric"]=="cylindrical" &&
        !haskey(child,"radial_dynamics") || throw(ArgumentError("stationary installed axial engineering required"))
    mainline_declared_dt(child)
    coils=F.shell_winding_pack_coils(g,F.shell_curve_coils(g))
    shells=F.benchmark_shell_geometry(g,mainline_l5_shell_edges(child))
    base=mainline_l5_transport_geometry(g,shells,coils,data,2)
    check_axial_support(child,base,coils)
    w=data["winding"]
    width=Float64(width)
    merge!(g["magnet_engineering"],axial_support_dimensions(base,g,coils,w,width))
    w["support_half_width_m"]=width
    delete!(child,"hifi_observations")
    for key in ("l5_measured_DT_fusion_power_W","l5_measured_neutron_source_rate_s","l5_window_duration_s")
        delete!(get(child,"dt_fuel",Dict()),key)
    end
    basis["parent_fingerprint"]=F.review_subject_fingerprint(parent)
    basis["installation_sha256"]=F.axial_installation_digest(child)
    child
end
