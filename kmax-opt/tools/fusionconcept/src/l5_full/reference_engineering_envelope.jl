const REFERENCE_ENVELOPE_PROVENANCE="parametric_reference_envelope_v1"

function reference_cap_patches(radius,aperture,z,area)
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
    area/2<=length(tiles)*pitch^2 || throw(DomainError(area,"reference target exceeds the usable end-cap annulus"))
    sort!(tiles;by=tile->norm(first(tile)+last(tile)))
    patches=Dict{String,Any}[]
    remaining=area/2
    for (lo,hi) in tiles
        covered=min(remaining,prod(hi-lo))
        covered>0 || break
        edge=[min(hi[1],lo[1]+covered/(hi[2]-lo[2])),hi[2]]
        for sign in (-1,1)
            push!(patches,Dict("region"=>"first_wall_m_1","axis"=>3,"normal"=>-sign,
                "plane_m"=>sign*z,"lower_m"=>lo,"upper_m"=>edge))
        end
        remaining-=covered
        remaining<=1e-14area && break
    end
    patches
end

function synthesize_l5_reference_envelope(design;fidelity::Int=2)
    F=FusionConceptStage01
    l5_verification_fidelity_preset(fidelity)
    design.applicable && design.config!==nothing && !isempty(design.coils) ||
        throw(ArgumentError("the reference envelope requires a scoped D–T winding and plasma"))
    cfg=design.config; g=cfg["geometry"]; a=g["radius_m"]
    cylindrical=g["metric"]=="cylindrical"
    (cylindrical || g["metric"]=="toroidal") || throw(ArgumentError("unsupported reference topology"))
    run=cfg["run"]; edges=get(()->collect(range(0.,a;length=run["shells"]+1)),run,"shell_edges_m")
    shells=F.benchmark_shell_geometry(g,edges)
    build=F.shell_radial_build(g,shells,design.coils)
    sol,wall,blanket,shield,vessel,support=build.thickness
    min(wall,blanket,support)>max(1e-6,1e-5a) ||
        throw(ArgumentError("reference wall, blanket or support is too thin for an interior duct or mount"))
    r=maximum(coil.radius_m for coil in design.coils)
    w_max=(build.clearance+r)/sqrt(2)
    0.95w_max>=1.05r || throw(ArgumentError("insufficient radial clearance for winding support"))
    width=clamp(1.35r,1.05r,0.95w_max)
    all(c->sqrt(2)*width-c.radius_m<build.clearance,design.coils) ||
        throw(ArgumentError("reference winding support interferes with the reactor envelope"))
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
    patches=cylindrical ? reference_cap_patches(a,aperture,cap,area) : Dict{String,Any}[]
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
    data=Dict{String,Any}("materials"=>materials,
        "layer_materials"=>Dict("first_wall_m"=>"steel","blanket_m"=>"breeder","shield_m"=>"steel",
            "vessel_and_gap_m"=>"steel","support_m"=>"steel"),
        "target_patches"=>patches,"target_area_m2"=>area,
        "toroidal_reference_target"=>!cylindrical,
        "wall_anchors"=>[Dict("components"=>[1,2,3],"lower_m"=>[-width_xy,-width_xy,-2z_outer],
            "upper_m"=>[width_xy,width_xy,-z_mount])],
        "winding"=>Dict("support_half_width_m"=>width,"elastic_material"=>winding_elastic,"transport_material"=>"copper",
            "support_elastic_material"=>"steel","assembly_temperature_K"=>mounting_temperature,"anchor_stations"=>anchors,
            "anchor_components"=>[1,2,3],"strain_limit"=>get(magnet,"maximum_elastic_strain",.004)),
        "wall_reference_K"=>sink,"thermal_maximum_cell_m"=>max(min(wall,blanket)/2,warm_spacing),
        "support_heat_rejection"=>Dict("film_W_m2_K"=>100.,"sink_K"=>sink),
        "power_services"=>Dict("wall_plug_efficiency"=>efficiency,"pump_efficiency"=>.75,
            "cold_static_heat_W"=>magnet["static_leak_W_m2"]*sum(2π*c.radius_m*sum(norm(c.vertices_m[:,j]-
                c.vertices_m[:,mod1(j+1,size(c.vertices_m,2))]) for j in axes(c.vertices_m,2)) for c in design.coils),
            "ambient_temperature_K"=>295.,"cryogenic_second_law_efficiency"=>magnet["refrigerator_fraction_of_carnot"],
            "tritium_processing_W"=>get(plant,"tritium_processing_W",1.),"vacuum_W"=>get(plant,"vacuum_W",1.),
            "utilities_W"=>get(plant,"utilities_W",2.)),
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
    base=mainline_l5_transport_geometry(g,shells,design.coils,data,fidelity)
    data["reference_geometry_sha256"]=base.geometry_sha256
    measured=get(fuel,"l5_measured_DT_fusion_power_W",0.)
    exhaust=get(design.sol,"exhaust_power_W",0.)
    power=max(get(get(cfg,"rf",Dict()),"power_W",0.)+(F.finite_concept_value(measured) ? measured : 0.),
        F.finite_concept_value(exhaust) ? exhaust : 0.)
    cooling=reference_coolant_passages(base,g,data,power)
    data["coolant_passages"]=cooling.passages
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

function reference_coolant_passages(base,g,data,power_W)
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
    inlet=data["wall_reference_K"]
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
        for scale in (cylindrical ? (.15,.08) : (.28,.36))
            layout=benchmark_k_warm_cooling(base,ordered,Dict(role=>card(scale,layer));roles=(role,))
            if !isempty(layout.passages)
                append!(available,Iterators.take(layout.passages,8))
                break
            end
        end
        any(p->base.region_roles[p.host_region]==role,available) ||
            throw(ArgumentError("no strictly interior reference coolant passage fits $role"))
    end
    area(p)=prod(p.upper_m[i]-p.lower_m[i] for i in 1:3 if i!=p.axis)
    ρ=data["materials"]["coolant"]["density_kg_m3"]
    reduced=false
    if !cylindrical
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
    passages=[Dict("name"=>p.name,"material"=>"coolant","host_region"=>base.geometry.regions[p.host_region].name,
        "axis"=>p.axis,"direction"=>1,"lower_m"=>collect(p.lower_m),"upper_m"=>collect(p.upper_m),
        "inlet_K"=>inlet,"heat_capacity_J_kg_K"=>190.,"outlet_gauge_pressure_Pa"=>1e5,
        "viscosity_Pa_s"=>.0018,"electrical_conductivity_S_m"=>8e5,"mean_velocity_m_s"=>velocity,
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
