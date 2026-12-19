const BENCHMARK_I_SCHEMA = "l5_benchmark_i_neutronics_v3"
const BENCHMARK_I_HEAT_LIMIT_W_M3 = 1000.0
const BENCHMARK_I_REFERENCE_HEAT_W_M3 = 50.0
const BENCHMARK_I_FLUENCE_LIMIT_M2 = 1e22
const BENCHMARK_I_RAW_ENERGY_Z_LIMIT = 3.0

function experiment_source_hashes(root, paths)
    result = Dict{String,String}()
    for path in paths
        absolute = joinpath(root, path)
        files = isdir(absolute) ? [joinpath(dir, name) for (dir, _, names) in walkdir(absolute) for name in names] : [absolute]
        for file in files
            result[replace(relpath(file, root), '\\' => '/')] = bytes2hex(open(sha256, file))
        end
    end
    result
end

function experiment_payload_bytes(payload)
    output=IOBuffer()
    TOML.print(output,payload;sorted=true)
    take!(output)
end

experiment_payload_sha256(payload)=bytes2hex(sha256(experiment_payload_bytes(payload)))

function write_experiment_receipt(path, payload)
    # Hash TOML's portable interpretation so Julia container types do not affect replay.
    portable=TOML.parse(String(experiment_payload_bytes(payload)))
    envelope=Dict("sha256"=>experiment_payload_sha256(portable),"payload"=>portable)
    mkpath(dirname(abspath(path)))
    temporary, io = mktemp(dirname(abspath(path)))
    try
        TOML.print(io, envelope; sorted=true)
        close(io)
        Base.Filesystem.rename(temporary, path)
    finally
        isopen(io) && close(io)
        isfile(temporary) && rm(temporary)
    end
    path
end

function read_experiment_receipt(path,schema;root=nothing,expected_file_sha256=nothing,
        skip_reprint_if_file_sha_matches::Bool=false)
    bytes=read(path)
    matched=expected_file_sha256!==nothing && (bytes2hex(sha256(bytes))==expected_file_sha256 ||
        bytes2hex(sha256(_normalize_crlf!(bytes)))==expected_file_sha256)
    expected_file_sha256===nothing || matched || throw(ArgumentError("experiment file hash differs"))
    envelope=TOML.parse(String(bytes))
    payload = envelope["payload"]
    payload["schema"] == schema || throw(ArgumentError("experiment schema differs"))
    digest=envelope["sha256"]
    digest isa AbstractString && occursin(r"^[0-9a-f]{64}$",digest) &&
        ((skip_reprint_if_file_sha_matches && matched) || experiment_payload_sha256(payload)==digest) ||
        throw(ArgumentError("experiment payload hash differs"))
    if root !== nothing
        files = payload["source_sha256"]
        for name in keys(files)
            !isabspath(name) && !occursin(r"[:\\]", name) && all(k -> !(k in ("", ".", "..")), split(name, '/')) ||
                throw(ArgumentError("nonportable experiment source path"))
        end
        experiment_source_hashes(root, keys(files)) == files || throw(ArgumentError("experiment source hash differs"))
    end
    payload
end

function benchmark_i_port_clearance(coils,axis,window,port_radius)
    lo,hi=window
    hi>lo || throw(ArgumentError("positive port shielding span required"))
    min_gap=Inf
    for coil in coils
        vertices=eachcol(coil.vertices_m)
        for j in eachindex(vertices)
            a,b=point3(vertices[j]),point3(vertices[mod1(j+1,length(vertices))])
            middle=mul3(add3(a,b),0.5)
            bound=0.5norm3(sub3(a,b))+1.02coil.radius_m
            along=dot3(axis,middle)
            if along+bound<lo
                min_gap=min(min_gap,lo-along-bound)
                continue
            end
            # Two aperture cross sections bound the continuation of any
            # straight ray through the bore, including rays beyond its exit.
            width=port_radius*(1+2max(lo-(along-bound),(along+bound)-hi,0.)/(hi-lo))
            min_gap=min(min_gap,norm3(sub3(middle,mul3(axis,along)))-bound-width)
        end
    end
    min_gap
end

function benchmark_i_geometry(topology, variables; fine=false, coil_current_scale=1., coil_pitch_m=.07,
    cylindrical_winding_update=identity,inboard_vessel_gap=false)
    F = FusionConceptStage01
    length(variables)==8 || throw(ArgumentError("Benchmark I needs eight physical design coordinates"))
    wall, blanket, shield, _, _, port_radius, clearance, _ = variables
    1.65<=clearance<=1.95 && 0.45<=shield<=0.70 || throw(ArgumentError("Benchmark I transport build outside the search domain"))
    radial = Dict("sol_m" => 0.10, "first_wall_m" => wall, "blanket_m" => blanket,
        "shield_m" => shield, "vessel_and_gap_m" => 0.11, "support_m" => 0.06)
    reference = TOML.parsefile(joinpath(dirname(dirname(@__DIR__)), "models", "baseline", "inductive_engineering_seed.toml"))
    engineering = deepcopy(reference["geometry"]["magnet_engineering"])
    pop!(engineering, "winding_pack_radius_m", nothing)
    pop!(engineering, "series_winding_circuits", nothing)
    engineering["support_section_m2"] = min(engineering["support_section_m2"], 0.05engineering["support_span_m"])
    g = Dict{String,Any}("metric" => topology, "radius_m" => 0.65, "length_m" => 3.0,
        "radial_build" => radial, "magnet_engineering" => engineering)
    all(x->isfinite(x) && x>0,(coil_current_scale,coil_pitch_m)) || throw(ArgumentError("invalid coil design"))
    coils = Dict{String,Any}("clearance_m" => clearance, "wire_radius_m" => 0.085,
        "current_A" => 1.2e6*coil_current_scale, "count" => 4, "mode" => 2, "helical_pitch_m" => coil_pitch_m)
    g["curve_coils"] = coils
    if topology == "toroidal"
        major = 4.25
        g["major_radius_m"] = major
        g["elongation"] = 1.0
        g["triangularity"] = 0.0
        radial["minimum_bore_radius_m"] = 1.25
        shells = F.toroidal_shell_geometry([0., g["radius_m"]]; major_radius_m=g["major_radius_m"], elongation=1., triangularity=0.)
        winding = F.shell_curve_coils(g)
        # Explicit toroidal Fourier shape. This irradiation case does not claim equilibrium.
        radius = g["radius_m"]
        g["toroidal_equilibrium"] = Dict("vacuum_flux_surfaces" => Dict(
            "source" => "https://www.nndc.bnl.gov/endf-b8.0/", "radii_m" => [0., radius],
            "poloidal_modes" => [0, 1, 1], "toroidal_modes" => [0, 0, 2],
            "radial_coefficients_m" => [[major, 0., 0.], [major, radius, .015]],
            "vertical_coefficients_m" => [[0., 0., 0.], [0., radius, .015]],
            "winding_fingerprint" => F.winding_geometry_identity(F.canonical_winding.(winding))))
        surfaces = F.toroidal_flux_surfaces(g)
        shells = F.flux_shell_geometry(surfaces, [0., radius])
        axis=(cospi(1/coils["count"]),sinpi(1/coils["count"]),0.)
        entrance=major+radius-0.12
        start_shield=major+radius+radial["sol_m"]+wall+blanket
        bore=((axis,(start_shield+0.05,start_shield+shield-0.05)),)
        ports=[cylinder_solid(mul3(axis,entrance),mul3(axis,major+radius+clearance+0.4),port_radius;nsides=16)]
    elseif topology == "cylindrical"
        coils["stations"] = 2
        cylindrical_winding_update(g)
        shells = F.cylindrical_shell_geometry([0., g["radius_m"]]; length_m=g["length_m"])
        z0=g["length_m"]/2
        start_shield=z0+radial["sol_m"]+wall+blanket
        bore=Tuple((axis,(start_shield+0.03,start_shield+shield-0.03)) for axis in ((0.,0.,1.),(0.,0.,-1.)))
        ports=[cylinder_solid((0.,0.,-3.6),(0.,0.,3.6),port_radius;nsides=20)]
    else
        throw(ArgumentError("unsupported irradiation geometry"))
    end
    magnet = F.shell_magnet_engineering(g, shells)
    port_gap=minimum(benchmark_i_port_clearance(magnet.coils,axis,window,port_radius) for (axis,window) in bore)
    port_gap>0 || throw(DomainError(port_gap,"straight bore envelope intersects winding pack"))
    vessel=(thickness_m=.035,material="steel")
    vacuum=(thickness_m=.075,material=nothing)
    inboard_vessel_gap && topology!="cylindrical" && throw(ArgumentError("the inboard vessel gap requires the cylindrical layout"))
    assignments = Dict{String,Any}("first_wall_m" => "armour", "blanket_m" => "breeder", "shield_m" => "shield",
        "vessel_and_gap_m" => (inboard_vessel_gap ? [vacuum,vessel] : [vessel,vacuum]), "support_m" => "steel")
    assembly = reactor_transport_geometry(g, shells, magnet.coils; layer_materials=assignments,
        winding_materials=fill("winding", length(magnet.coils)), ports, coil_sides=fine ? 16 : 12,
        npoloidal=fine ? 32 : 20, ntoroidal=fine ? 64 : 40, rim_steps=fine ? 10 : 6,
        winding_tally_partition=:axial)
    (; g, shells, magnet, assembly,port_gap)
end

function benchmark_i_materials(library, enrichment, multiplier, tungsten_fraction=0.)
    function composition(density, elements; isotopes=Dict())
        isotope_number_densities(library; density_kg_m3=density, element_mass_fractions=elements,
            isotope_atom_fractions=isotopes)
    end
    # A declared Fe-Cr-W model alloy. Natural Ta is unavailable in the frozen library.
    steel = composition(7760., Dict("Fe" => .890, "Cr" => .090, "W" => .011, "Mn" => .004,
        "V" => .002, "C" => .001, "Si" => .002))
    tungsten = composition(19250., Dict("W" => 1.))
    lithium = composition(505., Dict("Li" => 1.); isotopes=Dict("Li" => Dict("Li6" => enrichment, "Li7" => 1-enrichment)))
    lead = composition(10600., Dict("Pb" => 1.))
    be = composition(1840., Dict("Be" => 1.))
    winding = composition(8500., Dict("Cu" => .62, "Nb" => .25, "Sn" => .13))
    carbide=composition(2500., Dict("B" => .783, "C" => .217))
    0<=tungsten_fraction<=0.65 || throw(ArgumentError("invalid tungsten volume fraction"))
    shield = tungsten_fraction==0 ? mix_isotope_compositions([steel,carbide],[.75,.25]) :
        mix_isotope_compositions([tungsten,steel,carbide],[tungsten_fraction,.75-tungsten_fraction,.25])
    breeder = mix_isotope_compositions([lithium, lead, be], [.60, .40*(1-multiplier), .40*multiplier])
    thresholds = Dict("W" => 90., "Fe" => 40., "Cr" => 40., "V" => 40., "Ta" => 90.,
        "C" => 25., "Si" => 25., "Mn" => 40., "B" => 25., "Li" => 25., "Pb" => 25.,
        "Be" => 25., "Cu" => 40., "Nb" => 60., "Sn" => 30.)
    compositions = Dict("armour" => tungsten, "breeder" => breeder, "shield" => shield, "steel" => steel, "winding" => winding)
    materials = Dict(name => material_from_composition(name, c, library; displacement_threshold_eV=thresholds)
        for (name, c) in compositions)
    (; materials, compositions, thresholds)
end

"""Integrate vacuum-facing triangles, including the exposed port and winding surfaces.

The ray records first ingress by material region. The same mesh provides the
physical surface measure of that bin, with a separate quadrature comparison.
"""
function benchmark_i_receivers(assembly)
    g=assembly.geometry; n=length(g.regions); coarse=zeros(n);fine=zeros(n)
    function score!(areas,t,normal,u,v,weight)
        x=add3(t.a,add3(mul3(t.u,u),mul3(t.v,v)))
        step=mul3(normal,1e-8)
        left=material_region(g,sub3(x,step)); right=material_region(g,add3(x,step))
        if left==0 && right>0
            areas[right]+=weight
        elseif right==0 && left>0
            areas[left]+=weight
        end
    end
    function score_bore_side!(areas,t,fraction,weight)
        # cylinder_solid emits two rectangular side triangles, then two cap
        # triangles. Along each side ruling, use exact BVH material intervals
        # so a thin radial layer is not missed by a long triangular panel.
        edge=sub3(t.v,t.u);len=norm3(edge);axis=mul3(edge,1/len)
        normal=unit3(cross3(t.u,t.v));eps_m=1e-8
        start=add3(add3(t.a,mul3(t.u,fraction)),mul3(axis,eps_m))
        wall=ray_segments(g,add3(start,mul3(normal,eps_m)),axis)
        hole=ray_segments(g,sub3(start,mul3(normal,eps_m)),axis)
        width=weight*norm3(t.u);span=len-2eps_m
        for s in wall, v in hole
            s.region>0 && v.region==0 || continue
            overlap=min(s.end_m,v.end_m,span)-max(s.start_m,v.start_m)
            overlap>0 && (areas[s.region]+=width*overlap)
        end
    end
    for i in eachindex(g.solids)
        i==g.world && continue
        any(r->r.outer==i || i in r.excluded,g.regions) || continue
        # A shared radial interface has a solid on both sides outside the
        # bore. Port faces are separate solids and are integrated below.
        if !(i in assembly.port_indices) && any(r->r.outer==i,g.regions) && any(r->i in r.excluded,g.regions)
            continue
        end
        triangles=g.solids[i].triangles
        if i in assembly.port_indices
            for j in 1:4:length(triangles)
                t=triangles[j]
                score_bore_side!(coarse,t,.5,1.)
                for u in (.125,.375,.625,.875)
                    score_bore_side!(fine,t,u,.25)
                end
            end
            triangles=triangles[findall(j->mod1(j,4) in (3,4),eachindex(triangles))]
        end
        for t in triangles
            nv=cross3(t.u,t.v);len=norm3(nv);normal=mul3(nv,inv(len));area=len/2
            score!(coarse,t,normal,1/3,1/3,area)
            for (u,v) in ((1/6,1/6),(2/3,1/6),(1/6,2/3),(1/3,1/3))
                score!(fine,t,normal,u,v,area/4)
            end
        end
    end
    regions=findall(>(0),fine)
    (;area_m2=fine[regions],regions,
      quadrature_relative_error=sum(abs,fine-coarse)/max(sum(fine),floatmin(Float64)))
end

function benchmark_i_magnet_screen(case)
    engineering=case.g["magnet_engineering"]
    magnet=case.magnet
    stabilizer=magnet.stabilizer
    integrand=stabilizer.heat./stabilizer.resistivity
    capacity=sum(diff(stabilizer.temperatures).*(integrand[1:end-1]+integrand[2:end])./2)
    dump_time=2magnet.loads.total_energy/(engineering["maximum_dump_voltage_V"]*magnet.dump_current)
    hotspot=(magnet.current_density/engineering["copper_fraction"])^2*(engineering["detection_time_s"]+dump_time/2)/capacity
    passed=magnet.build.clearance>0 && case.port_gap>0 &&
        magnet.current_density<=magnet.critical_current_rating*(1+first(magnet.critical_current_error)) &&
        magnet.loads.max_stress*(1+last(engineering["stress_relative_error"]))<=engineering["allowable_stress_Pa"] &&
        hotspot*(1+last(engineering["quench_relative_error"]))<=1
    (;passed,dump_time,hotspot)
end

function benchmark_i_winding_screen(heat,fluence)
    0<=heat<=BENCHMARK_I_HEAT_LIMIT_W_M3 && 0<=fluence<=BENCHMARK_I_FLUENCE_LIMIT_M2
end

function benchmark_i_case(library, topology, variables, histories, seed; fine=false,aggregate_reactions=Dict())
    case = benchmark_i_geometry(topology, variables; fine)
    assembly = case.assembly
    definitions = benchmark_i_materials(library, variables[4], variables[5],variables[8])
    tally = winding_tally_partition(assembly;segments_per_winding=fine ? 16 : 8)
    seconds_per_year = 31_557_600.0
    exposure = 5seconds_per_year
    source_rate = topology == "toroidal" ? 3e20 : 7e19
    source = VolumeNeutronSource(assembly.geometry, assembly.source_shells, reshape([source_rate], 1, 1), [14.1e6])
    receivers=benchmark_i_receivers(assembly)
    raw = run_neutron_photon_transport(assembly.geometry, definitions.materials, source;
        histories, seed, batch_size=fine ? 256 : 64, voxel_index=tally.voxel_index, voxel_tracks=tally.voxel_tracks,
        retain_events=true, regional_covariance=true,receiver_count=length(assembly.region_roles),
        primary_receiver=(point,r,direction)->r,winding_nextflight_regions=assembly.winding_regions,
        nextflight_voxel_tracks=tally.nextflight_tracks)
    missed_receivers=setdiff(findall(>(0),raw.primary_incidence_per_source),receivers.regions)
    result=merge(raw,(;primary_incidence_per_source=raw.primary_incidence_per_source[receivers.regions],
        primary_incidence_standard_error=raw.primary_incidence_standard_error[receivers.regions]))
    winding = winding_radiation_metrics([result], [source_rate], tally; irradiation_time_s=exposure)
    wall = only(findall(==(:first_wall), assembly.region_roles))
    record = only(filter(r -> r.region == wall, assembly.layer_records))
    wall_upper_volume = assembly.geometry.solids[record.outer].volume_m3 - assembly.geometry.solids[record.inner].volume_m3
    wall_atoms_upper = wall_upper_volume * sum(values(definitions.compositions["armour"].number_density_m3))
    wall_lower_volume=max(0.,wall_upper_volume-sum(assembly.geometry.solids[i].volume_m3 for i in assembly.port_indices;init=0.))
    inventory=[wall_lower_volume*definitions.compositions["armour"].density_kg_m3*299_792_458.0^2]
    roles=map(assembly.region_roles) do role
        role==:first_wall ? :wall : role in (:blanket,:winding) ? role : :other
    end
    sigma=result.known_energy_standard_error_eV;defect=result.known_energy_mean_defect_eV
    raw_z=sigma>0 ? abs(defect)/sigma : (iszero(defect) ? 0. : Inf)
    evidence=nothing;mapping=nothing;conditioned=nothing;mapping_status="not_computed"
    try
        isempty(missed_receivers) || throw(ArgumentError("receiver area not resolved for observed entrance regions "*join(missed_receivers,",")))
        evidence=transport_reaction_evidence([result],definitions.materials;
            initial_nuclear_mass_energy_J=inventory,aggregate_reactions,bounded_inclusive=true)
        conditioned=conservation_conditioned_transport(result;
            maximum_raw_z=BENCHMARK_I_RAW_ENERGY_Z_LIMIT,reaction_evidence=evidence)
        mapping=mapped_transport_response(case.g,case.shells,case.magnet,assembly.surfaces,assembly.geometry,
            [conditioned],definitions.materials;region_roles=roles,receiver_area_m2=receivers.area_m2,
            winding_regions=assembly.winding_regions,initial_nuclear_mass_energy_J=inventory,aggregate_reactions,bounded_inclusive=true)
        mapping_status="computed"
    catch err
        (err isa ArgumentError || err isa DomainError) || rethrow()
        mapping_status=sprint(showerror,err)
    end
    damage = result.regional_mean[5, wall]
    tbr = result.mean[7]
    tbr_lower = max(0., tbr - 3result.standard_error[7])
    magnet_check=benchmark_i_magnet_screen(case)
    balance_defect=mapping===nothing ? Inf : maximum(b.relative_defect for b in mapping.balances)
    map_pass=mapping!==nothing && balance_defect<1e-12 && receivers.quadrature_relative_error<=0.01
    winding_pass=benchmark_i_winding_screen(winding.peak_pointwise_heat_upper_W_m3,winding.peak_pointwise_fluence_upper_m2)
    # With a penetrated wall only the pre-cut volume is known, giving a DPA lower bound.
    objectives = [tbr_lower, -winding.peak_pointwise_heat_upper_W_m3, -winding.peak_pointwise_fluence_upper_m2,
        -damage*source_rate*seconds_per_year/wall_atoms_upper, -sum(case.magnet.build.thickness)]
    observed = Dict{String,Any}("topology" => topology, "variables" => collect(variables), "histories" => histories,
        "seed" => seed, "fine_geometry" => fine, "source_rate_s" => source_rate, "exposure_s" => exposure,
        "geometry_sha256" => assembly.geometry_sha256, "TBR" => tbr, "TBR_standard_error" => result.standard_error[7],
        "TBR_sampling_lower" => tbr_lower, "objectives" => objectives,
        "resolved_winding_heat_W_m3" => winding.resolved_peak_heat_W_m3,
        "resolved_winding_fluence_m2" => winding.resolved_peak_fluence_m2,
        "pointwise_winding_heat_upper_W_m3" => winding.peak_pointwise_heat_upper_W_m3,
        "pointwise_winding_fluence_upper_m2" => winding.peak_pointwise_fluence_upper_m2,
        "first_wall_DPA_FPY_geometric_lower_bound" => -objectives[4], "radial_build_m" => -objectives[5],
        "mainline_clearance_m" => case.magnet.build.clearance, "winding_current_density_A_m2" => case.magnet.current_density,
        "winding_critical_rating_A_m2" => case.magnet.critical_current_rating,
        "no_heat_score_cells" => length(winding.zero_heat_cells), "no_fast_track_score_cells" => length(winding.zero_fast_flux_cells),
        "winding_heat_W" => winding.total_winding_heat_W,
        "winding_volume_average_heat_W_m3" => winding.total_winding_heat_W/sum(tally.volumes_m3),
        "winding_heat_limit_W_m3" => BENCHMARK_I_HEAT_LIMIT_W_M3, "winding_heat_reference_W_m3" => BENCHMARK_I_REFERENCE_HEAT_W_M3,
        "winding_tally_segments_per_coil" => length(first(tally.winding_cell_ranges)), "straight_port_clearance_m" => case.port_gap,
        "winding_estimator"=>result.winding_estimator,
        "winding_unassigned_heat_upper_W"=>winding.unassigned_heat_upper_W,
        "winding_unassigned_fast_track_upper_m_s"=>winding.unassigned_fast_track_upper_m_s,
        "analog_winding_heat_histories"=>result.analog_winding_heat_histories,
        "analog_winding_fast_histories"=>result.analog_winding_fast_histories,
        "first_wall_uncut_inner_area_m2" => assembly.geometry.solids[record.inner].area_m2,
        "region_roles" => String.(assembly.region_roles), "regional_heat_eV_per_source" => vec(sum(result.regional_mean[1:2, :]; dims=1)),
        "known_nuclear_Q_eV_per_source" => result.mean[2], "unresolved_nuclear_Q_events_per_source" => result.mean[11],
        "source_observable_names" => String.(collect(result.global_observables)), "source_observables" => result.mean,
        "source_observable_standard_errors" => result.standard_error,
        "raw_energy_defect_eV"=>defect,"raw_energy_standard_error_eV"=>sigma,"raw_energy_z"=>raw_z,
        "radial_and_magnet_engineering_computed" => true, "mainline_magnet_passed"=>magnet_check.passed,
        "winding_dump_time_s"=>magnet_check.dump_time,"winding_quench_hotspot_index"=>magnet_check.hotspot,
        "mainline_energy_map_passed" => map_pass, "independent_balance_relative_defect"=>balance_defect,
        "receiver_area_m2"=>receivers.area_m2,"receiver_regions"=>receivers.regions,
        "first_ingress_per_source_by_material_region"=>raw.primary_incidence_per_source,
        "receiver_regions_without_resolved_area"=>missed_receivers,
        "receiver_area_relative_quadrature_difference"=>receivers.quadrature_relative_error,
        "mapping_status" => mapping_status,
        "TBR_sampling_gate" => tbr_lower >= 1.05,
        "winding_pointwise_screen" => winding_pass,
        "acceptance_qualified" => fine && histories>=200_000 && tbr_lower>=1.05 && winding_pass && magnet_check.passed && map_pass)
    if evidence!==nothing
        low=only(evidence.aggregate_lower);high=only(evidence.aggregate_upper)
        kerma=only(evidence.evaluation_kerma_bound)
        observed["aggregate_MT5_basis"]=get(evidence.row,"aggregate_MT5_basis","not_bounded")
        observed["evaluation_kerma_bound_eV"]=kerma
        observed["aggregate_MT5_Q_bound_eV"]=max(abs(low),abs(high))
        observed["aggregate_Q_interval_eV_per_source"]=[low,high]
        observed["nuclear_data_uncertainty_eV"]=kerma+(high-low)/2
    end
    if mapping!==nothing
        observed["mapped_response"]=mapping.row
        observed["mapped_response_source"]=mapping.declaration["source"]
        observed["mapped_response_relative_error"]=mapping.declaration["relative_error"]
        observed["mapping_estimator"]="conservation_conditioned"
        observed["energy_defect_with_aggregate_eV"]=conditioned.energy_defect_with_aggregate_eV
    end
    observed["limitations"] = unique(vcat(result.limitations,
        ["fixed irradiation source, no equilibrium qualification", "receiver surface quadrature is evaluated on the declared mesh",
         "winding confidence is pointwise; reported peaks are macroscopic segment averages"]))
    observed
end

function benchmark_i_front(rows)
    dominates(a, b) = all(a .>= b) && any(a .> b)
    [i for i in eachindex(rows) if !any(j -> dominates(rows[j]["objectives"], rows[i]["objectives"]), eachindex(rows))]
end

function benchmark_i_topology_fronts(rows; qualified_only=false)
    Dict(topology => begin
        indices = findall(r -> r["topology"] == topology && (!qualified_only || r["acceptance_qualified"]), rows)
        indices[benchmark_i_front(rows[indices])]
    end for topology in ("toroidal", "cylindrical"))
end

function benchmark_i_acceptance(rows)
    by_topology = benchmark_i_topology_fronts(rows; qualified_only=true)
    indices = sort!([i for front in values(by_topology) for i in front])
    Dict("acceptance_front_by_topology" => by_topology,
        "acceptance_front_indices" => indices,
        "whole_gamma1_validated" => length(indices) >= 3 && all(!isempty, values(by_topology)))
end

function benchmark_i(; training_histories=20_000, audit_histories=200_000, progress=println,aggregate_reactions=Dict(),
        require_lsf::Bool=false)
    require_lsf && !haskey(ENV,"LSB_JOBID") && throw(ArgumentError("Benchmark I requires an allocated LSF job"))
    20_000 <= training_histories <= 50_000 && audit_histories >= 200_000 || throw(ArgumentError("Benchmark I history requirements"))
    library = load_processed_library()
    variables = [(.009,.12,.45,.35,.50,.055,1.65,.35), (.012,.39,.55,.65,.45,.055,1.80,.55),
        (.010,.41,.62,.75,.65,.045,1.9,.60), (.016,.39,.70,.82,.60,.05,1.95,.65)]
    training = Dict{String,Any}[]
    audited = Dict{String,Any}[]
    for (family, topology) in enumerate(("toroidal", "cylindrical"))
        trials = Dict{String,Any}[]
        for (i, x) in enumerate(variables)
            push!(trials, benchmark_i_case(library, topology, x, training_histories, 201260+100family+i;aggregate_reactions))
            progress("Benchmark I $topology training $i")
        end
        append!(training, trials)
        candidates = benchmark_i_front(trials)
        # Preserve a front and its baseline rather than selecting a weighted sum.
        for i in candidates
            row=benchmark_i_case(library,topology,variables[i],audit_histories,671100+100family+i;fine=true,aggregate_reactions)
            push!(audited,row)
            progress("Benchmark I $topology independent audit $i: TBR_lower=$(row["TBR_sampling_lower"]), "*
                "heat_upper=$(row["pointwise_winding_heat_upper_W_m3"]), fluence_upper=$(row["pointwise_winding_fluence_upper_m2"]), "*
                "mapping=$(row["mapping_status"]), qualified=$(row["acceptance_qualified"])")
        end
    end
    merge(benchmark_i_acceptance(audited), Dict("training" => training, "independent_audits" => audited,
        "diagnostic_front_indices" => benchmark_i_topology_fronts(audited), "aggregate_evidence"=>aggregate_reactions,
        "objective_order" => ["TBR_sampling_lower", "negative_resolved_heat_upper", "negative_resolved_fluence_upper",
            "negative_DPA_geometric_lower", "negative_radial_build"],
        "full_physics_verified_net_gain" => false))
end
